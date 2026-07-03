package edu.sysu.pmglab.kggsv.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kggsv.KGGSubProgram;
import edu.sysu.pmglab.kggsv.SetupApplication;
import edu.sysu.pmglab.kggsv.io.InputType;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.packer.TaggedFile;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.input.vcf.parser.calling.ICallingParser;
import edu.sysu.pmglab.sdfa.input.vcf.parser.calling.StandardCallingParser;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;

import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;

public class SVFileOption {
    /**
     * file object
     */
    InputType type = null;
    RefGenomeVersion refG = null;
    ICallingParser SVCaller = null;
    public DList<SVFileInstance> inputFiles = DList.init();
    private static final SVFileOption INSTANCE = new SVFileOption();

    public SVFileOption() {
    }

    public String md5CodeNoInput() {
        return ITrack.digest(this.refG.toString().hashCode(), this.SVCaller.hashCode(), this.type.hashCode());
    }

    public static class SingFileConverter implements IDynamicConverter<Void> {
        @Override
        public Void convert(String name, ArgumentBinding options) {
            SVFileOption instance = SVFileOption.INSTANCE;
            boolean emptyFiles = instance.inputFiles.isEmpty();
            String filePath = options.get("file");
            if (emptyFiles) {
                // 只接受第一次出现的参数列表值
                instance.type = getInputTypeFromFileName(filePath);
                if (instance.type == null) {
                    throw new ParameterException("Invalid parameter \"" + name + "\": cannot get file type from file name.");
                }
                String svCallerOption = options.get("caller").toLowerCase();
                instance.SVCaller = ICallingParser.getCallingParser(svCallerOption);

                String refGStrOption = options.get("refG").toLowerCase();
                instance.refG = RefGenomeVersion.valueOf(refGStrOption);
            }
            // TODO: 如果是zip需要继续使用zipEntry
            try {
                instance.inputFiles.add(new SVFileInstance(LiveFile.of(filePath)));
            } catch (Exception e) {
                throw new ParameterException("Invalid parameter \"" + name + "\": cannot convert " + filePath + " to LiveFile.class.");
            }
            return null;
        }
    }

    public static class DirConverter implements IDynamicConverter<Void> {
        @Override
        public Void convert(String name, ArgumentBinding options) {
            SVFileOption instance = SVFileOption.INSTANCE;

            File inputDir = new File(options.get("dir"));
            instance.type = options.contains("type") ? InputType.valueOf(options.get("type").toUpperCase()) : null;
            instance.refG = options.contains("refG") ? RefGenomeVersion.valueOf(options.get("refG").toLowerCase()) : RefGenomeVersion.hg38;
            instance.SVCaller = options.contains("caller") ? ICallingParser.getCallingParser(options.get("caller").toLowerCase()) : StandardCallingParser.INSTANCE;
            DList<File> allFiles;
            try {
                allFiles = listFilesWithShell(inputDir);
            } catch (Exception e) {
                throw new ParameterException("Invalid parameter \"" + inputDir + "\": cannot get files object from directory.");
            }
            if (allFiles.isEmpty()) {
                throw new ParameterException("Invalid parameter \"" + inputDir + "\": no sv input files were found.");
            }
            while (!allFiles.isEmpty()) {
                File file = allFiles.popFirst();
                InputType type = getInputTypeFromFileName(file.getPath());
                if (type != null) {
                    instance.type = type;
                    try {
                        instance.inputFiles.add(new SVFileInstance(LiveFile.of(file.getAbsolutePath())));
                    } catch (IOException e) {
                        throw new ParameterException("Invalid parameter \"" + name + "\": cannot convert " + file.getName() + " to LiveFile.class.");
                    }
                }
            }
            return null;
        }

        // TODO:现在只适用于shell, 需要适配windows
        public static DList<File> listFilesWithShell(File dir) throws IOException {
            if (!dir.exists()) {
                throw new ParameterException("Directory does not exist: " + dir);
            }
            if (!dir.isDirectory()) {
                throw new ParameterException("Not a directory: " + dir);
            }
            String osName = System.getProperty("os.name").toLowerCase();
            Process process;
            DList<File> result = DList.init(1024);
            if (osName.contains("win")) {
                ProcessBuilder pb = new ProcessBuilder("powershell",
                        "[System.IO.Directory]::EnumerateFiles( '",
                        dir.getAbsolutePath(),
                        "', '*', 'AllDirectories')"
                );
                pb.redirectErrorStream(true);
                process = pb.start();

                try (InputStream in = process.getInputStream()) {
                    byte[] buf = new byte[16 * 1024];
                    ByteArrayOutputStream baos = new ByteArrayOutputStream(512);

                    while (true) {
                        int n = in.read(buf);
                        if (n == -1) {
                            // flush last file if exists
                            if (baos.size() > 0) {
                                String path = baos.toString(StandardCharsets.UTF_8);
                                result.add(new File(path));
                            }
                            break;
                        }

                        for (int i = 0; i < n; i++) {
                            if (buf[i] == ' ' || buf[i] == '\r') continue;
                            if (buf[i] == '\n') {  // null delimiter
                                if (baos.size() > 0) {
                                    String path = baos.toString(StandardCharsets.UTF_8);
                                    result.add(new File(path));
                                    baos.reset();
                                }
                            } else {
                                baos.write(buf[i]);
                            }
                        }
                    }
                }
            } else {
                // 使用shell脚本进行搜索: find <dir> -type f -print0
                ProcessBuilder pb = new ProcessBuilder(
                        "find",
                        dir.getAbsolutePath(),
                        "-maxdepth",
                        "1",
                        "-type",
                        "f",
                        "-print0"
                );
                pb.redirectErrorStream(true);
                process = pb.start();
                try (InputStream in = process.getInputStream()) {
                    byte[] buf = new byte[16 * 1024];
                    ByteArrayOutputStream baos = new ByteArrayOutputStream(512);

                    while (true) {
                        int n = in.read(buf);
                        if (n == -1) {
                            // flush last file if exists
                            if (baos.size() > 0) {
                                String path = baos.toString(StandardCharsets.UTF_8);
                                result.add(new File(path));
                            }
                            break;
                        }

                        for (int i = 0; i < n; i++) {
                            if (buf[i] == 0) {  // null delimiter
                                String path = baos.toString(StandardCharsets.UTF_8);
                                result.add(new File(path));
                                baos.reset();
                            } else {
                                baos.write(buf[i]);
                            }
                        }
                    }
                }
            }
            // ensure child process exited
            try {
                process.waitFor();
            } catch (InterruptedException e) {
                Thread.currentThread().interrupt();
                throw new ParameterException("Interrupted while waiting for find command.");
            }

            return result;
        }
    }

    private static InputType getInputTypeFromFileName(String filePath) {
        if (FileUtils.withExtension(filePath, "sdf")) {
            return InputType.SDF;
        } else if (FileUtils.withExtension(filePath, "vcf", "vcf.gz", "vcf.bgz")) {
            return InputType.VCF;
        } else if (FileUtils.withExtension(filePath, "zip")) {
            return InputType.ZIP;
        } else if (FileUtils.withExtension(filePath, "pack")) {
            try {
                if(!LiveFile.exists(filePath + ".pix")){
                    KGGSubProgram.LOGGER.warn("{}.pix not found. It many take much longer time to parse a LARGE packer file!", filePath);
                }
                Packer packedFile = new Packer().unpack(LiveFile.of(filePath), LiveFile.exists(filePath + ".pix") ? LiveFile.of(filePath + ".pix") : null);
                TaggedFile entry = packedFile.get(0);
                SDFReader sdfReader = new SDFReader(entry, SDFReaderMode.COORDINATE);
                sdfReader.close();
                return InputType.SDF_PACK;
            } catch (Exception e) {
                SetupApplication.LOGGER.error("Failed to read {}.",filePath, e);
                //return InputType.VCF_PACK;
                return null;
            }
        } else {
            return null;
        }
    }

    public static class SVFileInstance {
        LiveFile file;
        LiveFile convertedFile;

        public SVFileInstance(LiveFile file) {
            this.file = file;
            if (file.name().endsWith(".sdf")) {
                convertedFile = this.file;
            }
        }

        public LiveFile getFile() {
            return file;
        }
    }

    public static SVFileOption getINSTANCE() {
        return INSTANCE;
    }

    public RefGenomeVersion getRefG() {
        return refG;
    }

    public InputType getType() {
        return type;
    }

    public ICallingParser getSVCaller() {
        return SVCaller;
    }

    public DList<SVFileInstance> getInputFiles() {
        return inputFiles;
    }

    public String digestParam() {
        StringBuilder sb = new StringBuilder();
        sb.append(type);
        sb.append(refG);
        sb.append(SVCaller);
        return sb.toString();
    }

    public String digestParamAndFile() {
        StringBuilder sb = new StringBuilder();
        sb.append(type);
        sb.append(refG);
        sb.append(SVCaller);
        for (SVFileInstance inputFile : inputFiles) {
            File file = new File(inputFile.getFile().name());
            sb.append(file.getName());
            sb.append(file.lastModified());
        }
        return sb.toString();
    }
}
