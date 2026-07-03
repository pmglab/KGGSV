package edu.sysu.pmglab.kgg.io;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCTableLoader;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.GZIPReaderStream;
import edu.sysu.pmglab.io.reader.ReaderStream;

import java.io.IOException;
import java.nio.file.FileSystems;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.PathMatcher;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Set;
import java.util.stream.Collectors;
import java.util.stream.Stream;

/**
 * 通用输入文件收集器：支持通配符展开、文件名去重、表头探测。
 */
public final class InputOutputCollector {
    private InputOutputCollector() {
    }

    /**
     * 收集输入文件并返回首行字段信息（去除 VCF 注释前缀）。
     *
     * @param filePath 输入路径（可为通配符）
     * @param inputFiles 输出文件列表
     * @param availableFileNameSet 已出现文件名集合（用于去重）
     * @param supportGzipHeaderRead 是否支持 gzip 表头读取
     * @param parseGeccFieldHeader 是否在 gecc 输入时解析字段头
     * @return 首行字段
     */
    public static Bytes collectFiles(String filePath, DList<LiveFile> inputFiles, Set<String> availableFileNameSet,
                                     boolean supportGzipHeaderRead, boolean parseGeccFieldHeader) {
        LiveFile file = null;
        ReaderStream fs = null;
        Bytes line = null;
        try {
            filePath = filePath.replaceAll("^['\"]|['\"]$", "");
            String wildcardRegex = ".*[*?\\[\\{\\(].*";
            if (filePath.matches(wildcardRegex)) {
                java.util.List<String> matchingFiles = new ArrayList<>();
                Path path = Paths.get(filePath).getParent();
                String globPattern = filePath.substring(path.toString().length() + 1);
                PathMatcher matcher = FileSystems.getDefault().getPathMatcher("glob:" + globPattern);

                try (Stream<Path> walk = Files.list(path)) {
                    walk.filter(Files::isRegularFile)
                            .filter(p -> matcher.matches(p.getFileName()))
                            .map(Path::toString)
                            .collect(Collectors.toCollection(() -> matchingFiles));

                    if (matchingFiles.isEmpty()) {
                        throw new ParameterException("No matching files found in " + filePath);
                    }
                    for (String matchingFile : matchingFiles) {
                        file = LiveFile.of(matchingFile);
                        if (availableFileNameSet.contains(file.name())) {
                            throw new ParameterException("Duplicate file name " + file);
                        }
                        availableFileNameSet.add(file.name());
                        inputFiles.add(file);
                    }
                }
                file = inputFiles.get(0);
            } else {
                file = LiveFile.of(filePath);
                inputFiles.add(file);
            }

            if (parseGeccFieldHeader && filePath.endsWith(".gecc")) {
                ECCTable gtb = new ECCTableLoader().addFieldsFrom(file).build();
                FieldCollection fields = gtb.getFields();
                StringBuilder sb = new StringBuilder();
                for (FieldMeta field : fields) {
                    sb.append(field.simpleName()).append("\t");
                }
                int len = sb.length();
                line = new Bytes(sb.delete(len - 1, len).toString());
            } else if (!filePath.endsWith(".sdf")) {
                fs = new ReaderStream(supportGzipHeaderRead && FileUtils.isGZCompressed(file) ? new GZIPReaderStream(file) : file.openReaderStream());
                while ((line = fs.readline()) != null) {
                    if (!line.startsWith("##".getBytes())) {
                        break;
                    }
                }
                if (line != null && line.startsWith((byte) '#')) {
                    line = line.subBytes(1);
                }
                fs.close();
            }
            return line;
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }
}
