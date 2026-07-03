package edu.sysu.pmglab.easytools.container.sv;

import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.commandparser.CommandProgram;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Pipeline;
import edu.sysu.pmglab.executor.Workflow;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.packer.TaggedFile;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.annotation.output.SourceOutputManager;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;
import edu.sysu.pmglab.sdfa.toolkit.conversion.VCF2SDF;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2024-09-08 20:16
 * @description
 */
public class SDFManager extends CommandProgram {
    File outputDir;
    Packer packer;
    Packer annotatedPacker;
    boolean loadFromPacker;

    File annotatedCacheDir;
    File annotationOutputDir;
    String annotatedPackerFile;

    String callingType;
    boolean silent = false;
    //    SVFilterManager filterManager;
    private SDFReaderMode readerMode;
    private static SDFManager instance;
    LinkedSet<SingleSDFManager> fileManagers;

    private SDFManager() {
        fileManagers = new LinkedSet<>();
    }


    public static SDFManager of(String controlDir, String caseDir) {
        return of(new File(controlDir), new File(caseDir));
    }

    public static SDFManager loadFromPacker(Packer packer) {
        instance = new SDFManager();
        instance.packer = packer;
        instance.loadFromPacker = true;
        int size = packer.size();
        for (int i = 0; i < size; i++) {
            instance.fileManagers.add(SingleSDFManager.loadFromSDFFile(packer.get(i)).setIndex(i));
        }
        return instance;
    }

    public static SDFManager of(File controlDir, File caseDir) {
        instance = new SDFManager();
        DList<File> caseFiles = FileUtils.listFiles(caseDir);
        DList<File> controlFiles = FileUtils.listFiles(controlDir);
        int index = 0;
        index = load(controlFiles.toArray(new File[0]), index);
        index = load(caseFiles.toArray(new File[0]), index);
        return instance;
    }

    public static SDFManager of(String inputDir) {
        return of(new File(inputDir));
    }

    public static SDFManager of(File inputDir) {
        instance = new SDFManager();
        File[] files = inputDir.listFiles();
        int index = load(files, 0);
        return instance;
    }

    public static SDFManager loadFromFileList(File[] files) {
        clearAndLoad(files, 0);
        return instance;
    }
    private static int clearAndLoad(File[] files, int index) {
        if (instance == null) {
            instance = new SDFManager();
        }else {
            instance.fileManagers.clear();
        }
        load(files, index);
        return index;
    }
    private static int load(File[] files, int index) {
        if (instance == null) {
            instance = new SDFManager();
        }
        for (File file : files) {
            String name = file.getName();
            boolean isValidFile = name.endsWith(".sdf") ||
                    name.endsWith(".vcf") ||
                    name.endsWith(".ecc") ||
                    name.endsWith(".vcf.gz") ||
                    name.endsWith(".vcf.bgz");
            if (isValidFile) {
                try {
                    LiveFile liveFile = LiveFile.of(file.getAbsolutePath());
                    instance.fileManagers.add(SingleSDFManager.loadFromRawFile(liveFile).setIndex(index++));
                } catch (IOException e) {
                    throw new UnsupportedOperationException(file + " can't be loaded.");
                }
            }
        }
        return index;
    }

    public void run(int thread) {
        Workflow workflow = new Workflow(thread);
        DList<Pipeline> pipelines = parseToSDFFileTask();
        for (Pipeline pipeline : pipelines) {
            workflow.addTask(pipeline);
        }
        workflow.execute();
    }

    public DList<Pipeline> parseToSDFFileTask() {
        int numOfParseFile = 0;
        for (SingleSDFManager fileManager : fileManagers) {
            if (fileManager.needParse()) {
                numOfParseFile++;
            }
        }
        int numOfSDFFiles = fileManagers.size();
        if (numOfSDFFiles == 0) {
            throw new UnsupportedOperationException("No SV file is passed in");
        }
//        LogBackOptions.getRootLogger().info(
//                numOfParseFile != 0?
//                "Collect a total " + numOfSDFFiles + " files and " + numOfParseFile + " files need convert to SDF.":
//                "Collect a total " + numOfSDFFiles + " files to be concatenated."
//        );
        DList<Pipeline> tasks = DList.init(numOfSDFFiles);
        ProgressBar bar;
        if (!silent) {
            bar = new ProgressBar.Builder().setTextRenderer("Parse speed", "files")
                    .setInitialMax(numOfSDFFiles).start();
        } else {
            bar = null;
        }
        if (readerMode == SDFReaderMode.ANNOTATION) {
            // init output dir for annotated files
            SourceOutputManager.init(outputDir);
            SourceOutputManager.numOfAnnotatedSDFFiles(numOfSDFFiles);
        }
        File sdfOutputDir = FileUtils.getSubFile(outputDir, "sdf");
        if (numOfParseFile != 0) {
            sdfOutputDir.mkdirs();
        }
        DList<ITask> parseTasks = DList.init();
        for (int i = 0; i < numOfSDFFiles; i++) {
            int finalI = i;
            parseTasks.add((
                    (status, context) ->
                    {
                        SingleSDFManager singleSDFManager = fileManagers.valueOf(finalI);
                        try {
                            if (!singleSDFManager.fromPacker) {
                                LiveFile sdfFile = null;
                                String name = singleSDFManager.getFile().name();
                                File outputFile = new File(sdfOutputDir + File.separator + name + ".sdf");
                                if (name.endsWith(".sdf") || name.endsWith(".ecc")) {
                                    sdfFile = singleSDFManager.getFile();
                                } else if (outputFile.exists()) {
                                    sdfFile = LiveFile.of(outputFile.getAbsolutePath());
                                } else if (singleSDFManager.needParse()) {
                                    new VCF2SDF(singleSDFManager.getFile()).setCallingParser(callingType).setOutputFile(new File(outputFile.toString())).convert();
                                    sdfFile = LiveFile.of(outputFile.getAbsolutePath());
                                }
                                if (sdfFile != null) {
                                    singleSDFManager.setSdfFile(sdfFile);
                                }
                            }
                        } finally {
                            if (!silent && bar != null) {
                                bar.step(1);
                            }
                            singleSDFManager.setReaderMode(readerMode = readerMode == null ? SDFReaderMode.FULL : readerMode);
                        }
                    }
            ));
        }
        for (ITask parseTask : parseTasks) {
            tasks.add(new Pipeline(parseTask));
        }
        if (!silent) {
            tasks.add(Pipeline.WAIT_FOR_ALL);
            tasks.add(new Pipeline(true, ((status, context) -> {
                if (bar != null) {
                    bar.close();
                }
            })));
        }
        return tasks;
    }

    public DList<ITask> loadSVTask(int startIndex, int endIndex) {
        DList<ITask> tasks = DList.init(endIndex - startIndex);
        for (int i = startIndex; i < endIndex; i++) {
            int finalI = i;
            tasks.add((
                    (status, context) -> {
                        SingleSDFManager singleSDFManager = fileManagers.valueOf(finalI);
                        File annotatedSDFFileInOutput;
                        if (!loadFromPacker) {
                            LiveFile file = singleSDFManager.getFile();
                            annotatedSDFFileInOutput = FileUtils.getSubFile(annotationOutputDir, file.name());
                        } else {
                            annotatedSDFFileInOutput = FileUtils.getSubFile(annotationOutputDir, singleSDFManager.sdfFile.name());
                        }
                        if (annotatedSDFFileInOutput.exists()) {
                            singleSDFManager.annotated();
                            return;
                        } else if (annotatedCacheDir != null) {
                            File cacheFile = FileUtils.getSubFile(annotatedCacheDir, annotatedSDFFileInOutput.getName());
                            if (cacheFile.exists()) {
                                singleSDFManager.annotated();
                                return;
                            }
                        }
                        fileManagers.valueOf(finalI).loadWithInit();
                    }
            ));
        }
        return tasks;
    }

    public DList<ITask> clearTask(int startIndex, int endIndex) {
        IntInterval range = checkFileBoundary(startIndex, endIndex);
        if (range == null) {
            return null;
        }
        DList<ITask> tasks = DList.init(range.end() - range.start());
        for (int i = range.start(); i < range.end(); i++) {
            int finalI = i;
            tasks.add((
                    (status, context) -> fileManagers.valueOf(finalI).clear()
            ));
        }
        return tasks;
    }

    public DList<ITask> writeTask(int startIndex, int endIndex) {
        DList<ITask> tasks = DList.init(endIndex - startIndex);
        for (int i = startIndex; i < endIndex; i++) {
            int finalI = i;
            tasks.add((
                    (status, context) -> {
                        SingleSDFManager singleSDFManager = fileManagers.valueOf(finalI);
                        String fileName = singleSDFManager.getReader().getFile().name();
                        String outputFileName = FileUtils.getSubFile(annotationOutputDir.toString(), fileName);
                        File outputFile = new File(outputFileName);
                        if (!singleSDFManager.isAnnotated()) {
                            singleSDFManager.writeTo(outputFile);
                            if (annotatedPacker != null) {
                                String uid;
                                IndexableSet<String> individuals = singleSDFManager.getIndividuals();
                                if (individuals == null && singleSDFManager.fromPacker) {
                                    uid = singleSDFManager.sdfFile.name();
                                } else {
                                    uid = individuals.valueOf(0);
                                }
                                annotatedPacker.add(TaggedFile.wrap(uid, LiveFile.of(outputFile.getAbsolutePath())));
                            }
                            singleSDFManager.annotated();
                        } else {
                            if (!outputFile.exists()) {
                                outputFile = FileUtils.getSubFile(annotatedCacheDir, fileName);
                            }
                            if (annotatedPacker != null) {
                                annotatedPacker.add(TaggedFile.wrap(singleSDFManager.getIndividuals().valueOf(0), LiveFile.of(outputFile.getAbsolutePath())));
                            }
                        }
                        singleSDFManager.clearReader();
                        if (annotatedPacker == null) {
                            // if output format is packer, wait for finish
                            SourceOutputManager.attachAnnotatedFile(
                                    finalI,
                                    LiveFile.of(outputFile.getAbsolutePath())
                            );
                        }
                    }
            ));
        }
        return tasks;
    }

    public IntInterval checkFileBoundary(int startIndex, int endIndex) {
        int fileSize = fileManagers.size();
        if (startIndex >= fileSize) {
            return null;
        }
        endIndex = Math.min(endIndex, fileSize);
        return new IntInterval(startIndex, endIndex);
    }

    public static SDFManager getInstance() {
        return instance;
    }

    public int numOfFileSize() {
        return fileManagers.size();
    }

    public SingleSDFManager getByIndex(int index) {
        return fileManagers.valueOf(index);
    }

    public SDFManager setOutputDir(Object outputDir) {
        assert outputDir != null;
        this.outputDir = new File(outputDir.toString());
        return this;
    }

    public SDFManager setReadOption(SDFReaderMode readerMode) {
        this.readerMode = readerMode;
        return this;
    }

    public LinkedSet<SingleSDFManager> getFileManagers() {
        return fileManagers;
    }

    public DList<SDFReader> getSDFReaders() {
        DList<SDFReader> returns = DList.init();
        for (SingleSDFManager fileManager : fileManagers) {
            returns.add(fileManager.getReader());
        }
        return returns;
    }

//    public SDFManager setFilterManager(SVFilterManager filterManager) {
//        this.filterManager = filterManager;
//        return this;
//    }


    public SDFManager setCallingType(String callingType) {
        this.callingType = callingType;
        return this;
    }

    public File getOutputDir() {
        return outputDir;
    }

    public SDFManager initAnnotationOutputDir() {
        this.annotationOutputDir = FileUtils.getSubFile(outputDir, "annotation");
        if (!this.annotationOutputDir.exists()) {
            boolean mkdirs = this.annotationOutputDir.mkdirs();
            if (!mkdirs) {
                throw new UnsupportedOperationException("Can't create annotation output directory.");
            }
        }
        return this;
    }

    public SDFManager setAnnotatedCacheDir(File annotatedCacheDir) {
        this.annotatedCacheDir = annotatedCacheDir;
        return this;
    }

    public void finishAnnotatedPacker() throws IOException {
//        if (annotatedPacker != null) {
//            annotatedPacker.close();
//        }
        packer = new Packer().unpack(LiveFile.of(annotatedPackerFile),
                LiveFile.exists(annotatedPackerFile + ".pix") ? LiveFile.of(annotatedPackerFile + ".pix") : null);
        int size = packer.size();
        for (int i = 0; i < size; i++) {
            SourceOutputManager.attachAnnotatedFile(i, packer.get(i));
        }
    }

    public void setAnnotatedPackerFile(String annotatedPackerFile) throws IOException {
        this.annotatedPackerFile = annotatedPackerFile;
      //  this.annotatedPacker = new Packer(annotatedPackerFile, true);
    }
}
