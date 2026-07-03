package edu.sysu.pmglab.sdfa.command;

import ch.qos.logback.classic.Logger;
import edu.sysu.pmglab.easytools.container.sv.SDFManager;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.commandparser.CommandParser;
import edu.sysu.pmglab.commandparser.CommandProgram;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Pipeline;
import edu.sysu.pmglab.executor.Workflow;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;
import edu.sysu.pmglab.sdfa.annotation.output.SourceOutputManager;
import edu.sysu.pmglab.sdfa.annotation.preprocess.ConfigInput;
import edu.sysu.pmglab.sdfa.annotation.source.Source;
import edu.sysu.pmglab.sdfa.annotation.source.SourceManager;

import java.io.File;
import java.io.IOException;
import java.util.HashMap;
import java.util.Set;
import java.util.function.BiFunction;

/**
 * @author Wenjie Peng
 * @create 2025-07-24 10:31
 * @description
 */
public class AnnotationProgram extends CommandProgram {
    @Option(names = "annotate", arity = -1)
    boolean annotate;

    @Option(names = {"-t", "--threads"})
    int threads = 4;

    @Option(names = {"-file"})
    File file;

    @Option(names = {"-dir", "-d", "--dir"})
    File inputDir;
    @Option(names = {"--case-dir", "-csd"})
    File caseDir;
    @Option(names = {"--control-dir", "-ctd"})
    File control;

    @Option(names = {"-o", "--output"})
    File outputDir;

    @Option(names = {"--config"})
    File configFilePath;

    @Option(names = {"--annotated-cache-dir", "-acd"})
    File annotatedCache;

    @Option(names = {"--no-output"})
    boolean noOutput;

    @Option(names = "--ignore-config")
    boolean ignoreAnnotationConfig = false;

    static boolean output = true;

    private static final HashMap<String, BiFunction<StandardDecompositionSV, IRecord, Boolean>> furthAnnotateFunctionList = new HashMap<>();

    public static void main(String[] args) throws IOException {
        Logger logger = LogBackOptions.getRootLogger();

        AnnotationProgram options = new AnnotationProgram().parse(args);

        if (options.isHelp()) {
            System.out.println(options.usage());
            return;
        } else {
           // logger.info("\n{}", options.toString());
        }
        // init
        int threads = options.value("-t");
        File outputDir = options.value("-o");
        LiveFile config = LiveFile.of(((File)options.value("--config")).getCanonicalPath());

        // 加载并将文件转化为SDF文件
        Workflow workflow = new Workflow(threads);
        SDFManager sdfManager;
        if (options.passed("-d")) {
            File inputDir = options.value("--dir");
            sdfManager = SDFManager.of(inputDir).setOutputDir(outputDir)
                    .setReadOption(SDFReaderMode.ANNOTATION)
                    .initAnnotationOutputDir();
        } else if (options.passed("--case-dir")) {
            File caseDir = options.value("--case-dir");
            File controlDir = options.value("--control-dir");
            sdfManager = SDFManager.of(controlDir, caseDir).setOutputDir(outputDir)
                    .setReadOption(SDFReaderMode.ANNOTATION)
                    .initAnnotationOutputDir();
        } else {
            sdfManager = SDFManager.loadFromFileList(new File[]{options.file})
                    .setOutputDir(outputDir)
                    .setReadOption(SDFReaderMode.ANNOTATION)
                    .initAnnotationOutputDir();
        }
        if (sdfManager.numOfFileSize() == 0) {
            throw new IllegalArgumentException("No SV file are loaded.");
        }
        if (options.passed("-acd")) {
            sdfManager.setAnnotatedCacheDir(options.value("-acd"));
        }
        DList<Pipeline> pipelines = sdfManager.parseToSDFFileTask();
        for (Pipeline pipeline : pipelines) {
            workflow.addTask(pipeline);
        }
        workflow.execute();
        workflow.clearTasks();

        // 加载注释资源文件
        if (!options.ignoreAnnotationConfig) {
            pipelines = new ConfigInput(outputDir, config).annotationResourcePrepareTasks();
            for (Pipeline pipeline : pipelines) {
                workflow.addTask(pipeline);
            }
            workflow.execute();
            workflow.clearTasks();
            pipelines.clear();
        }

        SourceManager sourceManager = SourceManager.getManager();
        // 加载额外功能
        registerFunction(sourceManager);

        ITask[] tasks = sourceManager.loadSource().toArray(new ITask[0]);
        for (ITask task : tasks) {
            workflow.addTask(task);
        }
        workflow.execute();
        workflow.clearTasks();
        // 索引注释
        workflow.addTask(((status, context) -> {
            logger.info("Start indexed annotation for SVs.");
            context.put(
                    ProgressBar.class,
                    new ProgressBar.Builder().setTextRenderer("Indexed annotation speed", "files")
                            .setInitialMax(sdfManager.numOfFileSize())
                            .start());
        }));
        int index = 0;
        workflow.execute();
        workflow.clearTasks();
        // start annotation
        while (true) {
            int startFileIndex = threads * index;
            int endFileIndex = threads * (index + 1);
            IntInterval check = sdfManager.checkFileBoundary(startFileIndex, endFileIndex);
            if (check == null) {
                workflow.addTask(((status, context) -> {
                    ProgressBar bar = (ProgressBar) context.get(ProgressBar.class);
                    if (bar != null) {
                        bar.close();
                    }
                }));
                workflow.execute();
                workflow.clearTasks();
                break;
            }
            startFileIndex = check.start();
            endFileIndex = check.end();
            // load svs from sdf
            DList<ITask> loadTasks = sdfManager.loadSVTask(check.start(), check.end());
            tasks = loadTasks.toArray(new ITask[0]);
            for (ITask task : tasks) {
                workflow.addTask(task);
            }
            workflow.execute();
            workflow.clearTasks();
            loadTasks.clear();
            // annotate
            DList<ITask> annotateTasks = sourceManager.annotateTask(startFileIndex, endFileIndex);
            if (annotateTasks != null && !annotateTasks.isEmpty()) {
                tasks = annotateTasks.toArray(new ITask[0]);
                for (ITask task : tasks) {
                    workflow.addTask(task);
                }
                workflow.execute();
                workflow.clearTasks();
                annotateTasks.clear();
            }
            // write
            DList<ITask> writeTasks = sdfManager.writeTask(startFileIndex, endFileIndex);
            tasks = writeTasks.toArray(new ITask[0]);
            for (ITask task : tasks) {
                workflow.addTask(task);
            }
            workflow.execute();
            workflow.clearTasks();
            writeTasks.clear();
            // step
            int finalEndFileIndex = endFileIndex;
            int finalStartFileIndex = startFileIndex;
            workflow.addTask(((status, context) -> {
                ProgressBar bar = (ProgressBar) context.get(ProgressBar.class);
                if (bar != null) {
                    bar.step(finalEndFileIndex - finalStartFileIndex);
                }
            }));
            workflow.execute();
            workflow.clearTasks();
            index++;
        }
        // start output
        if (options.passed("--no-output")) {
            output = false;
        }
        if (output) {
            LogBackOptions.getRootLogger().info("Start output annotation results.");
            SourceOutputManager.switchToWrite(SDFReaderMode.ANNOTATION);
            // sliding windows
            SourceOutputManager.getInstance().partialOutput();
        }
        SourceManager.getManager().clearSourceContent();
    }

    public static void output(boolean output) {
        AnnotationProgram.output = output;
    }

    public static synchronized void addFurtherAnnotateFunction(String annotationFileName, BiFunction<StandardDecompositionSV, IRecord, Boolean> furtherOverlapFunction) {
        furthAnnotateFunctionList.put(annotationFileName, furtherOverlapFunction);
    }

    private static synchronized void registerFunction(SourceManager sourceManager) {
        Set<String> annotationFileNameList = furthAnnotateFunctionList.keySet();
        for (String annotationFileName : annotationFileNameList) {
            Source sourceByFile = sourceManager.getSourceByFile(annotationFileName);
            if (sourceByFile == null) {
                throw new UnsupportedOperationException("The annotation file, named " + annotationFileName + " , is not registered.");
            }
            sourceByFile.setFurtherOverlap(furthAnnotateFunctionList.get(annotationFileName));
        }
    }

    @Override
    protected void onPrepare(CommandParser parser) {
        parser.addRule(commandOptions -> !(commandOptions.passed("--control-dir") && commandOptions.passed("-dir")));
    }
}
