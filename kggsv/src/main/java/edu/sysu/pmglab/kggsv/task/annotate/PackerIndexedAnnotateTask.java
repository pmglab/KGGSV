package edu.sysu.pmglab.kggsv.task.annotate;

import edu.sysu.pmglab.easytools.container.sv.SDFManager;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.*;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.sdfa.annotation.preprocess.ConfigInput;
import edu.sysu.pmglab.sdfa.annotation.source.SourceManager;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;
import edu.sysu.pmglab.kggsv.Utility;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;

import java.io.File;
import java.io.IOException;
import java.util.Optional;

/**
 * @author Wenjie Peng
 * @create 2025-10-22 16:52
 * @description
 */
public class PackerIndexedAnnotateTask implements ITask {
    int threads;
    File outputDirPath;

    File annotatedConfigFile;
    File annotatedPackerFile;

    public PackerIndexedAnnotateTask(File workspace, GeneralIOOptions generalIOOptions, boolean mkdir) {
        this.threads = generalIOOptions.runtimeGroup.threads;
        if (mkdir) {
            outputDirPath = FileUtils.getSubFile(workspace, this.getClass().getSimpleName());
            outputDirPath.mkdirs();
        }
        this.annotatedConfigFile = generalIOOptions.getAnnotationGroup().refResourcesConfig;
        this.annotatedPackerFile = FileUtils.getSubFile(outputDirPath, "sv.base.hg38.pack");
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        //region: add a skipped route TODO
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        if (updatedVariantSet == null) {
            updatedVariantSet = false;
        }
        File inputPackerFile = context.cast("AnnotationBaseVariantSet");
        LiveFile packIndexFile=context.cast("AnnotationBaseVariantSetIndex");
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(
                this.getClass().getName(),
                Utility.MD5File(inputPackerFile,packIndexFile),
                digest()
        );

        Optional<File> outputPathOpt = KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> annotatedPackerFile = file);
        if (!updatedVariantSet && outputPathOpt.isPresent() && this.annotatedPackerFile.exists()) {
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
            context.put("AnnotationBaseVariantSet", this.annotatedPackerFile);
            return;
        }
        if (outputPathOpt.isEmpty() && this.annotatedPackerFile.exists()) {
            File annotationPath = FileUtils.getSubFile(outputDirPath, "annotation");

            FileUtils.delete(annotationPath);
            FileUtils.delete(this.annotatedPackerFile);
        }
        //endregion
        Workflow workflow = new Workflow(threads);

        // this task can't skip
        try {
            DList<Pipeline> pipelines = new ConfigInput(outputDirPath, LiveFile.of(annotatedConfigFile.getAbsolutePath()))
                    .annotationResourcePrepareTasks();
            for (Pipeline pipeline : pipelines) {
                workflow.addTask(pipeline);
            }
            workflow.execute();
            workflow.clearTasks();
            context.put("RefGenomeLoad", true);
        } catch (IOException e) {
            throw new IOException(e);
//            throw new UnsupportedOperationException("Encounter errors when parsing annotation config file.");
        }
        SourceManager sourceManager = SourceManager.getManager();
        ITask[] loadTasks = sourceManager.loadSource().toArray(new ITask[0]);
        for (ITask task : loadTasks) {
            workflow.addTask(task);
        }
        workflow.execute();
        workflow.clearTasks();


        // prepare SDF file: put SDF file in an order list
        SDFManager sdsvManager;
        try {
            sdsvManager = SDFManager.loadFromPacker(new Packer().unpack(LiveFile.of(inputPackerFile.getCanonicalPath()),LiveFile.exists(inputPackerFile + ".pix") ? LiveFile.of(inputPackerFile + ".pix") : null))
                    .setOutputDir(outputDirPath)
                    .setReadOption(SDFReaderMode.ANNOTATION)
                    .initAnnotationOutputDir();
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
        DList<Pipeline> pipelines = sdsvManager.parseToSDFFileTask();
        for (int i = 0; i < pipelines.size(); i++) {
            workflow.addTask(pipelines.get(i));
        }
        workflow.execute();
        workflow.clearTasks();
        LogBackOptions.getRootLogger().info("Start indexed annotation:");

        // 初始化 SDFManager 的 annotated packer file
        sdsvManager.setAnnotatedPackerFile(annotatedPackerFile.getCanonicalPath());

        // 恢复为完全使用 IndexedAnnotation 单例的原始实现，确保完全一致
        IndexedAnnotation indexedAnnotation = IndexedAnnotation.getInstance();
        indexedAnnotation.setThreads(threads);
        indexedAnnotation.setAnnotatedPackerFile(annotatedPackerFile.getCanonicalPath());

        int index = 0;
        while (true) {
            DList<ITask> tasks = indexedAnnotation.loadTasks(index++);
            // 关键修复：直接添加任务，不使用 Pipeline 包装，确保与原版完全一致
            // 原始实现（AnnotationProgram.java）直接添加任务，不使用 Pipeline 包装
            if (tasks != null) {
                for (ITask task : tasks) {
                    workflow.addTask(task);
                }
            }
            workflow.execute();
            workflow.clearTasks();

            if (!indexedAnnotation.isFinish()) {
                DList<ITask> annotateTasks = indexedAnnotation.annotateTasks();
                if (annotateTasks != null) {
                    for (ITask task : annotateTasks) {
                        workflow.addTask(task);
                    }
                }
                workflow.execute();
                workflow.clearTasks();

                DList<ITask> writeTasks = indexedAnnotation.writeTasks();
                if (writeTasks != null) {
                    for (ITask task : writeTasks) {
                        workflow.addTask(task);
                    }
                }
                workflow.execute();
                workflow.clearTasks();
                continue;
            }
            break;
        }
        completeTaskResult.setOutputPath(this.annotatedPackerFile);
        KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResult);
        context.put("UpdatedBaseVariantSet", true);
        context.put("AnnotationBaseVariantSet", this.annotatedPackerFile);
    }

    private String digest() throws IOException {
        StringBuilder sb = new StringBuilder();
        sb.append("|");
        sb.append(annotatedConfigFile.getCanonicalPath());
        sb.append("|");
        sb.append(annotatedConfigFile.length());
        sb.append("|");
        sb.append(annotatedConfigFile.lastModified());
        return ITrack.digest(sb.toString());
    }
}
