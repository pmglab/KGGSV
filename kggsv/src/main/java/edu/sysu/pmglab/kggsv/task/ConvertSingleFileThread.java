package edu.sysu.pmglab.kggsv.task;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kggsv.io.InputType;
import edu.sysu.pmglab.kggsv.io.sv.GlobalFilterSummaryInConverter;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.kggsv.setting.SVFileOption;

import java.io.File;
import java.io.IOException;
import java.util.Optional;


/**
 * @author Wenjie Peng
 * @create 2025-11-27 19:58
 * @description
 */
public class ConvertSingleFileThread implements ITask {

    File outputDir;
    String parameterMD5;
    InputType inputType;
    RefGenomeVersion refG;
    RefGenomeVersion globalAnnotationGenomeVersion;


    SVFileOption.SVFileInstance fileInstance;

    public ConvertSingleFileThread(File outputDir, String parameterMD5,
                                   InputType inputType, RefGenomeVersion refG,
                                   RefGenomeVersion globalAnnotationGenomeVersion,
                                   SVFileOption.SVFileInstance fileInstance) {
        this.refG = refG;
        this.outputDir = outputDir;
        this.inputType = inputType;
        this.parameterMD5 = parameterMD5;
        this.fileInstance = fileInstance;
        this.globalAnnotationGenomeVersion = globalAnnotationGenomeVersion;
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        LiveFile file = fileInstance.getFile();
        String outputFileName = replaceFileName(file.path()); // Assuming BasicStatInFile.replaceFileName is a static helper
        File outputFile = FileUtils.changeExtension(new File(outputDir, new File(outputFileName).getName()), ".sdf", ".vcf", ".gz", ".bgz", ".vcf.gz", ".vcf.bgz");
        GlobalFilterSummaryInConverter globalFilterSummaryInConverter = GlobalFilterSummaryInConverter.getInstance();
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(
                this.getClass().getName(),
                // Recalculate or pass if already computed
                ITrack.digest(file.path(),file.lastModified(), file.size()),
                this.parameterMD5
        );

        Optional<File> outputPathOpt = check(completeTaskResult);

        if (outputPathOpt != null && outputPathOpt.isPresent() && outputPathOpt.get().exists()) {
            // Task already completed, skip conversion
            outputFile = outputPathOpt.get();
            SDFReader sdfReader = new SDFReader(LiveFile.of(outputFile.getAbsolutePath()));
            sdfReader.close();
            globalFilterSummaryInConverter.addSDFReader(sdfReader);
            KggAppRuntime.GlobalLogger.info("Skipping conversion for {}: already processed and found at {}.", file, outputFile.getAbsolutePath());
            return;
        }

        DList<SDFReader> sdfReaderList = inputType.getConverter().convert(file, outputDir);
        globalFilterSummaryInConverter.addSDFReaders(sdfReaderList);
        globalFilterSummaryInConverter.stepInProgress();
        completeTaskResult.setOutputPath(outputFile);
        track(completeTaskResult);
        completeTaskResult.setOutputPath(outputFile);

    }

    private static String replaceFileName(String fileName) {
        return fileName.replaceAll("hg19", "hg38").replaceAll("hg18", "hg38").replaceAll("hg36", "hg38").replaceAll("GRCh37", "hg38");
    }

    private static synchronized Optional<File> check(TaskTracker.TaskResult completeTaskResult) throws IOException {
        if (completeTaskResult == null || completeTaskResult.getOutputPath() == null || !FileUtils.exists(completeTaskResult.getOutputPath())) {
            return Optional.empty();
        }
        return  KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);
    }

    private static synchronized void track(TaskTracker.TaskResult completeTaskResult) throws IOException {
        if (completeTaskResult == null) {
            return;
        }
        KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResult);
    }
}