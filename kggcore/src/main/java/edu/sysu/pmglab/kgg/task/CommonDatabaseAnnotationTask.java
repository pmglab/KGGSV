package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.function.filter.Filter;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.annotation.database.DataBaseFactory;
import edu.sysu.pmglab.annotation.database.DatabaseDescription;
import edu.sysu.pmglab.annotation.database.IntervalDatabaseDescription;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.meta.ECCOptionUtils;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.GECCOutputOption;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.toolkit.annotator.Annotator;
import edu.sysu.pmglab.gecc.toolkit.annotator.Database;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.FileType;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.Utility;
import edu.sysu.pmglab.kgg.option.AnnotationOptions;
import edu.sysu.pmglab.progressbar.ProgressBar;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.Optional;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;


/**
 * 公共数据库注释
 */
public class CommonDatabaseAnnotationTask implements ITask {
    /**
     * 输出文件
     */
    File outputFile;
    AnnotationOptions annotationOptions;
    int threadNum;

    /**
     * 构造器方法
     *
     * @param outputDir 输出数据文件夹, 由上层任务决定
     */
    public CommonDatabaseAnnotationTask(AnnotationOptions annotationOptions, File outputDir, boolean makeDir, int threadNum) throws IOException {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName());
        this.annotationOptions = annotationOptions;
        this.threadNum = threadNum;
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        File inputFile = context.cast("AnnotationBaseVariantFile");
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        if (updatedVariantSet == null) {
            updatedVariantSet = false;
        }
        int usedThreadNum = threadNum;
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), digest());
        Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);

        if (updatedVariantSet || !this.outputFile.exists() || !outputPathOpt.isPresent()) {
            DatabaseDescription[] databaseDescriptions = annotationOptions.varAnnotDatabase;
            IntervalDatabaseDescription[] epigeneDatabaseDescriptions = annotationOptions.epigeneAnnotDatabase;
            if ((databaseDescriptions != null && databaseDescriptions.length > 0) ||
                    (epigeneDatabaseDescriptions != null && epigeneDatabaseDescriptions.length > 0)) {
                ECCTable input = new ECCTable(inputFile);
                ProgressBar progressBar = new ProgressBar.Builder().setTextRenderer("Processed", "variants").setInitialMax(input.numOfRecords()).start();

                Annotator annotator = Annotator.setInput(new GECCInputOption(input, false, true))
                        .setOutput(new GECCOutputOption(outputFile)

                                .addFields(input.getFields()).
                                addMetas(input.getMetas()).addOptions(ECCOptionUtils.exclude(input.getOptions(),
                                        VariantPlugin.INDEXER.getName())), new Filter<Variant>() {
                            @Override
                            public boolean filter(Variant variant) {
                                progressBar.step(1);
                                return true;
                            }
                        });

                if (databaseDescriptions != null) {
                    for (DatabaseDescription databaseDescription : databaseDescriptions) {
                        LiveFile orgPath = databaseDescription.getPath();
                        Database<?, Variant> database = DataBaseFactory.instanceOf(databaseDescription);
                        if (databaseDescription.getPath().type() == FileType.HTTP) {
                            usedThreadNum = 1;
                        }
                        //to make the digest consistent
                        databaseDescription.setPath(orgPath);
                        annotator.addDatabase(database);
                    }
                }
                if (epigeneDatabaseDescriptions != null) {
                    for (IntervalDatabaseDescription databaseDescription : epigeneDatabaseDescriptions) {
                        Database<?, Variant> database = DataBaseFactory.instanceOfBED(databaseDescription);
                        annotator.addDatabase(database);
                    }
                }

                annotator.submit(usedThreadNum);
                progressBar.close();
                ECCTable manager = new ECCTable(outputFile);
                KggAppRuntime.GlobalLogger.info("{} variants are annotated with common databases.", manager.numOfRecords());
            } else {
                if (outputFile.exists()) {
                    outputFile.delete();
                }
                Files.copy(inputFile.toPath(), outputFile.toPath());
            }
            context.put("UpdatedBaseVariantSet", true);
            completeTaskResult.setOutputPath(this.outputFile.getCanonicalPath());
            globalTaskTracker().recordTaskCompletion(completeTaskResult);

        } else {
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
        }
        context.put("AnnotationBaseVariantFile", this.outputFile);
    }


    private String digest() {
        StringBuilder dbCodes = new StringBuilder();
        for (DatabaseDescription dd : annotationOptions.varAnnotDatabase) {
            dbCodes.append(dd.toString());
            dbCodes.append(";");
        }

        for (IntervalDatabaseDescription dd : annotationOptions.epigeneAnnotDatabase) {
            dbCodes.append(dd.toString());
            dbCodes.append(";");
        }

        return ITrack.digest(dbCodes.toString());
    }
}
