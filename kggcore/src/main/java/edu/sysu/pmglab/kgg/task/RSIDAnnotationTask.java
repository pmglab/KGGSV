package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.annotation.database.DataBaseFactory;
import edu.sysu.pmglab.annotation.database.DatabaseDescription;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.meta.ECCOptionUtils;
import edu.sysu.pmglab.ecc.record.BoxRecord;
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
import edu.sysu.pmglab.gecc.toolkit.annotator.SequentialDatabase;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.io.livefile.FileType;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.Utility;
import edu.sysu.pmglab.kgg.option.AnnotationOptions;

import java.io.File;
import java.io.IOException;
import java.util.Optional;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;


public class RSIDAnnotationTask implements ITask {
    /**
     * 输出文件
     */
    File outputFile;
    AnnotationOptions annotationOptions;
    int threadNum;

    /**
     * 使用频率数据库进行过滤
     *
     * @param outputDir 输出数据文件夹, 由上层任务决定
     */
    public RSIDAnnotationTask(AnnotationOptions annotationOptions, File outputDir, boolean makeDir, int threadNum) {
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

        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), digest());
        Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);


        if (updatedVariantSet || !this.outputFile.exists() || !outputPathOpt.isPresent()) {
            Annotator annotator;


            boolean removeNoRSID = annotationOptions.removeNoRSID;
            // 调用其他数据库注释
            ECCTable inputManager = new ECCTable(inputFile);
            annotator = Annotator.setInput(new GECCInputOption(inputManager, false, true))
                    .setOutput(new GECCOutputOption(this.outputFile).addFields(inputManager.getFields()).
                            addMetas(inputManager.getMetas()).addOptions(ECCOptionUtils.exclude(inputManager.getOptions(),
                                    VariantPlugin.INDEXER.getName())));

            FieldSchema annotatedFreqFields = new FieldSchema();
            int usedThreadNum = threadNum;
            for (DatabaseDescription databaseDescription : annotationOptions.rsidDatabase) {
                LiveFile orgPath = databaseDescription.getPath();
                Database<?, Variant> database = DataBaseFactory.instanceOf(databaseDescription);
                if (databaseDescription.getPath().type() == FileType.HTTP) {
                    usedThreadNum = 1;
                }
                //to make the digest consistent
                databaseDescription.setPath(orgPath);
                annotator.addDatabase(database);
                annotatedFreqFields.addFields(database.getFields());
            }

            if (removeNoRSID) {
                annotator.addDatabase(new SequentialDatabase<Variant>() {
                    @Override
                    public boolean annotate(DList<BoxRecord> resources, long pointer, Variant variant) {
                        String rsID = variant.getProperty("ID");
                        return rsID != null && !rsID.isEmpty();
                    }
                });
            }
            // KggAppRuntime.GlobalLogger.info("\n{}", annotator);
            annotator.submit(usedThreadNum);

            inputManager = new ECCTable(inputFile);
            ECCTable outputManager = new ECCTable(this.outputFile);

            if (removeNoRSID) {
                KggAppRuntime.GlobalLogger.info("{} out of {} variants without RSIDs  are retained and annotated.", outputManager.numOfRecords(), inputManager.numOfRecords());
            } else {
                KggAppRuntime.GlobalLogger.info("{} variants are annotated with expression values.", outputManager.numOfRecords());
            }

            completeTaskResult.setOutputPath(this.outputFile.getCanonicalPath());
            globalTaskTracker().recordTaskCompletion(completeTaskResult);
            context.put("UpdatedBaseVariantSet", true);
        } else {
//            KggAppRuntime.GlobalLogger.info("{} variants are annotated with allele frequencies.", ECCTable.load(this.outputFile).numOfRecords());
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
        }
        context.put("AnnotationBaseVariantFile", this.outputFile);
    }

    public String digest() throws IOException {
        StringBuilder dbCodes = new StringBuilder();
        for (DatabaseDescription dd : annotationOptions.expDatabase) {
            dbCodes.append(dd.toString());
            dbCodes.append(";");
        }

        StringBuilder sb = new StringBuilder();
        sb.append(dbCodes).append("|");
        sb.append(annotationOptions.expRange == null ? "." : annotationOptions.expRange.toString());
        return ITrack.digest(sb.toString());
    }
}