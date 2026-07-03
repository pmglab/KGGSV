package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.annotation.database.DataBaseFactory;
import edu.sysu.pmglab.annotation.database.DatabaseDescription;
import edu.sysu.pmglab.container.interval.FloatInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.field.FieldMeta;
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
import edu.sysu.pmglab.io.livefile.FileType;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.Utility;
import edu.sysu.pmglab.kgg.option.AnnotationOptions;
import edu.sysu.pmglab.progressbar.MultiProgressBar;
import edu.sysu.pmglab.progressbar.TextProgressRenderers;

import java.io.File;
import java.io.IOException;
import java.util.Optional;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;


/**
 * 使用频率数据库进行注释, 并执行过滤
 */
public class FreqDBAnnotationTask implements ITask {
    /**
     * 输出文件
     */
    File outputFile;
    boolean forceNotFilterByFreq;
    AnnotationOptions annotationOptions;
    int threadNum;

    /**
     * 使用频率数据库进行过滤
     *
     * @param outputDir 输出数据文件夹, 由上层任务决定
     */
    public FreqDBAnnotationTask(AnnotationOptions annotationOptions, File outputDir, boolean forceNotFilterByFreq, boolean makeDir, int threadNum) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName());
        this.forceNotFilterByFreq = forceNotFilterByFreq;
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
            //   if (updatedVariantSet || !this.outputFile.exists()) {
            Annotator annotator;
            FloatInterval mafCut = annotationOptions.dbMaf;
            FloatInterval altFreqCut = annotationOptions.dbAf;
            boolean[] includeFreqCutZero = new boolean[]{false, false};
            boolean doMafCut, doAltFreqCut;
            if (mafCut != null) {
                if (mafCut.start() == 0) {
                    includeFreqCutZero[0] = true;
                }
                doMafCut = mafCut.start() > 0 || mafCut.end() < 1;
            } else {
                doMafCut = false;
            }
            //when zero boundary is set, we have to consider NA freq of variants
            if (altFreqCut != null) {
                if (altFreqCut.start() == 0) {
                    includeFreqCutZero[1] = true;
                }
                doAltFreqCut = altFreqCut.start() > 0 || altFreqCut.end() < 1;
            } else {
                doAltFreqCut = false;
            }
            // 调用其他数据库注释

            ECCTable inputManager = new ECCTable(inputFile);

            DatabaseDescription[] databaseDescriptions = annotationOptions.freqDatabase;
            int usedThreadNum = threadNum;
            GECCOutputOption outputOption = new GECCOutputOption(outputFile).addFields(inputManager.getFields()).addMetas(inputManager.getMetas()).addOptions(ECCOptionUtils.exclude(inputManager.getOptions(), VariantPlugin.INDEXER.getName()));
            annotator = Annotator.setInput(new GECCInputOption(inputManager, false, true)).setOutput(outputOption);
            FieldSchema annotatedFreqFields = new FieldSchema();
            for (DatabaseDescription databaseDescription : databaseDescriptions) {
                LiveFile orgPath = databaseDescription.getPath();
                Database<?, Variant> database = DataBaseFactory.instanceOf(databaseDescription);
                if (databaseDescription.getPath().type() == FileType.HTTP) {
                    usedThreadNum = 1;
                }
                //to make the digest consistent
                // databaseDescription.setPath(orgPath);

                annotator.addDatabase(database);
                assert database != null;
                annotatedFreqFields.addFields(database.getFields());
            }

            annotator.submit(usedThreadNum);


            if (!forceNotFilterByFreq) {
                MultiProgressBar bar = new MultiProgressBar.Builder().setRenderers(new TextProgressRenderers().add("Input", "variants").add("Output", "variants")).start();
                inputManager=new ECCTable(outputFile);
                GECCOutputOption outputOption0 = new GECCOutputOption(outputFile).addFields(inputManager.getFields()).addMetas(inputManager.getMetas()).addOptions(ECCOptionUtils.exclude(inputManager.getOptions(), VariantPlugin.INDEXER.getName()));

                annotator = Annotator.setInput(new GECCInputOption(outputFile, false, true)).setOutput(outputOption0);
                annotator.addDatabase(new SequentialDatabase<Variant>() {
                    @Override
                    public boolean annotate(DList<BoxRecord> resources, long pointer, Variant variant) {
                        bar.step(1, 0);

                        if (mafCut == null && altFreqCut == null) {
                            return true;
                        }

                        for (FieldMeta ccfField : annotatedFreqFields) {
                            if (variant.getProperty(ccfField.fullName()) == null) {
                                continue;
                            }

                            float variantAF = variant.getProperty(ccfField.fullName());

                            if (Float.isNaN(variantAF)) {
                                if (includeFreqCutZero[0] || includeFreqCutZero[1]) {
                                    return true;
                                }
                            }

                            //require all frequencies in each cohort to meet the range
                            if (altFreqCut != null && !altFreqCut.contains(variantAF)) {
                                return false;
                            }

                            if (mafCut != null && !mafCut.contains(Math.min(variantAF, 1 - variantAF))) {
                                return false;
                            }
                        }
                        bar.step(0, 1);
                        return true;
                    }
                });
                annotator.submit(usedThreadNum);
                bar.close();
            }

            ECCTable manager = new ECCTable(outputFile);
            if (!forceNotFilterByFreq) {
                if (doMafCut) {
                    KggAppRuntime.GlobalLogger.info("{} out of {} variants with minor allele frequencies {} are retained and annotated.", manager.numOfRecords(), new ECCTable(inputFile).numOfRecords(), mafCut);
                }
                if (doAltFreqCut) {
                    KggAppRuntime.GlobalLogger.info("{} out of {} variants with alternative allele frequencies {} are retained and annotated.", manager.numOfRecords(), new ECCTable(inputFile).numOfRecords(), altFreqCut);
                }
            } else {
                KggAppRuntime.GlobalLogger.info("{} variants are annotated with allele frequencies.", manager.numOfRecords());
            }
            completeTaskResult.setOutputPath(this.outputFile.getCanonicalPath());
            globalTaskTracker().recordTaskCompletion(completeTaskResult);
            context.put("UpdatedBaseVariantSet", true);

        } else {
            //KggAppRuntime.GlobalLogger.info("{} variants are annotated with allele frequencies.", ECCTable.load(this.outputFile).numOfRecords());
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
        }
        context.put("AnnotationBaseVariantFile", this.outputFile);

    }

    public String digest() throws IOException {
        DatabaseDescription[] databaseDescriptions = annotationOptions.freqDatabase;
        StringBuilder dbCodes = new StringBuilder();
        for (DatabaseDescription dd : databaseDescriptions) {
            dbCodes.append(dd.toString());
            dbCodes.append(";");
        }
        StringBuilder sb = new StringBuilder();

        sb.append(dbCodes).append("|");
        sb.append(annotationOptions.dbAf.toString()).append("|");
        sb.append(annotationOptions.dbMaf.toString());
        return ITrack.digest(sb.toString());
    }
}
