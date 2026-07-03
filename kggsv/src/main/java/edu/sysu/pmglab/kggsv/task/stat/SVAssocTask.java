package edu.sysu.pmglab.kggsv.task.stat;

import cern.colt.list.DoubleArrayList;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.field.FieldGroupMeta;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.field.IFieldSchema;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.ThreadQueue;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.StatInGECC;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kggsv.Utility;
import edu.sysu.pmglab.kggsv.setting.AssociationOptionSetting;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;
import edu.sysu.pmglab.kggsv.task.GenotypePhenotypeCleaner;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.plot.PValuePainter;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.stat.*;
import gnu.trove.map.hash.TLongDoubleHashMap;

import java.io.File;
import java.io.IOException;
import java.util.*;
import java.util.concurrent.atomic.AtomicInteger;

import static edu.sysu.pmglab.kgg.KggAppRuntime.GlobalLogger;

public class SVAssocTask implements ITask {
    private static final String FIELD_ALLELIC_ASSOC_P = "Allelic_Assoc_P";
    private static final String FIELD_MODEL_TREND_P = "Trend_Model_P";
    private static final String FIELD_MODEL_ALLELIC_P = "Allelic_Model_P";
    private static final String FIELD_MODEL_DOMINANT_P = "Dominant_Model_P";
    private static final String FIELD_MODEL_RECESSIVE_P = "Recessive_Model_P";
    private static final String FIELD_MODEL_GENOTYPIC_P = "Genotypic_Model_P";
    private static final String FIELD_ANOVA_P = "ANOVA_P";
    private static final String FIELD_ANOVA_F = "ANOVA_FStatistic";
    private static final String FIELD_ANOVA_DFB = "ANOVA_DFB";
    private static final String FIELD_ANOVA_DFW = "ANOVA_DFW";
    /**
     * 连续表型方差低于此阈值时跳过该表型（不影响其他表型）。
     */
    private static final double MIN_CONTINUOUS_PHENOTYPE_VARIANCE = 1e-12;
    /**
     * Methods that require a binary (case/control) phenotype.
     */
    private static final Set<String> BINARY_PHENOTYPE_METHODS = Set.of(
            "logistic-add", "logistic-dom", "logistic-rec", "tlogistic",
            "allelic", "model-gen", "model-trend", "model-dom", "model-rec", "model-all"
    );
    /**
     * 慢路径 / 阈值回归：每 worker 线程各一份，可跨表型复用。
     */
    private static final ThreadLocal<LogisticRegressionGty> LOGISTIC_SLOW =
            ThreadLocal.withInitial(LogisticRegressionGty::new);
    private static final ThreadLocal<LinearRegressionGty> LINEAR_SLOW =
            ThreadLocal.withInitial(LinearRegressionGty::new);
    private static final ThreadLocal<Logistic1ThresholdEstimator> LOGISTIC_THRESHOLD =
            ThreadLocal.withInitial(Logistic1ThresholdEstimator::new);
    private static final ThreadLocal<Linear1ThresholdEstimator> LINEAR_THRESHOLD =
            ThreadLocal.withInitial(Linear1ThresholdEstimator::new);
    private static final ThreadLocal<WorkerBuffers> WORKER_BUFFERS = ThreadLocal.withInitial(WorkerBuffers::new);
    private final AssociationOptionSetting AssociationOptionSetting;
    private final GeneralIOOptions generalIOOptions;
    double pCut;
    private File outputFile;

    public SVAssocTask(File outputDir, GeneralIOOptions generalIOOptions, AssociationOptionSetting AssociationOptionSetting, double pCut, boolean makeDir) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.AssociationOptionSetting = AssociationOptionSetting;
        this.generalIOOptions = generalIOOptions;
        this.outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName());
        this.pCut = pCut;
    }

    private static int countValidSubjects(double[] geno, double[] phenotypes) {
        int count = 0;
        for (int i = 0; i < geno.length; i++) {
            if (!Double.isNaN(geno[i]) && (phenotypes == null || !Double.isNaN(phenotypes[i]))) {
                count++;
            }
        }
        return count;
    }

    private static boolean hasActivePhenotype(boolean[] skippedPhenotypes) {
        for (boolean skipped : skippedPhenotypes) {
            if (!skipped) return true;
        }
        return false;
    }

    private static double phenotypeVariance(float[] values) {
        double mean = Summary.mean(values);
        double var = 0;
        int num = 0;
        for (float v : values) {
            if (Float.isNaN(v)) continue;
            double delta = v - mean;
            var += delta * delta;
            num++;
        }
        return num > 1 ? var / (num - 1) : 0;
    }

    private static void validateBinaryPhenotypeMethods(String[] phenotypeNames, boolean[] binaryPhenotypes, Set<String> methodsNames) {
        Set<String> requested = new HashSet<>();
        for (String method : methodsNames) {
            if (BINARY_PHENOTYPE_METHODS.contains(method)) requested.add(method);
        }
        if (requested.isEmpty()) return;

        for (int i = 0; i < phenotypeNames.length; i++) {
            if (!binaryPhenotypes[i]) {
                throw new RuntimeException(
                        "Association method(s) " + requested + " require a binary phenotype, but '"
                                + phenotypeNames[i]
                                + "' is not binary (more than two distinct values after QC). "
                                + "Use linear-add/linear-dom/tlinear/anova for quantitative traits, "
                                + "or recode the phenotype to case/control.");
            }
        }
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        File inputFile = context.cast("AnnotationBaseVariantSet");
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), digest());
        Optional<File> outputPathOpt = KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);
        if (updatedVariantSet != null && !updatedVariantSet && outputPathOpt.isPresent() && this.outputFile.exists()) {
            context.put("UpdatedBaseVariantSet", false);
            context.put("AnnotationBaseVariantSet", this.outputFile);
            return;
        }

        LogBackOptions.getRootLogger().info("Start SV Association");
        ECCTable eccTable = new ECCTable(LiveFile.of(inputFile.getAbsolutePath()));

        // 结构优化：数据清洗和预处理
        IntDList packIndivIndexesInPed = context.cast("packIndivIndexesInPed");
        List<String> phenotypeNameList = GlobalPedIndividuals.getPhenotypeNames();
        if (phenotypeNameList == null || phenotypeNameList.isEmpty()) {
            // no pedigree file or no phenotype columns configured
            return;
        }
        final String[] phenotypeNames = phenotypeNameList.toArray(new String[0]);

        GenotypePhenotypeCleaner dataCleaner = new GenotypePhenotypeCleaner(packIndivIndexesInPed, generalIOOptions, AssociationOptionSetting);
        dataCleaner.prepareData();

        final IntDList effectiveECCSampleIds = dataCleaner.getEffectiveECCSampleIds();
        final float[][] allPhenotype = dataCleaner.getPhenotypes();
        final double[][] combinedCov = dataCleaner.getCovariates();
        final boolean[] binaryPhenotypes = new boolean[phenotypeNames.length];
        final double[] binaryCaseValue = new double[phenotypeNames.length];
        for (int i = 0; i < phenotypeNames.length; i++) {
            binaryPhenotypes[i] = GlobalPedIndividuals.isBinaryPhenotypes(i);
            if (binaryPhenotypes[i]) {
                double min = Double.POSITIVE_INFINITY;
                double max = Double.NEGATIVE_INFINITY;
                for (float value : allPhenotype[i]) {
                    if (Float.isNaN(value)) {
                        continue;
                    }
                    min = Math.min(min, value);
                    max = Math.max(max, value);
                }
                binaryCaseValue[i] = Double.isFinite(max) ? max : 1.0;
            } else {
                binaryCaseValue[i] = Double.NaN;
            }
        }

        final boolean[] skippedPhenotypes = new boolean[phenotypeNames.length];
        for (int i = 0; i < allPhenotype.length; i++) {
            if (binaryPhenotypes[i]) {
                continue;
            }
            double var = phenotypeVariance(allPhenotype[i]);
            if (!Double.isFinite(var) || var <= MIN_CONTINUOUS_PHENOTYPE_VARIANCE) {
                skippedPhenotypes[i] = true;
                GlobalLogger.warn(
                        "Warning: The variance of continuous phenotype '{}' is zero or near-zero ({}). Skipping association tests for this phenotype only.",
                        phenotypeNames[i], var);
            }
        }

        int subjectNumber = effectiveECCSampleIds.size();
        if (subjectNumber == 0) {
            GlobalLogger.warn("Warning: No effective samples found after filtering. Skipping association tests.");
            return;
        }

        final Set<String> methodsNames = new HashSet<>(Arrays.asList(AssociationOptionSetting.getAssociationMethod()));
        validateBinaryPhenotypeMethods(phenotypeNames, binaryPhenotypes, methodsNames);
        final boolean useInteraction = AssociationOptionSetting.isUseInter();
        final int[] interaction = AssociationOptionSetting.getInteractionParameters();

        int covCols = (combinedCov != null && combinedCov.length > 0 && combinedCov[0] != null) ? combinedCov[0].length : 0;
        int interactCols = (interaction != null && interaction.length > 0) ? interaction.length : covCols;

        try {
            String[] ignoredFields = new String[]{"GENOTYPE@genotype", "GENOTYPE@metrics", "VCF_FIELD@info"};
            Set<String> ignoredFieldSet = new HashSet<>(Arrays.asList(ignoredFields));

            IFieldSchema readFields0 = eccTable.getFields();
            FieldSchema readFields1 = new FieldSchema();
            for (FieldMeta fieldMeta : readFields0) {
                if (ignoredFieldSet.contains(fieldMeta.fullName())) {
                    continue;
                }
                readFields1.addField(fieldMeta);
            }
            int threadNum = generalIOOptions.runtimeGroup.threads;
            DList<ECCReader> readers = new ECCInputOption(eccTable, true).instance().part(threadNum);
            ECCWriter writers = createECCWriter(readFields1, phenotypeNames, methodsNames, readers.size());
            writers.addOptions(eccTable.getOptions());
            writers.addMetas(eccTable.getMetas());
            DoubleArrayList[] svPValues = new DoubleArrayList[phenotypeNames.length];
            for (int i = 0; i < svPValues.length; i++) {
                svPValues[i] = new DoubleArrayList();
            }
            TLongDoubleHashMap[] cctPByRow = new TLongDoubleHashMap[phenotypeNames.length];
            String[] cctPColumnNames = new String[phenotypeNames.length];
            FieldSchema cctPColumns = new FieldSchema();
            for (int i = 0; i < phenotypeNames.length; i++) {
                cctPByRow[i] = new TLongDoubleHashMap();
                cctPColumnNames[i] = phenotypeNames[i] + "_Assoc@CCT_P";
                cctPColumns.addField(FieldMeta.of(cctPColumnNames[i], FieldType.float64));
            }
            final TLongDoubleHashMap[] finalCctPByRow = cctPByRow;

            ThreadQueue threadPool = new ThreadQueue(readers.size());
            ProgressBar progressBar = new ProgressBar.Builder().setInitialMax(eccTable.numOfRecords()).setBarRenderer("SV Assoc", "SV").start();
            AtomicInteger invalidSVNum = new AtomicInteger(0);
            AtomicInteger noVarianceSVNum = new AtomicInteger(0);
            AtomicInteger addVarianceBelowThresholdSVNum = new AtomicInteger(0);
            AtomicInteger domVarianceBelowThresholdSVNum = new AtomicInteger(0);
            AtomicInteger addVarianceNaNSVNum = new AtomicInteger(0);
            AtomicInteger domVarianceNaNSVNum = new AtomicInteger(0);
            AtomicInteger noApplicableModelSVNum = new AtomicInteger(0);
            AtomicInteger nanCCTPCount = new AtomicInteger(0);
            AtomicInteger filteredByPCutVariantNum = new AtomicInteger(0);
            AtomicInteger testedVariantNum = new AtomicInteger(0);
            double minAltProportion = 0.001;
            int minCellSampleNum = (int) (minAltProportion * subjectNumber);
            final double minDosageVarianceThreshold = 0;

            final boolean needsAddModel = methodsNames.contains("logistic-add") || methodsNames.contains("linear-add") || methodsNames.contains("tlinear") || methodsNames.contains("tlogistic");
            final boolean needsDomModel = methodsNames.contains("logistic-dom") || methodsNames.contains("linear-dom");
            final boolean needsAllelic = methodsNames.contains("allelic");
            final boolean needsModelGen = methodsNames.contains("model-gen");
            final boolean needsModelTrend = methodsNames.contains("model-trend");
            final boolean needsModelDom = methodsNames.contains("model-dom");
            final boolean needsModelRec = methodsNames.contains("model-rec");
            final boolean needsModelAll = methodsNames.contains("model-all");
            final boolean needsAnova = methodsNames.contains("anova");
            final boolean needsAssocModel = needsAllelic || needsModelGen || needsModelTrend || needsModelDom || needsModelRec || needsModelAll;
            final boolean needLinearFast = methodsNames.contains("linear-add") || methodsNames.contains("linear-dom");
            final boolean needLogisticFast = methodsNames.contains("logistic-add") || methodsNames.contains("logistic-dom");
            /** additive 剂量：回归 add 模型、assoc 列联、ANOVA 均需要 */
            final boolean needsAddDosage = needsAddModel || needsAssocModel || needsAnova;
            /** dominant 剂量：仅 dom 回归需要 */
            final boolean needsDomDosage = needsDomModel;
            /** 整数基因型分箱：仅 assoc 列联模型需要 */
            final boolean needsGtyCatAdd = needsAssocModel;
            final boolean[] finalSkippedPhenotypes = skippedPhenotypes;

            for (int readerIndex = 0; readerIndex < readers.size(); readerIndex++) {
                int finalReaderIndex = readerIndex;
                DoubleArrayList[] finalSvPValues = svPValues;

                threadPool.addTask((status1, context1) -> {
                    WorkerBuffers buffers = WORKER_BUFFERS.get();
                    buffers.ensureCapacity(subjectNumber, interactCols, needsAddDosage, needsDomDosage, needsGtyCatAdd);

                    // =========================================================
                    // 【高级无锁并行优化】：为当前 Worker 线程闭包分配私有 Fast 回归器
                    // 仅在线程任务启动时 preCalculate 一次，不仅避免重复运算，
                    // 而且彻底清除了表型级的锁竞争 (Lock Contention) 瓶颈！
                    // =========================================================
                    LinearRegressionGtyFast[] localLinearFast = needLinearFast ? new LinearRegressionGtyFast[phenotypeNames.length] : null;
                    LogisticRegressionGtyFast[] localLogisticFast = needLogisticFast ? new LogisticRegressionGtyFast[phenotypeNames.length] : null;
                    int minValidForNullModel = covCols + 2;

                    for (int t = 0; t < phenotypeNames.length; t++) {
                        if (finalSkippedPhenotypes[t]) continue;

                        buffers.copyPhenotype(allPhenotype, t);
                        int validCount = GenotypePhenotypeCleaner.countValidPhenotypeValues(allPhenotype[t]);

                        if (needLinearFast && validCount >= minValidForNullModel) {
                            try {
                                localLinearFast[t] = new LinearRegressionGtyFast();
                                localLinearFast[t].preCalculate(buffers.phenotypeRow, combinedCov);
                            } catch (RuntimeException ignored) {
                                localLinearFast[t] = null;
                            }
                        }
                        if (needLogisticFast && binaryPhenotypes[t] && validCount >= minValidForNullModel) {
                            try {
                                localLogisticFast[t] = new LogisticRegressionGtyFast();
                                localLogisticFast[t].preCalculate(buffers.phenotypeRow, combinedCov);
                            } catch (RuntimeException ignored) {
                                localLogisticFast[t] = null;
                            }
                        }
                    }
                    // =========================================================

                    ECCReader reader = readers.get(finalReaderIndex);
                    IRecord recordRead = reader.getRecord();
                    IRecord recordWrite = writers.getRecord();
                    Map<String, ECCReader> gtyReaders = new HashMap<>(16);

                    DoubleDList[] pValuesCCT = new DoubleDList[phenotypeNames.length];
                    for (int t = 0; t < phenotypeNames.length; t++) {
                        pValuesCCT[t] = DoubleDList.init();
                    }

                    double[] rowCCTP = new double[phenotypeNames.length];

                    while (reader.read(recordRead)) {
                        progressBar.step(1);

                        for (FieldMeta fieldMeta : readFields1) {
                            recordWrite.set(fieldMeta, recordRead.get(fieldMeta));
                        }

                        String gtySourcePath = recordRead.get("SOURCE@FILE_ID");
                        long gtySourcePointer = recordRead.get("SOURCE@FILE_POINTER");
                        ECCReader gtyReader = gtyReaders.get(gtySourcePath);
                        if (gtyReader == null) {
                            if (gtySourcePath.endsWith(".pack")) {
                                Packer packer = new Packer().unpack(LiveFile.of(gtySourcePath), LiveFile.of(gtySourcePath + ".pix"));
                                gtyReader = new ECCReader(new ECCTable(packer.get(0)));
                                packer.clear();
                            } else {
                                gtyReader = new ECCReader(new ECCTable(gtySourcePath));
                            }
                            gtyReaders.put(gtySourcePath, gtyReader);
                        }
                        gtyReader.seek(gtySourcePointer);

                        IGenotypes genotypes = FieldType.genotypes.decode(gtyReader.read().get("GENOTYPE", "genotype"));

                        double[] genotypeAddDosage = needsAddDosage ? buffers.addDosage : null;
                        double[] genotypeDomDosage = needsDomDosage ? buffers.domDosage : null;
                        int[] gtyCatAdd = needsGtyCatAdd ? buffers.gtyCatAdd : null;
                        int noZeroIndiv = 0;

                        if (needsGtyCatAdd) {
                            Arrays.fill(buffers.gtyCatAdd, 0, subjectNumber, -1);
                        }

                        for (int j = 0; j < subjectNumber; j++) {
                            double ac = genotypes.get(effectiveECCSampleIds.get(j)).getAC();
                            if (Double.isNaN(ac)) {
                                if (needsAddDosage) {
                                    genotypeAddDosage[j] = Double.NaN;
                                }
                                if (needsDomDosage) {
                                    genotypeDomDosage[j] = Double.NaN;
                                }
                                continue;
                            }
                            if (needsAddDosage) {
                                genotypeAddDosage[j] = ac;
                                if (needsGtyCatAdd) {
                                    if (ac <= 0.5) {
                                        gtyCatAdd[j] = 0;
                                    } else if (ac <= 1.5) {
                                        gtyCatAdd[j] = 1;
                                    } else {
                                        gtyCatAdd[j] = 2;
                                    }
                                }
                            }
                            if (ac != 0) {
                                noZeroIndiv++;
                            }
                            if (needsDomDosage) {
                                genotypeDomDosage[j] = (ac != 0) ? 1 : 0;
                            }
                        }

                        double genotypeAddDosageVar = needsAddDosage ? Summary.var(genotypeAddDosage) : Double.NaN;
                        double genotypeDomDosageVar = needsDomDosage ? Summary.var(genotypeDomDosage) : Double.NaN;
                        boolean addEligible = needsAddDosage
                                && Double.isFinite(genotypeAddDosageVar) && genotypeAddDosageVar >= minDosageVarianceThreshold;
                        boolean domEligible = needsDomDosage
                                && Double.isFinite(genotypeDomDosageVar) && genotypeDomDosageVar >= minDosageVarianceThreshold;
                        int calcTime = 0;

                        if (noZeroIndiv < minCellSampleNum) {
                            for (String phenotypeName : phenotypeNames) {
                                fillPhenotypeNaResults(recordWrite, phenotypeName, methodsNames);
                            }
                            invalidSVNum.addAndGet(1);
                            continue;
                        }

                        for (int t = 0; t < phenotypeNames.length; t++) {
                            pValuesCCT[t].clear();
                            if (finalSkippedPhenotypes[t]) {
                                fillPhenotypeNaResults(recordWrite, phenotypeNames[t], methodsNames);
                            }
                        }

                        // recordWrite 跨 SV 复用：方差不足时未运行的 add/dom 模型须显式写 NaN，避免残留上一条 SV 的结果
                        if (!addEligible && needsAddModel) {
                            for (int t = 0; t < phenotypeNames.length; t++) {
                                if (!finalSkippedPhenotypes[t]) {
                                    fillAddModelNaResults(recordWrite, phenotypeNames[t], methodsNames);
                                }
                            }
                        }
                        if (!domEligible && needsDomModel) {
                            for (int t = 0; t < phenotypeNames.length; t++) {
                                if (!finalSkippedPhenotypes[t]) {
                                    fillDomModelNaResults(recordWrite, phenotypeNames[t], methodsNames);
                                }
                            }
                        }

                        // 性能优化：交互项与转置矩阵提前预计算
                        double[][] fastGtyAdd = null, fastGtyDom = null;
                        if (addEligible) {
                            fastGtyAdd = useInteraction ? jointInteractiveGTY(genotypeAddDosage, combinedCov, interaction, buffers.transposedGtyAdd) : new double[][]{genotypeAddDosage};
                        }
                        if (domEligible) {
                            fastGtyDom = useInteraction ? jointInteractiveGTY(genotypeDomDosage, combinedCov, interaction, buffers.transposedGtyDom) : new double[][]{genotypeDomDosage};
                        }

                        SVModelCache modelCache = new SVModelCache();

                        if (addEligible) {
                            if (methodsNames.contains("logistic-add")) {
                                runLogistic(recordWrite, "LogisticAdd", "add", genotypeAddDosage, fastGtyAdd, combinedCov, allPhenotype, phenotypeNames, useInteraction, interaction, pValuesCCT, localLogisticFast, finalSkippedPhenotypes, modelCache, buffers);
                                calcTime++;
                            }
                            if (methodsNames.contains("tlogistic")) {
                                runThresholdLogistic(recordWrite, "ThresholdLogistic", "add", genotypeAddDosage, combinedCov, allPhenotype, phenotypeNames, useInteraction, interaction, pValuesCCT, buffers, finalSkippedPhenotypes, modelCache);
                                calcTime++;
                            }
                            if (methodsNames.contains("linear-add")) {
                                runLinear(recordWrite, "LinearAdd", "add", genotypeAddDosage, fastGtyAdd, combinedCov, allPhenotype, phenotypeNames, useInteraction, interaction, pValuesCCT, localLinearFast, buffers, finalSkippedPhenotypes, modelCache);
                                calcTime++;
                            }
                            if (methodsNames.contains("tlinear")) {
                                runThresholdLinear(recordWrite, "ThresholdLinear", "add", genotypeAddDosage, combinedCov, allPhenotype, phenotypeNames, useInteraction, interaction, pValuesCCT, buffers, finalSkippedPhenotypes, modelCache);
                                calcTime++;
                            }
                        }
                        if (domEligible) {
                            if (methodsNames.contains("logistic-dom")) {
                                runLogistic(recordWrite, "LogisticDom", "dom", genotypeDomDosage, fastGtyDom, combinedCov, allPhenotype, phenotypeNames, useInteraction, interaction, pValuesCCT, localLogisticFast, finalSkippedPhenotypes, modelCache, buffers);
                                calcTime++;
                            }
                            if (methodsNames.contains("linear-dom")) {
                                runLinear(recordWrite, "LinearDom", "dom", genotypeDomDosage, fastGtyDom, combinedCov, allPhenotype, phenotypeNames, useInteraction, interaction, pValuesCCT, localLinearFast, buffers, finalSkippedPhenotypes, modelCache);
                                calcTime++;
                            }
                        }

                        if (needsAssocModel || needsAnova) {
                            runAssocModelAndAnova(recordWrite, genotypeAddDosage, allPhenotype, phenotypeNames, binaryPhenotypes, binaryCaseValue,
                                    pValuesCCT, needsAssocModel, needsAllelic, needsModelGen, needsModelTrend, needsModelDom, needsModelRec, needsModelAll, needsAnova, buffers, finalSkippedPhenotypes);
                            calcTime++;
                        }

                        if (calcTime == 0 && hasActivePhenotype(finalSkippedPhenotypes)) {
                            noVarianceSVNum.incrementAndGet();
                            if (needsAddModel && !Double.isFinite(genotypeAddDosageVar)) {
                                addVarianceNaNSVNum.incrementAndGet();
                            } else if (needsAddModel && genotypeAddDosageVar < minDosageVarianceThreshold) {
                                addVarianceBelowThresholdSVNum.incrementAndGet();
                            }
                            if (needsDomModel && !Double.isFinite(genotypeDomDosageVar)) {
                                domVarianceNaNSVNum.incrementAndGet();
                            } else if (needsDomModel && genotypeDomDosageVar < minDosageVarianceThreshold) {
                                domVarianceBelowThresholdSVNum.incrementAndGet();
                            }
                            if ((!needsAddModel && !needsDomModel)
                                    || (needsAddModel && needsDomModel && addEligible && domEligible)) {
                                noApplicableModelSVNum.incrementAndGet();
                            }
                            continue;
                        }
                        testedVariantNum.incrementAndGet();

                        boolean allPhenotypesSkipped = !hasActivePhenotype(finalSkippedPhenotypes);
                        boolean passedPCut = false;
                        for (int t = 0; t < phenotypeNames.length; t++) {
                            String groupName = phenotypeNames[t] + "_Assoc@";
                            if (finalSkippedPhenotypes[t]) {
                                recordWrite.set(groupName + "CCT_P", Double.NaN);
                                rowCCTP[t] = Double.NaN;
                                pValuesCCT[t].clear();
                                synchronized (writers) {
                                    nanCCTPCount.incrementAndGet();
                                }
                                continue;
                            }
                            double minCCTP = 10;
                            double cctP = CCT.calculate(pValuesCCT[t], null);
                            rowCCTP[t] = cctP;

                            if (!Double.isNaN(cctP)) {
                                if (cctP < minCCTP) {
                                    minCCTP = cctP;
                                }
                                if (minCCTP <= pCut) {
                                    passedPCut = true;
                                }
                            }
                            recordWrite.set(groupName + "CCT_P", cctP);
                            pValuesCCT[t].clear();

                            synchronized (writers) {
                                if (!Double.isNaN(cctP)) {
                                    finalSvPValues[t].add(cctP);
                                } else {
                                    nanCCTPCount.incrementAndGet();
                                }
                            }
                        }

                        if (passedPCut || allPhenotypesSkipped) {
                            long rowPointer = reader.tell() - 1;
                            for (int t = 0; t < phenotypeNames.length; t++) {
                                if (!finalSkippedPhenotypes[t] && !Double.isNaN(rowCCTP[t])) {
                                    synchronized (finalCctPByRow[t]) {
                                        finalCctPByRow[t].put(rowPointer, rowCCTP[t]);
                                    }
                                }
                            }
                            writers.write(finalReaderIndex, recordWrite);
                        } else {
                            filteredByPCutVariantNum.incrementAndGet();
                        }
                    }
                    reader.close();
                    for (ECCReader gtyReader : gtyReaders.values()) {
                        gtyReader.close();
                    }
                });
            }
            threadPool.close();
            writers.close();
            progressBar.close();
            for (ECCReader reader : readers) {
                if (reader != null && !reader.isClosed()) {
                    try {
                        reader.close();
                    } catch (Exception ignored) {
                    }
                }
            }

            completeTaskResult.setOutputPath(this.outputFile);
            KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResult);
            context.put("UpdatedBaseVariantSet", true);
            context.put("AnnotationBaseVariantSet", this.outputFile);
            if (invalidSVNum.get() > 0) {
                GlobalLogger.warn("{} variants ignored for association due to insufficient subjects with alternative alleles (min proportion: {}%)!",
                        invalidSVNum.get(), minAltProportion * 100);
            }
            if (noVarianceSVNum.get() > 0) {
                GlobalLogger.warn("{} variants ignored for association because no requested model could be fitted (genotype dosage variance threshold: {} | additive below threshold: {} | dominant below threshold: {} | additive variance NaN: {} | dominant variance NaN: {} | no applicable model after gating: {}).",
                        noVarianceSVNum.get(), minDosageVarianceThreshold,
                        addVarianceBelowThresholdSVNum.get(), domVarianceBelowThresholdSVNum.get(),
                        addVarianceNaNSVNum.get(), domVarianceNaNSVNum.get(), noApplicableModelSVNum.get());
            }
            if (nanCCTPCount.get() > 0) {
                GlobalLogger.warn("{} NaN CCT_P are filtered out by '!Double.isNaN(cctP)' (excluded from QQ plot and multiple-testing pool).",
                        nanCCTPCount.get());
            }
            if (filteredByPCutVariantNum.get() > 0) {
                GlobalLogger.warn("{} SVs were fully tested but removed because no phenotype-level CCT_P passed pCut ({}).",
                        filteredByPCutVariantNum.get(), pCut);
            }

            PValuePainter painter = new PValuePainter(350, 300);
            double pValueTolerationLevle = 1E-10;
            DList<String> legs = DList.init();
            DList<DoubleArrayList> pList = DList.init();
            for (int i = 0; i < svPValues.length; i++) {
                if (svPValues[i] == null || svPValues[i].isEmpty()) {
                    continue;
                }
                legs.add(phenotypeNames[i]);
                pList.add(svPValues[i]);
            }
            String plotFilePath = FileUtils.changeExtension(outputFile, "pdf", "ecc").getCanonicalPath();
            if (!pList.isEmpty()) {
                if (pList.size() > 5) {
                    GlobalLogger.info("Skipping QQ plot because more than 5 p-value lists are were available!");
                } else {
                    painter.drawMultipleQQPlotPDF(pList, legs, null, plotFilePath, pValueTolerationLevle);
                    GlobalLogger.info("The QQ plot of statistical association summaries are save in {}.", plotFilePath);
                }

            } else {
                GlobalLogger.warn("Skipping QQ plot: no valid CCT_P values were collected for any phenotype.");
            }

            Map<String, TLongDoubleHashMap> fdrLookupMap =
                    StatInGECC.INSTANCE.buildFdrLookupMapFromRowMaps(cctPByRow, cctPColumnNames);
            StatInGECC.INSTANCE.writeFdrFields2ECC(outputFile, outputFile, cctPColumns, fdrLookupMap, threadNum);
            for (int i = 0; i < finalCctPByRow.length; i++) {
                finalCctPByRow[i].clear();
            }

            pList.clear();
            pList = null;
            legs.clear();
            legs = null;

            for (int i = 0; i < svPValues.length; i++) {
                if (svPValues[i] != null) {
                    svPValues[i].clear();
                    svPValues[i] = null;
                }
            }
            svPValues = null;

            System.gc();
        } catch (RuntimeException e) {
            e.printStackTrace();
            if (outputFile.exists()) outputFile.delete();
            throw new RuntimeException(e);
        }
    }

    private ECCWriter createECCWriter(IFieldSchema readFields, String[] phenotypeNames, Set<String> methodsNames, int nThreads) throws IOException {
        FieldSchema writeFields = new FieldSchema();
        writeFields.addFields(readFields);

        for (String phenotypeName : phenotypeNames) {
            String groupName = phenotypeName + "_Assoc";
            final FieldGroupMeta fields = new FieldGroupMeta(groupName);

            if (methodsNames.contains("logistic-add")) {
                fields.addField("LogisticAddP", FieldType.float64);
                fields.addField("LogisticAddCoefficient", FieldType.float64);
                fields.addField("LogisticAddStandardError", FieldType.float64);
            }
            if (methodsNames.contains("logistic-dom")) {
                fields.addField("LogisticDomP", FieldType.float64);
                fields.addField("LogisticDomCoefficient", FieldType.float64);
                fields.addField("LogisticDomStandardError", FieldType.float64);
            }
            if (methodsNames.contains("tlogistic")) {
                fields.addField("ThresholdLogisticP", FieldType.float64);
                fields.addField("ThresholdLogisticCut", FieldType.float64);
                fields.addField("ThresholdLogisticCoefficient", FieldType.float64);
                fields.addField("ThresholdLogisticStandardError", FieldType.float64);
            }

            if (methodsNames.contains("linear-add")) {
                fields.addField("LinearAddP", FieldType.float64);
                fields.addField("LinearAddCoefficient", FieldType.float64);
                fields.addField("LinearAddStandardError", FieldType.float64);
            }
            if (methodsNames.contains("linear-dom")) {
                fields.addField("LinearDomP", FieldType.float64);
                fields.addField("LinearDomCoefficient", FieldType.float64);
                fields.addField("LinearDomStandardError", FieldType.float64);
            }
            if (methodsNames.contains("tlinear")) {
                fields.addField("ThresholdLinearP", FieldType.float64);
                fields.addField("ThresholdLinearCut", FieldType.float64);
                fields.addField("ThresholdLinearCoefficient", FieldType.float64);
                fields.addField("ThresholdLinearStandardError", FieldType.float64);
            }
            if (methodsNames.contains("allelic")) {
                fields.addField(FIELD_ALLELIC_ASSOC_P, FieldType.float64);
            }
            if (methodsNames.contains("model-gen")) {
                fields.addField(FIELD_MODEL_GENOTYPIC_P, FieldType.float64);
            }
            if (methodsNames.contains("model-trend")) {
                fields.addField(FIELD_MODEL_TREND_P, FieldType.float64);
            }
            if (methodsNames.contains("model-dom")) {
                fields.addField(FIELD_MODEL_DOMINANT_P, FieldType.float64);
            }
            if (methodsNames.contains("model-rec")) {
                fields.addField(FIELD_MODEL_RECESSIVE_P, FieldType.float64);
            }
            if (methodsNames.contains("model-all")) {
                fields.addField(FIELD_MODEL_ALLELIC_P, FieldType.float64);
            }
            if (methodsNames.contains("anova")) {
                fields.addField(FIELD_ANOVA_P, FieldType.float64);
                fields.addField(FIELD_ANOVA_F, FieldType.float64);
                fields.addField(FIELD_ANOVA_DFB, FieldType.float64);
                fields.addField(FIELD_ANOVA_DFW, FieldType.float64);
            }

            fields.addField("CCT_P", FieldType.float64);
            writeFields.addFields(fields);
        }
        ECCWriter writer = new ECCOutputOption(outputFile).addFields(writeFields).instance(nThreads);
        writer.addOption(ECCOptionItem.of("RefGenome", "hg38"));
        return writer;
    }

    private void fillAddModelNaResults(IRecord record, String phenotypeName, Set<String> methodsNames) {
        String groupName = phenotypeName + "_Assoc@";
        if (methodsNames.contains("logistic-add")) {
            setNaResult(record, groupName, "LogisticAdd");
        }
        if (methodsNames.contains("linear-add")) {
            setNaResult(record, groupName, "LinearAdd");
        }
        if (methodsNames.contains("tlinear")) {
            setNaResult(record, groupName, "ThresholdLinear");
        }
        if (methodsNames.contains("tlogistic")) {
            setNaResult(record, groupName, "ThresholdLogistic");
        }
    }

    private void fillDomModelNaResults(IRecord record, String phenotypeName, Set<String> methodsNames) {
        String groupName = phenotypeName + "_Assoc@";
        if (methodsNames.contains("logistic-dom")) {
            setNaResult(record, groupName, "LogisticDom");
        }
        if (methodsNames.contains("linear-dom")) {
            setNaResult(record, groupName, "LinearDom");
        }
    }

    private void fillPhenotypeNaResults(IRecord record, String phenotypeName, Set<String> methodsNames) {
        String groupName = phenotypeName + "_Assoc@";
        for (String methodName : methodsNames) {
            if (methodName.equals("logistic-add")) {
                setNaResult(record, groupName, "LogisticAdd");
            } else if (methodName.equals("logistic-dom")) {
                setNaResult(record, groupName, "LogisticDom");
            } else if (methodName.equals("linear-add")) {
                setNaResult(record, groupName, "LinearAdd");
            } else if (methodName.equals("linear-dom")) {
                setNaResult(record, groupName, "LinearDom");
            } else if (methodName.equals("tlinear")) {
                setNaResult(record, groupName, "ThresholdLinear");
            } else if (methodName.equals("tlogistic")) {
                setNaResult(record, groupName, "ThresholdLogistic");
            } else if (methodName.equals("allelic")) {
                record.set(groupName + FIELD_ALLELIC_ASSOC_P, Double.NaN);
            } else if (methodName.equals("model-gen")) {
                record.set(groupName + FIELD_MODEL_GENOTYPIC_P, Double.NaN);
            } else if (methodName.equals("model-trend")) {
                record.set(groupName + FIELD_MODEL_TREND_P, Double.NaN);
            } else if (methodName.equals("model-dom")) {
                record.set(groupName + FIELD_MODEL_DOMINANT_P, Double.NaN);
            } else if (methodName.equals("model-rec")) {
                record.set(groupName + FIELD_MODEL_RECESSIVE_P, Double.NaN);
            } else if (methodName.equals("model-all")) {
                record.set(groupName + FIELD_MODEL_ALLELIC_P, Double.NaN);
            } else if (methodName.equals("anova")) {
                setAnovaNaResult(record, groupName);
            }
        }
    }

    private void runLogistic(IRecord record, String methodName, String modelType, double[] geneCoverages, double[][] fastGty, double[][] cov, float[][] phenotypes, String[] phenotypeNames, boolean useInteraction, int[] interaction, DoubleDList[] pValuesCCT, LogisticRegressionGtyFast[] localLogisticFast, boolean[] skippedPhenotypes, SVModelCache cache, WorkerBuffers buffers) {
        if (phenotypes.length == 0 || phenotypes[0].length < 2) return;

        for (int t = 0; t < phenotypeNames.length; t++) {
            if (skippedPhenotypes[t]) continue;
            String groupName = phenotypeNames[t] + "_Assoc@" + methodName;
            if (!GlobalPedIndividuals.isBinaryPhenotypes(t)) {
                setNaResult(record, groupName, "");
                pValuesCCT[t].add(Double.NaN);
                continue;
            }
            LogisticRegressionGtyFast logisticRegression = localLogisticFast[t];
            if (logisticRegression == null) {
                setNaResult(record, groupName, "");
                pValuesCCT[t].add(Double.NaN);
                continue;
            }

            // 【防交叉污染 + 免锁设计】：立即提取私有模型的数组值到栈上局部变量
            double[] resultRef = logisticRegression.testSnp(fastGty)[0];
            double beta = resultRef[0];
            double se   = resultRef[1];
            double p    = resultRef[2];

            if (p > 0.05) {
                record.set(groupName + "P", p);
                record.set(groupName + "Coefficient", beta);
                record.set(groupName + "StandardError", se);
            } else {
                buffers.copyPhenotype(phenotypes, t);
                ensureModelCache(cache, modelType, geneCoverages, cov, interaction, useInteraction, true, buffers.phenotypeRow, t);
                double[][] X = "add".equals(modelType) ? cache.X_add : cache.X_dom;

                if (X != null && X.length > 0) {
                    double[] y = extractY(geneCoverages, buffers.phenotypeRow);

                    LogisticRegressionGty logisticRegression1 = LOGISTIC_SLOW.get();
                    logisticRegression1.reset(X, y, false);
                    try {
                        logisticRegression1.fitLM5();
                        double[] coef = logisticRegression1.getCoefs();
                        double[] seArr = logisticRegression1.getSE();

                        p = logisticRegression1.getCoefPValueWithTTest(1);
                        record.set(groupName + "P", p);
                        record.set(groupName + "Coefficient", coef[1]);
                        record.set(groupName + "StandardError", seArr[1]);
                    } catch (Exception e) {
                        setNaResult(record, groupName, "");
                        p = Double.NaN;
                    }
                } else {
                    setNaResult(record, groupName, "");
                    p = Double.NaN;
                }
            }
            pValuesCCT[t].add(p);
        }
    }

    private void runThresholdLogistic(IRecord record, String methodName, String modelType, double[] geneCoverages, double[][] cov, float[][] phenotypes, String[] phenotypeNames, boolean useInteraction, int[] interaction, DoubleDList[] pValuesCCT, WorkerBuffers buffers, boolean[] skippedPhenotypes, SVModelCache cache) {
        if (phenotypes.length == 0 || phenotypes[0].length < 2) return;

        for (int t = 0; t < phenotypeNames.length; t++) {
            if (skippedPhenotypes[t]) continue;
            String groupName = phenotypeNames[t] + "_Assoc@" + methodName;
            if (!GlobalPedIndividuals.isBinaryPhenotypes(t)) {
                setNaResult(record, groupName, "");
                pValuesCCT[t].add(Double.NaN);
                continue;
            }
            double p = Double.NaN;
            buffers.copyPhenotype(phenotypes, t);
            ensureThresholdCache(cache, modelType, geneCoverages, cov, interaction, useInteraction, buffers.phenotypeRow, t);
            double[] x = "add".equals(modelType) ? cache.x_thresh_add : cache.x_thresh_dom;
            double[][] Z = "add".equals(modelType) ? cache.Z_thresh_add : cache.Z_thresh_dom;

            if (x != null && x.length > 0) {
                double[] y = extractY(geneCoverages, buffers.phenotypeRow);
                Logistic1ThresholdEstimator logisticRegression = LOGISTIC_THRESHOLD.get();
                logisticRegression.updateObservedData(y, x, Z);
                try {
                    Logistic1ThresholdEstimator.ThresholdModelResult result = logisticRegression.estimateParametersAndTestTwoStage(0.05, 12345);
                    p = result.pValueK;
                    record.set(groupName + "P", p);
                    record.set(groupName + "Cut", result.d_hat);
                    record.set(groupName + "Coefficient", result.k_hat);
                    record.set(groupName + "StandardError", result.k_stdErr);
                } catch (Exception e) {
                    setNaResult(record, groupName, "");
                }
            } else {
                setNaResult(record, groupName, "");
            }
            pValuesCCT[t].add(p);
        }
    }

    private void runThresholdLinear(IRecord record, String methodName, String modelType, double[] geneCoverages, double[][] cov, float[][] phenotypes, String[] phenotypeNames, boolean useInteraction, int[] interaction, DoubleDList[] pValuesCCT, WorkerBuffers buffers, boolean[] skippedPhenotypes, SVModelCache cache) {
        if (phenotypes.length == 0 || phenotypes[0].length < 2) return;

        for (int t = 0; t < phenotypeNames.length; t++) {
            if (skippedPhenotypes[t]) continue;
            String groupName = phenotypeNames[t] + "_Assoc@" + methodName;
            double p = Double.NaN;

            buffers.copyPhenotype(phenotypes, t);
            ensureThresholdCache(cache, modelType, geneCoverages, cov, interaction, useInteraction, buffers.phenotypeRow, t);
            double[] x = "add".equals(modelType) ? cache.x_thresh_add : cache.x_thresh_dom;
            double[][] Z = "add".equals(modelType) ? cache.Z_thresh_add : cache.Z_thresh_dom;

            if (x != null && x.length > 0) {
                double[] y = extractY(geneCoverages, buffers.phenotypeRow);
                Linear1ThresholdEstimator linearRegression = LINEAR_THRESHOLD.get();
                linearRegression.updateObservedData(y, x, Z);
                try {
                    Linear1ThresholdEstimator.ThresholdModelResult result = linearRegression.estimateParametersAndTestTwoStage(0.05, 12345);
                    p = result.pValueK;
                    record.set(groupName + "P", p);
                    record.set(groupName + "Cut", result.d_hat);
                    record.set(groupName + "Coefficient", result.k_hat);
                    record.set(groupName + "StandardError", result.k_stdErr);
                } catch (Exception e) {
                    setNaResult(record, groupName, "");
                }
            } else {
                setNaResult(record, groupName, "");
            }
            pValuesCCT[t].add(p);
        }
    }

    private void runLinear(IRecord record, String methodName, String modelType, double[] geneCoverages, double[][] fastGty, double[][] cov, float[][] phenotypes, String[] phenotypeNames, boolean useInteraction, int[] interaction, DoubleDList[] pValuesCCT, LinearRegressionGtyFast[] localLinearFast, WorkerBuffers buffers, boolean[] skippedPhenotypes, SVModelCache cache) {
        if (phenotypes.length == 0 || phenotypes[0].length < 2) return;

        for (int t = 0; t < phenotypeNames.length; t++) {
            if (skippedPhenotypes[t]) continue;
            String groupName = phenotypeNames[t] + "_Assoc@";
            LinearRegressionGtyFast linearRegression = localLinearFast[t];
            if (linearRegression == null) {
                setNaResult(record, groupName, methodName);
                pValuesCCT[t].add(Double.NaN);
                continue;
            }

            // 【防交叉污染 + 免锁设计】：立即提取私有模型的数组值到栈上局部变量
            double[] resultRef = linearRegression.testSnp(fastGty)[0];
            double beta = resultRef[0];
            double se   = resultRef[1];
            double p    = resultRef[2];

            if (p > 0.05) {
                record.set(groupName + methodName + "P", p);
                record.set(groupName + methodName + "Coefficient", beta);
                record.set(groupName + methodName + "StandardError", se);
            } else {
                buffers.copyPhenotype(phenotypes, t);
                ensureModelCache(cache, modelType, geneCoverages, cov, interaction, useInteraction, true, buffers.phenotypeRow, t);
                double[][] X = "add".equals(modelType) ? cache.X_add : cache.X_dom;

                if (X != null && X.length > 0) {
                    double[] y = extractY(geneCoverages, buffers.phenotypeRow);

                    LinearRegressionGty linearRegression1 = LINEAR_SLOW.get();
                    linearRegression1.reset(X, y, false);
                    try {
                        linearRegression1.fit();
                        p = linearRegression1.calculatePValues()[1];
                        record.set(groupName + methodName + "P", p);
                        record.set(groupName + methodName + "Coefficient", linearRegression1.beta(1));
                        record.set(groupName + methodName + "StandardError", linearRegression1.getSE()[1]);
                    } catch (Exception e) {
                        setNaResult(record, groupName, methodName);
                        p = Double.NaN;
                    }
                } else {
                    setNaResult(record, groupName, methodName);
                    p = Double.NaN;
                }
            }
            pValuesCCT[t].add(p);
        }
    }

    private void setNaResult(IRecord record, String groupName, String method) {
        record.set(groupName + method + "P", Double.NaN);
        record.set(groupName + method + "Coefficient", Double.NaN);
        record.set(groupName + method + "StandardError", Double.NaN);
        if (method.startsWith("Threshold")) {
            record.set(groupName + method + "Cut", Double.NaN);
        }
    }

    private void setAnovaNaResult(IRecord record, String groupName) {
        record.set(groupName + FIELD_ANOVA_P, Double.NaN);
        record.set(groupName + FIELD_ANOVA_F, Double.NaN);
        record.set(groupName + FIELD_ANOVA_DFB, Double.NaN);
        record.set(groupName + FIELD_ANOVA_DFW, Double.NaN);
    }

    private void runAssocModelAndAnova(IRecord record, double[] genotypeAddDosage, float[][] allPhenotype, String[] phenotypeNames, boolean[] binaryPhenotypes, double[] binaryCaseValue, DoubleDList[] pValuesCCT, boolean needsAssocModel, boolean needsAllelic, boolean needsModelGen, boolean needsModelTrend, boolean needsModelDom, boolean needsModelRec, boolean needsModelAll, boolean needsAnova, WorkerBuffers buffers, boolean[] skippedPhenotypes) {
        for (int t = 0; t < phenotypeNames.length; t++) {
            if (skippedPhenotypes[t]) continue;
            String groupName = phenotypeNames[t] + "_Assoc@";

            if (needsAssocModel) {
                if (!binaryPhenotypes[t]) {
                    if (needsAllelic) record.set(groupName + FIELD_ALLELIC_ASSOC_P, Double.NaN);
                    if (needsModelGen) record.set(groupName + FIELD_MODEL_GENOTYPIC_P, Double.NaN);
                    if (needsModelTrend) record.set(groupName + FIELD_MODEL_TREND_P, Double.NaN);
                    if (needsModelDom) record.set(groupName + FIELD_MODEL_DOMINANT_P, Double.NaN);
                    if (needsModelRec) record.set(groupName + FIELD_MODEL_RECESSIVE_P, Double.NaN);
                    if (needsModelAll) record.set(groupName + FIELD_MODEL_ALLELIC_P, Double.NaN);
                } else {
                    int AACase = 0, AaCase = 0, aaCase = 0;
                    int AAControl = 0, AaControl = 0, aaControl = 0;

                    float caseVal = (float) binaryCaseValue[t];
                    float[] phenoRow = allPhenotype[t];
                    int[] gtyCat = buffers.gtyCatAdd;

                    for (int i = 0; i < genotypeAddDosage.length; i++) {
                        int gty = gtyCat[i];
                        if (gty == -1) continue;
                        float phenotype = phenoRow[i];
                        if (Float.isNaN(phenotype)) continue;

                        if (phenotype == caseVal) {
                            if (gty == 0) AACase++;
                            else if (gty == 1) AaCase++;
                            else aaCase++;
                        } else {
                            if (gty == 0) AAControl++;
                            else if (gty == 1) AaControl++;
                            else aaControl++;
                        }
                    }

                    int maxSize = genotypeAddDosage.length * 2 + 10;
                    int cell = Math.max(2, (int) (0.01 * genotypeAddDosage.length));
                    AssociationModel associationModel = new AssociationModel();

                    if (needsAllelic) {
                        long[][] counts = new long[2][2];
                        counts[0][0] = (long) AACase + AACase + AaCase;
                        counts[0][1] = (long) AaCase + aaCase + aaCase;
                        counts[1][0] = (long) AAControl + AAControl + AaControl;
                        counts[1][1] = (long) AaControl + aaControl + aaControl;
                        double p = ContingencyTable.chiSquareTest(counts);
                        record.set(groupName + FIELD_ALLELIC_ASSOC_P, p);
                        pValuesCCT[t].add(p);
                    }
                    if (needsModelGen) {
                        associationModel.setMethodStrategy(new ModelGenotypic());
                        associationModel.execute(AACase, AaCase, aaCase, AAControl, AaControl, aaControl, maxSize, cell);
                        record.set(groupName + FIELD_MODEL_GENOTYPIC_P, associationModel.pVal);
                        pValuesCCT[t].add(associationModel.pVal);
                    }
                    if (needsModelTrend) {
                        associationModel.setMethodStrategy(new ModelTrend());
                        associationModel.execute(AACase, AaCase, aaCase, AAControl, AaControl, aaControl, maxSize, cell);
                        record.set(groupName + FIELD_MODEL_TREND_P, associationModel.pVal);
                        pValuesCCT[t].add(associationModel.pVal);
                    }
                    if (needsModelDom) {
                        associationModel.setMethodStrategy(new ModelDominant());
                        associationModel.execute(AACase, AaCase, aaCase, AAControl, AaControl, aaControl, maxSize, cell);
                        record.set(groupName + FIELD_MODEL_DOMINANT_P, associationModel.pVal);
                        pValuesCCT[t].add(associationModel.pVal);
                    }
                    if (needsModelRec) {
                        associationModel.setMethodStrategy(new ModelRecessive());
                        associationModel.execute(AACase, AaCase, aaCase, AAControl, AaControl, aaControl, maxSize, cell);
                        record.set(groupName + FIELD_MODEL_RECESSIVE_P, associationModel.pVal);
                        pValuesCCT[t].add(associationModel.pVal);
                    }
                    if (needsModelAll) {
                        associationModel.setMethodStrategy(new ModelAllelic());
                        associationModel.execute(AACase, AaCase, aaCase, AAControl, AaControl, aaControl, maxSize, cell);
                        record.set(groupName + FIELD_MODEL_ALLELIC_P, associationModel.pVal);
                        pValuesCCT[t].add(associationModel.pVal);
                    }
                }
            }

            if (needsAnova) {
                ANOVA anova = new ANOVA(0);
                buffers.copyPhenotype(allPhenotype, t);
                anova.setConfig(genotypeAddDosage, buffers.phenotypeRow);
                anova.calculate();
                record.set(groupName + FIELD_ANOVA_P, anova.getPVal());
                record.set(groupName + FIELD_ANOVA_F, anova.getFStatistic());
                record.set(groupName + FIELD_ANOVA_DFB, anova.getDfb());
                record.set(groupName + FIELD_ANOVA_DFW, anova.getDfw());
                pValuesCCT[t].add(anova.getPVal());
            }
        }
    }

    private void ensureModelCache(SVModelCache cache, String modelType, double[] geno, double[][] covData, int[] paraList, boolean hasInteraction, boolean addIntercept, double[] phenotypes, int phenotypeIndex) {
        if ("add".equals(modelType) && cache.X_add != null && cache.cachedModelAddPhenotypeIndex == phenotypeIndex)
            return;
        if ("dom".equals(modelType) && cache.X_dom != null && cache.cachedModelDomPhenotypeIndex == phenotypeIndex)
            return;

        int validSubjects = countValidSubjects(geno, phenotypes);

        if (validSubjects == 0) {
            if ("add".equals(modelType)) {
                cache.X_add = new double[0][0];
                cache.cachedModelAddPhenotypeIndex = phenotypeIndex;
            } else {
                cache.X_dom = new double[0][0];
                cache.cachedModelDomPhenotypeIndex = phenotypeIndex;
            }
            return;
        }

        int covCols = (covData != null && covData.length > 0 && covData[0] != null) ? covData[0].length : 0;
        int interactionCols = 0;
        if (hasInteraction && covCols > 0) {
            interactionCols = (paraList == null || paraList.length == 0) ? covCols : paraList.length;
        }
        int totalCols = (addIntercept ? 1 : 0) + 1 + covCols + interactionCols;

        double[][] X = new double[validSubjects][totalCols];
        int currentRow = 0;

        for (int i = 0; i < geno.length; i++) {
            double gty = geno[i];
            if (Double.isNaN(gty)) continue;
            if (phenotypes != null && Double.isNaN(phenotypes[i])) continue;

            int currentCol = 0;
            if (addIntercept) X[currentRow][currentCol++] = 1.0;
            X[currentRow][currentCol++] = gty;

            if (covCols > 0) {
                double[] COV = covData[i];
                System.arraycopy(COV, 0, X[currentRow], currentCol, covCols);
                currentCol += covCols;
                if (hasInteraction) {
                    if (paraList == null || paraList.length == 0) {
                        for (int j = 0; j < covCols; j++) X[currentRow][currentCol++] = gty * COV[j];
                    } else {
                        for (int param : paraList) {
                            int index = param - 1;
                            if (index >= 0 && index < covCols) X[currentRow][currentCol++] = gty * COV[index];
                        }
                    }
                }
            }
            currentRow++;
        }

        if ("add".equals(modelType)) {
            cache.X_add = X;
            cache.cachedModelAddPhenotypeIndex = phenotypeIndex;
        } else {
            cache.X_dom = X;
            cache.cachedModelDomPhenotypeIndex = phenotypeIndex;
        }
    }

    private void ensureThresholdCache(SVModelCache cache, String modelType, double[] geno, double[][] covData, int[] paraList, boolean hasInteraction, double[] phenotypes, int phenotypeIndex) {
        if ("add".equals(modelType) && cache.x_thresh_add != null && cache.cachedThreshAddPhenotypeIndex == phenotypeIndex)
            return;
        if ("dom".equals(modelType) && cache.x_thresh_dom != null && cache.cachedThreshDomPhenotypeIndex == phenotypeIndex)
            return;

        int validSubjects = countValidSubjects(geno, phenotypes);

        if (validSubjects == 0) {
            if ("add".equals(modelType)) {
                cache.x_thresh_add = new double[0];
                cache.Z_thresh_add = new double[0][0];
                cache.cachedThreshAddPhenotypeIndex = phenotypeIndex;
            } else {
                cache.x_thresh_dom = new double[0];
                cache.Z_thresh_dom = new double[0][0];
                cache.cachedThreshDomPhenotypeIndex = phenotypeIndex;
            }
            return;
        }

        int covCols = (covData != null && covData.length > 0 && covData[0] != null) ? covData[0].length : 0;
        int interactionCols = 0;
        if (hasInteraction && covCols > 0) {
            interactionCols = (paraList == null || paraList.length == 0) ? covCols : paraList.length;
        }
        int totalCols = 1 + covCols + interactionCols;

        double[] x = new double[validSubjects];
        double[][] Z = new double[validSubjects][totalCols - 1];
        if (totalCols - 1 == 0) Z = null;
        int currentRow = 0;

        for (int i = 0; i < geno.length; i++) {
            double gty = geno[i];
            if (Double.isNaN(gty)) continue;
            if (phenotypes != null && Double.isNaN(phenotypes[i])) continue;

            x[currentRow] = gty;
            if (covCols > 0 && Z != null) {
                int currentCol = 0;
                double[] COV = covData[i];
                System.arraycopy(COV, 0, Z[currentRow], currentCol, covCols);
                currentCol += covCols;

                if (hasInteraction) {
                    if (paraList == null || paraList.length == 0) {
                        for (int j = 0; j < covCols; j++) Z[currentRow][currentCol++] = gty * COV[j];
                    } else {
                        for (int param : paraList) {
                            int index = param - 1;
                            if (index >= 0 && index < covCols) Z[currentRow][currentCol++] = gty * COV[index];
                        }
                    }
                }
            }
            currentRow++;
        }

        if ("add".equals(modelType)) {
            cache.x_thresh_add = x;
            cache.Z_thresh_add = Z;
            cache.cachedThreshAddPhenotypeIndex = phenotypeIndex;
        } else {
            cache.x_thresh_dom = x;
            cache.Z_thresh_dom = Z;
            cache.cachedThreshDomPhenotypeIndex = phenotypeIndex;
        }
    }

    private double[] extractY(double[] geno, double[] phenotypes) {
        int validSubjects = countValidSubjects(geno, phenotypes);
        double[] y = new double[validSubjects];
        int currentRow = 0;
        for (int i = 0; i < geno.length; i++) {
            if (!Double.isNaN(geno[i]) && !Double.isNaN(phenotypes[i])) {
                y[currentRow++] = phenotypes[i];
            }
        }
        return y;
    }

    private double[][] jointInteractiveGTY(double[] geno, double[][] covData, int[] paraList, double[][] buffer) {
        if (covData == null || covData.length == 0 || covData[0] == null || covData[0].length == 0) {
            return new double[][]{geno};
        }
        int n = geno.length;
        int interactionCount = (paraList != null && paraList.length > 0) ? paraList.length : covData[0].length;

        System.arraycopy(geno, 0, buffer[0], 0, n);

        for (int i = 0; i < n; i++) {
            double gty = geno[i];
            double[] COV = covData[i];
            if (Double.isNaN(gty)) {
                for (int j = 0; j < interactionCount; j++) buffer[j + 1][i] = Double.NaN;
                continue;
            }
            if (paraList == null || paraList.length == 0) {
                for (int j = 0; j < COV.length; j++) buffer[j + 1][i] = gty * COV[j];
            } else {
                for (int j = 0; j < paraList.length; j++) {
                    int covIndex = paraList[j] - 1;
                    if (covIndex >= 0 && covIndex < COV.length) {
                        buffer[j + 1][i] = gty * COV[covIndex];
                    } else {
                        buffer[j + 1][i] = Double.NaN;
                    }
                }
            }
        }
        double[][] result = new double[1 + interactionCount][];
        for (int i = 0; i < result.length; i++) result[i] = buffer[i];
        return result;
    }

    private String digest() {
        StringBuilder sb = new StringBuilder();
        sb.append(GlobalPedIndividuals.getPhenotypeNames()).append("|");
        sb.append(GlobalPedIndividuals.getCovariableNames()).append("|");
        sb.append(AssociationOptionSetting.toString()).append("|");
        return ITrack.digest(sb.toString());
    }

    /**
     * 性能优化：在单一SV内部缓存跨表型共享的模型矩阵(X)和参数(Z)，避免O(T)分配灾难。
     */
    private static final class SVModelCache {
        double[][] X_add, X_dom;
        double[] x_thresh_add, x_thresh_dom;
        double[][] Z_thresh_add, Z_thresh_dom;
        int cachedModelAddPhenotypeIndex = -1, cachedModelDomPhenotypeIndex = -1;
        int cachedThreshAddPhenotypeIndex = -1, cachedThreshDomPhenotypeIndex = -1;
    }

    /**
     * 复用基因型与表型行缓冲，避免每个 SV 分配大数组。
     */
    private static final class WorkerBuffers {
        double[] addDosage;
        double[] domDosage;
        double[] phenotypeRow;
        int[] gtyCatAdd; // 加速整数分箱
        double[][] transposedGtyAdd; // 避免内层循环多次分配矩阵
        double[][] transposedGtyDom;

        void ensureCapacity(int subjectNumber, int covInteractionCols, boolean needAdd, boolean needDom, boolean needGtyCat) {
            if (phenotypeRow == null || phenotypeRow.length < subjectNumber) {
                phenotypeRow = new double[subjectNumber];
            }
            if (needAdd) {
                if (addDosage == null || addDosage.length < subjectNumber) {
                    addDosage = new double[subjectNumber];
                }
                int neededCols = 1 + covInteractionCols;
                if (transposedGtyAdd == null || transposedGtyAdd.length < neededCols || transposedGtyAdd[0].length < subjectNumber) {
                    transposedGtyAdd = new double[neededCols][subjectNumber];
                }
            }
            if (needGtyCat) {
                if (gtyCatAdd == null || gtyCatAdd.length < subjectNumber) {
                    gtyCatAdd = new int[subjectNumber];
                }
            }
            if (needDom) {
                if (domDosage == null || domDosage.length < subjectNumber) {
                    domDosage = new double[subjectNumber];
                }
                int neededCols = 1 + covInteractionCols;
                if (transposedGtyDom == null || transposedGtyDom.length < neededCols || transposedGtyDom[0].length < subjectNumber) {
                    transposedGtyDom = new double[neededCols][subjectNumber];
                }
            }
        }

        void copyPhenotype(float[][] phenotypes, int phenotypeIndex) {
            GenotypePhenotypeCleaner.copyPhenotypeRow(phenotypes, phenotypeIndex, phenotypeRow);
        }
    }
}