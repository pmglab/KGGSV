package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.gecc.VariantReader;
import edu.sysu.pmglab.io.GECCSorter;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldGroupMeta;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.toolkit.option.bridge.IBridge;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.GECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.kgg.io.SourceGtyInputOption;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.genotype.GenotypeModel;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.toolkit.annotator.Annotator;
import edu.sysu.pmglab.gecc.toolkit.annotator.PointerDatabase;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.StatInGECC;
import edu.sysu.pmglab.kgg.Utility;
import edu.sysu.pmglab.kgg.option.RuntimeOptions;
import edu.sysu.pmglab.kgg.option.LDPruneOptions;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import edu.sysu.pmglab.packer.PackedEntry;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.packer.TaggedFile;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.stat.*;

import java.io.File;
import java.io.IOException;
import java.util.*;
import java.util.concurrent.atomic.AtomicInteger;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;

/**
 * 最终的、高性能且结果一致的变异关联分析任务
 *
 * 优化要点:
 * - 任务级 {@link FastRegressions}：preCalculate 一次，利用 ThreadLocal 实现全 worker 免锁隔离，彻底杜绝数据污染！
 * - 慢路径 {@link VariantModelCache}：同一 variant 内复用模型矩阵 X，避免多表型重复分配
 * - 表型缺失按列保留 NaN，各性状单独 complete-case 分析（仅剔除协变量缺失样本）
 * - 按用户配置的方法预判 add/dom/rec，跳过不必要的 processedGeno / 交互项缓冲
 * - CCT 收集使用锁分片（每表型 256 个 {@link DList}），降低多线程对同一列表的锁竞争
 * - FDR 桥接阶段复用 {@link StringBuilder} 构造 variant key
 */
public class VariantAssocTask implements ITask {

    // 基因型处理模式常量
    private static final int ADDITIVE = 0;
    private static final int DOMINANT = 1;
    private static final int RECESSIVE = 2;

    /** 连续表型方差低于此阈值时跳过该表型（不影响其他表型）。 */
    private static final double MIN_CONTINUOUS_PHENOTYPE_VARIANCE = 1e-12;

    // 【优化】锁分片常量，使用2的幂次加速按位与运算
    private static final int SHARDS = 256;
    private static final int SHARD_MASK = SHARDS - 1;

    /** Methods that require a binary (case/control) phenotype. */
    private static final Set<String> BINARY_PHENOTYPE_METHODS = Set.of(
            "logistic-add", "logistic-dom", "logistic-rec",
            "allelic", "model-gen", "model-trend", "model-dom", "model-rec", "model-all"
    );

    // ThreadLocal 慢路径回归（每 worker 一份，跨表型复用）
    private static final ThreadLocal<LogisticRegression> LOGISTIC_SLOW = ThreadLocal.withInitial(LogisticRegression::new);
    private static final ThreadLocal<LinearRegression> LINEAR_SLOW = ThreadLocal.withInitial(LinearRegression::new);
    private static final ThreadLocal<WorkerBuffers> WORKER_BUFFERS = ThreadLocal.withInitial(WorkerBuffers::new);

    /**
     * 【高级无锁并行优化】每线程独享的快速回归零模型矩阵缓存。
     * 消除了原有所有 testSnp 所需的 synchronized 大锁，同时自然规避了共享引用导致的数据污染风险。
     */
    private static final class FastRegressions {
        final LinearRegressionGtyFast[] linear;
        final LogisticRegressionGtyFast[] logistic;

        private FastRegressions(LinearRegressionGtyFast[] linear, LogisticRegressionGtyFast[] logistic) {
            this.linear = linear;
            this.logistic = logistic;
        }

        static FastRegressions build(double[][] phenotypes, double[][] cov, boolean[] binaryPhenotypes, boolean[] skippedPhenotypes, boolean needLinear, boolean needLogistic) {
            int phenotypeNum = phenotypes.length;
            if (phenotypeNum == 0) {
                return new FastRegressions(null, null);
            }
            LinearRegressionGtyFast[] linear = needLinear ? new LinearRegressionGtyFast[phenotypeNum] : null;
            LogisticRegressionGtyFast[] logistic = needLogistic ? new LogisticRegressionGtyFast[phenotypeNum] : null;
            int covCols = (cov != null && cov.length > 0 && cov[0] != null) ? cov[0].length : 0;
            int minValidForNullModel = covCols + 2;
            for (int t = 0; t < phenotypeNum; t++) {
                if (needLinear && !skippedPhenotypes[t] && countValidPhenotypeValues(phenotypes[t]) >= minValidForNullModel) {
                    try {
                        linear[t] = new LinearRegressionGtyFast();
                        linear[t].preCalculate(phenotypes[t], cov);
                    } catch (RuntimeException ignored) {
                        linear[t] = null;
                    }
                }
                if (needLogistic && !skippedPhenotypes[t] && binaryPhenotypes[t] && countValidPhenotypeValues(phenotypes[t]) >= minValidForNullModel) {
                    try {
                        logistic[t] = new LogisticRegressionGtyFast();
                        logistic[t].preCalculate(phenotypes[t], cov);
                    } catch (RuntimeException ignored) {
                        logistic[t] = null;
                    }
                }
            }
            return new FastRegressions(linear, logistic);
        }
    }

    /** 性能优化：在单一 variant 内部缓存慢路径模型矩阵 X，避免同一 variant 多表型重复分配。 */
    private static final class VariantModelCache {
        double[][] X_additive, X_dominant, X_recessive;
        int cachedAdditivePhenotypeIndex = -1;
        int cachedDominantPhenotypeIndex = -1;
        int cachedRecessivePhenotypeIndex = -1;
    }

    /** 复用基因型与交互项缓冲，避免每个 variant 分配大数组。 */
    private static final class WorkerBuffers {
        double[] geno;
        double[] processedGeno;
        double[][] transposedGty;
        double[][] snpWrap;

        void ensureCapacity(int subjectNumber, int covInteractionCols, boolean needProcessedGeno, boolean needInteractionBuffer) {
            if (geno == null || geno.length < subjectNumber) {
                geno = new double[subjectNumber];
            }
            if (needProcessedGeno && (processedGeno == null || processedGeno.length < subjectNumber)) {
                processedGeno = new double[subjectNumber];
            }
            if (needInteractionBuffer) {
                int neededCols = 1 + covInteractionCols;
                if (transposedGty == null || transposedGty.length < neededCols || transposedGty[0].length < subjectNumber) {
                    transposedGty = new double[neededCols][subjectNumber];
                }
            }
            if (snpWrap == null) {
                snpWrap = new double[1][];
            }
        }
    }

    // ThreadLocal 对象池（assoc model / CCT 等）
    private static final ThreadLocal<AssociationModel> ASSOCIATION_MODEL_POOL = ThreadLocal.withInitial(AssociationModel::new);
    private static final ThreadLocal<double[][]> betaSEPPool = ThreadLocal.withInitial(() -> new double[1][3]);
    private static final ThreadLocal<StringBuilder> keyBuilderPool = ThreadLocal.withInitial(StringBuilder::new);

    final FieldMeta Logistic_Add_P = FieldMeta.of("Logistic_Add_P", FieldType.float64);
    final FieldMeta Logistic_Add_Beta = FieldMeta.of("Logistic_Add_Beta", FieldType.float64);
    final FieldMeta Logistic_Add_Beta_SE = FieldMeta.of("Logistic_Add_Beta_SE", FieldType.float64);
    final FieldMeta Logistic_Add_OR = FieldMeta.of("Logistic_Add_OR", FieldType.float64);
    final FieldMeta Logistic_Add_Upper = FieldMeta.of("Logistic_Add_OR_Upper", FieldType.float64);
    final FieldMeta Logistic_Add_Lower = FieldMeta.of("Logistic_Add_OR_Lower", FieldType.float64);
    final FieldMeta Logistic_Dom_P = FieldMeta.of("Logistic_Dom_P", FieldType.float64);
    final FieldMeta Logistic_Dom_Beta = FieldMeta.of("Logistic_Dom_Beta", FieldType.float64);
    final FieldMeta Logistic_Dom_Beta_SE = FieldMeta.of("Logistic_Dom_Beta_SE", FieldType.float64);
    final FieldMeta Logistic_Dom_OR = FieldMeta.of("Logistic_Dom_OR", FieldType.float64);
    final FieldMeta Logistic_Dom_Upper = FieldMeta.of("Logistic_Dom_OR_Upper", FieldType.float64);
    final FieldMeta Logistic_Dom_Lower = FieldMeta.of("Logistic_Dom_OR_Lower", FieldType.float64);
    final FieldMeta Logistic_Rec_P = FieldMeta.of("Logistic_Rec_P", FieldType.float64);
    final FieldMeta Logistic_Rec_Beta = FieldMeta.of("Logistic_Rec_Beta", FieldType.float64);
    final FieldMeta Logistic_Rec_Beta_SE = FieldMeta.of("Logistic_Rec_Beta_SE", FieldType.float64);
    final FieldMeta Logistic_Rec_OR = FieldMeta.of("Logistic_Rec_OR", FieldType.float64);
    final FieldMeta Logistic_Rec_Upper = FieldMeta.of("Logistic_Rec_OR_Upper", FieldType.float64);
    final FieldMeta Logistic_Rec_Lower = FieldMeta.of("Logistic_Rec_OR_Lower", FieldType.float64);
    final FieldMeta Allelic_Assoc_P = FieldMeta.of("Allelic_Assoc_P", FieldType.float64);
    final FieldMeta Model_Trend_P = FieldMeta.of("Trend_Model_P", FieldType.float64);
    final FieldMeta Model_Allelic_P = FieldMeta.of("Allelic_Model_P", FieldType.float64);
    final FieldMeta Model_Dominant_P = FieldMeta.of("Dominant_Model_P", FieldType.float64);
    final FieldMeta Model_Recessive_P = FieldMeta.of("Recessive_Model_P", FieldType.float64);
    final FieldMeta Model_Genotypic_P = FieldMeta.of("Genotypic_Model_P", FieldType.float64);
    final FieldMeta ANOVA_P = FieldMeta.of("ANOVA_P", FieldType.float64);
    final FieldMeta ANOVA_F = FieldMeta.of("ANOVA_FStatistic", FieldType.float64);
    final FieldMeta ANOVA_DFB = FieldMeta.of("ANOVA_DFB", FieldType.float64);
    final FieldMeta ANOVA_DFW = FieldMeta.of("ANOVA_DFW", FieldType.float64);
    final FieldMeta CCT_P = FieldMeta.of("CCT_P", FieldType.float64);
    final FieldMeta CCT_FDR = FieldMeta.of("CCT_FDR", FieldType.float64);
    final FieldMeta Linear_Add_P = FieldMeta.of("Linear_Add_P", FieldType.float64);
    final FieldMeta Linear_Add_Beta = FieldMeta.of("Linear_Add_Beta", FieldType.float64);
    final FieldMeta Linear_Add_Beta_SE = FieldMeta.of("Linear_Add_Beta_SE", FieldType.float64);
    final FieldMeta Linear_Add_T = FieldMeta.of("Linear_Add_T", FieldType.float64);
    final FieldMeta Linear_Rec_P = FieldMeta.of("Linear_Rec_P", FieldType.float64);
    final FieldMeta Linear_Rec_Beta = FieldMeta.of("Linear_Rec_Beta", FieldType.float64);
    final FieldMeta Linear_Rec_Beta_SE = FieldMeta.of("Linear_Rec_Beta_SE", FieldType.float64);
    final FieldMeta Linear_Rec_T = FieldMeta.of("Linear_Rec_T", FieldType.float64);
    final FieldMeta Linear_Dom_P = FieldMeta.of("Linear_Dom_P", FieldType.float64);
    final FieldMeta Linear_Dom_Beta = FieldMeta.of("Linear_Dom_Beta", FieldType.float64);
    final FieldMeta Linear_Dom_Beta_SE = FieldMeta.of("Linear_Dom_Beta_SE", FieldType.float64);
    final FieldMeta Linear_Dom_T = FieldMeta.of("Linear_Dom_T", FieldType.float64);
    RuntimeOptions runtimeOptions;
    LDPruneOptions ldPruneOptions;
    double pCut = 1;
    File outputFile;

    DList<DList<Map.Entry<String, Double>>> cctPValuesMapList;

    public VariantAssocTask(File outputDir, boolean makeDir, RuntimeOptions runtimeOptions, LDPruneOptions ldPruneOptions) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName());
        this.runtimeOptions = runtimeOptions;
        this.ldPruneOptions = ldPruneOptions;
        this.pCut = ldPruneOptions.pruneP;
    }

    public static void cleanThreadLocalPools() {
        if (ASSOCIATION_MODEL_POOL != null) ASSOCIATION_MODEL_POOL.remove();
        if (betaSEPPool != null) betaSEPPool.remove();
        if (keyBuilderPool != null) keyBuilderPool.remove();
        if (WORKER_BUFFERS != null) WORKER_BUFFERS.remove();
        if (LOGISTIC_SLOW != null) LOGISTIC_SLOW.remove();
        if (LINEAR_SLOW != null) LINEAR_SLOW.remove();
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        File inputFile = context.cast("AnnotationBaseVariantFile");
        ECCTable inputManager = new ECCTable(inputFile);
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        if (updatedVariantSet == null) {
            updatedVariantSet = false;
        }

        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), digest());
        Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);
        if (updatedVariantSet || !this.outputFile.exists() || !outputPathOpt.isPresent()) {
            DList<String> filePathIDs = inputManager.getOption("SOURCE@FILE_ID");
            final Set<String> methods = new HashSet<>(Arrays.asList(ldPruneOptions.associationOptionSet.getAssociationMethod()));
            DList<String> phenotypeNames = GlobalPedIndividuals.getPhenotypeNames();
            validateBinaryPhenotypeMethods(phenotypeNames, methods);

            boolean hadLogisticAdd = false, hasLogisticDom = false, hasLogisticRec = false,
                    hasAllelic = false, hasModelGen = false, hasModelTrend = false,
                    hasModelDom = false, hasModelRec = false, hasModelAll = false, hasAnova = false,
                    hasLinearAdd = false, hasLinearDom = false, hasLinearRec = false;
            int phenoNum = phenotypeNames.size();

            final FieldSchema fieldsAll = new FieldSchema();

            // 【优化】提取公共前缀以减少局部对象的反复生成
            final String[] phenoGroupNames = new String[phenoNum];
            final String[] phenoCctFdrKeys = new String[phenoNum];

            // 【优化】锁分片初始化：为每一个表型创建 256 个独立的槽位，完全杜绝线程竞争
            final DList<Map.Entry<String, Double>>[][] shardedCctPValues = new DList[phenoNum][SHARDS];

            for (int i = 0; i < phenoNum; i++) {
                String phenoName = phenotypeNames.get(i);
                String groupName = phenoName + "_Assoc";
                phenoGroupNames[i] = groupName + "@";
                phenoCctFdrKeys[i] = phenoGroupNames[i] + CCT_FDR.simpleName();

                for (int s = 0; s < SHARDS; s++) {
                    shardedCctPValues[i][s] = DList.init();
                }

                final FieldGroupMeta fields = new FieldGroupMeta(groupName);
                if (methods.contains("logistic-add")) {
                    fields.addField(Logistic_Add_P.simpleName(), Logistic_Add_P.type());
                    fields.addField(Logistic_Add_Beta.simpleName(), FieldType.float64);
                    fields.addField(Logistic_Add_Beta_SE.simpleName(), FieldType.float64);
                    fields.addField(Logistic_Add_OR.simpleName(), FieldType.float64);
                    fields.addField(Logistic_Add_Lower.simpleName(), FieldType.float64);
                    fields.addField(Logistic_Add_Upper.simpleName(), FieldType.float64);
                    hadLogisticAdd = true;
                }
                if (methods.contains("logistic-dom")) {
                    fields.addField(Logistic_Dom_P.simpleName(), FieldType.float64);
                    fields.addField(Logistic_Dom_Beta.simpleName(), FieldType.float64);
                    fields.addField(Logistic_Dom_Beta_SE.simpleName(), FieldType.float64);
                    fields.addField(Logistic_Dom_OR.simpleName(), FieldType.float64);
                    fields.addField(Logistic_Dom_Lower.simpleName(), FieldType.float64);
                    fields.addField(Logistic_Dom_Upper.simpleName(), FieldType.float64);
                    hasLogisticDom = true;
                }
                if (methods.contains("logistic-rec")) {
                    fields.addField(Logistic_Rec_P.simpleName(), FieldType.float64);
                    fields.addField(Logistic_Rec_Beta.simpleName(), FieldType.float64);
                    fields.addField(Logistic_Rec_Beta_SE.simpleName(), FieldType.float64);
                    fields.addField(Logistic_Rec_OR.simpleName(), FieldType.float64);
                    fields.addField(Logistic_Rec_Lower.simpleName(), FieldType.float64);
                    fields.addField(Logistic_Rec_Upper.simpleName(), FieldType.float64);
                    hasLogisticRec = true;
                }
                if (methods.contains("linear-add")) {
                    fields.addField(Linear_Add_P.simpleName(), FieldType.float64);
                    fields.addField(Linear_Add_Beta.simpleName(), FieldType.float64);
                    fields.addField(Linear_Add_Beta_SE.simpleName(), FieldType.float64);
                    fields.addField(Linear_Add_T.simpleName(), FieldType.float64);
                    hasLinearAdd = true;
                }
                if (methods.contains("linear-rec")) {
                    fields.addField(Linear_Rec_P.simpleName(), FieldType.float64);
                    fields.addField(Linear_Rec_Beta.simpleName(), FieldType.float64);
                    fields.addField(Linear_Rec_Beta_SE.simpleName(), FieldType.float64);
                    fields.addField(Linear_Rec_T.simpleName(), FieldType.float64);
                    hasLinearRec = true;
                }
                if (methods.contains("linear-dom")) {
                    fields.addField(Linear_Dom_P.simpleName(), FieldType.float64);
                    fields.addField(Linear_Dom_Beta.simpleName(), FieldType.float64);
                    fields.addField(Linear_Dom_Beta_SE.simpleName(), FieldType.float64);
                    fields.addField(Linear_Dom_T.simpleName(), FieldType.float64);
                    hasLinearDom = true;
                }
                if (methods.contains("allelic")) {
                    fields.addField(Allelic_Assoc_P.simpleName(), FieldType.float64);
                    hasAllelic = true;
                }
                if (methods.contains("model-gen")) {
                    fields.addField(Model_Genotypic_P.simpleName(), FieldType.float64);
                    hasModelGen = true;
                }
                if (methods.contains("model-trend")) {
                    fields.addField(Model_Trend_P.simpleName(), FieldType.float64);
                    hasModelTrend = true;
                }
                if (methods.contains("model-dom")) {
                    fields.addField(Model_Dominant_P.simpleName(), FieldType.float64);
                    hasModelDom = true;
                }
                if (methods.contains("model-rec")) {
                    fields.addField(Model_Recessive_P.simpleName(), FieldType.float64);
                    hasModelRec = true;
                }
                if (methods.contains("model-all")) {
                    fields.addField(Model_Allelic_P.simpleName(), Model_Allelic_P.type());
                    hasModelAll = true;
                }
                if (methods.contains("anova")) {
                    fields.addField(ANOVA_P.simpleName(), ANOVA_P.type());
                    fields.addField(ANOVA_F.simpleName(), ANOVA_F.type());
                    fields.addField(ANOVA_DFB.simpleName(), ANOVA_DFB.type());
                    fields.addField(ANOVA_DFW.simpleName(), ANOVA_DFW.type());
                    hasAnova = true;
                }
                fields.addField(CCT_P.simpleName(), CCT_P.type());
                fields.addField(CCT_FDR.simpleName(), CCT_FDR.type());
                fieldsAll.addFields(fields);
            }

            boolean finalHadLogisticAdd = hadLogisticAdd;
            boolean finalHasLogisticDom = hasLogisticDom;
            boolean finalHasLogisticRec = hasLogisticRec;
            boolean finalHasLinearAdd = hasLinearAdd;
            boolean finalHasLinearDom = hasLinearDom;
            boolean finalHasLinearRec = hasLinearRec;
            boolean finalHasAllelic = hasAllelic;
            boolean finalHasModelGen = hasModelGen;
            boolean finalHasModelTrend = hasModelTrend;
            boolean finalHasModelDom = hasModelDom;
            boolean finalHasModelRec = hasModelRec;
            boolean finalHasModelAll = hasModelAll;
            boolean finalHasAnova = hasAnova;
            final boolean needLinearFast = hasLinearAdd || hasLinearDom || hasLinearRec;
            final boolean needLogisticFast = hadLogisticAdd || hasLogisticDom || hasLogisticRec;
            /** dom/rec 回归需对原始 geno 做编码变换 */
            final boolean needsProcessedGeno = hasLinearDom || hasLinearRec || hasLogisticDom || hasLogisticRec;
            final AtomicInteger insufficientAltVariantNum = new AtomicInteger(0);
            final AtomicInteger nanCCTPCount = new AtomicInteger(0);
            final AtomicInteger filteredByPCutVariantNum = new AtomicInteger(0);

            try (ProgressBar bar = new ProgressBar.Builder().setTextRenderer("Statistic association", "variants")
                    .setInitialMax(inputManager.numOfRecords()).start()
            ) {
                Annotator.setInput(new GECCInputOption(inputManager, false, true))
                        .setOutput(new GECCOutputOption(outputFile)
                                .addFields(inputManager.getFields())
                                .addMetas(inputManager.getMetas())
                        )
                        .addDatabase(new PointerDatabase<Variant>() {
                            final boolean useInteraction = ldPruneOptions.associationOptionSet.isUseInter();
                            final boolean useCov = !GlobalPedIndividuals.getCovariableNames().isEmpty();
                            final int[] interaction = ldPruneOptions.associationOptionSet.getInteractionParameters();
                            final boolean standardBeta = ldPruneOptions.associationOptionSet.getStandardBeta();
                            final int cell = ldPruneOptions.associationOptionSet.getCell();

                            final ThreadLocal<ANOVA> anovaPool = ThreadLocal.withInitial(() -> new ANOVA(cell));
                            final ThreadLocal<DoubleDList[]> localPValuesCCTPool = ThreadLocal.withInitial(() -> {
                                DoubleDList[] arr = new DoubleDList[phenoNum];
                                for (int i = 0; i < phenoNum; i++) {
                                    arr[i] = DoubleDList.init();
                                }
                                return arr;
                            });

                            final boolean[] isBinaryPhenotypes = GlobalPedIndividuals.getIsBinaryPhenotypes();
                            double[][] allCov;
                            double[][] allPhenotype;
                            int[] sampleIdArray;
                            final int interactCols;
                            final boolean[] skippedPhenotypes;
                            final boolean needsInteractionBuffer;

                            // 【优化方案A】：使用局部的 ThreadLocal 为每个任务线程派发私有模型
                            final ThreadLocal<FastRegressions> localFastRegressionsPool;

                            {
                                processIndividualData();
                                skippedPhenotypes = new boolean[phenoNum];
                                for (int i = 0; i < phenoNum; i++) {
                                    if (isBinaryPhenotypes[i]) {
                                        continue;
                                    }
                                    double var = phenotypeVariance(allPhenotype[i]);
                                    if (!Double.isFinite(var) || var <= MIN_CONTINUOUS_PHENOTYPE_VARIANCE) {
                                        skippedPhenotypes[i] = true;
                                    }
                                }
                                if (needLinearFast) {
                                    standardizePhenotypes(allPhenotype);
                                }
                                int covCols = (allCov != null && allCov.length > 0 && allCov[0] != null) ? allCov[0].length : 0;
                                interactCols = (interaction != null && interaction.length > 0) ? interaction.length : covCols;
                                needsInteractionBuffer = useInteraction && (needLinearFast || needLogisticFast);

                                localFastRegressionsPool = ThreadLocal.withInitial(() ->
                                        FastRegressions.build(allPhenotype, allCov, isBinaryPhenotypes, skippedPhenotypes, needLinearFast, needLogisticFast)
                                );

                                for (String filePath : filePathIDs) {
                                    if (filePath.endsWith(".pack")) {
                                        Packer packer = new Packer();
                                        packer.unpack(LiveFile.of(filePath), LiveFile.of(filePath + ".pix"));
                                        LiveFile f = packer.get(0);
                                        addSource(f.path(), SourceGtyInputOption.ecc(new ECCTable(f), false));
                                        packer.clear();
                                    } else {
                                        ECCTable gtbManager = new ECCTable(filePath);
                                        addSource(filePath, SourceGtyInputOption.ecc(gtbManager, false));
                                    }
                                }
                            }

                            @Override
                            public Object getSource(Variant variant) { return variant.getProperty("SOURCE@FILE_ID"); }

                            @Override
                            public long getPointer(Variant variant) { return variant.getProperty("SOURCE@FILE_POINTER"); }

                            @Override
                            public FieldCollection getFields() { return fieldsAll; }

                            private void standardizePhenotypes(double[][] phenotypes) {
                                if (standardBeta) {
                                    for (int t = 0; t < isBinaryPhenotypes.length; t++) {
                                        if (isBinaryPhenotypes[t]) continue;
                                        if (countValidPhenotypeValues(phenotypes[t]) <= 1) continue;
                                        double mean = Summary.mean(phenotypes[t]);
                                        double sd = Summary.stddev(phenotypes[t], mean);
                                        if (sd > 1e-6) {
                                            for (int i = 0; i < phenotypes[t].length; i++) {
                                                if (Double.isNaN(phenotypes[t][i])) continue;
                                                phenotypes[t][i] = (phenotypes[t][i] - mean) / sd;
                                            }
                                        }
                                    }
                                }
                            }

                            private int processGenotypeData(double[] geno, double[] processedGeno, int mode) {
                                int countNonZero = 0;
                                for (int i = 0; i < geno.length; i++) {
                                    if (Double.isNaN(geno[i])) {
                                        processedGeno[i] = Double.NaN;
                                        continue;
                                    }
                                    switch (mode) {
                                        case DOMINANT: processedGeno[i] = (geno[i] == 2) ? 1 : geno[i]; break;
                                        case RECESSIVE: processedGeno[i] = (geno[i] == 1) ? 0 : (geno[i] == 2 ? 1 : geno[i]); break;
                                        default: processedGeno[i] = geno[i]; break;
                                    }
                                    if (processedGeno[i] != 0) countNonZero++;
                                }
                                return countNonZero;
                            }

                            private void processIndividualData() {
                                IntDList idList = IntDList.init();
                                int pedSize = GlobalPedIndividuals.size();
                                int phenotypeNum = isBinaryPhenotypes.length;

                                for (int i = 0; i < pedSize; i++) {
                                    if (useCov) {
                                        double[] covCode = GlobalPedIndividuals.get(i, "covarTraits");
                                        if (hasNaN(covCode)) continue;
                                    }
                                    idList.add(i);
                                }

                                int subjectNum = idList.size();
                                allPhenotype = new double[phenotypeNum][subjectNum];
                                allCov = useCov ? new double[subjectNum][] : new double[subjectNum][0];

                                for (int idx = 0; idx < subjectNum; idx++) {
                                    int pedIndex = idList.get(idx);
                                    double[] phenoValues = GlobalPedIndividuals.get(pedIndex, "phenotypes");
                                    for (int j = 0; j < phenotypeNum; j++) {
                                        if (phenoValues != null && j < phenoValues.length && !Double.isNaN(phenoValues[j])) {
                                            allPhenotype[j][idx] = phenoValues[j];
                                        } else {
                                            allPhenotype[j][idx] = Double.NaN;
                                        }
                                    }
                                    if (useCov) {
                                        allCov[idx] = GlobalPedIndividuals.get(pedIndex, "covarTraits");
                                    }
                                }
                                sampleIdArray = idList.toArray();
                            }

                            private boolean hasNaN(double[] array) {
                                if (array == null) return true;
                                for (double value : array) if (Double.isNaN(value)) return true;
                                return false;
                            }

                            @Override
                            public boolean annotate(DList<BoxRecord> databaseRecords, long pointer, Variant variant) {
                                bar.step(1);
                                if (databaseRecords.isEmpty()) return false;
                                BoxRecord databaseRecord = databaseRecords.get(0);

                                WorkerBuffers buffers = WORKER_BUFFERS.get();
                                final int nSamples = sampleIdArray.length;
                                buffers.ensureCapacity(nSamples, interactCols, needsProcessedGeno, needsInteractionBuffer);
                                double[] geno = buffers.geno;

                                int countNonZero = 0;
                                IGenotypes fullGenotypes = databaseRecord.get(null, "GT");

                                if (fullGenotypes.model() == GenotypeModel.DOSAGE) {
                                    for (int i = 0; i < nSamples; i++) {
                                        float dosage = fullGenotypes.getDosage(sampleIdArray[i]);
                                        if (Float.isNaN(dosage)) {
                                            geno[i] = Double.NaN;
                                        } else {
                                            geno[i] = dosage;
                                            if (dosage > 0) countNonZero++;
                                        }
                                    }
                                } else {
                                    for (int i = 0; i < nSamples; i++) {
                                        Genotype genotype = fullGenotypes.get(sampleIdArray[i]);
                                        if (genotype.getAN() == 0) {
                                            geno[i] = Double.NaN;
                                        } else {
                                            int ac = genotype.getAC();
                                            geno[i] = ac;
                                            if (ac != 0) countNonZero++;
                                        }
                                    }
                                }

                                final int minNonZero = 3;
                                boolean muchZero = countNonZero <= minNonZero;
                                if (muchZero) insufficientAltVariantNum.incrementAndGet();

                                DoubleDList[] pValuesCCT = localPValuesCCTPool.get();
                                for (int t = 0; t < phenoNum; t++) pValuesCCT[t].clear();

                                VariantModelCache modelCache = new VariantModelCache();
                                FastRegressions fastRegressions = localFastRegressionsPool.get();

                                if (finalHadLogisticAdd) runLogistic(variant, geno, allCov, allPhenotype, ADDITIVE, minNonZero, muchZero, pValuesCCT, phenoGroupNames, fastRegressions.logistic, modelCache, buffers, skippedPhenotypes);
                                if (finalHasLogisticDom) runLogistic(variant, geno, allCov, allPhenotype, DOMINANT, minNonZero, muchZero, pValuesCCT, phenoGroupNames, fastRegressions.logistic, modelCache, buffers, skippedPhenotypes);
                                if (finalHasLogisticRec) runLogistic(variant, geno, allCov, allPhenotype, RECESSIVE, minNonZero, muchZero, pValuesCCT, phenoGroupNames, fastRegressions.logistic, modelCache, buffers, skippedPhenotypes);
                                if (finalHasLinearAdd) runLinear(variant, geno, allCov, allPhenotype, ADDITIVE, minNonZero, muchZero, pValuesCCT, phenoGroupNames, fastRegressions.linear, modelCache, buffers, skippedPhenotypes);
                                if (finalHasLinearDom) runLinear(variant, geno, allCov, allPhenotype, DOMINANT, minNonZero, muchZero, pValuesCCT, phenoGroupNames, fastRegressions.linear, modelCache, buffers, skippedPhenotypes);
                                if (finalHasLinearRec) runLinear(variant, geno, allCov, allPhenotype, RECESSIVE, minNonZero, muchZero, pValuesCCT, phenoGroupNames, fastRegressions.linear, modelCache, buffers, skippedPhenotypes);

                                boolean atLeastOneOK = false;

                                // 【优化】复用 StringBuilder 高效生成键值，告别百万级隐式 String 和 StringBuilder 垃圾
                                StringBuilder sb = keyBuilderPool.get();
                                sb.setLength(0);
                                sb.append(variant.getCoordinate().toString()).append(variant.getAlleles().toString());
                                String keyForVariant = sb.toString();

                                // 【优化】按线程ID分配 Shard，避开高昂的多线程互斥锁
                                int shardId = (System.identityHashCode(Thread.currentThread()) >>> 1) & SHARD_MASK;

                                for (int t = 0; t < phenoNum; t++) {
                                    String groupName = phenoGroupNames[t];
                                    if (finalHasAllelic || finalHasModelGen || finalHasModelTrend || finalHasModelDom || finalHasModelRec || finalHasModelAll || finalHasAnova) {
                                        int AACase = variant.getProperty(phenotypeNames.get(t) + "_GTY_SUM@RefHomGtyNum_CASE");
                                        int AaCase = variant.getProperty(phenotypeNames.get(t) + "_GTY_SUM@HetGtyNum_CASE");
                                        int aaCase = variant.getProperty(phenotypeNames.get(t) + "_GTY_SUM@AltHomGtyNum_CASE");
                                        int AAControl = variant.getProperty(phenotypeNames.get(t) + "_GTY_SUM@RefHomGtyNum_CONTROL");
                                        int AaControl = variant.getProperty(phenotypeNames.get(t) + "_GTY_SUM@HetGtyNum_CONTROL");
                                        int aaControl = variant.getProperty(phenotypeNames.get(t) + "_GTY_SUM@AltHomGtyNum_CONTROL");
                                        int maxSize = geno.length * 2 + 10;
                                        AssociationModel associationModel = ASSOCIATION_MODEL_POOL.get();

                                        if (finalHasAllelic) {
                                            long[][] counts = new long[2][2];
                                            counts[0][0] = (long) AACase + AACase + AaCase;
                                            counts[0][1] = (long) AaCase + aaCase + aaCase;
                                            counts[1][0] = (long) AAControl + AAControl + AaControl;
                                            counts[1][1] = (long) AaControl + aaControl + aaControl;
                                            double p = ContingencyTable.chiSquareTest(counts);
                                            variant.setProperty(groupName + Allelic_Assoc_P.simpleName(), p);
                                            pValuesCCT[t].add(p);
                                        }
                                        if (finalHasModelTrend) {
                                            associationModel.setMethodStrategy(new ModelTrend());
                                            associationModel.execute(AACase, AaCase, aaCase, AAControl, AaControl, aaControl, maxSize, cell);
                                            variant.setProperty(groupName + Model_Trend_P.simpleName(), associationModel.pVal);
                                            pValuesCCT[t].add(associationModel.pVal);
                                        }
                                        if (finalHasModelGen) {
                                            associationModel.setMethodStrategy(new ModelGenotypic());
                                            associationModel.execute(AACase, AaCase, aaCase, AAControl, AaControl, aaControl, maxSize, cell);
                                            variant.setProperty(groupName + Model_Genotypic_P.simpleName(), associationModel.pVal);
                                            pValuesCCT[t].add(associationModel.pVal);
                                        }
                                        if (finalHasModelDom) {
                                            associationModel.setMethodStrategy(new ModelDominant());
                                            associationModel.execute(AACase, AaCase, aaCase, AAControl, AaControl, aaControl, maxSize, cell);
                                            variant.setProperty(groupName + Model_Dominant_P.simpleName(), associationModel.pVal);
                                            pValuesCCT[t].add(associationModel.pVal);
                                        }
                                        if (finalHasModelRec) {
                                            associationModel.setMethodStrategy(new ModelRecessive());
                                            associationModel.execute(AACase, AaCase, aaCase, AAControl, AaControl, aaControl, maxSize, cell);
                                            variant.setProperty(groupName + Model_Recessive_P.simpleName(), associationModel.pVal);
                                            pValuesCCT[t].add(associationModel.pVal);
                                        }
                                        if (finalHasModelAll) {
                                            associationModel.setMethodStrategy(new ModelAllelic());
                                            associationModel.execute(AACase, AaCase, aaCase, AAControl, AaControl, aaControl, maxSize, cell);
                                            variant.setProperty(groupName + Model_Allelic_P.simpleName(), associationModel.pVal);
                                            pValuesCCT[t].add(associationModel.pVal);
                                        }
                                    }
                                    if (finalHasAnova) {
                                        ANOVA anova = anovaPool.get();
                                        if (skippedPhenotypes[t] || muchZero) {
                                            setAnovaNaNs(variant, groupName);
                                            pValuesCCT[t].add(Double.NaN);
                                        } else {
                                            anova.setConfig(geno, allPhenotype[t]);
                                            anova.calculate();
                                            variant.setProperty(groupName + ANOVA_P.simpleName(), anova.getPVal());
                                            variant.setProperty(groupName + ANOVA_F.simpleName(), anova.getFStatistic());
                                            variant.setProperty(groupName + ANOVA_DFB.simpleName(), anova.getDfb());
                                            variant.setProperty(groupName + ANOVA_DFW.simpleName(), anova.getDfw());
                                            pValuesCCT[t].add(anova.getPVal());
                                        }
                                    }

                                    if (skippedPhenotypes[t]) {
                                        variant.setProperty(groupName + CCT_P.simpleName(), Double.NaN);
                                        variant.setProperty(groupName + CCT_FDR.simpleName(), Double.NaN);
                                        nanCCTPCount.incrementAndGet();
                                        continue;
                                    }

                                    double minCCTP = 10;
                                    double cctP = CCT.calculate(pValuesCCT[t], null);
                                    if (!Double.isNaN(cctP)) {
                                        if (cctP < minCCTP) minCCTP = cctP;

                                        Map.Entry<String, Double> tmpE = new AbstractMap.SimpleEntry<>(keyForVariant, cctP);

                                        // 【锁分片】只锁自身的片区，100% 避免锁排队现象
                                        DList<Map.Entry<String, Double>> list = shardedCctPValues[t][shardId];
                                        synchronized (list) {
                                            list.add(tmpE);
                                        }
                                        variant.setProperty(groupName + CCT_P.simpleName(), cctP);
                                    } else {
                                        nanCCTPCount.incrementAndGet();
                                        variant.setProperty(groupName + CCT_P.simpleName(), Double.NaN);
                                    }

                                    variant.setProperty(groupName + CCT_FDR.simpleName(), Double.NaN);
                                    if (minCCTP <= pCut) atLeastOneOK = true;
                                }
                                if (!atLeastOneOK) filteredByPCutVariantNum.incrementAndGet();

                                return atLeastOneOK;
                            }

                            private void runLogistic(Variant variant, double[] originalGeno, double[][] cov, double[][] phenotypes, int mode, int minNonZero, boolean isMuchZero, DoubleDList[] pValuesCCT, String[] groupNamesArr, LogisticRegressionGtyFast[] localLogisticFast, VariantModelCache modelCache, WorkerBuffers buffers, boolean[] skippedPhenotypes) {
                                if (phenotypes[0].length < 2) return;
                                FieldMeta pField, betaField, seField, orField, lowerField, upperField;
                                double[] genoToUse;
                                double[][] betaSEP = betaSEPPool.get();

                                for (int t = 0; t < phenotypeNames.size(); t++) {
                                    if (skippedPhenotypes[t]) {
                                        pValuesCCT[t].add(Double.NaN);
                                        continue;
                                    }
                                    String groupName = groupNamesArr[t];
                                    if (!GlobalPedIndividuals.isBinaryPhenotypes(t)) {
                                        if (mode == ADDITIVE) {
                                            setLogisticNaNs(variant, Logistic_Add_P, Logistic_Add_Beta, Logistic_Add_Beta_SE, Logistic_Add_OR, Logistic_Add_Lower, Logistic_Add_Upper, groupName);
                                        } else if (mode == DOMINANT) {
                                            setLogisticNaNs(variant, Logistic_Dom_P, Logistic_Dom_Beta, Logistic_Dom_Beta_SE, Logistic_Dom_OR, Logistic_Dom_Lower, Logistic_Dom_Upper, groupName);
                                        } else {
                                            setLogisticNaNs(variant, Logistic_Rec_P, Logistic_Rec_Beta, Logistic_Rec_Beta_SE, Logistic_Rec_OR, Logistic_Rec_Lower, Logistic_Rec_Upper, groupName);
                                        }
                                        pValuesCCT[t].add(Double.NaN);
                                        continue;
                                    }
                                    if (mode == ADDITIVE) {
                                        genoToUse = originalGeno;
                                        if (isMuchZero) {
                                            setLogisticNaNs(variant, Logistic_Add_P, Logistic_Add_Beta, Logistic_Add_Beta_SE, Logistic_Add_OR, Logistic_Add_Lower, Logistic_Add_Upper, groupName);
                                            pValuesCCT[t].add(Double.NaN);
                                            continue;
                                        }
                                        pField = Logistic_Add_P; betaField = Logistic_Add_Beta; seField = Logistic_Add_Beta_SE;
                                        orField = Logistic_Add_OR; lowerField = Logistic_Add_Lower; upperField = Logistic_Add_Upper;
                                    } else {
                                        double[] processedGeno = buffers.processedGeno;
                                        int nonZeroCount = processGenotypeData(originalGeno, processedGeno, mode);
                                        if (nonZeroCount <= minNonZero) {
                                            if (mode == DOMINANT) setLogisticNaNs(variant, Logistic_Dom_P, Logistic_Dom_Beta, Logistic_Dom_Beta_SE, Logistic_Dom_OR, Logistic_Dom_Lower, Logistic_Dom_Upper, groupName);
                                            else setLogisticNaNs(variant, Logistic_Rec_P, Logistic_Rec_Beta, Logistic_Rec_Beta_SE, Logistic_Rec_OR, Logistic_Rec_Lower, Logistic_Rec_Upper, groupName);
                                            pValuesCCT[t].add(Double.NaN);
                                            continue;
                                        }
                                        genoToUse = processedGeno;
                                        if (mode == DOMINANT) {
                                            pField = Logistic_Dom_P; betaField = Logistic_Dom_Beta; seField = Logistic_Dom_Beta_SE;
                                            orField = Logistic_Dom_OR; lowerField = Logistic_Dom_Lower; upperField = Logistic_Dom_Upper;
                                        } else {
                                            pField = Logistic_Rec_P; betaField = Logistic_Rec_Beta; seField = Logistic_Rec_Beta_SE;
                                            orField = Logistic_Rec_OR; lowerField = Logistic_Rec_Lower; upperField = Logistic_Rec_Upper;
                                        }
                                    }

                                    double[][] transposedGty;
                                    if (useInteraction) {
                                        transposedGty = jointInteractiveGTY(genoToUse, cov, interaction, buffers.transposedGty);
                                    } else {
                                        transposedGty = buffers.snpWrap;
                                        transposedGty[0] = genoToUse;
                                    }

                                    double p = Double.NaN;
                                    LogisticRegressionGtyFast logisticRegression = localLogisticFast[t];
                                    if (logisticRegression == null) {
                                        setLogisticNaNs(variant, pField, betaField, seField, orField, lowerField, upperField, groupName);
                                        pValuesCCT[t].add(Double.NaN);
                                        continue;
                                    }

                                    // 【无锁调用】当前线程独享 logisticRegression
                                    logisticRegression.testSnp(transposedGty, betaSEP);

                                    p = betaSEP[0][2];
                                    if (p > 1E-5) {
                                        variant.setProperty(groupName + pField.simpleName(), p);
                                        variant.setProperty(groupName + betaField.simpleName(), betaSEP[0][0]);
                                        variant.setProperty(groupName + seField.simpleName(), betaSEP[0][1]);
                                        variant.setProperty(groupName + orField.simpleName(), Math.exp(betaSEP[0][0]));
                                        double orL = Math.exp(betaSEP[0][0] - 1.96 * betaSEP[0][1]);
                                        double orU = Math.exp(betaSEP[0][0] + 1.96 * betaSEP[0][1]);
                                        variant.setProperty(groupName + lowerField.simpleName(), orL);
                                        variant.setProperty(groupName + upperField.simpleName(), orU);
                                    } else {
                                        ensureModelCache(modelCache, mode, genoToUse, cov, interaction, useInteraction, true, phenotypes[t], t);
                                        double[][] X = getCachedX(modelCache, mode);
                                        if (X != null && X.length > 0) {
                                            double[] availablePhenotypes = extractY(genoToUse, phenotypes[t]);
                                            LogisticRegression logisticRegression1 = LOGISTIC_SLOW.get();
                                            logisticRegression1.reset(X, availablePhenotypes, false);
                                            try {
                                                logisticRegression1.fitLM5();
                                                double[] coef = logisticRegression1.getCoefs();
                                                double[] se = logisticRegression1.getSE();
                                                double[] OR = logisticRegression1.getOR();
                                                double[][] confidenceInterval = logisticRegression1.getORConfidenceInterval();
                                                p = logisticRegression1.getCoefPValueWithTTest(1);
                                                variant.setProperty(groupName + pField.simpleName(), p);
                                                variant.setProperty(groupName + betaField.simpleName(), coef[1]);
                                                variant.setProperty(groupName + seField.simpleName(), se[1]);
                                                variant.setProperty(groupName + orField.simpleName(), OR[1]);
                                                variant.setProperty(groupName + lowerField.simpleName(), confidenceInterval[1][0]);
                                                variant.setProperty(groupName + upperField.simpleName(), confidenceInterval[1][1]);
                                            } catch (Exception e) {
                                                p = Double.NaN;
                                                setLogisticNaNs(variant, pField, betaField, seField, orField, lowerField, upperField, groupName);
                                            }
                                        } else {
                                            p = Double.NaN;
                                            setLogisticNaNs(variant, pField, betaField, seField, orField, lowerField, upperField, groupName);
                                        }
                                    }
                                    pValuesCCT[t].add(p);
                                }
                            }

                            private void runLinear(Variant variant, double[] originalGeno, double[][] cov, double[][] phenotypes, int mode, int minNonZero, boolean isMuchZero, DoubleDList[] pValuesCCT, String[] groupNamesArr, LinearRegressionGtyFast[] localLinearFast, VariantModelCache modelCache, WorkerBuffers buffers, boolean[] skippedPhenotypes) {
                                if (phenotypes[0].length < 2) return;
                                FieldMeta pField, betaField, seField, tField;
                                double[] genoToUse;
                                for (int t = 0; t < phenotypeNames.size(); t++) {
                                    if (skippedPhenotypes[t]) {
                                        pValuesCCT[t].add(Double.NaN);
                                        continue;
                                    }
                                    String groupName = groupNamesArr[t];
                                    if (mode == ADDITIVE) {
                                        genoToUse = originalGeno;
                                        if (isMuchZero) {
                                            setLinearNaNs(variant, Linear_Add_P, Linear_Add_Beta, Linear_Add_Beta_SE, Linear_Add_T, groupName);
                                            pValuesCCT[t].add(Double.NaN);
                                            continue;
                                        }
                                        pField = Linear_Add_P; betaField = Linear_Add_Beta; seField = Linear_Add_Beta_SE; tField = Linear_Add_T;
                                    } else {
                                        double[] processedGeno = buffers.processedGeno;
                                        int nonZeroCount = processGenotypeData(originalGeno, processedGeno, mode);
                                        if (nonZeroCount <= minNonZero) {
                                            if (mode == DOMINANT) setLinearNaNs(variant, Linear_Dom_P, Linear_Dom_Beta, Linear_Dom_Beta_SE, Linear_Dom_T, groupName);
                                            else setLinearNaNs(variant, Linear_Rec_P, Linear_Rec_Beta, Linear_Rec_Beta_SE, Linear_Rec_T, groupName);
                                            pValuesCCT[t].add(Double.NaN);
                                            continue;
                                        }
                                        genoToUse = processedGeno;
                                        if (mode == DOMINANT) {
                                            pField = Linear_Dom_P; betaField = Linear_Dom_Beta; seField = Linear_Dom_Beta_SE; tField = Linear_Dom_T;
                                        } else {
                                            pField = Linear_Rec_P; betaField = Linear_Rec_Beta; seField = Linear_Rec_Beta_SE; tField = Linear_Rec_T;
                                        }
                                    }

                                    double p = Double.NaN;
                                    LinearRegressionGtyFast linearRegression = localLinearFast[t];
                                    if (linearRegression == null) {
                                        setLinearNaNs(variant, pField, betaField, seField, tField, groupName);
                                        pValuesCCT[t].add(Double.NaN);
                                        continue;
                                    }

                                    double[][] betaSEPWrap = betaSEPPool.get();
                                    double[][] transposedGty;

                                    // 【无锁调用 + 修复脏数据逃逸】直接获取内部结果并写入局部作用域缓冲
                                    if (useInteraction) {
                                        transposedGty = jointInteractiveGTY(genoToUse, cov, interaction, buffers.transposedGty);
                                        double[][] fastResult = linearRegression.testSnp(transposedGty);
                                        betaSEPWrap[0][0] = fastResult[0][0];
                                        betaSEPWrap[0][1] = fastResult[0][1];
                                        betaSEPWrap[0][2] = fastResult[0][2];
                                    } else {
                                        transposedGty = buffers.snpWrap;
                                        transposedGty[0] = genoToUse;
                                        linearRegression.testSnp(transposedGty, betaSEPWrap);
                                    }

                                    double[] betaSEP = betaSEPWrap[0];
                                    p = betaSEP[2];

                                    if (p > 1E-100) {
                                        variant.setProperty(groupName + pField.simpleName(), p);
                                        variant.setProperty(groupName + betaField.simpleName(), betaSEP[0]);
                                        variant.setProperty(groupName + seField.simpleName(), betaSEP[1]);
                                        variant.setProperty(groupName + tField.simpleName(), betaSEP[0] / betaSEP[1]);
                                    } else {
                                        ensureModelCache(modelCache, mode, genoToUse, cov, interaction, useInteraction, true, phenotypes[t], t);
                                        double[][] X = getCachedX(modelCache, mode);
                                        if (X != null && X.length > 0) {
                                            double[] availablePhenotypes = extractY(genoToUse, phenotypes[t]);
                                            LinearRegression linearRegression1 = LINEAR_SLOW.get();
                                            linearRegression1.reset(X, availablePhenotypes, false);
                                            try {
                                                linearRegression1.fit();
                                                p = linearRegression1.calculatePValues()[1];
                                                variant.setProperty(groupName + pField.simpleName(), p);
                                                variant.setProperty(groupName + betaField.simpleName(), linearRegression1.beta(1));
                                                variant.setProperty(groupName + seField.simpleName(), linearRegression1.getSE()[1]);
                                                variant.setProperty(groupName + tField.simpleName(), linearRegression1.getTValues()[1]);
                                            } catch (Exception e) {
                                                p = Double.NaN;
                                                setLinearNaNs(variant, pField, betaField, seField, tField, groupName);
                                            }
                                        } else {
                                            p = Double.NaN;
                                            setLinearNaNs(variant, pField, betaField, seField, tField, groupName);
                                        }
                                    }
                                    pValuesCCT[t].add(p);
                                }
                            }

                            private void setLogisticNaNs(Variant v, FieldMeta p, FieldMeta beta, FieldMeta se, FieldMeta or, FieldMeta lower, FieldMeta upper, String groupName) {
                                v.setProperty(groupName + p.simpleName(), Double.NaN); v.setProperty(groupName + beta.simpleName(), Double.NaN); v.setProperty(groupName + se.simpleName(), Double.NaN);
                                v.setProperty(groupName + or.simpleName(), Double.NaN); v.setProperty(groupName + lower.simpleName(), Double.NaN); v.setProperty(groupName + upper.simpleName(), Double.NaN);
                            }

                            private void setLinearNaNs(Variant v, FieldMeta p, FieldMeta beta, FieldMeta se, FieldMeta tv, String groupName) {
                                v.setProperty(groupName + p.simpleName(), Double.NaN); v.setProperty(groupName + beta.simpleName(), Double.NaN);
                                v.setProperty(groupName + se.simpleName(), Double.NaN); v.setProperty(groupName + tv.simpleName(), Double.NaN);
                            }

                            private void setAnovaNaNs(Variant v, String groupName) {
                                v.setProperty(groupName + ANOVA_P.simpleName(), Double.NaN); v.setProperty(groupName + ANOVA_F.simpleName(), Double.NaN);
                                v.setProperty(groupName + ANOVA_DFB.simpleName(), Double.NaN); v.setProperty(groupName + ANOVA_DFW.simpleName(), Double.NaN);
                            }
                        }).submit(runtimeOptions.threads);
            } finally {
                cleanThreadLocalPools();
            }

            // 【合并分片数据】将 256 个子锁容器无锁聚合回全局单线程结构中
            cctPValuesMapList = DList.init(phenoNum);
            for (int i = 0; i < phenoNum; i++) {
                DList<Map.Entry<String, Double>> mergedList = DList.init();
                for (int s = 0; s < SHARDS; s++) {
                    mergedList.addAll(shardedCctPValues[i][s]);
                    shardedCctPValues[i][s] = null; // 加速 GC
                }
                cctPValuesMapList.add(mergedList);
            }

            DoubleDList[] allCCTPValues = new DoubleDList[phenoNum];
            DoubleDList[] allCCTQValues = new DoubleDList[phenoNum];
            int variantNums;
            for (int i = 0; i < phenoNum; i++) {
                variantNums = cctPValuesMapList.get(i).size();
                allCCTQValues[i] = DoubleDList.init(variantNums);
                allCCTPValues[i] = DoubleDList.init(variantNums);
                DList<Map.Entry<String, Double>> currentPhenotypePValues = cctPValuesMapList.get(i);

                currentPhenotypePValues.sort(Map.Entry.comparingByValue());
                for (int j = 0; j < variantNums; j++) {
                    allCCTQValues[i].add(0.);
                    allCCTPValues[i].add(j, currentPhenotypePValues.get(j).getValue());
                }
            }

            // Calculate FDR
            for (int i = 0; i < phenoNum; i++) {
                Summary.benjaminiHochbergFDR(0.05, allCCTPValues[i], allCCTQValues[i]);
            }

            // 构建 FDR 结果 Map
            Map<String, Double>[] cctQValuesListMap = new Map[phenoNum];
            for (int i = 0; i < phenoNum; i++) {
                int expectedSize = cctPValuesMapList.get(i).size();
                cctQValuesListMap[i] = new HashMap<>((int) (expectedSize / 0.75f) + 1);

                int j = 0;
                for (Map.Entry<String, Double> e : cctPValuesMapList.get(i)) {
                    cctQValuesListMap[i].put(e.getKey(), allCCTQValues[i].get(j));
                    ++j;
                }
                allCCTPValues[i].clear();
                allCCTQValues[i].clear();
            }

            ECCTable manager = new ECCTable(outputFile);
            GECCInputOption gtbInputOption = new GECCInputOption(manager, false, true);

            Processor.addInput(gtbInputOption)
                    .setOutput(new GECCOutputOption(outputFile).addFields(manager.getFields()).addMetas(manager.getMetas()))
                    // 桥接方法每次由线程池执行，内部使用实例变量隔离线程
                    .bridge(() -> new IBridge<Variant, Variant, GECCOutputOption>() {
                        // 【优化】通过内部实例属性 StringBuilder，彻底杜绝百万级的字符串重拼接产生的GC波浪
                        final StringBuilder sb = new StringBuilder();

                        @Override
                        public Variant bridge(long pointer, Variant variant) {
                            try {
                                sb.setLength(0);
                                sb.append(variant.getCoordinate().toString()).append(variant.getAlleles().toString());
                                String variantKey = sb.toString();

                                for (int t = 0; t < phenoNum; t++) {
                                    Double fdrValue = cctQValuesListMap[t].get(variantKey);
                                    double finalFdr = (fdrValue != null) ? fdrValue : Double.NaN;
                                    // 预计算常量，消除极高频隐式拼接
                                    variant.setProperty(phenoCctFdrKeys[t], finalFdr);
                                }
                            } catch (Exception e) {
                                KggAppRuntime.GlobalLogger.error("Error setting FDR property for variant at pointer " + pointer, e);
                            }
                            return variant;
                        }
                    })
                    .submit(runtimeOptions.threads);

            // 及时释放引用
            for (int i = 0; i < phenoNum; i++) {
                cctQValuesListMap[i].clear();
                cctPValuesMapList.get(i).clear();
                cctQValuesListMap[i] = null;
            }

            completeTaskResult.setOutputPath(this.outputFile.getCanonicalPath());
            globalTaskTracker().recordTaskCompletion(completeTaskResult);
            ECCTable outputManager = new ECCTable(this.outputFile);
            StatInGECC.INSTANCE.drawPValuePPPlotFromECC(this.outputFile, runtimeOptions.threads, new String[]{"CCT_P"});

            KggAppRuntime.GlobalLogger.info("{} out of {} variants are retained after pruning by association p value cutoff {}.", outputManager.numOfRecords(), inputManager.numOfRecords(), pCut);
            if (insufficientAltVariantNum.get() > 0) {
                KggAppRuntime.GlobalLogger.warn("{} variants had insufficient non-zero genotype dosage for stable modeling (non-zero subjects <= {}).",
                        insufficientAltVariantNum.get(), 3);
            }
            if (nanCCTPCount.get() > 0) {
                KggAppRuntime.GlobalLogger.warn("{} phenotype-level CCT_P results were NaN and filtered out from ranking/FDR pools.",
                        nanCCTPCount.get());
            }
            if (filteredByPCutVariantNum.get() > 0) {
                KggAppRuntime.GlobalLogger.warn("{} variants were evaluated but removed because no phenotype-level CCT_P passed pCut ({}).",
                        filteredByPCutVariantNum.get(), pCut);
            }
            context.put("UpdatedBaseVariantSet", true);
        } else {
            context.put("UpdatedBaseVariantSet", false);
        }
        context.put("AnnotationBaseVariantFile", this.outputFile);
    }

    private String digest() {
        StringBuilder sb = new StringBuilder();
        sb.append(GlobalPedIndividuals.getPhenotypeNames()).append("|");
        sb.append(GlobalPedIndividuals.getCovariableNames().toString()).append("|");
        sb.append(ldPruneOptions.associationOptionSet.hashCode());
        sb.append(",");
        sb.append(pCut);
        return ITrack.digest(sb.toString());
    }

    private static int countValidPhenotypeValues(double[] phenotypeRow) {
        int count = 0;
        for (double value : phenotypeRow) {
            if (!Double.isNaN(value)) {
                count++;
            }
        }
        return count;
    }

    private static double phenotypeVariance(double[] values) {
        double mean = Summary.mean(values);
        double var = 0;
        int num = 0;
        for (double v : values) {
            if (Double.isNaN(v)) continue;
            double delta = v - mean;
            var += delta * delta;
            num++;
        }
        return num > 1 ? var / (num - 1) : 0;
    }

    private static double[][] getCachedX(VariantModelCache cache, int mode) {
        switch (mode) {
            case ADDITIVE: return cache.X_additive;
            case DOMINANT: return cache.X_dominant;
            case RECESSIVE: return cache.X_recessive;
            default: return null;
        }
    }

    private static int getCachedPhenotypeIndex(VariantModelCache cache, int mode) {
        switch (mode) {
            case ADDITIVE: return cache.cachedAdditivePhenotypeIndex;
            case DOMINANT: return cache.cachedDominantPhenotypeIndex;
            case RECESSIVE: return cache.cachedRecessivePhenotypeIndex;
            default: return -1;
        }
    }

    private static void setCachedX(VariantModelCache cache, int mode, double[][] X) {
        switch (mode) {
            case ADDITIVE: cache.X_additive = X; break;
            case DOMINANT: cache.X_dominant = X; break;
            case RECESSIVE: cache.X_recessive = X; break;
            default: break;
        }
    }

    private static void setCachedPhenotypeIndex(VariantModelCache cache, int mode, int phenotypeIndex) {
        switch (mode) {
            case ADDITIVE: cache.cachedAdditivePhenotypeIndex = phenotypeIndex; break;
            case DOMINANT: cache.cachedDominantPhenotypeIndex = phenotypeIndex; break;
            case RECESSIVE: cache.cachedRecessivePhenotypeIndex = phenotypeIndex; break;
            default: break;
        }
    }

    private static int countValidSubjects(double[] geno, double[] phenotypes) {
        int count = 0;
        for (int i = 0; i < geno.length; i++) {
            if (!Double.isNaN(geno[i]) && !Double.isNaN(phenotypes[i])) {
                count++;
            }
        }
        return count;
    }

    private static double[] extractY(double[] geno, double[] phenotypes) {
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

    private static void ensureModelCache(VariantModelCache cache, int mode, double[] geno, double[][] covData,
                                         int[] paraList, boolean hasInteraction, boolean addIntercept,
                                         double[] phenotypes, int phenotypeIndex) {
        if (getCachedX(cache, mode) != null && getCachedPhenotypeIndex(cache, mode) == phenotypeIndex) {
            return;
        }

        int validSubjects = countValidSubjects(geno, phenotypes);
        if (validSubjects == 0) {
            setCachedX(cache, mode, new double[0][0]);
            setCachedPhenotypeIndex(cache, mode, phenotypeIndex);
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
            if (Double.isNaN(gty) || Double.isNaN(phenotypes[i])) continue;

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

        setCachedX(cache, mode, X);
        setCachedPhenotypeIndex(cache, mode, phenotypeIndex);
    }

    private static double[][] jointInteractiveGTY(double[] geno, double[][] covData, int[] paraList, double[][] buffer) {
        if (covData == null || covData.length == 0 || covData[0] == null || covData[0].length == 0) {
            buffer[0] = geno;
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

    private static void validateBinaryPhenotypeMethods(DList<String> phenotypeNames, Set<String> methodsNames) {
        Set<String> requested = new HashSet<>();
        for (String method : methodsNames) {
            if (BINARY_PHENOTYPE_METHODS.contains(method)) {
                requested.add(method);
            }
        }
        if (requested.isEmpty()) {
            return;
        }
        for (int i = 0; i < phenotypeNames.size(); i++) {
            if (!GlobalPedIndividuals.isBinaryPhenotypes(i)) {
                throw new RuntimeException(
                        "Association method(s) " + requested + " require a binary phenotype, but '"
                                + phenotypeNames.get(i)
                                + "' is not binary (more than two distinct values after QC). "
                                + "Use linear-add/linear-dom/linear-rec/anova for quantitative traits, "
                                + "or recode the phenotype to case/control.");
            }
        }
    }

    public static void main(String[] args) throws IOException {
        ProgressBar bar = new ProgressBar.Builder().start();
        ECCTable table = new ECCTable("packed:///data/MyJava/idea/kgg/test/height/GenerateAnnotationBaseTask/variants.annot.gty.hg38.gecc.pack:variants.annot.gty.hg38.gecc");
        VariantReader reader = new VariantReader(table);
        int size = reader.numOfIndividuals();
        while (reader.hasNext()) {
            Variant variant = reader.read();
            IGenotypes genotypes = variant.getGenotypes();
            bar.step(1);
            for (int i = 0; i < size; i++) {
                Genotype gty = genotypes.get(i);
            }
        }
        reader.close();
        bar.close();
    }
}