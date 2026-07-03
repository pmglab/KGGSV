package edu.sysu.pmglab.kggsv.task.stat;

import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.container.list.FloatDList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.field.FieldGroupMeta;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.field.IFieldGroupMeta;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.StatInGECC;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.stat.*;
import edu.sysu.pmglab.kggsv.Utility;
import edu.sysu.pmglab.kggsv.setting.AssociationOptionSetting;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;
import edu.sysu.pmglab.kggsv.task.GenotypePhenotypeCleaner;

import java.io.File;
import java.io.IOException;
import java.util.*;
import java.util.concurrent.*;
import java.util.concurrent.atomic.AtomicInteger;

import static edu.sysu.pmglab.kgg.KggAppRuntime.GlobalLogger;

/**
 * GeneAssocTask - 针对 Null Model 预计算优化的版本
 */
public class GeneAssocTask implements ITask {
    private File outputFile;
    private final AssociationOptionSetting associationOptionSetting;
    private final GeneralIOOptions generalIOOptions;

    public GeneAssocTask(File outputDir, GeneralIOOptions generalIOOptions, AssociationOptionSetting AssociationOptionSetting, boolean makeDir) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.associationOptionSetting = AssociationOptionSetting;
        this.generalIOOptions = generalIOOptions;
        this.outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName());
    }

    // =========================================================================
    // DTO: 包含一个基因下 *所有* Region Field 的数据
    // =========================================================================
    private static class GeneWorkUnit {
        final String geneSymbol;
        final String chr;
        final int start;
        final int end;
        final long filePos;

        // 存储该基因所有 Field 的数据和名称
        final ArrayList<double[]> allCoverages;
        final ArrayList<String> allFieldNames;

        static final GeneWorkUnit POISON_PILL = new GeneWorkUnit(null, null, 0, 0, -1, null, null);

        public GeneWorkUnit(String geneSymbol, String chr, int start, int end, long filePos,
                            ArrayList<double[]> allCoverages, ArrayList<String> allFieldNames) {
            this.geneSymbol = geneSymbol;
            this.chr = chr;
            this.start = start;
            this.end = end;
            this.filePos = filePos;
            this.allCoverages = allCoverages;
            this.allFieldNames = allFieldNames;
        }
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        File inputFile = context.cast("AnnotationBaseGeneSet");
        ECCTable inputManager = new ECCTable(LiveFile.of(inputFile.getAbsolutePath()));
        Boolean updatedVariantSet = context.cast("UpdatedBaseGeneSet");
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), digest());
        Optional<File> outputPathOpt =  KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);
        if (!updatedVariantSet && this.outputFile.exists() && outputPathOpt.isPresent()) {
            return;
        }

        // --- 1. 数据准备 ---
        //Note: In the following analysis, the phenotypes and covariables will be re-ordered according to the eccSubjectNames.
        //Subjects unavailable in the eccSubjectNames will be ignored. So that the genotype and phenotypes will be fetched sequentaily.
        IntDList packIndivIndexesInPed =context.cast("packIndivIndexesInPed");

        GenotypePhenotypeCleaner dataCleaner = new GenotypePhenotypeCleaner(packIndivIndexesInPed, generalIOOptions, associationOptionSetting);
        dataCleaner.prepareData();

        //However, in case some subjects available in GlobalPedIndividuals and eccSubjectNames have missing phenotypes, we still record the sequential ID in the  effectiveECCSampleIds.
        final IntDList effectiveECCSampleIds = dataCleaner.getEffectiveECCSampleIds();
        final float[][] allPhenotype = dataCleaner.getPhenotypes();
        final double[][] combinedCov = dataCleaner.getCovariates();

        int subjectNumber = effectiveECCSampleIds.size();
        if (subjectNumber == 0) {
            GlobalLogger.error("Warning: No effective samples found. Skipping.");
            return;
        }

        final String[] phenotypeNames = GlobalPedIndividuals.getPhenotypeNames().toArray(new String[0]);
        final Set<String> methodsNames = new HashSet<>(Arrays.asList(associationOptionSetting.getAssociationMethod()));
        final boolean useInteraction = associationOptionSetting.isUseInter();
        final int[] interaction = associationOptionSetting.getInteractionParameters();

        int covNum = (combinedCov != null && combinedCov.length > 0) ? combinedCov[0].length : 0;
        int maxParams = covNum + (useInteraction ? (interaction != null ? interaction.length : covNum) : 0) + 5;

        // 获取计算线程数
        int nThreads = generalIOOptions.runtimeGroup.threads;

        try {
            // --- 2. 并发环境初始化 ---
            int ioThreads = Math.min(4, nThreads);
            BlockingQueue<GeneWorkUnit> workQueue = new ArrayBlockingQueue<>(nThreads * 50);

            // 读取器切分
            List<ECCReader> readers = new ECCInputOption(inputManager, true).instance().part(ioThreads);

            // 获取 Region 组下的所有 Field Meta
            IFieldGroupMeta regionGroup0 = inputManager.getFieldGroup("Region");

            ECCWriter writer = createECCWriter(phenotypeNames, methodsNames, regionGroup0, nThreads);

            AtomicInteger invalidSVNum = new AtomicInteger(0);
            AtomicInteger nanCCTPCount = new AtomicInteger(0);
            AtomicInteger allNanCCTPGeneNum = new AtomicInteger(0);
            ProgressBar progressBar = new ProgressBar.Builder()
                    .setInitialMax(inputManager.numOfRecords())
                    .setBarRenderer("Gene Assoc", "Gene")
                    .start();


            double minAltProportion = 0.01;
            int minCellSampleNum = (int) (minAltProportion * subjectNumber);

            AtomicInteger processedCount = new AtomicInteger(0);
            final int gcInterval = 5000;

            // --- 3. 启动消费者 (Workers) ---
            ExecutorService computePool = Executors.newFixedThreadPool(nThreads);
            CountDownLatch workersLatch = new CountDownLatch(nThreads);

            for (int i = 0; i < nThreads; i++) {
                int finalI = i;
                computePool.submit(() -> {
                    // Context 复用 (每个线程一个 WorkerContext)
                    WorkerContext worker = new WorkerContext(subjectNumber, maxParams, methodsNames, phenotypeNames.length, associationOptionSetting.getBootstrapNum());
                    IRecord recordWrite = writer.getRecord().clone();

                    try {
                        while (true) {
                            GeneWorkUnit task = workQueue.take();
                            if (task == GeneWorkUnit.POISON_PILL) break;

                            if (!task.geneSymbol.equals("MELTF")) {
                                int ssss = 0;
                                // continue;
                            }
                            // 1. 填充基础信息
                            recordWrite.set("Gene@GeneSymbol", task.geneSymbol);
                            recordWrite.set("Gene@Chromosome", task.chr);
                            recordWrite.set("Gene@StartPos", task.start);
                            recordWrite.set("Gene@EndPos", task.end);

                            // 2. 遍历该基因的所有 Fields 进行计算
                            for (int k = 0; k < task.allCoverages.size(); k++) {
                                double[] geneCoverages = task.allCoverages.get(k);
                                String fieldName = task.allFieldNames.get(k);
                                if (fieldName.equals("UTR3")) {
                                    int ssss = 0;
                                }
                                // 检查有效性
                                int noZeroIndiv = 0;
                                for (double v : geneCoverages) {
                                    if (v != 0) noZeroIndiv++;
                                }

                                if (noZeroIndiv < minCellSampleNum) {
                                    fillNaResults(recordWrite, phenotypeNames, methodsNames, fieldName);
                                    invalidSVNum.incrementAndGet();
                                } else {
                                    // 执行计算
                                    if (methodsNames.contains("logistic-add")) {
                                        runLogistic(recordWrite, fieldName, geneCoverages, combinedCov, allPhenotype,
                                                phenotypeNames, useInteraction, interaction, worker);
                                    }
                                    if (methodsNames.contains("tlogistic")) {
                                        runThresholdLogistic(recordWrite, fieldName, geneCoverages, combinedCov, allPhenotype,
                                                phenotypeNames, useInteraction, interaction, worker);
                                    }
                                    if (methodsNames.contains("linear-add")) {
                                        runLinear(recordWrite, fieldName, geneCoverages, combinedCov, allPhenotype,
                                                phenotypeNames, useInteraction, interaction, worker);
                                    }
                                    if (methodsNames.contains("tlinear")) {
                                        runThresholdLinear(recordWrite, fieldName, geneCoverages, combinedCov, allPhenotype,
                                                phenotypeNames, useInteraction, interaction, worker);
                                    }

                                }
                            }

                            // 3. 汇总 CCT P Value
                            boolean hasAnyFiniteCCTP = false;
                            for (int t = 0; t < phenotypeNames.length; t++) {
                                String groupName = phenotypeNames[t] + "_Assoc@";
                                double cctP = CCT.calculate(worker.pValuesCCT[t], null);
                                recordWrite.set(groupName + "CCT_P", cctP);
                                if (Double.isNaN(cctP)) {
                                    nanCCTPCount.incrementAndGet();
                                } else {
                                    hasAnyFiniteCCTP = true;
                                }
                                worker.pValuesCCT[t].clear();
                            }
                            if (!hasAnyFiniteCCTP) {
                                allNanCCTPGeneNum.incrementAndGet();
                            }

                            writer.write(finalI, recordWrite);
                            progressBar.step(1);
                            int pCount = processedCount.incrementAndGet();
                            if (pCount % gcInterval == 0) System.gc();
                        }
                    } catch (InterruptedException e) {
                        Thread.currentThread().interrupt();
                    } catch (Exception e) {
                        e.printStackTrace();
                    } finally {
                        workersLatch.countDown();
                    }
                });
            }

            // --- 4. 启动生产者 (Producers) ---
            ExecutorService ioPool = Executors.newFixedThreadPool(ioThreads);
            for (ECCReader reader : readers) {
                ioPool.submit(() -> {
                    IRecord recordRead = reader.getRecord();
                    try {
                        while (reader.read(recordRead)) {
                            String sym = recordRead.get("Gene@Name");
                            String chr = recordRead.get("Gene@Chromosome");
                            int start = recordRead.get("Gene@StartPosition");
                            int end = recordRead.get("Gene@EndPosition");
                            long pos = reader.tell() - 1;

                            // 收集该基因的所有 Field 数据
                            ArrayList<double[]> allCovs = new ArrayList<>(regionGroup0.numOfFields());
                            ArrayList<String> allNames = new ArrayList<>(regionGroup0.numOfFields());

                            for (FieldMeta field : regionGroup0) {
                                FloatDList rawCov = recordRead.get(field);
                                double[] geneCoverages = new double[subjectNumber];
                                double amplifyFactor = 100;
                                for (int j = 0; j < subjectNumber; j++) {
                                    double val = rawCov.get(effectiveECCSampleIds.get(j)) * amplifyFactor;
                                    if (Double.isNaN(val)) val = 0;
                                    geneCoverages[j] = val;
                                }
                                allCovs.add(geneCoverages);
                                allNames.add(field.simpleName());
                            }

                            // 打包成一个任务放入队列
                            workQueue.put(new GeneWorkUnit(sym, chr, start, end, pos, allCovs, allNames));
                        }
                    } catch (Exception e) {
                        e.printStackTrace();
                    } finally {
                        try {
                            reader.close();
                        } catch (IOException ignored) {
                        }
                    }
                });
            }

            // 流程控制
            ioPool.shutdown();
            ioPool.awaitTermination(365, TimeUnit.DAYS);

            for (int i = 0; i < nThreads; i++) workQueue.put(GeneWorkUnit.POISON_PILL);

            workersLatch.await();
            computePool.shutdown();

            writer.close();
            progressBar.close();
            System.gc();

            // --- 5. 后处理 ---
            if (invalidSVNum.get() > 0) {
                GlobalLogger.warn("{} gene-region tests are ignored for association due to insufficient non-zero subjects (min proportion: {}%, min subjects: {}).",
                        invalidSVNum.get(), minAltProportion * 100, minCellSampleNum);
            }
            if (nanCCTPCount.get() > 0) {
                GlobalLogger.warn("{} phenotype-level CCT_P results were NaN in gene association output.",
                        nanCCTPCount.get());
            }
            if (allNanCCTPGeneNum.get() > 0) {
                GlobalLogger.warn("{} genes have all phenotype-level CCT_P values as NaN.",
                        allNanCCTPGeneNum.get());
            }
            StatInGECC.INSTANCE.genomicControlInECC(outputFile, outputFile, nThreads, "CCT_P", 0.97);
            StatInGECC.INSTANCE.drawPValuePPPlotFromECC(this.outputFile, nThreads, new String[]{"CCT_P", "CCT_P_GC"});
            StatInGECC.INSTANCE.appendMultipleTestingField2TSV(outputFile, nThreads, "CCT_P_GC");
            completeTaskResult.setOutputPath(this.outputFile);
            KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResult);

        } catch (Exception e) {
            e.printStackTrace();
            if (outputFile.exists()) outputFile.delete();
            throw e;
        }
    }

    // =========================================================================
    // Worker Context - 修改点：使用数组来存储 Fast Estimators
    // =========================================================================
    private static class WorkerContext {
        final DoubleDList[] pValuesCCT;

        final Logistic1ThresholdEstimator1 logisticThresholdEst;
        final Logistic1ThresholdEstimator1.ThresholdModelResult logisticThresholdResult;

        final Linear1ThresholdEstimator1 linearThresholdEst;
        final Linear1ThresholdEstimator1.ThresholdModelResult linearThresholdResult;

        // 修改：改为数组，每个 phenotype 一个实例
        final LogisticRegressionGtyFast[] logisticFastEsts;
        //Note LogisticRegressionGty generally leads to the same results as LogisticRegression; but the latter is more stable when the X is more sparse.
        //More over the gene coverage is no longer genotypes
        final LogisticRegression logisticFullEst; // FullEst 不需要数组，因为每次都会 reset data

        // 修改：改为数组
        final LinearRegressionGtyFast[] linearFastEsts;
        final LinearRegression linearFullEst;
        final int bootstrapNum;
        final double[] phenotypeRow;

        public WorkerContext(int subjectNumber, int maxParams, Set<String> methods, int numPhenotypes, int bootstrapNum) {
            this.phenotypeRow = new double[subjectNumber];
            this.pValuesCCT = new DoubleDList[numPhenotypes];
            for (int i = 0; i < numPhenotypes; i++) this.pValuesCCT[i] = DoubleDList.init();
            this.bootstrapNum = bootstrapNum;
            if (methods.contains("tlogistic")) {
                this.logisticThresholdEst = new Logistic1ThresholdEstimator1(subjectNumber, maxParams);
                this.logisticThresholdEst.setMThreads(2);
                this.logisticThresholdEst.setCoarseGridNum(100);
                this.logisticThresholdEst.setFineGridNum(50);
                this.logisticThresholdEst.setTauMinProportion(0.05);
                this.logisticThresholdEst.setNumBootstrapReplications(bootstrapNum);
                this.logisticThresholdResult = new Logistic1ThresholdEstimator1.ThresholdModelResult();
            } else {
                this.logisticThresholdEst = null;
                this.logisticThresholdResult = null;
            }

            if (methods.contains("tlinear")) {
                this.linearThresholdEst = new Linear1ThresholdEstimator1(subjectNumber, maxParams);
                this.linearThresholdEst.setMThreads(2);
                this.linearThresholdEst.setCoarseGridNum(100);
                this.linearThresholdEst.setFineGridNum(50);
                this.linearThresholdEst.setTauMinProportion(0.05);
                this.linearThresholdEst.setNumBootstrapReplications(bootstrapNum);
                this.linearThresholdResult = new Linear1ThresholdEstimator1.ThresholdModelResult();
            } else {
                this.linearThresholdEst = null;
                this.linearThresholdResult = null;
            }

            // 初始化 LogisticRegressionGtyFast 数组
            if (methods.contains("logistic-add")) {
                this.logisticFastEsts = new LogisticRegressionGtyFast[numPhenotypes];
                for (int i = 0; i < numPhenotypes; i++) {
                    this.logisticFastEsts[i] = new LogisticRegressionGtyFast();
                }
                this.logisticFullEst = new LogisticRegression();
            } else {
                this.logisticFastEsts = null;
                this.logisticFullEst = null;
            }

            // 初始化 LinearRegressionGtyFast 数组
            if (methods.contains("linear-add")) {
                this.linearFastEsts = new LinearRegressionGtyFast[numPhenotypes];
                for (int i = 0; i < numPhenotypes; i++) {
                    this.linearFastEsts[i] = new LinearRegressionGtyFast();
                }
                this.linearFullEst = new LinearRegression();
            } else {
                this.linearFastEsts = null;
                this.linearFullEst = null;
            }
        }
    }

    // =========================================================================
    // 逻辑实现 - 修改点：获取对应下标的 Estimator 并检查 isPreCalculated
    // =========================================================================

    private void runLogistic(IRecord record, String regionName, double[] geneCoverages, double[][] cov, float[][] phenotypes,
                             String[] phenotypeNames, boolean useInteraction, int[] interaction, WorkerContext worker) {
        if (phenotypes.length == 0 || phenotypes[0].length < 2) return;

        for (int t = 0; t < phenotypeNames.length; t++) {
            String groupName = phenotypeNames[t] + "_Assoc@" + regionName;
            double[][] transposedGty = useInteraction ? jointInteractiveGTY(geneCoverages, cov, interaction) : new double[][]{geneCoverages};

            // 获取当前 phenotype 对应的专用 Estimator
            LogisticRegressionGtyFast logisticRegression = worker.logisticFastEsts[t];

            // 改进：检查是否已预计算
            if (!logisticRegression.isPreCalculated()) {
                GenotypePhenotypeCleaner.copyPhenotypeRow(phenotypes, t, worker.phenotypeRow);
                logisticRegression.preCalculate(worker.phenotypeRow, cov);
            }

            // LogisticRegressionGtyFast.testSnp 只接受 double[]，这里只测主效应
            double[] betaSEP = logisticRegression.testSnp(transposedGty)[0];
            double p = betaSEP[2];

            if (p > 0.05) {
                record.set(groupName + "LogisticAddP", p);
                record.set(groupName + "LogisticAddCoefficient", betaSEP[0]);
                record.set(groupName + "LogisticAddStandardError", betaSEP[1]);
            } else {
                GenotypePhenotypeCleaner.copyPhenotypeRow(phenotypes, t, worker.phenotypeRow);
                Object[] processedData = processData(geneCoverages, cov, interaction, useInteraction, true, worker.phenotypeRow);
                double[][] X = (double[][]) processedData[0];
                double[] y = (double[]) processedData[1];

                if (X.length > 0) {
                    worker.logisticFullEst.reset(X, y, false);
                    try {
                        worker.logisticFullEst.fitLM5();
                        double[] coef = worker.logisticFullEst.getCoefs();
                        double[] se = worker.logisticFullEst.getSE();
                        p = worker.logisticFullEst.getCoefPValueWithTTest(1);
                        record.set(groupName + "LogisticAddP", p);
                        record.set(groupName + "LogisticAddCoefficient", coef[1]);
                        record.set(groupName + "LogisticAddStandardError", se[1]);
                    } catch (Exception e) {
                        setNaResult(record, groupName, "LogisticAdd");
                    }
                } else {
                    setNaResult(record, groupName, "LogisticAdd");
                }
            }
            worker.pValuesCCT[t].add(p);
        }
    }

    private void runThresholdLogistic(IRecord record, String regionName, double[] geneCoverages, double[][] cov, float[][] phenotypes,
                                      String[] phenotypeNames, boolean useInteraction, int[] interaction, WorkerContext worker) {
        if (phenotypes.length == 0 || phenotypes[0].length < 2) return;

        for (int t = 0; t < phenotypeNames.length; t++) {
            String groupName = phenotypeNames[t] + "_Assoc@" + regionName;
            double p = Double.NaN;

            GenotypePhenotypeCleaner.copyPhenotypeRow(phenotypes, t, worker.phenotypeRow);
            Object[] processedData = processData(geneCoverages, cov, interaction, useInteraction, worker.phenotypeRow);
            double[] x = (double[]) processedData[0];
            double[] y = (double[]) processedData[1];
            double[][] Z = (double[][]) processedData[2];

            if (x.length > 0) {
                worker.logisticThresholdEst.updateObservedData(y, x, Z);
                try {
                    worker.logisticThresholdEst.estimateParametersAndTestTwoStage(associationOptionSetting.getBootstrapPCut(), 12345, worker.logisticThresholdResult);
                    p = worker.logisticThresholdResult.pValueK;
                    record.set(groupName + "ThresholdLogisticP", p);
                    record.set(groupName + "ThresholdLogisticCut", worker.logisticThresholdResult.d_hat);
                    record.set(groupName + "ThresholdLogisticCoefficient", worker.logisticThresholdResult.k_hat);
                    record.set(groupName + "ThresholdLogisticStandardError", worker.logisticThresholdResult.k_stdErr);
                    record.set(groupName + "ThresholdLogisticPNominal", worker.logisticThresholdResult.pValueK_NormalFit);
                } catch (Exception e) {
                    setNaResult(record, groupName, "ThresholdLogistic");
                }
            } else {
                setNaResult(record, groupName, "ThresholdLogistic");
            }

            worker.pValuesCCT[t].add(p);
        }
    }

    private void runThresholdLinear(IRecord record, String regionName, double[] geneCoverages, double[][] cov, float[][] phenotypes,
                                    String[] phenotypeNames, boolean useInteraction, int[] interaction, WorkerContext worker) {
        if (phenotypes.length == 0 || phenotypes[0].length < 2) return;

        for (int t = 0; t < phenotypeNames.length; t++) {
            String groupName = phenotypeNames[t] + "_Assoc@" + regionName;
            double p = Double.NaN;
            GenotypePhenotypeCleaner.copyPhenotypeRow(phenotypes, t, worker.phenotypeRow);
            Object[] processedData = processData(geneCoverages, cov, interaction, useInteraction, worker.phenotypeRow);
            double[] x = (double[]) processedData[0];
            double[] y = (double[]) processedData[1];
            double[][] Z = (double[][]) processedData[2];

            if (x.length > 0) {
                worker.linearThresholdEst.updateObservedData(y, x, Z);
                try {
                    worker.linearThresholdEst.estimateParametersAndTestTwoStage(associationOptionSetting.getBootstrapPCut(), 12345, worker.linearThresholdResult);
                    p = worker.linearThresholdResult.pValueK;
                    record.set(groupName + "ThresholdLinearP", p);
                    record.set(groupName + "ThresholdLinearCut", worker.linearThresholdResult.d_hat);
                    record.set(groupName + "ThresholdLinearCoefficient", worker.linearThresholdResult.k_hat);
                    record.set(groupName + "ThresholdLinearStandardError", worker.linearThresholdResult.k_stdErr);
                    record.set(groupName + "ThresholdLinearPNominal", worker.linearThresholdResult.pValueK_NormalFit);
                } catch (Exception e) {
                    setNaResult(record, groupName, "ThresholdLinear");
                }
            } else {
                setNaResult(record, groupName, "ThresholdLinear");
            }
            worker.pValuesCCT[t].add(p);
        }
    }

    private void runLinear(IRecord record, String regionName, double[] geneCoverages, double[][] cov, float[][] phenotypes,
                           String[] phenotypeNames, boolean useInteraction, int[] interaction, WorkerContext worker) {
        if (phenotypes.length == 0 || phenotypes[0].length < 2) return;

        for (int t = 0; t < phenotypeNames.length; t++) {
            String groupName = phenotypeNames[t] + "_Assoc@";
            double[][] transposedGty = useInteraction ? jointInteractiveGTY(geneCoverages, cov, interaction) : new double[][]{geneCoverages};

            // 获取当前 phenotype 对应的专用 Estimator
            LinearRegressionGtyFast linearRegression = worker.linearFastEsts[t];

            // 改进：检查是否已预计算
            if (!linearRegression.isPreCalculated()) {
                GenotypePhenotypeCleaner.copyPhenotypeRow(phenotypes, t, worker.phenotypeRow);
                linearRegression.preCalculate(worker.phenotypeRow, cov);
            }

            double[] betaSEP = linearRegression.testSnp(transposedGty)[0];
            double p = betaSEP[2];

            if (p > 0.05) {
                record.set(groupName + "LinearAddP", p);
                record.set(groupName + "LinearAddCoefficient", betaSEP[0]);
                record.set(groupName + "LinearAddStandardError", betaSEP[1]);
            } else {
                GenotypePhenotypeCleaner.copyPhenotypeRow(phenotypes, t, worker.phenotypeRow);
                Object[] processedData = processData(geneCoverages, cov, interaction, useInteraction, true, worker.phenotypeRow);
                double[][] X = (double[][]) processedData[0];
                double[] y = (double[]) processedData[1];

                if (X.length > 0) {
                    worker.linearFullEst.reset(X, y, false);
                    try {
                        worker.linearFullEst.fit();
                        p = worker.linearFullEst.calculatePValues()[1];
                        record.set(groupName + "LinearAddP", p);
                        record.set(groupName + "LinearAddCoefficient", worker.linearFullEst.beta(1));
                        record.set(groupName + "LinearAddStandardError", worker.linearFullEst.getSE()[1]);
                    } catch (Exception e) {
                        setNaResult(record, groupName, "LinearAdd");
                    }
                } else {
                    setNaResult(record, groupName, "LinearAdd");
                }
            }
            worker.pValuesCCT[t].add(p);
        }
    }

    private void fillNaResults(IRecord record, String[] phenotypeNames, Set<String> methodsNames, String fieldName) {
        for (String phenotypeName : phenotypeNames) {
            String groupName = phenotypeName + "_Assoc@";
            if (methodsNames.contains("logistic-add")) setNaResult(record, groupName, fieldName + "LogisticAdd");
            if (methodsNames.contains("linear-add")) setNaResult(record, groupName, fieldName + "LinearAdd");
            if (methodsNames.contains("tlinear")) setNaResult(record, groupName, fieldName + "ThresholdLinear");
            if (methodsNames.contains("tlogistic")) setNaResult(record, groupName, fieldName + "ThresholdLogistic");
        }
    }

    private void setNaResult(IRecord record, String groupName, String method) {
        record.set(groupName + method + "P", Double.NaN);
        record.set(groupName + method + "Coefficient", Double.NaN);
        record.set(groupName + method + "StandardError", Double.NaN);
        if (method.contains("Threshold")) {
            record.set(groupName + method + "Cut", Double.NaN);
            record.set(groupName + method + "PNominal", Double.NaN);
        }
    }

    private ECCWriter createECCWriter(String[] phenotypeNames, Set<String> methodsNames, IFieldGroupMeta regionGroup, int nThreads) throws IOException {
        FieldSchema writeFields = new FieldSchema();
        writeFields.addField("Gene@GeneSymbol", FieldType.string)
                .addField("Gene@Chromosome", FieldType.string)
                .addField("Gene@StartPos", FieldType.varInt32)
                .addField("Gene@EndPos", FieldType.varInt32);

        for (String phenotypeName : phenotypeNames) {
            String groupName = phenotypeName + "_Assoc";
            final FieldGroupMeta fields = new FieldGroupMeta(groupName);
            for (FieldMeta field : regionGroup) {
                if (methodsNames.contains("logistic-add")) {
                    fields.addField(field.simpleName() + "LogisticAddP", FieldType.float64);
                    fields.addField(field.simpleName() + "LogisticAddCoefficient", FieldType.float64);
                    fields.addField(field.simpleName() + "LogisticAddStandardError", FieldType.float64);
                }
                if (methodsNames.contains("tlogistic")) {
                    fields.addField(field.simpleName() + "ThresholdLogisticP", FieldType.float64);
                    fields.addField(field.simpleName() + "ThresholdLogisticCut", FieldType.float64);
                    fields.addField(field.simpleName() + "ThresholdLogisticCoefficient", FieldType.float64);
                    fields.addField(field.simpleName() + "ThresholdLogisticStandardError", FieldType.float64);
                    fields.addField(field.simpleName() + "ThresholdLogisticPNominal", FieldType.float64);
                }
                if (methodsNames.contains("linear-add")) {
                    fields.addField(field.simpleName() + "LinearAddP", FieldType.float64);
                    fields.addField(field.simpleName() + "LinearAddCoefficient", FieldType.float64);
                    fields.addField(field.simpleName() + "LinearAddStandardError", FieldType.float64);
                }
                if (methodsNames.contains("tlinear")) {
                    fields.addField(field.simpleName() + "ThresholdLinearP", FieldType.float64);
                    fields.addField(field.simpleName() + "ThresholdLinearCut", FieldType.float64);
                    fields.addField(field.simpleName() + "ThresholdLinearCoefficient", FieldType.float64);
                    fields.addField(field.simpleName() + "ThresholdLinearStandardError", FieldType.float64);
                    fields.addField(field.simpleName() + "ThresholdLinearPNominal", FieldType.float64);
                }
            }
            fields.addField("CCT_P", FieldType.float64);
            writeFields.addFields(fields);
        }
        ECCWriter instance = new ECCOutputOption(outputFile).addFields(writeFields).instance(nThreads);
        instance.addOption(ECCOptionItem.of("RefGenome", "hg38"));
        return instance;
    }

    // 用于普通逻辑回归 (Logistic-Add / Linear-Add)，生成全设计矩阵 X
    private Object[] processData(double[] geno, double[][] covData, int[] paraList, boolean hasInteraction, boolean addIntercept, double[] phenotypes) {
        int validSubjects = 0;
        for (double g : geno) if (!Double.isNaN(g)) validSubjects++;
        if (validSubjects == 0) return new Object[]{new double[0][0], new double[0]};

        int covCols = (covData != null && covData.length > 0 && covData[0] != null) ? covData[0].length : 0;
        int interactionCols = 0;
        if (hasInteraction && covCols > 0)
            interactionCols = (paraList == null || paraList.length == 0) ? covCols : paraList.length;
        int gtyCol = 1;
        int interceptCol = addIntercept ? 1 : 0;
        int totalCols = interceptCol + gtyCol + covCols + interactionCols;

        double[][] X = new double[validSubjects][totalCols]; // 注意这里是大写 X
        double[] y = new double[validSubjects];
        int currentRow = 0;

        for (int i = 0; i < geno.length; i++) {
            double gty = geno[i];
            if (Double.isNaN(gty)) continue;
            y[currentRow] = phenotypes[i];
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
        return new Object[]{X, y};
    }

    // 用于阈值模型 (Threshold-Logistic / Threshold-Linear)，生成 x 向量和 Z 矩阵
    private Object[] processData(double[] geno, double[][] covData, int[] paraList, boolean hasInteraction, double[] phenotypes) {
        int validSubjects = 0;
        for (double g : geno) if (!Double.isNaN(g)) validSubjects++;
        if (validSubjects == 0) return new Object[]{new double[0][0], new double[0]};

        int covCols = (covData != null && covData.length > 0 && covData[0] != null) ? covData[0].length : 0;
        int interactionCols = 0;
        if (hasInteraction && covCols > 0)
            interactionCols = (paraList == null || paraList.length == 0) ? covCols : paraList.length;
        int gtyCol = 1;
        boolean addIntercept = false;
        int interceptCol = addIntercept ? 1 : 0;
        int totalCols = interceptCol + gtyCol + covCols + interactionCols;

        double[] x = new double[validSubjects]; // 注意这里是小写 x (scalar vector)
        double[][] Z = new double[validSubjects][totalCols - 1]; // Z matrix (covariates)
        if (Z[0].length == 0) Z = null;
        double[] y = new double[validSubjects];
        int currentRow = 0;

        for (int i = 0; i < geno.length; i++) {
            double gty = geno[i];
            if (Double.isNaN(gty)) continue;
            y[currentRow] = phenotypes[i];
            x[currentRow] = gty;

            // Z 矩阵填充
            int currentCol = 0;
            // 填充 Covariates 到 Z
            if (covCols > 0 && Z != null) {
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
        return new Object[]{x, y, Z};
    }

    private double[][] jointInteractiveGTY(double[] geno, double[][] covData, int[] paraList) {
        if (covData == null || covData.length == 0 || covData[0] == null || covData[0].length == 0)
            return new double[][]{geno};
        int n = geno.length;
        int interactionCount = (paraList != null && paraList.length > 0) ? paraList.length : covData[0].length;
        double[][] newGty = new double[1 + interactionCount][n];
        System.arraycopy(geno, 0, newGty[0], 0, n);
        for (int i = 0; i < n; i++) {
            double gty = geno[i];
            double[] COV = covData[i];
            if (Double.isNaN(gty)) {
                for (int j = 0; j < interactionCount; j++) newGty[j + 1][i] = Double.NaN;
                continue;
            }
            if (paraList == null || paraList.length == 0) {
                for (int j = 0; j < COV.length; j++) newGty[j + 1][i] = gty * COV[j];
            } else {
                for (int j = 0; j < paraList.length; j++) {
                    int covIndex = paraList[j] - 1;
                    if (covIndex >= 0 && covIndex < COV.length) newGty[j + 1][i] = gty * COV[covIndex];
                    else newGty[j + 1][i] = Double.NaN;
                }
            }
        }
        return newGty;
    }

    private String digest() {
        StringBuilder sb = new StringBuilder();
        sb.append(GlobalPedIndividuals.getPhenotypeNames()).append("|");
        sb.append(GlobalPedIndividuals.getCovariableNames()).append("|");
        sb.append(associationOptionSetting.toString()).append("|");
        return ITrack.digest(sb.toString());
    }
}