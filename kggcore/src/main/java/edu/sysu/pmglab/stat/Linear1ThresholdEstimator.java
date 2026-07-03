package edu.sysu.pmglab.stat;

import cern.colt.list.DoubleArrayList;
import cern.jet.stat.Probability;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.plot.PValuePainter;
import org.apache.commons.math3.distribution.ChiSquaredDistribution;
import org.apache.commons.math3.random.RandomDataGenerator;
import org.apache.commons.math3.stat.descriptive.DescriptiveStatistics;
import org.ejml.data.DMatrixRMaj;
import org.ejml.dense.row.CommonOps_DDRM;
import org.ejml.dense.row.factory.LinearSolverFactory_DDRM;
import org.ejml.interfaces.linsol.LinearSolverDense;

import java.util.*;
import java.util.concurrent.Callable;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.stream.Collectors;

/**
 * 线性回归单阈值模型估计器 - 具备统计严谨性的最终版 (V3.6 L)
 *
 * <p>该版本在 V3.5 的基础上，加入了对弱信号下 d_hat 不可识别性的处理，是最终的生产级版本：</p>
 * <ol>
 *   <li><b>条件性报告 d_hat</b>:
 *     <ul>
 *       <li>引入了 `dhatReportPValueThreshold` 参数 (默认为 0.05)。</li>
 *       <li>只有当阈值效应 `k` 的最终P值显著时（小于该阈值），才会报告 d_hat 的点估计。</li>
 *       <li>如果P值不显著，d_hat 将被设置为 NaN，并给出提示，以防止对由噪音驱动的、无意义的估计值进行错误解读。</li>
 *     </ul>
 *   </li>
 *   <li><b>分层RSS搜索 (Hierarchical RSS Search)</b>:
 *     <ul>
 *       <li><b>阶段一 (粗略RSS搜索)</b>: 对稀疏网格上的每个点执行完整的OLS回归，直接比较RSS，以保证找到正确的全局最优区域。</li>
 *       <li><b>阶段二 (精细RSS搜索)</b>: 在第一阶段找到的最佳点周围，进行一次密集的、同样基于RSS的局部搜索，以获得高精度的 d_hat。</li>
 *     </ul>
 *   </li>
 *   <li><b>保持所有先前优势</b>: 继承了自适应Bootstrap的高效率和所有底层性能优化。</li>
 * </ol>
 *
 * @author Your Name/Team
 * @version 3.6 L
 */
public class Linear1ThresholdEstimator {
    // ================== 内部依赖类 ==================
    static class LinearRegressionGtyFast {
        private boolean isPreCalculated;
        private DMatrixRMaj residuals;
        private DMatrixRMaj invXtX;
        private double residualVariance;
        private DMatrixRMaj xCovT;
        private int nSamples;
        private int nCovars;
        private DMatrixRMaj g_vector;
        private DMatrixRMaj term2_vec;
        private DMatrixRMaj tempVec;

        public LinearRegressionGtyFast() {
            this.isPreCalculated = false;
        }

        public void preCalculate(double[] yPhenotype, double[][] covariates) {
            this.nSamples = yPhenotype.length;
            if (nSamples == 0) throw new IllegalArgumentException("表型数据不能为空。");

            DMatrixRMaj y = new DMatrixRMaj(yPhenotype);
            DMatrixRMaj xCov = createDesignMatrixWithIntercept(covariates, nSamples);
            this.xCovT = CommonOps_DDRM.transpose(xCov, null);
            this.nCovars = xCov.getNumCols();

            DMatrixRMaj xtx = new DMatrixRMaj(nCovars, nCovars);
            CommonOps_DDRM.multTransA(xCov, xCov, xtx);
            this.invXtX = new DMatrixRMaj(nCovars, nCovars);
            LinearSolverDense<DMatrixRMaj> solver = LinearSolverFactory_DDRM.symmPosDef(nCovars);
            if (!solver.setA(xtx)) {
                solver = LinearSolverFactory_DDRM.qr(nCovars, nCovars);
                if (!solver.setA(xtx)) throw new RuntimeException("矩阵 X'X 奇异，零模型无法拟合。");
            }
            solver.invert(this.invXtX);

            DMatrixRMaj xty = new DMatrixRMaj(nCovars, 1);
            CommonOps_DDRM.mult(this.xCovT, y, xty);
            DMatrixRMaj betaNull = new DMatrixRMaj(nCovars, 1);
            CommonOps_DDRM.mult(this.invXtX, xty, betaNull);

            DMatrixRMaj yHatNull = new DMatrixRMaj(nSamples, 1);
            CommonOps_DDRM.mult(xCov, betaNull, yHatNull);
            this.residuals = new DMatrixRMaj(nSamples, 1);
            CommonOps_DDRM.subtract(y, yHatNull, this.residuals);

            if (nSamples <= nCovars) throw new IllegalArgumentException("样本数必须大于协变量数。");
            double rss = CommonOps_DDRM.dot(this.residuals, this.residuals);
            this.residualVariance = rss / (nSamples - nCovars);

            this.g_vector = new DMatrixRMaj(nSamples, 1);
            this.term2_vec = new DMatrixRMaj(nCovars, 1);
            this.tempVec = new DMatrixRMaj(nCovars, 1);
            this.isPreCalculated = true;
        }

        public double[][] testSnp(double[][] genotypes) {
            if (!isPreCalculated) throw new IllegalStateException("必须在测试SNP之前调用 preCalculate() 方法。");
            return testSingleSnpFastPath(genotypes[0]);
        }

        private double[][] testSingleSnpFastPath(double[] genotype) {
            for (int i = 0; i < nSamples; i++) this.g_vector.data[i] = genotype[i];
            double Uj = CommonOps_DDRM.dot(this.g_vector, this.residuals);
            double gTg = CommonOps_DDRM.dot(this.g_vector, this.g_vector);
            CommonOps_DDRM.mult(this.xCovT, this.g_vector, this.term2_vec);
            CommonOps_DDRM.mult(this.invXtX, this.term2_vec, this.tempVec);
            double term2 = CommonOps_DDRM.dot(this.term2_vec, this.tempVec);
            double Vj_unscaled = gTg - term2;
            if (Vj_unscaled <= 1e-8) return new double[][]{{Double.NaN, Double.NaN, 1.0}};
            double beta = Uj / Vj_unscaled;
            double se = Math.sqrt(this.residualVariance / Vj_unscaled);
            double chiSq = (beta * beta) / (se * se);
            double pValue = Probability.chiSquareComplemented(1, chiSq);
            return new double[][]{{beta, se, pValue}};
        }

        public static DMatrixRMaj createDesignMatrixWithIntercept(double[][] covariates, int nSamples) {
            int nCovars = (covariates != null && covariates.length > 0 && covariates[0] != null) ? covariates[0].length : 0;
            DMatrixRMaj designMatrix = new DMatrixRMaj(nSamples, 1 + nCovars);
            for (int i = 0; i < nSamples; i++) {
                designMatrix.set(i, 0, 1.0);
                if (covariates != null && nCovars > 0 && covariates[i] != null) {
                    for (int j = 0; j < nCovars; j++) designMatrix.set(i, 1 + j, covariates[i][j]);
                }
            }
            return designMatrix;
        }
    }


    // ================== 结果和内部数据结构 ==================
    public static class ThresholdModelResult {
        public double b_hat = Double.NaN;
        public double k_hat = Double.NaN;
        public double[] z_hat;
        public double d_hat = Double.NaN;
        public double rss = Double.POSITIVE_INFINITY;
        public double k_stdErr = Double.NaN;
        public double k_tStat = Double.NaN;
        public double pValueK = Double.NaN;
        public double pValueK_NormalFit = Double.NaN;

        @Override
        public String toString() {
            String z_hat_str = "N/A";
            if (z_hat != null && z_hat.length > 0)
                z_hat_str = Arrays.stream(z_hat).mapToObj(val -> String.format("%.4f", val)).collect(Collectors.joining(", "));
            return "ThresholdModelResult{\n" + "  b_hat=" + String.format("%.4f", b_hat) + ", \n  k_hat=" + String.format("%.4f", k_hat) + ", \n  z_hat=[" + z_hat_str + "]" + ", \n  d_hat=" + String.format("%.4f", d_hat) + ", \n  rss=" + String.format("%.4f", rss) + ", \n  k_stdErr=" + String.format("%.4f", k_stdErr) + ", \n  k_tStat=" + String.format("%.4f", k_tStat) + ", \n  pValueK (Final)=" + (Double.isNaN(pValueK) ? "NaN" : String.format("%.6e", pValueK)) + "\n" + ", \n  pValueK (Normal Fit)=" + (Double.isNaN(pValueK_NormalFit) ? "NaN" : String.format("%.6e", pValueK_NormalFit)) + "\n}";
        }
    }

    private static class ModelFitDetails {
        public double b_hat = Double.NaN;
        public double k_hat = Double.NaN;
        public double[] z_hat;
        public double d_hat = Double.NaN;
        public double rss = Double.POSITIVE_INFINITY;
        public double k_stdErr = Double.NaN;
        public double k_tStat = Double.NaN;
    }

    private static class LinearRegressionResult {
        double[] coefficients;
        double[] stdErrors;
        double rss = Double.POSITIVE_INFINITY;
        boolean converged = false;
    }

    private static class ThresholdCandidateResult {
        final double d;
        final double metric;

        ThresholdCandidateResult(double d, double metric) {
            this.d = d;
            this.metric = metric;
        }
    }

    // ================== 类成员变量 ==================
    private double[] y_orig;
    private double[] X_scalar_orig;
    private double[][] Z_orig;
    private int N;
    private int p;
    private double tauMinProportion = 0.10;
    private int numBootstrapReplications = 10000;
    private int coarseGridNum = 200;
    private int fineGridNum = 80;
    private int mThreads = 1;
    private int minBootstrapReplications = 200;
    private int bootstrapBatchSize = 100;
    private double dhatReportPValueThreshold = 0.05;


    // ================== 构造函数和配置方法 ==================
    public void updateObservedData(double[] y, double[] X_scalar_param, double[][] Z_param) {
        this.y_orig = Objects.requireNonNull(y, "Response variable y cannot be null.").clone();
        this.N = y.length;
        if (N == 0) throw new IllegalArgumentException("Input data cannot be empty.");
        Objects.requireNonNull(X_scalar_param, "Threshold variable X cannot be null.");
        if (X_scalar_param.length != N) throw new IllegalArgumentException("X_scalar length must match Y length.");
        this.X_scalar_orig = X_scalar_param.clone();
        if (Z_param != null) {
            if (Z_param.length != N) throw new IllegalArgumentException("Z length must match Y length.");
            this.p = (N > 0 && Z_param[0] != null) ? Z_param[0].length : 0;
            this.Z_orig = new double[Z_param.length][];
            for (int i = 0; i < Z_param.length; i++) {
                if (Z_param[i] != null) this.Z_orig[i] = Z_param[i].clone();
                else if (this.p > 0) this.Z_orig[i] = new double[this.p];
            }
        } else {
            this.Z_orig = null;
            this.p = 0;
        }
        //  this.mThreads = Math.max(1, Runtime.getRuntime().availableProcessors() - 1);
    }

    public void setTauMinProportion(double tau) {
        if (tau <= 0 || tau >= 0.5) throw new IllegalArgumentException("tauMinProportion must be between 0 and 0.5.");
        this.tauMinProportion = tau;
    }

    public void setNumBootstrapReplications(int num) {
        this.numBootstrapReplications = Math.max(0, num);
    }

    public void setMThreads(int threads) {
        this.mThreads = Math.max(1, threads);
    }

    public void setMinBootstrapReplications(int minReps) {
        if (minReps <= 0) throw new IllegalArgumentException("minBootstrapReplications must be greater than 0.");
        this.minBootstrapReplications = minReps;
    }

    public void setBootstrapBatchSize(int batchSize) {
        if (batchSize <= 0) throw new IllegalArgumentException("bootstrapBatchSize must be greater than 0.");
        this.bootstrapBatchSize = batchSize;
    }

    public void setCoarseGridNum(int gridNum) {
        if (gridNum < 10) throw new IllegalArgumentException("Coarse grid number must be at least 10.");
        this.coarseGridNum = gridNum;
    }

    public void setFineGridNum(int gridNum) {
        if (gridNum < 10) throw new IllegalArgumentException("Fine grid number must be at least 10.");
        this.fineGridNum = gridNum;
    }

    public void setDhatReportPValueThreshold(double pValueThreshold) {
        this.dhatReportPValueThreshold = pValueThreshold;
    }


    // ================== 核心估计逻辑 ==================
    public ThresholdModelResult estimateParametersAndTestTwoStage(double screeningAlpha, int randSeed) {
        ModelFitDetails initialFit = estimateParametersInternal(this.y_orig, false);
        ThresholdModelResult finalResult = new ThresholdModelResult();
        if (initialFit.rss == Double.POSITIVE_INFINITY || Double.isNaN(initialFit.k_hat)) {
            System.err.println("Stage 1: Initial fit failed. Skipping Bootstrap.");
            finalResult.rss = initialFit.rss;
            finalResult.b_hat = initialFit.b_hat;
            finalResult.k_hat = initialFit.k_hat;
            finalResult.z_hat = initialFit.z_hat != null ? initialFit.z_hat.clone() : null;
            finalResult.d_hat = initialFit.d_hat;
            finalResult.k_stdErr = initialFit.k_stdErr;
            finalResult.k_tStat = initialFit.k_tStat;
            return finalResult;
        }
        finalResult.b_hat = initialFit.b_hat;
        finalResult.k_hat = initialFit.k_hat;
        finalResult.z_hat = initialFit.z_hat != null ? initialFit.z_hat.clone() : null;
        finalResult.d_hat = initialFit.d_hat;
        finalResult.rss = initialFit.rss;
        finalResult.k_stdErr = initialFit.k_stdErr;
        finalResult.k_tStat = initialFit.k_tStat;
        double nominalPValue = 1.0;
        if (!Double.isNaN(finalResult.k_tStat)) {
            nominalPValue = Probability.chiSquareComplemented(1, Math.pow(finalResult.k_tStat, 2));
            //System.out.println("  Stage 1: Nominal (screening) F-test p-value: " + String.format("%.4e", nominalPValue));
        } else {
            //System.out.println("  Stage 1: Could not calculate nominal p-value.");
        }
        finalResult.pValueK = nominalPValue;
        if (nominalPValue < screeningAlpha && this.numBootstrapReplications > 0) {
            //System.out.println("  Stage 1 p-value < " + screeningAlpha + ". Proceeding to Adaptive Bootstrap (" + this.numBootstrapReplications + " max reps).");
            LinearRegressionResult h0Fit = estimateH0Linear(this.y_orig);
            if (!h0Fit.converged) {
                System.err.println("Stage 2: H0 fit failed for Bootstrap. Bootstrap p-value will be NaN.");
                return finalResult;
            }
            List<Double> bootstrap_t_stats = runAdaptiveBootstrap(h0Fit, randSeed, finalResult.k_tStat, screeningAlpha);
            if (Double.isNaN(finalResult.k_tStat) || bootstrap_t_stats.isEmpty()) {
                finalResult.pValueK = Double.NaN;
            } else {
                long countExceeding = bootstrap_t_stats.stream().filter(t_b -> Math.abs(t_b) >= Math.abs(finalResult.k_tStat)).count();
                finalResult.pValueK = (double) (countExceeding + 1.0) / (bootstrap_t_stats.size() + 1.0);
                //System.out.println("  Stage 2: Final Bootstrap p-value: " + String.format("%.4f", finalResult.pValueK) + " (based on " + bootstrap_t_stats.size() + " reps)");
                calculateNormalFitPValue(finalResult, bootstrap_t_stats);
            }
        } else if (this.numBootstrapReplications > 0) {
            //System.out.println("  Stage 1 p-value >= " + screeningAlpha + ". Skipping Bootstrap confirmation.");
        } else {
            //System.out.println("  Bootstrap skipped as numBootstrapReplications is 0.");
        }

        if (finalResult.pValueK > this.dhatReportPValueThreshold) {
            //System.out.println("\n  NOTE: Threshold effect 'k' is not significant (p=" + String.format("%.3f", finalResult.pValueK) + " > " + this.dhatReportPValueThreshold + ").");
            //System.out.println("        The point estimate d_hat=" + String.format("%.4f", finalResult.d_hat) + " is not statistically identifiable and will be reported as NaN.");
            finalResult.d_hat = Double.NaN;
        }
        return finalResult;
    }

    private ModelFitDetails estimateParametersInternal(double[] currentY, boolean isBootstrapRun) {
        if (isBootstrapRun) {
            List<ThresholdCandidateResult> candidates = runFastScreening(currentY, true, this.coarseGridNum);
            if (candidates.isEmpty()) return new ModelFitDetails();
            candidates.sort(Comparator.comparingDouble(c -> -c.metric)); // Max ChiSq
            double d_hat = candidates.get(0).d;
            return fitFinalModel(currentY, d_hat);
        } else {
            double d_hat = runHierarchicalRssSearch(currentY);
            if (Double.isNaN(d_hat)) return new ModelFitDetails();
            return fitFinalModel(currentY, d_hat);
        }
    }

    private double runHierarchicalRssSearch(double[] currentY) {
        List<ThresholdCandidateResult> coarseCandidates = runRssSearch(currentY, createGrid(this.X_scalar_orig, this.coarseGridNum));
        if (coarseCandidates.isEmpty()) return Double.NaN;
        coarseCandidates.sort(Comparator.comparingDouble(c -> c.metric)); // Min RSS
        double d_coarse = coarseCandidates.get(0).d;

        double[] coarseGrid = createGrid(this.X_scalar_orig, this.coarseGridNum);
        if (coarseGrid.length < 2) return d_coarse;
        double step = coarseGrid[1] - coarseGrid[0];
        double[] fineGrid = createGridInRange(d_coarse - step, d_coarse + step, this.fineGridNum);

        List<ThresholdCandidateResult> fineCandidates = runRssSearch(currentY, fineGrid);
        if (fineCandidates.isEmpty()) return d_coarse;
        fineCandidates.sort(Comparator.comparingDouble(c -> c.metric)); // Min RSS

        return fineCandidates.get(0).d;
    }

    private List<ThresholdCandidateResult> runRssSearch(double[] currentY, double[] grid) {
        ExecutorService executor = Executors.newFixedThreadPool(this.mThreads);
        List<Future<List<ThresholdCandidateResult>>> futures = new ArrayList<>();
        int chunkSize = (int) Math.ceil((double) grid.length / this.mThreads);

        for (int i = 0; i < grid.length; i += chunkSize) {
            final int start = i;
            final int end = Math.min(grid.length, i + chunkSize);
            Callable<List<ThresholdCandidateResult>> task = () -> {
                List<ThresholdCandidateResult> localResults = new ArrayList<>();
                for (int j = start; j < end; j++) {
                    double d_candidate = grid[j];
                    int countRegime1 = 0;
                    for (int k = 0; k < N; k++) if (this.X_scalar_orig[k] >= d_candidate) countRegime1++;
                    int countRegime0 = N - countRegime1;
                    if (countRegime0 < N * tauMinProportion || countRegime1 < N * tauMinProportion) continue;

                    double[][] designMatrix = new double[N][1 + p];
                    for (int k = 0; k < N; k++) {
                        designMatrix[k][0] = (this.X_scalar_orig[k] >= d_candidate) ? 1.0 : 0.0;
                        if (p > 0 && Z_orig != null && Z_orig[k] != null)
                            System.arraycopy(Z_orig[k], 0, designMatrix[k], 1, p);
                    }
                    LinearRegressionResult fit = fitFullLinearModel(designMatrix, currentY);
                    if (fit.converged) {
                        localResults.add(new ThresholdCandidateResult(d_candidate, fit.rss));
                    }
                }
                return localResults;
            };
            futures.add(executor.submit(task));
        }

        executor.shutdown();
        List<ThresholdCandidateResult> results = new ArrayList<>();
        try {
            for (Future<List<ThresholdCandidateResult>> future : futures) results.addAll(future.get());
        } catch (Exception e) {
            Thread.currentThread().interrupt();
            System.err.println("RSS search was interrupted: " + e.getMessage());
        }
        return results;
    }

    private List<Double> runAdaptiveBootstrap(LinearRegressionResult h0Fit, int randSeed, double original_k_tStat, double alpha) {
        if (Double.isNaN(original_k_tStat)) return Collections.emptyList();
        double[][] designMatrixH0 = (p > 0) ? Z_orig : new double[N][0];
        DMatrixRMaj X_H0 = LinearRegressionGtyFast.createDesignMatrixWithIntercept(designMatrixH0, N);
        DMatrixRMaj beta_H0 = new DMatrixRMaj(h0Fit.coefficients);
        DMatrixRMaj y_hat_H0 = new DMatrixRMaj(N, 1);
        CommonOps_DDRM.mult(X_H0, beta_H0, y_hat_H0);
        DMatrixRMaj residuals_H0 = new DMatrixRMaj(N, 1);
        CommonOps_DDRM.subtract(new DMatrixRMaj(y_orig), y_hat_H0, residuals_H0);
        List<Double> bootstrap_t_stats = Collections.synchronizedList(new ArrayList<>(numBootstrapReplications));
        ExecutorService bootstrapExecutor = Executors.newFixedThreadPool(this.mThreads);
        RandomDataGenerator outerRandomGen = new RandomDataGenerator();
        outerRandomGen.reSeed(randSeed);
        int repsDone = 0;
        while (repsDone < numBootstrapReplications) {
            int currentBatchSize = (repsDone == 0) ? Math.min(minBootstrapReplications, numBootstrapReplications) : Math.min(bootstrapBatchSize, numBootstrapReplications - repsDone);
            List<Future<Double>> futures = new ArrayList<>(currentBatchSize);
            for (int i = 0; i < currentBatchSize; i++) {
                final long seed = outerRandomGen.nextLong(Long.MIN_VALUE, Long.MAX_VALUE);
                futures.add(bootstrapExecutor.submit(() -> {
                    RandomDataGenerator localRandomGen = new RandomDataGenerator();
                    localRandomGen.reSeed(seed);
                    double[] y_boot = new double[N];
                    for (int j = 0; j < N; j++) {
                        int resampleIdx = localRandomGen.nextInt(0, N - 1);
                        y_boot[j] = y_hat_H0.get(j, 0) + residuals_H0.get(resampleIdx, 0);
                    }
                    ModelFitDetails bootFit = estimateParametersInternal(y_boot, true);
                    return (bootFit != null && !Double.isNaN(bootFit.k_tStat) && !Double.isInfinite(bootFit.k_tStat)) ? bootFit.k_tStat : Double.NaN;
                }));
            }
            for (Future<Double> future : futures) {
                try {
                    Double t_stat = future.get();
                    if (t_stat != null && !Double.isNaN(t_stat)) {
                        bootstrap_t_stats.add(t_stat);
                    }
                } catch (Exception e) {
                    System.err.println("Error in bootstrap task: " + e.getMessage());
                }
            }
            repsDone += currentBatchSize;
            if (repsDone >= minBootstrapReplications && repsDone < numBootstrapReplications) {
                long countExceeding = bootstrap_t_stats.stream().filter(t_b -> Math.abs(t_b) >= Math.abs(original_k_tStat)).count();
                double p_current = (double) (countExceeding + 1.0) / (bootstrap_t_stats.size() + 1.0);
                double se = Math.sqrt(p_current * (1 - p_current) / bootstrap_t_stats.size());
                double p_lower_bound = p_current - 1.96 * se;
                if (p_lower_bound > alpha) {
                    //System.out.println("  Adaptive Bootstrap: Stopping early at " + repsDone + " replications.");
                    //System.out.println("  Reason: P-value lower bound (" + String.format("%.4f", p_lower_bound) + ") > alpha (" + alpha + ").");
                    break;
                }
            }
        }
        bootstrapExecutor.shutdown();
        return bootstrap_t_stats;
    }

    private List<ThresholdCandidateResult> runFastScreening(double[] currentY, boolean isBootstrapRun, int gridNum) {
        double[] d_grid = createGrid(this.X_scalar_orig, gridNum);
        if (d_grid.length == 0) return Collections.emptyList();
        LinearRegressionGtyFast gwas = new LinearRegressionGtyFast();
        gwas.preCalculate(currentY, this.Z_orig);
        ExecutorService executor = Executors.newFixedThreadPool(this.mThreads);
        List<Future<List<ThresholdCandidateResult>>> futures = new ArrayList<>();
        int chunkSize = (int) Math.ceil((double) d_grid.length / this.mThreads);
        for (int i = 0; i < d_grid.length; i += chunkSize) {
            final int start = i;
            final int end = Math.min(d_grid.length, i + chunkSize);
            Callable<List<ThresholdCandidateResult>> task = () -> {
                List<ThresholdCandidateResult> localResults = new ArrayList<>();
                double[][] genotypeHolder = new double[1][N];
                double[] indicator = genotypeHolder[0];
                for (int j = start; j < end; j++) {
                    double d_candidate = d_grid[j];
                    int countRegime1 = 0;
                    for (int k = 0; k < N; k++) {
                        indicator[k] = (this.X_scalar_orig[k] >= d_candidate) ? 1.0 : 0.0;
                        if (indicator[k] == 1.0) countRegime1++;
                    }
                    int countRegime0 = N - countRegime1;
                    if ((isBootstrapRun && (countRegime0 < 2 || countRegime1 < 2)) ||
                            (!isBootstrapRun && (countRegime0 < N * tauMinProportion || countRegime1 < N * tauMinProportion))) {
                        continue;
                    }
                    double[][] testResult = gwas.testSnp(genotypeHolder);
                    double pValue = testResult[0][2];
                    if (Double.isNaN(pValue) || pValue >= 1.0) continue;
                    double chiSq = new ChiSquaredDistribution(1).inverseCumulativeProbability(1 - pValue);
                    if (!Double.isNaN(chiSq) && !Double.isInfinite(chiSq)) {
                        localResults.add(new ThresholdCandidateResult(d_candidate, chiSq));
                    }
                }
                return localResults;
            };
            futures.add(executor.submit(task));
        }
        executor.shutdown();
        List<ThresholdCandidateResult> results = new ArrayList<>();
        try {
            for (Future<List<ThresholdCandidateResult>> future : futures) {
                results.addAll(future.get());
            }
        } catch (Exception e) {
            Thread.currentThread().interrupt();
            System.err.println("Fast screening was interrupted: " + e.getMessage());
        }
        return results;
    }

    private ModelFitDetails fitFinalModel(double[] currentY, double d_hat) {
        double[][] finalDesignMatrix = new double[N][1 + p];
        for (int i = 0; i < N; i++) {
            finalDesignMatrix[i][0] = (this.X_scalar_orig[i] >= d_hat) ? 1.0 : 0.0;
            if (p > 0 && Z_orig != null && Z_orig[i] != null) {
                System.arraycopy(Z_orig[i], 0, finalDesignMatrix[i], 1, p);
            }
        }
        LinearRegressionResult finalFit = fitFullLinearModel(finalDesignMatrix, currentY);
        ModelFitDetails finalResultDetails = new ModelFitDetails();
        finalResultDetails.d_hat = d_hat;
        if (finalFit.converged) {
            finalResultDetails.rss = finalFit.rss;
            finalResultDetails.b_hat = finalFit.coefficients[0];
            finalResultDetails.k_hat = finalFit.coefficients[1];
            if (p > 0) {
                finalResultDetails.z_hat = new double[p];
                System.arraycopy(finalFit.coefficients, 2, finalResultDetails.z_hat, 0, p);
            } else {
                finalResultDetails.z_hat = new double[0];
            }
            if (finalFit.stdErrors != null && finalFit.stdErrors.length > 1) {
                finalResultDetails.k_stdErr = finalFit.stdErrors[1];
                if (!Double.isNaN(finalResultDetails.k_stdErr) && finalResultDetails.k_stdErr > 1e-9) {
                    finalResultDetails.k_tStat = finalResultDetails.k_hat / finalResultDetails.k_stdErr;
                }
            }
        }
        return finalResultDetails;
    }

    private LinearRegressionResult estimateH0Linear(double[] yData) {
        double[][] designMatrixH0 = (this.p > 0 && this.Z_orig != null) ? this.Z_orig : new double[this.N][0];
        return fitFullLinearModel(designMatrixH0, yData);
    }

    private LinearRegressionResult fitFullLinearModel(double[][] designMatrix, double[] yResponse) {
        LinearRegressionResult result = new LinearRegressionResult();
        int numPredictors = (designMatrix != null && N > 0 && designMatrix[0] != null) ? designMatrix[0].length : 0;
        int numParams = 1 + numPredictors;
        if (N <= numParams) {
            return result;
        }
        DMatrixRMaj X = LinearRegressionGtyFast.createDesignMatrixWithIntercept(designMatrix, N);
        DMatrixRMaj y = new DMatrixRMaj(yResponse);
        DMatrixRMaj XtX = new DMatrixRMaj(numParams, numParams);
        CommonOps_DDRM.multTransA(X, X, XtX);
        LinearSolverDense<DMatrixRMaj> solver = LinearSolverFactory_DDRM.symmPosDef(numParams);
        if (!solver.setA(XtX)) {
            solver = LinearSolverFactory_DDRM.qr(numParams, numParams);
            if (!solver.setA(XtX)) return result;
        }
        DMatrixRMaj invXtX = new DMatrixRMaj(numParams, numParams);
        solver.invert(invXtX);
        DMatrixRMaj Xty = new DMatrixRMaj(numParams, 1);
        CommonOps_DDRM.multTransA(X, y, Xty);
        DMatrixRMaj beta = new DMatrixRMaj(numParams, 1);
        CommonOps_DDRM.mult(invXtX, Xty, beta);
        result.coefficients = beta.getData();
        DMatrixRMaj y_hat = new DMatrixRMaj(N, 1);
        CommonOps_DDRM.mult(X, beta, y_hat);
        DMatrixRMaj residuals = new DMatrixRMaj(N, 1);
        CommonOps_DDRM.subtract(y, y_hat, residuals);
        result.rss = CommonOps_DDRM.dot(residuals, residuals);
        double residualVariance = result.rss / (N - numParams);
        result.stdErrors = new double[numParams];
        for (int i = 0; i < numParams; i++) {
            double var = residualVariance * invXtX.get(i, i);
            result.stdErrors[i] = (var >= 0) ? Math.sqrt(var) : Double.NaN;
        }
        result.converged = true;
        return result;
    }

    private static double[] createGrid(double[] data, int gridNum) {
        if (data == null || data.length == 0) return new double[0];
        double minX = Double.MAX_VALUE, maxX = -Double.MAX_VALUE;
        for (double val : data) {
            if (val < minX) minX = val;
            if (val > maxX) maxX = val;
        }
        return createGridInRange(minX, maxX, gridNum);
    }

    private static double[] createGridInRange(double min, double max, int gridNum) {
        if (min >= max) return new double[]{min};
        double[] grid = new double[gridNum];
        double step = (max - min) / (gridNum - 1);
        for (int i = 0; i < gridNum; i++) grid[i] = min + i * step;
        return grid;
    }

    private void calculateNormalFitPValue(ThresholdModelResult result, List<Double> bootstrap_t_stats) {
        if (bootstrap_t_stats == null || bootstrap_t_stats.size() < 30) {
            //System.out.println("  Stage 2: Not enough successful bootstrap samples for Normal fit.");
            return;
        }
        DescriptiveStatistics stats = new DescriptiveStatistics();
        bootstrap_t_stats.forEach(stats::addValue);
        double mean_t_boot = stats.getMean();
        double std_t_boot = stats.getStandardDeviation();
        //System.out.println("  Stage 2: Bootstrap t_stats details: N_boot_samples=" + stats.getN() + ", Mean=" + String.format("%.4f", mean_t_boot) + ", StdDev=" + String.format("%.4f", std_t_boot));
        if (std_t_boot > 1e-9) {
            double pValNormal = 2 * Probability.normal(-Math.abs(result.k_tStat));
            result.pValueK_NormalFit = pValNormal;
            //System.out.println("  Stage 2: Bootstrap p-value (Normal Fit): " + String.format("%.6e", result.pValueK_NormalFit));
        } else {
            //System.out.println("  Stage 2: StdDev of bootstrap t_stats too small for Normal fit.");
        }
    }


    // ================== Main方法用于测试 ==================
    public static void main(String[] args) {
        //System.out.println("=================================================");
        //System.out.println("    SCENARIO 1: STRONG EFFECT (k=1.2)");
        testTypeIError(1000, 1000, 0.05);
        System.out.println("    EXPECTATION: Accurate d_hat, should complete most/all bootstrap replications.");
        System.out.println("=================================================");
        runSimulation(0.2, 25.0, 4999, 0.05);

        System.out.println("\n\n");

        System.out.println("=================================================");
        System.out.println("    SCENARIO 2: WEAK EFFECT (k=0.1)");
        System.out.println("    EXPECTATION: d_hat reported as NaN due to non-significant p-value.");
        System.out.println("=================================================");
        runSimulation(0.1, 25.0, 4999, 0.10);

        System.out.println("\n\n");

        System.out.println("=================================================");
        System.out.println("    SCENARIO 3: NULL EFFECT (k=0.0)");
        System.out.println("    EXPECTATION: Should stop bootstrap early, d_hat reported as NaN.");
        System.out.println("=================================================");
        runSimulation(0.0, 5.0, 4999, 0.05);
    }

    private static void testTypeIError(int nSimulations, int nSamples, double targetAlpha) {
        System.out.println("\n[Test 1] H0 (No Effect)");
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(2024);
        int p_cov = 2;
        double[] x = new double[nSamples];
        double[][] z = new double[nSamples][p_cov];
        double[] y = new double[nSamples];
        Linear1ThresholdEstimator estimator = new Linear1ThresholdEstimator();
        estimator.setNumBootstrapReplications(4000);
        estimator.setMThreads(10);

        Linear1ThresholdEstimator.ThresholdModelResult result = new Linear1ThresholdEstimator.ThresholdModelResult();
        int positiveCount = 0;
        DoubleArrayList pValues = new DoubleArrayList();

        for (int sim = 0; sim < nSimulations; sim++) {
            for (int i = 0; i < nSamples; i++) {
                x[i] = rng.nextUniform(0, 100);
                z[i][0] = rng.nextGaussian(0, 1);
                z[i][1] = rng.nextGaussian(0, 1);
                double expectation = 0.5 + 0.5 * z[i][0] - 0.5 * z[i][1];
                y[i] = expectation + rng.nextGaussian(0, 2.0);
            }
            estimator.updateObservedData(y, x, z);
            result = estimator.estimateParametersAndTestTwoStage(0.5, 12345 + sim);
            if (!Double.isNaN(result.pValueK)) {
                pValues.add(result.pValueK);
                if (result.pValueK < targetAlpha) positiveCount++;
            }
        }
        System.out.println("Observed Rate: " + String.format("%.4f", (double) positiveCount / pValues.size()));

        // QQ Plot check

        try {

            double pValueTolerationLevel = 1E-10;
            DList<String> legs = DList.init();
            DList<DoubleArrayList> pList = DList.init();
            legs.add("Error");
            pList.add(pValues);
            PValuePainter painter = new PValuePainter(350, 300);
            String plotFilePath = "./TypeI_LinearV5.pdf";
            painter.drawMultipleQQPlotPDF(pList, legs, null, plotFilePath, pValueTolerationLevel);
        } catch (Exception e) {
        }


    }


    private static void runSimulation(double k_true, double d_true, int numBootstrap, double screeningAlpha) {
        int N_samples = 10000;
        int p_dim = 2;
        double maxXValue = 50;
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(2025);

        double[] y_data = new double[N_samples];
        double[] X_data_scalar = new double[N_samples];
        double[][] Z_data = (p_dim > 0) ? new double[N_samples][p_dim] : null;

        double b_true = 0.5;
        double[] z_true = (p_dim > 0) ? new double[]{0.5, -0.3} : null;
        double error_sd = 2.0;

        System.out.println("--- Generating Test Data (Linear Model V3.6) ---");
        System.out.println("True params: b=" + b_true + ", k=" + k_true + ", d_true=" + d_true + (p_dim > 0 ? ", z=" + Arrays.toString(z_true) : ""));

        for (int i = 0; i < N_samples; i++) {
            X_data_scalar[i] = rng.nextUniform(0, maxXValue);
            if (p_dim > 0) {
                Z_data[i] = new double[p_dim];
                for (int j = 0; j < p_dim; j++) Z_data[i][j] = rng.nextGaussian(0, 1);
            }
            int I_val = (X_data_scalar[i] >= d_true) ? 1 : 0;
            double expectation = b_true + k_true * I_val;
            if (p_dim > 0 && z_true != null) for (int j = 0; j < p_dim; j++) expectation += Z_data[i][j] * z_true[j];
            y_data[i] = expectation + rng.nextGaussian(0, error_sd);
        }

        Linear1ThresholdEstimator estimator = new Linear1ThresholdEstimator();

        estimator.setTauMinProportion(0.05);
        estimator.setNumBootstrapReplications(numBootstrap);
        estimator.setCoarseGridNum(200);
        estimator.setFineGridNum(50);
        estimator.setMThreads(Runtime.getRuntime().availableProcessors());
        estimator.setMinBootstrapReplications(200);
        estimator.setBootstrapBatchSize(100);
        estimator.setDhatReportPValueThreshold(0.05);
        estimator.updateObservedData(y_data, X_data_scalar, Z_data);
        System.out.println("\n--- Starting Estimation (Linear V3.6 - Final Version) ---");
        System.out.println("Settings: coarseGrid=" + estimator.coarseGridNum + ", fineGrid=" + estimator.fineGridNum + ", maxBootstrap=" + estimator.numBootstrapReplications);

        long startTime = System.currentTimeMillis();
        ThresholdModelResult result = estimator.estimateParametersAndTestTwoStage(screeningAlpha, 12345);
        long endTime = System.currentTimeMillis();

        System.out.println("\nEstimation (Linear V3.6) finished in " + (endTime - startTime) + " ms.");
        System.out.println("\n--- Estimation Results (Linear V3.6) ---");
        System.out.println(result);

        System.out.println("\nTrue params for comparison: b=" + String.format("%.4f", b_true) + ", k=" + String.format("%.4f", k_true) + ", d_true=" + String.format("%.4f", d_true) + (p_dim > 0 && z_true != null ? ", z=" + Arrays.stream(z_true).mapToObj(val -> String.format("%.4f", val)).collect(Collectors.joining(", ", "[", "]")) : ""));
    }
}