package edu.sysu.pmglab.stat;

import cern.jet.stat.Probability;
import org.apache.commons.math3.random.RandomDataGenerator;
import org.apache.commons.math3.stat.descriptive.DescriptiveStatistics;
import org.ejml.data.DMatrixRMaj;
import org.ejml.dense.row.CommonOps_DDRM;
import org.ejml.dense.row.factory.LinearSolverFactory_DDRM;
import org.ejml.interfaces.linsol.LinearSolverDense;

import java.util.*;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.stream.Collectors;

/**
 * 逻辑回归单阈值模型估计器 - 高性能生产级版本 (V3.5 Optimized)
 * <p>
 * 优化重点：
 * 1. 修复了多线程并发竞争导致的计算错误。
 * 2. 解决了线程池死锁风险 (Bootstrap嵌套并行问题)。
 * 3. 实现了 Zero-GC 的逻辑回归迭代，极大提升 N=50,000 下的性能。
 * 4. 采用分位数网格搜索，适应非均匀分布数据。
 * </p>
 */
public class Logistic1ThresholdEstimator {

    // ================== 1. 线程安全的快速 Score Test 类 ==================
    static class LogisticRegressionGtyFast {
        // 只读数据，多线程共享是安全的
        private boolean isPreCalculated;
        private DMatrixRMaj residuals;      // (Y - mu)
        private DMatrixRMaj invHessianNull; // (X^T W X)^-1
        private DMatrixRMaj w0;             // Weights under H0
        private DMatrixRMaj xCovT_W0;       // X^T * W
        private int nSamples;
        private int nCovars;

        public LogisticRegressionGtyFast() {
            this.isPreCalculated = false;
        }

        public void preCalculate(double[] yPhenotype, double[][] covariates) {
            this.nSamples = yPhenotype.length;
            if (nSamples == 0) throw new IllegalArgumentException("表型数据不能为空。");

            // 使用低级矩阵操作以提升性能
            DMatrixRMaj y = new DMatrixRMaj(yPhenotype.length, 1, true, yPhenotype);
            DMatrixRMaj xCov = createDesignMatrixWithIntercept(covariates, nSamples);
            this.nCovars = xCov.getNumCols();

            DMatrixRMaj beta = new DMatrixRMaj(nCovars, 1);
            final int maxIter = 25;
            final double tolerance = 1e-6;

            // 预分配内存，避免循环内 new
            DMatrixRMaj eta = new DMatrixRMaj(nSamples, 1);
            DMatrixRMaj mu = new DMatrixRMaj(nSamples, 1);
            DMatrixRMaj xCovT = new DMatrixRMaj(nCovars, nSamples);
            CommonOps_DDRM.transpose(xCov, xCovT);

            DMatrixRMaj w = new DMatrixRMaj(nSamples, 1);
            DMatrixRMaj hessian = new DMatrixRMaj(nCovars, nCovars);
            DMatrixRMaj resid_iter = new DMatrixRMaj(nSamples, 1);
            DMatrixRMaj score = new DMatrixRMaj(nCovars, 1);
            DMatrixRMaj delta = new DMatrixRMaj(nCovars, 1);

            LinearSolverDense<DMatrixRMaj> solver = LinearSolverFactory_DDRM.lu(nCovars);

            // IRLS 迭代求解零模型
            for (int i = 0; i < maxIter; i++) {
                CommonOps_DDRM.mult(xCov, beta, eta); // eta = X * beta

                // 计算 mu 和 w
                for (int j = 0; j < nSamples; j++) {
                    double p = 1.0 / (1.0 + Math.exp(-eta.get(j, 0)));
                    mu.set(j, 0, p);
                    w.set(j, 0, Math.max(p * (1.0 - p), 1e-8));
                }

                // 计算 Hessian: X^T * W * X
                hessian.zero();
                for (int r = 0; r < nCovars; r++) {
                    for (int c = r; c < nCovars; c++) {
                        double sum = 0;
                        for (int k = 0; k < nSamples; k++) {
                            sum += xCov.get(k, r) * w.get(k, 0) * xCov.get(k, c);
                        }
                        hessian.set(r, c, sum);
                        if (r != c) hessian.set(c, r, sum);
                    }
                }

                if (!solver.setA(hessian)) {
                    solver = LinearSolverFactory_DDRM.qr(nCovars, nCovars);
                    if (!solver.setA(hessian)) throw new RuntimeException("矩阵奇异，零模型无法拟合。");
                }

                CommonOps_DDRM.subtract(y, mu, resid_iter); // y - mu
                CommonOps_DDRM.mult(xCovT, resid_iter, score); // X^T * (y - mu)
                solver.solve(score, delta);
                CommonOps_DDRM.add(beta, delta, beta);

                if (CommonOps_DDRM.elementMaxAbs(delta) < tolerance) break;
            }

            // 最终计算 residuals 和 w0，供 testSnp 使用
            CommonOps_DDRM.mult(xCov, beta, eta);
            DMatrixRMaj mu0 = new DMatrixRMaj(nSamples, 1);
            this.w0 = new DMatrixRMaj(nSamples, 1);
            for (int j = 0; j < nSamples; j++) {
                double p = 1.0 / (1.0 + Math.exp(-eta.get(j, 0)));
                mu0.set(j, 0, p);
                this.w0.set(j, 0, Math.max(p * (1.0 - p), 1e-8));
            }

            this.residuals = new DMatrixRMaj(nSamples, 1);
            CommonOps_DDRM.subtract(y, mu0, this.residuals);

            // 预计算 invHessianNull 和 xCovT_W0
            DMatrixRMaj hessianNull = new DMatrixRMaj(nCovars, nCovars);
            this.xCovT_W0 = new DMatrixRMaj(nCovars, nSamples);

            for (int c = 0; c < nCovars; c++) {
                for (int s = 0; s < nSamples; s++) {
                    this.xCovT_W0.set(c, s, xCovT.get(c, s) * this.w0.get(s, 0));
                }
            }

            CommonOps_DDRM.mult(this.xCovT_W0, xCov, hessianNull);
            solver.setA(hessianNull);
            this.invHessianNull = new DMatrixRMaj(nCovars, nCovars);
            solver.invert(this.invHessianNull);

            this.isPreCalculated = true;
        }

        /**
         * 线程安全的 Score Test。
         * 关键修复：所有计算使用局部变量或原生数组，避免多线程写入同一个成员变量。
         */
        public double testSnp(double[] genotype) {
            if (!isPreCalculated) throw new IllegalStateException("必须在测试SNP之前调用 preCalculate() 方法。");

            // 1. 计算 Uj = G^T * (Y - mu)
            // 使用原生数组循环代替 DMatrixRMaj，速度更快且无 GC
            double Uj = 0;
            double[] resData = residuals.data;
            for (int i = 0; i < nSamples; i++) {
                Uj += genotype[i] * resData[i];
            }

            // 2. 计算 Term 1: G^T * W * G
            double term1 = 0;
            double[] w0Data = w0.data;
            for (int i = 0; i < nSamples; i++) {
                // genotype[i] 通常是 0 或 1，如果是 0 则无需计算，但为了通用性保留乘法
                if (genotype[i] != 0) {
                    term1 += genotype[i] * w0Data[i] * genotype[i];
                }
            }

            // 3. 计算 Term 2: (G^T W X) * inv(H) * (X^T W G)
            // Step A: tempVec1 = X^T * W * G
            // 这里 G 是 N*1，X^T*W 是 p*N。结果是 p*1。
            double[] tempVec1 = new double[nCovars];
            double[] xCovTW0Data = xCovT_W0.data; // 按行存储
            // 手动矩阵乘法
            for (int r = 0; r < nCovars; r++) {
                double sum = 0;
                int rowOffset = r * nSamples;
                for (int c = 0; c < nSamples; c++) {
                    if (genotype[c] != 0) {
                        sum += xCovTW0Data[rowOffset + c] * genotype[c];
                    }
                }
                tempVec1[r] = sum;
            }

            // Step B: tempVec2 = invHessianNull * tempVec1
            double[] tempVec2 = new double[nCovars];
            double[] invHData = invHessianNull.data;
            for (int r = 0; r < nCovars; r++) {
                double sum = 0;
                int rowOffset = r * nCovars;
                for (int c = 0; c < nCovars; c++) {
                    sum += invHData[rowOffset + c] * tempVec1[c];
                }
                tempVec2[r] = sum;
            }

            // Step C: dot(tempVec1, tempVec2)
            double term2 = 0;
            for (int i = 0; i < nCovars; i++) {
                term2 += tempVec1[i] * tempVec2[i];
            }

            double Vj = term1 - term2;
            if (Vj <= 1e-8) return Double.NaN;

            return Uj * Uj / Vj; // ChiSq
        }

        private static DMatrixRMaj createDesignMatrixWithIntercept(double[][] covariates, int nSamples) {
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

    // ================== 结果数据结构 ==================
    public static class ThresholdModelResult {
        public double b_hat = Double.NaN;
        public double k_hat = Double.NaN;
        public double[] z_hat;
        public double d_hat = Double.NaN;
        public double logLikelihood = Double.NEGATIVE_INFINITY;
        public double k_stdErr = Double.NaN;
        public double k_tStat = Double.NaN;
        public double pValueK = Double.NaN;
        public double pValueK_NormalFit = Double.NaN;

        @Override
        public String toString() {
            String z_hat_str = (z_hat != null && z_hat.length > 0) ?
                    Arrays.stream(z_hat).mapToObj(val -> String.format("%.4f", val)).collect(Collectors.joining(", ")) : "N/A";
            return String.format("ThresholdModelResult{\n  b_hat=%.4f, \n  k_hat=%.4f, \n  z_hat=[%s], \n  d_hat=%.4f, \n  LL=%.4f, \n  k_se=%.4f, \n  k_t=%.4f, \n  p(K)=%.6e, \n  p(Norm)=%.6e\n}",
                    b_hat, k_hat, z_hat_str, d_hat, logLikelihood, k_stdErr, k_tStat, pValueK, pValueK_NormalFit);
        }
    }

    private static class ModelFitDetails {
        public double b_hat = Double.NaN;
        public double k_hat = Double.NaN;
        public double[] z_hat;
        public double d_hat = Double.NaN;
        public double logLikelihood = Double.NEGATIVE_INFINITY;
        public double k_stdErr = Double.NaN;
        public double k_tStat = Double.NaN;
    }

    private static class LogisticRegressionResult {
        double[] coefficients;
        double[] stdErrors;
        double logLikelihood = Double.NEGATIVE_INFINITY;
        boolean converged = false;
    }

    private static class ThresholdCandidateResult {
        final double d;
        final double metric; // LogLikelihood or ChiSq

        ThresholdCandidateResult(double d, double metric) {
            this.d = d;
            this.metric = metric;
        }
    }

    // ================== 核心成员变量 ==================
    private double[] y_int_orig;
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

    // 复用线程池，避免反复创建销毁
    private ExecutorService sharedExecutor;

    private final int MAX_ITER_LOGISTIC = 25;
    private final double CONVERGENCE_TOL_LOGISTIC = 1e-6;

    // ================== 配置方法 ==================
    public void updateObservedData(double[] y, double[] X_scalar_param, double[][] Z_param) {
        this.y_int_orig = Objects.requireNonNull(y).clone();
        this.N = y.length;
        if (N == 0) throw new IllegalArgumentException("Empty data");
        this.X_scalar_orig = X_scalar_param.clone();
        if (Z_param != null) {
            this.p = (N > 0 && Z_param[0] != null) ? Z_param[0].length : 0;
            this.Z_orig = new double[Z_param.length][];
            for (int i = 0; i < Z_param.length; i++)
                this.Z_orig[i] = Z_param[i] != null ? Z_param[i].clone() : new double[this.p];
        } else {
            this.Z_orig = null;
            this.p = 0;
        }
    }

    public void setTauMinProportion(double tau) { this.tauMinProportion = tau; }
    public void setNumBootstrapReplications(int num) { this.numBootstrapReplications = num; }
    public void setMThreads(int threads) { this.mThreads = Math.max(1, threads); }
    public void setMinBootstrapReplications(int minReps) { this.minBootstrapReplications = minReps; }
    public void setBootstrapBatchSize(int batchSize) { this.bootstrapBatchSize = batchSize; }
    public void setCoarseGridNum(int gridNum) { this.coarseGridNum = gridNum; }
    public void setFineGridNum(int gridNum) { this.fineGridNum = gridNum; }
    public void setDhatReportPValueThreshold(double val) { this.dhatReportPValueThreshold = val; }

    // ================== 主估计算法 ==================

    public ThresholdModelResult estimateParametersAndTestTwoStage(double screeningAlpha, int randSeed) {
        // 初始化线程池
        this.sharedExecutor = Executors.newFixedThreadPool(this.mThreads);

        try {
            // 1. 原始数据估计 (两阶段搜索)
            ModelFitDetails initialFit = estimateParametersInternal(this.y_int_orig, false);
            ThresholdModelResult finalResult = new ThresholdModelResult();

            copyFitToResult(initialFit, finalResult);

            if (initialFit.logLikelihood == Double.NEGATIVE_INFINITY || Double.isNaN(initialFit.k_hat)) {
                return finalResult;
            }

            // 计算名义 P 值
            double nominalPValue = 1.0;
            if (!Double.isNaN(finalResult.k_tStat)) {
                nominalPValue = Probability.chiSquareComplemented(1, Math.pow(finalResult.k_tStat, 2));
            }
            finalResult.pValueK = nominalPValue;

            // 2. 自适应 Bootstrap
            if (nominalPValue < screeningAlpha && this.numBootstrapReplications > 0) {
                ModelFitDetails h0Fit = estimateH0Logistic(this.y_int_orig);
                if (!Double.isNaN(h0Fit.b_hat)) {
                    List<Double> bootstrap_t_stats = runAdaptiveBootstrap(
                            h0Fit.b_hat,
                            (h0Fit.z_hat != null) ? h0Fit.z_hat : new double[0],
                            randSeed,
                            finalResult.k_tStat,
                            screeningAlpha
                    );

                    if (!bootstrap_t_stats.isEmpty()) {
                        long countExceeding = bootstrap_t_stats.stream().filter(t_b -> Math.abs(t_b) >= Math.abs(finalResult.k_tStat)).count();
                        finalResult.pValueK = (countExceeding + 1.0) / (bootstrap_t_stats.size() + 1.0);
                        calculateNormalFitPValue(finalResult, bootstrap_t_stats);
                    } else {
                        finalResult.pValueK = Double.NaN;
                    }
                }
            }

            // 3. d_hat 报告阈值检查
            if (finalResult.pValueK > this.dhatReportPValueThreshold) {
                finalResult.d_hat = Double.NaN;
            }
            return finalResult;

        } finally {
            // 必须关闭线程池
            this.sharedExecutor.shutdownNow();
        }
    }

    private void copyFitToResult(ModelFitDetails fit, ThresholdModelResult res) {
        res.b_hat = fit.b_hat;
        res.k_hat = fit.k_hat;
        res.z_hat = fit.z_hat;
        res.d_hat = fit.d_hat;
        res.logLikelihood = fit.logLikelihood;
        res.k_stdErr = fit.k_stdErr;
        res.k_tStat = fit.k_tStat;
    }

    private ModelFitDetails estimateParametersInternal(double[] currentY, boolean isBootstrapRun) {
        if (isBootstrapRun) {
            // Bootstrap 时使用快速 Score Test
            // 注意：此时我们已经在线程池的任务中，所以内部 runFastScreening 必须串行执行，避免死锁
            List<ThresholdCandidateResult> candidates = runFastScreening(currentY, true, this.coarseGridNum);
            if (candidates.isEmpty()) return new ModelFitDetails();
            candidates.sort(Comparator.comparingDouble(c -> -c.metric)); // Max ChiSq
            return fitFinalModel(currentY, candidates.get(0).d);
        } else {
            // 原始数据分析使用完整的 Log-Likelihood 搜索 (并行)
            double d_hat = runHierarchicalLogLikelihoodSearch(currentY);
            if (Double.isNaN(d_hat)) return new ModelFitDetails();
            return fitFinalModel(currentY, d_hat);
        }
    }

    // ================== 搜索策略 ==================

    private double runHierarchicalLogLikelihoodSearch(double[] currentY) {
        // 1. Coarse Search (基于分位数网格)
        double[] adaptiveGrid = createGrid(this.X_scalar_orig, this.coarseGridNum, this.tauMinProportion);
        // Stage 1 并行执行
        List<ThresholdCandidateResult> coarseCandidates = runLogLikelihoodSearch(currentY, adaptiveGrid, false);

        if (coarseCandidates.isEmpty()) return Double.NaN;
        coarseCandidates.sort(Comparator.comparingDouble(c -> -c.metric));
        double d_coarse = coarseCandidates.get(0).d;

        // 2. Fine Search (局部细化)
        // 确定局部搜索范围
        double rangeWindow = 0.0;
        if (adaptiveGrid.length > 1) {
            int idx = -1;
            for (int i = 0; i < adaptiveGrid.length; i++) {
                if (adaptiveGrid[i] == d_coarse) { idx = i; break; }
            }
            if (idx != -1) {
                double leftGap = (idx > 0) ? adaptiveGrid[idx] - adaptiveGrid[idx - 1] : 0;
                double rightGap = (idx < adaptiveGrid.length - 1) ? adaptiveGrid[idx + 1] - adaptiveGrid[idx] : 0;
                rangeWindow = Math.max(leftGap, rightGap);
            }
        }
        // 保底范围
        if (rangeWindow == 0 && adaptiveGrid.length > 0) {
            rangeWindow = (adaptiveGrid[adaptiveGrid.length - 1] - adaptiveGrid[0]) / (double) this.coarseGridNum;
            if (rangeWindow == 0) rangeWindow = 0.1;
        }

        double[] fineGrid = createGridInRange(d_coarse - rangeWindow, d_coarse + rangeWindow, this.fineGridNum);
        // Stage 2 并行执行
        List<ThresholdCandidateResult> fineCandidates = runLogLikelihoodSearch(currentY, fineGrid, false);

        if (fineCandidates.isEmpty()) return d_coarse;
        fineCandidates.sort(Comparator.comparingDouble(c -> -c.metric));
        return fineCandidates.get(0).d;
    }

    private List<ThresholdCandidateResult> runLogLikelihoodSearch(double[] currentY, double[] grid, boolean forceSerial) {
        List<ThresholdCandidateResult> results = new ArrayList<>();
        // 如果强制串行或者 grid 很小，直接单线程运行
        if (forceSerial || this.mThreads <= 1 || grid.length < this.mThreads) {
            results.addAll(executeLLSearchChunk(grid, 0, grid.length, currentY));
            return results;
        }

        // 并行执行
        List<Future<List<ThresholdCandidateResult>>> futures = new ArrayList<>();
        int chunkSize = Math.max(1, (int) Math.ceil((double) grid.length / this.mThreads));

        for (int i = 0; i < grid.length; i += chunkSize) {
            final int start = i;
            final int end = Math.min(grid.length, i + chunkSize);
            futures.add(this.sharedExecutor.submit(() -> executeLLSearchChunk(grid, start, end, currentY)));
        }

        try {
            for (Future<List<ThresholdCandidateResult>> f : futures) results.addAll(f.get());
        } catch (Exception e) {
            e.printStackTrace();
        }
        return results;
    }

    // 提取出来的 Log-Likelihood 搜索逻辑，供串行/并行复用
    private List<ThresholdCandidateResult> executeLLSearchChunk(double[] grid, int start, int end, double[] currentY) {
        List<ThresholdCandidateResult> localResults = new ArrayList<>();
        double[][] designMatrix = new double[N][1 + p]; // 预分配

        for (int j = start; j < end; j++) {
            double d_candidate = grid[j];
            int countRegime1 = 0;
            for (int k = 0; k < N; k++) if (this.X_scalar_orig[k] >= d_candidate) countRegime1++;
            int countRegime0 = N - countRegime1;

            if (countRegime0 < N * tauMinProportion || countRegime1 < N * tauMinProportion) continue;

            for (int k = 0; k < N; k++) {
                designMatrix[k][0] = (this.X_scalar_orig[k] >= d_candidate) ? 1.0 : 0.0;
                if (p > 0 && Z_orig != null && Z_orig[k] != null)
                    System.arraycopy(Z_orig[k], 0, designMatrix[k], 1, p);
            }

            LogisticRegressionResult fit = fitFullLogisticModel(designMatrix, currentY, null);
            if (fit.converged) {
                localResults.add(new ThresholdCandidateResult(d_candidate, fit.logLikelihood));
            }
        }
        return localResults;
    }

    private List<ThresholdCandidateResult> runFastScreening(double[] currentY, boolean isBootstrapRun, int gridNum) {
        double[] d_grid = createGrid(this.X_scalar_orig, gridNum, this.tauMinProportion);
        if (d_grid.length == 0) return Collections.emptyList();

        LogisticRegressionGtyFast gwas = new LogisticRegressionGtyFast();
        gwas.preCalculate(currentY, this.Z_orig);

        List<ThresholdCandidateResult> results = new ArrayList<>();

        // 关键死锁修复：
        // 如果是 Bootstrap 运行 (isBootstrapRun=true)，说明当前代码已经在 Worker 线程中执行。
        // 此时绝不能再向 sharedExecutor 提交任务并等待结果，否则会耗尽线程池导致死锁。
        // 必须强制使用串行执行。
        boolean forceSerial = isBootstrapRun;

        if (forceSerial || this.mThreads <= 1 || d_grid.length < this.mThreads) {
            results.addAll(executeFastScreeningChunk(gwas, d_grid, 0, d_grid.length, isBootstrapRun));
            return results;
        }

        // 仅在主线程阶段并行
        List<Future<List<ThresholdCandidateResult>>> futures = new ArrayList<>();
        int chunkSize = Math.max(1, (int) Math.ceil((double) d_grid.length / this.mThreads));

        for (int i = 0; i < d_grid.length; i += chunkSize) {
            final int start = i;
            final int end = Math.min(d_grid.length, i + chunkSize);
            futures.add(this.sharedExecutor.submit(() -> executeFastScreeningChunk(gwas, d_grid, start, end, isBootstrapRun)));
        }

        try {
            for (Future<List<ThresholdCandidateResult>> f : futures) results.addAll(f.get());
        } catch (Exception e) {
            e.printStackTrace();
        }
        return results;
    }

    private List<ThresholdCandidateResult> executeFastScreeningChunk(LogisticRegressionGtyFast gwas, double[] grid, int start, int end, boolean isBootstrapRun) {
        List<ThresholdCandidateResult> localResults = new ArrayList<>();
        double[] indicator = new double[N]; // 线程局部变量，安全

        for (int j = start; j < end; j++) {
            double d_candidate = grid[j];
            int countRegime1 = 0;
            for (int k = 0; k < N; k++) {
                double val = (this.X_scalar_orig[k] >= d_candidate) ? 1.0 : 0.0;
                indicator[k] = val;
                if (val == 1.0) countRegime1++;
            }
            int countRegime0 = N - countRegime1;

            boolean valid = isBootstrapRun ? (countRegime0 >= 2 && countRegime1 >= 2)
                    : (countRegime0 >= N * tauMinProportion && countRegime1 >= N * tauMinProportion);
            if (!valid) continue;

            double chiSq = gwas.testSnp(indicator);
            if (!Double.isNaN(chiSq)) {
                localResults.add(new ThresholdCandidateResult(d_candidate, chiSq));
            }
        }
        return localResults;
    }

    // ================== Bootstrap 逻辑 ==================

    private List<Double> runAdaptiveBootstrap(double b0_H0, double[] z0_H0, int randSeed, double original_k_tStat, double alpha) {
        if (Double.isNaN(original_k_tStat)) return Collections.emptyList();

        List<Double> bootstrap_t_stats = Collections.synchronizedList(new ArrayList<>(numBootstrapReplications));
        RandomDataGenerator outerRandomGen = new RandomDataGenerator();
        outerRandomGen.reSeed(randSeed);

        // 预计算 H0 的线性预测值，避免在 bootstrap 循环中重复计算矩阵乘法
        double[] lp_H0_fixed = new double[N];
        for (int j = 0; j < N; j++) {
            double val = b0_H0;
            if (p > 0 && z0_H0.length > 0 && Z_orig[j] != null) {
                for (int k = 0; k < p; k++) val += Z_orig[j][k] * z0_H0[k];
            }
            lp_H0_fixed[j] = val;
        }

        int repsDone = 0;
        while (repsDone < numBootstrapReplications) {
            int currentBatchSize = (repsDone == 0) ? Math.min(minBootstrapReplications, numBootstrapReplications)
                    : Math.min(bootstrapBatchSize, numBootstrapReplications - repsDone);

            List<Future<Double>> futures = new ArrayList<>(currentBatchSize);
            for (int i = 0; i < currentBatchSize; i++) {
                final long seed = outerRandomGen.nextLong(Long.MIN_VALUE, Long.MAX_VALUE);
                // 提交任务到线程池。注意：这里是外层并行。
                // 内部调用的 estimateParametersInternal -> runFastScreening 会自动切换为串行，避免死锁。
                futures.add(this.sharedExecutor.submit(() -> {
                    RandomDataGenerator localRandomGen = new RandomDataGenerator();
                    localRandomGen.reSeed(seed);
                    double[] y_boot = new double[N];
                    for (int j = 0; j < N; j++) {
                        double prob_y1 = 1.0 / (1.0 + Math.exp(-lp_H0_fixed[j]));
                        y_boot[j] = (localRandomGen.nextUniform(0, 1) < prob_y1) ? 1.0 : 0.0;
                    }
                    ModelFitDetails bootFit = estimateParametersInternal(y_boot, true);
                    return (bootFit != null && !Double.isNaN(bootFit.k_tStat)) ? bootFit.k_tStat : Double.NaN;
                }));
            }

            for (Future<Double> f : futures) {
                try {
                    Double res = f.get();
                    if (res != null && !Double.isNaN(res)) bootstrap_t_stats.add(res);
                } catch (Exception e) {
                    e.printStackTrace();
                }
            }

            repsDone += currentBatchSize;

            if (repsDone >= minBootstrapReplications) {
                long count = bootstrap_t_stats.stream().filter(t -> Math.abs(t) >= Math.abs(original_k_tStat)).count();
                double p_curr = (count + 1.0) / (bootstrap_t_stats.size() + 1.0);
                double se = Math.sqrt(p_curr * (1 - p_curr) / bootstrap_t_stats.size());
                if (p_curr - 1.96 * se > alpha) break; // 提前停止
            }
        }
        return bootstrap_t_stats;
    }

    // ================== 高性能 Zero-GC 逻辑回归 ==================

    private ModelFitDetails fitFinalModel(double[] currentY, double d_hat) {
        double[][] finalDesignMatrix = new double[N][1 + p];
        for (int i = 0; i < N; i++) {
            finalDesignMatrix[i][0] = (this.X_scalar_orig[i] >= d_hat) ? 1.0 : 0.0;
            if (p > 0 && Z_orig != null && Z_orig[i] != null) {
                System.arraycopy(Z_orig[i], 0, finalDesignMatrix[i], 1, p);
            }
        }
        LogisticRegressionResult finalFit = fitFullLogisticModel(finalDesignMatrix, currentY, null);

        ModelFitDetails res = new ModelFitDetails();
        res.d_hat = d_hat;
        if (finalFit.converged) {
            res.logLikelihood = finalFit.logLikelihood;
            res.b_hat = finalFit.coefficients[0];
            res.k_hat = finalFit.coefficients[1];
            res.z_hat = new double[p];
            if (p > 0) System.arraycopy(finalFit.coefficients, 2, res.z_hat, 0, p);

            if (finalFit.stdErrors != null && finalFit.stdErrors.length > 1) {
                res.k_stdErr = finalFit.stdErrors[1];
                if (!Double.isNaN(res.k_stdErr) && res.k_stdErr > 1e-9) {
                    res.k_tStat = res.k_hat / res.k_stdErr;
                }
            }
        }
        return res;
    }

    private ModelFitDetails estimateH0Logistic(double[] yData) {
        ModelFitDetails h0Fit = new ModelFitDetails();
        double[][] designMatrix = (this.p > 0 && this.Z_orig != null) ? this.Z_orig : new double[this.N][0];
        LogisticRegressionResult res = fitFullLogisticModel(designMatrix, yData, null);
        if (res.converged) {
            h0Fit.b_hat = res.coefficients[0];
            h0Fit.z_hat = new double[p];
            if (p > 0 && res.coefficients.length > 1)
                System.arraycopy(res.coefficients, 1, h0Fit.z_hat, 0, p);
            h0Fit.logLikelihood = res.logLikelihood;
        }
        return h0Fit;
    }

    /**
     * 高性能逻辑回归拟合。
     * 关键优化：使用 DMatrixRMaj 和原位操作 (CommonOps_DDRM) 代替 SimpleMatrix，
     * 避免了海量临时对象的创建，极大减轻了 GC 压力。
     */
    private LogisticRegressionResult fitFullLogisticModel(double[][] designMatrix, double[] yResponse, double[] initialBeta) {
        int nObs = yResponse.length;
        int nCovars = (designMatrix[0] != null) ? designMatrix[0].length + 1 : 1; // Intercept + designMatrix

        LogisticRegressionResult result = new LogisticRegressionResult();

        // 1. 构造 X 矩阵
        DMatrixRMaj X = new DMatrixRMaj(nObs, nCovars);
        // 手动赋值比 SimpleMatrix 包装器快
        for (int i = 0; i < nObs; i++) {
            X.set(i, 0, 1.0);
            if (nCovars > 1) {
                for (int j = 1; j < nCovars; j++) X.set(i, j, designMatrix[i][j - 1]);
            }
        }
        DMatrixRMaj Y = new DMatrixRMaj(nObs, 1, true, yResponse);

        // 2. 预分配工作内存 (避免循环内分配)
        DMatrixRMaj beta = new DMatrixRMaj(nCovars, 1);
        if (initialBeta != null) beta.setData(initialBeta);

        // 循环外分配，循环内复用
        DMatrixRMaj prob = new DMatrixRMaj(nObs, 1);
        double[] weightsData = new double[nObs]; // 直接用数组存权重，方便计算 Hessian
        DMatrixRMaj resid = new DMatrixRMaj(nObs, 1);
        DMatrixRMaj gradient = new DMatrixRMaj(nCovars, 1);
        DMatrixRMaj hessian = new DMatrixRMaj(nCovars, nCovars);
        DMatrixRMaj delta = new DMatrixRMaj(nCovars, 1);
        DMatrixRMaj eta = new DMatrixRMaj(nObs, 1);

        DMatrixRMaj XT = new DMatrixRMaj(nCovars, nObs);
        CommonOps_DDRM.transpose(X, XT);

        LinearSolverDense<DMatrixRMaj> solver = LinearSolverFactory_DDRM.lu(nCovars);

        // 3. Newton-Raphson 迭代
        for (int iter = 0; iter < MAX_ITER_LOGISTIC; iter++) {
            CommonOps_DDRM.mult(X, beta, eta); // eta = X * beta

            double[] etaData = eta.data;
            double[] probData = prob.data;
            double[] residData = resid.data;

            // 计算 Prob, Weights, Resid
            for (int i = 0; i < nObs; i++) {
                double p_val = 1.0 / (1.0 + Math.exp(-etaData[i]));
                probData[i] = p_val;
                weightsData[i] = Math.max(p_val * (1.0 - p_val), 1e-8);
                residData[i] = Y.data[i] - p_val;
            }

            // Gradient = X^T * (Y - P)
            CommonOps_DDRM.mult(XT, resid, gradient);

            // Hessian = X^T * W * X
            // 针对 W 是对角阵的优化乘法: H_jk = sum(X_ij * W_ii * X_ik)
            hessian.zero();
            for (int r = 0; r < nCovars; r++) {
                for (int c = r; c < nCovars; c++) {
                    double val = 0.0;
                    for (int k = 0; k < nObs; k++) {
                        val += X.get(k, r) * weightsData[k] * X.get(k, c);
                    }
                    hessian.set(r, c, val);
                    if (r != c) hessian.set(c, r, val);
                }
            }

            // Solve H * delta = G
            if (!solver.setA(hessian)) {
                solver = LinearSolverFactory_DDRM.qr(nCovars, nCovars);
                if (!solver.setA(hessian)) {
                    result.converged = false;
                    return finalizeResult(result, beta, null);
                }
            }
            solver.solve(gradient, delta);

            CommonOps_DDRM.add(beta, delta, beta);

            if (CommonOps_DDRM.elementMaxAbs(delta) < CONVERGENCE_TOL_LOGISTIC) {
                result.converged = true;
                break;
            }
        }

        // 4. 计算最终统计量
        double ll = 0;
        CommonOps_DDRM.mult(X, beta, eta);
        for (int i = 0; i < nObs; i++) {
            double p_val = 1.0 / (1.0 + Math.exp(-eta.data[i]));
            ll += (Y.data[i] == 1) ? Math.log(p_val) : Math.log(1.0 - p_val);
            // 更新权重用于计算标准误
            weightsData[i] = Math.max(p_val * (1.0 - p_val), 1e-10);
        }
        result.logLikelihood = ll;

        // 重新计算 Hessian 用于标准误
        hessian.zero();
        for (int r = 0; r < nCovars; r++) {
            for (int c = r; c < nCovars; c++) {
                double val = 0.0;
                for (int k = 0; k < nObs; k++) {
                    val += X.get(k, r) * weightsData[k] * X.get(k, c);
                }
                hessian.set(r, c, val);
                if (r != c) hessian.set(c, r, val);
            }
        }

        solver.setA(hessian);
        DMatrixRMaj cov = new DMatrixRMaj(nCovars, nCovars);
        solver.invert(cov);

        return finalizeResult(result, beta, cov);
    }

    private LogisticRegressionResult finalizeResult(LogisticRegressionResult res, DMatrixRMaj beta, DMatrixRMaj cov) {
        res.coefficients = Arrays.copyOf(beta.data, beta.getNumElements());
        res.stdErrors = new double[beta.getNumElements()];
        if (cov != null) {
            for (int i = 0; i < res.stdErrors.length; i++) {
                double var = cov.get(i, i);
                res.stdErrors[i] = (var >= 0) ? Math.sqrt(var) : Double.NaN;
            }
        } else {
            Arrays.fill(res.stdErrors, Double.NaN);
        }
        return res;
    }

    // ================== 网格工具 ==================

    private double[] createGrid(double[] data, int gridNum, double tauMin) {
        if (data == null || data.length == 0) return new double[0];
        double[] sortedData = data.clone();
        Arrays.sort(sortedData);
        int n = sortedData.length;
        int minIndex = (int) Math.ceil(n * tauMin);
        int maxIndex = (int) Math.floor(n * (1.0 - tauMin));
        if (minIndex >= maxIndex) return new double[]{sortedData[n / 2]};

        double[] tempGrid = new double[gridNum];
        int count = 0;
        double indexStep = (double) (maxIndex - minIndex) / (double) (gridNum - 1);
        if (indexStep < 1.0) indexStep = 1.0;

        double lastVal = -Double.MAX_VALUE;
        for (int i = 0; i < gridNum; i++) {
            int idx = minIndex + (int) Math.round(i * indexStep);
            if (idx > maxIndex) idx = maxIndex;
            double val = sortedData[idx];
            if (val > lastVal + 1e-12) {
                tempGrid[count++] = val;
                lastVal = val;
            }
            if (idx == maxIndex) break;
        }
        if (count < gridNum) return Arrays.copyOf(tempGrid, count);
        return tempGrid;
    }

    private static double[] createGridInRange(double min, double max, int gridNum) {
        if (min >= max) return new double[]{min};
        double[] grid = new double[gridNum];
        double step = (max - min) / (gridNum - 1);
        for (int i = 0; i < gridNum; i++) grid[i] = min + i * step;
        return grid;
    }

    private void calculateNormalFitPValue(ThresholdModelResult result, List<Double> bootstrap_t_stats) {
        if (bootstrap_t_stats == null || bootstrap_t_stats.size() < 30) return;
        DescriptiveStatistics stats = new DescriptiveStatistics();
        bootstrap_t_stats.forEach(stats::addValue);
        double std_t_boot = stats.getStandardDeviation();
        if (std_t_boot > 1e-9) {
            result.pValueK_NormalFit = 2 * Probability.normal(-Math.abs(result.k_tStat));
        }
    }

    // ================== 测试入口 ==================
    public static void main(String[] args) {
        System.out.println("Running Optimized V3.5 (Thread-Safe, Deadlock-Free, Zero-GC)...");
        runSimulation(1.0, 5, 2000, 0.05); // 运行模拟
    }

    private static void runSimulation(double k_true, double d_true, int numBootstrap, double screeningAlpha) {
        int N_samples = 50000; // 测试 5万 样本
        int p_dim = 2;
        double maxXValue = 50;
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(20025);

        double[] y_data_int = new double[N_samples];
        double[] X_data_scalar = new double[N_samples];
        double[][] Z_data = (p_dim > 0) ? new double[N_samples][p_dim] : null;

        double b_true = -0.8;
        double[] z_true = (p_dim > 0) ? new double[]{0.5, -0.3} : null;

        System.out.println("--- Generating Data (N=" + N_samples + ") ---");
        for (int i = 0; i < N_samples; i++) {
            X_data_scalar[i] = rng.nextUniform(0, maxXValue);
            if (p_dim > 0) {
                Z_data[i] = new double[p_dim];
                for (int j = 0; j < p_dim; j++) Z_data[i][j] = rng.nextGaussian(0, 1);
            }
            int I_val = (X_data_scalar[i] >= d_true) ? 1 : 0;
            double linearPredictor = b_true + k_true * I_val;
            if (p_dim > 0 && z_true != null)
                for (int j = 0; j < p_dim; j++) linearPredictor += Z_data[i][j] * z_true[j];
            double prob_y1 = 1.0 / (1.0 + Math.exp(-linearPredictor));
            y_data_int[i] = (rng.nextUniform(0, 1) < prob_y1) ? 1 : 0;
        }

        Logistic1ThresholdEstimator estimator = new Logistic1ThresholdEstimator();
        estimator.setTauMinProportion(0.05);
        estimator.setNumBootstrapReplications(numBootstrap);
        estimator.setCoarseGridNum(100);
        estimator.setFineGridNum(50);
        estimator.setMThreads(Runtime.getRuntime().availableProcessors());
        estimator.setMinBootstrapReplications(100);
        estimator.setBootstrapBatchSize(500); // 增加批次大小以利用大吞吐量
        estimator.setDhatReportPValueThreshold(0.05);
        estimator.updateObservedData(y_data_int, X_data_scalar, Z_data); // 注意这里传入 Z_data

        System.out.println("--- Starting Estimation ---");
        long startTime = System.currentTimeMillis();
        ThresholdModelResult result = estimator.estimateParametersAndTestTwoStage(screeningAlpha, 12345);
        long endTime = System.currentTimeMillis();

        System.out.println("Time: " + (endTime - startTime) + " ms.");
        System.out.println(result);
        System.out.println("Truth: k=" + k_true + ", d=" + d_true);
    }
}