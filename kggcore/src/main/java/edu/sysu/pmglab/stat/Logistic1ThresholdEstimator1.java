package edu.sysu.pmglab.stat;

import cern.colt.list.DoubleArrayList;
import cern.jet.stat.Probability;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.plot.PValuePainter;
import org.apache.commons.math3.random.RandomDataGenerator;
import org.apache.commons.math3.stat.descriptive.DescriptiveStatistics;
import org.ejml.data.DMatrixRMaj;
import org.ejml.dense.row.CommonOps_DDRM;
import org.ejml.dense.row.factory.LinearSolverFactory_DDRM;
import org.ejml.interfaces.linsol.LinearSolverDense;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicInteger;

/**
 * 逻辑回归单阈值模型估计器 (V3.2 Parametric Bootstrap - Complete)
 * <p>
 * 修复说明：
 * 1. 补全了缺失的 createGrid 等工具方法。
 * 2. 采用 Parametric Bootstrap: Y* ~ Bernoulli(mu_hat)。
 * 3. 固定分母 (Constant V): 零模型参数不变，分母 V 在 Bootstrap 中恒定，消除 Inflation。
 * </p>
 */
public class Logistic1ThresholdEstimator1 {

    // ================== 1. 核心计算引擎 (Logistic) ==================
    public static class LogisticRegressionGtyFast {
        private boolean isPreCalculated;

        // Public Data for generation
        public final double[] mu;           // Predicted probabilities (mu)
        public final double[] weights;      // mu * (1 - mu)
        public final double[] residuals;    // Y - mu (Observed)

        // Constant Matrices for V calculation
        public final DMatrixRMaj invInfoNull; // (Z' W Z)^-1
        public final DMatrixRMaj covariates;  // Z

        // Workspaces
        private final DMatrixRMaj zT_W_z;
        private final DMatrixRMaj betaNull;
        private final DMatrixRMaj etaNull;
        private final DMatrixRMaj vec_P_1;
        private final DMatrixRMaj temp_P_1;

        private final LinearSolverDense<DMatrixRMaj> solverLU;
        private final LinearSolverDense<DMatrixRMaj> solverQR;

        private int nSamples;
        private int nCovars;

        public LogisticRegressionGtyFast(int maxSamples, int maxCovars) {
            this.mu = new double[maxSamples];
            this.weights = new double[maxSamples];
            this.residuals = new double[maxSamples];
            this.covariates = new DMatrixRMaj(maxSamples, maxCovars);
            this.invInfoNull = new DMatrixRMaj(maxCovars, maxCovars);

            this.zT_W_z = new DMatrixRMaj(maxCovars, maxCovars);
            this.betaNull = new DMatrixRMaj(maxCovars, 1);
            this.etaNull = new DMatrixRMaj(maxSamples, 1);

            this.vec_P_1 = new DMatrixRMaj(maxCovars, 1);
            this.temp_P_1 = new DMatrixRMaj(maxCovars, 1);

            this.solverLU = LinearSolverFactory_DDRM.lu(maxCovars);
            this.solverQR = LinearSolverFactory_DDRM.qr(maxCovars, maxCovars);
        }

        public void preCalculate(double[] yPhenotype, double[][] zInput) {
            this.nSamples = yPhenotype.length;
            int nZ = (zInput != null && zInput.length > 0) ? zInput[0].length : 0;
            this.nCovars = 1 + nZ;

            // Reshape
            covariates.reshape(nSamples, nCovars);
            betaNull.reshape(nCovars, 1);
            etaNull.reshape(nSamples, 1);
            zT_W_z.reshape(nCovars, nCovars);
            invInfoNull.reshape(nCovars, nCovars);
            vec_P_1.reshape(nCovars, 1);
            temp_P_1.reshape(nCovars, 1);

            // 1. Construct Z
            double[] zData = covariates.data;
            int idx = 0;
            for (int i = 0; i < nSamples; i++) {
                zData[idx++] = 1.0;
                if (nZ > 0) {
                    double[] row = zInput[i];
                    for (int j = 0; j < nZ; j++) zData[idx++] = row[j];
                }
            }

            // 2. Fit Null Model (IRLS)
            betaNull.zero();

            DMatrixRMaj resMat = new DMatrixRMaj(nSamples, 1);
            DMatrixRMaj zT = new DMatrixRMaj(nCovars, nSamples);
            CommonOps_DDRM.transpose(covariates, zT);
            DMatrixRMaj scoreVec = new DMatrixRMaj(nCovars, 1);
            DMatrixRMaj delta = new DMatrixRMaj(nCovars, 1);

            // --- 循环迭代 ---
            for (int iter = 0; iter < 15; iter++) {
                CommonOps_DDRM.mult(covariates, betaNull, etaNull);

                // Update mu, W, residuals for CURRENT beta
                for (int i = 0; i < nSamples; i++) {
                    double p = 1.0 / (1.0 + Math.exp(-etaNull.data[i]));
                    mu[i] = p;
                    double w = Math.max(p * (1.0 - p), 1e-6);
                    weights[i] = w;
                    residuals[i] = yPhenotype[i] - p;
                    resMat.data[i] = residuals[i];
                }

                // Hessian = Z' W Z
                zT_W_z.zero();
                for (int r = 0; r < nCovars; r++) {
                    for (int c = r; c < nCovars; c++) {
                        double sum = 0;
                        for (int k = 0; k < nSamples; k++) {
                            sum += covariates.get(k, r) * weights[k] * covariates.get(k, c);
                        }
                        zT_W_z.set(r, c, sum);
                        if (r != c) zT_W_z.set(c, r, sum);
                    }
                }

                // Invert Hessian (Information Matrix)
                if (!solverLU.setA(zT_W_z)) {
                    if (!solverQR.setA(zT_W_z)) return;
                    solverQR.invert(invInfoNull);
                } else {
                    solverLU.invert(invInfoNull);
                }

                // Score & Delta
                CommonOps_DDRM.mult(zT, resMat, scoreVec);
                CommonOps_DDRM.mult(invInfoNull, scoreVec, delta);

                // Update Beta
                CommonOps_DDRM.add(betaNull, delta, betaNull);

                if (CommonOps_DDRM.elementMaxAbs(delta) < 1e-6) break;
            }

            // ==========================================================
            // 【关键修正】：循环结束后，必须基于最终的 betaNull
            //              重新计算一次 mu, weights, residuals 和 invInfoNull
            // ==========================================================
            CommonOps_DDRM.mult(covariates, betaNull, etaNull);
            for (int i = 0; i < nSamples; i++) {
                double p = 1.0 / (1.0 + Math.exp(-etaNull.data[i]));
                mu[i] = p;
                double w = Math.max(p * (1.0 - p), 1e-6);
                weights[i] = w;
                residuals[i] = yPhenotype[i] - p; // 确保这是基于最终模型的残差
            }

            // 更新 Hessian 和 Inverse Information 矩阵 (用于 Variance 计算)
            zT_W_z.zero();
            for (int r = 0; r < nCovars; r++) {
                for (int c = r; c < nCovars; c++) {
                    double sum = 0;
                    for (int k = 0; k < nSamples; k++) {
                        sum += covariates.get(k, r) * weights[k] * covariates.get(k, c);
                    }
                    zT_W_z.set(r, c, sum);
                    if (r != c) zT_W_z.set(c, r, sum);
                }
            }
            if (!solverLU.setA(zT_W_z)) {
                if (!solverQR.setA(zT_W_z)) return;
                solverQR.invert(invInfoNull);
            } else {
                solverLU.invert(invInfoNull);
            }

            this.isPreCalculated = true;
        }

        public double testSnp(double[] genotype, double[] residualsInput) {
            if (!isPreCalculated) return Double.NaN;

            double[] res = (residualsInput != null) ? residualsInput : residuals;

            // 1. U = G' * residuals
            double U = 0;
            for (int i = 0; i < nSamples; i++) {
                U += genotype[i] * res[i];
            }

            // 2. V = G'WG - (G'WZ) (Z'WZ)^-1 (Z'WG)
            double gWg = 0;
            double[] zData = covariates.data;
            double[] gWz_data = vec_P_1.data;
            Arrays.fill(gWz_data, 0.0);

            for (int i = 0; i < nSamples; i++) {
                if (genotype[i] != 0) {
                    double wVal = weights[i];
                    double gw = genotype[i] * wVal;
                    gWg += gw * genotype[i];

                    int zOff = i * nCovars;
                    for (int c = 0; c < nCovars; c++) {
                        gWz_data[c] += gw * zData[zOff + c];
                    }
                }
            }

            CommonOps_DDRM.mult(invInfoNull, vec_P_1, temp_P_1);
            double correction = CommonOps_DDRM.dot(vec_P_1, temp_P_1);
            double V = Math.max(1e-12, gWg - correction);

            return (U * U) / V;
        }

        public double calculateV(double[] genotype) {
            double gWg = 0;
            double[] zData = covariates.data;
            double[] gWz_data = vec_P_1.data;
            Arrays.fill(gWz_data, 0.0);

            for (int i = 0; i < nSamples; i++) {
                if (genotype[i] != 0) {
                    double wVal = weights[i];
                    double gw = genotype[i] * wVal;
                    gWg += gw * genotype[i];

                    int zOff = i * nCovars;
                    for (int c = 0; c < nCovars; c++) {
                        gWz_data[c] += gw * zData[zOff + c];
                    }
                }
            }
            CommonOps_DDRM.mult(invInfoNull, vec_P_1, temp_P_1);
            double correction = CommonOps_DDRM.dot(vec_P_1, temp_P_1);
            return Math.max(1e-12, gWg - correction);
        }


        // 在 LogisticRegressionGtyFast 类内部
        public double[] getCorrectedX(double[] originalX) {
            if (!isPreCalculated) return null;

            // 1. 计算 A = Z^T * W * X (维度: nCovars x 1)
            double[] zTwx = new double[nCovars];
            double[] zData = covariates.data;

            for (int i = 0; i < nSamples; i++) {
                if (originalX[i] == 0) continue;
                double wx = weights[i] * originalX[i];
                int rowStart = i * nCovars;
                for (int j = 0; j < nCovars; j++) {
                    zTwx[j] += zData[rowStart + j] * wx;
                }
            }

            // 2. 计算 Alpha = (Z'WZ)^-1 * A
            DMatrixRMaj mat_zTwx = new DMatrixRMaj(nCovars, 1);
            mat_zTwx.data = zTwx;

            DMatrixRMaj mat_alpha = new DMatrixRMaj(nCovars, 1);
            CommonOps_DDRM.mult(invInfoNull, mat_zTwx, mat_alpha);
            double[] alpha = mat_alpha.data;

            // 3. 计算 X_tilde = X - Z * Alpha (投影后的残差向量)
            double[] xTilde = new double[nSamples];
            for (int i = 0; i < nSamples; i++) {
                double z_alpha = 0;
                int rowStart = i * nCovars;
                for (int j = 0; j < nCovars; j++) {
                    z_alpha += zData[rowStart + j] * alpha[j];
                }
                xTilde[i] = originalX[i] - z_alpha;
            }

            return xTilde;
        }


    }

    // ================== Result Structure ==================
    public static class ThresholdModelResult {
        public double b_hat = Double.NaN;
        public double k_hat = Double.NaN;
        public double d_hat = Double.NaN;
        public double logLikelihood = Double.NEGATIVE_INFINITY;
        public double k_stdErr = Double.NaN;
        public double k_tStat = Double.NaN;
        public double pValueK = Double.NaN;
        public double pValueK_NormalFit = Double.NaN;

        @Override
        public String toString() {
            return String.format("Result{d=%.4f, k=%.4f, t=%.4f, p=%.4e}", d_hat, k_hat, k_tStat, pValueK);
        }
    }

    // ================== Core State ==================
    private double[] y_ref;
    private double[] x_ref;
    private double[][] z_ref;
    private int N;
    private int p;

    private final DMatrixRMaj X_work;
    private final DMatrixRMaj Y_work;
    private final DMatrixRMaj beta_work;
    private final DMatrixRMaj prob_work;
    private final DMatrixRMaj resid_work;
    private final DMatrixRMaj gradient_work;
    private final DMatrixRMaj hessian_work;
    private final DMatrixRMaj delta_work;
    private final DMatrixRMaj eta_work;
    private final DMatrixRMaj XT_work;
    private final DMatrixRMaj weights_work;

    private final LinearSolverDense<DMatrixRMaj> solverLU;
    private final LinearSolverDense<DMatrixRMaj> solverQR;
    private final LogisticRegressionGtyFast fastTester;

    private ExecutorService sharedExecutor;
    private boolean ownExecutor = false;

    private double tauMinProportion = 0.10;
    private int numBootstrapReplications = 10000;
    private int coarseGridNum = 200;
    private int fineGridNum = 80;
    private int mThreads = 1;
    private int minBootstrapReplications = 200;
    private int bootstrapBatchSize = 100;
    private double dhatReportPValueThreshold = 0.05;

    private final double[] indicator_work;
    private final double[] temp_stats_work = new double[4];

    public Logistic1ThresholdEstimator1() {
        this(50000, 20);
    }

    public Logistic1ThresholdEstimator1(int maxSamples, int maxCovariates) {
        int maxCols = maxCovariates + 2;
        this.X_work = new DMatrixRMaj(maxSamples, maxCols);
        this.Y_work = new DMatrixRMaj(maxSamples, 1);
        this.beta_work = new DMatrixRMaj(maxCols, 1);
        this.prob_work = new DMatrixRMaj(maxSamples, 1);
        this.resid_work = new DMatrixRMaj(maxSamples, 1);
        this.gradient_work = new DMatrixRMaj(maxCols, 1);
        this.hessian_work = new DMatrixRMaj(maxCols, maxCols);
        this.delta_work = new DMatrixRMaj(maxCols, 1);
        this.eta_work = new DMatrixRMaj(maxSamples, 1);
        this.XT_work = new DMatrixRMaj(maxCols, maxSamples);
        this.weights_work = new DMatrixRMaj(maxSamples, 1);

        this.solverLU = LinearSolverFactory_DDRM.lu(maxCols);
        this.solverQR = LinearSolverFactory_DDRM.qr(maxCols, maxCols);
        this.fastTester = new LogisticRegressionGtyFast(maxSamples, maxCovariates + 1);
        this.indicator_work = new double[maxSamples];
    }

    public void updateObservedData(double[] y, double[] x, double[][] z) {
        this.y_ref = y;
        this.x_ref = x;
        this.N = y.length;
        if (z != null) {
            this.z_ref = z;
            this.p = (N > 0 && z[0] != null) ? z[0].length : 0;
        } else {
            this.z_ref = null;
            this.p = 0;
        }
        if (N > indicator_work.length) throw new RuntimeException("Sample size exceeds capacity.");
    }

    public void setTauMinProportion(double tau) {
        this.tauMinProportion = tau;
    }

    public void setNumBootstrapReplications(int num) {
        this.numBootstrapReplications = num;
    }

    public void setMThreads(int threads) {
        this.mThreads = Math.max(1, threads);
        if (mThreads > 1 && (sharedExecutor == null || sharedExecutor.isShutdown())) {
            sharedExecutor = Executors.newFixedThreadPool(mThreads);
            ownExecutor = true;
        }
    }

    public void setMinBootstrapReplications(int minReps) {
        this.minBootstrapReplications = minReps;
    }

    public void setBootstrapBatchSize(int batchSize) {
        this.bootstrapBatchSize = batchSize;
    }

    public void setCoarseGridNum(int gridNum) {
        this.coarseGridNum = gridNum;
    }

    public void setFineGridNum(int gridNum) {
        this.fineGridNum = gridNum;
    }

    public void setDhatReportPValueThreshold(double val) {
        this.dhatReportPValueThreshold = val;
    }

    /**
     * 修正后的两阶段估计与检验
     * 逻辑：
     * 1. 拟合阈值模型 -> 得到 Nominal P
     * 2. 拟合线性模型 -> 备用
     * 3. 如果 Nominal P < screeningAlpha -> 运行 Parametric Bootstrap (Est3 的核心加速部分)
     * 4. 如果最终 P 值显著 -> 报告阈值模型；否则 -> 回退到线性模型
     */
    public void estimateParametersAndTestTwoStage0(double screeningAlpha, int randSeed, ThresholdModelResult result) {
        // 0. 线程池初始化
        if (mThreads > 1 && (sharedExecutor == null || sharedExecutor.isShutdown())) {
            sharedExecutor = Executors.newFixedThreadPool(mThreads);
            ownExecutor = true;
        }

        try {
            // 1. 初始化结果容器
            result.b_hat = Double.NaN;
            result.k_hat = Double.NaN;
            result.d_hat = Double.NaN;
            result.logLikelihood = Double.NEGATIVE_INFINITY;
            result.k_stdErr = Double.NaN;
            result.k_tStat = Double.NaN;
            result.pValueK = Double.NaN;
            result.pValueK_NormalFit = Double.NaN;

            // 2. 尝试拟合阈值模型 (H1)
            double[] thrStats = new double[4]; // [LL, Intercept, Beta, SE]
            double d_hat = runHierarchicalLogLikelihoodSearch(y_ref, thrStats);

            // 3. 尝试拟合线性模型 (作为 Fallback)
            double[] linStats = new double[4];
            boolean linSuccess = fitStandardLogisticModel(linStats);

            // 4. 初步填充阈值模型结果 (不考虑 BIC，先看显著性)
            boolean thresholdModelFitSuccess = !Double.isNaN(d_hat);

            if (thresholdModelFitSuccess) {
                result.d_hat = d_hat;
                result.logLikelihood = thrStats[0];
                result.b_hat = thrStats[1];
                result.k_hat = thrStats[2];
                result.k_stdErr = thrStats[3];

                // 计算 Nominal P-value (Wald Test)
                if (!Double.isNaN(result.k_stdErr) && result.k_stdErr > 1e-9) {
                    result.k_tStat = result.k_hat / result.k_stdErr;
                    double obsChiSq = result.k_tStat * result.k_tStat;
                    result.pValueK = Probability.chiSquareComplemented(1, obsChiSq);
                } else {
                    // 奇异或无法计算标准误，视为不显著
                    result.k_tStat = 0.0;
                    result.pValueK = 1.0;
                }
                result.pValueK_NormalFit = result.pValueK;
            } else {
                // 阈值搜索完全失败（极少见），强制 P=1
                result.pValueK = 1.0;
            }

            // 5. 决定是否运行 Bootstrap (Est3 的核心)
            // 修正点：不使用 BIC 阻断，只依据 Nominal P 值判断
            if (thresholdModelFitSuccess && result.pValueK < screeningAlpha && this.numBootstrapReplications > 0) {

                // A. 预计算零模型信息 (Fixed-V Trick 就在这里生效)
                fastTester.preCalculate(y_ref, z_ref);

                // B. 计算观测统计量 Max Score
                double obsMaxScore = calculateObservedMaxScore();

                // C. 运行 Parametric Bootstrap
                // Est3 的优势：即使跑这里，也比 Est1 快，因为 V 是固定的
                double bootP;
                if (mThreads > 1) {
                    bootP = runParametricBootstrapParallel(randSeed, obsMaxScore, screeningAlpha);
                } else {
                    bootP = runParametricBootstrapSequential(randSeed, obsMaxScore, screeningAlpha);
                }

                // 更新最终 P 值
                result.pValueK = bootP;
            }

            // 6. 最终模型选择与 Fallback 回退
            // 如果 P 值不够显著，或者阈值模型根本没跑出来，则回退到线性模型
            if (result.pValueK > this.dhatReportPValueThreshold || !thresholdModelFitSuccess) {
                if (linSuccess) {
                    // 使用线性模型参数覆盖结果
                    result.d_hat = Double.NaN; // 标记为线性
                    result.logLikelihood = linStats[0];
                    result.b_hat = linStats[1];
                    result.k_hat = linStats[2]; // 这是线性项的系数
                    result.k_stdErr = linStats[3];

                    // 重新计算线性模型的统计量
                    if (!Double.isNaN(result.k_stdErr) && result.k_stdErr > 1e-9) {
                        double tStat = result.k_hat / result.k_stdErr;
                        result.k_tStat = tStat;
                        // 如果之前跑过 Bootstrap，pValueK 已经是准确的 Omnibus P值，保留它。
                        // 如果没跑过 (说明 nominal P > screeningAlpha)，则用线性 Wald P 更新。
                        if (result.pValueK > screeningAlpha) {
                            result.pValueK = Probability.chiSquareComplemented(1, tStat * tStat);
                        }
                    } else {
                        result.k_tStat = 0.0;
                        if (result.pValueK > screeningAlpha) result.pValueK = 1.0;
                    }
                    result.pValueK_NormalFit = result.pValueK;
                }
            }

        } finally {
            if (ownExecutor && sharedExecutor != null) {
                sharedExecutor.shutdown();
                sharedExecutor = null;
                ownExecutor = false;
            }
        }
    }


    private double calculateObservedMaxScore() {
        // Linear Score
        double linScore = fastTester.testSnp(x_ref, null);
        if (Double.isNaN(linScore)) linScore = 0.0;

        // Grid Score
        double maxGridScore = 0.0;
        double[] grid = createGrid(x_ref, coarseGridNum, tauMinProportion);
        for (double d : grid) {
            int c1 = 0;
            for (int i = 0; i < N; i++) {
                double v = (x_ref[i] >= d) ? 1.0 : 0.0;
                indicator_work[i] = v;
                if (v > 0) c1++;
            }
            if (c1 < 2 || (N - c1) < 2) continue;

            double chi = fastTester.testSnp(indicator_work, null);
            if (!Double.isNaN(chi) && chi > maxGridScore) maxGridScore = chi;
        }

        return Math.max(linScore, maxGridScore);
    }

    /**
     * 计算观测数据的 Score 统计量
     *
     * @return double[]{ linearScore, maxThresholdScore }
     */
    private double[] calculateObservedScores() {
        // 确保 fastTester 已针对当前 Y 和 Z 进行了预计算
        // 注意：在主流程中通常已经调用过 preCalculate，但重复调用开销很小（有标志位检查）
        fastTester.preCalculate(y_ref, z_ref);

        // 1. Linear Score
        // 使用 null 作为第二个参数，表示使用 fastTester 内部的 residuals
        double linScore = fastTester.testSnp(x_ref, null);
        if (Double.isNaN(linScore)) linScore = 0.0;

        // 2. Max Threshold Grid Score
        double maxGridScore = 0.0;
        double[] grid = createGrid(x_ref, coarseGridNum, tauMinProportion);

        for (double d : grid) {
            // 构造 Indicator
            int c1 = 0;
            for (int i = 0; i < N; i++) {
                double v = (x_ref[i] >= d) ? 1.0 : 0.0;
                indicator_work[i] = v;
                if (v > 0) c1++;
            }

            // 过滤样本过少的切点
            if (c1 < 2 || (N - c1) < 2) continue;

            double chi = fastTester.testSnp(indicator_work, null);
            if (!Double.isNaN(chi) && chi > maxGridScore) {
                maxGridScore = chi;
            }
        }

        return new double[]{linScore, maxGridScore};
    }

    public void estimateParametersAndTestTwoStage(double screeningAlpha, int randSeed, ThresholdModelResult result) {
        // 0. 线程池初始化
        if (mThreads > 1 && (sharedExecutor == null || sharedExecutor.isShutdown())) {
            sharedExecutor = Executors.newFixedThreadPool(mThreads);
            ownExecutor = true;
        }

        try {
            // 1. 初始化结果
            result.b_hat = Double.NaN;
            result.k_hat = Double.NaN;
            result.d_hat = Double.NaN;
            result.logLikelihood = Double.NEGATIVE_INFINITY;
            result.k_stdErr = Double.NaN;
            result.k_tStat = Double.NaN;
            result.pValueK = Double.NaN;
            result.pValueK_NormalFit = Double.NaN;

            // 2. 拟合模型 (参数估计阶段)

            // 2.1 拟合阈值模型 (Alternative Model 1)
            double[] thrStats = new double[4]; // [LL, Intercept, Beta, SE]
            double d_hat = runHierarchicalLogLikelihoodSearch(y_ref, thrStats);
            boolean thrSuccess = !Double.isNaN(d_hat);

            // 2.2 拟合线性模型 (Alternative Model 2 - Fallback)
            double[] linStats = new double[4];
            boolean linSuccess = fitStandardLogisticModel(linStats);

            // 3. 初步填充阈值模型结果
            // 先不考虑 BIC，只要拟合成功就先填进去，计算 Nominal P
            if (thrSuccess) {
                result.d_hat = d_hat;
                result.logLikelihood = thrStats[0];
                result.b_hat = thrStats[1];
                result.k_hat = thrStats[2];
                result.k_stdErr = thrStats[3];

                if (!Double.isNaN(result.k_stdErr) && result.k_stdErr > 1e-9) {
                    result.k_tStat = result.k_hat / result.k_stdErr;
                    double obsChiSq = result.k_tStat * result.k_tStat;
                    result.pValueK = Probability.chiSquareComplemented(1, obsChiSq);
                } else {
                    result.k_tStat = 0.0;
                    result.pValueK = 1.0;
                }
                result.pValueK_NormalFit = result.pValueK;
            } else {
                result.pValueK = 1.0; // 拟合失败
            }

            // 4. 运行 Bootstrap (检验阶段)
            // 只要 Nominal P 显著，我们就跑 Bootstrap。
            // 此时我们还不确定它是线性还是阈值，但我们想知道 "X 是否显著"
            if (thrSuccess && result.pValueK < screeningAlpha && this.numBootstrapReplications > 0) {

                // A. 预计算 Score 统计量 (同时也用于后续的模型选择)
                double[] scores = calculateObservedScores();
                double obsLinScore = scores[0];
                double obsThrScore = scores[1];
                double obsMaxScore = Math.max(obsLinScore, obsThrScore);

                // B. 运行 Parametric Bootstrap
                // 注意：必须使用修正过(Fixed-Seed & Corrected-X)的 Bootstrap 方法
                double bootP;
                if (mThreads > 1) {
                    bootP = runParametricBootstrapParallel(randSeed, obsMaxScore, screeningAlpha);
                } else {
                    bootP = runParametricBootstrapSequential(randSeed, obsMaxScore, screeningAlpha);
                }

                // 更新最终 P 值 (这是 Omnibus P-value)
                result.pValueK = bootP;
            }

            // 5. 模型选择与回退 (Model Selection / Fallback)
            // 只有当线性模型也拟合成功时，才有回退的可能
            if (linSuccess) {
                boolean shouldFallback = false;

                if (!thrSuccess) {
                    // 情况 A: 阈值模型彻底挂了 -> 回退
                    shouldFallback = true;
                } else {
                    // 获取观测 Score (如果之前没算过，补算一下)
                    double[] scores = calculateObservedScores();
                    double obsLinScore = scores[0];
                    double obsThrScore = scores[1];

                    // 情况 B: Score 统计量硬性对比 (奥卡姆剃刀)
                    // 如果线性分数的解释力 >= 阈值分数 (允许极小的浮点误差)，说明数据支持线性
                    if (obsLinScore >= obsThrScore * 0.9999) {
                        shouldFallback = true;
                    } else {
                        // 情况 C: BIC 模型选择
                        // 线性参数 k = p + 2, 阈值参数 k = p + 3
                        double k_lin = 2.0 + p;
                        double k_thr = 3.0 + p;

                        double bicLinear = k_lin * Math.log(N) - 2 * linStats[0];
                        double bicThreshold = k_thr * Math.log(N) - 2 * thrStats[0];

                        // 如果线性 BIC 更低(更好)，或者两者极度接近，回退
                        if (bicLinear <= bicThreshold) {
                            shouldFallback = true;
                        }
                    }
                }

                // 执行回退操作
                if (shouldFallback) {
                    result.d_hat = Double.NaN; // 标记: 无阈值 (Linear)
                    result.logLikelihood = linStats[0];
                    result.b_hat = linStats[1];
                    result.k_hat = linStats[2]; // Linear Beta
                    result.k_stdErr = linStats[3];

                    if (!Double.isNaN(result.k_stdErr) && result.k_stdErr > 1e-9) {
                        result.k_tStat = result.k_hat / result.k_stdErr;
                    } else {
                        result.k_tStat = 0.0;
                    }

                    // P 值处理策略：
                    // 1. 如果之前跑了 Bootstrap (Omnibus P)，保留它！因为它最准确地反映了 X 的整体显著性。
                    // 2. 如果没跑 Bootstrap (说明 Nominal P > alpha)，则用线性的 Wald P 填充。

                    // 检查是否跑过 Bootstrap (如果 result.pValueK 已经被 bootstrap 更新过，它通常与 NormalFit 不同)
                    // 或者简单地：如果现在 P 值依然很大，就用线性 Wald 更新一下
                    if (result.pValueK > screeningAlpha || Double.isNaN(result.pValueK)) {
                        double chiSq = result.k_tStat * result.k_tStat;
                        result.pValueK = Probability.chiSquareComplemented(1, chiSq);
                    }

                    // 更新 Normal Fit P 值
                    double chiSqWald = result.k_tStat * result.k_tStat;
                    result.pValueK_NormalFit = Probability.chiSquareComplemented(1, chiSqWald);
                }
            }

        } finally {
            if (ownExecutor && sharedExecutor != null) {
                sharedExecutor.shutdown();
                sharedExecutor = null;
                ownExecutor = false;
            }
        }
    }

    // ================== Parametric Bootstrap Logic ==================

    private double runParametricBootstrapSequential(int randSeed, double obsChiSq, double alpha) {
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(randSeed);

        // 1. 预计算核心数据
        fastTester.preCalculate(y_ref, z_ref);
        double[] mu = fastTester.mu;

        // =================================================================
        // [修正 Step A]: 预计算 "校正后的 X" (Corrected X / Residual Genotype)
        // =================================================================

        // 1.1 Linear Model 的校正 X
        double vLin = fastTester.calculateV(x_ref);
        boolean linValid = (vLin > 1e-9);
        double[] xTildeLin = linValid ? fastTester.getCorrectedX(x_ref) : null;

        // 1.2 Grid Model 的校正 X 列表
        double[] grid = createGrid(x_ref, coarseGridNum, tauMinProportion);
        if (grid.length == 0 && N < 10) return Double.NaN;

        double[] vGrid = new double[grid.length];
        // 存储校正后的向量：double[GridIndex][SampleIndex]
        double[][] xTildeGrid = new double[grid.length][];

        for (int i = 0; i < grid.length; i++) {
            double d = grid[i];
            // 构造临时 Indicator
            for (int k = 0; k < N; k++) indicator_work[k] = (x_ref[k] >= d) ? 1.0 : 0.0;

            int c1 = 0;
            for (double v : indicator_work) if (v > 0) c1++;

            if (c1 < 2 || (N - c1) < 2) {
                vGrid[i] = Double.NaN;
                xTildeGrid[i] = null;
            } else {
                vGrid[i] = fastTester.calculateV(indicator_work);
                if (vGrid[i] < 1e-9) {
                    vGrid[i] = Double.NaN;
                    xTildeGrid[i] = null;
                } else {
                    // 核心修正：存储校正后的向量
                    xTildeGrid[i] = fastTester.getCorrectedX(indicator_work);
                }
            }
        }

        // Bootstrap 循环变量
        double[] localRes = new double[N];
        int exceedCount = 0;
        int validBoot = 0;
        int checkPoint = 50;
        int maxStep = 10000; // 避免 checkPoint 增长过快

        for (int r = 0; r < numBootstrapReplications; r++) {
            // 2. 生成 Parametric Residuals (Y* - mu)
            for (int i = 0; i < N; i++) {
                // 使用 mu 生成 0/1，然后减去 mu 得到残差
                double yStar = (rng.nextUniform(0, 1) < mu[i]) ? 1.0 : 0.0;
                localRes[i] = yStar - mu[i];
            }

            double maxBootChiSq = 0.0;

            // =========================================================
            // [修正 Step B]: 使用 xTilde 计算 Score 分子
            // U = Sum( xTilde * resid )
            // =========================================================

            // 3. Grid Scan
            for (int i = 0; i < grid.length; i++) {
                if (xTildeGrid[i] == null) continue; // Skip invalid

                double[] currentXTilde = xTildeGrid[i];
                double U = 0;
                // 极速点积 (Vector Dot Product)
                for (int k = 0; k < N; k++) {
                    U += currentXTilde[k] * localRes[k];
                }

                double chi = (U * U) / vGrid[i];
                if (chi > maxBootChiSq) maxBootChiSq = chi;
            }

            // 4. Linear Scan
            if (linValid && xTildeLin != null) {
                double U = 0;
                for (int k = 0; k < N; k++) {
                    U += xTildeLin[k] * localRes[k];
                }
                double chi = (U * U) / vLin;
                if (chi > maxBootChiSq) maxBootChiSq = chi;
            }

            validBoot++;
            if (maxBootChiSq >= obsChiSq) exceedCount++;

            // 自适应停止 (Early Stop)
            if (validBoot == checkPoint) {
                double p_curr = (exceedCount + 1.0) / (validBoot + 1.0);
                double se = Math.sqrt(p_curr * (1 - p_curr) / validBoot);
                // 如果 P 值很大（显然不显著），或者很小（显然显著），且误差允许，则提前退出
                // 这里保留的是保守策略：只有确定大于 alpha 很多才退出
                if (p_curr - 2.58 * se > alpha) return p_curr;

                int nextStep = checkPoint;
                if (nextStep > maxStep) nextStep = maxStep;
                checkPoint = Math.min(numBootstrapReplications, checkPoint + nextStep);
            }
        }

        return validBoot > 0 ? (double) (exceedCount + 1) / (validBoot + 1) : Double.NaN;
    }

    /**
     * 并行版 Parametric Bootstrap (完整修正版)
     * 修复了 P 值膨胀 (通过 xTilde) 和 P 值 Deflation (通过正确的种子策略)
     */
    private double runParametricBootstrapParallel(int randSeed, double obsChiSq, double alpha) {
        // 1. 核心数据预计算
        fastTester.preCalculate(y_ref, z_ref);
        final double[] mu = fastTester.mu; // 预测概率

        // =================================================================
        // [预计算阶段]: 计算 "校正后的 X" (Corrected X / Residual Genotype)
        // 这一步消除了 Bootstrap 中未重新拟合模型导致的统计量方差膨胀
        // =================================================================

        // 1.1 Linear Model 的校正 X
        final double vLin = fastTester.calculateV(x_ref);
        final boolean linValid = (vLin > 1e-9);
        // 如果方差太小，视为无效，不计算 xTilde
        final double[] xTildeLin = linValid ? fastTester.getCorrectedX(x_ref) : null;

        // 1.2 Grid Model 的校正 X 列表
        final double[] grid = createGrid(x_ref, coarseGridNum, tauMinProportion);
        final double[] vGrid = new double[grid.length];

        // 二维数组存储每个 Grid 点的校正向量。内存占用: GridNum * N * 8 bytes (可接受)
        final double[][] xTildeGrid = new double[grid.length][];

        for (int i = 0; i < grid.length; i++) {
            double d = grid[i];
            // 构造临时 Indicator (0/1)
            for (int k = 0; k < N; k++) indicator_work[k] = (x_ref[k] >= d) ? 1.0 : 0.0;

            // 基础检查
            int c1 = 0;
            for (double v : indicator_work) if (v > 0) c1++;

            if (c1 < 2 || (N - c1) < 2) {
                vGrid[i] = Double.NaN;
                xTildeGrid[i] = null;
            } else {
                vGrid[i] = fastTester.calculateV(indicator_work);
                if (vGrid[i] < 1e-9) {
                    vGrid[i] = Double.NaN;
                    xTildeGrid[i] = null;
                } else {
                    // 【关键】：存储校正后的向量，而非原始 indicator
                    xTildeGrid[i] = fastTester.getCorrectedX(indicator_work);
                }
            }
        }

        // =================================================================
        // [并行计算阶段]
        // =================================================================

        AtomicInteger exceedCount = new AtomicInteger(0);
        AtomicInteger validBoot = new AtomicInteger(0);
        int batchSize = bootstrapBatchSize;
        List<Future<Integer>> futures = new ArrayList<>();
        int completed = 0;

        // 遍历提交任务
        for (int i = 0; i < numBootstrapReplications; i += batchSize) {
            final int currentBatchSize = Math.min(batchSize, numBootstrapReplications - i);

            // 【关键修复】：种子策略
            // 使用较大的步长 (e.g., * 1024) 确保不同 Batch 的随机流不重叠。
            // 绝对不要在内层循环重置种子。
            final int seedForThisBatch = randSeed + i * 1024;

            futures.add(sharedExecutor.submit(() -> {
                RandomDataGenerator localRng = new RandomDataGenerator();
                // 仅在 Batch 开始时重置一次种子，保证随机流的统计特性
                localRng.reSeed(seedForThisBatch);

                double[] localRes = new double[N];
                int localExceed = 0;

                for (int b = 0; b < currentBatchSize; b++) {
                    // 注意：此处不再调用 reSeed()

                    // 1. 生成 Parametric Residuals (Y* - mu)
                    // Y* ~ Bernoulli(mu)
                    for (int k = 0; k < N; k++) {
                        double yStar = (localRng.nextUniform(0, 1) < mu[k]) ? 1.0 : 0.0;
                        localRes[k] = yStar - mu[k];
                    }

                    double maxBootChiSq = 0.0;

                    // 2. Grid Scan using Corrected X
                    for (int g = 0; g < grid.length; g++) {
                        // 跳过无效的 grid 点
                        if (xTildeGrid[g] == null) continue;

                        double[] currentXTilde = xTildeGrid[g];
                        double U = 0;

                        // 极速点积 (Dot Product)
                        // 由于是连续内存访问，现代 CPU 会自动进行 SIMD 优化
                        for (int k = 0; k < N; k++) {
                            U += currentXTilde[k] * localRes[k];
                        }

                        // 分母直接使用预计算的 V
                        double chi = (U * U) / vGrid[g];
                        if (chi > maxBootChiSq) maxBootChiSq = chi;
                    }

                    // 3. Linear Scan using Corrected X
                    if (linValid && xTildeLin != null) {
                        double U = 0;
                        for (int k = 0; k < N; k++) {
                            U += xTildeLin[k] * localRes[k];
                        }
                        double chi = (U * U) / vLin;
                        if (chi > maxBootChiSq) maxBootChiSq = chi;
                    }

                    if (maxBootChiSq >= obsChiSq) localExceed++;
                }
                return localExceed;
            }));
        }

        // =================================================================
        // [结果收集阶段]
        // =================================================================
        for (Future<Integer> f : futures) {
            try {
                int exceeds = f.get();
                validBoot.addAndGet(Math.min(batchSize, numBootstrapReplications - completed));
                exceedCount.addAndGet(exceeds);
                completed += batchSize;

                // 简单的 Early Stopping 检查 (可选)
                if (completed >= minBootstrapReplications) {
                    double p_curr = (exceedCount.get() + 1.0) / (completed + 1.0);
                    double se = Math.sqrt(p_curr * (1 - p_curr) / completed);
                    // 如果 P 值已经远大于 alpha，提前终止
                    if (p_curr - 2.58 * se > alpha) {
                        for (Future<Integer> rem : futures) if (!rem.isDone()) rem.cancel(true);
                        return p_curr;
                    }
                }
            } catch (Exception e) {
                e.printStackTrace();
            }
        }

        return (double) (exceedCount.get() + 1) / (completed + 1);
    }

    // ================== Standard Fitting & Utils ==================
    private double runHierarchicalLogLikelihoodSearch(double[] currentY, double[] bestFitStats) {
        double[] grid = createGrid(x_ref, coarseGridNum, tauMinProportion);
        if (grid.length == 0) return Double.NaN;
        double bestD = searchGrid(grid, currentY);
        if (Double.isNaN(bestD)) return Double.NaN;
        double range = getGridRange(grid, bestD);
        if (range > 0) {
            double[] fineGrid = createGridInRange(bestD - range, bestD + range, fineGridNum);
            double bestDFine = searchGrid(fineGrid, currentY);
            if (!Double.isNaN(bestDFine)) bestD = bestDFine;
        }
        boolean success = fitFullLogisticModelZeroGC(bestD, currentY, bestFitStats, false);
        return success ? bestD : Double.NaN;
    }

    private double searchGrid(double[] grid, double[] currentY) {
        double bestMetric = Double.NEGATIVE_INFINITY;
        double bestD = Double.NaN;
        double[] localStats = new double[4];
        for (double d : grid) {
            if (!isValidSplit(d)) continue;
            if (fitFullLogisticModelZeroGC(d, currentY, localStats, false)) {
                if (localStats[0] > bestMetric) {
                    bestMetric = localStats[0];
                    bestD = d;
                }
            }
        }
        return bestD;
    }

    private boolean isValidSplit(double d) {
        int c1 = 0;
        for (double val : x_ref) if (val >= d) c1++;
        int c0 = N - c1;
        return c0 >= N * tauMinProportion && c1 >= N * tauMinProportion;
    }

    private boolean fitStandardLogisticModel(double[] resultStats) {
        int nCovars = 1 + 1 + p;
        X_work.reshape(N, nCovars);
        double[] xData = X_work.data;
        int idx = 0;
        for (int i = 0; i < N; i++) {
            xData[idx++] = 1.0;
            xData[idx++] = x_ref[i];
            if (p > 0) {
                double[] zi = z_ref[i];
                for (int j = 0; j < p; j++) xData[idx++] = zi[j];
            }
        }
        return runSolverLoop(nCovars, y_ref, resultStats, 1);
    }

    private boolean fitFullLogisticModelZeroGC(double d_candidate, double[] currentY, double[] resultStats, boolean isH0) {
        int nCovars = 1 + (isH0 ? 0 : 1) + p;
        X_work.reshape(N, nCovars);
        double[] xData = X_work.data;
        int idx = 0;
        if (isH0) {
            for (int i = 0; i < N; i++) {
                xData[idx++] = 1.0;
                if (p > 0) {
                    double[] zi = z_ref[i];
                    for (int j = 0; j < p; j++) xData[idx++] = zi[j];
                }
            }
        } else {
            for (int i = 0; i < N; i++) {
                xData[idx++] = 1.0;
                xData[idx++] = (x_ref[i] >= d_candidate) ? 1.0 : 0.0;
                if (p > 0) {
                    double[] zi = z_ref[i];
                    for (int j = 0; j < p; j++) xData[idx++] = zi[j];
                }
            }
        }
        return runSolverLoop(nCovars, currentY, resultStats, isH0 ? -1 : 1);
    }

    private boolean runSolverLoop(int nCovars, double[] currentY, double[] resultStats, int targetIdx) {
        Y_work.reshape(N, 1);
        System.arraycopy(currentY, 0, Y_work.data, 0, N);
        beta_work.reshape(nCovars, 1);
        beta_work.zero();
        prob_work.reshape(N, 1);
        resid_work.reshape(N, 1);
        weights_work.reshape(N, 1);
        gradient_work.reshape(nCovars, 1);
        hessian_work.reshape(nCovars, nCovars);
        delta_work.reshape(nCovars, 1);
        eta_work.reshape(N, 1);
        XT_work.reshape(nCovars, N);
        CommonOps_DDRM.transpose(X_work, XT_work);

        LinearSolverDense<DMatrixRMaj> solver = solverLU;
        boolean converged = false;
        for (int iter = 0; iter < 25; iter++) {
            CommonOps_DDRM.mult(X_work, beta_work, eta_work);
            for (int i = 0; i < N; i++) {
                double p_val = 1.0 / (1.0 + Math.exp(-eta_work.data[i]));
                prob_work.data[i] = p_val;
                weights_work.data[i] = Math.max(p_val * (1.0 - p_val), 1e-6);
                resid_work.data[i] = Y_work.data[i] - p_val;
            }
            CommonOps_DDRM.mult(XT_work, resid_work, gradient_work);
            hessian_work.zero();
            for (int r = 0; r < nCovars; r++) {
                for (int c = r; c < nCovars; c++) {
                    double val = 0.0;
                    for (int k = 0; k < N; k++) val += X_work.get(k, r) * weights_work.data[k] * X_work.get(k, c);
                    hessian_work.set(r, c, val);
                    if (r != c) hessian_work.set(c, r, val);
                }
            }
            if (!solver.setA(hessian_work)) {
                solver = solverQR;
                if (!solver.setA(hessian_work)) return false;
            }
            solver.solve(gradient_work, delta_work);
            CommonOps_DDRM.add(beta_work, delta_work, beta_work);
            if (CommonOps_DDRM.elementMaxAbs(delta_work) < 1e-6) {
                converged = true;
                break;
            }
        }
        if (converged) {
            double ll = 0;
            CommonOps_DDRM.mult(X_work, beta_work, eta_work);
            for (int i = 0; i < N; i++) {
                double p_val = 1.0 / (1.0 + Math.exp(-eta_work.data[i]));
                ll += (Y_work.data[i] == 1) ? Math.log(p_val) : Math.log(1.0 - p_val);
                weights_work.data[i] = Math.max(p_val * (1.0 - p_val), 1e-10);
            }
            resultStats[0] = ll;
            resultStats[1] = beta_work.get(0, 0);
            if (targetIdx >= 0 && targetIdx < nCovars) {
                resultStats[2] = beta_work.get(targetIdx, 0);
                hessian_work.zero();
                for (int r = 0; r < nCovars; r++) {
                    for (int c = r; c < nCovars; c++) {
                        double val = 0.0;
                        for (int k = 0; k < N; k++) val += X_work.get(k, r) * weights_work.data[k] * X_work.get(k, c);
                        hessian_work.set(r, c, val);
                        if (r != c) hessian_work.set(c, r, val);
                    }
                }
                solver.setA(hessian_work);
                solver.invert(hessian_work);
                double var = hessian_work.get(targetIdx, targetIdx);
                resultStats[3] = (var >= 0) ? Math.sqrt(var) : Double.NaN;
            }
            return true;
        }
        return false;
    }

    // Grid Utils
    private double[] createGrid(double[] data, int gridNum, double tauMin) {
        if (data == null || data.length == 0) return new double[0];
        double[] sorted = data.clone();
        Arrays.sort(sorted);
        int minIdx = (int) Math.ceil(N * tauMin);
        int maxIdx = (int) Math.floor(N * (1.0 - tauMin));
        if (minIdx >= maxIdx) return new double[]{sorted[N / 2]};
        double[] grid = new double[gridNum];
        double step = (double) (maxIdx - minIdx) / (gridNum - 1);
        int cnt = 0;
        double last = -Double.MAX_VALUE;
        for (int i = 0; i < gridNum; i++) {
            int idx = minIdx + (int) (i * step);
            if (idx > maxIdx) idx = maxIdx;
            double v = sorted[idx];
            if (v > last + 1e-6) {
                grid[cnt++] = v;
                last = v;
            }
        }
        return Arrays.copyOf(grid, cnt);
    }

    private double getGridRange(double[] grid, double val) {
        for (int i = 0; i < grid.length; i++) {
            if (grid[i] == val) {
                double left = (i > 0) ? val - grid[i - 1] : 0;
                double right = (i < grid.length - 1) ? grid[i + 1] - val : 0;
                return Math.max(left, right);
            }
        }
        return (grid.length > 0) ? (grid[grid.length - 1] - grid[0]) / 10.0 : 0.1;
    }

    private double[] createGridInRange(double min, double max, int num) {
        double[] g = new double[num];
        double step = (max - min) / (num - 1);
        for (int i = 0; i < num; i++) g[i] = min + i * step;
        return g;
    }


    // ================== Test Main ==================
    public static void main(String[] args) throws Exception {
        System.out.println("===============================================================");
        System.out.println("    Logistic1ThresholdEstimator1 (V5.0) Validation Suite");
        System.out.println("===============================================================");


        System.out.println("\n[Test 1] Null Hypothesis (H0: No Threshold Effect)");
        testTypeIError(1000, 2000, 0.05);

        double d_true = 5;
        double k_true = 0.5;
        System.out.println("\n[Test 2] Alternative Hypothesis (H1: k=" + k_true + ", d=" + d_true + ")");
        testPower(100, 8000, 0.05, d_true, k_true);
        // 测试回退机制：当数据实际上是线性关系时
        testLinearFallback();

    }

    private static void testTypeIError(int nSimulations, int nSamples, double targetAlpha) throws Exception {
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(204);
        int p_cov = 2;
        double[] x = new double[nSamples];
        double[][] z = new double[nSamples][p_cov];
        double[] y = new double[nSamples];
        Logistic1ThresholdEstimator1 estimator = new Logistic1ThresholdEstimator1(nSamples, p_cov + 5);
        estimator.setNumBootstrapReplications(10000);
        estimator.setMinBootstrapReplications(100);
        estimator.setMThreads(30);
        double screeningAlpha = 0.5;
        Logistic1ThresholdEstimator1.ThresholdModelResult result = new Logistic1ThresholdEstimator1.ThresholdModelResult();
        int positiveCount = 0;
        DoubleArrayList pValues = new DoubleArrayList();
        long start = System.currentTimeMillis();

        for (int sim = 0; sim < nSimulations; sim++) {
            for (int i = 0; i < nSamples; i++) {
                x[i] = rng.nextUniform(0, 100);
                z[i][0] = rng.nextGaussian(0, 1);
                z[i][1] = rng.nextGaussian(0, 1);
                double lp = -1.0 + 0.5 * z[i][0] - 0.5 * z[i][1];
                double prob = 1.0 / (1.0 + Math.exp(-lp));
                y[i] = (rng.nextUniform(0, 1) < prob) ? 1.0 : 0.0;
            }
            estimator.updateObservedData(y, x, z);
            estimator.estimateParametersAndTestTwoStage(screeningAlpha, 12345 + sim, result);
            if (!Double.isNaN(result.pValueK)) {
                pValues.add(result.pValueK);
                if (result.pValueK < targetAlpha) positiveCount++;
            }
        }
        double rate = pValues.isEmpty() ? 0 : (double) positiveCount / pValues.size();
        System.out.println("Observed Rate: " + String.format("%.4f", rate) + " (Time: " + (System.currentTimeMillis() - start) + "ms)");
        PValuePainter painter = new PValuePainter(350, 300);
        double pValueTolerationLevel = 1E-10;
        DList<String> legs = DList.init();
         DList<DoubleArrayList> pList = DList.init();
        legs.add("Error");
        pList.add(pValues);

        String plotFilePath = "./t1.error.pdf";
        painter.drawMultipleQQPlotPDF(pList, legs, null, plotFilePath, pValueTolerationLevel);
    }

    private static void testLinearFallback() {
        System.out.println("\n[Test 3] Linear Fallback Check (True Model is Linear)");
        int nSamples = 10000;
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(999);
        double[] x = new double[nSamples];
        double[][] z = new double[nSamples][1];
        double[] y = new double[nSamples];

        // 生成纯线性数据: Logit = -2 + 0.1*X

        double beta = 0.2;
        double zBeta = 0.1;
        for (int i = 0; i < nSamples; i++) {
            x[i] = rng.nextUniform(0, 10);
            z[i][0] = rng.nextGaussian(0, 1);
            double lp = -2.0 + beta * x[i] + zBeta * z[i][0]; // 强线性效应
            double prob = 1.0 / (1.0 + Math.exp(-lp));
            y[i] = (rng.nextUniform(0, 1) < prob) ? 1.0 : 0.0;
        }

        Logistic1ThresholdEstimator1 estimator = new Logistic1ThresholdEstimator1(nSamples, 5);
        estimator.setNumBootstrapReplications(500);
        estimator.setDhatReportPValueThreshold(0.01); // 设低一点，强迫回退（如果阈值拟合P值不是极小的话）

        Logistic1ThresholdEstimator1.ThresholdModelResult result = new Logistic1ThresholdEstimator1.ThresholdModelResult();
        estimator.updateObservedData(y, x, z);
        estimator.estimateParametersAndTestTwoStage(0.5, 12345, result);

        System.out.println("True beta=: " + beta + " No cut.");
        System.out.println("Result: " + result);
        if (Double.isNaN(result.d_hat)) {
            System.out.println("SUCCESS: Fallback triggered (d_hat is NaN).");
            System.out.println("Estimated Linear Beta (True=0.3): " + String.format("%.4f", result.k_hat));
        } else {
            System.out.println("NOTE: Threshold model was significant enough (" + result.pValueK + ") so no fallback occurred.");
        }
    }


    private static void testPower(int nSimulations, int nSamples, double targetAlpha, double d_true, double k_true) {
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(225);

        double b0_true = -1.5;
        int p_cov = 2;
        double[] x = new double[nSamples];
        double[][] z = new double[nSamples][p_cov];
        double[] y = new double[nSamples];

        // 1. 初始化阈值模型估计器
        Logistic1ThresholdEstimator1 thresholdEstimator = new Logistic1ThresholdEstimator1(nSamples, p_cov + 5);
        thresholdEstimator.setNumBootstrapReplications(1000);
        thresholdEstimator.setMinBootstrapReplications(100);
        thresholdEstimator.setMThreads(30); // 根据你的机器调整
        double screeningAlpha = 0.5;
        Logistic1ThresholdEstimator1.ThresholdModelResult thresholdResult = new Logistic1ThresholdEstimator1.ThresholdModelResult();

        // 2. 初始化普通逻辑回归估计器 (Standard Additive Model)
        // 使用现有的 LogisticRegressionGtyFast 进行一次 Score Test 即可快速获得 P 值和 Beta
        // 或者使用全模型拟合。这里为了公平对比 Power，用 Score Test 是标准的做法。
        Logistic1ThresholdEstimator1.LogisticRegressionGtyFast standardEstimator =
                new Logistic1ThresholdEstimator1.LogisticRegressionGtyFast(nSamples, p_cov + 2); // +2 for intercept and X

        // 统计量收集
        int thresholdDetected = 0;
        int standardDetected = 0;

        DescriptiveStatistics statsD_hat = new DescriptiveStatistics();
        DescriptiveStatistics statsK_hat_Threshold = new DescriptiveStatistics(); // 阈值模型的 k
        DescriptiveStatistics statsBeta_hat_Standard = new DescriptiveStatistics(); // 普通模型的 beta (X的系数)

        long startTime = System.currentTimeMillis();
        System.out.println("Running Comparison Simulation (H1: d=" + d_true + ", k=" + k_true + ")...");

        for (int sim = 0; sim < nSimulations; sim++) {
            // 生成数据
            for (int i = 0; i < nSamples; i++) {
                x[i] = rng.nextUniform(0, 100);
                z[i][0] = rng.nextGaussian(0, 1);
                z[i][1] = rng.nextGaussian(0, 1);
                double thresholdPart = (x[i] >= d_true) ? k_true : 0.0;
                double lp = b0_true + 0.5 * z[i][0] - 0.5 * z[i][1] + thresholdPart;
                double prob = 1.0 / (1.0 + Math.exp(-lp));
                y[i] = (rng.nextUniform(0, 1) < prob) ? 1.0 : 0.0;
            }

            // --- A. 运行阈值模型 ---
            thresholdEstimator.updateObservedData(y, x, z);
            thresholdEstimator.estimateParametersAndTestTwoStage(screeningAlpha, 12345 + sim, thresholdResult);

            if (!Double.isNaN(thresholdResult.pValueK) && thresholdResult.pValueK < targetAlpha) {
                thresholdDetected++;
                if (!Double.isNaN(thresholdResult.d_hat)) {
                    statsD_hat.addValue(thresholdResult.d_hat);
                    statsK_hat_Threshold.addValue(thresholdResult.k_hat);
                }
            }

            // --- B. 运行普通逻辑回归 (Standard Logistic Regression) ---
            // H0: Logit(P) = Z*gamma (Null Model)
            standardEstimator.preCalculate(y, z);
            // Test X as a linear predictor
            // 构造 X 向量 (double[] x)
            double chiSqStandard = standardEstimator.testSnp(x, null);

            double pValStandard = 1.0;
            double betaStandard = Double.NaN; // Score Test 不直接给 beta，需要近似或全模型

            if (!Double.isNaN(chiSqStandard)) {
                pValStandard = Probability.chiSquareComplemented(1, chiSqStandard);
                // 粗略估计 beta ~ sqrt(ChiSq) / sqrt(Info)，或者仅比较 Power
                // 为了获取准确的 Beta，我们需要 fitFullLogisticModel。
                // 但为了 Power 对比，P 值足矣。
                if (pValStandard < targetAlpha) {
                    standardDetected++;
                    // 如果你想看普通模型的 beta 偏离多少，这里其实没有直接的 "True Beta"，因为模型是错的。
                    // 但我们可以记录它的估计值看看它是不是被"稀释"了。
                    // 这里简单略过 Beta 估计，只看 Power。
                }
            }

            if ((sim + 1) % 50 == 0) System.out.print(".");
        }
        System.out.println();

        double powerThreshold = (double) thresholdDetected / nSimulations;
        double powerStandard = (double) standardDetected / nSimulations;

        System.out.println("\n=== Comparative Results ===");
        System.out.println("Simulation Config: N=" + nSamples + ", Reps=" + nSimulations + ", Alpha=" + targetAlpha);
        System.out.println("True Model: Logit(P) = ... + " + k_true + " * I(X >= " + d_true + ")");
        System.out.println("--------------------------------------------------");
        System.out.println(String.format("%-25s %-15s %-15s", "Metric", "Threshold Model", "Standard Model"));
        System.out.println("--------------------------------------------------");
        System.out.println(String.format("%-25s %-15s %-15s", "Power",
                String.format("%.2f%%", powerThreshold * 100),
                String.format("%.2f%%", powerStandard * 100)));

        System.out.println("\n--- Parameter Estimates (Threshold Model Only) ---");
        System.out.println("d_hat Mean: " + String.format("%.4f", statsD_hat.getMean()) + " (True: " + d_true + ") " + statsD_hat.getValues().length);
        System.out.println("k_hat Mean: " + String.format("%.4f", statsK_hat_Threshold.getMean()) + " (True: " + k_true + ")");

        System.out.println("\nTime Elapsed: " + (System.currentTimeMillis() - startTime) + " ms");

        // 简单结论输出
        if (powerThreshold > powerStandard + 0.05) {
            System.out.println("\nCONCLUSION: Threshold model has significantly higher power ("
                    + String.format("+%.1f%%", (powerThreshold - powerStandard) * 100) + ").");
            System.out.println("Standard regression fails to capture the non-linear step effect.");
        } else if (powerThreshold < powerStandard) {
            System.out.println("\nCONCLUSION: Standard model performs better (Surprising!). Check if d_true is at boundary.");
        } else {
            System.out.println("\nCONCLUSION: Both models perform similarly.");
        }
    }

}