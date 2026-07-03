package edu.sysu.pmglab.stat;

import cern.colt.list.DoubleArrayList;
import cern.jet.stat.Probability;
import edu.sysu.pmglab.container.list.DList;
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
 * 线性回归单阈值模型估计器 (V9.0 Coupled Shuffle & Incremental V)
 * <p>
 * 修复说明：
 * 1. [Final Fix] 采用协变量-残差耦合置换 (Coupled Shuffle)。
 * 同时打乱残差和协变量的行，保持其正交结构。
 * 2. [Correct Denominator] 对每一轮置换，动态计算 genotype 对 shuffled_covariates 的投影方差 V。
 * 3. [Speed Optimization] 利用阈值模型的包含特性，使用增量更新 (Incremental Update)
 * 快速计算 Grid 中每个点的 Z'I 项，避免了重复的矩阵乘法。
 * </p>
 */
public class Linear1ThresholdEstimator1 {

    // ================== 1. 核心计算引擎 ==================
    public static class LinearRegressionGtyFast {
        // Public Data for shuffling
        public final DMatrixRMaj residuals;      // Y - Y_hat
        public final DMatrixRMaj covariates;     // Z (Rows will be shuffled)

        // Constant Null Model Params
        public final DMatrixRMaj invXtX;         // (Z'Z)^-1 (Constant under row permutation)
        public double residualVariance;          // RSS / (N-P-1)

        // Workspaces
        private final DMatrixRMaj xtx;
        private final DMatrixRMaj xty;
        private final DMatrixRMaj xCovT;
        private final DMatrixRMaj betaNull;
        private final DMatrixRMaj yHatNull;

        // Temp vectors for V calculation
        private final DMatrixRMaj vec_P_1;
        private final DMatrixRMaj temp_P_1;

        private final LinearSolverDense<DMatrixRMaj> solverSymm;
        private final LinearSolverDense<DMatrixRMaj> solverQR;

        private int nSamples;
        private int nCovars;

        public LinearRegressionGtyFast(int maxSamples, int maxCovars) {
            this.residuals = new DMatrixRMaj(maxSamples, 1);
            this.covariates = new DMatrixRMaj(maxSamples, maxCovars);
            this.invXtX = new DMatrixRMaj(maxCovars, maxCovars);

            this.xtx = new DMatrixRMaj(maxCovars, maxCovars);
            this.xty = new DMatrixRMaj(maxCovars, 1);
            this.xCovT = new DMatrixRMaj(maxCovars, maxSamples);
            this.betaNull = new DMatrixRMaj(maxCovars, 1);
            this.yHatNull = new DMatrixRMaj(maxSamples, 1);

            this.vec_P_1 = new DMatrixRMaj(maxCovars, 1);
            this.temp_P_1 = new DMatrixRMaj(maxCovars, 1);

            this.solverSymm = LinearSolverFactory_DDRM.symmPosDef(maxCovars);
            this.solverQR = LinearSolverFactory_DDRM.qr(maxCovars, maxCovars);
        }

        public void preCalculate(double[] yPhenotype, double[][] zInput) {
            this.nSamples = yPhenotype.length;
            int nZ = (zInput != null && zInput.length > 0) ? zInput[0].length : 0;
            this.nCovars = 1 + nZ;

            // 1. Construct Z (Intercept + Covariates)
            covariates.reshape(nSamples, nCovars);
            double[] zData = covariates.data;
            int idx = 0;
            for (int i = 0; i < nSamples; i++) {
                zData[idx++] = 1.0;
                if (nZ > 0) {
                    double[] row = zInput[i];
                    for (int j = 0; j < nZ; j++) zData[idx++] = row[j];
                }
            }

            // 2. Compute (Z'Z)^-1
            xCovT.reshape(nCovars, nSamples);
            CommonOps_DDRM.transpose(covariates, xCovT);

            xtx.reshape(nCovars, nCovars);
            CommonOps_DDRM.multTransA(covariates, covariates, xtx);

            invXtX.reshape(nCovars, nCovars);
            if (!solverSymm.setA(xtx)) {
                if (!solverQR.setA(xtx)) throw new RuntimeException("Matrix singular");
                solverQR.invert(invXtX);
            } else {
                solverSymm.invert(invXtX);
            }

            // 3. Compute Residuals Y - Z*beta
            residuals.reshape(nSamples, 1);
            System.arraycopy(yPhenotype, 0, residuals.data, 0, nSamples);

            xty.reshape(nCovars, 1);
            CommonOps_DDRM.mult(xCovT, residuals, xty);

            betaNull.reshape(nCovars, 1);
            CommonOps_DDRM.mult(invXtX, xty, betaNull);

            yHatNull.reshape(nSamples, 1);
            CommonOps_DDRM.mult(covariates, betaNull, yHatNull);

            CommonOps_DDRM.subtract(residuals, yHatNull, residuals);

            double rss = CommonOps_DDRM.dot(residuals, residuals);
            this.residualVariance = rss / (nSamples - nCovars);
        }

        /**
         * Calculate V = G'G - G'Z (Z'Z)^-1 Z'G
         * Where G'Z is passed as a pre-calculated vector (sum of Z rows)
         */
        public double calculateV_Quick(double gTg, DMatrixRMaj gTz_vec) {
            // temp = (Z'Z)^-1 * (Z'G)
            CommonOps_DDRM.mult(invXtX, gTz_vec, temp_P_1);
            // correction = (Z'G)' * temp
            double correction = CommonOps_DDRM.dot(gTz_vec, temp_P_1);
            return Math.max(1e-12, gTg - correction);
        }
    }

    // ================== Result Structure ==================
    public static class ThresholdModelResult {
        public double b_hat = Double.NaN;
        public double k_hat = Double.NaN;
        public double d_hat = Double.NaN;
        public double rss = Double.POSITIVE_INFINITY;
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

    // Sorting structure
    private Integer[] sortedIndices; // Indices that sort X

    private final DMatrixRMaj X_work;
    private final DMatrixRMaj Y_work;
    private final DMatrixRMaj XtX_work;
    private final DMatrixRMaj invXtX_work;
    private final DMatrixRMaj Xty_work;
    private final DMatrixRMaj beta_work;
    private final DMatrixRMaj yHat_work;
    private final DMatrixRMaj resid_work;

    private final LinearSolverDense<DMatrixRMaj> solverSymm;
    private final LinearSolverDense<DMatrixRMaj> solverQR;
    private final LinearRegressionGtyFast fastTester;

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

    public Linear1ThresholdEstimator1() {
        this(50000, 20);
    }

    public Linear1ThresholdEstimator1(int maxSamples, int maxCovariates) {
        int maxCols = maxCovariates + 2;
        this.X_work = new DMatrixRMaj(maxSamples, maxCols);
        this.Y_work = new DMatrixRMaj(maxSamples, 1);
        this.XtX_work = new DMatrixRMaj(maxCols, maxCols);
        this.invXtX_work = new DMatrixRMaj(maxCols, maxCols);
        this.Xty_work = new DMatrixRMaj(maxCols, 1);
        this.beta_work = new DMatrixRMaj(maxCols, 1);
        this.yHat_work = new DMatrixRMaj(maxSamples, 1);
        this.resid_work = new DMatrixRMaj(maxSamples, 1);
        this.solverSymm = LinearSolverFactory_DDRM.symmPosDef(maxCols);
        this.solverQR = LinearSolverFactory_DDRM.qr(maxCols, maxCols);
        this.fastTester = new LinearRegressionGtyFast(maxSamples, maxCovariates + 1);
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

        // Pre-sort indices by X for Incremental Update algorithm
        this.sortedIndices = new Integer[N];
        for (int i = 0; i < N; i++) sortedIndices[i] = i;
        Arrays.sort(sortedIndices, (i, j) -> Double.compare(x_ref[i], x_ref[j]));
    }

    // Setters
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

    public void estimateParametersAndTestTwoStage(double screeningAlpha, int randSeed, ThresholdModelResult result) {
        if (mThreads > 1 && (sharedExecutor == null || sharedExecutor.isShutdown())) {
            sharedExecutor = Executors.newFixedThreadPool(mThreads);
            ownExecutor = true;
        }
        try {
            // Init
            result.b_hat = Double.NaN;
            result.k_hat = Double.NaN;
            result.d_hat = Double.NaN;
            result.rss = Double.POSITIVE_INFINITY;
            result.k_tStat = Double.NaN;
            result.pValueK = Double.NaN;
            result.pValueK_NormalFit = Double.NaN;

            // 1. Fit Models
            double[] thrStats = new double[4];
            double d_hat = runHierarchicalRssSearch(y_ref, thrStats);
            double[] linStats = new double[4];
            boolean linSuccess = fitStandardLinearModel(linStats);

            // 2. BIC Selection
            boolean forceLinear = false;
            if (linSuccess) {
                if (Double.isNaN(d_hat)) {
                    forceLinear = true;
                } else {
                    double k_lin = 2.0 + p;
                    double k_thr = 3.0 + p;
                    double rssLin = Math.max(linStats[0], 1e-12);
                    double rssThr = Math.max(thrStats[0], 1e-12);
                    double bicLinear = N * Math.log(rssLin / N) + k_lin * Math.log(N);
                    double bicThreshold = N * Math.log(rssThr / N) + k_thr * Math.log(N);
                    if (bicLinear <= bicThreshold) forceLinear = true;
                }
            } else if (Double.isNaN(d_hat)) return;

            // 3. Fill Result
            if (!forceLinear) {
                result.d_hat = d_hat;
                result.rss = thrStats[0];
                result.b_hat = thrStats[1];
                result.k_hat = thrStats[2];
                result.k_stdErr = thrStats[3];
                if (!Double.isNaN(result.k_stdErr) && result.k_stdErr > 1e-9)
                    result.k_tStat = result.k_hat / result.k_stdErr;
                double obsChiSq = (!Double.isNaN(result.k_tStat)) ? Math.pow(result.k_tStat, 2) : 0.0;
                result.pValueK = Probability.chiSquareComplemented(1, obsChiSq);
                result.pValueK_NormalFit = result.pValueK;
            } else {
                result.k_hat = linStats[2];
                result.pValueK = 1.0;
            }

            // 4. Omnibus Permutation (Coupled Shuffle)
            if (result.pValueK < screeningAlpha && this.numBootstrapReplications > 0) {
                // Pre-calc Null model
                fastTester.preCalculate(y_ref, z_ref);

                // Observed Max Score
                double obsMaxScore = calculateObservedMaxScore();

                double bootP;
                if (mThreads > 1) bootP = runCoupledShuffleParallel(randSeed, obsMaxScore, screeningAlpha);
                else bootP = runCoupledShuffleSequential(randSeed, obsMaxScore, screeningAlpha);
                result.pValueK = bootP;
            }

            // 5. Fallback
            if (forceLinear || result.pValueK > this.dhatReportPValueThreshold) {
                if (linSuccess) {
                    result.d_hat = Double.NaN;
                    result.rss = linStats[0];
                    result.b_hat = linStats[1];
                    result.k_hat = linStats[2];
                    result.k_stdErr = linStats[3];
                    if (!Double.isNaN(result.k_stdErr) && result.k_stdErr > 1e-9)
                        result.k_tStat = result.k_hat / result.k_stdErr;
                    else result.k_tStat = 0;
                    if (result.pValueK > screeningAlpha) {
                        double chiSq = result.k_tStat * result.k_tStat;
                        result.pValueK = Probability.chiSquareComplemented(1, chiSq);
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
        // Just use the sequential runner logic with the original permutation index [0, 1, ..., N-1]
        int[] identityPerm = new int[N];
        for (int i = 0; i < N; i++) identityPerm[i] = i;

        // We can reuse the Coupled Shuffle logic for the observed data (it's just "perm 0")
        return calculateMaxScoreForPermutation(identityPerm, new DMatrixRMaj(p + 1, 1));
    }

    /**
     * Core Algorithm: Max Score for a specific permutation of (e, Z)
     * Using Incremental Update for the Grid.
     */
    private double calculateMaxScoreForPermutation(int[] permIndex, DMatrixRMaj tempVec) {
        double maxScore = 0.0;
        double sigma2 = fastTester.residualVariance;
        int nCov = p + 1;
        double[] zData = fastTester.covariates.data;
        double[] rData = fastTester.residuals.data;

        // 1. Linear Scan
        // U = sum(X_i * e_perm_i)
        // V = X'X - X'Z_perm (Z'Z)^-1 Z_perm'X
        // Since X is fixed, and Z_perm'Z_perm = Z'Z (sum doesn't change order),
        // we can calculate V dynamically.

        // Calculate G'Z_perm vector (sum of x_i * z_perm_i)
        double[] gTz_lin = tempVec.data;
        Arrays.fill(gTz_lin, 0.0);
        double U_lin = 0.0;
        double gTg_lin = 0.0;

        for (int i = 0; i < N; i++) {
            int permIdx = permIndex[i]; // The row of Z/e mapped to position i
            double xVal = x_ref[i];

            U_lin += xVal * rData[permIdx];
            gTg_lin += xVal * xVal;

            int zOff = permIdx * nCov;
            for (int j = 0; j < nCov; j++) {
                gTz_lin[j] += xVal * zData[zOff + j];
            }
        }

        double V_lin = fastTester.calculateV_Quick(gTg_lin, tempVec);
        if (V_lin > 1e-9) {
            double score = (U_lin * U_lin) / (sigma2 * V_lin);
            if (score > maxScore) maxScore = score;
        }

        // 2. Grid Scan with Incremental Update
        // Sorted indices: sortedIndices[0] is index of smallest X, sortedIndices[N-1] largest.
        // As d increases, we remove points from the ">= d" set.
        // Initial State: d = min(X). All points are included.
        // sum(I_d * Z_perm) = sum(Z_perm) = sum(Z). (Constant vector sumZ)

        // Calculate Total Sums (Start point)
        double U_grid = 0.0;
        double[] gTz_grid = new double[nCov]; // Re-allocate or use another buffer
        // Ideally reuse buffer, but for clarity:
        // Initial U is sum of all residuals (Should be 0 if centered, but compute to be safe)
        // Initial gTz is sum of all Z rows.

        for (int i = 0; i < N; i++) {
            int permIdx = permIndex[i];
            U_grid += rData[permIdx];
            int zOff = permIdx * nCov;
            for (int j = 0; j < nCov; j++) gTz_grid[j] += zData[zOff + j];
        }

        // Define Grid range in terms of sorted indices
        int minIdx = (int) Math.ceil(N * tauMinProportion);
        int maxIdx = (int) Math.floor(N * (1.0 - tauMinProportion));

        // Pointer to current start of the "1"s group in sorted array
        int currentStart = 0;

        double[] grid = createGrid(x_ref, coarseGridNum, tauMinProportion);
        // Note: createGrid sorts implicitly. We just need to map d to sortedIndices.

        for (double d : grid) {
            // Remove points that are now < d
            while (currentStart < N && x_ref[sortedIndices[currentStart]] < d) {
                int originalIdx = sortedIndices[currentStart]; // The position in x_ref
                int permIdx = permIndex[originalIdx]; // The row of Z/e mapped here

                // Subtract from running sums
                U_grid -= rData[permIdx];
                int zOff = permIdx * nCov;
                for (int j = 0; j < nCov; j++) gTz_grid[j] -= zData[zOff + j];

                currentStart++;
            }

            // Check valid split count
            int n1 = N - currentStart; // Count of 1s
            if (n1 < 2 || (N - n1) < 2) continue;

            // Calculate Score
            // gTg for indicator is just count of 1s
            System.arraycopy(gTz_grid, 0, tempVec.data, 0, nCov);
            double V_grid = fastTester.calculateV_Quick((double) n1, tempVec);

            if (V_grid > 1e-9) {
                double score = (U_grid * U_grid) / (sigma2 * V_grid);
                if (score > maxScore) maxScore = score;
            }
        }

        return maxScore;
    }

    private double runCoupledShuffleSequential(int randSeed, double obsScore, double alpha) {
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(randSeed);

        int[] permIndex = new int[N];
        for (int i = 0; i < N; i++) permIndex[i] = i;

        DMatrixRMaj tempVec = new DMatrixRMaj(p + 1, 1);
        int exceedCount = 0;
        int validBoot = 0;
        int checkPoint = 50;

        for (int r = 0; r < numBootstrapReplications; r++) {
            // Shuffle Index Array
            for (int i = N - 1; i > 0; i--) {
                int index = rng.nextInt(0, i);
                int tmp = permIndex[index];
                permIndex[index] = permIndex[i];
                permIndex[i] = tmp;
            }

            double permScore = calculateMaxScoreForPermutation(permIndex, tempVec);

            validBoot++;
            if (permScore >= obsScore) exceedCount++;

            if (validBoot == checkPoint) {
                double p_curr = (exceedCount + 1.0) / (validBoot + 1.0);
                double se = Math.sqrt(p_curr * (1 - p_curr) / validBoot);
                if (p_curr - 2.58 * se > alpha) return p_curr;
                checkPoint = Math.min(numBootstrapReplications, checkPoint * 2);
            }
        }
        return (double) (exceedCount + 1) / (validBoot + 1);
    }

    private double runCoupledShuffleParallel(int randSeed, double obsScore, double alpha) {
        AtomicInteger exceedCount = new AtomicInteger(0);
        AtomicInteger validBoot = new AtomicInteger(0);
        int batchSize = bootstrapBatchSize;
        List<Future<Integer>> futures = new ArrayList<>();
        int completed = 0;

        for (int i = 0; i < numBootstrapReplications; i += batchSize) {
            final int currentBatchSize = Math.min(batchSize, numBootstrapReplications - i);
            final int startSeed = randSeed + i;

            futures.add(sharedExecutor.submit(() -> {
                RandomDataGenerator localRng = new RandomDataGenerator();
                int[] localPerm = new int[N];
                for (int k = 0; k < N; k++) localPerm[k] = k;
                DMatrixRMaj localTemp = new DMatrixRMaj(p + 1, 1);

                int localExceed = 0;
                for (int b = 0; b < currentBatchSize; b++) {
                    localRng.reSeed(startSeed + b);
                    // Shuffle
                    for (int k = N - 1; k > 0; k--) {
                        int idx = localRng.nextInt(0, k);
                        int tmp = localPerm[idx];
                        localPerm[idx] = localPerm[k];
                        localPerm[k] = tmp;
                    }

                    double score = calculateMaxScoreForPermutation(localPerm, localTemp);
                    if (score >= obsScore) localExceed++;
                }
                return localExceed;
            }));
        }

        for (Future<Integer> f : futures) {
            try {
                int exceeds = f.get();
                validBoot.addAndGet(Math.min(batchSize, numBootstrapReplications - completed));
                exceedCount.addAndGet(exceeds);
                completed += batchSize;
                if (completed >= minBootstrapReplications) {
                    double p_curr = (exceedCount.get() + 1.0) / (completed + 1.0);
                    double se = Math.sqrt(p_curr * (1 - p_curr) / completed);
                    if (p_curr - 2.58 * se > alpha) {
                        for (Future<Integer> rem : futures) if (!rem.isDone()) rem.cancel(true);
                        return p_curr;
                    }
                }
            } catch (Exception e) {
            }
        }
        return (double) (exceedCount.get() + 1) / (completed + 1);
    }

    // ... [Other Helper Methods: createGrid, fit models, etc. same as V7/V8] ...
    private double runHierarchicalRssSearch(double[] currentY, double[] bestFitStats) {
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
        boolean success = fitFullLinearModelZeroGC(bestD, currentY, bestFitStats, false);
        return success ? bestD : Double.NaN;
    }

    private double searchGrid(double[] grid, double[] currentY) {
        double minRSS = Double.POSITIVE_INFINITY;
        double bestD = Double.NaN;
        double[] localStats = new double[4];
        for (double d : grid) {
            if (!isValidSplit(d)) continue;
            if (fitFullLinearModelZeroGC(d, currentY, localStats, false)) {
                if (localStats[0] < minRSS) {
                    minRSS = localStats[0];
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

    private boolean fitStandardLinearModel(double[] resultStats) {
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
        return runOLSSolver(nCovars, y_ref, resultStats, 1);
    }

    private boolean fitFullLinearModelZeroGC(double d_candidate, double[] currentY, double[] resultStats, boolean isH0) {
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
        return runOLSSolver(nCovars, currentY, resultStats, isH0 ? -1 : 1);
    }

    private boolean runOLSSolver(int nCovars, double[] currentY, double[] resultStats, int targetIdx) {
        Y_work.reshape(N, 1);
        System.arraycopy(currentY, 0, Y_work.data, 0, N);
        XtX_work.reshape(nCovars, nCovars);
        invXtX_work.reshape(nCovars, nCovars);
        Xty_work.reshape(nCovars, 1);
        beta_work.reshape(nCovars, 1);
        yHat_work.reshape(N, 1);
        resid_work.reshape(N, 1);
        CommonOps_DDRM.multTransA(X_work, X_work, XtX_work);
        if (!solverSymm.setA(XtX_work)) {
            if (!solverQR.setA(XtX_work)) return false;
            solverQR.invert(invXtX_work);
        } else {
            solverSymm.invert(invXtX_work);
        }
        CommonOps_DDRM.multTransA(X_work, Y_work, Xty_work);
        CommonOps_DDRM.mult(invXtX_work, Xty_work, beta_work);
        CommonOps_DDRM.mult(X_work, beta_work, yHat_work);
        CommonOps_DDRM.subtract(Y_work, yHat_work, resid_work);
        double rss = CommonOps_DDRM.dot(resid_work, resid_work);
        double sigma2 = rss / (N - nCovars);
        resultStats[0] = rss;
        resultStats[1] = beta_work.get(0, 0);
        if (targetIdx >= 0 && targetIdx < nCovars) {
            resultStats[2] = beta_work.get(targetIdx, 0);
            double var = sigma2 * invXtX_work.get(targetIdx, targetIdx);
            resultStats[3] = (var >= 0) ? Math.sqrt(var) : Double.NaN;
        } else {
            resultStats[2] = Double.NaN;
            resultStats[3] = Double.NaN;
        }
        return true;
    }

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
            if (v > last + 1e-9) {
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

    public static void main(String[] args) {
        System.out.println("V9.0 Coupled Shuffle Validation");
        //testTypeIError(10000, 1000, 0.05);
        //testLinearFallback();
        //3.[New] Power Comparison:Threshold vs Standard Linear
        // Scenario: True effect is a step function (Threshold).
        // Expectation: Threshold model should have higher power than Linear model.
        System.out.println("\n[Test 3] Power Comparison (H1: Threshold Effect Exists)");
        testPowerComparison(1000, 1000, 0.05);
    }
    /**
     * Power Comparison & Parameter Estimation Accuracy Test
     */
    private static void testPowerComparison(int nSimulations, int nSamples, double targetAlpha) {
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(2025);

        // Simulation Parameters
        double d_true = 0;   // True threshold cut-point
        double k_true = 0.3;    // True effect size (step height)
        double b0_true = 0.5;   // Intercept
        double error_sd = 1.0;  // Noise level

        int p_cov = 2;
        double[] x = new double[nSamples];
        double[][] z = new double[nSamples][p_cov];
        double[] y = new double[nSamples];

        // Estimator Setup
        Linear1ThresholdEstimator1 estimator = new Linear1ThresholdEstimator1(nSamples, p_cov + 5);
        estimator.setNumBootstrapReplications(1000);
        estimator.setMThreads(10);

        // --- Statistics Containers ---
        int countThresholdSig = 0;
        int countLinearSig = 0;

        // Store estimated parameters only for significant cases (or all, depending on preference)
        // Here we store for ALL cases to see bias even if power is low
        DescriptiveStatistics statsK_Threshold = new DescriptiveStatistics();
        DescriptiveStatistics statsD_Threshold = new DescriptiveStatistics();
        DescriptiveStatistics statsBeta_Linear = new DescriptiveStatistics(); // Slope from linear model

        // Helper for Linear Model Estimation (since we need beta, not just p-value)
        // We can reuse the estimator's fitStandardLinearModel method via a hack or re-implement simple OLS.
        // Simple OLS for beta_linear: beta = Cov(X_adj, Y_adj) / Var(X_adj)
        // We utilize the fastTester internal structures for this.
        LinearRegressionGtyFast linearTester = new LinearRegressionGtyFast(nSamples, p_cov + 1);

        long startTime = System.currentTimeMillis();
        System.out.print("Running simulations");

        for (int sim = 0; sim < nSimulations; sim++) {
            for (int i = 0; i < nSamples; i++) {
                x[i] = rng.nextUniform(0, 100);
                z[i][0] = rng.nextGaussian(0, 1);
                z[i][1] = rng.nextGaussian(0, 1);

                // True Model: Step Function
                double thresholdPart = (x[i] >= d_true) ? k_true : 0.0;
                double expectation = b0_true + 0.5 * z[i][0] - 0.5 * z[i][1] + thresholdPart;
                y[i] = expectation + rng.nextGaussian(0, error_sd);
            }

            // --- 1. Threshold Model ---
            ThresholdModelResult resultThr = new ThresholdModelResult();
            estimator.updateObservedData(y, x, z);
            estimator.estimateParametersAndTestTwoStage(0.5, 12345 + sim, resultThr);

            if (!Double.isNaN(resultThr.pValueK) && resultThr.pValueK < targetAlpha) {
                countThresholdSig++;
            }

            // Record parameters if the model successfully identified a threshold (d_hat is not NaN)
            if (!Double.isNaN(resultThr.d_hat)) {
                statsK_Threshold.addValue(resultThr.k_hat);
                statsD_Threshold.addValue(resultThr.d_hat);
            }

            // --- 2. Standard Linear Model ---
            linearTester.preCalculate(y, z); // Regress Y on Z

            // Calculate Beta_Linear manually:
            // beta = (X' (I-P) Y) / (X' (I-P) X) = U / V
            // We need U and V from Score Test logic

            // Calculate U (Numerator of Score)
            double U_lin = 0;
            double[] rData = linearTester.residuals.data; // Y - Z*beta
            for(int i=0; i<nSamples; i++) U_lin += x[i] * rData[i];

            // Calculate V (Effective Variance of X)
            // V = sum(x^2) - (X'Z) (Z'Z)^-1 (Z'X)
            double gTg = 0;
            DMatrixRMaj gTz = new DMatrixRMaj(p_cov + 1, 1);
            for(int i=0; i<nSamples; i++) {
                gTg += x[i] * x[i];
                gTz.data[0] += x[i] * 1.0;
                for(int j=0; j<p_cov; j++) gTz.data[j+1] += x[i] * z[i][j];
            }
            double V_lin = linearTester.calculateV_Quick(gTg, gTz);

            if (V_lin > 1e-9) {
                double betaLin = U_lin / V_lin;
                statsBeta_Linear.addValue(betaLin);

                // Calculate P-value for Power comparison
                double chiSqLin = (U_lin * U_lin) / (linearTester.residualVariance * V_lin);
                double pValLin = Probability.chiSquareComplemented(1, chiSqLin);
                if (pValLin < targetAlpha) {
                    countLinearSig++;
                }
            }

            if ((sim + 1) % 20 == 0) System.out.print(".");
        }
        System.out.println();

        double powerThr = (double) countThresholdSig / nSimulations;
        double powerLin = (double) countLinearSig / nSimulations;

        System.out.println("\n=== Power & Estimation Results ===");
        System.out.println("Config: N=" + nSamples + ", Reps=" + nSimulations + ", Alpha=" + targetAlpha);
        System.out.println("Truth : k=" + k_true + " * I(X >= " + d_true + ")");
        System.out.println("--------------------------------------------------");
        System.out.println(String.format("%-25s %-15s %-15s", "Metric", "Threshold Model", "Standard Linear"));
        System.out.println("--------------------------------------------------");
        System.out.println(String.format("%-25s %-15s %-15s", "Power",
                String.format("%.2f%%", powerThr * 100),
                String.format("%.2f%%", powerLin * 100)));

        System.out.println("\n--- Parameter Estimates ---");
        System.out.println("Threshold k_hat (Mean): " + String.format("%.4f", statsK_Threshold.getMean()) +
                " (SD: " + String.format("%.4f", statsK_Threshold.getStandardDeviation()) + ") "+statsK_Threshold.getValues().length);
        System.out.println("Threshold d_hat (Mean): " + String.format("%.4f", statsD_Threshold.getMean()) +
                " (Truth: " + d_true + ")");

        System.out.println("Linear beta_hat (Mean): " + String.format("%.4f", statsBeta_Linear.getMean()) +
                " (Interpretation: Avg slope forced on step)");

        System.out.println("\n--------------------------------------------------");
        System.out.println("Bias (k_hat - k_true): " + String.format("%.4f", statsK_Threshold.getMean() - k_true));

        if (powerThr > powerLin + 0.05) {
            System.out.println("CONCLUSION: Threshold model has significantly higher power.");
        } else {
            System.out.println("CONCLUSION: Power difference is small or Linear is better (Check d_true location).");
        }

        System.out.println("Time Elapsed: " + (System.currentTimeMillis() - startTime) + " ms");
    }

    private static void testTypeIError(int nSimulations, int nSamples, double targetAlpha) {
        System.out.println("\n[Test 1] H0 (No Effect)");
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(2024);
        int p_cov = 2;
        double[] x = new double[nSamples];
        double[][] z = new double[nSamples][p_cov];
        double[] y = new double[nSamples];
        Linear1ThresholdEstimator1 estimator = new Linear1ThresholdEstimator1(nSamples, p_cov + 5);
        estimator.setNumBootstrapReplications(10000);
        estimator.setDhatReportPValueThreshold(0.05);
        estimator.setMThreads(10);

        ThresholdModelResult result = new ThresholdModelResult();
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
            estimator.estimateParametersAndTestTwoStage(0.5, 12345 + sim, result);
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

    private static void testLinearFallback() {
        System.out.println("Linear Fallback Check");
        int nSamples = 1000;
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(999);
        double[] x = new double[nSamples];
        double[][] z = new double[nSamples][1];
        double[] y = new double[nSamples];
        for (int i = 0; i < nSamples; i++) {
            x[i] = rng.nextUniform(0, 10);
            z[i][0] = rng.nextGaussian(0, 1);
            y[i] = 1.0 + 0.3 * x[i] + z[i][0] + rng.nextGaussian(0, 1.0);
        }
        Linear1ThresholdEstimator1 estimator = new Linear1ThresholdEstimator1(nSamples, 5);
        estimator.setNumBootstrapReplications(500);
        ThresholdModelResult result = new ThresholdModelResult();
        estimator.updateObservedData(y, x, z);
        estimator.estimateParametersAndTestTwoStage(0.5, 12345, result);
        System.out.println("Result: " + result);
    }
}