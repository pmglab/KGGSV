package edu.sysu.pmglab.stat;

import cern.jet.stat.Probability;

import org.apache.commons.math3.random.RandomDataGenerator;
import org.ejml.data.SingularMatrixException;
import org.ejml.simple.SimpleMatrix;

import java.util.*;
import java.util.concurrent.*;
import java.util.stream.Collectors;

public class Logistic2ThresholdEstimator2 {

    // --- Inner classes (ThresholdModelResult, ModelFitDetails, etc.) ---
    // These do not depend on the linear algebra library and remain the same.
    public static class ThresholdModelResult {
        public double b_hat = Double.NaN;
        public double k_hat = Double.NaN;
        public double[] z_hat;
        public double c_hat = Double.NaN;
        public int d_hat = -1;
        public double logLikelihood = Double.NEGATIVE_INFINITY;
        public double k_stdErr = Double.NaN;
        public double k_tStat = Double.NaN;
        public double pValueK = Double.NaN;

        @Override
        public String toString() {
            String z_hat_str = "N/A";
            if (z_hat != null && z_hat.length > 0) {
                z_hat_str = Arrays.stream(z_hat)
                        .mapToObj(val -> String.format("%.4f", val))
                        .collect(Collectors.joining(", "));
            }
            return "ThresholdModelResult{" +
                    "\nb_hat=" + String.format("%.4f", b_hat) +
                    ", \nk_hat=" + String.format("%.4f", k_hat) +
                    ", \nz_hat=[" + z_hat_str + "]" +
                    ", \nc_hat=" + String.format("%.4f", c_hat) +
                    ", \nd_hat=" + d_hat +
                    ", \nlogLikelihood=" + String.format("%.4f", logLikelihood) +
                    ", \nk_stdErr=" + String.format("%.4f", k_stdErr) +
                    ", \nk_tStat=" + String.format("%.4f", k_tStat) +
                    ", \npValueK (Bootstrap)=" + (Double.isNaN(pValueK) ? "NaN" : String.format("%.4f", pValueK)) +
                    "\n}";
        }
    }

    private static class ModelFitDetails {
        public double b_hat = Double.NaN;
        public double k_hat = Double.NaN;
        public double[] z_hat;
        public double c_hat = Double.NaN;
        public int d_hat = -1;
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

    // --- Class Fields ---
    private final int[] y_int_orig;
    private final double[][] X_orig;
    private final double[][] sortedX;
    private final double[][] Z_orig;
    private final int N;
    private final int m;
    private final int p;

    private double tauMinProportion = 0.10;
    private int numBootstrapReplications = 199;
    private int numQuantilesForC = 50;
    private final int MAX_ITER_LOGISTIC = 25; // Reduced iterations, usually converges fast
    private final double CONVERGENCE_TOL_LOGISTIC = 1e-6;

    // --- Constructor ---
    public Logistic2ThresholdEstimator2(double[] y, double[][] X_param, double[][] Z_param) {
        this.y_int_orig = Arrays.stream(y).mapToInt(val -> (int) Math.round(val)).toArray();
        this.N = y.length;

        if (X_param.length != N) throw new IllegalArgumentException("X length mismatch with Y");
        this.m = (N > 0 && X_param[0] != null) ? X_param[0].length : 0;
        if (this.m == 0 && N > 0) throw new IllegalArgumentException("X cannot be empty.");

        this.X_orig = new double[X_param.length][];
        this.sortedX = new double[X_param.length][];
        for (int i = 0; i < X_param.length; i++) {
            if (X_param[i] != null) {
                this.X_orig[i] = X_param[i].clone();
                this.sortedX[i] = X_param[i].clone();
                Arrays.sort(this.sortedX[i]);
            }
        }

        if (Z_param != null) {
            if (Z_param.length != N) throw new IllegalArgumentException("Z length mismatch with Y");
            this.Z_orig = new double[Z_param.length][];
            this.p = (N > 0 && Z_param[0] != null) ? Z_param[0].length : 0;
            for (int i = 0; i < Z_param.length; i++) {
                if (Z_param[i] != null) this.Z_orig[i] = Z_param[i].clone();
                else if (this.p > 0) this.Z_orig[i] = new double[this.p];
            }
        } else {
            this.Z_orig = null;
            this.p = 0;
        }
    }

    // --- Setters ---
    public void setTauMinProportion(double tau) {
        this.tauMinProportion = tau;
    }

    public void setNumBootstrapReplications(int num) {
        this.numBootstrapReplications = num;
    }

    public void setNumQuantilesForC(int numQuantiles) {
        this.numQuantilesForC = Math.max(10, numQuantiles);
    }

    // --- Helper Methods (Optimized or using EJML) ---

    private int countGreaterEqualSorted(double[] sorted_x_row, double c_val) {
        // This binary search is already efficient.
        if (sorted_x_row == null || sorted_x_row.length == 0) return 0;
        int low = 0, high = sorted_x_row.length - 1, firstGeIndex = sorted_x_row.length;
        while (low <= high) {
            int mid = low + (high - low) / 2;
            if (sorted_x_row[mid] >= c_val) {
                firstGeIndex = mid;
                high = mid - 1;
            } else {
                low = mid + 1;
            }
        }
        return sorted_x_row.length - firstGeIndex;
    }

    private List<Double> createCGrid() {
        // This method is a one-off setup cost, so original logic is fine.
        if (N == 0 || m == 0) {
            return Collections.emptyList();
        }
        Set<Double> uniqueXValuesSet = new HashSet<>();
        for (int i = 0; i < N; i++) {
            if (this.X_orig[i] != null) {
                for (int j = 0; j < m; j++) uniqueXValuesSet.add(this.X_orig[i][j]);
            }
        }
        if (uniqueXValuesSet.isEmpty()) return Collections.emptyList();
        List<Double> sortedUniqueXValues = new ArrayList<>(uniqueXValuesSet);
        Collections.sort(sortedUniqueXValues);
        if (sortedUniqueXValues.size() <= numQuantilesForC) return sortedUniqueXValues;

        List<Double> c_grid =  new ArrayList<>();
        for (int k = 0; k < numQuantilesForC; k++) {
            double fraction = (double) k / (numQuantilesForC - 1.0);
            int index = (int) Math.round(fraction * (sortedUniqueXValues.size() - 1.0));
            c_grid.add(sortedUniqueXValues.get(index));
        }
        return c_grid.stream().distinct().sorted().collect(Collectors.toList());
    }

    private SimpleMatrix computeXtWX_Optimized(SimpleMatrix X_full, double[] weights) {
        int nObs = X_full.numRows();
        int numCoeffs = X_full.numCols();
        double[][] XtWX_data = new double[numCoeffs][numCoeffs];
        double[] xData = X_full.getDDRM().getData();

        for (int i = 0; i < numCoeffs; i++) {
            for (int j = i; j < numCoeffs; j++) {
                double sum = 0.0;
                for (int k = 0; k < nObs; k++) {
                    sum += xData[k * numCoeffs + i] * xData[k * numCoeffs + j] * weights[k];
                }
                XtWX_data[i][j] = sum;
                if (i != j) XtWX_data[j][i] = sum;
            }
        }
        return new SimpleMatrix(XtWX_data);
    }

    private LogisticRegressionResult performLogisticRegression(double[][] designMatrix, int[] yResponse, double[] initialBetaArray) {
        int nObs = yResponse.length;
        int numPredictors = (designMatrix != null && nObs > 0 && designMatrix[0] != null) ? designMatrix[0].length : 0;
        int numCoeffs = 1 + numPredictors;
        LogisticRegressionResult result = new LogisticRegressionResult();
        result.stdErrors = new double[numCoeffs];

        SimpleMatrix X_full = new SimpleMatrix(nObs, numCoeffs);
        for (int i = 0; i < nObs; i++) {
            X_full.set(i, 0, 1.0);
            if (numPredictors > 0 && designMatrix[i] != null) {
                for (int j = 0; j < numPredictors; j++) {
                    X_full.set(i, j + 1, designMatrix[i][j]);
                }
            }
        }

        SimpleMatrix beta;
        if (initialBetaArray != null && initialBetaArray.length == numCoeffs) {
            beta = new SimpleMatrix(numCoeffs, 1, true, initialBetaArray);
        } else {
            beta = new SimpleMatrix(numCoeffs, 1);
        }

        double[] probabilities = new double[nObs];
        double[] diagonalWeights = new double[nObs];
        double[] yResponseDouble = new double[nObs];
        for (int i = 0; i < nObs; i++) yResponseDouble[i] = yResponse[i];
        SimpleMatrix yVec = new SimpleMatrix(nObs, 1, true, yResponseDouble);

        for (int iter = 0; iter < MAX_ITER_LOGISTIC; iter++) {
            SimpleMatrix linearPredictor = X_full.mult(beta);
            for (int i = 0; i < nObs; i++) {
                double lp = linearPredictor.get(i, 0);
                if (lp > 35) probabilities[i] = 1.0 - 1e-15;
                else if (lp < -35) probabilities[i] = 1e-15;
                else probabilities[i] = 1.0 / (1.0 + Math.exp(-lp));
            }

            SimpleMatrix pVec = new SimpleMatrix(nObs, 1, true, probabilities);
            SimpleMatrix residuals = yVec.minus(pVec);
            SimpleMatrix gradient = X_full.transpose().mult(residuals);

            for (int i = 0; i < nObs; i++) {
                double pi = probabilities[i];
                diagonalWeights[i] = Math.max(pi * (1.0 - pi), 1e-10);
            }

            SimpleMatrix hessian = computeXtWX_Optimized(X_full, diagonalWeights).scale(-1.0);

            SimpleMatrix hessianInv;
            try {
                hessianInv = hessian.invert();
            } catch (SingularMatrixException e) {
                result.converged = false;
                result.coefficients = beta.getDDRM().getData();
                Arrays.fill(result.stdErrors, Double.NaN);
                return result;
            }

            SimpleMatrix deltaBeta = hessianInv.mult(gradient).scale(-1.0);
            beta = beta.plus(deltaBeta);

            if (deltaBeta.normF() < CONVERGENCE_TOL_LOGISTIC) {
                result.converged = true;
                break;
            }
        }

        result.coefficients = beta.getDDRM().getData();
        if (result.converged) {
            double ll = 0;
            SimpleMatrix finalLP = X_full.mult(beta);
            for (int i = 0; i < nObs; i++) {
                double prob = 1.0 / (1.0 + Math.exp(-finalLP.get(i, 0)));
                probabilities[i] = Math.max(1e-15, Math.min(1.0 - 1e-15, prob));
                if (yResponse[i] == 1) ll += Math.log(probabilities[i]);
                else ll += Math.log(1.0 - probabilities[i]);
            }
            result.logLikelihood = ll;

            try {
                for (int i = 0; i < nObs; i++) {
                    double pi = probabilities[i];
                    diagonalWeights[i] = Math.max(pi * (1.0 - pi), 1e-10);
                }
                SimpleMatrix XtWX = computeXtWX_Optimized(X_full, diagonalWeights);
                SimpleMatrix covMatrix = XtWX.invert();
                for (int i = 0; i < numCoeffs; i++) {
                    double var = covMatrix.get(i, i);
                    result.stdErrors[i] = (var >= 0) ? Math.sqrt(var) : Double.NaN;
                }
            } catch (SingularMatrixException e) {
                Arrays.fill(result.stdErrors, Double.NaN);
            }
        }
        return result;
    }

    // --- Core Estimation Logic (Heavily Optimized) ---

    private ModelFitDetails estimateParametersInternalLogistic(int[] currentY, boolean isBootstrapRun, int innerThreads) {
        List<Double> c_grid = createCGrid();
        if (c_grid.isEmpty()) return new ModelFitDetails();

        ModelFitDetails overallBestFit = new ModelFitDetails();
        int numRegressorsExcludingIntercept = 1 + this.p;

        // --- OPTIMIZATION ---
        // Pre-allocate a template design matrix and fill the constant Z part.
        double[][] designMatrixTemplate = new double[this.N][numRegressorsExcludingIntercept];
        if (this.p > 0 && this.Z_orig != null) {
            for (int i = 0; i < this.N; i++) {
                if (this.Z_orig[i] != null) {
                    System.arraycopy(this.Z_orig[i], 0, designMatrixTemplate[i], 1, this.p);
                }
            }
        }

        // --- OPTIMIZATION ---
        // Pre-allocate the array for counts. It will be reused.
        int[] counts_for_c = new int[this.N];


        if (c_grid.size() < innerThreads * 2) innerThreads = 1;

        if (innerThreads > 1) {
            ExecutorService cExecutor = Executors.newFixedThreadPool(innerThreads);
            List<Future<ModelFitDetails>> cFutures = new ArrayList<>();
            for (final double c_candidate : c_grid) {
                Callable<ModelFitDetails> cTask = () -> {
                    ModelFitDetails localBestFitForC = new ModelFitDetails();
                    double[] lastBeta = null;

                    // --- OPTIMIZATION (inside parallel task) ---
                    // Each task gets its own reusable memory.
                    int[] local_counts_for_c = new int[this.N];
                    double[][] localDesignMatrix = new double[this.N][];
                    for (int i = 0; i < this.N; i++) {
                        localDesignMatrix[i] = designMatrixTemplate[i].clone();
                    }

                    for (int i = 0; i < this.N; i++) {
                        local_counts_for_c[i] = countGreaterEqualSorted(this.sortedX[i], c_candidate);
                    }

                    // Create reduced d_grid for this c_candidate
                    Set<Integer> d_critical_points_set = new HashSet<>();
                    for (int count_val : local_counts_for_c) {
                        if (count_val >= 1 && count_val <= this.m) d_critical_points_set.add(count_val);
                        if (count_val + 1 >= 1 && count_val + 1 <= this.m) d_critical_points_set.add(count_val + 1);
                    }
                    if (this.m > 0) {
                        d_critical_points_set.add(1);
                        d_critical_points_set.add(this.m);
                    }
                    List<Integer> reduced_d_grid = new ArrayList<>(d_critical_points_set);
                    Collections.sort(reduced_d_grid);

                    for (int d_candidate : reduced_d_grid) {
                        int countRegime1 = 0;
                        // --- OPTIMIZATION ---
                        // Only update the first column of the matrix.
                        for (int i = 0; i < this.N; i++) {
                            int D_val = (local_counts_for_c[i] >= d_candidate) ? 1 : 0;
                            localDesignMatrix[i][0] = D_val;
                            if (D_val == 1) countRegime1++;
                        }

                        int countRegime0 = this.N - countRegime1;
                        if (isBootstrapRun) {
                            if (countRegime0 < 1 || countRegime1 < 1) continue;
                        } else {
                            if (countRegime0 < this.N * tauMinProportion || countRegime1 < this.N * tauMinProportion)
                                continue;
                        }

                        LogisticRegressionResult fit = performLogisticRegression(localDesignMatrix, currentY, lastBeta);

                        if (fit != null && fit.converged) {
                            lastBeta = fit.coefficients; // Warm start for next d
                            if (fit.logLikelihood > localBestFitForC.logLikelihood) {
                                // Update best fit for this C
                                localBestFitForC.logLikelihood = fit.logLikelihood;
                                localBestFitForC.c_hat = c_candidate;
                                localBestFitForC.d_hat = d_candidate;
                                localBestFitForC.b_hat = fit.coefficients[0];
                                localBestFitForC.k_hat = fit.coefficients[1];
                                if (this.p > 0) {
                                    localBestFitForC.z_hat = new double[this.p];
                                    System.arraycopy(fit.coefficients, 2, localBestFitForC.z_hat, 0, this.p);
                                } else {
                                    localBestFitForC.z_hat = new double[0];
                                }
                                if (fit.stdErrors != null && fit.stdErrors.length > 1) {
                                    localBestFitForC.k_stdErr = fit.stdErrors[1];
                                    if (!Double.isNaN(localBestFitForC.k_stdErr) && localBestFitForC.k_stdErr > 1e-9) {
                                        localBestFitForC.k_tStat = localBestFitForC.k_hat / localBestFitForC.k_stdErr;
                                    }
                                }
                            }
                        } else {
                            lastBeta = null;
                        }
                    }
                    return localBestFitForC;
                };
                cFutures.add(cExecutor.submit(cTask));
            }
            cExecutor.shutdown();
            try {
                for (Future<ModelFitDetails> future : cFutures) {
                    ModelFitDetails fitFromTask = future.get();
                    if (fitFromTask != null && fitFromTask.logLikelihood > overallBestFit.logLikelihood) {
                        overallBestFit = fitFromTask;
                    }
                }
            } catch (Exception e) {
                System.err.println("Error during parallel c_grid search: " + e.getMessage());
                e.printStackTrace();
            }
        } else { // Sequential logic (also optimized)
            for (final double c_candidate : c_grid) {
                double[] lastBetaForDLoop = null;

                for (int i = 0; i < this.N; i++) {
                    counts_for_c[i] = countGreaterEqualSorted(this.sortedX[i], c_candidate);
                }

                Set<Integer> d_critical_points_set = new HashSet<>();
                for (int count_val : counts_for_c) {
                    if (count_val >= 1 && count_val <= this.m) d_critical_points_set.add(count_val);
                    if (count_val + 1 >= 1 && count_val + 1 <= this.m) d_critical_points_set.add(count_val + 1);
                }
                if (this.m > 0) {
                    d_critical_points_set.add(1);
                    d_critical_points_set.add(this.m);
                }
                List<Integer> reduced_d_grid = new ArrayList<>(d_critical_points_set);
                Collections.sort(reduced_d_grid);

                for (int d_candidate : reduced_d_grid) {
                    int countRegime1 = 0;
                    for (int i = 0; i < this.N; i++) {
                        int D_val = (counts_for_c[i] >= d_candidate) ? 1 : 0;
                        designMatrixTemplate[i][0] = D_val;
                        if (D_val == 1) countRegime1++;
                    }

                    int countRegime0 = this.N - countRegime1;
                    if (isBootstrapRun) {
                        if (countRegime0 < 1 || countRegime1 < 1) continue;
                    } else {
                        if (countRegime0 < this.N * tauMinProportion || countRegime1 < this.N * tauMinProportion)
                            continue;
                    }

                    LogisticRegressionResult fit = performLogisticRegression(designMatrixTemplate, currentY, lastBetaForDLoop);

                    if (fit != null && fit.converged) {
                        lastBetaForDLoop = fit.coefficients;
                        if (fit.logLikelihood > overallBestFit.logLikelihood) {
                            // Update overall best fit
                            overallBestFit.logLikelihood = fit.logLikelihood;
                            overallBestFit.c_hat = c_candidate;
                            overallBestFit.d_hat = d_candidate;
                            // ... (copy other params like b_hat, k_hat, etc.)
                            overallBestFit.b_hat = fit.coefficients[0];
                            overallBestFit.k_hat = fit.coefficients[1];
                            if (this.p > 0) {
                                overallBestFit.z_hat = new double[this.p];
                                System.arraycopy(fit.coefficients, 2, overallBestFit.z_hat, 0, this.p);
                            } else {
                                overallBestFit.z_hat = new double[0];
                            }
                            if (fit.stdErrors != null && fit.stdErrors.length > 1) {
                                overallBestFit.k_stdErr = fit.stdErrors[1];
                                if (!Double.isNaN(overallBestFit.k_stdErr) && overallBestFit.k_stdErr > 1e-9) {
                                    overallBestFit.k_tStat = overallBestFit.k_hat / overallBestFit.k_stdErr;
                                }
                            }
                        }
                    } else {
                        lastBetaForDLoop = null;
                    }
                }
            }
        }
        return overallBestFit;
    }

    private ModelFitDetails estimateH0Logistic(int[] yData) {
        ModelFitDetails h0FitDetails = new ModelFitDetails();
        double[][] designMatrixForH0;
        if (this.p > 0) {
            designMatrixForH0 = this.Z_orig;
        } else {
            designMatrixForH0 = new double[this.N][0];
        }
        LogisticRegressionResult h0LogitRes = performLogisticRegression(designMatrixForH0, yData, null);

        if (h0LogitRes != null && h0LogitRes.converged) {
            h0FitDetails.b_hat = h0LogitRes.coefficients[0];
            if (this.p > 0 && h0LogitRes.coefficients.length > 1) {
                h0FitDetails.z_hat = new double[this.p];
                System.arraycopy(h0LogitRes.coefficients, 1, h0FitDetails.z_hat, 0, this.p);
            }
            h0FitDetails.logLikelihood = h0LogitRes.logLikelihood;
        } else {
            h0FitDetails.b_hat = Double.NaN;
        }
        return h0FitDetails;
    }


    // --- Public API Methods ---

    /**
     * 估计逻辑回归模型的参数并进行假设检验。
     *
     * @param randSeed   随机数种子，用于可复现的结果。
     * @param numThreads 用于执行 bootstrap 的线程数。如果 numThreads > 1，则并行执行；否则，单线程顺序执行。
     * @return 包含模型拟合结果和 p 值的 ThresholdModelResult 对象。
     */
    public ThresholdModelResult estimateParametersAndTestLogistic(long randSeed, int numThreads) {
        // 1. 初始模型拟合 (这部分不变)
        ModelFitDetails initialFit = estimateParametersInternalLogistic(this.y_int_orig, false, 1);

        ThresholdModelResult finalResult = new ThresholdModelResult();
        if (initialFit.logLikelihood == Double.NEGATIVE_INFINITY || Double.isNaN(initialFit.k_hat)) {
            System.err.println("Failed: initial fit for logistic model.");
            return finalResult;
        }
        finalResult.b_hat = initialFit.b_hat;
        finalResult.k_hat = initialFit.k_hat;
        finalResult.z_hat = initialFit.z_hat != null ? initialFit.z_hat.clone() : null;
        finalResult.c_hat = initialFit.c_hat;
        finalResult.d_hat = initialFit.d_hat;
        finalResult.logLikelihood = initialFit.logLikelihood;
        finalResult.k_stdErr = initialFit.k_stdErr;
        finalResult.k_tStat = initialFit.k_tStat;

        // 2. 如果不需要 bootstrap，提前返回 (这部分不变)
        if (numBootstrapReplications <= 0) {
            System.out.println("Skipping bootstrap.");
            return finalResult;
        }

        // 3. 拟合 H0 模型 (这部分不变)
        ModelFitDetails h0Fit = estimateH0Logistic(this.y_int_orig);
        if (Double.isNaN(h0Fit.b_hat)) {
            System.err.println("Failed to estimate H0 model for bootstrap.");
            return finalResult;
        }
        final double final_b0_hat_H0 = h0Fit.b_hat;
        final double[] final_z0_hat_H0 = (h0Fit.z_hat != null) ? h0Fit.z_hat.clone() : new double[0];

        // 4. 执行 Bootstrap (这是核心修改部分)
        List<Double> bootstrap_t_stats;
        int successfulBootstraps = 0;

        RandomDataGenerator masterRng = new RandomDataGenerator();
        masterRng.reSeed(randSeed);

        // ==================== 主要逻辑分叉点 ====================
        if (numThreads > 1) {
            // --- 多线程路径 ---
            //System.out.println("Running bootstrap with " + numThreads + " threads.");
            bootstrap_t_stats = Collections.synchronizedList(new ArrayList<>());
            ExecutorService bootstrapExecutor = Executors.newFixedThreadPool(numThreads);
            List<Future<Double>> futures = new ArrayList<>();

            for (int b = 0; b < numBootstrapReplications; b++) {
                final long seed = masterRng.nextLong(Long.MIN_VALUE, Long.MAX_VALUE);
                Callable<Double> task = () -> performBootstrapReplication(seed, final_b0_hat_H0, final_z0_hat_H0);
                futures.add(bootstrapExecutor.submit(task));
            }
            bootstrapExecutor.shutdown();

            try {
                for (Future<Double> future : futures) {
                    Double t_boot = future.get(); // .get() 会阻塞直到任务完成
                    if (t_boot != null && !Double.isNaN(t_boot) && !Double.isInfinite(t_boot)) {
                        bootstrap_t_stats.add(t_boot);
                        successfulBootstraps++;
                    }
                }
            } catch (InterruptedException | ExecutionException e) {
                // System.err.println("Error during bootstrap execution: " + e.getMessage());
                e.printStackTrace();
                // 即使出现异常，也关闭线程池
                if (!bootstrapExecutor.isTerminated()) {
                    bootstrapExecutor.shutdownNow();
                }
                return finalResult;
            }
        } else {
            // --- 单线程路径 ---
            // System.out.println("Running bootstrap sequentially in a single thread.");
            bootstrap_t_stats = new ArrayList<>();
            for (int b = 0; b < numBootstrapReplications; b++) {
                final long seed = masterRng.nextLong(Long.MIN_VALUE, Long.MAX_VALUE);
                Double t_boot = performBootstrapReplication(seed, final_b0_hat_H0, final_z0_hat_H0);
                if (t_boot != null && !Double.isNaN(t_boot) && !Double.isInfinite(t_boot)) {
                    bootstrap_t_stats.add(t_boot);
                    successfulBootstraps++;
                }
            }
        }
        // =======================================================


        // 5. 计算 P-value (这部分不变)
        if (numBootstrapReplications > 0 && successfulBootstraps < numBootstrapReplications * 0.8) {
            System.err.println("Warning: High bootstrap failure rate (" + successfulBootstraps + "/" + numBootstrapReplications + ")");
        }
        if (Double.isNaN(finalResult.k_tStat) || bootstrap_t_stats.isEmpty()) {
            finalResult.pValueK = Double.NaN;
        } else {
            long countExceeding = bootstrap_t_stats.stream().filter(t_b -> Math.abs(t_b) >= Math.abs(finalResult.k_tStat)).count();
            finalResult.pValueK = (double) (countExceeding + 1.0) / (bootstrap_t_stats.size() + 1.0);
        }
        return finalResult;
    }

    /**
     * 辅助方法：执行单次 bootstrap 抽样和模型拟合。
     * 这个方法将重复的计算逻辑提取出来，供单线程和多线程路径调用。
     *
     * @param seed      用于本次抽样的随机种子
     * @param b0_hat_H0 H0 模型下的截距项
     * @param z0_hat_H0 H0 模型下的协变量系数
     * @return 计算得到的 t-statistic，如果失败则返回 NaN。
     */
    private Double performBootstrapReplication(long seed, double b0_hat_H0, double[] z0_hat_H0) {
        RandomDataGenerator localRandomGen = new RandomDataGenerator();
        localRandomGen.reSeed(seed);
        int[] y_boot = new int[N];
        for (int i = 0; i < N; i++) {
            double linearPredictorH0 = b0_hat_H0;
            if (this.p > 0 && z0_hat_H0.length > 0 && this.Z_orig != null && this.Z_orig[i] != null) {
                for (int j = 0; j < this.p; j++) {
                    linearPredictorH0 += this.Z_orig[i][j] * z0_hat_H0[j];
                }
            }
            double prob_y1 = 1.0 / (1.0 + Math.exp(-linearPredictorH0));
            y_boot[i] = (localRandomGen.nextUniform(0, 1) < prob_y1) ? 1 : 0;
        }
        ModelFitDetails bootFit = estimateParametersInternalLogistic(y_boot, true, 1);
        return bootFit.k_tStat;
    }

    public ThresholdModelResult screenDataFastNoBootstrap() {
        ModelFitDetails initialFit = estimateParametersInternalLogistic(this.y_int_orig, false, 1);
        ThresholdModelResult finalResult = new ThresholdModelResult();

        if (initialFit.logLikelihood == Double.NEGATIVE_INFINITY || Double.isNaN(initialFit.k_hat)) {
            finalResult.pValueK = 1.0;
            return finalResult;
        }

        finalResult.b_hat = initialFit.b_hat;
        finalResult.k_hat = initialFit.k_hat;
        finalResult.z_hat = initialFit.z_hat != null ? initialFit.z_hat.clone() : null;
        finalResult.c_hat = initialFit.c_hat;
        finalResult.d_hat = initialFit.d_hat;
        finalResult.logLikelihood = initialFit.logLikelihood;
        finalResult.k_stdErr = initialFit.k_stdErr;
        finalResult.k_tStat = initialFit.k_tStat;

        if (!Double.isNaN(finalResult.k_tStat) && finalResult.k_stdErr > 1e-12) {
            double waldStat = Math.pow(finalResult.k_tStat, 2);
            finalResult.pValueK = Probability.chiSquareComplemented(1, waldStat);
        } else {
            finalResult.pValueK = 1.0;
        }
        return finalResult;
    }

    public static void main(String[] args) {
        int N_samples = 2000;
        int m_dim = 50;
        int p_dim = 2;
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(12347);
        double[] y_data_double = new double[N_samples];
        double[][] X_data = new double[N_samples][m_dim];
        double[][] Z_data = (p_dim > 0) ? new double[N_samples][p_dim] : null;

        double b_true = -0.5;
        double k_true = 0.5; // Set to non-zero for a true effect
        double c_true = 0.3;
        int d_true = Math.max(1, m_dim / 2);
        double[] z_true = (p_dim > 0) ? new double[]{1.0, -0.5} : null;

        System.out.println("--- Generating Logistic Test Data ---");
        System.out.println("N=" + N_samples + ", m=" + m_dim + ", p=" + p_dim);
        System.out.println("True params: b=" + b_true + ", k=" + k_true + ", c=" + c_true + ", d=" + d_true +
                (p_dim > 0 && z_true != null ? ", z=" + Arrays.toString(z_true) : ""));

        for (int i = 0; i < N_samples; i++) {
            for (int j = 0; j < m_dim; j++) X_data[i][j] = rng.nextGaussian(0, 1);
            if (p_dim > 0 && Z_data != null) for (int j = 0; j < p_dim; j++) Z_data[i][j] = rng.nextUniform(-1, 1);
            int count_X_ge_c = 0;
            for (double x_val : X_data[i]) if (x_val >= c_true) count_X_ge_c++;
            int I_val = (count_X_ge_c >= d_true) ? 1 : 0;
            double W_i = b_true + k_true * I_val;
            if (p_dim > 0 && Z_data != null && Z_data[i] != null && z_true != null) {
                for (int j = 0; j < p_dim; j++) W_i += Z_data[i][j] * z_true[j];
            }
            double prob_y1 = 1.0 / (1.0 + Math.exp(-W_i));
            y_data_double[i] = (rng.nextUniform(0, 1) < prob_y1) ? 1.0 : 0.0;
        }
        System.out.println(Summary.mean(y_data_double));
        // Use the new, optimized class
        Logistic2ThresholdEstimator2 estimator = new Logistic2ThresholdEstimator2(y_data_double, X_data, Z_data);
        estimator.setTauMinProportion(0.05);
        estimator.setNumQuantilesForC(30);
        estimator.setNumBootstrapReplications(999);

        System.out.println("\n--- Starting Logistic Threshold Estimation (Optimized EJML Version) ---");
        System.out.println("Settings: tau=" + estimator.tauMinProportion +
                ", numCQuantiles=" + estimator.numQuantilesForC +
                ", numBootstrap=" + estimator.numBootstrapReplications);

        long startTime = System.currentTimeMillis();
        // You can run either the fast screening or the full bootstrap test
        ThresholdModelResult result0 = estimator.screenDataFastNoBootstrap();
        ThresholdModelResult result = estimator.estimateParametersAndTestLogistic(1000, 10);
        long endTime = System.currentTimeMillis();

        System.out.println("Logistic Estimation finished in " + (endTime - startTime) + " ms.");
        System.out.println("\n--- Logistic Estimation Results ---");
        System.out.println(result);
        System.out.println("True params for comparison: b=" + String.format("%.4f", b_true) +
                ", k=" + String.format("%.4f", k_true) +
                ", c=" + String.format("%.4f", c_true) +
                ", d=" + d_true +
                (p_dim > 0 && z_true != null ? ", z=" + Arrays.stream(z_true).mapToObj(val -> String.format("%.4f", val)).collect(Collectors.joining(", ", "[", "]")) : ""));
    }
}