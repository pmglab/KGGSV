package edu.sysu.pmglab.stat;

// MODIFICATION: Add import for NormalDistribution

import cern.jet.stat.Probability;
import edu.sysu.pmglab.container.list.DList;
import org.apache.commons.math3.random.RandomDataGenerator;
import org.ejml.data.SingularMatrixException;
import org.ejml.dense.row.CommonOps_DDRM;
import org.ejml.simple.SimpleMatrix;

import java.util.*;
import java.util.concurrent.*;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

/**
 * Logistic2ThresholdEstimator1 - An optimized version of the estimator.
 *
 * <p>Key Performance Optimizations Implemented:
 * <ol>
 *   <li><b>Matrix Reuse via CommonOps_DDRM:</b> The core `performLogisticRegression` method
 *       has been rewritten to pre-allocate `SimpleMatrix` objects and then use the high-performance
 *       procedural API from `CommonOps_DDRM`. This operates directly on the underlying data arrays
 *       (`DMatrixRMaj`), avoiding new matrix object creation within the iterative loop and
 *       drastically reducing garbage collection overhead. This is the primary optimization.</li>
 *   <li><b>Thread-Local Caching:</b> In `runGridSearchForMaxWaldStat`, large, reusable arrays
 *       like the design matrix and count arrays are cached per-thread using `ThreadLocal`.
 *       This prevents redundant memory allocation in parallel execution paths.</li>
 *   <li><b>Task Chunking:</b> The grid search for the `c` parameter is now chunked. Instead of
 *       submitting one task per `c` value, larger chunks of `c` values are submitted as
 *       single tasks, reducing thread scheduling overhead.</li>
 * </ol>
 * These changes ensure the same logical results as the original version but with significantly
 * improved performance.
 */
public class Logistic2ThresholdEstimator1 {
    // --- Inner classes ---
    public static class ThresholdModelResult {
        public double b_hat = Double.NaN;
        public double k_hat = Double.NaN;
        public double[] z_hat;
        public double c_hat = Double.NaN;
        public int d_hat = -1;
        public double logLikelihood = Double.NEGATIVE_INFINITY;
        public double k_stdErr = Double.NaN;
        public double k_waldStat = Double.NaN;
        // MODIFICATION: Add fields for Z-value and original p-value for the k coefficient
        public double k_zValue = Double.NaN;
        public double k_pValue = Double.NaN;
        public double pValuePermutation = Double.NaN;
        public int permutationsPerformed = 0;

        @Override
        public String toString() {
            String z_hat_str = "N/A";
            if (z_hat != null && z_hat.length > 0) {
                z_hat_str = Arrays.stream(z_hat)
                        .mapToObj(val -> String.format("%.4f", val))
                        .collect(Collectors.joining(", "));
            }
            // MODIFICATION: Update toString() to include new fields
            return "ThresholdModelResult{" +
                    "\nb_hat=" + String.format("%.4f", b_hat) +
                    ", \nk_hat=" + String.format("%.4f", k_hat) +
                    ", \nz_hat=[" + z_hat_str + "]" +
                    ", \nc_hat=" + String.format("%.4f", c_hat) +
                    ", \nd_hat=" + d_hat +
                    ", \nlogLikelihood=" + String.format("%.4f", logLikelihood) +
                    ", \nk_stdErr=" + String.format("%.4f", k_stdErr) +
                    ", \nk_waldStat=" + String.format("%.4f", k_waldStat) +
                    ", \nk_zValue=" + String.format("%.4f", k_zValue) +
                    ", \nk_pValue=" + (Double.isNaN(k_pValue) ? "NaN" : String.format("%.5g", k_pValue)) +
                    ", \npValuePermutation=" + (Double.isNaN(pValuePermutation) ? "NaN" : String.format("%.5g", pValuePermutation)) +
                    ", \npermutationsPerformed=" + permutationsPerformed +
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
        public double k_waldStat = Double.NaN;
    }

    private static class LogisticRegressionResult {
        double[] coefficients;
        double[] stdErrors;
        double logLikelihood = Double.NEGATIVE_INFINITY;
        boolean converged = false;
    }

    private static class GridSearchResult {
        double maxWaldStat = Double.NaN;
        ModelFitDetails bestModelDetails = new ModelFitDetails();
    }

    // --- Class Fields ---
    private final int[] y_int_orig;
    private final double[][] X_orig;
    private final double[][] sortedX;
    private final double[][] Z_orig;
    private final int N;
    private final int m;
    private final int p;

    // REVIEW: Define constants for coefficient indices to improve readability
    private static final int COEFF_INDEX_INTERCEPT = 0;
    private static final int COEFF_INDEX_K = 1;
    private static final int COEFF_INDEX_Z_START = 2;


    // --- Optimization-related fields ---
    private transient final ThreadLocal<double[][]> threadLocalDesignMatrix;
    private transient final ThreadLocal<int[]> threadLocalCounts;

    // --- Configurable Parameters ---
    private double tauMinProportion = 0.10;
    private int numQuantilesForC = 50;
    private int MAX_ITER_LOGISTIC = 25; // REVIEW: Could be made configurable
    private double CONVERGENCE_TOL_LOGISTIC = 1e-6; // REVIEW: Could be made configurable
    private int maxPermutations = 10000;
    private int minPermutations = 200;
    private int stopAfterNHits = 10;

    // --- Constructor ---
    public Logistic2ThresholdEstimator1(double[] y, double[][] X_param, double[][] Z_param) {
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

        // OPTIMIZATION: Initialize ThreadLocal caches for reusable arrays.
        int numRegressorsExcludingIntercept = 1 + this.p;
        this.threadLocalDesignMatrix = ThreadLocal.withInitial(() -> new double[N][numRegressorsExcludingIntercept]);
        this.threadLocalCounts = ThreadLocal.withInitial(() -> new int[N]);
    }

    // --- Setters ---
    public void setTauMinProportion(double tau) {
        this.tauMinProportion = tau;
    }

    public void setNumQuantilesForC(int numQuantiles) {
        this.numQuantilesForC = Math.max(10, numQuantiles);
    }

    public void setMaxPermutations(int num) {
        this.maxPermutations = num;
    }

    public void setMinPermutations(int num) {
        this.minPermutations = num;
    }

    public void setStopAfterNHits(int num) {
        this.stopAfterNHits = num;
    }

    // REVIEW: Optional setters for logistic regression parameters
    public void setMaxIterLogistic(int maxIter) {
        this.MAX_ITER_LOGISTIC = maxIter;
    }

    public void setConvergenceTolLogistic(double tol) {
        this.CONVERGENCE_TOL_LOGISTIC = tol;
    }

    // --- Helper methods (unchanged) ---
    private int countGreaterEqualSorted(double[] sorted_x_row, double c_val) {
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
        if (N == 0 || m == 0) return Collections.emptyList();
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
        List<Double> c_grid = DList.init();
        for (int k = 0; k < numQuantilesForC; k++) {
            double fraction = (double) k / (numQuantilesForC - 1.0);
            int index = (int) Math.round(fraction * (sortedUniqueXValues.size() - 1.0));
            c_grid.add(sortedUniqueXValues.get(index));
        }
        return c_grid.stream().distinct().sorted().collect(Collectors.toList());
    }

    // --- OPTIMIZED CORE METHODS ---

    /**
     * CORRECTED & OPTIMIZED: This method is a helper for performLogisticRegression. It now correctly
     * operates on the raw 1D data array of the output matrix.
     */
    private void computeXtWX_Optimized(SimpleMatrix X_full, double[] weights, SimpleMatrix XtWX_out) {
        int nObs = X_full.numRows();
        int numCoeffs = X_full.numCols();
        double[] XtWX_data = XtWX_out.getDDRM().getData();
        double[] xData = X_full.getDDRM().getData();

        for (int i = 0; i < numCoeffs; i++) {
            for (int j = i; j < numCoeffs; j++) {
                double sum = 0.0;
                for (int k = 0; k < nObs; k++) {
                    sum += xData[k * numCoeffs + i] * xData[k * numCoeffs + j] * weights[k];
                }
                XtWX_data[i * numCoeffs + j] = sum;
                if (i != j) XtWX_data[j * numCoeffs + i] = sum;
            }
        }
    }


    /**
     * CORRECTED & OPTIMIZED: The logistic regression core. It now correctly uses CommonOps_DDRM
     * for high-performance, in-place matrix operations, avoiding GC overhead.
     */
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

        double[] yResponseDouble = new double[nObs];
        for (int i = 0; i < nObs; i++) yResponseDouble[i] = yResponse[i];
        SimpleMatrix yVec = new SimpleMatrix(nObs, 1, true, yResponseDouble);

        SimpleMatrix linearPredictor = new SimpleMatrix(nObs, 1);
        SimpleMatrix pVec = new SimpleMatrix(nObs, 1);
        SimpleMatrix residuals = new SimpleMatrix(nObs, 1);
        SimpleMatrix gradient = new SimpleMatrix(numCoeffs, 1);
        SimpleMatrix hessian = new SimpleMatrix(numCoeffs, numCoeffs);
        SimpleMatrix deltaBeta = new SimpleMatrix(numCoeffs, 1);
        double[] probabilities = new double[nObs];
        double[] diagonalWeights = new double[nObs];

        for (int iter = 0; iter < MAX_ITER_LOGISTIC; iter++) {
            CommonOps_DDRM.mult(X_full.getDDRM(), beta.getDDRM(), linearPredictor.getDDRM());

            for (int i = 0; i < nObs; i++) {
                double lp = linearPredictor.get(i, 0);
                if (lp > 35) probabilities[i] = 1.0 - 1e-15;
                else if (lp < -35) probabilities[i] = 1e-15;
                else probabilities[i] = 1.0 / (1.0 + Math.exp(-lp));
            }

            pVec.getDDRM().setData(probabilities);
            CommonOps_DDRM.subtract(yVec.getDDRM(), pVec.getDDRM(), residuals.getDDRM());
            CommonOps_DDRM.multTransA(X_full.getDDRM(), residuals.getDDRM(), gradient.getDDRM());

            for (int i = 0; i < nObs; i++) {
                double pi = probabilities[i];
                diagonalWeights[i] = Math.max(pi * (1.0 - pi), 1e-10);
            }

            computeXtWX_Optimized(X_full, diagonalWeights, hessian);
            CommonOps_DDRM.scale(-1.0, hessian.getDDRM());

            SimpleMatrix hessianInv;
            try {
                hessianInv = hessian.invert();
            } catch (SingularMatrixException e) {
                result.converged = false;
                result.coefficients = beta.getDDRM().getData();
                Arrays.fill(result.stdErrors, Double.NaN);
                return result;
            }
            CommonOps_DDRM.mult(hessianInv.getDDRM(), gradient.getDDRM(), deltaBeta.getDDRM());
            CommonOps_DDRM.scale(-1.0, deltaBeta.getDDRM());

            CommonOps_DDRM.add(beta.getDDRM(), deltaBeta.getDDRM(), beta.getDDRM());

            if (deltaBeta.normF() < CONVERGENCE_TOL_LOGISTIC) {
                result.converged = true;
                break;
            }
        }

        result.coefficients = beta.getDDRM().getData();
        if (result.converged) {
            double ll = 0;
            CommonOps_DDRM.mult(X_full.getDDRM(), beta.getDDRM(), linearPredictor.getDDRM());
            for (int i = 0; i < nObs; i++) {
                double prob = 1.0 / (1.0 + Math.exp(-linearPredictor.get(i, 0)));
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
                computeXtWX_Optimized(X_full, diagonalWeights, hessian);
                SimpleMatrix covMatrix = hessian.invert();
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

    /**
     * OPTIMIZED: Grid search method using task chunking and thread-local caches.
     */
    private GridSearchResult runGridSearchForMaxWaldStat(int[] currentY, int innerThreads) {
        List<Double> c_grid = createCGrid();
        if (c_grid.isEmpty()) return new GridSearchResult();

        GridSearchResult overallBestResult = new GridSearchResult();
        int numRegressorsExcludingIntercept = 1 + this.p;
        double[][] designMatrixTemplate = new double[this.N][numRegressorsExcludingIntercept];
        if (this.p > 0 && this.Z_orig != null) {
            for (int i = 0; i < this.N; i++) {
                if (this.Z_orig[i] != null) System.arraycopy(this.Z_orig[i], 0, designMatrixTemplate[i], 1, this.p);
            }
        }

        if (c_grid.size() < innerThreads * 2) innerThreads = 1;

        if (innerThreads > 1) {
            ExecutorService cExecutor = Executors.newFixedThreadPool(innerThreads);
            try {
                List<Future<GridSearchResult>> cFutures = DList.init();
                int chunkSize = (int) Math.ceil((double) c_grid.size() / innerThreads);
                for (int i = 0; i < c_grid.size(); i += chunkSize) {
                    final List<Double> c_chunk = c_grid.subList(i, Math.min(i + chunkSize, c_grid.size()));

                    Callable<GridSearchResult> cTask = () -> {
                        GridSearchResult localBestResult = new GridSearchResult();
                        int[] local_counts_for_c = threadLocalCounts.get();
                        double[][] localDesignMatrix = threadLocalDesignMatrix.get();

                        for (double c_candidate : c_chunk) {
                            double[] lastBeta = null;
                            for (int k = 0; k < this.N; k++) {
                                System.arraycopy(designMatrixTemplate[k], 0, localDesignMatrix[k], 0, numRegressorsExcludingIntercept);
                                local_counts_for_c[k] = countGreaterEqualSorted(this.sortedX[k], c_candidate);
                            }

                            Set<Integer> d_critical_points_set = new HashSet<>();
                            for (int count_val : local_counts_for_c) {
                                if (count_val >= 1 && count_val <= this.m) d_critical_points_set.add(count_val);
                                if (count_val + 1 >= 1 && count_val + 1 <= this.m)
                                    d_critical_points_set.add(count_val + 1);
                            }
                            if (this.m > 0) {
                                d_critical_points_set.add(1);
                                d_critical_points_set.add(this.m);
                            }
                            List<Integer> reduced_d_grid = new ArrayList<>(d_critical_points_set);
                            Collections.sort(reduced_d_grid);

                            for (int d_candidate : reduced_d_grid) {
                                int countRegime1 = 0;
                                for (int k = 0; k < this.N; k++) {
                                    int D_val = (local_counts_for_c[k] >= d_candidate) ? 1 : 0;
                                    localDesignMatrix[k][0] = D_val;
                                    if (D_val == 1) countRegime1++;
                                }
                                int countRegime0 = this.N - countRegime1;
                                if (countRegime0 < this.N * tauMinProportion || countRegime1 < this.N * tauMinProportion)
                                    continue;

                                LogisticRegressionResult fit = performLogisticRegression(localDesignMatrix, currentY, lastBeta);
                                if (fit.converged) {
                                    lastBeta = fit.coefficients;
                                    double currentWaldStat = Double.NaN;
                                    // REVIEW: Use constant for index
                                    if (fit.stdErrors.length > COEFF_INDEX_K && !Double.isNaN(fit.stdErrors[COEFF_INDEX_K]) && fit.stdErrors[COEFF_INDEX_K] > 1e-9) {
                                        double tStat = fit.coefficients[COEFF_INDEX_K] / fit.stdErrors[COEFF_INDEX_K];
                                        currentWaldStat = tStat * tStat;
                                    }

                                    if (!Double.isNaN(currentWaldStat) && (Double.isNaN(localBestResult.maxWaldStat) || currentWaldStat > localBestResult.maxWaldStat)) {
                                        localBestResult.maxWaldStat = currentWaldStat;
                                        localBestResult.bestModelDetails.logLikelihood = fit.logLikelihood;
                                        localBestResult.bestModelDetails.c_hat = c_candidate;
                                        localBestResult.bestModelDetails.d_hat = d_candidate;
                                        // REVIEW: Use constants for indices
                                        localBestResult.bestModelDetails.b_hat = fit.coefficients[COEFF_INDEX_INTERCEPT];
                                        localBestResult.bestModelDetails.k_hat = fit.coefficients[COEFF_INDEX_K];
                                        localBestResult.bestModelDetails.k_stdErr = fit.stdErrors[COEFF_INDEX_K];
                                        localBestResult.bestModelDetails.k_waldStat = currentWaldStat;
                                        if (this.p > 0) {
                                            localBestResult.bestModelDetails.z_hat = new double[this.p];
                                            System.arraycopy(fit.coefficients, COEFF_INDEX_Z_START, localBestResult.bestModelDetails.z_hat, 0, this.p);
                                        } else {
                                            localBestResult.bestModelDetails.z_hat = new double[0];
                                        }
                                    }
                                } else {
                                    lastBeta = null;
                                }
                            }
                        }
                        return localBestResult;
                    };
                    cFutures.add(cExecutor.submit(cTask));
                }
                for (Future<GridSearchResult> future : cFutures) {
                    GridSearchResult fitFromTask = future.get();
                    if (fitFromTask != null && !Double.isNaN(fitFromTask.maxWaldStat) &&
                            (Double.isNaN(overallBestResult.maxWaldStat) || fitFromTask.maxWaldStat > overallBestResult.maxWaldStat)) {
                        overallBestResult = fitFromTask;
                    }
                }
            } catch (InterruptedException | ExecutionException e) {
                if (e instanceof InterruptedException) Thread.currentThread().interrupt();
                    // REVIEW: More robust error handling could be implemented here
                else System.err.println("Error in sub-task during grid search: " + e.getCause());
                return new GridSearchResult(); // Return empty result on error
            } finally {
                cExecutor.shutdownNow();
            }
        } else { // Sequential logic
            int[] counts_for_c = new int[this.N];
            for (final double c_candidate : c_grid) {
                double[] lastBetaForDLoop = null;
                for (int i = 0; i < this.N; i++)
                    counts_for_c[i] = countGreaterEqualSorted(this.sortedX[i], c_candidate);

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
                    if (countRegime0 < this.N * tauMinProportion || countRegime1 < this.N * tauMinProportion) continue;

                    LogisticRegressionResult fit = performLogisticRegression(designMatrixTemplate, currentY, lastBetaForDLoop);
                    if (fit != null && fit.converged) {
                        lastBetaForDLoop = fit.coefficients;
                        double currentWaldStat = Double.NaN;
                        if (fit.stdErrors != null && fit.stdErrors.length > COEFF_INDEX_K && !Double.isNaN(fit.stdErrors[COEFF_INDEX_K]) && fit.stdErrors[COEFF_INDEX_K] > 1e-9) {
                            double tStat = fit.coefficients[COEFF_INDEX_K] / fit.stdErrors[COEFF_INDEX_K];
                            currentWaldStat = tStat * tStat;
                        }
                        if (!Double.isNaN(currentWaldStat) && (Double.isNaN(overallBestResult.maxWaldStat) || currentWaldStat > overallBestResult.maxWaldStat)) {
                            overallBestResult.maxWaldStat = currentWaldStat;
                            overallBestResult.bestModelDetails.logLikelihood = fit.logLikelihood;
                            overallBestResult.bestModelDetails.c_hat = c_candidate;
                            overallBestResult.bestModelDetails.d_hat = d_candidate;
                            overallBestResult.bestModelDetails.b_hat = fit.coefficients[COEFF_INDEX_INTERCEPT];
                            overallBestResult.bestModelDetails.k_hat = fit.coefficients[COEFF_INDEX_K];
                            overallBestResult.bestModelDetails.k_stdErr = fit.stdErrors[COEFF_INDEX_K];
                            overallBestResult.bestModelDetails.k_waldStat = currentWaldStat;
                            if (this.p > 0) {
                                overallBestResult.bestModelDetails.z_hat = new double[this.p];
                                System.arraycopy(fit.coefficients, COEFF_INDEX_Z_START, overallBestResult.bestModelDetails.z_hat, 0, this.p);
                            } else {
                                overallBestResult.bestModelDetails.z_hat = new double[0];
                            }
                        }
                    } else {
                        lastBetaForDLoop = null;
                    }
                }
            }
        }
        return overallBestResult;
    }


    /**
     * The main fit method.
     */
    public ThresholdModelResult fit(long randSeed, int threadNum) {
        GridSearchResult observedResult = runGridSearchForMaxWaldStat(this.y_int_orig, threadNum);
        ThresholdModelResult finalResult = new ThresholdModelResult();

        if (Double.isNaN(observedResult.maxWaldStat)) {
            finalResult.pValuePermutation = 1.0;
            // MODIFICATION: also set pValue to 1.0 for consistency
            finalResult.k_pValue = 1.0;
            return finalResult;
        }

        ModelFitDetails bestObservedModel = observedResult.bestModelDetails;
        finalResult.b_hat = bestObservedModel.b_hat;
        finalResult.k_hat = bestObservedModel.k_hat;
        finalResult.z_hat = (bestObservedModel.z_hat != null) ? bestObservedModel.z_hat.clone() : new double[0];
        finalResult.c_hat = bestObservedModel.c_hat;
        finalResult.d_hat = bestObservedModel.d_hat;
        finalResult.logLikelihood = bestObservedModel.logLikelihood;
        finalResult.k_stdErr = bestObservedModel.k_stdErr;
        finalResult.k_waldStat = bestObservedModel.k_waldStat;

        // --- MODIFICATION START: Calculate Z-value and P-value for k ---
        if (!Double.isNaN(finalResult.k_hat) && !Double.isNaN(finalResult.k_stdErr) && finalResult.k_stdErr > 1e-9) {
            finalResult.k_zValue = finalResult.k_hat / finalResult.k_stdErr;
            // Use standard normal distribution for two-tailed p-value
            finalResult.k_pValue = 2 * Probability.normal(-Math.abs(finalResult.k_zValue));
        } else {
            // Ensure p-value is NaN if z-value cannot be computed
            finalResult.k_pValue = Double.NaN;
        }
        // --- MODIFICATION END ---


        final double observedMaxWaldStat = observedResult.maxWaldStat;
        if (maxPermutations <= 0) {
            return finalResult;
        }

        AtomicInteger hits = new AtomicInteger(0);
        int permutationsRun = 0;
        Random masterRng = new Random(randSeed);
        List<Integer> baseIndices = IntStream.range(0, N).boxed().collect(Collectors.toList());

        if (threadNum > 1) {
            ExecutorService permExecutor = Executors.newFixedThreadPool(threadNum);
            List<Future<Double>> futures = new ArrayList<>(maxPermutations);

            for (int b = 0; b < maxPermutations; b++) {
                final long pSeed = masterRng.nextLong();
                Callable<Double> task = () -> {
                    List<Integer> permutedIndices = new ArrayList<>(baseIndices);
                    Collections.shuffle(permutedIndices, new Random(pSeed));
                    int[] y_perm = new int[N];
                    for (int i = 0; i < N; i++) y_perm[i] = y_int_orig[permutedIndices.get(i)];
                    GridSearchResult permutedGridResult = runGridSearchForMaxWaldStat(y_perm, 1);
                    return permutedGridResult.maxWaldStat;
                };
                futures.add(permExecutor.submit(task));
            }

            try {
                // Correctly process futures until exit condition is met
                for (int i = 0; i < futures.size(); i++) {
                    Future<Double> future = futures.get(i);
                    Double permutedMaxWaldStat = future.get();
                    permutationsRun++;
                    if (permutedMaxWaldStat != null && !Double.isNaN(permutedMaxWaldStat) && permutedMaxWaldStat >= observedMaxWaldStat) {
                        hits.incrementAndGet();
                    }
                    if (permutationsRun >= minPermutations && hits.get() >= stopAfterNHits) {
                        // Cancel remaining futures
                        for (int j = i + 1; j < futures.size(); j++) {
                            futures.get(j).cancel(true);
                        }
                        permExecutor.shutdownNow(); // Interrupt running tasks
                        break;
                    }
                }
            } catch (InterruptedException | CancellationException e) {
                // Expected when shutting down early
                Thread.currentThread().interrupt();
            } catch (ExecutionException e) {
                System.err.println("Error during permutation: " + e.getCause());
                // Rethrow as a runtime exception to signal failure
                throw new RuntimeException("A permutation task failed.", e.getCause());
            } finally {
                if (!permExecutor.isTerminated()) permExecutor.shutdownNow();
            }
        } else { // Sequential permutation loop
            Random permRng = new Random();
            for (int b = 0; b < maxPermutations; b++) {
                permRng.setSeed(masterRng.nextLong());
                List<Integer> permutedIndices = new ArrayList<>(baseIndices);
                Collections.shuffle(permutedIndices, permRng);
                int[] y_perm = new int[N];
                for (int i = 0; i < N; i++) y_perm[i] = y_int_orig[permutedIndices.get(i)];

                GridSearchResult permutedGridResult = runGridSearchForMaxWaldStat(y_perm, 1);
                Double permutedMaxWaldStat = permutedGridResult.maxWaldStat;
                permutationsRun++;

                if (permutedMaxWaldStat != null && !Double.isNaN(permutedMaxWaldStat) && permutedMaxWaldStat >= observedMaxWaldStat) {
                    hits.incrementAndGet();
                }
                if (permutationsRun >= minPermutations && hits.get() >= stopAfterNHits) {
                    break;
                }
            }
        }

        finalResult.permutationsPerformed = permutationsRun;
        finalResult.pValuePermutation = (hits.get() + 1.0) / (permutationsRun + 1.0);
        return finalResult;
    }


    public static void main(String[] args) {
        int N_samples = 4000;
        int m_dim = 50;
        int p_dim = 2;
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(12345);

        // Scenario 1: Null hypothesis (k_true = 0)
        double b_true = -0.5;
        double k_true = 0.0;
        double c_true = 0.8;
        int d_true = 10;
        double[] z_true = (p_dim > 0) ? new double[]{0.8, -0.6} : null;

        System.out.println("--- Generating Test Data (H0: k=0) ---");
        runTest("H0 Test (k=0)", N_samples, m_dim, p_dim, b_true, k_true, c_true, d_true, z_true);

        // Scenario 2: Alternative hypothesis (k_true != 0)
        k_true = 0.5;
        System.out.println("\n--- Generating Test Data (H1: k=0.5) ---");
        runTest("H1 Test (k=0.5)", N_samples, m_dim, p_dim, b_true, k_true, c_true, d_true, z_true);
    }

    private static void runTest(String testName, int N_samples, int m_dim, int p_dim, double b_true, double k_true, double c_true, int d_true, double[] z_true) {
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(12345);

        double[] y_data_double = new double[N_samples];
        double[][] X_data = new double[N_samples][m_dim];
        double[][] Z_data = (p_dim > 0) ? new double[N_samples][p_dim] : null;

        System.out.println("Test: " + testName);
        System.out.println("N=" + N_samples + ", m=" + m_dim + ", p=" + p_dim);
        System.out.println("True params: b=" + b_true + ", k=" + k_true + ", c=" + c_true + ", d=" + d_true +
                (p_dim > 0 && z_true != null ? ", z=" + Arrays.toString(z_true) : ""));

        long caseCount = 0;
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
            if (y_data_double[i] == 1.0) caseCount++;
        }
        System.out.println("Cases: " + caseCount + ", Controls: " + (N_samples - caseCount));

        Logistic2ThresholdEstimator1 estimator = new Logistic2ThresholdEstimator1(y_data_double, X_data, Z_data);
        estimator.setTauMinProportion(0.05);
        estimator.setNumQuantilesForC(30);
        estimator.setMinPermutations(200);
        estimator.setMaxPermutations(10000);
        estimator.setStopAfterNHits(20);

        System.out.println("\n--- Starting Analysis ---");
        int nThreads = Runtime.getRuntime().availableProcessors();
        System.out.println("Settings: tau=" + estimator.tauMinProportion +
                ", numCQuantiles=" + estimator.numQuantilesForC +
                ", minPerms=" + estimator.minPermutations +
                ", maxPerms=" + estimator.maxPermutations +
                ", stopAfterHits=" + estimator.stopAfterNHits +
                ", threads=" + nThreads);

        long startTime = System.currentTimeMillis();
        ThresholdModelResult result = estimator.fit(1000, nThreads);
        long endTime = System.currentTimeMillis();

        System.out.println("Analysis finished in " + (endTime - startTime) + " ms.");
        System.out.println("\n--- Final Results for " + testName + " ---");
        System.out.println(result);
    }
}