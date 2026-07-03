package edu.sysu.pmglab.stat;

import cern.jet.stat.Probability;
import edu.sysu.pmglab.container.list.DList;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.random.RandomDataGenerator;

import java.util.*;
import java.util.concurrent.Callable;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.stream.Collectors;


public class Logistic2ThresholdEstimator {

    // --- ThresholdModelResult Class ---
    public static class ThresholdModelResult {
        public double b_hat = Double.NaN;
        public double k_hat = Double.NaN;
        public double[] z_hat;
        public double c_hat = Double.NaN;
        public int d_hat = -1;
        public double logLikelihood = Double.NEGATIVE_INFINITY; // Changed from ssr
        public double k_stdErr = Double.NaN;
        public double k_tStat = Double.NaN;
        public double pValueK = Double.NaN;
        public int bootstrapNum = 0;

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
                    ", \nlogLikelihood=" + String.format("%.4f", logLikelihood) + // Updated name
                    ", \nk_stdErr=" + String.format("%.4f", k_stdErr) +
                    ", \nk_tStat=" + String.format("%.4f", k_tStat) +
                    ", \npValueK (Bootstrap[" + bootstrapNum + "])=" + (Double.isNaN(pValueK) ? "NaN" : String.format("%.4f", pValueK)) +
                    "\n}";
        }
    }

    // --- ModelFitDetails Class ---
    private static class ModelFitDetails {
        public double b_hat = Double.NaN;
        public double k_hat = Double.NaN;
        public double[] z_hat;
        public double c_hat = Double.NaN;
        public int d_hat = -1;
        public double logLikelihood = Double.NEGATIVE_INFINITY; // Changed from ssr
        public double k_stdErr = Double.NaN;
        public double k_tStat = Double.NaN;

        public ModelFitDetails() {
        }
    }

    // --- LogisticRegressionResult Class --- (Helper for performLogisticRegression)
    private static class LogisticRegressionResult {
        double[] coefficients; // [intercept, k_coeff, z_coeffs...] (or just [intercept, z_coeffs] for H0)
        double[] stdErrors;
        double logLikelihood = Double.NEGATIVE_INFINITY;
        boolean converged = false;
    }

    private final double[] y_orig; // Original y (0/1 values, stored as double for flexibility if constructor takes double)
    private final int[] y_int_orig; // Original y as int array (0/1)
    private final double[][] X_orig;
    private final double[][] sortedX;
    private final double[][] Z_orig;
    private final int N;
    private final int m;
    private final int p;

    private double tauMinProportion = 0.10;
    private int numBootstrapReplications = 199; // Default, can be set
    private int numQuantilesForC = 50;    // Default, can be set
    private final int MAX_ITER_LOGISTIC = 100; // Max iterations for Newton-Raphson
    private final double CONVERGENCE_TOL_LOGISTIC = 1e-6; // Convergence tolerance

    public Logistic2ThresholdEstimator(double[] y, double[][] X_param, double[][] Z_param) {
        this.y_orig = y.clone();
        this.y_int_orig = Arrays.stream(this.y_orig).mapToInt(val -> (int) Math.round(val)).toArray();

        this.X_orig = new double[X_param.length][];
        this.sortedX = new double[X_param.length][];
        for (int i = 0; i < X_param.length; i++) {
            if (X_param[i] != null) {
                this.X_orig[i] = X_param[i].clone();
                this.sortedX[i] = X_param[i].clone();
                Arrays.sort(this.sortedX[i]);
            }
        }

        this.N = y.length;
        if (X_param.length != N) throw new IllegalArgumentException("X length mismatch with Y");
        this.m = (N > 0 && X_param[0] != null) ? X_param[0].length : 0;
        if (this.m == 0 && N > 0)
            throw new IllegalArgumentException("X cannot be empty or have zero dimension if N > 0");

        if (Z_param != null) {
            if (Z_param.length != N) throw new IllegalArgumentException("Z length mismatch with Y");
            this.Z_orig = new double[Z_param.length][];
            for (int i = 0; i < Z_param.length; i++) {
                if (Z_param[i] != null) this.Z_orig[i] = Z_param[i].clone();
            }
            this.p = (N > 0 && Z_param[0] != null) ? Z_param[0].length : 0;
        } else {
            this.Z_orig = null;
            this.p = 0;
        }
    }

    public void setTauMinProportion(double tau) {
        this.tauMinProportion = tau;
    }

    public void setNumBootstrapReplications(int num) {
        this.numBootstrapReplications = num;
    }

    public void setNumQuantilesForC(int numQuantiles) {
        this.numQuantilesForC = Math.max(10, numQuantiles);
    }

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
        List<Double> c_grid = DList.init();
        if (sortedUniqueXValues.size() <= numQuantilesForC) return sortedUniqueXValues;
        else {
            if (numQuantilesForC == 1) c_grid.add(sortedUniqueXValues.get(sortedUniqueXValues.size() / 2));
            else {
                for (int k = 0; k < numQuantilesForC; k++) {
                    double fraction = (double) k / (numQuantilesForC - 1.0);
                    int index = (int) Math.round(fraction * (sortedUniqueXValues.size() - 1.0));
                    index = Math.max(0, Math.min(index, sortedUniqueXValues.size() - 1));
                    c_grid.add(sortedUniqueXValues.get(index));
                }
            }
            Set<Double> tempSet = new HashSet<>(c_grid);
            c_grid = new ArrayList<>(tempSet);
            Collections.sort(c_grid);
            return c_grid;
        }
    }

    /**
     * Performs logistic regression using Newton-Raphson.
     *
     * @param designMatrix N x K matrix (K = num predictors, e.g., D_cd + Zs, or just Zs for H0)
     *                     This matrix should NOT include an intercept column. Intercept is added internally.
     * @param yResponse    N x 1 binary response (0 or 1)
     * @return LogisticRegressionResult containing coefficients, stdErrors, logLikelihood.
     */
    // Modify performLogisticRegression to accept initialBeta
    private LogisticRegressionResult performLogisticRegression(
            double[][] designMatrix,
            int[] yResponse,
            double[] initialBetaArray) { // New parameter

        int nObs = yResponse.length;
        int numPredictors = (designMatrix != null && nObs > 0 && designMatrix[0] != null) ? designMatrix[0].length : 0;
        int numCoeffs = 1 + numPredictors;

        LogisticRegressionResult result = new LogisticRegressionResult();
        result.stdErrors = new double[numCoeffs];

        RealMatrix X_full = MatrixUtils.createRealMatrix(nObs, numCoeffs);
        // ... (fill X_full as before) ...
        for (int i = 0; i < nObs; i++) {
            X_full.setEntry(i, 0, 1.0); // Intercept
            if (numPredictors > 0 && designMatrix != null && designMatrix[i] != null) {
                for (int j = 0; j < numPredictors; j++) {
                    X_full.setEntry(i, j + 1, designMatrix[i][j]);
                }
            }
        }

        RealVector beta;
        if (initialBetaArray != null && initialBetaArray.length == numCoeffs) {
            beta = new ArrayRealVector(initialBetaArray, false); // false: no copy
        } else {
            beta = new ArrayRealVector(numCoeffs, 0.0); // Default: Initialize to zeros
        }

        double[] probabilities = new double[nObs];

        // ... (Newton-Raphson loop as before) ...
        for (int iter = 0; iter < MAX_ITER_LOGISTIC; iter++) {
            // ... (calculate linearPredictor, probabilities, residuals, gradient, W_diag, hessian) ...
            RealVector linearPredictor = X_full.operate(beta);
            for (int i = 0; i < nObs; i++) {
                probabilities[i] = 1.0 / (1.0 + Math.exp(-linearPredictor.getEntry(i)));
                if (probabilities[i] < 1e-15) probabilities[i] = 1e-15;
                if (probabilities[i] > 1 - 1e-15) probabilities[i] = 1 - 1e-15;
            }

            RealVector residuals = new ArrayRealVector(nObs);
            for (int i = 0; i < nObs; i++) {
                residuals.setEntry(i, yResponse[i] - probabilities[i]);
            }
            RealVector gradient = X_full.transpose().operate(residuals);

            double[] diagonalWeights = new double[nObs];
            for (int i = 0; i < nObs; i++) {
                double pi = probabilities[i];
                double weight = pi * (1.0 - pi);
                if (weight < 1e-10) weight = 1e-10;
                diagonalWeights[i] = weight;
            }
            RealMatrix W_diag = MatrixUtils.createRealDiagonalMatrix(diagonalWeights);
            RealMatrix hessian = X_full.transpose().multiply(W_diag).multiply(X_full).scalarMultiply(-1.0);

            RealMatrix hessianInv;
            try {
                hessianInv = new LUDecomposition(hessian).getSolver().getInverse();
            } catch (org.apache.commons.math3.linear.SingularMatrixException e) {
                result.converged = false;
                result.coefficients = beta.toArray();
                Arrays.fill(result.stdErrors, Double.NaN);
                result.logLikelihood = Double.NEGATIVE_INFINITY;
                return result;
            }

            RealVector deltaBeta = hessianInv.operate(gradient).mapMultiply(-1.0);
            beta = beta.add(deltaBeta);

            if (deltaBeta.getNorm() < CONVERGENCE_TOL_LOGISTIC) {
                result.converged = true;
                // System.out.println(iter);
                break;
            }
        }
        // ... (rest of the method: set result.coefficients, calculate LL and SEs if converged) ...
        result.coefficients = beta.toArray();
        if (result.converged) { /* ... calculate LL and SEs ... */
            double ll = 0;
            RealVector finalLP = X_full.operate(beta);
            for (int i = 0; i < nObs; i++) {
                probabilities[i] = 1.0 / (1.0 + Math.exp(-finalLP.getEntry(i)));
                probabilities[i] = Math.max(1e-15, Math.min(1.0 - 1e-15, probabilities[i]));
                if (yResponse[i] == 1) {
                    ll += Math.log(probabilities[i]);
                } else {
                    ll += Math.log(1.0 - probabilities[i]);
                }
            }
            result.logLikelihood = ll;
            try {
                double[] finalDiagonalWeights = new double[nObs];
                for (int i = 0; i < nObs; i++) {
                    double pi = probabilities[i];
                    double weight = pi * (1.0 - pi);
                    if (weight < 1e-10) weight = 1e-10;
                    finalDiagonalWeights[i] = weight;
                }
                RealMatrix W_final_diag = MatrixUtils.createRealDiagonalMatrix(finalDiagonalWeights);
                RealMatrix XtWX = X_full.transpose().multiply(W_final_diag).multiply(X_full);
                RealMatrix covMatrix = new LUDecomposition(XtWX).getSolver().getInverse();
                for (int i = 0; i < numCoeffs; i++) {
                    if (covMatrix.getEntry(i, i) >= 0) {
                        result.stdErrors[i] = Math.sqrt(covMatrix.getEntry(i, i));
                    } else {
                        result.stdErrors[i] = Double.NaN;
                    }
                }
            } catch (org.apache.commons.math3.linear.SingularMatrixException e) {
                Arrays.fill(result.stdErrors, Double.NaN);
            }
        } else {
            result.logLikelihood = Double.NEGATIVE_INFINITY;
            Arrays.fill(result.stdErrors, Double.NaN);
        }
        return result;
    }

    // Modify estimateParametersInternalLogistic to use warm starts for d_candidate loop
    private ModelFitDetails estimateParametersInternalLogistic(
            int[] currentY,
            double[][] fixedSortedXRef,
            double[][] fixedZRef,
            boolean isBootstrapRun) {

        List<Double> c_grid = createCGrid();
        // d_grid is now determined inside c_loop based on counts

        if (c_grid.isEmpty() && this.N > 0 && this.m > 0) {
            return new ModelFitDetails();
        }

        ModelFitDetails overallBestFit = new ModelFitDetails();
        int numRegressorsExcludingIntercept = 1 + this.p;
        int innerThreads = Math.max(1, Runtime.getRuntime().availableProcessors() / (isBootstrapRun ? 4 : 2));
        if (innerThreads > c_grid.size() || c_grid.size() < 2 || c_grid.isEmpty())
            innerThreads = 1; // Min 2 tasks for parallel

        if (innerThreads > 1) {
            ExecutorService cExecutor = Executors.newFixedThreadPool(innerThreads);
            List<Future<ModelFitDetails>> cFutures = DList.init();
            for (final double c_candidate : c_grid) {
                Callable<ModelFitDetails> cTask = () -> {
                    ModelFitDetails localBestFitForC = new ModelFitDetails();
                    double[] lastBeta = null;

                    int[] counts_for_this_c = new int[this.N];
                    for (int i = 0; i < this.N; i++) {
                        counts_for_this_c[i] = countGreaterEqualSorted(fixedSortedXRef[i], c_candidate);
                    }

                    // Create reduced d_grid for this c_candidate
                    Set<Integer> d_critical_points_set = new HashSet<>();
                    d_critical_points_set.add(1); // Always consider d=1 (I=1 if any count >=1)

                    for (int count_val : counts_for_this_c) {
                        // The point where I(count >= d) flips from 1 to 0 is when d = count_val + 1
                        int critical_d = count_val + 1;
                        if (critical_d >= 1 && critical_d <= this.m) { // d must be within [1, m]
                            d_critical_points_set.add(critical_d);
                        }
                        // We might also want to check d = count_val itself, as it's the last point where I=1 (if count_val > 0)
                        // However, if d = count_val+1 changes the D vector, then d = count_val is covered by the previous D vector
                        // unless d=count_val is the first point where the D vector is different from when d < count_val.
                        // Let's be safe and include count_val if it's a valid d.
                        if (count_val >= 1 && count_val <= this.m) {
                            d_critical_points_set.add(count_val);
                        }
                    }
                    if (this.m > 0) { // this.m should always be > 0 here based on constructor checks
                        d_critical_points_set.add(this.m); // Always consider d=m (I=1 if any count >=m)
                    }

                    List<Integer> reduced_d_grid = new ArrayList<>(d_critical_points_set);
// Clean up: ensure all points are strictly within [1, m]
                    reduced_d_grid.removeIf(d_val -> d_val < 1 || d_val > this.m);
// Add back 1 and m if they were removed and are valid, though they should be added correctly above.
                    if (!reduced_d_grid.contains(1) && 1 <= this.m) reduced_d_grid.add(1);
                    if (!reduced_d_grid.contains(this.m) && this.m >= 1) reduced_d_grid.add(this.m);


                    Collections.sort(reduced_d_grid);
// Remove duplicates that might have been added if, e.g. count_val+1 = m
                    if (!reduced_d_grid.isEmpty()) {
                        reduced_d_grid = reduced_d_grid.stream().distinct().collect(Collectors.toList());
                    }

// Failsafe: if somehow reduced_d_grid is empty (e.g., all counts are 0 and m=0, though m >0 is assumed)
                    if (reduced_d_grid.isEmpty() && this.m >= 1) {
                        reduced_d_grid.add(1);
                        if (this.m > 1 && this.m != 1) reduced_d_grid.add(this.m); // Avoid adding 1 twice if m=1
                        // distinct again just in case
                        if (reduced_d_grid.size() > 1) {
                            reduced_d_grid = reduced_d_grid.stream().distinct().collect(Collectors.toList());
                            Collections.sort(reduced_d_grid);
                        }
                    }
// Now, print the size of this new reduced_d_grid to see if it's smaller
                    // System.out.println("c=" + String.format("%.2f",c_candidate) + ", reduced_d_grid size: " + reduced_d_grid.size() + ", points: " + reduced_d_grid);

                    for (int d_candidate : reduced_d_grid) { // Use reduced_d_grid
                        double[][] designMatrixForLogit = new double[this.N][numRegressorsExcludingIntercept];
                        int countRegime1 = 0;
                        for (int i = 0; i < this.N; i++) {
                            int D_val = (counts_for_this_c[i] >= d_candidate) ? 1 : 0;
                            designMatrixForLogit[i][0] = D_val;
                            if (D_val == 1) countRegime1++;
                        }
                        int countRegime0 = this.N - countRegime1;
                        if (!isBootstrapRun) {
                            if (countRegime0 < this.N * tauMinProportion || countRegime1 < this.N * tauMinProportion)
                                continue;
                        } else {
                            if (countRegime0 == 0 || countRegime1 == 0) continue;
                        }
                        boolean D_is_constant = true;
                        if (this.N > 0 && designMatrixForLogit[0] != null) {
                            double firstD = designMatrixForLogit[0][0];
                            for (int i = 1; i < this.N; i++)
                                if (designMatrixForLogit[i][0] != firstD) {
                                    D_is_constant = false;
                                    break;
                                }
                        }
                        if (D_is_constant && this.N > 0) continue;
                        if (this.p > 0 && fixedZRef != null) {
                            for (int i = 0; i < this.N; i++)
                                if (fixedZRef[i] != null)
                                    System.arraycopy(fixedZRef[i], 0, designMatrixForLogit[i], 1, this.p);
                        }

                        LogisticRegressionResult fit = performLogisticRegression(designMatrixForLogit, currentY, lastBeta);

                        if (fit != null && fit.converged) {
                            lastBeta = fit.coefficients;
                            if (fit.logLikelihood > localBestFitForC.logLikelihood) {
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
                                    if (localBestFitForC.k_stdErr > 1e-9 && !Double.isNaN(localBestFitForC.k_stdErr)) {
                                        localBestFitForC.k_tStat = localBestFitForC.k_hat / localBestFitForC.k_stdErr;
                                    } else {
                                        localBestFitForC.k_tStat = Double.NaN;
                                    }
                                } else {
                                    localBestFitForC.k_stdErr = Double.NaN;
                                    localBestFitForC.k_tStat = Double.NaN;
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
                System.err.println("Error parallel c_candidate (logistic estInternal): " + e.getMessage());
            }
        } else { // Sequential c_grid loop
            for (final double c_candidate : c_grid) {
                double[] lastBetaForDLoop = null;
                int[] counts_for_this_c = new int[this.N];
                for (int i = 0; i < this.N; i++) {
                    counts_for_this_c[i] = countGreaterEqualSorted(fixedSortedXRef[i], c_candidate);
                }

                Set<Integer> d_critical_points_set = new HashSet<>();
                d_critical_points_set.add(1);
                for (int count_val : counts_for_this_c) {
                    if (count_val >= 1 && count_val <= this.m) d_critical_points_set.add(count_val);
                    if (count_val + 1 >= 1 && count_val + 1 <= this.m) d_critical_points_set.add(count_val + 1);
                }
                d_critical_points_set.add(this.m);
                List<Integer> reduced_d_grid = new ArrayList<>(d_critical_points_set);
                reduced_d_grid.removeIf(d_val -> d_val < 1 || d_val > this.m);
                Collections.sort(reduced_d_grid);
                if (!reduced_d_grid.isEmpty()) {
                    reduced_d_grid = reduced_d_grid.stream().distinct().collect(Collectors.toList());
                }
                if (reduced_d_grid.isEmpty() && this.m >= 1) { // Failsafe
                    reduced_d_grid.add(1);
                    if (this.m > 1) reduced_d_grid.add(this.m);
                    Collections.sort(reduced_d_grid);
                }


                for (int d_candidate : reduced_d_grid) { // Use reduced_d_grid
                    double[][] designMatrixForLogit = new double[this.N][numRegressorsExcludingIntercept];
                    int countRegime1 = 0;
                    for (int i = 0; i < this.N; i++) {
                        int D_val = (counts_for_this_c[i] >= d_candidate) ? 1 : 0;
                        designMatrixForLogit[i][0] = D_val;
                        if (D_val == 1) countRegime1++;
                    }
                    int countRegime0 = this.N - countRegime1;
                    if (!isBootstrapRun) {
                        if (countRegime0 < this.N * tauMinProportion || countRegime1 < this.N * tauMinProportion)
                            continue;
                    } else {
                        if (countRegime0 == 0 || countRegime1 == 0) continue;
                    }
                    boolean D_is_constant = true;
                    if (this.N > 0 && designMatrixForLogit[0] != null) {
                        double firstD = designMatrixForLogit[0][0];
                        for (int i = 1; i < this.N; i++)
                            if (designMatrixForLogit[i][0] != firstD) {
                                D_is_constant = false;
                                break;
                            }
                    }
                    if (D_is_constant && this.N > 0) continue;
                    if (this.p > 0 && fixedZRef != null) {
                        for (int i = 0; i < this.N; i++)
                            if (fixedZRef[i] != null)
                                System.arraycopy(fixedZRef[i], 0, designMatrixForLogit[i], 1, this.p);
                    }

                    LogisticRegressionResult fit = performLogisticRegression(designMatrixForLogit, currentY, lastBetaForDLoop);

                    if (fit != null && fit.converged) {
                        lastBetaForDLoop = fit.coefficients;
                        if (fit.logLikelihood > overallBestFit.logLikelihood) {
                            overallBestFit.logLikelihood = fit.logLikelihood;
                            overallBestFit.c_hat = c_candidate;
                            overallBestFit.d_hat = d_candidate;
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
                                if (overallBestFit.k_stdErr > 1e-9 && !Double.isNaN(overallBestFit.k_stdErr)) {
                                    overallBestFit.k_tStat = overallBestFit.k_hat / overallBestFit.k_stdErr;
                                } else {
                                    overallBestFit.k_tStat = Double.NaN;
                                }
                            } else {
                                overallBestFit.k_stdErr = Double.NaN;
                                overallBestFit.k_tStat = Double.NaN;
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

    // estimateH0Logistic also needs to be updated to pass null for initialBeta if starting fresh
    private ModelFitDetails estimateH0Logistic(int[] yData, double[][] zDataMatrixForH0) {
        ModelFitDetails h0FitDetails = new ModelFitDetails();
        double[][] designMatrixForH0;
        if (this.p > 0) {
            designMatrixForH0 = zDataMatrixForH0;
        } else {
            designMatrixForH0 = new double[this.N][0];
        }
        // For H0, always start beta from zeros (or a defined initial guess for H0)
        LogisticRegressionResult h0LogitRes = performLogisticRegression(designMatrixForH0, yData, null);

        if (h0LogitRes != null && h0LogitRes.converged) {
            // ... (populate h0FitDetails from h0LogitRes as before) ...
            h0FitDetails.b_hat = h0LogitRes.coefficients[0];
            if (this.p > 0) {
                h0FitDetails.z_hat = new double[this.p];
                System.arraycopy(h0LogitRes.coefficients, 1, h0FitDetails.z_hat, 0, this.p);
            } else {
                h0FitDetails.z_hat = new double[0];
            }
            h0FitDetails.logLikelihood = h0LogitRes.logLikelihood;
        } else {
            h0FitDetails.b_hat = Double.NaN;
        }
        return h0FitDetails;
    }

    // estimateParametersAndTestLogistic - Bootstrap part
    // Consider passing initial beta (from overall best fit on original data) to bootstrap calls
    // if the bootstrap design matrix for (c_boot, d_boot) is "similar" to (c_hat, d_hat).
    // However, (c_boot, d_boot) can vary a lot, so warm start from global optimum might not always help
    // and might even bias bootstrap if (c_boot, d_boot) is far from (c_hat, d_hat).
    // For now, let bootstrap internal fits start from zero or use their own d_loop warm starts.
    // The rest of estimateParametersAndTestLogistic (bootstrap loop, p-value calc) remains structurally similar.
    public ThresholdModelResult estimateParametersAndTestLogistic(long randSeed) {
        // ... (initialFit call as before) ...
        // ... (finalResult population as before) ...
        // ... (H0 fit as before, calling the updated estimateH0Logistic) ...
        // ... (Bootstrap loop: task now calls estimateParametersInternalLogistic without special initial beta from outside)
        // The internal warm start within estimateParametersInternalLogistic for its d_loop will still apply.
        ModelFitDetails initialFit = estimateParametersInternalLogistic(this.y_int_orig, this.sortedX, this.Z_orig, false);

        ThresholdModelResult finalResult = new ThresholdModelResult();
        if (initialFit.logLikelihood == Double.NEGATIVE_INFINITY || Double.isNaN(initialFit.k_hat)) {
            System.err.println("Failed: initial fit for logistic model.");
            finalResult.logLikelihood = initialFit.logLikelihood;
            finalResult.pValueK = Double.NaN;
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
        finalResult.bootstrapNum = numBootstrapReplications;
        if (numBootstrapReplications <= 0) {
            System.out.println("Skipping bootstrap as numBootstrapReplications <= 0.");
            finalResult.pValueK = Double.NaN;
            return finalResult;
        }

        ModelFitDetails h0Fit = estimateH0Logistic(this.y_int_orig, this.Z_orig);
        if (Double.isNaN(h0Fit.b_hat)) {
            System.err.println("Failed to estimate H0 model for bootstrap.");
            finalResult.pValueK = Double.NaN;
            return finalResult;
        }

        final double final_b0_hat_H0 = h0Fit.b_hat;
        final double[] final_z0_hat_H0 = (h0Fit.z_hat != null) ? h0Fit.z_hat.clone() : new double[0];

        List<Double> bootstrap_t_stats = Collections.synchronizedList(DList.init());
        int numThreads = Math.max(1, Runtime.getRuntime().availableProcessors() / 2);
        ExecutorService bootstrapExecutor = Executors.newFixedThreadPool(numThreads);
        List<Future<Double>> futures = DList.init();
        RandomDataGenerator masterRng = new RandomDataGenerator();
        masterRng.reSeed(randSeed);

        for (int b = 0; b < numBootstrapReplications; b++) {
            final long seed = masterRng.nextLong(Long.MIN_VALUE, Long.MAX_VALUE);
            Callable<Double> task = () -> {
                RandomDataGenerator localRandomGen = new RandomDataGenerator();
                localRandomGen.reSeed(seed);
                int[] y_boot = new int[N];
                for (int i = 0; i < N; i++) {
                    double linearPredictorH0 = final_b0_hat_H0;
                    if (this.p > 0 && final_z0_hat_H0.length > 0 && this.Z_orig != null && this.Z_orig[i] != null) {
                        for (int j = 0; j < this.p; j++) {
                            linearPredictorH0 += this.Z_orig[i][j] * final_z0_hat_H0[j];
                        }
                    }
                    double prob_y1 = 1.0 / (1.0 + Math.exp(-linearPredictorH0));
                    y_boot[i] = (localRandomGen.nextUniform(0, 1) < prob_y1) ? 1 : 0;
                }
                // Pass y_boot, and the original (fixed) sortedX and Z matrices
                ModelFitDetails bootFit = estimateParametersInternalLogistic(y_boot, this.sortedX, this.Z_orig, true);
                return bootFit.k_tStat;
            };
            futures.add(bootstrapExecutor.submit(task));
        }
        bootstrapExecutor.shutdown();
        int successfulBootstraps = 0;
        try {
            for (Future<Double> future : futures) {
                Double t_boot = future.get();
                if (t_boot != null && !Double.isNaN(t_boot) && !Double.isInfinite(t_boot)) {
                    bootstrap_t_stats.add(t_boot);
                    successfulBootstraps++;
                }
            }
        } catch (Exception e) {
            System.err.println("Error during bootstrap (logistic main): " + e.getMessage());
            finalResult.pValueK = Double.NaN;
            return finalResult;
        }

        if (numBootstrapReplications > 0 && successfulBootstraps < numBootstrapReplications * 0.8) {
            System.err.println("Warning: Bootstrap failures (logistic main) (" + successfulBootstraps + "/" + numBootstrapReplications + ")");
        }
        if (Double.isNaN(finalResult.k_tStat) || bootstrap_t_stats.isEmpty()) {
            finalResult.pValueK = Double.NaN;
        } else {
            long countExceeding = bootstrap_t_stats.stream().filter(t_b -> Math.abs(t_b) >= Math.abs(finalResult.k_tStat)).count();
            finalResult.pValueK = (double) (countExceeding + 1.0) / (bootstrap_t_stats.size() + 1.0);
        }
        return finalResult;
    }

    // 替换 estimateParametersAndTestLogistic 的内容，如果目标是快速筛选
    public ThresholdModelResult screenDataFastNoBootstrap() {
        ModelFitDetails initialFit = estimateParametersInternalLogistic(this.y_int_orig, this.sortedX, this.Z_orig, false);
        ThresholdModelResult finalResult = new ThresholdModelResult();

        if (initialFit.logLikelihood == Double.NEGATIVE_INFINITY || Double.isNaN(initialFit.k_hat)) {
            // System.err.println("FastScreen: Initial fit failed.");
            finalResult.logLikelihood = initialFit.logLikelihood;
            finalResult.pValueK = 1.0; // Assign non-significant p-value for failed fits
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
        finalResult.bootstrapNum = 0;

        if (!Double.isNaN(finalResult.k_tStat) && !Double.isNaN(finalResult.k_stdErr) && finalResult.k_stdErr > 1e-12) {
            double waldStat = (finalResult.k_hat / finalResult.k_stdErr) * (finalResult.k_hat / finalResult.k_stdErr);
            // Using ChiSquaredDistribution(1) for Wald statistic (t-stat squared)
            finalResult.pValueK = Probability.chiSquareComplemented(1, waldStat);
        } else {
            finalResult.pValueK = 1.0; // Assign non-significant if t_stat cannot be calculated
        }
        return finalResult;
    }

    // main method can remain the same as your last complete version
    public static void main(String[] args) {
        int N_samples = 1000;
        int m_dim = 50;
        int p_dim = 2; // User's params causing slowness
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(12347);
        double[] y_data_double = new double[N_samples];
        double[][] X_data = new double[N_samples][m_dim];
        double[][] Z_data = (p_dim > 0) ? new double[N_samples][p_dim] : null;

        double b_true = -0.5;
        double k_true = 0.0;
        double c_true = 0.3;
        int d_true = Math.max(1, m_dim / 3); // For m=100, d_true = 33
        double[] z_true = null;
        if (p_dim > 0) {
            z_true = new double[p_dim];
            z_true[0] = 1.0;
            if (p_dim > 1) z_true[1] = 0.0;
        }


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

        Logistic2ThresholdEstimator estimator = new Logistic2ThresholdEstimator(y_data_double, X_data, Z_data);
        estimator.setTauMinProportion(0.10);
        estimator.setNumQuantilesForC(30);
        estimator.setNumBootstrapReplications(199);

        System.out.println("\n--- Starting Logistic Threshold Estimation ---");
        System.out.println("Settings: tau=" + estimator.tauMinProportion +
                ", numCQuantiles=" + estimator.numQuantilesForC +
                ", numBootstrap=" + estimator.numBootstrapReplications);
        long startTime = System.currentTimeMillis();
        ThresholdModelResult result1 = estimator.screenDataFastNoBootstrap();
        System.out.println(result1);


        ThresholdModelResult result = estimator.estimateParametersAndTestLogistic(1000);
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
