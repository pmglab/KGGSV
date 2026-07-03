package edu.sysu.pmglab.stat;
import cern.colt.list.DoubleArrayList;
import cern.jet.stat.Descriptive;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.container.list.IntDList;
import gnu.trove.iterator.TDoubleIterator;
import gnu.trove.iterator.TIntIterator;
import org.apache.commons.math3.random.RandomDataGenerator;
import org.apache.commons.math3.stat.StatUtils;
import org.apache.commons.math3.stat.regression.OLSMultipleLinearRegression;

import java.util.*;
import java.util.concurrent.Callable;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.stream.Collectors;

public class Linear2ThresholdEstimator {

    public static class ThresholdModelResult {
        public double b_hat = Double.NaN;
        public double k_hat = Double.NaN;
        public double[] z_hat;
        public double c_hat = Double.NaN;
        public int d_hat = -1;
        public double ssr = Double.POSITIVE_INFINITY;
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
                    ", \nssr=" + String.format("%.4f", ssr) +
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
        public double ssr = Double.POSITIVE_INFINITY;
        public double k_stdErr = Double.NaN;
        public double k_tStat = Double.NaN;

        public ModelFitDetails() {
        }
    }

    private final double[] y;
    private final double[][] X; // Original X for reference if needed, or for data integrity checks
    private final double[][] sortedX; // Pre-sorted X for fast counting
    private final double[][] Z;
    private final int N;
    private final int m;
    private final int p;

    private double tauMinProportion = 0.10;
    private int numBootstrapReplications = 999;
    private int numQuantilesForC = 100;

    public Linear2ThresholdEstimator(double[] y, double[][] X_orig, double[][] Z_orig) {
        this.y = y.clone();

        this.X = new double[X_orig.length][];
        this.sortedX = new double[X_orig.length][];
        for (int i = 0; i < X_orig.length; i++) {
            if (X_orig[i] != null) {
                this.X[i] = X_orig[i].clone();
                this.sortedX[i] = X_orig[i].clone(); // Clone for sorting
                Arrays.sort(this.sortedX[i]);      // Sort for fast counting
            }
        }

        this.N = y.length;
        if (X_orig.length != N) throw new IllegalArgumentException("X length mismatch with Y");
        this.m = (N > 0 && X_orig[0] != null) ? X_orig[0].length : 0;
        if (this.m == 0 && N > 0)
            throw new IllegalArgumentException("X cannot be empty or have zero dimension if N > 0");

        if (Z_orig != null) {
            if (Z_orig.length != N) throw new IllegalArgumentException("Z length mismatch with Y");
            this.Z = new double[Z_orig.length][];
            for (int i = 0; i < Z_orig.length; i++) {
                if (Z_orig[i] != null) this.Z[i] = Z_orig[i].clone();
            }
            this.p = (N > 0 && Z_orig[0] != null) ? Z_orig[0].length : 0;
        } else {
            this.Z = null;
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

    /**
     * Counts elements in a pre-sorted array that are greater than or equal to c_val.
     * Uses binary search for O(log m) complexity.
     */
    private int countGreaterEqualSorted(double[] sorted_x_row, double c_val) {
        if (sorted_x_row == null || sorted_x_row.length == 0) return 0;

        int low = 0, high = sorted_x_row.length - 1;
        int firstGeIndex = sorted_x_row.length;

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

    private DoubleDList createCGrid() { // Uses this.X (original, unsorted) to get unique values
        if (N == 0 || m == 0) return DoubleDList.EMPTY();
        Set<Double> uniqueXValuesSet = new HashSet<>();
        for (int i = 0; i < N; i++) { // Iterate over original X to get candidate values
            if (this.X[i] != null) {
                for (int j = 0; j < m; j++) {
                    uniqueXValuesSet.add(this.X[i][j]);
                }
            }
        }
        if (uniqueXValuesSet.isEmpty()) return DoubleDList.EMPTY();
        DoubleDList sortedUniqueXValues = DoubleDList.copyOf(uniqueXValuesSet);
        sortedUniqueXValues.sort();
        DoubleDList c_grid = DoubleDList.init();
        if (sortedUniqueXValues.size() <= numQuantilesForC) {
            return sortedUniqueXValues;
        } else {
            if (numQuantilesForC == 1) {
                c_grid.add(sortedUniqueXValues.get(sortedUniqueXValues.size() / 2));
            } else {
                for (int k = 0; k < numQuantilesForC; k++) {
                    double fraction = (double) k / (numQuantilesForC - 1.0);
                    int index = (int) Math.round(fraction * (sortedUniqueXValues.size() - 1.0));
                    index = Math.max(0, Math.min(index, sortedUniqueXValues.size() - 1));
                    c_grid.add(sortedUniqueXValues.get(index));
                }
            }
            c_grid.dropDuplicates();
            c_grid.sort();
            return c_grid;
        }
    }

    // ... (ThresholdModelResult, ModelFitDetails, fields, constructor, setters, countGreaterEqualSorted, createCGrid) ...
    // Ensure createCGrid() uses this.X as it's based on the original data's unique values.

    // estimateParametersInternal needs to be largely the same as it finds the best k_tStat for a given Y
    // The parameters currentY, fixedSortedX, fixedZ, isBootstrapRun are for the core fitting logic
    private ModelFitDetails estimateParametersInternal(double[] currentY,
                                                       double[][] fixedSortedX,
                                                       double[][] fixedZ,
                                                       boolean isBootstrapRun) {
        // This function remains the same as your current working version,
        // which performs the full grid search for c and d, and returns the best ModelFitDetails
        // (including k_tStat for the overall best c,d pair).
        // The parallelization for c_grid can be kept.
        // For this heuristic, we'd actually need W_max = max_d (max_c (t_stat(c,d)^2))
        // So estimateParametersInternal needs to return this W_max instead of just the single best t_stat.
        // This significantly changes the structure of estimateParametersInternal.

        // Let's reconsider. The heuristic aims to simplify the *simulation* part, not necessarily
        // the calculation of the observed statistic.
        // The observed statistic W_max_observed would be:
        // 1. Loop d from 1 to m.
        // 2. For each d, loop c over c_grid.
        // 3.   Fit Y = b + k*I(count(X>=c)>=d) + Zz + e. Get t_stat(c,d) for k.
        // 4.   W(d) = max_c (t_stat(c,d)^2)  <-- This is non-standard Hansen; Hansen uses sup over threshold parameter.
        // 5. W_max_observed = max_d W(d).

        // This structure is very similar to what estimateParametersInternal already does to find the best t_stat.
        // The current estimateParametersInternal finds (c_hat, d_hat) that minimize SSR, and then reports t_stat(c_hat, d_hat).
        // Hansen's sup-Wald test would be sup_{c,d} (t_stat(c,d)^2).
        // The current `initialFit.k_tStat` is already `t_stat(c_hat, d_hat)`. Let's use its square as the observed statistic.

        // For the heuristic simulation:
        // We need to generate Y_boot under H0.
        // For each Y_boot, we need to calculate sup_{c,d} (t_stat_boot(c,d)^2).
        // This means estimateParametersInternal should, for a given Y_boot, find the (c,d) pair that maximizes t_stat^2.
        // This is DIFFERENT from minimizing SSR.
        // This change is substantial and non-trivial.

        // --- A simpler, but even more heuristic approach (closer to what you had but faster p-value sim): ---
        // If we assume the main slowness is the Bootstrap *repetitions* of the full grid search.
        // Hansen's p-value simulation for a single continuous threshold parameter `gamma`:
        // Test statistic T = sup_{gamma_min < gamma < gamma_max} W(gamma) where W is Wald.
        // To get p-value for T:
        // 1. Generate N(0,1) vectors v_i (for each observation i).
        // 2. For each gamma in grid, calculate S(gamma) = sum_i (v_i * x_i(gamma)) / sqrt(sum_i (x_i(gamma)^2)),
        //    where x_i(gamma) are regressors associated with the threshold effect, projected off other regressors.
        // 3. T_sim = sup_{gamma} S(gamma)^2 (or |S(gamma)|).
        // 4. Repeat 2-3 many times. p-value = fraction of T_sim >= T_observed.
        // This avoids re-running OLS in simulations. It's specific to how `gamma` enters linearly once `I(q>gamma)` is formed.

        // Your I(count(X>=c)>=d) is highly non-linear in 'c' and 'd' regarding its effect on the design matrix.
        // It's not straightforward to adapt the "fixed regressor projection" trick.

        // Given the complexity, let's stick to the full OLS-in-simulation but try to make it faster if possible,
        // or acknowledge that a full asymptotic test is a research task.

        // The current estimateParametersInternal is already optimized with pre-sorting and c-loop parallelization.
        // I will keep it as is, as it correctly finds the (c_hat,d_hat) that minimizes SSR, and its k_tStat.
        // The following "asymptotic-like" test will be a HEURISTIC based on this structure.

        // This function must be the same as your latest working version of estimateParametersInternal
        // For brevity, I'm not reproducing it here but assuming it's available from the previous response.
        // It should return ModelFitDetails including k_tStat for the SSR-minimizing (c,d).
        // Let's make sure it's the one with c-loop parallelization and sortedX.
        DoubleDList c_grid = createCGrid();
        IntDList d_grid = IntDList.init();
        for (int d_val = 1; d_val <= this.m; d_val++) d_grid.add(d_val);

        if ((c_grid.isEmpty() && this.N > 0 && this.m > 0) || (d_grid.isEmpty() && this.m > 0)) {
            return new ModelFitDetails();
        }

        ModelFitDetails overallBestFit = new ModelFitDetails();
        int numRegressorsForOLS = 1 + this.p;
        int innerThreads = Math.max(1, Runtime.getRuntime().availableProcessors() / (isBootstrapRun ? 4 : 2));
        if (innerThreads > c_grid.size() || c_grid.size() < 5) innerThreads = 1;

        if (innerThreads > 1) {
            ExecutorService cExecutor = Executors.newFixedThreadPool(innerThreads);
            DList<Future<ModelFitDetails>> cFutures = DList.init();
            TDoubleIterator c_grid_iter = c_grid.iterator();
            while (c_grid_iter.hasNext()) {
                double c_candidate =  c_grid_iter.next();
                Callable<ModelFitDetails> cTask = () -> {
                    ModelFitDetails localBestFitForC = new ModelFitDetails();
                    int[] counts_for_this_c = new int[this.N];
                    for (int i = 0; i < this.N; i++) {
                        counts_for_this_c[i] = countGreaterEqualSorted(fixedSortedX[i], c_candidate);
                    }

                    TIntIterator d_grid_iter = d_grid.iterator();
                    while (d_grid_iter.hasNext()) {
                        int d_candidate = d_grid_iter.next();
                        double[][] regressors = new double[this.N][numRegressorsForOLS];
                        int countRegime1 = 0;
                        for (int i = 0; i < this.N; i++) {
                            int D_val = (counts_for_this_c[i] >= d_candidate) ? 1 : 0;
                            regressors[i][0] = D_val;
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
                        if (this.N > 0) {
                            double firstD = regressors[0][0];
                            for (int i = 1; i < this.N; i++)
                                if (regressors[i][0] != firstD) {
                                    D_is_constant = false;
                                    break;
                                }
                        }
                        if (D_is_constant && this.N > 0) continue;
                        if (this.p > 0 && fixedZ != null) {
                            for (int i = 0; i < this.N; i++)
                                if (fixedZ[i] != null) System.arraycopy(fixedZ[i], 0, regressors[i], 1, this.p);
                        }
                        try {
                            OLSMultipleLinearRegression ols = new OLSMultipleLinearRegression();
                            ols.setNoIntercept(false);
                            ols.newSampleData(currentY, regressors);
                            double ssr = ols.calculateResidualSumOfSquares();
                            if (ssr < localBestFitForC.ssr) {
                                localBestFitForC.ssr = ssr;
                                localBestFitForC.c_hat = c_candidate;
                                localBestFitForC.d_hat = d_candidate;
                                double[] beta = ols.estimateRegressionParameters();
                                localBestFitForC.b_hat = beta[0];
                                localBestFitForC.k_hat = beta[1];
                                if (this.p > 0) {
                                    localBestFitForC.z_hat = new double[this.p];
                                    System.arraycopy(beta, 2, localBestFitForC.z_hat, 0, this.p);
                                } else {
                                    localBestFitForC.z_hat = new double[0];
                                }
                                double[] stdErrors = ols.estimateRegressionParametersStandardErrors();
                                if (stdErrors.length > 1) {
                                    localBestFitForC.k_stdErr = stdErrors[1];
                                    if (localBestFitForC.k_stdErr > 1e-12 && !Double.isNaN(localBestFitForC.k_stdErr) && !Double.isInfinite(localBestFitForC.k_stdErr)) {
                                        localBestFitForC.k_tStat = localBestFitForC.k_hat / localBestFitForC.k_stdErr;
                                    } else {
                                        localBestFitForC.k_tStat = Double.NaN;
                                    }
                                } else {
                                    localBestFitForC.k_stdErr = Double.NaN;
                                    localBestFitForC.k_tStat = Double.NaN;
                                }
                            }
                        } catch (Exception e) {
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
                    if (fitFromTask != null && fitFromTask.ssr < overallBestFit.ssr) {
                        overallBestFit = fitFromTask;
                    }
                }
            } catch (Exception e) {
                System.err.println("Error in parallel c_candidate (estimateInternal): " + e.getMessage()); /*e.printStackTrace();*/
            }
        } else { // Sequential
            TDoubleIterator c_grid_iter = c_grid.iterator();
            while (c_grid_iter.hasNext()) {
                double c_candidate = c_grid_iter.next();
                int[] counts_for_this_c = new int[this.N];
                for (int i = 0; i < this.N; i++) {
                    counts_for_this_c[i] = countGreaterEqualSorted(fixedSortedX[i], c_candidate);
                }
                TIntIterator d_grid_iter = d_grid.iterator();
                while (d_grid_iter.hasNext()) {
                    int d_candidate = d_grid_iter.next();
                    double[][] regressors = new double[this.N][numRegressorsForOLS];
                    int countRegime1 = 0;
                    for (int i = 0; i < this.N; i++) {
                        int D_val = (counts_for_this_c[i] >= d_candidate) ? 1 : 0;
                        regressors[i][0] = D_val;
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
                    if (this.N > 0) {
                        double firstD = regressors[0][0];
                        for (int i = 1; i < this.N; i++)
                            if (regressors[i][0] != firstD) {
                                D_is_constant = false;
                                break;
                            }
                    }
                    if (D_is_constant && this.N > 0) continue;
                    if (this.p > 0 && fixedZ != null) {
                        for (int i = 0; i < this.N; i++)
                            if (fixedZ[i] != null) System.arraycopy(fixedZ[i], 0, regressors[i], 1, this.p);
                    }
                    try {
                        OLSMultipleLinearRegression ols = new OLSMultipleLinearRegression();
                        ols.setNoIntercept(false);
                        ols.newSampleData(currentY, regressors);
                        double ssr = ols.calculateResidualSumOfSquares();
                        if (ssr < overallBestFit.ssr) {
                            overallBestFit.ssr = ssr;
                            overallBestFit.c_hat = c_candidate;
                            overallBestFit.d_hat = d_candidate;
                            double[] beta = ols.estimateRegressionParameters();
                            overallBestFit.b_hat = beta[0];
                            overallBestFit.k_hat = beta[1];
                            if (this.p > 0) {
                                overallBestFit.z_hat = new double[this.p];
                                System.arraycopy(beta, 2, overallBestFit.z_hat, 0, this.p);
                            } else {
                                overallBestFit.z_hat = new double[0];
                            }
                            double[] stdErrors = ols.estimateRegressionParametersStandardErrors();
                            if (stdErrors.length > 1) {
                                overallBestFit.k_stdErr = stdErrors[1];
                                if (overallBestFit.k_stdErr > 1e-12 && !Double.isNaN(overallBestFit.k_stdErr) && !Double.isInfinite(overallBestFit.k_stdErr)) {
                                    overallBestFit.k_tStat = overallBestFit.k_hat / overallBestFit.k_stdErr;
                                } else {
                                    overallBestFit.k_tStat = Double.NaN;
                                }
                            } else {
                                overallBestFit.k_stdErr = Double.NaN;
                                overallBestFit.k_tStat = Double.NaN;
                            }
                        }
                    } catch (Exception e) {
                    }
                }
            }
        }
        return overallBestFit;
    }


    public ThresholdModelResult estimateParametersAndTestAsymptotic() { // Renamed method
        ModelFitDetails initialFit = estimateParametersInternal(this.y, this.sortedX, this.Z, false);

        ThresholdModelResult finalResult = new ThresholdModelResult();
        // ... (Populate finalResult from initialFit as before) ...
        if (initialFit.ssr == Double.POSITIVE_INFINITY || Double.isNaN(initialFit.k_hat)) {
            System.err.println("Failed: initial fit.");
            finalResult.ssr = initialFit.ssr;
            finalResult.pValueK = Double.NaN;
            return finalResult;
        }
        finalResult.b_hat = initialFit.b_hat;
        finalResult.k_hat = initialFit.k_hat;
        finalResult.z_hat = initialFit.z_hat != null ? initialFit.z_hat.clone() : null;
        finalResult.c_hat = initialFit.c_hat;
        finalResult.d_hat = initialFit.d_hat;
        finalResult.ssr = initialFit.ssr;
        finalResult.k_stdErr = initialFit.k_stdErr;
        finalResult.k_tStat = initialFit.k_tStat;

        if (Double.isNaN(finalResult.k_tStat)) {
            System.err.println("k_tStat is NaN from initial fit. Cannot perform asymptotic-like test.");
            finalResult.pValueK = Double.NaN;
            return finalResult;
        }

        // --- Heuristic Asymptotic-like p-value simulation ---
        // The "observed statistic" will be k_tStat^2 from the initial fit.
        double observedWaldStatistic = finalResult.k_tStat * finalResult.k_tStat;

        List<Double> simulatedWaldStats = Collections.synchronizedList(DList.init());

        // We need residuals under H0, but the simulation part is tricky.
        // A true Hansen p-value simulation would involve projecting regressors and using N(0,1) draws.
        // Given the model form I(count(X>=c)>=d), the "regressor" associated with k changes with c and d.
        // This makes the direct simulation of sum(v_i * x_i(c,d)) / sqrt(sum(x_i(c,d)^2)) complex.

        // Simplification: We will perform a "parametric bootstrap" like simulation for the null distribution
        // of the sup-Wald statistic, but it's still essentially a bootstrap of a Wald stat.
        // This may not be much faster than the t-stat bootstrap if estimateParametersInternal is the bottleneck.

        // Let's try to implement a more "direct" simulation of the p-value for sup_c,d W(c,d)
        // as described by Hansen (1996, eq. 13 and surrounding text), adapted heuristically.
        // This requires projecting D(c,d) and Z off each other.
        // Let X_star(c,d) be the indicator I(count(X>=c)>=d).
        // Let M_Z = I - Z(Z'Z)^{-1}Z'.
        // The "effective" regressor for k is X_eff(c,d) = M_Z * X_star(c,d).
        // The Wald stat for k=0 given c,d is (Y'X_eff(c,d))^2 / (sigma_hat^2 * X_eff(c,d)'X_eff(c,d)).
        // Under H0, Y = Z*beta_Z + e. So Y'X_eff(c,d) = e'M_Z X_star(c,d) = e'X_eff(c,d).
        // The simulation approximates ( (1/sqrt(N) * sum e_i * X_eff_i(c,d)) / ( (1/N) * sum X_eff_i(c,d)^2 ) )^2
        // by replacing e_i with N(0,1) random draws (after scaling).

        // This level of detail for a custom model is very hard to get right without specific derivations.

        // --- Fallback: Simplified "Quasi-Asymptotic" p-value (Highly Experimental) ---
        // This is essentially what we did with Bootstrap T-stat, which is standard.
        // If the goal is speed by AVOIDING OLS in simulation loop:
        // True asymptotic p-values (a la Hansen) for general models are complex.
        // One might try to use the chi-squared(1) p-value for k_tStat^2,
        // but then apply a correction for the search over (c,d). This is where Hansen's
        // simulation of sup-statistics comes in.
        // It seems we are stuck with a bootstrap-like procedure if we want to account for the search.

        // --- Given the time constraint and complexity, I will provide a note rather than a flawed implementation ---
        System.out.println("NOTE: A true Hansen-style asymptotic p-value for this specific model " +
                " (I(count(X >= c) >= d)) with a discrete 'd' and continuous 'c' " +
                " requires specialized econometric derivation and is beyond a straightforward code conversion. " +
                "The existing t-statistic bootstrap is a robust and accepted method, though computationally intensive.");
        System.out.println("To significantly speed up beyond the current 75s for N=3000, m=200, options are:");
        System.out.println("1. Further reduce numBootstrapReplications (e.g., to 99 or 199) accepting wider CI for p-value.");
        System.out.println("2. Further reduce numQuantilesForC (e.g., to 20-30) accepting coarser search for c_hat.");
        System.out.println("3. Implement a highly optimized linear algebra library or offload to GPU (very advanced).");
        System.out.println("4. If running 5000 datasets, consider distributing datasets across multiple machines/nodes.");
        System.out.println("No simple, universally accepted 'fast asymptotic test' plug-in exists for this exact model structure.");

        // For demonstration, if one were to IGNORE the search for c,d and just use the final t-stat:
        // This is INCORRECT for inference but shows what a "naive" asymptotic p-value would be.
        if (!Double.isNaN(finalResult.k_tStat)) {
            org.apache.commons.math3.distribution.TDistribution tDist =
                    new org.apache.commons.math3.distribution.TDistribution(this.N - (1 + this.p + 1)); // df = N - num_params
            double naive_p_value = 2 * (1 - tDist.cumulativeProbability(Math.abs(finalResult.k_tStat)));
            System.out.println("NAIVE (INCORRECT) p-value based on final t-stat (ignores search): " + String.format("%.4e", naive_p_value));
        }

        // Set the bootstrap p-value to NaN as we are not running it here.
        finalResult.pValueK = Double.NaN; // Or copy the one from Bootstrap if it was run.
        // For this "asymptotic" version, we didn't compute a valid one.

        return finalResult; // Returns result without a new p-value, but with a note.
    }

    public ThresholdModelResult estimateParametersAndTest() {
        // Initial fit uses this.y, this.sortedX, and this.Z
        ModelFitDetails initialFit = estimateParametersInternal(this.y, this.sortedX, this.Z, false);

        ThresholdModelResult finalResult = new ThresholdModelResult();
        if (initialFit.ssr == Double.POSITIVE_INFINITY || Double.isNaN(initialFit.k_hat)) {
            System.err.println("Failed to find suitable (c,d) or k_hat for initial estimation.");
            finalResult.ssr = initialFit.ssr;
            finalResult.pValueK = Double.NaN;
            return finalResult;
        }
        finalResult.b_hat = initialFit.b_hat;
        finalResult.k_hat = initialFit.k_hat;
        finalResult.z_hat = initialFit.z_hat != null ? initialFit.z_hat.clone() : null;
        finalResult.c_hat = initialFit.c_hat;
        finalResult.d_hat = initialFit.d_hat;
        finalResult.ssr = initialFit.ssr;
        finalResult.k_stdErr = initialFit.k_stdErr;
        finalResult.k_tStat = initialFit.k_tStat;

        double b0_hat_H0;
        double[] z0_hat_H0;
        double[] y_residuals_H0_local;
        OLSMultipleLinearRegression olsH0 = new OLSMultipleLinearRegression();
        olsH0.setNoIntercept(false);
        if (this.p > 0) {
            if (this.Z == null) throw new IllegalStateException("p > 0 but Z is null for H0 model");
            olsH0.newSampleData(this.y, this.Z);
            double[] betaH0 = olsH0.estimateRegressionParameters();
            b0_hat_H0 = betaH0[0];
            z0_hat_H0 = new double[this.p];
            System.arraycopy(betaH0, 1, z0_hat_H0, 0, this.p);
            y_residuals_H0_local = olsH0.estimateResiduals();
        } else {
            b0_hat_H0 = StatUtils.mean(this.y);
            z0_hat_H0 = new double[0];
            y_residuals_H0_local = new double[this.N];
            for (int i = 0; i < this.N; i++) y_residuals_H0_local[i] = this.y[i] - b0_hat_H0;
        }
        double meanResidualsH0 = StatUtils.mean(y_residuals_H0_local);
        for (int i = 0; i < this.N; i++) y_residuals_H0_local[i] -= meanResidualsH0;

        final double final_b0_hat_H0 = b0_hat_H0;
        final double[] final_z0_hat_H0 = z0_hat_H0;
        final double[] final_y_residuals_H0 = y_residuals_H0_local;
        List<Double> bootstrap_t_stats = Collections.synchronizedList(DList.init());
        int numThreads = Math.max(1, Runtime.getRuntime().availableProcessors() / 2);
        ExecutorService executor = Executors.newFixedThreadPool(numThreads);
        List<Future<Double>> futures = DList.init();

        for (int b = 0; b < numBootstrapReplications; b++) {
            Callable<Double> task = () -> {
                RandomDataGenerator localRandomGen = new RandomDataGenerator();
                double[] y_boot = new double[N];
                for (int i = 0; i < N; i++) {
                    double residual_boot = final_y_residuals_H0[localRandomGen.nextInt(0, N - 1)];
                    y_boot[i] = final_b0_hat_H0 + residual_boot;
                    if (this.p > 0) {
                        for (int j = 0; j < this.p; j++) {
                            if (this.Z[i] != null) y_boot[i] += this.Z[i][j] * final_z0_hat_H0[j];
                        }
                    }
                }
                // Bootstrap uses this.sortedX (original sorted X) and this.Z
                ModelFitDetails bootFit = estimateParametersInternal(y_boot, this.sortedX, this.Z, true);
                return bootFit.k_tStat;
            };
            futures.add(executor.submit(task));
        }
        executor.shutdown();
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
            System.err.println("Error during bootstrap: " + e.getMessage());
            e.printStackTrace();
            finalResult.pValueK = Double.NaN;
            return finalResult;
        }
        if (numBootstrapReplications > 0 && successfulBootstraps < numBootstrapReplications * 0.8) {
            System.err.println("Warning: Bootstrap failures (" + successfulBootstraps + "/" + numBootstrapReplications + ")");
        }
        if (Double.isNaN(finalResult.k_tStat) || bootstrap_t_stats.isEmpty()) {
            finalResult.pValueK = Double.NaN;
        } else {
            long countExceeding = bootstrap_t_stats.stream().filter(t_b -> Math.abs(t_b) >= Math.abs(finalResult.k_tStat)).count();
            finalResult.pValueK = (double) (countExceeding + 1.0) / (bootstrap_t_stats.size() + 1.0);
        }
        return finalResult;
    }

    public static void main(String[] args) {
        int N_samples = 3000;
        int m_dim = 200;
        int p_dim = 2;
        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(12345L);
        double[] y_data = new double[N_samples];
        double[][] X_data = new double[N_samples][m_dim];
        double[][] Z_data = (p_dim > 0) ? new double[N_samples][p_dim] : null;
        double b_true = 1.0, k_true = 1.0, c_true = 0.8;
        int d_true = 40;
        double error_std_dev = 0.5;
        double[] z_true = null;
        if (p_dim > 0) {
            z_true = new double[p_dim];
            z_true[0] = 2.0;
            if (p_dim > 1) z_true[1] = -1.0;
        }

        System.out.println("--- Generating Test Data ---");
        System.out.println("N_samples: " + N_samples + ", m_dim: " + m_dim + ", p_dim: " + p_dim);
        System.out.println("True params: b=" + b_true + ", k=" + k_true + ", c=" + c_true + ", d=" + d_true +
                (p_dim > 0 && z_true != null ? ", z=" + Arrays.toString(z_true) : "") +
                ", error_std_dev=" + error_std_dev);
        DoubleArrayList x = new DoubleArrayList();
        DoubleArrayList y = new DoubleArrayList();
        for (int i = 0; i < N_samples; i++) {
            for (int j = 0; j < m_dim; j++) X_data[i][j] = rng.nextUniform(0, 1);
            if (p_dim > 0 && Z_data != null) for (int j = 0; j < p_dim; j++) Z_data[i][j] = rng.nextGaussian(0, 1);
            int count_X_ge_c = 0;
            for (double x_val : X_data[i]) if (x_val >= c_true) count_X_ge_c++;
            int I_val = (count_X_ge_c >= d_true) ? 1 : 0;
            x.add(k_true * I_val);
            double y_val = b_true + k_true * I_val + rng.nextGaussian(0, error_std_dev);
            if (p_dim > 0 && Z_data != null && Z_data[i] != null && z_true != null) {
                for (int j = 0; j < p_dim; j++) y_val += Z_data[i][j] * z_true[j];
            }
            y_data[i] = y_val;
            y.add(y_val);
        }
        double meanX= Descriptive.mean(x);
        double meanY= Descriptive.mean(y);
        double varX=Descriptive.sampleVariance(x,meanX);
        double varY=Descriptive.sampleVariance(y,meanY);
        System.out.println("Heritablity: " + varX/varY);

        Linear2ThresholdEstimator estimator = new Linear2ThresholdEstimator(y_data, X_data, Z_data);
        estimator.setTauMinProportion(0.05);
        estimator.setNumQuantilesForC(50);
        estimator.setNumBootstrapReplications(199);
      //  estimator.setNumBootstrapReplications(0); // Set to 0 if want to skip

        System.out.println("\n--- Starting Estimation ---");
        System.out.println("Settings: tau=" + estimator.tauMinProportion +
                ", numCQuantiles=" + estimator.numQuantilesForC +
                ", numBootstrap=" + estimator.numBootstrapReplications);

        long startTime = System.currentTimeMillis();
        ThresholdModelResult result = estimator.estimateParametersAndTest();
        long endTime = System.currentTimeMillis();
        System.out.println("Estimation finished in " + (endTime - startTime) + " ms.");
        System.out.println("\n--- Estimation Results ---");
        System.out.println(result);

        System.out.println("\n--- Calling Asymptotic-like Test (Placeholder/Demo) ---");
        long startTimeAsp = System.currentTimeMillis();
        ThresholdModelResult resultAsymptotic = estimator.estimateParametersAndTestAsymptotic();
        long endTimeAsp = System.currentTimeMillis();
        System.out.println("Asymptotic-like (Placeholder) finished in " + (endTimeAsp - startTimeAsp) + " ms (Note: p-value is illustrative only).");
        System.out.println("\n--- Asymptotic-like (Placeholder) Results ---");
        System.out.println(resultAsymptotic);


        System.out.println("\nTrue params for comparison: b=" + String.format("%.4f", b_true) +
                ", k=" + String.format("%.4f", k_true) +
                ", c=" + String.format("%.4f", c_true) +
                ", d=" + d_true +
                (p_dim > 0 && z_true != null ? ", z=" + Arrays.stream(z_true).mapToObj(val -> String.format("%.4f", val)).collect(Collectors.joining(", ", "[", "]")) : ""));


    }
}