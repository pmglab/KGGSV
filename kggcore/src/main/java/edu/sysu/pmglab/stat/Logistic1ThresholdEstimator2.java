package edu.sysu.pmglab.stat;

import edu.sysu.pmglab.container.list.DList;
import org.apache.commons.math3.distribution.ChiSquaredDistribution;
import org.apache.commons.math3.distribution.NormalDistribution;
import org.apache.commons.math3.random.RandomDataGenerator;
import org.apache.commons.math3.stat.descriptive.DescriptiveStatistics;
import org.ejml.data.SingularMatrixException;
import org.ejml.simple.SimpleMatrix;

import java.util.*;
import java.util.concurrent.Callable;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.stream.Collectors;


public class Logistic1ThresholdEstimator2 {

    public static class ThresholdModelResult {
        public double b_hat = Double.NaN;
        public double k_hat = Double.NaN;
        public double[] z_hat;
        public int d_hat = -1;
        public double logLikelihood = Double.NEGATIVE_INFINITY;
        public double k_stdErr = Double.NaN;
        public double k_tStat = Double.NaN;
        public double pValueK = Double.NaN;
        public double pValueK_NormalFit = Double.NaN;

        @Override
        public String toString() {
            String z_hat_str = "N/A";
            if (z_hat != null && z_hat.length > 0)
                z_hat_str = Arrays.stream(z_hat).mapToObj(val -> String.format("%.4f", val)).collect(Collectors.joining(", "));
            return "ThresholdModelResult{\n" +
                    "b_hat=" + String.format("%.4f", b_hat) + ", \nk_hat=" + String.format("%.4f", k_hat) +
                    ", \nz_hat=[" + z_hat_str + "]" +
                    ", \nd_hat=" + d_hat + ", \nlogLikelihood=" + String.format("%.4f", logLikelihood) +
                    ", \nk_stdErr=" + String.format("%.4f", k_stdErr) + ", \nk_tStat=" + String.format("%.4f", k_tStat) +
                    ", \npValueK (Bootstrap)=" + (Double.isNaN(pValueK) ? "NaN" : String.format("%.4f", pValueK)) + "\n" +
                    ", \npValueK (Normal Fit)=" + (Double.isNaN(pValueK_NormalFit) ? "NaN" : String.format("%.6e", pValueK_NormalFit)) + "\n}";
        }
    }

    private static class ModelFitDetails {
        public double b_hat = Double.NaN;
        public double k_hat = Double.NaN;
        public double[] z_hat;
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

    private final int[] y_int_orig;
    private final int[] X_scalar_orig;
    private final double[][] Z_orig;
    private final int N;
    private final int p;

    private double tauMinProportion = 0.10;
    private int numBootstrapReplications = 199;
    private final int MAX_ITER_LOGISTIC = 25;
    private final double CONVERGENCE_TOL_LOGISTIC = 1e-6;

    public Logistic1ThresholdEstimator2(int[] y, int[] X_scalar_param, double[][] Z_param) {
        this.y_int_orig = y.clone();
        this.N = y.length;

        if (X_scalar_param.length != N) throw new IllegalArgumentException("X_scalar length mismatch with Y");
        this.X_scalar_orig = X_scalar_param.clone();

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

    public void setTauMinProportion(double tau) {
        this.tauMinProportion = tau;
    }

    public void setNumBootstrapReplications(int num) {
        this.numBootstrapReplications = num;
    }

    private List<Integer> createDGrid(int[] x_values) {
        if (x_values == null || x_values.length == 0) return Collections.emptyList();
        Set<Integer> uniqueXSet = new TreeSet<>();
        for (int val : x_values) {
            uniqueXSet.add(val);
        }
        if (uniqueXSet.isEmpty()) return Collections.singletonList(0);
        List<Integer> d_grid = DList.init();
        int minX = ((TreeSet<Integer>) uniqueXSet).first();
        int maxX = ((TreeSet<Integer>) uniqueXSet).last();
        for (int d = minX; d <= maxX + 1; d++) {
            d_grid.add(d);
        }
        return d_grid;
    }

    /**
     * Efficiently computes the X'WX matrix using EJML.
     * @param X_full The design matrix (SimpleMatrix).
     * @param weights The diagonal elements of the W matrix.
     * @return The resulting X'WX matrix (SimpleMatrix).
     */
    private SimpleMatrix computeXtWX_Optimized(SimpleMatrix X_full, double[] weights) {
        int nObs = X_full.numRows();
        int numCoeffs = X_full.numCols();
        double[][] XtWX_data = new double[numCoeffs][numCoeffs];

        // Access underlying array for speed. This is a reference, not a copy.
        double[] xData = X_full.getDDRM().getData();

        // Exploit symmetry of the resulting matrix.
        for (int i = 0; i < numCoeffs; i++) {
            for (int j = i; j < numCoeffs; j++) {
                double sum = 0.0;
                for (int k = 0; k < nObs; k++) {
                    // X_full is stored in row-major order, so index is row * numCols + col
                    sum += xData[k * numCoeffs + i] * xData[k * numCoeffs + j] * weights[k];
                }
                XtWX_data[i][j] = sum;
                if (i != j) {
                    XtWX_data[j][i] = sum;
                }
            }
        }
        return new SimpleMatrix(XtWX_data);
    }

    /**
     * Core logistic regression routine implemented with EJML.
     */
    private LogisticRegressionResult performLogisticRegression(
            double[][] designMatrix, int[] yResponse, double[] initialBetaArray) {

        int nObs = yResponse.length;
        int numPredictors = (designMatrix != null && nObs > 0 && designMatrix[0] != null) ? designMatrix[0].length : 0;
        int numCoeffs = 1 + numPredictors;
        LogisticRegressionResult result = new LogisticRegressionResult();
        result.stdErrors = new double[numCoeffs];

        SimpleMatrix X_full = new SimpleMatrix(nObs, numCoeffs);
        for (int i = 0; i < nObs; i++) {
            X_full.set(i, 0, 1.0); // Intercept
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
        for (int i=0; i < nObs; i++) yResponseDouble[i] = yResponse[i];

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
                result.logLikelihood = Double.NEGATIVE_INFINITY;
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
                double lp = finalLP.get(i, 0);
                double prob;
                if (lp > 35) prob = 1.0 - 1e-15;
                else if (lp < -35) prob = 1e-15;
                else prob = 1.0 / (1.0 + Math.exp(-lp));

                probabilities[i] = prob;
                if (yResponse[i] == 1) {
                    ll += Math.log(prob);
                } else {
                    ll += Math.log(1.0 - prob);
                }
            }
            result.logLikelihood = ll;

            try {
                for (int i = 0; i < nObs; i++) {
                    double pi = probabilities[i];
                    double weight = pi * (1.0 - pi);
                    diagonalWeights[i] = Math.max(weight, 1e-10);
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
        } else {
            result.logLikelihood = Double.NEGATIVE_INFINITY;
            Arrays.fill(result.stdErrors, Double.NaN);
        }
        return result;
    }

    private ModelFitDetails estimateParametersInternalLogistic(int[] currentY, boolean isBootstrapRun) {
        List<Integer> d_grid = createDGrid(this.X_scalar_orig);
        ModelFitDetails overallBestFit = new ModelFitDetails();
        int numRegressorsExcludingIntercept = 1 + this.p;
        if (d_grid.isEmpty()) {
            return overallBestFit;
        }

        double[][] designMatrixForLogit = new double[this.N][numRegressorsExcludingIntercept];
        if (this.p > 0 && this.Z_orig != null) {
            for (int i = 0; i < this.N; i++) {
                if (this.Z_orig[i] != null) {
                    System.arraycopy(this.Z_orig[i], 0, designMatrixForLogit[i], 1, this.p);
                }
            }
        }

        int availableProcessors = Runtime.getRuntime().availableProcessors();
        int innerThreads;
        if (isBootstrapRun) {
            innerThreads = 1;
        } else {
            innerThreads = Math.max(1, availableProcessors - 1);
            if (d_grid.size() < innerThreads * 2) {
                innerThreads = Math.max(1, d_grid.size() / 2);
            }
        }
        if (d_grid.size() < 5) innerThreads = 1;

        if (innerThreads > 1) {
            ExecutorService dExecutor = Executors.newFixedThreadPool(innerThreads);
            DList<Future<ModelFitDetails>> dFutures = DList.init();
            for (final int d_candidate : d_grid) {
                Callable<ModelFitDetails> dTask = () -> {
                    double[][] localDesignMatrix = new double[this.N][];
                    for(int i = 0; i < this.N; i++) {
                        localDesignMatrix[i] = designMatrixForLogit[i].clone();
                    }

                    ModelFitDetails fitForThisD = new ModelFitDetails();
                    fitForThisD.d_hat = d_candidate;

                    int countRegime1 = 0;
                    for (int i = 0; i < this.N; i++) {
                        int D_val = (this.X_scalar_orig[i] >= d_candidate) ? 1 : 0;
                        localDesignMatrix[i][0] = D_val;
                        if (D_val == 1) countRegime1++;
                    }

                    int countRegime0 = this.N - countRegime1;
                    if (isBootstrapRun) {
                        if (countRegime0 < 1 || countRegime1 < 1) return fitForThisD;
                    } else {
                        if (countRegime0 < this.N * tauMinProportion || countRegime1 < this.N * tauMinProportion)
                            return fitForThisD;
                    }

                    LogisticRegressionResult fit = performLogisticRegression(localDesignMatrix, currentY, null);

                    if (fit != null && fit.converged) {
                        fitForThisD.logLikelihood = fit.logLikelihood;
                        fitForThisD.b_hat = fit.coefficients[0];
                        fitForThisD.k_hat = fit.coefficients[1];
                        if (this.p > 0) {
                            fitForThisD.z_hat = new double[this.p];
                            System.arraycopy(fit.coefficients, 2, fitForThisD.z_hat, 0, this.p);
                        } else {
                            fitForThisD.z_hat = new double[0];
                        }
                        if (fit.stdErrors != null && fit.stdErrors.length > 1) {
                            fitForThisD.k_stdErr = fit.stdErrors[1];
                            if (!Double.isNaN(fitForThisD.k_stdErr) && fitForThisD.k_stdErr > 1e-9) {
                                fitForThisD.k_tStat = fitForThisD.k_hat / fitForThisD.k_stdErr;
                            }
                        }
                    }
                    return fitForThisD;
                };
                dFutures.add(dExecutor.submit(dTask));
            }
            dExecutor.shutdown();
            try {
                for (Future<ModelFitDetails> future : dFutures) {
                    ModelFitDetails fitFromTask = future.get();
                    if (fitFromTask != null && fitFromTask.logLikelihood > overallBestFit.logLikelihood) {
                        overallBestFit = fitFromTask;
                    }
                }
            } catch (Exception e) {
                System.err.println("Error during parallel d_grid search: " + e.getMessage());
                e.printStackTrace();
            }
        } else {
            double[] lastBeta = null;
            for (int d_candidate : d_grid) {
                int countRegime1 = 0;
                for (int i = 0; i < this.N; i++) {
                    int D_val = (this.X_scalar_orig[i] >= d_candidate) ? 1 : 0;
                    designMatrixForLogit[i][0] = D_val;
                    if (D_val == 1) countRegime1++;
                }

                int countRegime0 = this.N - countRegime1;
                if (isBootstrapRun) {
                    if (countRegime0 < 1 || countRegime1 < 1) continue;
                } else {
                    if (countRegime0 < this.N * tauMinProportion || countRegime1 < this.N * tauMinProportion) continue;
                }

                LogisticRegressionResult fit = performLogisticRegression(designMatrixForLogit, currentY, lastBeta);

                if (fit != null && fit.converged) {
                    lastBeta = fit.coefficients;
                    if (fit.logLikelihood > overallBestFit.logLikelihood) {
                        overallBestFit.logLikelihood = fit.logLikelihood;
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
                            if (!Double.isNaN(overallBestFit.k_stdErr) && overallBestFit.k_stdErr > 1e-9) {
                                overallBestFit.k_tStat = overallBestFit.k_hat / overallBestFit.k_stdErr;
                            }
                        }
                    }
                } else {
                    lastBeta = null;
                }
            }
        }
        return overallBestFit;
    }

    public ThresholdModelResult estimateParametersAndTestTwoStage(double screeningAlpha, int randSeed) {
        ModelFitDetails initialFit = estimateParametersInternalLogistic(this.y_int_orig, false);
        ThresholdModelResult finalResult = new ThresholdModelResult();
        if (initialFit.logLikelihood == Double.NEGATIVE_INFINITY || Double.isNaN(initialFit.k_hat)) {
            System.err.println("Stage 1: Initial fit failed. Skipping Bootstrap.");
            finalResult.logLikelihood = initialFit.logLikelihood;
            finalResult.pValueK = Double.NaN;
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
        finalResult.logLikelihood = initialFit.logLikelihood;
        finalResult.k_stdErr = initialFit.k_stdErr;
        finalResult.k_tStat = initialFit.k_tStat;

        double nominalPValue = 1.0;
        if (!Double.isNaN(finalResult.k_tStat) && !Double.isNaN(finalResult.k_stdErr) && finalResult.k_stdErr > 1e-12) {
            double waldStat = Math.pow(finalResult.k_tStat, 2);
            ChiSquaredDistribution chi2Dist = new ChiSquaredDistribution(1);
            nominalPValue = 1.0 - chi2Dist.cumulativeProbability(waldStat);
            System.out.println("  Stage 1: Nominal (screening) Wald p-value: " + String.format("%.4e", nominalPValue));
        } else {
            System.out.println("  Stage 1: Could not calculate nominal Wald p-value (k_tStat or k_stdErr is NaN/problematic).");
        }

        finalResult.pValueK = nominalPValue;

        if (nominalPValue < screeningAlpha && this.numBootstrapReplications > 0) {
            System.out.println("  Stage 1 p-value < " + screeningAlpha + ". Proceeding to Bootstrap confirmation (" + this.numBootstrapReplications + " reps).");

            ModelFitDetails h0Fit = estimateH0Logistic(this.y_int_orig);
            if (Double.isNaN(h0Fit.b_hat)) {
                System.err.println("Stage 2: H0 fit failed for Bootstrap. Bootstrap p-value will be NaN.");
                return finalResult;
            }

            final double final_b0_hat_H0 = h0Fit.b_hat;
            final double[] final_z0_hat_H0 = (h0Fit.z_hat != null) ? h0Fit.z_hat.clone() : new double[0];
            List<Double> bootstrap_t_stats = Collections.synchronizedList(DList.init());

            int numThreads = Math.max(1, Runtime.getRuntime().availableProcessors() - 1);
            ExecutorService bootstrapExecutor = Executors.newFixedThreadPool(numThreads);
            DList<Future<Double>> futures = DList.init();
            RandomDataGenerator outerRandomGen = new RandomDataGenerator();
            outerRandomGen.reSeed(randSeed);
            final long[] seeds = new long[this.numBootstrapReplications];
            for (int b = 0; b < this.numBootstrapReplications; b++) {
                seeds[b] = outerRandomGen.nextLong(Long.MIN_VALUE, Long.MAX_VALUE);
            }
            for (int b = 0; b < this.numBootstrapReplications; b++) {
                final int finalB = b;
                Callable<Double> task = () -> {
                    RandomDataGenerator localRandomGen = new RandomDataGenerator();
                    localRandomGen.reSeed(seeds[finalB]);
                    int[] y_boot = new int[N];
                    for (int i = 0; i < N; i++) {
                        double linearPredictorH0 = final_b0_hat_H0;
                        if (this.p > 0 && final_z0_hat_H0.length > 0 && this.Z_orig[i] != null) {
                            for (int j = 0; j < this.p; j++) {
                                linearPredictorH0 += this.Z_orig[i][j] * final_z0_hat_H0[j];
                            }
                        }
                        double prob_y1 = 1.0 / (1.0 + Math.exp(-linearPredictorH0));
                        y_boot[i] = (localRandomGen.nextUniform(0, 1) < prob_y1) ? 1 : 0;
                    }
                    ModelFitDetails bootFit = estimateParametersInternalLogistic(y_boot, true);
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
                System.err.println("Stage 2: Error during Bootstrap execution: " + e.getMessage());
                e.printStackTrace();
                finalResult.pValueK = Double.NaN;
                return finalResult;
            }

            if (this.numBootstrapReplications > 0 && successfulBootstraps < this.numBootstrapReplications * 0.8) {
                System.err.println("Stage 2: Warning - High Bootstrap failure rate (" + successfulBootstraps + "/" + this.numBootstrapReplications + ").");
            }

            if (Double.isNaN(finalResult.k_tStat) || bootstrap_t_stats.isEmpty()) {
                finalResult.pValueK = Double.NaN;
            } else {
                long countExceeding = bootstrap_t_stats.stream().filter(t_b -> Math.abs(t_b) >= Math.abs(finalResult.k_tStat)).count();
                finalResult.pValueK = (double) (countExceeding + 1.0) / (bootstrap_t_stats.size() + 1.0);
                System.out.println("  Stage 2: Bootstrap p-value: " + String.format("%.4f", finalResult.pValueK));

                DescriptiveStatistics stats = new DescriptiveStatistics();
                for (double t_b : bootstrap_t_stats) stats.addValue(t_b);
                double mean_t_boot = stats.getMean();
                double std_t_boot = stats.getStandardDeviation();
                if (std_t_boot > 1e-9) {
                    NormalDistribution normalDist = new NormalDistribution(mean_t_boot, std_t_boot);
                    // Two-tailed p-value from normal approximation
                    double pValNormal = 2 * (1 - normalDist.cumulativeProbability(Math.abs(finalResult.k_tStat - mean_t_boot) + mean_t_boot));
                    finalResult.pValueK_NormalFit = pValNormal;
                    System.out.println("  Stage 2: Bootstrap t_stats details: N_boot_samples=" + stats.getN() + ", Mean=" + String.format("%.4f", mean_t_boot) + ", StdDev=" + String.format("%.4f", std_t_boot));
                    System.out.println("  Stage 2: Bootstrap p-value (Normal Fit): " + String.format("%.6e", finalResult.pValueK_NormalFit));
                } else {
                    System.out.println("  Stage 2: StdDev of bootstrap t_stats too small for Normal fit.");
                }
            }
        } else if (this.numBootstrapReplications > 0) {
            System.out.println("  Stage 1 p-value >= " + screeningAlpha + ". Skipping Bootstrap confirmation.");
        } else {
            System.out.println("  Bootstrap skipped as numBootstrapReplications is 0. pValue is nominal.");
        }

        return finalResult;
    }

    private ModelFitDetails estimateH0Logistic(int[] yData) {
        ModelFitDetails h0FitDetails = new ModelFitDetails();
        double[][] designMatrixForH0;
        if (this.p > 0 && this.Z_orig != null) {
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
            } else {
                h0FitDetails.z_hat = new double[0];
            }
            h0FitDetails.logLikelihood = h0LogitRes.logLikelihood;
        } else {
            h0FitDetails.b_hat = Double.NaN;
        }
        return h0FitDetails;
    }

    public static void main(String[] args) {
        int N_samples = 2000;
        int p_dim = 4;
        int maxXValue = 100;

        RandomDataGenerator rng = new RandomDataGenerator();
        rng.reSeed(20025);

        int[] y_data_int = new int[N_samples];
        int[] X_data_scalar = new int[N_samples];
        double[][] Z_data = (p_dim > 0) ? new double[N_samples][p_dim] : null;

        double b_true = -0.5;
        double k_true = 1.0;
        int d_true = 10;
        double[] z_true = null;
        if (p_dim > 0) {
            z_true = new double[]{1.0, -0.5,1,5};
        }

        System.out.println("--- Generating Simplified Logistic Test Data ---");
        System.out.println("N=" + N_samples + ", p=" + p_dim + ", X range up to " + maxXValue);
        System.out.println("True params: b=" + b_true + ", k=" + k_true + ", d_true=" + d_true +
                (p_dim > 0 && z_true != null ? ", z=" + Arrays.toString(z_true) : ""));

        for (int i = 0; i < N_samples; i++) {
            X_data_scalar[i] = rng.nextInt(0, maxXValue);
            if (p_dim > 0 && Z_data != null) for (int j = 0; j < p_dim; j++) Z_data[i][j] = rng.nextUniform(-1, 1);
            int I_val = (X_data_scalar[i] >= d_true) ? 1 : 0;
            double W_i = b_true + k_true * I_val;
            if (p_dim > 0 && Z_data[i] != null && z_true != null) {
                for (int j = 0; j < p_dim; j++) W_i += Z_data[i][j] * z_true[j];
            }
            double prob_y1 = 1.0 / (1.0 + Math.exp(-W_i));
            y_data_int[i] = (rng.nextUniform(0, 1) < prob_y1) ? 1 : 0;
        }

        // Use the new class
        Logistic1ThresholdEstimator2 estimator =
                new Logistic1ThresholdEstimator2(y_data_int, X_data_scalar, Z_data);

        estimator.setTauMinProportion(0.05);
        estimator.setNumBootstrapReplications(9999);
        double screeningAlpha = 0.05;

        System.out.println("\n--- Starting Simplified Logistic Threshold Estimation (Two-Stage, EJML version) ---");
        System.out.println("Settings: tau=" + estimator.tauMinProportion +
                ", numBootstrap (for Stage 2)=" + estimator.numBootstrapReplications +
                ", MAX_ITER_LOGISTIC=" + estimator.MAX_ITER_LOGISTIC +
                ", Screening Alpha=" + screeningAlpha);

        long startTime = System.currentTimeMillis();
        ThresholdModelResult result = estimator.estimateParametersAndTestTwoStage(screeningAlpha, 1000);
        long endTime = System.currentTimeMillis();

        System.out.println("Simplified Logistic Estimation (Two-Stage, EJML version) finished in " + (endTime - startTime) + " ms.");
        System.out.println("\n--- Simplified Logistic Estimation Results (Two-Stage, EJML version) ---");
        System.out.println(result);

        System.out.println("True params for comparison: b=" + String.format("%.4f", b_true) +
                ", k=" + String.format("%.4f", k_true) +
                ", d_true=" + d_true +
                (p_dim > 0 && z_true != null ? ", z=" + Arrays.stream(z_true).mapToObj(val -> String.format("%.4f", val)).collect(Collectors.joining(", ", "[", "]")) : ""));
    }
}