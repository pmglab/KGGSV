package edu.sysu.pmglab.stat;

import cern.colt.matrix.DoubleMatrix2D;
import cern.colt.matrix.impl.DenseDoubleMatrix2D;
import cern.colt.matrix.linalg.Algebra;
import cern.jet.stat.Probability;

import java.util.Arrays;

/**
 * Optimized LinearRegression for GWAS context (Genotype version).
 */
public class LinearRegressionGty {
    public double[] weights;
    public double[] residuals;
    public double[] se;
    public double[] tValues;

    private DoubleMatrix2D beta;
    private double sse;
    private double sst;
    private double[][] x;
    private double[] y;
    private boolean addIntercept = false;
    private double[][] xtx;
    private double[] xty;
    private DoubleMatrix2D xtx_inv;

    public LinearRegressionGty() {
    }

    public LinearRegressionGty(double[][] x, double[] y, boolean addIntercept) {
        this.reset(x, y, addIntercept);
    }

    public double[] getSE() {
        return se;
    }

    public void addIntercept() {
        if (!addIntercept && this.x != null) {
            addIntercept = true;
            double[][] newX = new double[x.length][x[0].length + 1];
            for (int i = 0; i < x.length; i++) {
                newX[i][0] = 1;
                System.arraycopy(x[i], 0, newX[i], 1, x[0].length);
            }
            this.x = newX;
        }
    }

    public void setX(double[][] x) {
        this.x = x;
        if (x == null || x.length == 0 || x[0].length == 0) {
            System.err.println("No independent variables!!!");
            return;
        }
        if (addIntercept && x[0][0] != 1) {
            System.err.println("The first column of X values should be 1 for the intercept when addIntercept is true.");
        }
    }

    public void setY(double[] y) {
        this.y = y;
        if (y == null || y.length == 0) {
            System.err.println("No dependent variables!!!");
        }
    }

    public void reset(double[][] x, double[] y, boolean addIntercept) {
        this.addIntercept = addIntercept;
        if (!addIntercept) {
            this.x = x;
        } else {
            if (x[0].length > 0 && x[0][0] == 1.0) {
                this.x = x;
            } else {
                double[][] newX = new double[x.length][x[0].length + 1];
                for (int i = 0; i < x.length; i++) {
                    newX[i][0] = 1;
                    System.arraycopy(x[i], 0, newX[i], 1, x[0].length);
                }
                this.x = newX;
            }
        }
        this.y = y;
        this.xtx_inv = null;
        this.beta = null;
        this.se = null;
        this.tValues = null;
    }

    public void fit() {
        if (x == null || y == null || x.length != y.length) {
            throw new IllegalArgumentException("Input data is not set correctly or dimensions don't agree.");
        }

        final int n = y.length;
        if (n == 0) return;
        final int p = x[0].length;

        if (this.xtx == null || this.xtx.length != p) {
            this.xtx = new double[p][p];
            this.xty = new double[p];
        }

        for (int i = 0; i < p; i++) {
            Arrays.fill(this.xtx[i], 0.0);
        }
        Arrays.fill(this.xty, 0.0);

        for (int i = 0; i < n; i++) {
            final double[] xi = this.x[i];
            final double yi = this.y[i];
            for (int j = 0; j < p; j++) {
                this.xty[j] += yi * xi[j];
            }
            for (int j = 0; j < p; j++) {
                for (int k = j; k < p; k++) {
                    this.xtx[j][k] += xi[j] * xi[k];
                }
            }
        }

        for (int j = 1; j < p; j++) {
            for (int k = 0; k < j; k++) {
                this.xtx[j][k] = this.xtx[k][j];
            }
        }

        DenseDoubleMatrix2D xtxMatrix = new DenseDoubleMatrix2D(this.xtx);
        for (int i = 0; i < p; i++) {
            xtxMatrix.setQuick(i, i, xtxMatrix.getQuick(i, i) + 1e-6);
        }
        this.xtx_inv = Algebra.DEFAULT.inverse(xtxMatrix);

        this.beta = new DenseDoubleMatrix2D(p, 1);
        for (int i = 0; i < p; i++) {
            double beta_i = 0.0;
            for (int j = 0; j < p; j++) {
                beta_i += this.xtx_inv.getQuick(i, j) * this.xty[j];
            }
            this.beta.setQuick(i, 0, beta_i);
        }

        double sum = 0.0;
        for (double val : y) {
            sum += val;
        }
        double mean = sum / n;
        this.sst = 0.0;
        for (double val : y) {
            double dev = val - mean;
            this.sst += dev * dev;
        }

        this.sse = 0.0;
        if (this.residuals == null || this.residuals.length != n) {
            this.residuals = new double[n];
        }
        for (int i = 0; i < n; i++) {
            double y_hat = 0.0;
            final double[] xi = this.x[i];
            for (int j = 0; j < p; j++) {
                y_hat += beta.getQuick(j, 0) * xi[j];
            }
            double resid = this.y[i] - y_hat;
            this.residuals[i] = resid;
            this.sse += resid * resid;
        }
    }

    public double[] calculateStandardErrors() {
        if (beta == null || xtx_inv == null) {
            throw new IllegalStateException("The 'fit()' method must be called before calculating standard errors.");
        }
        final int n = y.length;
        final int p = x[0].length;
        if (n <= p) {
            this.se = new double[p];
            Arrays.fill(this.se, Double.NaN);
            return this.se;
        }

        final double mse = sse / (n - p);
        if (this.se == null || this.se.length != p) {
            this.se = new double[p];
        }

        final double sqrtMse = Math.sqrt(mse);
        for (int i = 0; i < p; i++) {
            double var_diag = this.xtx_inv.getQuick(i, i);
            this.se[i] = (var_diag < 0) ? Double.NaN : sqrtMse * Math.sqrt(var_diag);
        }
        return this.se;
    }

    public double[] calculateTValues() {
        if (beta == null) {
            throw new IllegalStateException("The 'fit()' method must be called before calculating t-values.");
        }
        if (this.se == null) {
            calculateStandardErrors();
        }
        if (this.tValues == null || this.tValues.length != beta.rows()) {
            this.tValues = new double[beta.rows()];
        }
        for (int i = 0; i < beta.rows(); i++) {
            this.tValues[i] = beta.getQuick(i, 0) / this.se[i];
        }
        return this.tValues;
    }

    public double[] calculatePValues() {
        if (beta == null) {
            throw new IllegalStateException("The 'fit()' method must be called before calculating p-values.");
        }
        final int n = y.length;
        final int p = x[0].length;
        calculateTValues();
        double[] pValues = new double[tValues.length];
        int df = n - p;
        if (df <= 0) {
            Arrays.fill(pValues, Double.NaN);
            return pValues;
        }
        for (int i = 0; i < tValues.length; i++) {
            pValues[i] = 2 * Probability.studentT(df, -Math.abs(tValues[i]));
        }
        return pValues;
    }

    public double[] getResiduals() {
        return residuals;
    }

    public double[] getTValues() {
        return tValues;
    }

    public boolean robustLinearRegression(double[] Y, double[][] X, int iterN, int methodID) {
        weights = new double[Y.length];
        Arrays.fill(weights, 1);
        return robustLinearRegression(Y, X, weights, iterN, methodID);
    }

    public double[] getWeights() {
        return weights;
    }

    public boolean robustLinearRegression(double[] Y, double[][] X, double[] W, int iterN, int methodID) {
        int iterI = 0;
        int size = W.length;
        double MINDIFF = 1e-6;
        double maxDiff, tempDiff;
        double sd;
        double c;
        boolean success = false;
        double[] coef = new double[X[0].length];
        double[] coefSD = new double[X[0].length];
        residuals = new double[Y.length];

        weightedLeastSquaresArray(Y, X, W, coef, coefSD, residuals);
        double[] tmpCoef = new double[X[0].length];
        System.arraycopy(coef, 0, tmpCoef, 0, tmpCoef.length);

        while (iterI < iterN) {
            sd = Summary.stddevNadw(Y, weights);
            switch (methodID) {
                case 2:
                    c = 4.685 * sd;
                    break;
                case 1:
                    c = 1.345 * sd;
                    break;
                default:
                    c = Double.POSITIVE_INFINITY;
                    break;
            }

            for (int i = 0; i < size; i++) {
                switch (methodID) {
                    case 2:
                        if (Math.abs(residuals[i]) <= c) {
                            double term = (residuals[i] / c);
                            term *= term;
                            term = 1 - term;
                            W[i] = term * term;
                        } else {
                            W[i] = 0;
                        }
                        break;
                    case 1:
                        if (Math.abs(residuals[i]) <= c) {
                            W[i] = 1;
                        } else {
                            W[i] = c / Math.abs(residuals[i]);
                        }
                        break;
                    default:
                        W[i] = 1;
                        break;
                }
            }

            weightedLeastSquaresArray(Y, X, W, coef, coefSD, residuals);
            maxDiff = Math.abs(coef[0] - tmpCoef[0]);
            for (int i = 1; i < tmpCoef.length; i++) {
                tempDiff = Math.abs(coef[i] - tmpCoef[i]);
                if (tempDiff > maxDiff) {
                    maxDiff = tempDiff;
                }
            }
            if (maxDiff <= MINDIFF) {
                success = true;
                break;
            }
            System.arraycopy(coef, 0, tmpCoef, 0, tmpCoef.length);
            System.arraycopy(W, 0, weights, 0, W.length);
            iterI++;
        }
        return success;
    }

    public boolean weightedLeastSquaresArray(double[] Y, double[][] X, double[] W, double[] coef, double[] coefSD, double[] residual) {
        int M = Y.length;
        int N = X[0].length;
        int NDF = M - N;
        if (NDF < 1) return false;

        double[][] covar = new double[N][N];
        double[] B = new double[N];
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                covar[i][j] = 0;
                for (int k = 0; k < M; k++) {
                    covar[i][j] += W[k] * X[k][i] * X[k][j];
                }
            }
            B[i] = 0;
            for (int k = 0; k < M; k++) {
                B[i] += W[k] * X[k][i] * Y[k];
            }
        }

        if (!symmetricMatrixInvert(covar)) return false;
        for (int i = 0; i < N; i++) {
            coef[i] = 0;
            for (int j = 0; j < N; j++) {
                coef[i] += covar[i][j] * B[j];
            }
        }

        double RSS = 0;
        for (int k = 0; k < M; k++) {
            double fitY = 0;
            for (int i = 0; i < N; i++) {
                fitY += coef[i] * X[k][i];
            }
            residual[k] = fitY - Y[k];
            RSS += W[k] * residual[k] * residual[k];
        }
        double SSQ = RSS / NDF;
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                covar[i][j] *= SSQ;
            }
            coefSD[i] = Math.sqrt(covar[i][i]);
        }
        return true;
    }

    public boolean symmetricMatrixInvert(double[][] V) {
        int N = V.length;
        double[] t = new double[N];
        double[] Q = new double[N];
        double[] R = new double[N];
        int K = 0;
        for (int M = 0; M < N; M++) R[M] = 1;
        for (int M = 0; M < N; M++) {
            double Big = 0;
            for (int L = 0; L < N; L++) {
                double AB = Math.abs(V[L][L]);
                if ((AB > Big) && (R[L] != 0)) {
                    Big = AB;
                    K = L;
                }
            }
            if (Big == 0) return false;
            R[K] = 0;
            Q[K] = 1 / V[K][K];
            t[K] = 1;
            V[K][K] = 0;
            for (int L = 0; L < N; L++) {
                if (L == K) continue;
                t[L] = V[L][K];
                Q[L] = (R[L] == 0 ? V[L][K] : -V[L][K]) * Q[K];
                V[L][K] = 0;
            }
            for (int L = 0; L < N; L++) {
                for (int J = L; J < N; J++) {
                    V[L][J] += t[L] * Q[J];
                }
            }
        }
        for (int L = 1; L < N; L++) {
            for (int J = 0; J < L; J++) {
                V[J][L] = V[L][J];
            }
        }
        return true;
    }

    public double beta(int j) {
        return beta.get(j, 0);
    }

    public double R2() {
        if (sst == 0) return 1.0;
        return 1.0 - sse / sst;
    }
}
