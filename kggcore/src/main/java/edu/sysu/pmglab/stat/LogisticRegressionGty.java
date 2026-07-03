package edu.sysu.pmglab.stat;

import cern.colt.matrix.DoubleMatrix2D;
import cern.colt.matrix.impl.DenseDoubleMatrix2D;
import cern.colt.matrix.linalg.Algebra;
import cern.colt.matrix.linalg.CholeskyDecomposition;
import cern.jet.stat.Probability;

import java.io.BufferedWriter;
import java.util.Arrays;
import java.util.List;
import java.util.Random;

/**
 * Optimized LogisticRegression for GWAS context (Genotype version).
 * - This class is optimized for the specific data structure in GWAS analysis.
 * - Assumes X matrix structure: [column 0: Intercept=1], [column 1: Genotype={0,1,2}], [column 2+: Covariates].
 * - Optimizations are focused on the iterative fitting process (fitLM5 method).
 * - Avoids redundant multiplications with the intercept column (X[i][0]=1).
 * - Specialized and unrolled loops for small, fixed number of parameters (nP <= 8) to minimize overhead within the most performance-critical loops.
 * - Maintains full interface compatibility with LogisticRegressionO.
 *
 * @author mxli (original), Gemini (gwas-optimized)
 */
public class LogisticRegressionGty {

    int nP;
    int nInd;
    double[] coef;
    DoubleMatrix2D covarianceMatrix;
    double[] Y;
    double[][] X;
    boolean toDebug = false;
    BufferedWriter debugOut;
    double priorCorrectionFactor = 1.0;
    int maxIterTime = 50;
    double tolerateDiff = 1e-5;

    // ====== Reusable buffers for iteration ======
    private double[] bufP;
    private double[] bufV;
    private double[] bufT3;
    private double[] bufTemp;
    private double[] bufNcoef;
    private double[] covUpperBuf;
    private int covUpperDim = -1;
    private int[] covUpperBase;

    private DenseDoubleMatrix2D identityMatrix;
    private static final Algebra ALG = new Algebra();

    // ====== Cached statistics and epoch mechanism ======
    private double[] outVar;
    private double[] outSE;
    private double[] outOR;
    private double[] outZv;
    private double[][] outCI;
    private double[][] outORCI;

    private long covEpoch = 0;
    private long coefEpoch = 0;

    private long varEpoch = -1;
    private long seEpoch = -1;
    private long orEpoch = -1;
    private long zvEpoch = -1;
    private long ciEpoch = -1;
    private long orciEpoch = -1;

    public LogisticRegressionGty() {
        nP = 0;
        nInd = 0;
    }

    public void setCoef(double[] coef) {
        this.coef = coef;
        coefEpoch++;
        orEpoch = zvEpoch = ciEpoch = orciEpoch = -1;
    }

    public LogisticRegressionGty(double[][] X, double[] Y, boolean addIntercept) {
        if (!addIntercept) {
            setX(X);
        } else {
            double[][] newX = new double[X.length][X[0].length + 1];
            for (int i = 0; i < X.length; i++) {
                newX[i][0] = 1;
                System.arraycopy(X[i], 0, newX[i], 1, X[0].length);
            }
            this.X = newX;
        }
        nP = this.X[0].length;
        setY(Y);
    }

    public void addIntercept() {
        double[][] newX = new double[X.length][X[0].length + 1];
        for (int i = 0; i < X.length; i++) {
            newX[i][0] = 1;
            System.arraycopy(X[i], 0, newX[i], 1, X[0].length);
        }
        this.X = newX;
        nP = X[0].length;
        invalidateBuffersOnDimChange();
    }

    private void invalidateBuffersOnDimChange() {
        bufP = null;
        bufV = null;
        bufT3 = null;
        bufTemp = null;
        bufNcoef = null;
        covUpperBuf = null;
        covUpperDim = -1;
        covUpperBase = null;
        outVar = outSE = outOR = outZv = null;
        outCI = outORCI = null;
        identityMatrix = null;
        covarianceMatrix = null;
        varEpoch = seEpoch = orEpoch = zvEpoch = ciEpoch = orciEpoch = -1;
    }

    private void invalidateBuffersOnRowChange() {
        bufP = null;
        bufV = null;
        bufT3 = null;
    }

    public double[][] getX() {
        return X;
    }

    public void setX(double[][] X) {
        this.X = X;
        if (X == null || X.length == 0 || X[0].length == 0) {
            System.err.println("No independent variables!!!");
            return;
        } else {
            // This check ensures our optimization assumption holds
            for (double[] x : X) {
                if (x[0] != 1) {
                    System.err.println("The first column of X values must be 1 to consider the intercept for logistic regression!!!");
                }
            }
        }
        if (this.nP != X[0].length) {
            this.nP = X[0].length;
            invalidateBuffersOnDimChange();
        }
    }

    public double[] getY() {
        return Y;
    }

    public void setY(double[] Y) {
        this.Y = Y;
        if (Y == null || Y.length == 0) {
            System.err.println("No dependent variables!!!");
            return;
        } else {
            for (double v : Y) {
                if (v != 0.0 && v != 1) {
                    System.err.println("Y values must be 0 or 1 for logistic regression!!!");
                }
            }
        }
        if (this.nInd != Y.length) {
            this.nInd = Y.length;
            invalidateBuffersOnRowChange();
        }
    }

    // All other public methods from LogisticRegressionO are kept the same
    public double getPriorCorrectionFactor() {
        return priorCorrectionFactor;
    }

    public void setPriorCorrectionFactor(double priorCorrectionFactor) {
        int caseNum = 0, controlNum = 0;
        for (int i = 0; i < Y.length; i++) {
            if (Y[i] == 0) controlNum++;
            else caseNum++;
        }
        priorCorrectionFactor = priorCorrectionFactor / (1 - priorCorrectionFactor);
        priorCorrectionFactor = caseNum / priorCorrectionFactor / controlNum;
        this.priorCorrectionFactor = priorCorrectionFactor;
    }

    public void setVariables(List<double[]> indivList) {
        int n = indivList.size();
        if (n == 0) return;
        nP = indivList.get(0).length;
        nInd = indivList.size();
        Y = new double[nInd];
        X = new double[nInd][nP];
        for (int i = 0; i < n; i++) {
            double[] cells = indivList.get(i);
            Y[i] = cells[nP - 1];
            X[i][0] = 1;
            System.arraycopy(cells, 0, X[i], 1, nP - 1);
        }
        invalidateBuffersOnDimChange();
    }

    public void standardiseIndependent() {
        double[] xMean = new double[nP];
        double[] xSD = new double[nP];
        for (int i = 0; i < nInd; i++) {
            for (int j = 1; j < nP; j++) {
                xMean[j] += X[i][j];
                xSD[j] += X[i][j] * X[i][j];
            }
        }
        xMean[0] = 0;
        xSD[0] = 1;
        for (int j = 1; j < nP; j++) {
            xMean[j] = xMean[j] / nInd;
            if (nInd > 1) {
                xSD[j] = Math.sqrt(Math.abs(xSD[j] - nInd * xMean[j] * xMean[j]) / (nInd - 1));
            } else {
                xSD[j] = 0;
            }
        }
        for (int i = 0; i < nInd; i++) {
            for (int j = 1; j < nP; j++) {
                if (xSD[j] != 0) {
                    X[i][j] = (X[i][j] - xMean[j]) / xSD[j];
                }
            }
        }
    }


    /**
     * GWAS-Optimized Iteratively Reweighted Least Squares Fitting
     */
     public boolean fitLM5() throws Exception {
        if (Y == null || Y.length == 0) {
            System.err.println("No dependent variables!!!");
            return false;
        }
        final int nInd = Y.length;

        if (X == null || X.length == 0 || X[0].length == 0) {
            System.err.println("No independent variables!!!");
            return false;
        }

        nP = X[0].length;

        // 检查是否有某一列（除了第0列截距）方差为0
        for (int j = 1; j < nP; j++) {
            double min = X[0][j];
            boolean variance = false;
            for (int i = 1; i < nInd; i++) {
                if (X[i][j] != min) {
                    variance = true;
                    break;
                }
            }
            if (!variance) {
                // 如果某列完全是常数，肯定会导致奇异矩阵
                // 可以选择 return false 跳过计算，或者打印警告
                // System.err.println("Column " + j + " has zero variance. Skipping.");
                return false;
            }
        }

        if (coef == null || coef.length != nP) {
            coef = new double[nP];
        } else {
            Arrays.fill(coef, 0.0);
        }

        if (bufP == null || bufP.length < nInd) bufP = new double[nInd];
        if (bufV == null || bufV.length < nInd) bufV = new double[nInd];
        if (bufT3 == null || bufT3.length < nInd) bufT3 = new double[nInd];
        if (bufTemp == null || bufTemp.length != nP) bufTemp = new double[nP];
        if (bufNcoef == null || bufNcoef.length != nP) bufNcoef = new double[nP];

        if (covUpperDim != nP || covUpperBuf == null) {
            covUpperDim = nP;
            covUpperBuf = new double[nP * (nP + 1) / 2];
            covUpperBase = new int[nP];
            int base = 0;
            for (int r = 0; r < nP; r++) {
                covUpperBase[r] = base;
                base += (nP - r);
            }
        }

        if (covarianceMatrix == null || covarianceMatrix.rows() != nP || covarianceMatrix.columns() != nP) {
            covarianceMatrix = new DenseDoubleMatrix2D(nP, nP);
        }

        if (identityMatrix == null || identityMatrix.rows() != nP || identityMatrix.columns() != nP) {
            identityMatrix = new DenseDoubleMatrix2D(nP, nP);
            for (int i = 0; i < nP; i++) {
                identityMatrix.setQuick(i, i, 1.0);
            }
        }

        boolean converge = false;
        int it = 0;

        final boolean smallDim = nP <= 8;
        final double[] localCoef = coef;

        while (!converge) {
            // --- 1) OPTIMIZED: Calculate p and V, leveraging X[i][0]=1 ---
            if (smallDim) {
                for (int i = 0; i < nInd; i++) {
                    final double[] Xi = X[i];
                    double t = localCoef[0]; // Start with intercept, no multiplication by X[i][0]
                    switch (nP) {
                        case 8:
                            t += localCoef[7] * Xi[7];
                        case 7:
                            t += localCoef[6] * Xi[6];
                        case 6:
                            t += localCoef[5] * Xi[5];
                        case 5:
                            t += localCoef[4] * Xi[4];
                        case 4:
                            t += localCoef[3] * Xi[3];
                        case 3:
                            t += localCoef[2] * Xi[2];
                        case 2:
                            t += localCoef[1] * Xi[1]; // Genotype column
                    }
                    double pi = (t >= 0) ? 1.0 / (1.0 + Math.exp(-t)) : Math.exp(t) / (1.0 + Math.exp(t));
                    bufP[i] = pi;
                    bufV[i] = pi * (1.0 - pi);
                }
            } else {
                for (int i = 0; i < nInd; i++) {
                    final double[] Xi = X[i];
                    double t = localCoef[0]; // Start with intercept
                    for (int j = 1; j < nP; j++) t += localCoef[j] * Xi[j];
                    double pi = (t >= 0) ? 1.0 / (1.0 + Math.exp(-t)) : Math.exp(t) / (1.0 + Math.exp(t));
                    bufP[i] = pi;
                    bufV[i] = pi * (1.0 - pi);
                }
            }

            // --- 2) OPTIMIZED: Calculate Xt * V * X, specialized for GWAS structure ---
            Arrays.fill(covUpperBuf, 0.0);
            if (smallDim) {
                for (int i = 0; i < nInd; i++) {
                    final double vi = bufV[i];
                    final double[] Xi = X[i];
                    int base;
                    // Fully unrolled and specialized for each nP
                    switch (nP) {
                        case 8: {
                            final double g = Xi[1], c2 = Xi[2], c3 = Xi[3], c4 = Xi[4], c5 = Xi[5], c6 = Xi[6], c7 = Xi[7];
                            // Intercept row
                            base = covUpperBase[0];
                            covUpperBuf[base] += vi;
                            covUpperBuf[base + 1] += vi * g;
                            covUpperBuf[base + 2] += vi * c2;
                            covUpperBuf[base + 3] += vi * c3;
                            covUpperBuf[base + 4] += vi * c4;
                            covUpperBuf[base + 5] += vi * c5;
                            covUpperBuf[base + 6] += vi * c6;
                            covUpperBuf[base + 7] += vi * c7;
                            // Genotype row
                            base = covUpperBase[1];
                            final double gv = g * vi;
                            covUpperBuf[base] += gv * g;
                            covUpperBuf[base + 1] += gv * c2;
                            covUpperBuf[base + 2] += gv * c3;
                            covUpperBuf[base + 3] += gv * c4;
                            covUpperBuf[base + 4] += gv * c5;
                            covUpperBuf[base + 5] += gv * c6;
                            covUpperBuf[base + 6] += gv * c7;
                            // Covariate rows
                            base = covUpperBase[2];
                            final double c2v = c2 * vi;
                            covUpperBuf[base] += c2v * c2;
                            covUpperBuf[base + 1] += c2v * c3;
                            covUpperBuf[base + 2] += c2v * c4;
                            covUpperBuf[base + 3] += c2v * c5;
                            covUpperBuf[base + 4] += c2v * c6;
                            covUpperBuf[base + 5] += c2v * c7;
                            base = covUpperBase[3];
                            final double c3v = c3 * vi;
                            covUpperBuf[base] += c3v * c3;
                            covUpperBuf[base + 1] += c3v * c4;
                            covUpperBuf[base + 2] += c3v * c5;
                            covUpperBuf[base + 3] += c3v * c6;
                            covUpperBuf[base + 4] += c3v * c7;
                            base = covUpperBase[4];
                            final double c4v = c4 * vi;
                            covUpperBuf[base] += c4v * c4;
                            covUpperBuf[base + 1] += c4v * c5;
                            covUpperBuf[base + 2] += c4v * c6;
                            covUpperBuf[base + 3] += c4v * c7;
                            base = covUpperBase[5];
                            final double c5v = c5 * vi;
                            covUpperBuf[base] += c5v * c5;
                            covUpperBuf[base + 1] += c5v * c6;
                            covUpperBuf[base + 2] += c5v * c7;
                            base = covUpperBase[6];
                            final double c6v = c6 * vi;
                            covUpperBuf[base] += c6v * c6;
                            covUpperBuf[base + 1] += c6v * c7;
                            base = covUpperBase[7];
                            covUpperBuf[base] += c7 * vi * c7;
                            break;
                        }
                        case 7: {
                            final double g = Xi[1], c2 = Xi[2], c3 = Xi[3], c4 = Xi[4], c5 = Xi[5], c6 = Xi[6];
                            base = covUpperBase[0];
                            covUpperBuf[base] += vi;
                            covUpperBuf[base + 1] += vi * g;
                            covUpperBuf[base + 2] += vi * c2;
                            covUpperBuf[base + 3] += vi * c3;
                            covUpperBuf[base + 4] += vi * c4;
                            covUpperBuf[base + 5] += vi * c5;
                            covUpperBuf[base + 6] += vi * c6;
                            base = covUpperBase[1];
                            final double gv = g * vi;
                            covUpperBuf[base] += gv * g;
                            covUpperBuf[base + 1] += gv * c2;
                            covUpperBuf[base + 2] += gv * c3;
                            covUpperBuf[base + 3] += gv * c4;
                            covUpperBuf[base + 4] += gv * c5;
                            covUpperBuf[base + 5] += gv * c6;
                            base = covUpperBase[2];
                            final double c2v = c2 * vi;
                            covUpperBuf[base] += c2v * c2;
                            covUpperBuf[base + 1] += c2v * c3;
                            covUpperBuf[base + 2] += c2v * c4;
                            covUpperBuf[base + 3] += c2v * c5;
                            covUpperBuf[base + 4] += c2v * c6;
                            base = covUpperBase[3];
                            final double c3v = c3 * vi;
                            covUpperBuf[base] += c3v * c3;
                            covUpperBuf[base + 1] += c3v * c4;
                            covUpperBuf[base + 2] += c3v * c5;
                            covUpperBuf[base + 3] += c3v * c6;
                            base = covUpperBase[4];
                            final double c4v = c4 * vi;
                            covUpperBuf[base] += c4v * c4;
                            covUpperBuf[base + 1] += c4v * c5;
                            covUpperBuf[base + 2] += c4v * c6;
                            base = covUpperBase[5];
                            final double c5v = c5 * vi;
                            covUpperBuf[base] += c5v * c5;
                            covUpperBuf[base + 1] += c5v * c6;
                            base = covUpperBase[6];
                            covUpperBuf[base] += c6 * vi * c6;
                            break;
                        }
                        case 6: {
                            final double g = Xi[1], c2 = Xi[2], c3 = Xi[3], c4 = Xi[4], c5 = Xi[5];
                            base = covUpperBase[0];
                            covUpperBuf[base] += vi;
                            covUpperBuf[base + 1] += vi * g;
                            covUpperBuf[base + 2] += vi * c2;
                            covUpperBuf[base + 3] += vi * c3;
                            covUpperBuf[base + 4] += vi * c4;
                            covUpperBuf[base + 5] += vi * c5;
                            base = covUpperBase[1];
                            final double gv = g * vi;
                            covUpperBuf[base] += gv * g;
                            covUpperBuf[base + 1] += gv * c2;
                            covUpperBuf[base + 2] += gv * c3;
                            covUpperBuf[base + 3] += gv * c4;
                            covUpperBuf[base + 4] += gv * c5;
                            base = covUpperBase[2];
                            final double c2v = c2 * vi;
                            covUpperBuf[base] += c2v * c2;
                            covUpperBuf[base + 1] += c2v * c3;
                            covUpperBuf[base + 2] += c2v * c4;
                            covUpperBuf[base + 3] += c2v * c5;
                            base = covUpperBase[3];
                            final double c3v = c3 * vi;
                            covUpperBuf[base] += c3v * c3;
                            covUpperBuf[base + 1] += c3v * c4;
                            covUpperBuf[base + 2] += c3v * c5;
                            base = covUpperBase[4];
                            final double c4v = c4 * vi;
                            covUpperBuf[base] += c4v * c4;
                            covUpperBuf[base + 1] += c4v * c5;
                            base = covUpperBase[5];
                            covUpperBuf[base] += c5 * vi * c5;
                            break;
                        }
                        case 5: {
                            final double g = Xi[1], c2 = Xi[2], c3 = Xi[3], c4 = Xi[4];
                            base = covUpperBase[0];
                            covUpperBuf[base] += vi;
                            covUpperBuf[base + 1] += vi * g;
                            covUpperBuf[base + 2] += vi * c2;
                            covUpperBuf[base + 3] += vi * c3;
                            covUpperBuf[base + 4] += vi * c4;
                            base = covUpperBase[1];
                            final double gv = g * vi;
                            covUpperBuf[base] += gv * g;
                            covUpperBuf[base + 1] += gv * c2;
                            covUpperBuf[base + 2] += gv * c3;
                            covUpperBuf[base + 3] += gv * c4;
                            base = covUpperBase[2];
                            final double c2v = c2 * vi;
                            covUpperBuf[base] += c2v * c2;
                            covUpperBuf[base + 1] += c2v * c3;
                            covUpperBuf[base + 2] += c2v * c4;
                            base = covUpperBase[3];
                            final double c3v = c3 * vi;
                            covUpperBuf[base] += c3v * c3;
                            covUpperBuf[base + 1] += c3v * c4;
                            base = covUpperBase[4];
                            covUpperBuf[base] += c4 * vi * c4;
                            break;
                        }
                        case 4: {
                            final double g = Xi[1], c2 = Xi[2], c3 = Xi[3];
                            base = covUpperBase[0];
                            covUpperBuf[base] += vi;
                            covUpperBuf[base + 1] += vi * g;
                            covUpperBuf[base + 2] += vi * c2;
                            covUpperBuf[base + 3] += vi * c3;
                            base = covUpperBase[1];
                            final double gv = g * vi;
                            covUpperBuf[base] += gv * g;
                            covUpperBuf[base + 1] += gv * c2;
                            covUpperBuf[base + 2] += gv * c3;
                            base = covUpperBase[2];
                            final double c2v = c2 * vi;
                            covUpperBuf[base] += c2v * c2;
                            covUpperBuf[base + 1] += c2v * c3;
                            base = covUpperBase[3];
                            covUpperBuf[base] += c3 * vi * c3;
                            break;
                        }
                        case 3: {
                            final double g = Xi[1], c2 = Xi[2];
                            base = covUpperBase[0];
                            covUpperBuf[base] += vi;
                            covUpperBuf[base + 1] += vi * g;
                            covUpperBuf[base + 2] += vi * c2;
                            base = covUpperBase[1];
                            covUpperBuf[base] += g * vi * g;
                            covUpperBuf[base + 1] += g * vi * c2;
                            base = covUpperBase[2];
                            covUpperBuf[base] += c2 * vi * c2;
                            break;
                        }
                        case 2: {
                            final double g = Xi[1];
                            base = covUpperBase[0];
                            covUpperBuf[base] += vi;
                            covUpperBuf[base + 1] += vi * g;
                            base = covUpperBase[1];
                            covUpperBuf[base] += g * vi * g;
                            break;
                        }
                        case 1: {
                            covUpperBuf[covUpperBase[0]] += vi;
                            break;
                        }
                    }
                }
            } else { // Optimized loops for nP > 8
                for (int i = 0; i < nInd; i++) {
                    final double vi = bufV[i];
                    final double[] Xi = X[i];
                    final double gty = Xi[1];
                    // Row 0 (Intercept)
                    int p = covUpperBase[0];
                    covUpperBuf[p++] += vi; // (0,0)
                    covUpperBuf[p++] += vi * gty; // (0,1)
                    for (int c = 2; c < nP; c++) covUpperBuf[p++] += vi * Xi[c];
                    // Row 1 (Genotype)
                    p = covUpperBase[1];
                    final double gty_vi = gty * vi;
                    covUpperBuf[p++] += gty_vi * gty; // (1,1)
                    for (int c = 2; c < nP; c++) covUpperBuf[p++] += gty_vi * Xi[c];
                    // Rows 2.. (Covariates)
                    for (int r = 2; r < nP; r++) {
                        p = covUpperBase[r];
                        final double xrvi = Xi[r] * vi;
                        for (int c = r; c < nP; c++) covUpperBuf[p++] += xrvi * Xi[c];
                    }
                }
            }

            for (int r = 0; r < nP; r++) {
                int p = covUpperBase[r];
                for (int c = r; c < nP; c++, p++) {
                    double v = covUpperBuf[p];
                    covarianceMatrix.setQuick(r, c, v);
                    if (r != c) covarianceMatrix.setQuick(c, r, v);
                }
            }

            // --- 3) Invert matrix (Cholesky preferred) ---
//            try {
//                CholeskyDecomposition chol = new CholeskyDecomposition(covarianceMatrix);
//                if (chol.isSymmetricPositiveDefinite()) {
//                    covarianceMatrix = chol.solve(identityMatrix);
//                } else {
//                    covarianceMatrix = ALG.inverse(covarianceMatrix);
//                }
//            } catch (Exception e) { // Catch broader exceptions for robustness
//                covarianceMatrix = ALG.inverse(covarianceMatrix);
//            }


            // --- 3) Invert matrix (Robust Implementation) ---
            try {
                // 优先尝试 Cholesky 分解 (速度快，要求正定矩阵)
                CholeskyDecomposition chol = new CholeskyDecomposition(covarianceMatrix);
                if (chol.isSymmetricPositiveDefinite()) {
                    covarianceMatrix = chol.solve(identityMatrix);
                } else {
                    // 如果不是正定，尝试通用求逆
                    covarianceMatrix = ALG.inverse(covarianceMatrix);
                }
            } catch (IllegalArgumentException | ArithmeticException e) {
                // 捕获 "A is singular" 异常
                try {
                    // 补救措施：岭回归策略 (Ridge Regression)
                    // 在对角线元素上加上一个微小的数值 lambda，使矩阵变为非奇异
                    double lambda = 1e-6;
                    for (int k = 0; k < nP; k++) {
                        double val = covarianceMatrix.getQuick(k, k);
                        covarianceMatrix.setQuick(k, k, val + lambda);
                    }
                    // 再次尝试求逆
                    covarianceMatrix = ALG.inverse(covarianceMatrix);
                } catch (Exception ex) {
                    // 如果加了 lambda 依然无法求逆，说明数据质量极差（例如全 0 列）
                    // 直接返回 false，表示该次拟合失败，跳过此位点
                    if (toDebug) {
                        System.err.println("Matrix inversion failed even with ridge correction: " + ex.getMessage());
                    }
                    return false;
                }
            } catch (Exception e) {
                // 其他未知异常，直接视为拟合失败
                return false;
            }


            // --- 4) t3 = Y - p ---
            for (int i = 0; i < nInd; i++) bufT3[i] = Y[i] - bufP[i];

            // --- 5) temp = X^T * t3 ---
            Arrays.fill(bufTemp, 0.0);
            if (smallDim) {
                for (int i = 0; i < nInd; i++) {
                    final double t3i = bufT3[i];
                    final double[] Xi = X[i];
                    switch (nP) {
                        case 8:
                            bufTemp[7] += Xi[7] * t3i;
                        case 7:
                            bufTemp[6] += Xi[6] * t3i;
                        case 6:
                            bufTemp[5] += Xi[5] * t3i;
                        case 5:
                            bufTemp[4] += Xi[4] * t3i;
                        case 4:
                            bufTemp[3] += Xi[3] * t3i;
                        case 3:
                            bufTemp[2] += Xi[2] * t3i;
                        case 2:
                            bufTemp[1] += Xi[1] * t3i;
                        case 1:
                            bufTemp[0] += t3i; // Optimized for X[i][0]=1
                    }
                }
            } else {
                for (int i = 0; i < nInd; i++) {
                    final double t3i = bufT3[i];
                    final double[] Xi = X[i];
                    bufTemp[0] += t3i; // Optimized for X[i][0]=1
                    for (int j = 1; j < nP; j++) bufTemp[j] += Xi[j] * t3i;
                }
            }

            // --- 6) ncoef = (Xt V X)^(-1) * temp ---
            Arrays.fill(bufNcoef, 0.0);
            for (int r = 0; r < nP; r++) {
                double sum = 0.0;
                for (int c = 0; c < nP; c++) sum += covarianceMatrix.getQuick(r, c) * bufTemp[c];
                bufNcoef[r] = sum;
            }

            // --- 7) Update coefficients and check for convergence ---
            double delta = 0.0;
            for (int j = 0; j < nP; j++) {
                double dj = bufNcoef[j];
                delta += Math.abs(dj);
                coef[j] += dj;
            }

            if (delta < tolerateDiff) converge = true;
            if (++it > maxIterTime) return false;
        }

        covEpoch++;
        coefEpoch++;
        varEpoch = seEpoch = orEpoch = zvEpoch = ciEpoch = orciEpoch = -1;
        return true;
    }

    public double getLnLk() {
        double lnlk = 0;
        for (int i = 0; i < nInd; i++) {
            double t = coef[0];
            for (int j = 1; j < nP; j++) t += coef[j] * X[i][j];
            double p = (t >= 0) ? 1.0 / (1.0 + Math.exp(-t)) : (Math.exp(t) / (1.0 + Math.exp(t)));
            lnlk += (Y[i] == 1) ? Math.log(p) : Math.log(1 - p);
        }
        return lnlk;
    }

    public double getModelPValue() throws Exception {
        double pi0 = 0.0;
        for (int i = 0; i < nInd; i++) pi0 += Y[i];
        pi0 = pi0 / nInd;
        double null_LL = nInd * (pi0 * Math.log(pi0 / (1 - pi0)) + Math.log((1 - pi0)));
        double chiSqure = 2 * (getLnLk() - null_LL);
        return Probability.chiSquareComplemented(nP - 1, chiSqure);
    }

    public double[] calcDevianceResiduals() {
        double[] expectedVs = new double[nInd];
        for (int i = 0; i < nInd; i++) {
            double eta = coef[0];
            for (int j = 1; j < coef.length; j++) eta += coef[j] * X[i][j];
            double p = 1.0 / (1.0 + Math.exp(-eta));
            if (Y[i] == 1) {
                expectedVs[i] = Math.sqrt(-2 * Math.log(p));
            } else {
                expectedVs[i] = -Math.sqrt(-2 * Math.log(1 - p));
            }
        }
        return expectedVs;
    }

    public double getCoefPValue(int testParameter) throws Exception {
        double[] var = getVar();
        double se = Math.sqrt(var[testParameter]);
        double Z = coef[testParameter] / se;
        return Probability.chiSquareComplemented(1, Z * Z);
    }

    public double getCoefPValueWithTTest(int testParameter) throws Exception {
        double[] var = getVar();
        double se = Math.sqrt(var[testParameter]);
        double Z = coef[testParameter] / se;
        return 2 * Probability.normal(-Math.abs(Z));
    }

    public double getCoef(int testParameter) throws Exception {
        return coef[testParameter];
    }

    public double getNagelkerkeRSquare() {
        double pi0 = 0.0;
        for (int i = 0; i < nInd; i++) pi0 += Y[i];
        pi0 = pi0 / nInd;
        double null_LL = nInd * (pi0 * Math.log(pi0 / (1 - pi0)) + Math.log((1 - pi0)));
        double r = 1 - Math.pow(Math.exp(null_LL - getLnLk()), 2.0 / nInd);
        r = r / (1 - Math.pow(Math.exp(null_LL), 2.0 / nInd));
        return r;
    }

    // ====== Cached Statistics Getters (Unchanged) ======
    public double[] getVar() {
        if (outVar == null || outVar.length != nP || varEpoch != covEpoch) {
            if (outVar == null || outVar.length != nP) outVar = new double[nP];
            for (int i = 0; i < nP; i++) outVar[i] = covarianceMatrix.getQuick(i, i);
            varEpoch = covEpoch;
            seEpoch = zvEpoch = ciEpoch = orciEpoch = -1;
        }
        return outVar;
    }

    public double[] getSE() {
        if (outSE == null || outSE.length != nP || seEpoch != covEpoch) {
            double[] var = getVar();
            if (outSE == null || outSE.length != nP) outSE = new double[nP];
            for (int i = 0; i < nP; i++) outSE[i] = Math.sqrt(var[i]);
            seEpoch = covEpoch;
            zvEpoch = ciEpoch = orciEpoch = -1;
        }
        return outSE;
    }

    public double[] getOR() {
        if (outOR == null || outOR.length != nP || orEpoch != coefEpoch) {
            if (outOR == null || outOR.length != nP) outOR = new double[nP];
            for (int i = 0; i < nP; i++) outOR[i] = Math.exp(coef[i]);
            orEpoch = coefEpoch;
        }
        return outOR;
    }

    public double[] getZv() {
        if (outZv == null || outZv.length != nP || zvEpoch != Math.max(coefEpoch, covEpoch)) {
            double[] se = getSE();
            if (outZv == null || outZv.length != nP) outZv = new double[nP];
            for (int i = 0; i < nP; i++) outZv[i] = coef[i] / se[i];
            zvEpoch = Math.max(coefEpoch, covEpoch);
        }
        return outZv;
    }

    public double[][] getConfidenceInterval() {
        if (outCI == null || outCI.length != nP || ciEpoch != Math.max(coefEpoch, covEpoch)) {
            double[] se = getSE();
            if (outCI == null || outCI.length != nP) outCI = new double[nP][2];
            for (int i = 0; i < nP; i++) {
                double s = se[i];
                outCI[i][0] = coef[i] - 1.96 * s;
                outCI[i][1] = coef[i] + 1.96 * s;
            }
            ciEpoch = Math.max(coefEpoch, covEpoch);
        }
        return outCI;
    }

    public double[][] getORConfidenceInterval() {
        if (outORCI == null || outORCI.length != nP || orciEpoch != Math.max(coefEpoch, covEpoch)) {
            double[] se = getSE();
            if (outORCI == null || outORCI.length != nP) outORCI = new double[nP][2];
            for (int i = 0; i < nP; i++) {
                double s = se[i];
                outORCI[i][0] = Math.exp(coef[i] - 1.96 * s);
                outORCI[i][1] = Math.exp(coef[i] + 1.96 * s);
            }
            orciEpoch = Math.max(coefEpoch, covEpoch);
        }
        return outORCI;
    }

    public double getGivenProbability(double[] scores) {
        double p = coef[0];
        for (int i = 1; i < coef.length; i++) {
            p += (coef[i] * scores[i]);
        }
        p = 1 + priorCorrectionFactor * Math.exp(-p);
        return 1.0 / p;
    }

    public double[] getCoefs() {
        return coef;
    }

    @Override
    public String toString() {
        // This method remains unchanged
        double[] coef_SE = getSE();
        StringBuilder result = new StringBuilder();
        if (coef == null) {
            return result.append(": No model built yet.").toString();
        }
        result.append("\nCoefficients...\n").append("Variable      Coeff.      td. Error       z value      Pr(>|z|)\n");
        try {
            for (int j = 1; j < nP; j++) {
                result.append(String.format("%8.0f", (float) j));
                result.append(" ").append(String.format("%10.4f", coef[j]));
                result.append(" ").append(String.format("%10.4f", coef_SE[j]));
                result.append(" ").append(String.format("%10.4f", coef[j] / coef_SE[j]));
                result.append(" ").append(String.format("%10.4f", Probability.chiSquareComplemented(1, Math.pow(coef[j] / coef_SE[j], 2))));
                result.append("\n");
            }
            result.append("Intercept ");
            result.append(" ").append(String.format("%10.4f", coef[0]));
            result.append(" ").append(String.format("%10.4f", coef_SE[0]));
            result.append(" ").append(String.format("%10.4f", coef[0] / coef_SE[0]));
            result.append(" ").append(String.format("%10.4f", Probability.chiSquareComplemented(1, Math.pow(coef[0] / coef_SE[0], 2))));
            result.append("\n");
        } catch (Exception ex) {
            ex.printStackTrace();
        }
        result.append("\nOdds Ratios...\n").append("Variable         O.R.\n");
        for (int j = 1; j < nP; j++) {
            result.append(String.format("%8.0f", (float) j));
            double ORc = Math.exp(coef[j]);
            result.append(" ").append((ORc > 1e10) ? "" + ORc : String.format("%12.4f", ORc));
            result.append("\n");
        }
        result.append("Significance of the model with these variable(s) ");
        result.append(" p-value ");
        try {
            result.append(getModelPValue());
        } catch (Exception ex) {
            ex.printStackTrace();
        }
        result.append("\n");
        return result.toString();
    }

    public void reset(double[][] X, double[] Y, boolean addIntercept) {
        nP = 0;
        nInd = 0;
        coef = null;
        covarianceMatrix = null;

        invalidateBuffersOnDimChange();

        if (!addIntercept) {
            setX(X);
        } else {
            double[][] newX = new double[X.length][X[0].length + 1];
            for (int i = 0; i < X.length; i++) {
                newX[i][0] = 1;
                System.arraycopy(X[i], 0, newX[i], 1, X[0].length);
            }
            this.X = newX;
            nP = this.X[0].length;
        }
        setY(Y);
    }

    public void reset() {
        nP = 0;
        nInd = 0;
        coef = null;
        covarianceMatrix = null;
        Y = null;
        X = null;
        invalidateBuffersOnDimChange();
    }

    public static void main(String[] args) throws Exception {
        // Test remains the same
        int nrow = 10000;
        int ncol = 3; // Let's use a small nP, e.g., genotype + 2 covariates (nP=4 with intercept)
        Random random = new Random(1000);

        double[][] X = new double[nrow][ncol];
        double[] Y = new double[nrow];

        for (int i = 0; i < nrow; i++) {
            X[i][0] = random.nextInt(3);
            for (int j = 1; j < ncol; j++) {
                X[i][j] = random.nextDouble();
            }
            Y[i] = random.nextInt(2); // 原代码注释保持
        }

        System.out.println("Testing Optimized LogisticRegressionGty...");
        long l = System.currentTimeMillis();
        LogisticRegressionGty logisticRegression = new LogisticRegressionGty(X, Y, true);
        logisticRegression.fitLM5();
        double[] coefs = logisticRegression.getCoefs();
        double p = logisticRegression.getCoefPValueWithTTest(1); // P-value for genotype

        System.out.println("Fit time: " + (System.currentTimeMillis() - l) + " ms");
        System.out.println("Coefficients: " + Arrays.toString(coefs));
        System.out.println("P-value (Genotype): " + p);
        System.out.println("SE: " + Arrays.toString(logisticRegression.getSE()));
        System.out.println("OR: " + Arrays.toString(logisticRegression.getOR()));
    }
}