package edu.sysu.pmglab.stat;

import cern.colt.matrix.DoubleMatrix2D;
import cern.colt.matrix.impl.DenseDoubleMatrix2D;
import cern.colt.matrix.linalg.Algebra;
import cern.colt.matrix.linalg.QRDecomposition;
import cern.jet.stat.Probability;

import java.util.Arrays;

public class LinearRegression {
    private DoubleMatrix2D beta;  // regression coefficients
    private double sse;         // sum of squared
    private double sst;         // sum of squared
    double[] weights;  //
    double[] residuals;
    double[] se;
    double[] tValues;

    public LinearRegression() {

    }

    public double[] getSE() {
        return se;
    }

    // FIXME:LJH_1128
    double[][] x;
    double[] y;
    boolean addIntercept = false;

    public void addIntercept() {
        if (!addIntercept) {
            addIntercept = true;
            double[][] newX = new double[x.length][x[0].length + 1];
            for (int i = 0; i < x.length; i++) {
                newX[i][0] = 1;  // 设置每行的第一列为1（即截距项）
                // 将原始的x矩阵数据复制到新的矩阵中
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
        } else {
            for (double[] xx : x) {
                if (xx[0] != 1) {
                    System.err.println("The first column of X values must be 1 to consider the intercept for logistic regression!!!");
                }
            }
        }
    }

    public void setY(double[] y) {
        this.y = y;
        if (y == null || y.length == 0) {
            System.err.println("No dependent variables!!!");
            return;
        } else {
            for (double v : y) {
                if (v != 0.0 && v != 1) {
                    System.err.println("Y values must be 0  or 1 for logistic regression!!!");
                }
            }
        }
    }

    public void reset(double[][] x, double[] y, boolean addIntercept) {
        this.addIntercept = addIntercept;
        if (!addIntercept) {
            this.x = x;
        } else {
            double[][] newX = new double[x.length][x[0].length + 1];
            for (int i = 0; i < x.length; i++) {
                newX[i][0] = 1;  // 设置每行的第一列为1（即截距项）
                // 将原始的x矩阵数据复制到新的矩阵中
                System.arraycopy(x[i], 0, newX[i], 1, x[0].length);
            }
            this.x = newX;
        }
        this.y = y;
    }

    public LinearRegression(double[][] x, double[] y, boolean addIntercept) {
        this.addIntercept = addIntercept;
        if (!addIntercept) {
            this.x = x;
        } else {
            double[][] newX = new double[x.length][x[0].length + 1];
            for (int i = 0; i < x.length; i++) {
                newX[i][0] = 1;  // 设置每行的第一列为1（即截距项）
                // 将原始的x矩阵数据复制到新的矩阵中
                System.arraycopy(x[i], 0, newX[i], 1, x[0].length);
            }
            this.x = newX;
        }
        this.y = y;
    }

    public void fit() {
        // 验证输入
        if (x.length != y.length) {
            throw new IllegalArgumentException("Matrix dimensions don't agree");
        }

        int n = y.length; // 样本数
        int p = x[0].length; // 特征数

        // 复用矩阵对象
        DoubleMatrix2D matrixX = new DenseDoubleMatrix2D(x);
        DoubleMatrix2D matrixY = new DenseDoubleMatrix2D(n, 1);

        // 直接填充 matrixY
        for (int i = 0; i < n; i++) {
            matrixY.setQuick(i, 0, y[i]);
        }

        // 使用 QR 分解求解最小二乘
        QRDecomposition qr = new QRDecomposition(matrixX);
        beta = qr.solve(matrixY);

        // 计算 y 的均值和总平方和（SST）
        double sum = 0.0;
        for (double yi : y) {
            sum += yi;
        }
        double mean = sum / n;
        sst = 0.0;
        for (double yi : y) {
            double dev = yi - mean;
            sst += dev * dev;
        }

        // 计算残差和误差平方和（SSE）
        DoubleMatrix2D residuals = matrixX.zMult(beta, null, 1.0, 0.0, false, false); // 修正 zMult 调用
        sse = 0.0;
        for (int i = 0; i < n; i++) {
            double resid = y[i] - residuals.getQuick(i, 0);
            sse += resid * resid;
        }
    }

    public double[] calculateStandardErrors() {
        int n = y.length; // 样本数
        int p = x[0].length; // 特征数

        // 计算残差的均方误差（MSE）
        double mse = sse / (n - p);

        // 重用 Algebra 实例（假设类级别可复用）
        Algebra algebra = Algebra.DEFAULT;

        // 计算 (X^T X)^-1
        DoubleMatrix2D matrixX = new DenseDoubleMatrix2D(x);
        DoubleMatrix2D xTX = matrixX.viewDice().zMult(matrixX, null);

        // 添加正则化（Tikhonov 正则化，λ=1e-6）
        for (int i = 0; i < p; i++) {
            xTX.setQuick(i, i, xTX.getQuick(i, i) + 1e-6);
        }

        // 使用 Cholesky 分解替代直接求逆
        DoubleMatrix2D xTX_inv = algebra.inverse(xTX);

        // 计算标准误差
        double[] standardErrors = new double[p];
        double sqrtMse = Math.sqrt(mse); // 提前计算 sqrt(mse)
        for (int i = 0; i < p; i++) {
            standardErrors[i] = sqrtMse * Math.sqrt(xTX_inv.getQuick(i, i));
        }

        return standardErrors;
    }

    // 计算t值
    public double[] calculateTValues() {
        se = calculateStandardErrors();
        tValues = new double[beta.rows()];
        for (int i = 0; i < beta.rows(); i++) {
            tValues[i] = beta.getQuick(i, 0) / se[i];
        }
        return tValues;
    }

    public double[] getTValues() {
        return tValues;
    }

    // 计算p值
    // FIXME:LJH_1128
    public double[] calculatePValues() {
        int n = y.length; // 样本数
        int p = x[0].length; // 特征数
        tValues = calculateTValues();
        double[] pValues = new double[tValues.length];
        for (int i = 0; i < tValues.length; i++) {
            // 双尾检验
            pValues[i] = 2 * (1 - Probability.studentT(n - p, Math.abs(tValues[i])));
        }
        return pValues;
    }

    public double[] getResiduals() {
        return residuals;
    }

    public boolean robustLinearRegression(double[] Y, double[][] X, int iterN, int methodID) {
        weights = new double[Y.length];
        Arrays.fill(weights, 1);
        return robustLinearRegression(Y, X, weights, iterN, methodID);

    }

    public double[] getWeights() {
        return weights;
    }

    //https://onlinecourses.science.psu.edu/stat501/node/353
    public boolean weightedRobustLinearRegression(double[] Y, double[][] X, double[] iniWeights, int iterN, int methodID) {
        int iterI = 0;
        int size = iniWeights.length;
        double MINDIFF = 1e-6;
        double maxDiff = 0, tempDiff;
        double sd = Summary.sd(Y);
        double c = 1.345 * sd;
        if (methodID == 2) {
            c = 4.685 * sd;
        }
        boolean success = false;
        double[] coef = new double[X[0].length];
        double[] coefSD = new double[X[0].length];
        residuals = new double[Y.length];

        weightedLeastSquaresArray(Y, X, iniWeights, coef, coefSD, residuals);
        double[] tmpCoef = new double[X[0].length];
        weights = new double[iniWeights.length];
        System.arraycopy(coef, 0, tmpCoef, 0, tmpCoef.length);
        System.arraycopy(iniWeights, 0, weights, 0, weights.length);
        while (iterI < iterN) {
            sd = Summary.stddevNadw(residuals, weights);
            if (sd == 0) {
                break;
            }
            switch (methodID) {
                case 2:
                    c = 4.685 * sd;
                    break;
                case 1:
                    c = 1.345 * sd;
                    break;
            }

            for (int i = 0; i < size; i++) {
                switch (methodID) {
                    case 2:
                        if (Math.abs(residuals[i]) <= c) {
                            weights[i] = (residuals[i] / c);
                            weights[i] = weights[i] * weights[i];
                            weights[i] = 1 - weights[i];
                            weights[i] = weights[i] * weights[i];
                        } else {
                            weights[i] = 0;
                        }
                        break;
                    case 1:
                        if (Math.abs(residuals[i]) <= c) {
                            weights[i] = 1;
                        } else {
                            weights[i] = c / Math.abs(residuals[i]);
                        }
                        break;
                    default:
                        weights[i] = 1;
                        break;
                }
                weights[i] = weights[i] * iniWeights[i];
            }
            weightedLeastSquaresArray(Y, X, weights, coef, coefSD, residuals);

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
            iterI++;
        }
        return success;
    }

    //https://onlinecourses.science.psu.edu/stat501/node/353
    public boolean robustLinearRegression(double[] Y, double[][] X, double[] W, int iterN, int methodID) {

        int iterI = 0;
        int size = W.length;
        double MINDIFF = 1e-6;
        double maxDiff = 0, tempDiff;
        double sd = Summary.sd(Y);
        double c = 1.345 * sd;
        //Bisquare
        if (methodID == 2) {
            c = 4.685 * sd;
        }
        boolean success = false;
        double[] coef = new double[X[0].length];     // Coefficients
        double[] coefSD = new double[X[0].length];    // Std Error of coefficients
        residuals = new double[Y.length];            // Residual values of Y


        weightedLeastSquaresArray(Y, X, W, coef, coefSD, residuals);
        weights = new double[size];
        System.arraycopy(W, 0, weights, 0, size);
        double[] tmpCoef = new double[X[0].length];
        System.arraycopy(coef, 0, tmpCoef, 0, tmpCoef.length);
        while (iterI < iterN) {
            sd = Summary.stddevNadw(residuals, weights);
            switch (methodID) {
                case 2:
                    c = 4.685 * sd;
                    break;
                case 1:
                    c = 1.345 * sd;
                    break;
            }

            for (int i = 0; i < size; i++) {
                switch (methodID) {
                    case 2:
                        if (Math.abs(residuals[i]) <= c) {
                            W[i] = (residuals[i] / c);
                            W[i] = W[i] * W[i];
                            W[i] = 1 - W[i];
                            W[i] = W[i] * W[i];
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
                //System.out.println(coef[i]);
            }
            //System.out.println();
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
        // Y[j]   = j-th observed data point
        // X[i,j] = j-th value of the i-th independent varialble
        // W[j]   = j-th weight value
        double RYSQ;            // Multiple correlation coefficient
        double SDV;             // Standard deviation of errors
        double FReg;            // Fisher F statistic for regression
        double[] fitY;         // Calculated values of Y

        double[][] covar;            // Least squares and var/covar matrix


        int M = Y.length;             // M = Number of data points
        int N = X[0].length;         // N = Number of linear terms
        int NDF = M - N;              // Degrees of freedom
        fitY = new double[M];

        // If not enough data, don't attempt regression
        if (NDF < 1) {
            return false;
        }
        covar = new double[N][N];

        double[] B = new double[N];   // Vector for LSQ

        // Clear the matrices to start out
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                covar[i][j] = 0;
            }
        }

        // Form Least Squares Matrix
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                covar[i][j] = 0;
                for (int k = 0; k < M; k++) {
                    covar[i][j] = covar[i][j] + W[k] * X[k][i] * X[k][j];
                }
            }
            B[i] = 0;
            for (int k = 0; k < M; k++) {
                B[i] = B[i] + W[k] * X[k][i] * Y[k];
            }
        }
        // V now contains the raw least squares matrix
        if (!symmetricMatrixInvert(covar)) {
            return false;
        }
        // V now contains the inverted least square matrix
        // Matrix multpily to get coefficients C = VB
        for (int i = 0; i < N; i++) {
            coef[i] = 0;
            for (int j = 0; j < N; j++) {
                coef[i] = coef[i] + covar[i][j] * B[j];
            }
        }

        // Calculate statistics
        double TSS = 0;
        double RSS = 0;
        double YBAR = 0;
        double WSUM = 0;
        for (int k = 0; k < M; k++) {
            YBAR = YBAR + W[k] * Y[k];
            WSUM = WSUM + W[k];
        }
        YBAR = YBAR / WSUM;
        for (int k = 0; k < M; k++) {
            fitY[k] = 0;
            for (int i = 0; i < N; i++) {
                fitY[k] = fitY[k] + coef[i] * X[k][i];
            }
            residual[k] = fitY[k] - Y[k];
            TSS = TSS + W[k] * (Y[k] - YBAR) * (Y[k] - YBAR);
            RSS = RSS + W[k] * residual[k] * residual[k];
        }
        double SSQ = RSS / NDF;
        RYSQ = 1 - RSS / TSS;
        FReg = 9999999;
        if (RYSQ < 0.9999999) {
            FReg = RYSQ / (1 - RYSQ) * NDF / (N - 1);
        }
        SDV = Math.sqrt(SSQ);

        // Calculate var-covar matrix and std error of coefficients
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                covar[i][j] = covar[i][j] * SSQ;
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
        double AB;
        int K, L, M;

        // Invert a symetric matrix in V
        for (M = 0; M < N; M++) {
            R[M] = 1;
        }
        K = 0;
        for (M = 0; M < N; M++) {
            double Big = 0;
            for (L = 0; L < N; L++) {
                AB = Math.abs(V[L][L]);
                if ((AB > Big) && (R[L] != 0)) {
                    Big = AB;
                    K = L;
                }
            }
            if (Big == 0) {
                return false;
            }
            R[K] = 0;
            Q[K] = 1 / V[K][K];
            t[K] = 1;
            V[K][K] = 0;
            if (K != 0) {
                for (L = 0; L < K; L++) {
                    t[L] = V[L][K];
                    if (R[L] == 0) {
                        Q[L] = V[L][K] * Q[K];
                    } else {
                        Q[L] = -V[L][K] * Q[K];
                    }
                    V[L][K] = 0;
                }
            }
            if ((K + 1) < N) {
                for (L = K + 1; L < N; L++) {
                    if (R[L] != 0) {
                        t[L] = V[K][L];
                    } else {
                        t[L] = -V[K][L];
                    }
                    Q[L] = -V[K][L] * Q[K];
                    V[K][L] = 0;
                }
            }
            for (L = 0; L < N; L++) {
                for (K = L; K < N; K++) {
                    V[L][K] = V[L][K] + t[L] * Q[K];
                }
            }
        }
        M = N;
        L = N - 1;
        for (K = 1; K < N; K++) {
            M = M - 1;
            L = L - 1;
            for (int J = 0; J <= L; J++) {
                V[M][J] = V[J][M];
            }
        }
        return true;
    }


    /**
     * Returns the least squares estimate of &beta;<sub><em>j</em></sub>.
     *
     * @param j the index
     * @return the estimate of &beta;<sub><em>j</em></sub>
     */
    public double beta(int j) {
        return beta.get(j, 0);
    }

    /**
     * Returns the coefficient of determination <em>R</em><sup>2</sup>.
     *
     * @return the coefficient of determination <em>R</em><sup>2</sup>,
     * which is a real number between 0 and 1
     */
    public double R2() {
        return 1.0 - sse / sst;
    }

    /**
     * Unit tests the {@code MultipleLinearRegression} data type.
     *
     * @param args the program-line arguments
     */
    public static void main(String[] args) {
        double[][] x = {{1, 10, 4343},
                {1, 20, 4356},
                {1, 40, 123},
                {1, 80, 14343},
                {1, 160, 2567},
                {1, 200, 1321}};
        double[] y = {243, 483, 508, 1503, 1764, 2129};
        LinearRegression regression = new LinearRegression(x, y, false);
        regression.fit();
        double p = regression.calculatePValues()[1];
        double[] tValues = regression.calculateTValues();
        double[] se = regression.getSE();
        System.out.printf("%.2f + %.2f beta1 + %.2f beta2  (R^2 = %.2f)\n",
                regression.beta(0), regression.beta(1), regression.beta(2), regression.R2());
        for (int i = 0; i < tValues.length; i++) {
            System.out.println(tValues[i] + "__" + se[i]);
        }
        System.out.println(p);
    }

}
