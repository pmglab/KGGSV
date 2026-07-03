package edu.sysu.pmglab.stat;

import cern.colt.list.DoubleArrayList;
import cern.colt.matrix.DoubleMatrix2D;
import cern.colt.matrix.impl.DenseDoubleMatrix2D;
import cern.colt.matrix.linalg.Algebra;
import cern.colt.matrix.linalg.CholeskyDecomposition;
import cern.jet.stat.Probability;

import java.io.BufferedWriter;
import java.io.FileWriter;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;


/**
 * @author mxli
 */
public class LogisticRegression {

    int nP;
    int nInd;
    double[] coef;
    //RealMatrix covarianceMatrix;
    DoubleMatrix2D covarianceMatrix;
    double[] Y;
    double[][] X;
    boolean toDebug = false;
    BufferedWriter debugOut;
    double priorCorrectionFactor = 1.0;
    //    int maxIterTime = 100;
    int maxIterTime = 50;
    double tolerateDiff = 1e-5;

    public LogisticRegression() {
        nP = 0;
        nInd = 0;
    }

    public void setCoef(double[] coef) {
        this.coef = coef;
    }

    public void reset(double[][] X, double[] Y, boolean addIntercept) {
        if (!addIntercept) {
            setX(X);
        } else {
            double[][] newX = new double[X.length][X[0].length + 1];
            for (int i = 0; i < X.length; i++) {
                newX[i][0] = 1;  // 设置每行的第一列为1（即截距项）
                // 将原始的x矩阵数据复制到新的矩阵中
                System.arraycopy(X[i], 0, newX[i], 1, X[0].length);
            }
            this.X = newX;
        }
        nP = X[0].length;
        setY(Y);
    }

    // FIXME:LJH_1128
    public LogisticRegression(double[][] X, double[] Y, boolean addIntercept) {
        if (!addIntercept) {
            setX(X);
        } else {
            double[][] newX = new double[X.length][X[0].length + 1];
            for (int i = 0; i < X.length; i++) {
                newX[i][0] = 1;  // 设置每行的第一列为1（即截距项）
                // 将原始的x矩阵数据复制到新的矩阵中
                System.arraycopy(X[i], 0, newX[i], 1, X[0].length);
            }
            this.X = newX;
        }
        nP = X[0].length;
        setY(Y);
    }

    public void addIntercept() {
        double[][] newX = new double[X.length][X[0].length + 1];
        for (int i = 0; i < X.length; i++) {
            newX[i][0] = 1;  // 设置每行的第一列为1（即截距项）
            // 将原始的x矩阵数据复制到新的矩阵中
            System.arraycopy(X[i], 0, newX[i], 1, X[0].length);
        }
        this.X = newX;
        nP = X[0].length;
    }
    // FIXME:LJH_1128

    public void reset() {
        nP = 0;
        nInd = 0;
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
            for (double[] x : X) {
                if (x[0] != 1) {
                    System.err.println("The first column of X values must be 1 to consider the intercept for logistic regression!!!");
                }
            }
        }

        nP = X[0].length;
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
                    System.err.println("Y values must be 0  or 1 for logistic regression!!!");
                }
            }
        }
        nInd = Y.length;
    }

    public double getPriorCorrectionFactor() {
        return priorCorrectionFactor;
    }

    public void setPriorCorrectionFactor(double priorCorrectionFactor) {
        int caseNum = 0, controlNum = 0;
        for (int i = 0; i < Y.length; i++) {
            if (Y[i] == 0) {
                controlNum++;
            } else {
                caseNum++;
            }
        }
        priorCorrectionFactor = priorCorrectionFactor / (1 - priorCorrectionFactor);
        priorCorrectionFactor = caseNum / priorCorrectionFactor / controlNum;
        this.priorCorrectionFactor = priorCorrectionFactor;

    }

    public void setVariables(List<double[]> indivList) {
        int n = indivList.size();
        if (n == 0) {
            return;
        }
        DoubleArrayList tmpY = new DoubleArrayList();
        List<double[]> tmpX = new ArrayList<double[]>();
        int varNum = indivList.get(0).length;
        ////  intercept is in the first column
        nP = varNum;
        nInd = indivList.size();
        Y = new double[nInd];
        X = new double[nInd][nP];

        for (int i = 0; i < n; i++) {
            double[] cells = indivList.get(i);
            Y[i] = cells[varNum - 1];
            X[i][0] = 1;
            System.arraycopy(cells, 0, X[i], 1, varNum - 1);
            //  double[] tmpXRow = new double[nP];
            // tmpXRow[0] = 1.0;
            //  tmpX.add(tmpXRow);
        }

    }

    public void standardiseIndependent() {
        double[] xMean = new double[nP];           // Attribute means
        double[] xSD = new double[nP];           // Attribute stddev's
        Arrays.fill(xMean, 0.0);
        Arrays.fill(xSD, 0.0);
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

        // Normalise input data
        for (int i = 0; i < nInd; i++) {
            for (int j = 1; j < nP; j++) {
                if (xSD[j] != 0) {
                    X[i][j] = (X[i][j] - xMean[j]) / xSD[j];
                }
            }
        }
    }

    /*
    test results by R
    path<-"/home/mxli/data/work/java/kggsnv/debug.txt";

    dat<-read.table(path,sep = "\t");
    result1 <- glm(dat$V1 ~ dat$V2 + dat$V3+ dat$V4+ dat$V5 + dat$V6+dat$V7, family=binomial(logit),trace =TRUE)
    result1 <- glm(dat$V1 ~ dat$V2, family=binomial(logit),trace =TRUE)

    summary(result1)
    1-pchisq(result1$null.deviance-result1$deviance,result1$df.null-result1$df.residual)
     */

    public boolean fitLM0() throws Exception {
        if (Y == null || Y.length == 0) {
            System.err.println("No dependent variables!!!");
            return false;
        }
        nInd = Y.length;

        if (X == null || X.length == 0 || X[0].length == 0) {
            System.err.println("No independent variables!!!");
            return false;
        }

        nP = X[0].length;
        coef = new double[nP];
        Arrays.fill(coef, 0.0);
        //toDebug = true;
        if (toDebug) {
            debugOut = new BufferedWriter(new FileWriter("debug.txt"));
            for (int i = 0; i < nInd; i++) {
                debugOut.write(String.valueOf(Y[i]));
                for (int j = 1; j < nP; j++) {
                    debugOut.write("\t" + X[i][j]);
                }
                debugOut.write('\n');
            }
            debugOut.close();
        }

        ///////////////////////////////////////
        // Newton-Raphson to fit logistic model
        boolean converge = false;
        int it = 0;
        double[] p = new double[nInd];
        double[] V = new double[nInd];

        //covarianceMatrix = new Array2DRowRealMatrix(nP, nP);
        covarianceMatrix = new DenseDoubleMatrix2D(nP, nP);
        double[][] T2 = new double[nP][nInd];
        double[] t3 = new double[nInd];
        double[] ncoef = new double[nP];
        //LUDecomposition solver = null;
        Algebra algebra = new Algebra();
        double delta = 0;
        double sum;
        double t;


        while (!converge) {
            // Determine p and V
            for (int i = 0; i < nInd; i++) {
                t = 0;
                for (int j = 0; j < nP; j++) {
                    t += coef[j] * X[i][j];
                }
                p[i] = 1 / (1 + Math.exp(-t));
                V[i] = p[i] * (1 - p[i]);
            }

            // Update coefficients
            // b <- b +  solve( t(X) %*% V %*% X ) %*% t(X) %*% ( y - p )
            for (int j = 0; j < nP; j++) {
                for (int k = j; k < nP; k++) {
                    sum = 0;
                    for (int i = 0; i < nInd; i++) {
                        sum += X[i][j] * V[i] * X[i][k];
                    }
                    covarianceMatrix.setQuick(j, k, sum);
                    covarianceMatrix.setQuick(k, j, sum);
                    //covarianceMatrix.setEntry(j, k, sum);
                    //covarianceMatrix.setEntry(k, j, sum);
                }
            }
            // System.out.println(covarianceMatrix.toString());
            //solver = new LUDecompositionImpl(covarianceMatrix);
            //covarianceMatrix = solver.getSolver().getInverse();
            covarianceMatrix = algebra.inverse(covarianceMatrix);
            // Resize and set elements to 0
            for (int i = 0; i < nP; i++) {
                Arrays.fill(T2[i], 0.0);
            }
            // note implicit transpose of X
            for (int i = 0; i < nP; i++) {
                for (int j = 0; j < nInd; j++) {
                    for (int k = 0; k < nP; k++) {
                        //T2[i][j] += (covarianceMatrix.getEntry(i, k) * X[j][k]);
                        T2[i][j] += (covarianceMatrix.getQuick(i, k) * X[j][k]);
                    }
                }
            }

            for (int i = 0; i < nInd; i++) {
                t3[i] = Y[i] - p[i];
            }

            Arrays.fill(ncoef, 0.0);
            for (int j = 0; j < nP; j++) {
                for (int i = 0; i < nInd; i++) {
                    ncoef[j] += T2[j][i] * t3[i];
                }
            }

            // Update coefficients, and check for
            // convergence
            delta = 0;
            for (int j = 0; j < nP; j++) {
                delta += Math.abs(ncoef[j]);
                coef[j] += ncoef[j];
            }
            if (delta < tolerateDiff) {
                converge = true;
            }
            // Next iteration
            it++;
            if (it > maxIterTime && !converge) {
                // System.err.println("Iteration over " + maxIterTime + " times, aborted!");
                return false;
            }
            //System.out.println(coef[0] + "\t" + coef[1] + "\t" + coef[2]);
        }

        /*
        /////////////////////////////////////////
        // Obtain covariance matrix of estimates
        // S <- solve( t(X) %*% V %*% X )
        // Transpose X and multiple by diagonal V
        double[][] Xt = new double[nP][nInd];
        for (int i = 0; i < nInd; i++) {
        for (int j = 0; j < nP; j++) {
        Xt[j][i] = X[i][j] * V[i];
        }
        }

        S = multMatrix(Xt, X);
        solver = new LUDecompositionImpl(S);
        S = solver.getSolver().getInverse();
        System.out.print("Std. Error\n");
        for (int j = 0; j < endIndex; j++) {
        System.out.print(Math.sqrt(S.getEntry(j, j)));
        System.out.print("\t");
        }
        System.out.println(Math.sqrt(S.getEntry(endIndex, endIndex)));
         */
        // if ( cluster )      HuberWhite();
        if (toDebug) {
            int endIndex = nP - 1;
            System.out.print("Beta\n");
            for (int j = 0; j < endIndex; j++) {
                System.out.print(coef[j]);
                System.out.print("\t");
            }
            System.out.println(coef[endIndex]);

            System.out.print("Std. Error\n");
            for (int j = 0; j < endIndex; j++) {
                //System.out.print(Math.sqrt(covarianceMatrix.getEntry(j, j)));
                System.out.print(Math.sqrt(covarianceMatrix.getQuick(j, j)));
                System.out.print("\t");
            }
            //System.out.println(Math.sqrt(covarianceMatrix.getEntry(endIndex, endIndex)));
            System.out.println(Math.sqrt(covarianceMatrix.getQuick(endIndex, endIndex)));
            /*
            System.out.print("Sigma\n");
            for (int i = 0; i < nP; i++) {
            for (int j = 0; j < endIndex; j++) {
            System.out.print(S.getEntry(i, j));
            System.out.print("\t");
            }
            System.out.println(S.getEntry(i, endIndex));
            }
             */

            System.out.print(getModelPValue() + "\n");
        }
        return true;
    }


    //optimized by KIMI
    public boolean fitLM() throws Exception {
        if (Y == null || Y.length == 0) {
            System.err.println("No dependent variables!!!");
            return false;
        }
        nInd = Y.length;

        if (X == null || X.length == 0 || X[0].length == 0) {
            System.err.println("No independent variables!!!");
            return false;
        }

        nP = X[0].length;
        coef = new double[nP];
        Arrays.fill(coef, 0.0);

        ///////////////////////////////////////
        // Newton-Raphson to fit logistic model
        boolean converge = false;
        int it = 0;
        double[] p = new double[nInd];
        double[] V = new double[nInd];

        covarianceMatrix = new DenseDoubleMatrix2D(nP, nP);
        double[][] T2 = new double[nP][nInd];
        double[] t3 = new double[nInd];
        double[] ncoef = new double[nP];
        Algebra algebra = new Algebra();
        double delta = 0;
        double sum;
        double t;


        while (!converge) {
            // Determine p and V
            for (int i = 0; i < nInd; i++) {
                t = 0;
                for (int j = 0; j < nP; j++) {
                    t += coef[j] * X[i][j];
                }
                p[i] = 1 / (1 + Math.exp(-t));
                V[i] = p[i] * (1 - p[i]);
            }

            // Update coefficients
            // b <- b +  solve( t(X) %*% V %*% X ) %*% t(X) %*% ( y - p )
            covarianceMatrix.assign(0); // Reset covariance matrix to zero
            for (int j = 0; j < nP; j++) {
                for (int k = j; k < nP; k++) {
                    sum = 0;
                    for (int i = 0; i < nInd; i++) {
                        sum += X[i][j] * V[i] * X[i][k];
                    }
                    covarianceMatrix.setQuick(j, k, sum);
                    if (j != k) {
                        covarianceMatrix.setQuick(k, j, sum);
                    }
                }
            }

            // Inverse of covariance matrix
            DoubleMatrix2D invCovarianceMatrix = algebra.inverse(covarianceMatrix);

            // Compute T2 = invCovarianceMatrix * X^T
            for (int i = 0; i < nP; i++) {
                for (int j = 0; j < nInd; j++) {
                    sum = 0;
                    for (int k = 0; k < nP; k++) {
                        sum += invCovarianceMatrix.getQuick(i, k) * X[j][k];
                    }
                    T2[i][j] = sum;
                }
            }

            // Compute t3 = Y - p
            for (int i = 0; i < nInd; i++) {
                t3[i] = Y[i] - p[i];
            }

            // Compute ncoef = T2 * t3
            for (int j = 0; j < nP; j++) {
                sum = 0;
                for (int i = 0; i < nInd; i++) {
                    sum += T2[j][i] * t3[i];
                }
                ncoef[j] = sum;
            }

            // Update coefficients, and check for convergence
            delta = 0;
            for (int j = 0; j < nP; j++) {
                delta += Math.abs(ncoef[j]);
                coef[j] += ncoef[j];
            }
            if (delta < tolerateDiff) {
                converge = true;
            }

            // Next iteration
            it++;
            if (it > maxIterTime && !converge) {
//                System.err.println("Iteration over " + maxIterTime + " times, aborted!");
                return false;
            }
        }
        return true;
    }


    //optimized by ChatGPT
    public boolean fitLM4() throws Exception {
        if (Y == null || Y.length == 0) {
            System.err.println("No dependent variables!!!");
            return false;
        }
        nInd = Y.length;

        if (X == null || X.length == 0 || X[0].length == 0) {
            System.err.println("No independent variables!!!");
            return false;
        }

        nP = X[0].length;
        coef = new double[nP];
        Arrays.fill(coef, 0.0);

        ///////////////////////////////////////
        // Newton-Raphson to fit logistic model
        boolean converge = false;
        int it = 0;
        double[] p = new double[nInd];
        double[] V = new double[nInd];

        covarianceMatrix = new DenseDoubleMatrix2D(nP, nP);
        double[][] T2 = new double[nP][nInd];
        double[] t3 = new double[nInd];
        double[] ncoef = new double[nP];
        Algebra algebra = new Algebra();
        double delta = 0;
        double sum;
        double t;


        // Precompute X^T * X for use in all iterations (no need to recompute every time)
        double[][] XT = new double[nP][nInd];
        for (int i = 0; i < nP; i++) {
            for (int j = 0; j < nInd; j++) {
                XT[i][j] = X[j][i];
            }
        }

        while (!converge) {
            // Determine p and V
            for (int i = 0; i < nInd; i++) {
                t = 0;
                for (int j = 0; j < nP; j++) {
                    t += coef[j] * X[i][j];
                }
                p[i] = 1 / (1 + Math.exp(-t));
                V[i] = p[i] * (1 - p[i]);
            }

            // Update covariance matrix (X^T * V * X)
            for (int j = 0; j < nP; j++) {
                for (int k = j; k < nP; k++) {
                    sum = 0;
                    for (int i = 0; i < nInd; i++) {
                        sum += XT[j][i] * V[i] * X[i][k];
                    }
                    covarianceMatrix.setQuick(j, k, sum);
                    covarianceMatrix.setQuick(k, j, sum);
                }
            }

            // Inverse of covariance matrix
            covarianceMatrix = algebra.inverse(covarianceMatrix);

            // Precompute T2 = covarianceMatrix * X
            for (int i = 0; i < nP; i++) {
                Arrays.fill(T2[i], 0.0);
            }
            for (int i = 0; i < nP; i++) {
                for (int j = 0; j < nInd; j++) {
                    for (int k = 0; k < nP; k++) {
                        T2[i][j] += covarianceMatrix.getQuick(i, k) * X[j][k];
                    }
                }
            }

            // Calculate ncoef
            for (int i = 0; i < nInd; i++) {
                t3[i] = Y[i] - p[i];
            }

            Arrays.fill(ncoef, 0.0);
            for (int j = 0; j < nP; j++) {
                for (int i = 0; i < nInd; i++) {
                    ncoef[j] += T2[j][i] * t3[i];
                }
            }

            // Update coefficients and check for convergence
            delta = 0;
            for (int j = 0; j < nP; j++) {
                delta += Math.abs(ncoef[j]);
                coef[j] += ncoef[j];
            }
            if (delta < tolerateDiff) {
                converge = true;
            }

            // Next iteration
            it++;
            if (it > maxIterTime && !converge) {
                return false;
            }
        }

        return true;
    }

    //Generated by DeepSeek; it is faster only when sample size and dimension is large
    public boolean fitLM5() {
        if (Y == null || Y.length == 0) {
            System.err.println("No dependent variables!!!");
            return false;
        }
        int nInd = Y.length;

        if (X == null || X.length == 0 || X[0].length == 0) {
            System.err.println("No independent variables!!!");
            return false;
        }

        nP = X[0].length;
        coef = new double[nP];
        Arrays.fill(coef, 0.0);

        boolean converge = false;
        int it = 0;
        double[] p = new double[nInd];
        double[] V = new double[nInd];

        covarianceMatrix = new DenseDoubleMatrix2D(nP, nP);
        double[] t3 = new double[nInd];
        double[] ncoef = new double[nP];
        Algebra algebra = new Algebra();
        double delta;
//        DenseDoubleMatrix2D identityMatrix = new DenseDoubleMatrix2D(nP, nP);
//        identityMatrix.assign(0); // 将所有元素初始化为0
//        for (int i = 0; i < nP; i++) {
//            identityMatrix.setQuick(i, i, 1); // 将对角线元素设置为1
//        }

        while (!converge) {
            // Compute p and V
            for (int i = 0; i < nInd; i++) {
                double t = 0.0;
                for (int j = 0; j < nP; j++) {
                    t += coef[j] * X[i][j];
                }
                p[i] = 1.0 / (1.0 + Math.exp(-t));
                V[i] = p[i] * (1.0 - p[i]);
            }

            // Update covariance matrix X^T * V * X
            covarianceMatrix.assign(0.0); // Reset matrix
            for (int i = 0; i < nInd; i++) {
                final double vi = V[i];
                final double[] Xi = X[i];
                for (int j = 0; j < nP; j++) {
                    final double xj = Xi[j] * vi;
                    for (int k = j; k < nP; k++) {
                        final double val = xj * Xi[k];
                        covarianceMatrix.setQuick(j, k, covarianceMatrix.getQuick(j, k) + val);
                        if (j != k) {
                            covarianceMatrix.setQuick(k, j, covarianceMatrix.getQuick(k, j) + val);
                        }
                    }
                }
            }

            // Compute inverse using Cholesky decomposition if possible
            try {
                CholeskyDecomposition chol = new CholeskyDecomposition(covarianceMatrix);
                DenseDoubleMatrix2D identityMatrix = new DenseDoubleMatrix2D(nP, nP);
                identityMatrix.assign(0); // 将所有元素初始化为0
                for (int i = 0; i < nP; i++) {
                    identityMatrix.setQuick(i, i, 1); // 将对角线元素设置为1
                }
                covarianceMatrix = chol.solve(identityMatrix);

//                if (chol.isSymmetricPositiveDefinite()) {
//                    DenseDoubleMatrix2D identityMatrix = new DenseDoubleMatrix2D(nP, nP);
//                    identityMatrix.assign(0); // 将所有元素初始化为0
//                    for (int i = 0; i < nP; i++) {
//                        identityMatrix.setQuick(i, i, 1); // 将对角线元素设置为1
//                    }
//                    covarianceMatrix = (DenseDoubleMatrix2D) chol.solve(identityMatrix);
//                } else {
//                    covarianceMatrix = (DenseDoubleMatrix2D) algebra.inverse(covarianceMatrix);
//                }
            } catch (IllegalArgumentException e) {
                covarianceMatrix = algebra.inverse(covarianceMatrix);
            }

            // Compute t3 = Y - p
            for (int i = 0; i < nInd; i++) {
                t3[i] = Y[i] - p[i];
            }

            // Compute temp = X^T * t3
            double[] temp = new double[nP];
            Arrays.fill(temp, 0.0);
            for (int i = 0; i < nInd; i++) {
                final double t3_i = t3[i];
                final double[] Xi = X[i];
                for (int j = 0; j < nP; j++) {
                    temp[j] += Xi[j] * t3_i;
                }
            }

            // Compute ncoef = covarianceMatrix * temp
            Arrays.fill(ncoef, 0.0);
            for (int i = 0; i < nP; i++) {
                for (int k = 0; k < nP; k++) {
                    ncoef[i] += covarianceMatrix.getQuick(i, k) * temp[k];
                }
            }

            // Update coefficients and check convergence
            delta = 0.0;
            for (int j = 0; j < nP; j++) {
                delta += Math.abs(ncoef[j]);
                coef[j] += ncoef[j];
            }
            if (delta < tolerateDiff) {
                converge = true;
            }
            if (++it > maxIterTime) {
                return false;
            }
        }
        return true;
    }

    public double getLnLk() {
        // Return  sample log-likelihood
        // We assume the model is fit, and all Y's are either 0 or 1
        double lnlk = 0;
        for (int i = 0; i < nInd; i++) {
            double t = 0;
            for (int j = 0; j < nP; j++) {
                t += coef[j] * X[i][j];
            }
            lnlk += ((Y[i] == 1) ? Math.log(1 / (1 + Math.exp(-t))) : Math.log(1 - (1 / (1 + Math.exp(-t)))));
        }
        return lnlk;
    }

    public double getModelPValue() throws Exception {
        // Return p value of the overall model
        // We assume the model is fit, and all Y's are either 0 or 1
        double pi0 = 0.0;   //frequency of classes
        for (int i = 0; i < nInd; i++) {
            pi0 = pi0 + Y[i];
        }
        pi0 = pi0 / nInd;

        //Log-likelihood with constant in the model; Otherwise it is null_LL =totWeights*ln(0.5)=-0.6931472totWeights
        double null_LL = nInd * (pi0 * Math.log(pi0 / (1 - pi0)) + Math.log((1 - pi0)));

        double chiSqure = 2 * (getLnLk() - null_LL);
        double pValue = 1;
        pValue = Probability.chiSquareComplemented(nP - 1, chiSqure);

        /*
        System.out.println("null -2LL "+(-2*null_LL));
        System.out.println("alter -2LL "+(-2*getLnLk()));
        System.out.println("df "+(nP - 1));
        System.out.println("chiSqure "+(chiSqure));
         *
         */
        return pValue;
    }

    public double[] calcDevianceResiduals() {
        double[] expectedVs = new double[nInd];
        double pi0 = 0.0;   //frequency of classes
        for (int i = 0; i < nInd; i++) {
            expectedVs[i] = coef[0];
            for (int j = 1; j < coef.length; j++) {
                expectedVs[i] += coef[j] * X[i][j];
            }
            expectedVs[i] = Math.exp(expectedVs[i]);
            expectedVs[i] = expectedVs[i] / (1 + expectedVs[i]);
            //https://stats.stackexchange.com/questions/1432/what-do-the-residuals-in-a-logistic-regression-mean
            if (Y[i] == 1) {
                expectedVs[i] = Math.sqrt(-2 * Math.log(expectedVs[i]));
            } else if (Y[i] == 0) {
                expectedVs[i] = -Math.sqrt(-2 * Math.log(1 - expectedVs[i]));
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
        //approximate by normal
        return 2 * Probability.normal(-Math.abs(Z));
    }

    public double getCoef(int testParameter) throws Exception {
        return coef[testParameter];
    }

    public double getNagelkerkeRSquare() {
        double pi0 = 0.0;   //frequency of classes
        for (int i = 0; i < nInd; i++) {
            pi0 = pi0 + Y[i];
        }
        pi0 = pi0 / nInd;

        //Log-likelihood with constant in the model; Otherwise it is null_LL =totWeights*ln(0.5)=-0.6931472totWeights
        double null_LL = nInd * (pi0 * Math.log(pi0 / (1 - pi0)) + Math.log((1 - pi0)));
        //Nagelkerke R squre
        double r = 1 - Math.pow(Math.exp(null_LL - getLnLk()), 2.0 / nInd);
        r = r / (1 - Math.pow(Math.exp(null_LL), 2.0 / nInd));
        return r;
    }

    public double[] getVar() {
        double[] var = new double[nP];
        for (int i = 0; i < nP; i++) {
            //var[i] = covarianceMatrix.getEntry(i, i);
            var[i] = covarianceMatrix.getQuick(i, i);
        }
        return var;
    }

    public double[] getOR() {
        double[] OR = new double[nP];
        for (int i = 0; i < nP; i++) {
            //var[i] = covarianceMatrix.getEntry(i, i);
            OR[i] = Math.exp(coef[i]);
        }
        return OR;
    }

    public double[] getZv() {
        double[] Zv = new double[nP];
        double[] sd = getSE();
        for (int i = 0; i < nP; i++) {
            Zv[i] = coef[i] / sd[i];
        }
        return Zv;
    }

    public double[][] getConfidenceInterval() {
        double[][] confidenceInterval = new double[nP][2];
        double[] SDs = getSE();
        double sd, upper, lower;
        for (int i = 0; i < nP; i++) {
            sd = SDs[i];
            upper = coef[i] + 1.96 * sd;
            lower = coef[i] - 1.96 * sd;
            confidenceInterval[i][0] = lower;
            confidenceInterval[i][1] = upper;
        }
        return confidenceInterval;
    }

    public double[][] getORConfidenceInterval() {
        double[][] confidenceInterval = new double[nP][2];
        double[] SDs = getSE();
        double sd, upper, lower;
        for (int i = 0; i < nP; i++) {
            sd = SDs[i];
            lower = Math.exp(coef[i] - 1.96 * sd);
            upper = Math.exp(coef[i] + 1.96 * sd);
            confidenceInterval[i][0] = lower;
            confidenceInterval[i][1] = upper;
        }
        return confidenceInterval;
    }

    // FIXME:LJH_1128
    public double getGivenProbability(double[] scores) {
        double p = coef[0];
        for (int i = 1; i < coef.length; i++) {
            p += (coef[i] * scores[i]);
        }

        p = 1 + priorCorrectionFactor * Math.exp(-p);

        return 1.0 / p;
    }

    public double[] getSE() {
        double[] var = new double[nP];
        for (int i = 0; i < nP; i++) {
            //var[i] = Math.sqrt(covarianceMatrix.getEntry(i, i));
            var[i] = Math.sqrt(covarianceMatrix.getQuick(i, i));
        }
        return var;
    }

    public double[] getCoefs() {
        return coef;
    }

    /**
     * Gets a string describing the classifier.
     *
     * @return a string describing the classifer built.
     */
    @Override
    public String toString() {
        double[] coef_SE = getSE();
        int df = nP;
        StringBuffer result = new StringBuffer();
        if (coef == null) {
            return result.append(": No model built yet.").toString();
        }

        result.append("\nCoefficients...\n" + "Variable      Coeff.      td. Error       z value      Pr(>|z|)\n");

        try {
            for (int j = 1; j < nP; j++) {
                result.append(String.format("%8.0f", (float) j));
                result.append(" " + String.format("%10.4f", coef[j]));
                result.append(" " + String.format("%10.4f", coef_SE[j]));
                result.append(" " + String.format("%10.4f", coef[j] / coef_SE[j]));
                result.append(" " + String.format("%10.4f", Probability.chiSquareComplemented(1, Math.pow(coef[j] / coef_SE[j], 2))));
                result.append("\n");
            }

            result.append("Intercept ");

            result.append(" " + String.format("%10.4f", coef[0]));
            result.append(" " + String.format("%10.4f", coef_SE[0]));
            result.append(" " + String.format("%10.4f", coef[0] / coef_SE[0]));
            result.append(" " + String.format("%10.4f", Probability.chiSquareComplemented(1, Math.pow(coef[0] / coef_SE[0], 2))));

            result.append("\n");
        } catch (Exception ex) {
            ex.printStackTrace();
        }
        result.append("\nOdds Ratios...\n" + "Variable         O.R.\n");
        for (int j = 1; j < nP; j++) {
            result.append(String.format("%8.0f", (float) j));

            double ORc = Math.exp(coef[j]);
            result.append(" " + ((ORc > 1e10) ? "" + ORc : String.format("%12.4f", ORc)));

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

    public static void main(String[] args) throws Exception {

        int nrow = 10000;
        int ncol = 10;
        Random random = new Random(1000);

        double[][] X = new double[nrow][ncol];
        double[] Y = new double[nrow];

        for (int i = 0; i < nrow; i++) {
            for (int j = 0; j < ncol; j++) {
                X[i][j] = random.nextDouble();
            }
            // Y[i] = random.nextInt(0, 2);
        }

        double[] coef;
        double p;
        long l = System.currentTimeMillis();
        LogisticRegression logisticRegression = new LogisticRegression(X, Y, true);
        logisticRegression.fitLM0();
        coef = logisticRegression.getCoefs();
        p = logisticRegression.getCoefPValueWithTTest(1);
        System.out.println(Arrays.toString(coef));
        System.out.println(p);
        System.out.println(Arrays.toString(logisticRegression.getSE()));
        System.out.println(Arrays.toString(logisticRegression.getOR()));
        System.out.println(Arrays.deepToString(logisticRegression.getORConfidenceInterval()));
        System.out.println(System.currentTimeMillis() - l);

        l = System.currentTimeMillis();
        logisticRegression = new LogisticRegression(X, Y, true);
        logisticRegression.fitLM4();
        coef = logisticRegression.getCoefs();
        p = logisticRegression.getCoefPValueWithTTest(1);
        System.out.println(Arrays.toString(coef));
        System.out.println(p);
        System.out.println(Arrays.toString(logisticRegression.getSE()));
        System.out.println(Arrays.toString(logisticRegression.getOR()));
        System.out.println(Arrays.deepToString(logisticRegression.getORConfidenceInterval()));
        System.out.println(System.currentTimeMillis() - l);

        System.out.println("\n----------------------------");
        l = System.currentTimeMillis();
        logisticRegression = new LogisticRegression(X, Y, true);
        logisticRegression.fitLM5();
        coef = logisticRegression.getCoefs();
        p = logisticRegression.getCoefPValueWithTTest(1);
        System.out.println(Arrays.toString(coef));
        System.out.println(p);
        System.out.println(Arrays.toString(logisticRegression.getSE()));
        System.out.println(Arrays.toString(logisticRegression.getOR()));
        System.out.println(Arrays.deepToString(logisticRegression.getORConfidenceInterval()));
        System.out.println(System.currentTimeMillis() - l);


    }
}
