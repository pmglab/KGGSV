package edu.sysu.pmglab.stat;

import cern.jet.stat.Probability;
import org.ejml.data.DMatrixRMaj;
import org.ejml.dense.row.CommonOps_DDRM;
import org.ejml.dense.row.factory.LinearSolverFactory_DDRM;
import org.ejml.interfaces.linsol.LinearSolverDense;

import java.util.Arrays;

/**
 * 使用预计算策略高效执行线性回归 GWAS。
 * <p>
 * 零模型在 {@link #preCalculate(double[], double[][])} 中一次性拟合；每条 SNP 检验走
 * 原生数组运算（避免 EJML 在 p×n 大矩阵上的逐 SNP 开销）。
 */
public class LinearRegressionGtyFast {

    private boolean isPreCalculated;
    private int nSamples;
    private int nCovars;
    private double residualVariance;

    /** X'，形状 p×n，行优先连续，热路径按行做点积。 */
    private double[][] covT;
    private double[][] invXtXArray;
    private double[] residualsData;

    private double[] gData;
    private double[] term2Vec;
    private double[] tempVec;

    /** 多 SNP 批量检验时惰性构建的 EJML 视图。 */
    private DMatrixRMaj residualsMatrix;
    private DMatrixRMaj invXtXMatrix;
    private DMatrixRMaj xCovTMatrix;

    public LinearRegressionGtyFast() {
        this.isPreCalculated = false;
    }

    public boolean isPreCalculated() {
        return isPreCalculated;
    }

    public void preCalculate(double[] yPhenotype, double[][] covariates) {
        this.nSamples = yPhenotype.length;
        if (nSamples == 0) {
            throw new IllegalArgumentException("表型数据不能为空。");
        }

        this.covT = buildCovTranspose(covariates, nSamples);
        this.nCovars = covT.length;

        double[][] xtx = new double[nCovars][nCovars];
        for (int j = 0; j < nCovars; j++) {
            final double[] rowJ = covT[j];
            for (int k = j; k < nCovars; k++) {
                final double[] rowK = covT[k];
                double sum = 0.0;
                for (int i = 0; i < nSamples; i++) {
                    if (Double.isNaN(yPhenotype[i])) {
                        continue;
                    }
                    sum += rowJ[i] * rowK[i];
                }
                xtx[j][k] = sum;
                xtx[k][j] = sum;
            }
        }

        this.invXtXArray = invertSymmetricMatrix(xtx, nCovars);

        double[] xty = new double[nCovars];
        for (int j = 0; j < nCovars; j++) {
            final double[] rowJ = covT[j];
            double sum = 0.0;
            for (int i = 0; i < nSamples; i++) {
                if (Double.isNaN(yPhenotype[i])) {
                    continue;
                }
                sum += rowJ[i] * yPhenotype[i];
            }
            xty[j] = sum;
        }

        double[] betaNull = new double[nCovars];
        for (int j = 0; j < nCovars; j++) {
            double sum = 0.0;
            final double[] invRow = invXtXArray[j];
            for (int k = 0; k < nCovars; k++) {
                sum += invRow[k] * xty[k];
            }
            betaNull[j] = sum;
        }

        this.residualsData = new double[nSamples];
        double rss = 0.0;
        int nValid = 0;
        for (int i = 0; i < nSamples; i++) {
            if (Double.isNaN(yPhenotype[i])) {
                residualsData[i] = Double.NaN;
                continue;
            }
            nValid++;
            double yHat = 0.0;
            for (int j = 0; j < nCovars; j++) {
                yHat += covT[j][i] * betaNull[j];
            }
            double resid = yPhenotype[i] - yHat;
            residualsData[i] = resid;
            rss += resid * resid;
        }

        if (nValid <= nCovars) {
            throw new IllegalArgumentException("有效表型样本数必须大于协变量数。");
        }
        this.residualVariance = rss / (nValid - nCovars);

        if (gData == null || gData.length < nSamples) {
            gData = new double[nSamples];
        }
        if (term2Vec == null || term2Vec.length < nCovars) {
            term2Vec = new double[nCovars];
        }
        if (tempVec == null || tempVec.length < nCovars) {
            tempVec = new double[nCovars];
        }

        this.residualsMatrix = null;
        this.invXtXMatrix = null;
        this.xCovTMatrix = null;
        this.isPreCalculated = true;
    }

    /**
     * 单 SNP 检验，结果写入 {@code out}：{@code out[0]=beta, out[1]=SE, out[2]=p}。
     * 无额外堆分配，适合百万级 SNP 循环。
     */
    public void testSnp(double[] genotype, double[] out) {
        if (!isPreCalculated) {
            throw new IllegalStateException("必须在测试SNP之前调用 preCalculate() 方法。");
        }
        if (genotype == null || genotype.length != nSamples) {
            throw new IllegalArgumentException("基因型向量长度应为 n_samples=" + nSamples + "。");
        }
        if (out == null || out.length < 3) {
            throw new IllegalArgumentException("结果缓冲 out 长度至少为 3。");
        }

        final int n = nSamples;
        final int p = nCovars;
        final double[] res = residualsData;

        double sum = 0.0;
        int nObserved = 0;
        for (int i = 0; i < n; i++) {
            if (Double.isNaN(res[i])) {
                continue;
            }
            double val = genotype[i];
            if (!Double.isNaN(val)) {
                sum += val;
                nObserved++;
            }
        }

        if (nObserved == 0) {
            out[0] = Double.NaN;
            out[1] = Double.NaN;
            out[2] = 1.0;
            return;
        }
        final double meanGty = sum / nObserved;

        double uj = 0.0;
        double gTg = 0.0;
        final double[] g = gData;
        for (int i = 0; i < n; i++) {
            if (Double.isNaN(res[i])) {
                g[i] = Double.NaN;
                continue;
            }
            double val = genotype[i];
            if (Double.isNaN(val)) {
                val = meanGty;
            }
            g[i] = val;
            uj += val * res[i];
            gTg += val * val;
        }

        final double[] xtg = term2Vec;
        for (int j = 0; j < p; j++) {
            final double[] covRow = covT[j];
            double dot = 0.0;
            for (int i = 0; i < n; i++) {
                if (Double.isNaN(g[i])) {
                    continue;
                }
                dot += covRow[i] * g[i];
            }
            xtg[j] = dot;
        }

        final double[] temp = tempVec;
        for (int j = 0; j < p; j++) {
            final double[] invRow = invXtXArray[j];
            double dot = 0.0;
            for (int k = 0; k < p; k++) {
                dot += invRow[k] * xtg[k];
            }
            temp[j] = dot;
        }

        double correction = 0.0;
        for (int j = 0; j < p; j++) {
            correction += xtg[j] * temp[j];
        }
        double vjUnscaled = gTg - correction;

        if (vjUnscaled <= 1e-9) {
            out[0] = Double.NaN;
            out[1] = Double.NaN;
            out[2] = 1.0;
            return;
        }

        double beta = uj / vjUnscaled;
        double sigmaSq = residualVariance;
        double vjCorrected = sigmaSq * vjUnscaled;
        double se = Math.sqrt(sigmaSq / vjUnscaled);
        double chiSq = (uj * uj) / vjCorrected;
        double pValue = Probability.chiSquareComplemented(1, chiSq);

        out[0] = beta;
        out[1] = se;
        out[2] = pValue;
    }

    /**
     * 批量 SNP 检验，结果写入 {@code results}（与 {@link LogisticRegressionGtyFast#testSnp} 签名一致）。
     */
    public void testSnp(double[][] genotypes, double[][] results) {
        if (!isPreCalculated) {
            throw new IllegalStateException("必须在测试SNP之前调用 preCalculate() 方法。");
        }
        if (genotypes == null || genotypes.length == 0 || genotypes[0].length != nSamples) {
            throw new IllegalArgumentException("基因型矩阵维度不正确。应为 [k_snps][n_samples]。");
        }
        if (results == null || results.length < genotypes.length) {
            throw new IllegalArgumentException("结果缓冲行数不足。");
        }
        int numSnps = genotypes.length;
        if (numSnps == 1) {
            testSnp(genotypes[0], results[0]);
            return;
        }

        if (nSamples <= nCovars + numSnps) {
            for (int i = 0; i < numSnps; i++) {
                results[i][0] = Double.NaN;
                results[i][1] = Double.NaN;
                results[i][2] = 1.0;
            }
            return;
        }

        DMatrixRMaj gMatrix = new DMatrixRMaj(nSamples, numSnps);
        for (int j = 0; j < numSnps; j++) {
            double[] currentSnpData = genotypes[j];
            double snpSum = 0.0;
            int nonMissingCount = 0;
            for (int i = 0; i < nSamples; i++) {
                if (!Double.isNaN(currentSnpData[i])) {
                    snpSum += currentSnpData[i];
                    nonMissingCount++;
                }
            }

            if (nonMissingCount == 0) {
                for (int i = 0; i < numSnps; i++) {
                    results[i][0] = Double.NaN;
                    results[i][1] = Double.NaN;
                    results[i][2] = 1.0;
                }
                return;
            }

            double meanGty = snpSum / nonMissingCount;
            for (int i = 0; i < nSamples; i++) {
                gMatrix.set(i, j, Double.isNaN(currentSnpData[i]) ? meanGty : currentSnpData[i]);
            }
        }

        double[][] computed = performMultiSnpTestCore(gMatrix);
        for (int i = 0; i < numSnps; i++) {
            System.arraycopy(computed[i], 0, results[i], 0, 3);
        }
    }

    public double[][] testSnp(double[][] genotypes) {
        if (!isPreCalculated) {
            throw new IllegalStateException("必须在测试SNP之前调用 preCalculate() 方法。");
        }
        if (genotypes == null || genotypes.length == 0 || genotypes[0].length != nSamples) {
            throw new IllegalArgumentException("基因型矩阵维度不正确。应为 [k_snps][n_samples]。");
        }
        int numSnps = genotypes.length;
        if (numSnps == 0) {
            return new double[0][0];
        }

        if (numSnps == 1) {
            double[] out = new double[3];
            testSnp(genotypes[0], out);
            return new double[][]{out};
        }

        if (nSamples <= nCovars + numSnps) {
            double[][] results = new double[numSnps][3];
            for (int i = 0; i < numSnps; i++) {
                Arrays.fill(results[i], Double.NaN);
                results[i][2] = 1.0;
            }
            return results;
        }

        DMatrixRMaj gMatrix = new DMatrixRMaj(nSamples, numSnps);
        for (int j = 0; j < numSnps; j++) {
            double[] currentSnpData = genotypes[j];
            double snpSum = 0.0;
            int nonMissingCount = 0;
            for (int i = 0; i < nSamples; i++) {
                if (!Double.isNaN(currentSnpData[i])) {
                    snpSum += currentSnpData[i];
                    nonMissingCount++;
                }
            }

            if (nonMissingCount == 0) {
                double[][] results = new double[numSnps][3];
                for (int i = 0; i < numSnps; i++) {
                    Arrays.fill(results[i], Double.NaN);
                }
                results[j][2] = 1.0;
                return results;
            }

            double meanGty = snpSum / nonMissingCount;
            for (int i = 0; i < nSamples; i++) {
                gMatrix.set(i, j, Double.isNaN(currentSnpData[i]) ? meanGty : currentSnpData[i]);
            }
        }

        return performMultiSnpTestCore(gMatrix);
    }

    private double[][] performMultiSnpTestCore(DMatrixRMaj gMatrix) {
        ensureMultiSnpMatrices();
        int k = gMatrix.getNumCols();

        DMatrixRMaj uVector = new DMatrixRMaj(k, 1);
        CommonOps_DDRM.multTransA(gMatrix, residualsMatrix, uVector);

        DMatrixRMaj gtG = new DMatrixRMaj(k, k);
        CommonOps_DDRM.multTransA(gMatrix, gMatrix, gtG);
        DMatrixRMaj xcovTG = new DMatrixRMaj(nCovars, k);
        CommonOps_DDRM.mult(xCovTMatrix, gMatrix, xcovTG);
        DMatrixRMaj tempTerm = new DMatrixRMaj(nCovars, k);
        CommonOps_DDRM.mult(invXtXMatrix, xcovTG, tempTerm);
        DMatrixRMaj term2Matrix = new DMatrixRMaj(k, k);
        CommonOps_DDRM.multTransA(xcovTG, tempTerm, term2Matrix);
        DMatrixRMaj vMatrixUnscaled = new DMatrixRMaj(k, k);
        CommonOps_DDRM.subtract(gtG, term2Matrix, vMatrixUnscaled);

        LinearSolverDense<DMatrixRMaj> snpSolver = LinearSolverFactory_DDRM.symmPosDef(k);
        if (!snpSolver.setA(vMatrixUnscaled)) {
            snpSolver = LinearSolverFactory_DDRM.qr(k, k);
            if (!snpSolver.setA(vMatrixUnscaled)) {
                double[][] results = new double[k][3];
                for (int i = 0; i < k; i++) {
                    results[i] = new double[]{Double.NaN, Double.NaN, 1.0};
                }
                return results;
            }
        }

        DMatrixRMaj betaG = new DMatrixRMaj(k, 1);
        snpSolver.solve(uVector, betaG);

        DMatrixRMaj vInv = new DMatrixRMaj(k, k);
        snpSolver.invert(vInv);

        double[][] results = new double[k][3];
        for (int i = 0; i < k; i++) {
            double beta = betaG.get(i, 0);
            double varBeta = residualVariance * vInv.get(i, i);
            if (varBeta < 0 || Double.isNaN(varBeta)) {
                results[i] = new double[]{beta, Double.NaN, 1.0};
                continue;
            }
            double se = Math.sqrt(varBeta);
            double chiSq = (beta * beta) / varBeta;
            double pValue = Probability.chiSquareComplemented(1, chiSq);
            results[i] = new double[]{beta, se, pValue};
        }
        return results;
    }

    private void ensureMultiSnpMatrices() {
        if (residualsMatrix == null) {
            residualsMatrix = DMatrixRMaj.wrap(nSamples, 1, residualsData);
        }
        if (invXtXMatrix == null) {
            invXtXMatrix = new DMatrixRMaj(nCovars, nCovars);
            for (int i = 0; i < nCovars; i++) {
                for (int j = 0; j < nCovars; j++) {
                    invXtXMatrix.set(i, j, invXtXArray[i][j]);
                }
            }
        }
        if (xCovTMatrix == null) {
            xCovTMatrix = new DMatrixRMaj(nCovars, nSamples);
            for (int j = 0; j < nCovars; j++) {
                System.arraycopy(covT[j], 0, xCovTMatrix.data, j * nSamples, nSamples);
            }
        }
    }

    private static double[][] buildCovTranspose(double[][] covariates, int nSamples) {
        int nCov = (covariates != null && covariates.length > 0 && covariates[0] != null)
                ? covariates[0].length : 0;
        int p = 1 + nCov;
        double[][] covT = new double[p][nSamples];
        for (int i = 0; i < nSamples; i++) {
            covT[0][i] = 1.0;
            if (nCov > 0) {
                final double[] covRow = covariates[i];
                for (int j = 0; j < nCov; j++) {
                    covT[1 + j][i] = covRow[j];
                }
            }
        }
        return covT;
    }

    private static double[][] invertSymmetricMatrix(double[][] xtx, int p) {
        DMatrixRMaj mat = new DMatrixRMaj(p, p);
        for (int i = 0; i < p; i++) {
            for (int j = 0; j < p; j++) {
                mat.set(i, j, xtx[i][j]);
            }
        }
        DMatrixRMaj inv = new DMatrixRMaj(p, p);
        LinearSolverDense<DMatrixRMaj> solver = LinearSolverFactory_DDRM.symmPosDef(p);
        if (!solver.setA(mat)) {
            solver = LinearSolverFactory_DDRM.qr(p, p);
            if (!solver.setA(mat)) {
                throw new RuntimeException("矩阵 X'X 奇异，零模型无法拟合。");
            }
        }
        solver.invert(inv);
        double[][] result = new double[p][p];
        for (int i = 0; i < p; i++) {
            for (int j = 0; j < p; j++) {
                result[i][j] = inv.get(i, j);
            }
        }
        return result;
    }

    /** 供其他模块构建设计矩阵（兼容旧 API）。 */
    public static DMatrixRMaj createDesignMatrixWithIntercept(double[][] covariates, int nSamples) {
        int nCovars = (covariates != null && covariates.length > 0 && covariates[0] != null)
                ? covariates[0].length : 0;
        DMatrixRMaj designMatrix = new DMatrixRMaj(nSamples, 1 + nCovars);
        for (int i = 0; i < nSamples; i++) {
            designMatrix.set(i, 0, 1.0);
            if (covariates != null && nCovars > 0) {
                for (int j = 0; j < nCovars; j++) {
                    designMatrix.set(i, 1 + j, covariates[i][j]);
                }
            }
        }
        return designMatrix;
    }
}
