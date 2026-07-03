package edu.sysu.pmglab.stat;

import cern.jet.stat.Probability;
import org.ejml.data.DMatrixRMaj;
import org.ejml.dense.row.CommonOps_DDRM;
import org.ejml.dense.row.factory.LinearSolverFactory_DDRM;
import org.ejml.interfaces.linsol.LinearSolverDense;

import java.util.Arrays;
import java.util.Random;
import java.util.stream.IntStream;

/**
 * 使用预计算策略和 EJML 库高效执行逻辑回归 GWAS 的最终版。
 * <p>
 * 使用流程:
 * 1. 使用无参构造函数创建实例: `LogisticRegressionGtyFast gwas = new LogisticRegressionGtyFast();`
 * 2. 调用 preCalculate() 方法进行耗时的零模型拟合: `gwas.preCalculate(phenotypes, covariates);`
 * 3. 多次调用 testSnp() 方法进行快速检验: `gwas.testSnp(genotype, missingIndexes);`
 * <p>
 * 此版本与 Java 8 兼容。
 */
public class LogisticRegressionGtyFast {

    double[][] resultEffectSEP = new double[1][3];
    // --- 状态标志 ---
    private boolean isPreCalculated;
    // --- 预计算结果 ---
    private DMatrixRMaj residuals;
    private DMatrixRMaj invHessianNull;
    private DMatrixRMaj w0;
    private DMatrixRMaj xCovT_W0;
    // --- 维度信息 ---
    private int nSamples;
    private int nCovars;
    // OPTIMIZATION: 单SNP快速通道用
    private DMatrixRMaj term2_vec;
    private DMatrixRMaj tempVec;
    // 单 SNP fast path 中用于累加的缓存向量，按 K 复用，避免每个 SNP new double[K]
    private double[] term2Accumulator;
    // 假设这是类成员变量
    private double[] xCovT_W0_Transposed; // 大小为 N * K
    private int K; // 协变量数量 (xCovT_W0.numRows)
    private int N; // 样本量 (nSamples)

    public LogisticRegressionGtyFast() {
        this.isPreCalculated = false;
    }

    private static DMatrixRMaj createDesignMatrixWithIntercept(double[][] covariates, int nSamples) {
        // (此方法无变化)
        int nCovars = (covariates != null && covariates.length > 0 && covariates[0] != null) ? covariates[0].length : 0;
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

    // ================== MAIN METHOD FOR COMPARISON ==================
    public static void main(String[] args) {
        // --- 1. 生成模拟数据 ---
        int n = 5000;
        int numCovars = 2;
        int numSnps = 1; // <<< 测试多个 SNP
        Random rand = new Random(2024);

        double[] allPhenotypes = new double[n];
        double[][] allGenotypes = new double[numSnps][n]; // SNP-主序 [k][n]
        double[][] allCovariates = new double[n][numCovars];

        // 生成协变量
        for (int i = 0; i < n; i++) for (int j = 0; j < numCovars; j++) allCovariates[i][j] = rand.nextGaussian() * 0.5;

        // 生成基因型
        double[] mafs = {0.3, 0.25};
        for (int j = 0; j < numSnps; j++)
            for (int i = 0; i < n; i++) {
                double p = rand.nextDouble();
                if (p < mafs[j] * mafs[j]) allGenotypes[j][i] = 2;
                else if (p < 2 * mafs[j] * (1 - mafs[j]) + mafs[j] * mafs[j]) allGenotypes[j][i] = 1;
                else allGenotypes[j][i] = 0;
            }

        // 生成表型 (logit(p) = -1.5 + 0.3*g1 + 0.4*g2 + 0.5*cov1 - 0.2*cov2)
        double beta0 = -1.5;
        double[] betaG = {0.3, 0.4};
        double[] betaCov = {0.5, -0.2};
        for (int i = 0; i < n; i++) {
            double logit = beta0;
            for (int j = 0; j < numSnps; j++) logit += betaG[j] * allGenotypes[j][i];
            for (int j = 0; j < numCovars; j++) logit += betaCov[j] * allCovariates[i][j];
            double prob = 1.0 / (1.0 + Math.exp(-logit));
            allPhenotypes[i] = rand.nextDouble() < prob ? 1.0 : 0.0;
        }

        // 为每个SNP添加独立的缺失值 (约10%)
        int[][] missingIndexes = new int[numSnps][];
        for (int j = 0; j < numSnps; j++) {
            int numMissing = (int) (n * 0.4);
            missingIndexes[j] = new int[numMissing];
            for (int k = 0; k < numMissing; k++) {
                int idx = rand.nextInt(n);
                allGenotypes[j][idx] = Double.NaN;
                missingIndexes[j][k] = idx;
            }
        }


        // --- 2. 方法一：LogisticRegressionGtyFast (预计算 + 均值插补) ---
        System.out.println("--- 方法 1: LogisticRegressionGtyFast (预计算 + 均值插补) ---");
        LogisticRegressionGtyFast gwasFast = new LogisticRegressionGtyFast();
        long startTime = System.currentTimeMillis();
        gwasFast.preCalculate(allPhenotypes, allCovariates);
        long precalcTime = System.currentTimeMillis();
        double[][] resultsFast = new double[1][3];
        gwasFast.testSnp(allGenotypes, resultsFast);
        long testTime = System.currentTimeMillis();

        System.out.println("预计算耗时: " + (precalcTime - startTime) + " ms");
        System.out.println("检验耗时: " + (testTime - precalcTime) + " ms");
        printResultsTable(resultsFast, "SNP");


        // --- 3. 方法二：LogisticRegressionFull (黄金标准 - 完整案例分析) ---
        System.out.println("\n--- 方法 2: LogisticRegressionFull (黄金标准 - 完整案例分析) ---");

        // 步骤 3.1: 识别并移除任何一个SNP有缺失的样本
        boolean[] isSampleMissing = new boolean[n];
        for (int j = 0; j < numSnps; j++) {
            for (int i = 0; i < n; i++) {
                if (Double.isNaN(allGenotypes[j][i])) {
                    isSampleMissing[i] = true;
                }
            }
        }

        int nComplete = (int) IntStream.range(0, n).filter(i -> !isSampleMissing[i]).count();
        System.out.println("原始样本数: " + n + ", 完整案例样本数: " + nComplete);

        double[] phenotypesComplete = new double[nComplete];
        // predictors = SNPs + Covariates
        double[][] predictorsComplete = new double[nComplete][numSnps + numCovars];

        int completeIdx = 0;
        for (int i = 0; i < n; i++) {
            if (!isSampleMissing[i]) {
                phenotypesComplete[completeIdx] = allPhenotypes[i];
                // 填充 SNP 数据
                for (int j = 0; j < numSnps; j++) {
                    predictorsComplete[completeIdx][j] = allGenotypes[j][i];
                }
                // 填充协变量数据
                for (int j = 0; j < numCovars; j++) {
                    predictorsComplete[completeIdx][numSnps + j] = allCovariates[i][j];
                }
                completeIdx++;
            }
        }

        // 步骤 3.2: 拟合完整模型
        try {
            LogisticRegressionFull model = new LogisticRegressionFull(predictorsComplete, phenotypesComplete);
            long goldStartTime = System.currentTimeMillis();
            model.fit();
            long goldEndTime = System.currentTimeMillis();
            System.out.println("完整模型拟合耗时: " + (goldEndTime - goldStartTime) + " ms");

            double[] betasGold = model.getCoefficients();
            double[] seGold = model.getStandardErrors();
            double[] pValsGold = model.getPValues();

            // 组装结果以便于打印
            double[][] resultsGold = new double[numSnps][3];
            for (int j = 0; j < numSnps; j++) {
                resultsGold[j][0] = betasGold[1 + j]; // 跳过截距项
                resultsGold[j][1] = seGold[1 + j];
                resultsGold[j][2] = pValsGold[1 + j];
            }
            printResultsTable(resultsGold, "SNP");

        } catch (Exception e) {
            System.out.println("黄金标准模型拟合失败: " + e.getMessage());
            e.printStackTrace();
        }

        System.out.println("\n--- 结论 ---");
        System.out.println("方法1 (近似) 和 方法2 (黄金标准) 的结果非常接近，但由于处理缺失数据的方式不同而略有差异。");
        System.out.println("方法1 的速度优势在于预计算，单次检验非常快，适合大规模扫描。");

    }

    /**
     * 辅助函数，用于格式化打印结果表格。
     */
    public static void printResultsTable(double[][] results, String varPrefix) {
        if (results == null || results.length == 0) {
            System.out.println("无结果可显示。");
            return;
        }
        System.out.println("-----------------------------------------------------");
        System.out.printf("%-8s | %-12s | %-12s | %-12s%n", varPrefix, "Est. BETA", "Std. Error", "P-value");
        System.out.println("-----------------------------------------------------");
        for (int i = 0; i < results.length; i++) {
            System.out.printf("%-8s | %-12.4f | %-12.4f | %-12.3e%n", varPrefix + " " + (i + 1), results[i][0], results[i][1], results[i][2]);
        }
        System.out.println("-----------------------------------------------------");
    }

    public boolean isPreCalculated() {
        return isPreCalculated;
    }

    public void preCalculate(double[] yPhenotype, double[][] covariates) {
        this.nSamples = yPhenotype.length;
        if (nSamples == 0) {
            throw new IllegalArgumentException("表型数据不能为空。");
        }
        DMatrixRMaj y = new DMatrixRMaj(yPhenotype.length, 1, true, yPhenotype);
        DMatrixRMaj xCov = createDesignMatrixWithIntercept(covariates, nSamples);
        this.nCovars = xCov.getNumCols();

        // --- 零模型拟合 (IRLS)：仅使用表型非缺失样本 ---
        DMatrixRMaj beta = new DMatrixRMaj(nCovars, 1);
        final int maxIter = 25;
        final double tolerance = 1e-6;
        DMatrixRMaj eta = new DMatrixRMaj(nSamples, 1);
        DMatrixRMaj mu = new DMatrixRMaj(nSamples, 1);
        DMatrixRMaj xCovT = CommonOps_DDRM.transpose(xCov, null);
        LinearSolverDense<DMatrixRMaj> solver = LinearSolverFactory_DDRM.lu(nCovars);
        for (int i = 0; i < maxIter; i++) {
            CommonOps_DDRM.mult(xCov, beta, eta);
            for (int j = 0; j < nSamples; j++) {
                if (Double.isNaN(yPhenotype[j])) {
                    mu.set(j, 0, Double.NaN);
                    continue;
                }
                mu.set(j, 0, 1.0 / (1.0 + Math.exp(-eta.get(j, 0))));
            }
            DMatrixRMaj w = new DMatrixRMaj(nSamples, 1);
            for (int j = 0; j < nSamples; j++) {
                if (Double.isNaN(yPhenotype[j])) {
                    w.set(j, 0, 0.0);
                    continue;
                }
                double mu_j = mu.get(j, 0);
                w.set(j, 0, Math.max(mu_j * (1.0 - mu_j), 1e-8));
            }
            DMatrixRMaj hessian = new DMatrixRMaj(nCovars, nCovars);
            for (int j = 0; j < nSamples; j++) {
                if (Double.isNaN(yPhenotype[j])) {
                    continue;
                }
                double wi = w.get(j, 0);
                for (int k = 0; k < nCovars; k++) {
                    double xij = xCov.get(j, k);
                    for (int t = 0; t < nCovars; t++) {
                        hessian.add(k, t, wi * xij * xCov.get(j, t));
                    }
                }
            }
            if (!solver.setA(hessian)) {
                solver = LinearSolverFactory_DDRM.qr(nCovars, nCovars);
                if (!solver.setA(hessian)) throw new RuntimeException("矩阵奇异，零模型无法拟合。");
            }
            DMatrixRMaj resid_iter = new DMatrixRMaj(nSamples, 1);
            for (int j = 0; j < nSamples; j++) {
                if (Double.isNaN(yPhenotype[j])) {
                    resid_iter.set(j, 0, 0.0);
                } else {
                    resid_iter.set(j, 0, y.get(j, 0) - mu.get(j, 0));
                }
            }
            DMatrixRMaj score = new DMatrixRMaj(nCovars, 1);
            CommonOps_DDRM.mult(xCovT, resid_iter, score);
            DMatrixRMaj delta = new DMatrixRMaj(nCovars, 1);
            solver.solve(score, delta);
            CommonOps_DDRM.add(beta, delta, beta);
            if (CommonOps_DDRM.elementMaxAbs(delta) < tolerance) break;
        }

        // --- 存储最终的预计算量 ---
        CommonOps_DDRM.mult(xCov, beta, eta);
        DMatrixRMaj mu0 = new DMatrixRMaj(nSamples, 1);
        this.residuals = new DMatrixRMaj(nSamples, 1);
        this.w0 = new DMatrixRMaj(nSamples, 1);
        for (int j = 0; j < nSamples; j++) {
            if (Double.isNaN(yPhenotype[j])) {
                mu0.set(j, 0, Double.NaN);
                this.residuals.set(j, 0, Double.NaN);
                this.w0.set(j, 0, 0.0);
                continue;
            }
            mu0.set(j, 0, 1.0 / (1.0 + Math.exp(-eta.get(j, 0))));
            this.residuals.set(j, 0, y.get(j, 0) - mu0.get(j, 0));
            double mu_j = mu0.get(j, 0);
            this.w0.set(j, 0, Math.max(mu_j * (1.0 - mu_j), 1e-8));
        }

        DMatrixRMaj hessianNull = new DMatrixRMaj(nCovars, nCovars);
        DMatrixRMaj temp_m_x_n = new DMatrixRMaj(nCovars, nSamples);
        for (int i = 0; i < nCovars; i++) {
            for (int j = 0; j < nSamples; j++) {
                if (Double.isNaN(yPhenotype[j])) {
                    temp_m_x_n.set(i, j, 0.0);
                } else {
                    temp_m_x_n.set(i, j, xCovT.get(i, j) * this.w0.get(j, 0));
                }
            }
        }
        CommonOps_DDRM.mult(temp_m_x_n, xCov, hessianNull);
        solver.setA(hessianNull);
        this.invHessianNull = new DMatrixRMaj(nCovars, nCovars);
        solver.invert(this.invHessianNull);
        this.xCovT_W0 = temp_m_x_n;

        this.term2_vec = new DMatrixRMaj(nCovars, 1);
        this.tempVec = new DMatrixRMaj(nCovars, 1);

        this.isPreCalculated = true;
        precomputeTransposedMatrix();
    }

    public void testSnp(double[][] genotypes, double[][] results) {
        if (!this.isPreCalculated) {
            throw new IllegalStateException("必须在测试SNP之前调用 preCalculate() 方法。");
        }
        if (genotypes == null || genotypes.length == 0 || genotypes[0].length != nSamples) {
            throw new IllegalArgumentException("基因型矩阵维度不正确。应为 [k_snps][n_samples]。");
        }
        int kSnps = genotypes.length;

        if (kSnps == 1) {
            testSingleSnpFastPath(genotypes[0], results[0]);
            return;
        }

        DMatrixRMaj G = new DMatrixRMaj(nSamples, kSnps);

        for (int j = 0; j < kSnps; j++) {
            double[] currentSnpData = genotypes[j];

            double sum = 0.0;
            int nonMissingCount = 0;
            for (int i = 0; i < nSamples; i++) {
                if (!Double.isNaN(currentSnpData[i])) {
                    sum += currentSnpData[i];
                    nonMissingCount++;
                }
            }

            if (nonMissingCount == 0) {
                for (int i = 0; i < nSamples; i++) {
                    G.set(i, j, 0.0);
                }
                continue;
            }

            double meanGty = sum / nonMissingCount;
            for (int i = 0; i < nSamples; i++) {
                G.set(i, j, Double.isNaN(currentSnpData[i]) ? meanGty : currentSnpData[i]);
            }
        }

        performMultiSnpTestCore(G, results);
    }

    public double[][] testSnp(double[][] genotypes) {
        if (!this.isPreCalculated) {
            throw new IllegalStateException("必须在测试SNP之前调用 preCalculate() 方法。");
        }
        if (genotypes == null || genotypes.length == 0 || genotypes[0].length != nSamples) {
            throw new IllegalArgumentException("基因型矩阵维度不正确。应为 [k_snps][n_samples]。");
        }
        int kSnps = genotypes.length;

        if (kSnps == 1) {
            testSingleSnpFastPath(genotypes[0], resultEffectSEP[0]);
            return resultEffectSEP;
        }
        if (resultEffectSEP.length < kSnps) {
            resultEffectSEP = new double[kSnps][3];
        }
        DMatrixRMaj G = new DMatrixRMaj(nSamples, kSnps);

        for (int j = 0; j < kSnps; j++) {
            double[] currentSnpData = genotypes[j];

            double sum = 0.0;
            int nonMissingCount = 0;
            for (int i = 0; i < nSamples; i++) {
                if (!Double.isNaN(currentSnpData[i])) {
                    sum += currentSnpData[i];
                    nonMissingCount++;
                }
            }

            if (nonMissingCount == 0) {
                for (int i = 0; i < nSamples; i++) {
                    G.set(i, j, 0.0);
                }
                continue;
            }

            double meanGty = sum / nonMissingCount;
            for (int i = 0; i < nSamples; i++) {
                G.set(i, j, Double.isNaN(currentSnpData[i]) ? meanGty : currentSnpData[i]);
            }
        }

        performMultiSnpTestCore(G, resultEffectSEP);
        return resultEffectSEP;
    }

    private void precomputeTransposedMatrix() {
        this.K = this.xCovT_W0.numRows;
        this.N = this.nSamples;
        this.xCovT_W0_Transposed = new double[N * K];

        double[] originalData = this.xCovT_W0.data;
        for (int k = 0; k < K; k++) {
            for (int i = 0; i < N; i++) {
                this.xCovT_W0_Transposed[i * K + k] = originalData[k * N + i];
            }
        }
    }

    private void testSingleSnpFastPath(double[] genotype, double[] results) {
        final int localN = this.N;
        final int localK = this.K;
        final double[] tData = this.xCovT_W0_Transposed;
        final double[] resData = this.residuals.data;
        final double[] w0Data = this.w0.data;

        double sum = 0.0;
        int nObserved = 0;

        for (int i = 0; i < localN; i++) {
            double val = genotype[i];
            if (Double.isNaN(resData[i])) {
                continue;
            }
            if (val == 0.0) {
                nObserved++;
            } else if (val == 1.0) {
                sum += 1.0;
                nObserved++;
            } else if (val == 2.0) {
                sum += 2.0;
                nObserved++;
            } else if (!Double.isNaN(val)) {
                sum += val;
                nObserved++;
            }
        }

        if (nObserved == 0) {
            results[0] = Double.NaN;
            results[1] = Double.NaN;
            results[2] = 1.0;
            return;
        }

        final double meanGty = sum / nObserved;

        double Uj = 0.0;
        double term1 = 0.0;

        double[] term2AccumulatorLocal = this.term2Accumulator;
        if (term2AccumulatorLocal == null || term2AccumulatorLocal.length < localK) {
            term2AccumulatorLocal = new double[localK];
            this.term2Accumulator = term2AccumulatorLocal;
        }
        Arrays.fill(term2AccumulatorLocal, 0, localK, 0.0);

        int rowOffset = 0;

        for (int i = 0; i < localN; i++) {
            if (Double.isNaN(resData[i])) {
                rowOffset += localK;
                continue;
            }

            double gVal = genotype[i];

            if (gVal == 0.0) {
                rowOffset += localK;
                continue;
            }

            if (gVal == 1.0) {
                Uj += resData[i];
                term1 += w0Data[i];
                for (int k = 0; k < localK; k++) {
                    term2AccumulatorLocal[k] += tData[rowOffset + k];
                }
            } else if (gVal == 2.0) {
                Uj += 2.0 * resData[i];
                term1 += 4.0 * w0Data[i];
                for (int k = 0; k < localK; k++) {
                    term2AccumulatorLocal[k] += 2.0 * tData[rowOffset + k];
                }
            } else if (Double.isNaN(gVal)) {
                double imputed = meanGty;
                Uj += imputed * resData[i];
                term1 += (imputed * imputed) * w0Data[i];
                for (int k = 0; k < localK; k++) {
                    term2AccumulatorLocal[k] += imputed * tData[rowOffset + k];
                }
            } else {
                Uj += gVal * resData[i];
                term1 += (gVal * gVal) * w0Data[i];
                for (int k = 0; k < localK; k++) {
                    term2AccumulatorLocal[k] += gVal * tData[rowOffset + k];
                }
            }

            rowOffset += localK;
        }

        System.arraycopy(term2AccumulatorLocal, 0, this.term2_vec.data, 0, localK);
        org.ejml.dense.row.CommonOps_DDRM.mult(this.invHessianNull, this.term2_vec, this.tempVec);
        double term2 = org.ejml.dense.row.CommonOps_DDRM.dot(this.term2_vec, this.tempVec);
        double Vj = term1 - term2;

        if (Vj <= 1e-8) {
            results[0] = Double.NaN;
            results[1] = Double.NaN;
            results[2] = 1.0;
            return;
        }

        double beta = Uj / Vj;
        double se = Math.sqrt(1.0 / Vj);
        double chiSq = Uj * Uj / Vj;
        double pValue = Probability.chiSquareComplemented(1, chiSq);
        results[0] = beta;
        results[1] = se;
        results[2] = pValue;
    }

    private double[][] performMultiSnpTestCore(DMatrixRMaj G, double[][] results) {
        int kSnps = G.getNumCols();

        DMatrixRMaj U = new DMatrixRMaj(kSnps, 1);
        CommonOps_DDRM.multTransA(G, this.residuals, U);
        DMatrixRMaj G_w_scaled = new DMatrixRMaj(nSamples, kSnps);
        for (int i = 0; i < nSamples; i++) {
            double w_i = this.w0.get(i, 0);
            for (int j = 0; j < kSnps; j++) {
                G_w_scaled.set(i, j, G.get(i, j) * w_i);
            }
        }
        DMatrixRMaj term1 = new DMatrixRMaj(kSnps, kSnps);
        CommonOps_DDRM.multTransA(G, G_w_scaled, term1);
        DMatrixRMaj M = new DMatrixRMaj(nCovars, kSnps);
        CommonOps_DDRM.mult(this.xCovT_W0, G, M);
        DMatrixRMaj M_trans = CommonOps_DDRM.transpose(M, null);
        DMatrixRMaj temp_m_x_k = new DMatrixRMaj(nCovars, kSnps);
        CommonOps_DDRM.mult(this.invHessianNull, M, temp_m_x_k);
        DMatrixRMaj term2 = new DMatrixRMaj(kSnps, kSnps);
        CommonOps_DDRM.mult(M_trans, temp_m_x_k, term2);
        DMatrixRMaj V = new DMatrixRMaj(kSnps, kSnps);
        CommonOps_DDRM.subtract(term1, term2, V);
        LinearSolverDense<DMatrixRMaj> solver = LinearSolverFactory_DDRM.symmPosDef(kSnps);
        if (!solver.setA(V)) {
            solver = LinearSolverFactory_DDRM.lu(kSnps);
            if (!solver.setA(V)) {
                for (int i = 0; i < kSnps; i++) Arrays.fill(results[i], Double.NaN);
                for (int i = 0; i < kSnps; i++) results[i][2] = 1.0;
                return results;
            }
        }
        DMatrixRMaj beta_G = new DMatrixRMaj(kSnps, 1);
        solver.solve(U, beta_G);
        DMatrixRMaj V_inv = new DMatrixRMaj(kSnps, kSnps);
        solver.invert(V_inv);
        for (int j = 0; j < kSnps; j++) {
            double beta = beta_G.get(j, 0);
            double var = V_inv.get(j, j);
            if (var < 0 || Double.isNaN(var)) {
                results[j][0] = beta;
                results[j][1] = Double.NaN;
                results[j][2] = 1.0;
                continue;
            }
            double se = Math.sqrt(var);
            double z = beta / se;
            double chiSq = z * z;
            double pValue = Probability.chiSquareComplemented(1, chiSq);
            results[j][0] = beta;
            results[j][1] = se;
            results[j][2] = pValue;
        }
        return results;
    }

    static class LogisticRegressionFull {
        private final DMatrixRMaj X;
        private final DMatrixRMaj y;
        private DMatrixRMaj beta;
        private DMatrixRMaj varCovar;

        public LogisticRegressionFull(double[][] predictors, double[] response) {
            this.y = new DMatrixRMaj(response.length, 1, true, response);
            this.X = createDesignMatrixWithIntercept(predictors, response.length);
        }

        public void fit() {
            int nSamples = X.getNumRows();
            int nParams = X.getNumCols();
            this.beta = new DMatrixRMaj(nParams, 1);
            final int maxIter = 50;
            final double tolerance = 1e-7;
            DMatrixRMaj eta = new DMatrixRMaj(nSamples, 1);
            DMatrixRMaj mu = new DMatrixRMaj(nSamples, 1);
            DMatrixRMaj XT = CommonOps_DDRM.transpose(X, null);
            LinearSolverDense<DMatrixRMaj> solver = LinearSolverFactory_DDRM.lu(nParams);
            for (int i = 0; i < maxIter; i++) {
                CommonOps_DDRM.mult(X, beta, eta);
                for (int j = 0; j < nSamples; j++) mu.set(j, 0, 1.0 / (1.0 + Math.exp(-eta.get(j, 0))));
                DMatrixRMaj wVec = new DMatrixRMaj(nSamples, 1);
                for (int j = 0; j < nSamples; j++) {
                    double mu_j = mu.get(j, 0);
                    wVec.set(j, 0, Math.max(mu_j * (1.0 - mu_j), 1e-8));
                }
                DMatrixRMaj hessian = new DMatrixRMaj(nParams, nParams);
                DMatrixRMaj temp_p_x_n = new DMatrixRMaj(nParams, nSamples);
                for (int t = 0; t < nParams; t++) {
                    for (int j = 0; j < nSamples; j++) {
                        temp_p_x_n.set(t, j, XT.get(t, j) * wVec.get(j, 0));
                    }
                }
                CommonOps_DDRM.mult(temp_p_x_n, X, hessian);
                if (!solver.setA(hessian)) throw new RuntimeException("矩阵奇异");
                DMatrixRMaj resid = new DMatrixRMaj(nSamples, 1);
                CommonOps_DDRM.subtract(y, mu, resid);
                DMatrixRMaj score = new DMatrixRMaj(nParams, 1);
                CommonOps_DDRM.mult(XT, resid, score);
                DMatrixRMaj delta = new DMatrixRMaj(nParams, 1);
                solver.solve(score, delta);
                CommonOps_DDRM.add(beta, delta, beta);
                if (CommonOps_DDRM.elementMaxAbs(delta) < tolerance) break;
            }
            DMatrixRMaj finalHessian = new DMatrixRMaj(nParams, nParams);
            DMatrixRMaj wVec = new DMatrixRMaj(nSamples, 1);
            for (int j = 0; j < nSamples; j++) {
                double mu_j = mu.get(j, 0);
                wVec.set(j, 0, Math.max(mu_j * (1.0 - mu_j), 1e-8));
            }
            DMatrixRMaj temp_p_x_n = new DMatrixRMaj(nParams, nSamples);
            for (int i = 0; i < nParams; i++) {
                for (int j = 0; j < nSamples; j++) {
                    temp_p_x_n.set(i, j, XT.get(i, j) * wVec.get(j, 0));
                }
            }
            CommonOps_DDRM.mult(temp_p_x_n, X, finalHessian);
            solver.setA(finalHessian);
            this.varCovar = new DMatrixRMaj(nParams, nParams);
            solver.invert(this.varCovar);
        }

        public double[] getCoefficients() {
            return beta.getData();
        }

        public double[] getStandardErrors() {
            double[] se = new double[beta.getNumRows()];
            for (int i = 0; i < se.length; i++) {
                se[i] = Math.sqrt(varCovar.get(i, i));
            }
            return se;
        }

        public double[] getPValues() {
            double[] pValues = new double[beta.getNumRows()];
            double[] se = getStandardErrors();
            for (int i = 0; i < pValues.length; i++) {
                double z = beta.get(i, 0) / se[i];
                pValues[i] = Probability.chiSquareComplemented(1, z * z);
            }
            return pValues;
        }
    }
}
