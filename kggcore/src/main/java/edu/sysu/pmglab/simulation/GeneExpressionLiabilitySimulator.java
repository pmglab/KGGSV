package edu.sysu.pmglab.simulation;

import edu.sysu.pmglab.kgg.KggAppRuntime;
import cern.colt.list.DoubleArrayList;
import cern.jet.stat.Descriptive;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.kgg.Utility;
import edu.sysu.pmglab.kgg.setting.TimingGeneModelSetting;
import org.apache.commons.math3.random.RandomGenerator;
import org.apache.commons.math3.random.Well44497b;

import java.util.Arrays;
import java.util.List;
// Using fastutil for DoubleDList as hinted, can be replaced with ArrayList<Double> if not available

public class GeneExpressionLiabilitySimulator {

    // --- Preset global parameters (same for all genes as per description) ---

    private double C_COMMON = 20.0; // Example: Age of peak expression
    private double D_COMMON = 20; // Example: Scale parameter for width
    private double A_COMMON = 1; // Example: Max amplitude
    private double EQTL_SCALE = 0.1; // Example: Scale parameter for eQTL effect
    private double H_E_SQ_COMMON = 0.1; // Example: Heritability of gene expression by eQTLs

    // --- Preset global parameter for liability ---
    private double H_G_SQ_LIABILITY = 0.3; // Example: Total heritability for liability
    private double W_T_LIABILITY = 1.0;   // Weight for each gene's contribution to liability

    private final RandomGenerator random;


    public GeneExpressionLiabilitySimulator(double eQTL_Scale_VAR,
                                            double h_E_SQ_COMMON, double h_G_SQ_LIABILITY, double w_T_LIABILITY, RandomGenerator random) {
        EQTL_SCALE = eQTL_Scale_VAR;
        H_E_SQ_COMMON = h_E_SQ_COMMON;
        H_G_SQ_LIABILITY = h_G_SQ_LIABILITY;
        W_T_LIABILITY = w_T_LIABILITY;
        this.random = random;
    }

    public void setTimingGeneModel(TimingGeneModelSetting timingGeneModel) {
        A_COMMON = timingGeneModel.getScaleWidth();
        C_COMMON = timingGeneModel.getPeakTime();
        D_COMMON = timingGeneModel.getAmplitude();
    }

    /**
     * Calculates f_t(x) - mean expression level of gene t at age x.
     * Since A_t, c_t, d_t are common, this is f(x).
     * f_t(x) = A_t * exp(-(x - c_t)^2 / d_t) (Eq. 1)
     */
    private double calculateMeanExpressionProfile(double age) {
        if (D_COMMON == 0) return A_COMMON; // Avoid division by zero, though biologically D_COMMON > 0
        return A_COMMON * Math.exp(-Math.pow(age - C_COMMON, 2) / D_COMMON);
    }

    /**
     * Helper function to calculate population variance of a 1D array of doubles.
     */
    private double calculatePopulationVariance(double[] data) {
        if (data == null || data.length < 2) {
            return 0.0;
        }
        double sum = 0.0;
        double sumSq = 0.0;
        int count = 0;
        for (double val : data) {
            if (!Double.isNaN(val) && !Double.isInfinite(val)) {
                sum += val;
                sumSq += val * val;
                count++;
            }
        }
        if (count < 2) {
            return 0.0;
        }
        // 使用总体方差公式 Var(X) = E[X^2] - (E[X])^2
        double mean = sum / count;
        double meanSq = sumSq / count;
        return meanSq - mean * mean;
    }

    private double calculatePopulationVariance(float[] data) {
        if (data == null || data.length == 0) {
            return 0.0;
        }
        int n = data.length;
        double sum = 0;
        for (double val : data) {
            sum += val;
        }
        double mean = sum / n;
        double sumSqDiff = 0;
        for (double val : data) {
            sumSqDiff += Math.pow(val - mean, 2);
        }
        return sumSqDiff / n;
    }


    /**
     * 1) Simulates the non-random (genetic component) of gene expression.
     * E_tx_genetic = sum_{i=1 to m_t} (g_ti * f_t(x) * r_ti)
     *
     * @param genotypeCodes DList where each element is a byte[][] for a gene.
     *                      byte[eQTL_idx][individual_idx] = genotype (0,1,2).
     * @param age           The age 'x' for expression calculation.
     * @return float[gene_idx][individual_idx] storing the genetic component of expression.
     */
    public double[][] simuAgenSpecificGeneExpression(List<byte[][]> genotypeCodes, double age) {

        if (genotypeCodes == null || genotypeCodes.isEmpty()) {
            return new double[0][0];
        }

        int numGenes = genotypeCodes.size();

        // Robustly determine numIndividuals by checking all genes
        int numIndividuals = 0;
        for (byte[][] geneGenoArray : genotypeCodes) {
            if (geneGenoArray != null && geneGenoArray.length > 0 && // Gene has eQTLs
                    geneGenoArray[0] != null && geneGenoArray[0].length > 0) { // First eQTL has individuals
                numIndividuals = geneGenoArray[0].length;
                break; // Found numIndividuals
            }
        }
        // If numIndividuals is still 0, it means no gene provided a clear individual count through eQTLs.
        // Output arrays will have 0 columns.

        double[][] geneExpressionValues = new double[numGenes][numIndividuals];

        double fx = calculateMeanExpressionProfile(age);
        int numEqtls = 0;
        for (int t = 0; t < numGenes; t++) {
            byte[][] geneGenoData = genotypeCodes.get(t); // byte[eQTL_idx][individual_idx]

            numEqtls = geneGenoData.length;
            // Check consistency of individuals for this specific gene if numIndividuals was inferred
            if (numIndividuals > 0 && numEqtls > 0 && (geneGenoData[0] == null || geneGenoData[0].length != numIndividuals)) {
                // This indicates inconsistent data structure: numIndividuals inferred from one gene
                // doesn't match another gene's structure. This should ideally be an error.
                // For now, we proceed, but it might lead to issues if this gene has fewer individuals.
                // System.err.println("Warning: Inconsistent number of individuals for gene " + t);
            }


            double[] r_ti_effects = new double[numEqtls]; // Effect sizes for eQTLs of gene t
            for (int i = 0; i < numEqtls; i++) {
                // r_ti_effects[i] = random.nextGaussian(); // r_ti ~ N(0,1)
                r_ti_effects[i] = EQTL_SCALE;
                //r_ti_effects[i] = Math.abs(r_ti_effects[i] * EQTL_Scale);
            }

            double[] currentGeneIndividualGeneticValues = new double[numIndividuals]; // Used for variance calculation

            for (int indiv = 0; indiv < numIndividuals; indiv++) {
                double sumGeneticEffect = 0.0;
                for (int i = 0; i < numEqtls; i++) {
                    if (geneGenoData[i] != null && geneGenoData[i].length > indiv) { // Check individual exists for this eQTL
                        byte genotype = geneGenoData[i][indiv]; // g_ti
                        if (genotype < 0) continue;
                        sumGeneticEffect += genotype * fx * r_ti_effects[i];
                    }
                }
                geneExpressionValues[t][indiv] = sumGeneticEffect;
                currentGeneIndividualGeneticValues[indiv] = sumGeneticEffect;
            }

            double varGeneticComponent_t = calculatePopulationVariance(currentGeneIndividualGeneticValues);
            double sigma_1t_sq = varGeneticComponent_t / H_E_SQ_COMMON - varGeneticComponent_t;
            if (sigma_1t_sq <= 0) {
                System.err.println("The variance of random noise for gene expression is less than 0");
                System.exit(1);
            }
            sigma_1t_sq = Math.sqrt(sigma_1t_sq);

            for (int indiv = 0; indiv < numIndividuals; indiv++) {
                double epsilon_1tx = random.nextGaussian() * sigma_1t_sq;
                geneExpressionValues[t][indiv] = geneExpressionValues[t][indiv] + epsilon_1tx;
            }
        }
        return geneExpressionValues;
    }

    public float[][] simuGeneExpression0(List<byte[][]> genotypeCodes, int startIndex, int endIndex, double age) {

        if (genotypeCodes == null || genotypeCodes.isEmpty()) {
            return new float[0][0];
        }

        int numGenes = genotypeCodes.size();

        // Robustly determine numIndividuals by checking all genes
        int totalIndividuals = genotypeCodes.get(0)[0].length;
        int effectiveIndividuals = endIndex - startIndex;
        // If numIndividuals is still 0, it means no gene provided a clear individual count through eQTLs.
        // Output arrays will have 0 columns.

        float[][] geneExpressionValues = new float[numGenes][effectiveIndividuals];

        double fx = calculateMeanExpressionProfile(age);
        int numEqtls = 0;
        for (int t = 0; t < numGenes; t++) {
            byte[][] geneGenoData = genotypeCodes.get(t); // byte[eQTL_idx][individual_idx]

            numEqtls = geneGenoData.length;
            double[] r_ti_effects = new double[numEqtls]; // Effect sizes for eQTLs of gene t
            for (int i = 0; i < numEqtls; i++) {
                // r_ti_effects[i] = random.nextGaussian(); // r_ti ~ N(0,1)
                r_ti_effects[i] = EQTL_SCALE;
                //r_ti_effects[i] = Math.abs(r_ti_effects[i] * EQTL_Scale);
            }

            double[] currentGeneIndividualGeneticValues = new double[totalIndividuals]; // Used for variance calculation

            for (int indiv = 0; indiv < totalIndividuals; indiv++) {
                double sumGeneticEffect = 0.0;
                for (int i = 0; i < numEqtls; i++) {
                    if (geneGenoData[i] != null && geneGenoData[i].length > indiv) { // Check individual exists for this eQTL
                        byte genotype = geneGenoData[i][indiv]; // g_ti
                        if (genotype < 0) continue;
                        sumGeneticEffect += genotype * fx * r_ti_effects[i];
                    }
                }
                if (indiv >= startIndex && indiv < endIndex)
                    geneExpressionValues[t][indiv - startIndex] = (float) sumGeneticEffect;
                currentGeneIndividualGeneticValues[indiv] = sumGeneticEffect;
            }

            double varGeneticComponent_t = calculatePopulationVariance(currentGeneIndividualGeneticValues);
            double sigma_1t_sq = varGeneticComponent_t / H_E_SQ_COMMON - varGeneticComponent_t;
            if (sigma_1t_sq <= 0) {
                System.err.println("The variance of random noise for gene expression is less than 0");
                System.exit(1);
            }
            sigma_1t_sq = Math.sqrt(sigma_1t_sq);

            for (int indiv = 0; indiv < effectiveIndividuals; indiv++) {
                double epsilon_1tx = random.nextGaussian() * sigma_1t_sq;
                geneExpressionValues[t][indiv] = geneExpressionValues[t][indiv] + (float) epsilon_1tx;
            }
        }
        return geneExpressionValues;
    }


    /**
     * 优化后的基因表达模拟函数。
     *
     * @param age 年龄，用于计算基础表达水平。
     * @return 一个 float 数组，表示指定范围内个体的基因表达值 a float array, representing gene expression values for individuals in the specified range.
     */
    public double[][] simuAgeSpecificGeneExpressionSimple(int numGenes, int effectiveIndividuals, double age) {
        double[][] geneExpressionValues = new double[numGenes][effectiveIndividuals];
        double baseMean = 0;
        if (C_COMMON >= 0) {
            baseMean = calculateMeanExpressionProfile(age) * EQTL_SCALE;
        }
        for (int geneIndex = 0; geneIndex < numGenes; geneIndex++) {
            for (int individualIndex = 0; individualIndex < effectiveIndividuals; individualIndex++) {
                double noise = random.nextGaussian();
                geneExpressionValues[geneIndex][individualIndex] += (float) (noise + baseMean);
            }

        }
        return geneExpressionValues;
    }


    /**
     * 优化后的基因表达模拟函数。
     *
     * @param genotypeCodes 基因型数据列表。每个元素代表一个基因，为 byte[eQTL_idx][individual_idx]。
     * @param startIndex    需要计算的个体起始索引（包含）。
     * @param endIndex      需要计算的个体结束索引（不包含）。
     * @param age           年龄，用于计算基础表达水平。
     * @return 一个 float 数组，表示指定范围内个体的基因表达值 a float array, representing gene expression values for individuals in the specified range.
     */
    public double[][] simuSpecificGeneExpression(List<byte[][]> genotypeCodes, int startIndex, int endIndex, double age) {

        // --- 优化 1: 边界条件检查更清晰 ---
        if (genotypeCodes == null || genotypeCodes.isEmpty()) {
            return new double[0][0];
        }
        if (startIndex < 0 || endIndex <= startIndex) {
            throw new IllegalArgumentException("Invalid start/end indices.");
        }

        int numGenes = genotypeCodes.size();

        // --- 优化 2: 健壮地确定个体总数 ---
        int totalIndividuals = genotypeCodes.get(0)[0].length;
        if (totalIndividuals == 0) {
            return new double[numGenes][0]; // 如果没有个体数据，返回正确的维度
        }

        // 确保 endIndex 不超过实际范围
        endIndex = Math.min(endIndex, totalIndividuals);
        int effectiveIndividuals = endIndex - startIndex;

        double[][] geneExpressionValues = new double[numGenes][effectiveIndividuals];

        // --- 优化 3: 预先计算不变的值 ---
        // 原始代码中 r_ti_effects[i] 总是 EQTL_SCALE, fx 也是固定的
        // 因此 fx * r_ti_effects[i] 对于所有基因和 eQTL 都是一个常量
        double baseEffect = calculateMeanExpressionProfile(age) * EQTL_SCALE;

        // --- 优化 4: 重用内存以减少GC压力 ---
        // 这个数组在基因循环外创建，并在每次循环中重用
        double[] currentGeneIndividualGeneticValues = new double[totalIndividuals];

        for (int geneIndex = 0; geneIndex < numGenes; geneIndex++) {
            byte[][] geneGenoData = genotypeCodes.get(geneIndex); // byte[eQTL_idx][individual_idx]
            if (geneGenoData == null || geneGenoData.length == 0) {
                // 如果某个基因没有 eQTL 数据，其表达值可以设为0或根据需要处理
                continue;
            }

            float[][] geneGenoDataStd = Utility.normalizeSNP2DParallelOptimized(geneGenoData);
            int numEqtls = geneGenoData.length;
            // --- 优化 5: 移除不必要的 r_ti_effects 数组创建 ---
            // 直接使用预先计算的 baseEffect

            // 第一遍循环：计算所有个体的遗传效应值
            // Arrays.fill(currentGeneIndividualGeneticValues, 0.0); // 如果后续循环是累加，则需要清零。这里是赋值，所以不需要。
            for (int individualIndex = 0; individualIndex < totalIndividuals; individualIndex++) {
                double sumGeneticEffect = 0.0;
                for (int eqtlIndex = 0; eqtlIndex < numEqtls; eqtlIndex++) {
                    // 安全检查：确保eQTL数据和个体索引有效
                    if (geneGenoDataStd[eqtlIndex] != null && geneGenoDataStd[eqtlIndex].length > individualIndex) {
                        float genotype = geneGenoDataStd[eqtlIndex][individualIndex];
                        // -1 通常表示缺失值
                        if (Float.isNaN(genotype)) {
                            continue;
                        }
                        sumGeneticEffect += genotype * baseEffect;
                    }
                }

                // 存储当前基因在所有个体上的遗传效应值，用于后续方差计算
                currentGeneIndividualGeneticValues[individualIndex] = sumGeneticEffect;

                // 如果个体在目标范围内，直接存入结果数组（此时还没有加噪声）
                if (individualIndex >= startIndex && individualIndex < endIndex) {
                    geneExpressionValues[geneIndex][individualIndex - startIndex] = (float) sumGeneticEffect;
                }
            }

            // 第二步：基于群体遗传效应计算噪声标准差
            double varGeneticComponent_t = calculatePopulationVariance(currentGeneIndividualGeneticValues);

            // 避免除以零或负数开方
            if (H_E_SQ_COMMON <= 0 || H_E_SQ_COMMON >= 1) {
                // --- 优化 6: 改进错误处理 ---
                throw new IllegalStateException("Heritability (H_E_SQ_COMMON) must be between 0 and 1.");
            }

            double sigma_1t_sq = (varGeneticComponent_t / H_E_SQ_COMMON) - varGeneticComponent_t;

            if (sigma_1t_sq <= 0) {
                // 方差为负可能是由于浮点数精度问题或遗传方差几乎为0导致。
                // 此时可以认为噪声为0，而不是终止程序。
                // KggAppRuntime.GlobalLogger.warn("The heritability of gene expression by eQTL is {} when the age is {}.",sigma_1t_sq,age);
                sigma_1t_sq = 0;
            }

            double noiseStdDev = Math.sqrt(sigma_1t_sq);

            // 第三步：为目标范围内的个体添加随机噪声
            // 只有当噪声标准差大于0时才需要添加
            if (noiseStdDev > 0) {
                for (int i = 0; i < effectiveIndividuals; i++) {
                    double noise = random.nextGaussian() * noiseStdDev;
                    geneExpressionValues[geneIndex][i] += (float) noise;
                }
            }
        }
        return geneExpressionValues;
    }

    /**
     * 2) Simulates total gene expression by adding random error to the genetic component.
     * E_tx = E_tx_genetic + epsilon_1tx
     * where epsilon_1tx ~ N(0, sigma_1t^2)
     *
     * @param geneticExpressionValues float[gene_idx][individual_idx] from simuGeneExpressionGeneticComponent.
     * @param geneNum                 Number of genes (should match geneticExpressionValues.length).
     * @return float[gene_idx][individual_idx] storing total gene expression.
     */
    public double[][] simuGeneExpressionTotal(double[][] geneticExpressionValues, int geneNum, boolean useStandard) { // geneNum can be derived from geneticExpressionValues.length
        if (geneticExpressionValues == null || geneticExpressionValues.length == 0) {
            return new double[0][0];
        }

        int numIndividuals = 0;
        if (geneNum > 0 && geneticExpressionValues[0] != null) {
            numIndividuals = geneticExpressionValues[0].length;
        }


        DoubleArrayList allValues = new DoubleArrayList();
        double randNorm;
        for (int t = 0; t < geneticExpressionValues.length; t++) {
            for (int indiv = 0; indiv < numIndividuals; indiv++) {
                allValues.add(geneticExpressionValues[t][indiv]);
            }
        }
        double[][] totalExpressionValues = new double[geneNum][numIndividuals];
        double mean = Descriptive.mean(allValues);
        double sd = Descriptive.sampleVariance(allValues, mean);
        sd = Math.sqrt(sd);
        if (useStandard) {
            mean = 0;
            sd = 1;
        }
        for (int t = 0; t < geneNum; t++) {
            for (int indiv = 0; indiv < numIndividuals; indiv++) {
                randNorm = random.nextGaussian();
                totalExpressionValues[t][indiv] = (sd * randNorm + mean);
            }
        }
        return totalExpressionValues;
    }

    public double[] simuLiability(List<byte[][]> genotypeCodes) {
        // return simuLiability(genotypeCodes, C_COMMON);
        return simulateLiabilityOptimized(genotypeCodes, C_COMMON);

    }

    /**
     * 3) Simulates disease liability based on gene expression.
     * L_x = sum_{t=1 to s} (w_t * E_tx) + epsilon_2x
     *
     * @param genotypeCodes DList where each element is a byte[][] for a gene.
     * @param age           The age 'x' for expression and liability calculation.
     * @return float[individual_idx] storing the liability for each individual.
     */
    public double[] simulateLiabilityOptimized(List<byte[][]> genotypeCodes, double age) {
        if (genotypeCodes == null || genotypeCodes.isEmpty()) {
            return new double[0];
        }

        final int numGenes = genotypeCodes.size();

        // 健壮地确定个体数量
        int numIndividuals = 0;
        for (byte[][] geneGenotype : genotypeCodes) {
            if (geneGenotype != null && geneGenotype.length > 0 &&
                    geneGenotype[0] != null && geneGenotype[0].length > 0) {
                numIndividuals = geneGenotype[0].length;
                break;
            }
        }

        if (numIndividuals == 0) {
            return new double[0];
        }

        // 如果没有遗传贡献，直接返回标准正态分布的随机数
        if (H_G_SQ_LIABILITY == 0) {
            double[] liabilities = new double[numIndividuals];
            for (int i = 0; i < numIndividuals; i++) {
                liabilities[i] = random.nextGaussian();
            }
            return liabilities;
        }

        // --- 核心优化：使用一维数组进行累加，避免创建巨大的二维数组 ---
        // 存储每个个体由基因决定的总效应
        double[] totalGeneGeneticComponent = new double[numIndividuals];
        // 存储每个个体由环境决定的总效应（用于后续方差计算）
        double[] totalGeneEnvironmentalComponent = new double[numIndividuals];

        final double meanExpressionProfile = calculateMeanExpressionProfile(age);

        // 临时数组，在每个基因循环中重用，存储当前基因对每个个体的遗传值
        double[] currentGeneGeneticValues = new double[numIndividuals];

        // 遍历每个基因，计算其贡献并累加
        double perSNPH2, perGeneH2 = H_G_SQ_LIABILITY / numGenes;
        perGeneH2 = Math.sqrt(perGeneH2);
        for (int geneIndex = 0; geneIndex < numGenes; geneIndex++) {
            byte[][] geneGenoData = genotypeCodes.get(geneIndex);

            if (geneGenoData == null || geneGenoData.length == 0) {
                continue; // 跳过没有数据的基因
            }
            final int numEqtls = geneGenoData.length;

            // 1. 计算当前基因的 eQTL 效应大小 (r_ti)
            double[] eqtlEffectSizes = new double[numEqtls];
            perSNPH2 = H_E_SQ_COMMON / numEqtls;
            perSNPH2 = Math.sqrt(perSNPH2);
            for (int eqtlIndex = 0; eqtlIndex < numEqtls; eqtlIndex++) {
                eqtlEffectSizes[eqtlIndex] = random.nextGaussian() * perSNPH2 * EQTL_SCALE; // r_ti ~ N(0,1)
//                // 原始代码使用了固定值0.5，这里保留该逻辑
//                double effect = 0.5;
//                eqtlEffectSizes[eqtlIndex] = Math.abs(effect * EQTL_SCALE);
            }
            float[][] geneGenoDataStd = Utility.normalizeSNP2DParallelOptimized(geneGenoData);

            // 2. 计算当前基因对每个个体的遗传效应 (G_tx)
            Arrays.fill(currentGeneGeneticValues, 0.0);
            for (int individualIndex = 0; individualIndex < numIndividuals; individualIndex++) {
                double sumGeneticEffect = 0.0;
                for (int eqtlIndex = 0; eqtlIndex < numEqtls; eqtlIndex++) {
                    // 确保数据安全访问
                    if (geneGenoDataStd[eqtlIndex] != null && geneGenoDataStd[eqtlIndex].length > individualIndex) {
                        float genotype = geneGenoDataStd[eqtlIndex][individualIndex];
                        if (!Float.isNaN(genotype)) {
                            sumGeneticEffect += genotype * meanExpressionProfile * eqtlEffectSizes[eqtlIndex];
                        }
                    }
                }
                currentGeneGeneticValues[individualIndex] = sumGeneticEffect;
            }

            // 3. 计算当前基因遗传效应的方差，并推导出环境噪声的标准差
            double varGeneticComponentForGene = calculatePopulationVariance(currentGeneGeneticValues);

            // 避免除以零或负数开根
            if (varGeneticComponentForGene <= 0 || H_E_SQ_COMMON == 0) {
                continue; // 如果遗传方差为0，则环境噪声也为0，直接跳过
            }

            double varEnvironmentalForGene = varGeneticComponentForGene / H_E_SQ_COMMON - varGeneticComponentForGene;
            if (varEnvironmentalForGene <= 0) {
                System.err.println("Warning: Variance of random noise for gene expression is non-positive for gene " + geneIndex);
                continue; // 跳过此基因
            }
            double stdEnvironmentalForGene = Math.sqrt(varEnvironmentalForGene);

            double geneEffect = random.nextGaussian() * perGeneH2;
            // 4. 计算环境效应 (E_tx) 并将遗传和环境贡献累加到总和中
            for (int individualIndex = 0; individualIndex < numIndividuals; individualIndex++) {
                // 累加加权后的遗传效应
                totalGeneGeneticComponent[individualIndex] += currentGeneGeneticValues[individualIndex] * geneEffect * W_T_LIABILITY;

                // 计算并累加加权后的环境效应
                double environmentalNoise = random.nextGaussian() * stdEnvironmentalForGene;
                totalGeneEnvironmentalComponent[individualIndex] += environmentalNoise * geneEffect * W_T_LIABILITY;
            }
        }

        // 5. 计算最终负债的附加随机噪声
        double varTotalGeneticLiability = calculatePopulationVariance(totalGeneGeneticComponent);
        double varTotalEnvironmentalLiability = calculatePopulationVariance(totalGeneEnvironmentalComponent);

        double finalNoiseVariance = 0;
        // 确保 H_G_SQ_LIABILITY 不为0，避免除零错误
        if (H_G_SQ_LIABILITY > 0) {
            finalNoiseVariance = varTotalGeneticLiability * (1 - H_G_SQ_LIABILITY) / H_G_SQ_LIABILITY - varTotalEnvironmentalLiability;
        }

        double stdDevFinalNoise = 0;
        if (finalNoiseVariance > 0) {
            stdDevFinalNoise = Math.sqrt(finalNoiseVariance);
        } else {
            System.err.println("Warning: The variance of random noise for liability is non-positive. " +
                    "You are suggested to increase the heritability in '--xqtl-gene' or decrease that in '--phenotype-gene'.");
        }

        // 6. 合成最终的负债值
        double[] liabilities = new double[numIndividuals];
        for (int i = 0; i < numIndividuals; i++) {
            double finalNoise = (stdDevFinalNoise > 0) ? random.nextGaussian() * stdDevFinalNoise : 0;
            liabilities[i] = (totalGeneGeneticComponent[i] + totalGeneEnvironmentalComponent[i] + finalNoise);
        }

        return liabilities;
    }

    // --- Main method for demonstration/testing ---
    public static void main(String[] args) {
        // --- Setup Example Data ---
        int numGenes = 100;
        int numIndividuals = 100000; // Must be > 0 for meaningful test
        int maxEqtlsPerGene = 5;
        RandomGenerator random = new Well44497b(45);
        GeneExpressionLiabilitySimulator simulator = new GeneExpressionLiabilitySimulator(
                0.05, 0.25, 0.1, 1, random);
        List<byte[][]> genotypeCodes = DList.init();
        for (int g = 0; g < numGenes; g++) {
            int numEqtlsForThisGene = random.nextInt(maxEqtlsPerGene) + 1;
            // To test 0 eQTLs:
            // if (g == 0) numEqtlsForThisGene = 0;

            byte[][] geneData = new byte[numEqtlsForThisGene][numIndividuals];
            // If numEqtlsForThisGene is 0, geneData is byte[0][numIndividuals], which is fine.
            // The loops for eQTLs will not run for that gene.

            for (int e = 0; e < numEqtlsForThisGene; e++) {
                for (int i = 0; i < numIndividuals; i++) {
                    geneData[e][i] = (byte) random.nextInt(3); // 0, 1, or 2
                }
            }
            genotypeCodes.add(geneData);
        }

        double age = 20.0;
        DoubleDList errorVariances = DoubleDList.init();

        // --- Test Function 1 ---
        System.out.println("--- Simulating Genetic Component of Gene Expression (Function 1) ---");
        double[][] geneticExpr = simulator.simuAgenSpecificGeneExpression(genotypeCodes, age);
        System.out.println("Generated genetic expression for " + geneticExpr.length + " genes and " +
                (geneticExpr.length > 0 && geneticExpr[0] != null ? geneticExpr[0].length : 0) + " individuals.");
        System.out.println("Error variances (sigma_1t^2) for each gene: " + errorVariances);
        if (geneticExpr.length > 0 && geneticExpr[0] != null && geneticExpr[0].length > 0) {
            System.out.println("Example genetic expression (Gene 0, Indiv 0): " + geneticExpr[0][0]);
        }
        System.out.println();


        // --- Test Function 2 ---
        System.out.println("--- Simulating Total Gene Expression (Function 2) ---");
        double[][] totalExpr = simulator.simuGeneExpressionTotal(geneticExpr, numGenes * 10, true); // numGenes here is illustrative
        System.out.println("Generated total expression for " + totalExpr.length + " genes and " +
                (totalExpr.length > 0 && totalExpr[0] != null ? totalExpr[0].length : 0) + " individuals.");
        if (totalExpr.length > 0 && totalExpr[0] != null && totalExpr[0].length > 0) {
            System.out.println("Example total expression (Gene 0, Indiv 0): " + totalExpr[0][0]);
            if (geneticExpr.length > 0 && geneticExpr[0] != null && geneticExpr[0].length > 0 && errorVariances.size() > 0) {
                double gene0ErrVar = errorVariances.get(0);
                if (!Double.isNaN(gene0ErrVar) && gene0ErrVar > 0 && !Double.isInfinite(gene0ErrVar)) {
                    System.out.println("Difference (should be epsilon_1,0,0): " + (totalExpr[0][0] - geneticExpr[0][0]));
                } else {
                    System.out.println("Error variance for gene 0 is " + gene0ErrVar + ", difference may not be a simple epsilon.");
                }
            }
        }
        System.out.println();

        // --- Test Function 3 ---
        System.out.println("--- Simulating Disease Liability (Function 3) ---");
        double[] liabilities = simulator.simulateLiabilityOptimized(genotypeCodes, age);
        System.out.println("Generated liabilities for " + liabilities.length + " individuals.");
        if (liabilities.length > 0) {
            System.out.println("Example liability (Indiv 0): " + liabilities[0]);
        }
        System.out.println();


        System.out.println("--- Testing Edge Case: Heritability = 0 ---");
        final double original_H_E_SQ_COMMON = 0.05; // Save to restore
        // H_E_SQ_COMMON = 0.0; // This would require GeneExpressionLiabilitySimulator.H_E_SQ_COMMON to be non-final
        // To test this, you'd need to modify the H_E_SQ_COMMON constant or make it a parameter.
        // For now, assume calculateErrorVarianceFromHeritability handles it as per its logic.
        // If H_E_SQ_COMMON is 0 and varGeneticComponent_t > 0, sigma_1t_sq will be POSITIVE_INFINITY.
        // System.out.println("Temporarily setting H_E_SQ_COMMON to 0 for a test run (not actually changed in this static setup).");
        // float[][] geneticExprH0 = simuGeneExpressionGeneticComponent(genotypeCodes, age, errorVariances);
        // float[][] totalExprH0 = simuGeneExpressionTotal(geneticExprH0, errorVariances, numGenes);
        // System.out.println("Example total expression (Gene 0, Indiv 0) with H_E_SQ_COMMON=0: " + (totalExprH0.length > 0 && totalExprH0[0].length > 0 ? totalExprH0[0][0] : "N/A")); // Expect Inf or -Inf
        // Restore H_E_SQ_COMMON = original_H_E_SQ_COMMON;
    }
}