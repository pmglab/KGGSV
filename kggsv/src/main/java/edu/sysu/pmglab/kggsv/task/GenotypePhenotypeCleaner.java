package edu.sysu.pmglab.kggsv.task;

import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import edu.sysu.pmglab.kggsv.setting.AssociationOptionSetting;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;
import edu.sysu.pmglab.stat.Summary;

/**
 * 负责对基因型和表型数据进行清洗、过滤和预处理。
 * 将原始数据转换为适用于关联分析的矩阵格式。
 * <p>
 * 样本过滤仅要求协变量完整（若启用）；表型缺失按列保留为 {@link Float#NaN}，
 * 供各性状单独做 complete-case 关联，避免因「任一性状缺失」而丢弃整行样本。
 */
public class GenotypePhenotypeCleaner {
    // Inputs
    private final IntDList packIndivIndexesInPed;
    private final boolean useCov;
    private final boolean standardBeta;

    // Outputs
    private IntDList effectiveECCSampleIds;
    /** float 存储表型矩阵，约为 double[][] 的一半内存占用。 */
    private float[][] phenotypes;
    private double[][] covariates;

    public GenotypePhenotypeCleaner(IntDList packIndivIndexesInPed, GeneralIOOptions generalIOOptions, AssociationOptionSetting AssociationOptionSetting) {
        this.packIndivIndexesInPed = packIndivIndexesInPed;
        this.useCov = generalIOOptions.getPhenotypeInputGroup().phenotypeFileSet.covariableNames != null;
        this.standardBeta = AssociationOptionSetting.getStandardBeta();
    }

    /**
     * 执行数据准备工作
     */
    public void prepareData() {
        filterSamples();
        combineAndStandardize();
    }

    /**
     * 第一步：确定与基因型顺序对齐的有效样本 ECC 索引。
     * 仅剔除协变量缺失的个体；表型缺失在矩阵中保留 NaN，由下游按性状单独处理。
     */
    private void filterSamples() {
        this.effectiveECCSampleIds = IntDList.init(packIndivIndexesInPed.size());
        int subjectNum = packIndivIndexesInPed.size();

        for (int i0 = 0; i0 < subjectNum; i0++) {
            int pedIndex = packIndivIndexesInPed.get(i0);

            if (useCov) {
                double[] covValues = GlobalPedIndividuals.get(pedIndex, "covarTraits");
                if (hasNaN(covValues)) {
                    continue;
                }
            }

            effectiveECCSampleIds.add(i0);
        }
    }

    /**
     * 第二步：根据有效样本构建表型和协变量矩阵，并进行标准化
     */
    private void combineAndStandardize() {
        int effectiveSubjectNum = effectiveECCSampleIds.size();
        if (effectiveSubjectNum == 0) {
            this.phenotypes = new float[0][0];
            this.covariates = new double[0][0];
            return;
        }

        int phenotypeNum = GlobalPedIndividuals.getPhenotypeNames().size();
        int covarNum = useCov ? GlobalPedIndividuals.getCovariableNames().size() : 0;

        // 预分配最终的矩阵，避免动态扩展
        this.phenotypes = new float[phenotypeNum][effectiveSubjectNum];
        double[][] allCov = useCov ? new double[effectiveSubjectNum][covarNum] : null;

        // 填充矩阵
        for (int i = 0; i < effectiveSubjectNum; i++) {
            int pedIndex = packIndivIndexesInPed.get(effectiveECCSampleIds.get(i));

            // 填充表型：缺失值保留 NaN，供各性状单独 complete-case 分析
            double[] phenoValues = GlobalPedIndividuals.get(pedIndex, "phenotypes");
            for (int j = 0; j < phenotypeNum; j++) {
                if (phenoValues != null && j < phenoValues.length && !Double.isNaN(phenoValues[j])) {
                    this.phenotypes[j][i] = (float) phenoValues[j];
                } else {
                    this.phenotypes[j][i] = Float.NaN;
                }
            }

            // 填充协变量
            if (useCov) {
                allCov[i] = GlobalPedIndividuals.get(pedIndex, "covarTraits");
            }

        }

        // 合并协变量和性别
        this.covariates = combineCovariates(allCov, useCov);

        // 标准化表型
        if (standardBeta) {
            standardizePhenotypes();
        }
    }

    private double[][] combineCovariates(double[][] cov, boolean isCovEnabled) {
        int n = effectiveECCSampleIds.size();
        if (!isCovEnabled) return new double[n][0];

        int covDim = cov[0] != null ? cov[0].length : 0;
        double[][] combined = new double[n][covDim];

        for (int i = 0; i < n; i++) {
            int currentCol = 0;

            if (cov[i] != null) {
                System.arraycopy(cov[i], 0, combined[i], currentCol, cov[i].length);
            }
        }
        return combined;
    }

    private void standardizePhenotypes() {
        boolean[] isBinaryPhenotypes = GlobalPedIndividuals.getIsBinaryPhenotypes();
        for (int t = 0; t < phenotypes.length; t++) {
            // 只对非二元（连续）表型进行标准化
            if (isBinaryPhenotypes[t]) continue;

            float[] currentPhenotype = this.phenotypes[t];
            if (countValidPhenotypeValues(currentPhenotype) <= 1) {
                continue;
            }
            double mean = Summary.mean(currentPhenotype);
            double sd = Summary.stddev(currentPhenotype, mean);
            if (sd > 1e-6) {
                for (int i = 0; i < currentPhenotype.length; i++) {
                    if (Float.isNaN(currentPhenotype[i])) {
                        continue;
                    }
                    currentPhenotype[i] = (float) ((currentPhenotype[i] - mean) / sd);
                }
            }
        }
    }

    private boolean hasNaN(double[] array) {
        if (array == null) return true;
        for (double value : array) {
            if (Double.isNaN(value)) return true;
        }
        return false;
    }

    // Getters for results
    public IntDList getEffectiveECCSampleIds() {
        return effectiveECCSampleIds;
    }

    public float[][] getPhenotypes() {
        return phenotypes;
    }

    /** 将单个表型行复制到 dest（供回归 preCalculate 等需要 double[] 的路径复用缓冲）。 */
    public static void copyPhenotypeRow(float[][] phenotypes, int phenotypeIndex, double[] dest) {
        float[] src = phenotypes[phenotypeIndex];
        for (int i = 0; i < src.length; i++) {
            dest[i] = src[i];
        }
    }

    /** 统计单个表型行中非缺失样本数。 */
    public static int countValidPhenotypeValues(float[] phenotypeRow) {
        int count = 0;
        for (float value : phenotypeRow) {
            if (!Float.isNaN(value)) {
                count++;
            }
        }
        return count;
    }

    public double[][] getCovariates() {
        return covariates;
    }
}