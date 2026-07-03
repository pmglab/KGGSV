package edu.sysu.pmglab.kggsv.task.merge.gene.calculation;

import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRNARecord;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

public abstract class SVImpactCalculator {
    private static volatile SVImpactCalculator INSTANCE;

    /**
     * 获取输出向量维度（必须实现）
     */
    public abstract int getOutputDimension();

    /**
     * 计算单个SV对单个RNA的影响（必须实现）
     * @param sdsv SV对象
     * @param rna 单个RNA记录
     * @param output 输出向量（已清零，长度为 getOutputDimension()）
     */
    public abstract void calculateForSingleRNA(StandardDecompositionSV sdsv,
                                               SourceRNARecord rna,
                                               float[] output);

    /**
     * 设置全局计算器实例
     */
    public static void setInstance(SVImpactCalculator calculator) {
        INSTANCE = calculator;
    }

    /**
     * 获取全局计算器实例
     */
    public static SVImpactCalculator getInstance() {
        if (INSTANCE == null) {
            INSTANCE = DefaultSVImpactCalculator.create();
        }
        return INSTANCE;
    }

    private static class DefaultSVImpactCalculator extends SVImpactCalculator {
        private static final int DEFAULT_DIMENSION = 7;

        static DefaultSVImpactCalculator create() {
            return new DefaultSVImpactCalculator();
        }

        @Override
        public int getOutputDimension() {
            return DEFAULT_DIMENSION;
        }

        @Override
        public void calculateForSingleRNA(StandardDecompositionSV sdsv,
                                          SourceRNARecord rna,
                                          float[] output) {
            rna.getCalc().locateProportionTo(sdsv, output);
        }
    }
}