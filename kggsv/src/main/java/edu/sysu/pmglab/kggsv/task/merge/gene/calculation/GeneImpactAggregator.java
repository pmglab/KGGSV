package edu.sysu.pmglab.kggsv.task.merge.gene.calculation;

public abstract class GeneImpactAggregator {
    private static volatile GeneImpactAggregator INSTANCE;

    public abstract int getOutputDimension();

    public static void setInstance(GeneImpactAggregator aggregator) {
        INSTANCE = aggregator;
    }

    public static GeneImpactAggregator getInstance() {
        if (INSTANCE == null) {
            INSTANCE = DefaultGeneImpactAggregator.create();
        }
        return INSTANCE;
    }

    // ============ 默认实现：取最大值（流式版本） ============
    private static class DefaultGeneImpactAggregator extends GeneImpactAggregator {

        static DefaultGeneImpactAggregator create() {
            return new DefaultGeneImpactAggregator();
        }

        @Override
        public int getOutputDimension() {
            return SVImpactCalculator.getInstance().getOutputDimension();
        }

    }
}