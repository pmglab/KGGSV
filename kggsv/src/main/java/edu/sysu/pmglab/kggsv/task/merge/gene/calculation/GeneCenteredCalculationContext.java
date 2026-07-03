package edu.sysu.pmglab.kggsv.task.merge.gene.calculation;

import java.util.concurrent.LinkedTransferQueue;

public class GeneCenteredCalculationContext {
    LinkedTransferQueue<float[]> SVImpactPool;
    LinkedTransferQueue<float[]> geneImpactPool;
    LinkedTransferQueue<float[]> RNAImpactPool;
    private static volatile GeneCenteredCalculationContext INSTANCE;

    public final int vectorDimension;

    private GeneCenteredCalculationContext(int vectorDimension) {
        this.vectorDimension = vectorDimension;
    }

    private GeneCenteredCalculationContext(int vectorDimension, int threads) {
        this.vectorDimension = vectorDimension;
        this.SVImpactPool = new LinkedTransferQueue<>();
        this.RNAImpactPool = new LinkedTransferQueue<>();
        this.geneImpactPool = new LinkedTransferQueue<>();
        for (int i = 0; i < threads; i++) {
            SVImpactPool.add(new float[vectorDimension]);
            RNAImpactPool.add(new float[vectorDimension]);
            geneImpactPool.add(new float[vectorDimension]);
        }
    }

    /**
     * 自动初始化（从计算器推断维度，不再需要 maxRNACount）
     */
    public static void initializeWithVectorDimension() {
        int dimension = SVImpactCalculator.getInstance().getOutputDimension();
        initializeWithVectorDimension(dimension);
    }

    /**
     * 手动初始化（显式指定维度）
     */
    public static void initializeWithVectorDimension(int vectorDimension) {
        if (INSTANCE == null) {
            synchronized (GeneCenteredCalculationContext.class) {
                if (INSTANCE == null) {
                    INSTANCE = new GeneCenteredCalculationContext(vectorDimension);
                }
            }
        }
    }

    /**
     * 手动初始化（显式指定维度）
     */
    public static void initializeWithThreads(int threads) {
        if (INSTANCE == null) {
            synchronized (GeneCenteredCalculationContext.class) {
                if (INSTANCE == null) {
                    int dimension = SVImpactCalculator.getInstance().getOutputDimension();
                    INSTANCE = new GeneCenteredCalculationContext(dimension, threads);
                }
            }
        }
    }


    public static GeneCenteredCalculationContext getInstance() {
        if (INSTANCE == null) {
            throw new IllegalStateException("GeneCenteredCalculationContext not initialized");
        }
        return INSTANCE;
    }

    public float[] acquireGeneImpact() {
        try {
            return geneImpactPool.take();
        } catch (InterruptedException e) {
            throw new RuntimeException(e);
        }
    }

    public void releaseGeneImpact(float[] geneImpact) {
        geneImpactPool.offer(geneImpact);
    }

    public float[] acquireSVImpact()  {
        try {
            return SVImpactPool.take();
        } catch (InterruptedException e) {
            throw new RuntimeException(e);
        }
    }

    public void releaseSVImpact(float[] svImpact) {
        SVImpactPool.offer(svImpact);
    }

    public float[] acquireRNAImpact()  {
        try {
            return RNAImpactPool.take();
        } catch (InterruptedException e) {
            throw new RuntimeException(e);
        }
    }

    public void releaseRNAImpact(float[] rnaImpact) {
        RNAImpactPool.offer(rnaImpact);
    }
}