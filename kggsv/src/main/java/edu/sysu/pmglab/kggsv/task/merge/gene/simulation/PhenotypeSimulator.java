package edu.sysu.pmglab.kggsv.task.merge.gene.simulation;

import edu.sysu.pmglab.easytools.quick.PercentileFinder;
import edu.sysu.pmglab.easytools.quick.PhenotypeSampler;
import edu.sysu.pmglab.container.list.FloatDList;
import edu.sysu.pmglab.container.list.IntDList;
import org.apache.commons.math3.random.Well19937c;

import java.util.Map;
import java.util.Random;

/**
 * @author Wenjie Peng
 * @create 2025-08-26 16:57
 * @description
 */
public class PhenotypeSimulator {
    final int seed;
    final float h2;
    final Random random;
    final Well19937c rand;
    final float prevalence;
    float threshold = 0.01f;
    boolean finishDisease = false;
    FloatDList L = FloatDList.init();
    IntDList phenotype = IntDList.init();
    private Map.Entry<IntDList, IntDList> diseaseNormalEntry;

    public PhenotypeSimulator() {
        this(0.001f, 0.01f, 20010604);
    }

    public PhenotypeSimulator(float h2) {
        this(h2, 0.01f, 20010604);
    }

    public PhenotypeSimulator(float h2, float prevalence) {
        this(h2, prevalence, 20010604);
    }

    public PhenotypeSimulator(float h2, float prevalence, int seed) {
        this.h2 = h2;
        this.seed = seed;
        this.prevalence = prevalence;
        rand = new Well19937c(seed);
        random = new Random(seed);
    }

    public PhenotypeSimulator buildPhenotype(FloatDList populationPanAnnotationList) {
        int n = populationPanAnnotationList.size();

        // 扩展数组大小（如果需要）
        phenotype = IntDList.wrap(new int[n]);
        L = FloatDList.wrap(new float[n]);

        // 预计算常量
        boolean isH2Zero = (h2 == 0);
        float prevalenceThreshold = prevalence * n;

        // 第一个循环：阈值处理和统计计算
        float sum = 0;
        float sumOfSquares = 0;
        for (int i = 0; i < n; i++) {
            float v = populationPanAnnotationList.get(i);
            float updatedV = 2 + 2 * (v >= threshold ? v : 0);
            populationPanAnnotationList.set(i, updatedV);

            sum += updatedV;
            sumOfSquares += updatedV * updatedV;
        }

        // 计算方差
        float mean = sum / n;
        float varG = (sumOfSquares / n) - (mean * mean);
        float varE = isH2Zero ? 1 : (1 / h2 - 1) * varG;

        // 第二个循环：计算vL值并同时追踪最值
        float maxL = Float.MIN_VALUE;
        float minL = Float.MAX_VALUE;
        float[] tempL = new float[n];  // 使用临时数组减少set调用

        for (int i = 0; i < n; i++) {
            float vE = (float) (varE * rand.nextGaussian());
            float vL = isH2Zero ? vE : (populationPanAnnotationList.get(i) + vE);

            // 同时更新最值
            if (vL > maxL) maxL = vL;
            if (vL < minL) minL = vL;

            tempL[i] = vL;
        }

        // 批量设置L值
        for (int i = 0; i < n; i++) {
            L.set(i, tempL[i]);
        }

        // 计算第10百分位数
        float find10thPercentile = PercentileFinder.find1stPercentile(tempL);

        // 早期退出检查
        if (find10thPercentile == maxL || find10thPercentile == minL) {
            this.finishDisease = false;
            return this;
        }

        // 最后一个循环：计算疾病状态
        int diseaseCount = 0;
        for (int i = 0; i < n; i++) {
            boolean disease = tempL[i] >= find10thPercentile;
            if (disease) diseaseCount++;
            phenotype.set(i, disease ? 1 : 0);
        }

        this.finishDisease = (prevalenceThreshold < diseaseCount);
        return this;
    }

    public PhenotypeSimulator setThreshold(float threshold) {
        this.threshold = threshold;
        return this;
    }

    public void sample(int n) {
        if (!finishDisease) {
            return;
        }
        diseaseNormalEntry = PhenotypeSampler.samplePhenotypeOptimized(phenotype.toArray(), n, random);
    }

    public float getH2() {
        return h2;
    }

    public int getSampleIndexBySampledIndex(int chooseSize) {
        int diseaseSize = diseaseNormalEntry.getKey().size();
        int status = chooseSize / diseaseSize;
        switch (status) {
            case 0:
                return diseaseNormalEntry.getKey().get(chooseSize);
            case 1:
                return diseaseNormalEntry.getValue().get(chooseSize - diseaseSize);
            default:
                throw new UnsupportedOperationException("");
        }
    }

    public boolean finishDisease() {
        return finishDisease;
    }
}
