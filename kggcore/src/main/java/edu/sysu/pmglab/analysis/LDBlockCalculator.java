package edu.sysu.pmglab.analysis;

import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.linkagedisequilibrium.GenotypeLD;

import java.util.List;

/**
 * 全局LD区块计算工具类
 * 提供两种对外方法：(source为包含基因型的GTB文件)
 * 1. calculateBlockBoundaries(String source)
 * 2. calculateBlockBoundaries(List<Variant> variants)
 *
 */
public class LDBlockCalculator {
    // 配置参数（默认值）
    private int windowSize = 100_000;
    private float violatorPercent = 0.15f;
    private float maxR2 = 0.1f;
    private float initR2 = 0.01f;
    private float incR2 = 0.015f;
    private float decayFactor = 0.9f;
    private int minBlockSize = 0;
    private int maxBlockSize = 1000;
    private int minValidSample;
    private float minValidSamplePercent = 0.5f;

    public LDBlockCalculator() {
    }

    // 参数设置方法链
    public LDBlockCalculator setWindowSize(int windowSize) {
        this.windowSize = windowSize;
        return this;
    }

    public LDBlockCalculator setViolatorPercent(float violatorPercent) {
        this.violatorPercent = violatorPercent;
        return this;
    }

    public LDBlockCalculator setInitR2(float initR2) {
        this.initR2 = initR2;
        return this;
    }

    public LDBlockCalculator setMaxR2(float maxR2) {
        this.maxR2 = maxR2;
        return this;
    }

    public LDBlockCalculator setIncR2(float incR2) {
        this.incR2 = incR2;
        return this;
    }

    public LDBlockCalculator setDecayFactor(float decayFactor) {
        this.decayFactor = decayFactor;
        return this;
    }

    public LDBlockCalculator setMinBlockSize(int minBlockSize) {
        this.minBlockSize = minBlockSize;
        return this;
    }

    public LDBlockCalculator setMaxBlockSize(int maxBlockSize) {
        this.maxBlockSize = maxBlockSize;
        return this;
    }

    public LDBlockCalculator setMinValidSamplePercent(float minValidSamplePercent) {
        this.minValidSamplePercent = minValidSamplePercent;
        return this;
    }

    // ================== 对外接口方法 ================== //
    public IntDList calculateBlockBoundaries(List<Variant> variants) {
        return computeBlockBoundaries(variants);
    }


    // ================== 核心计算方法 ================== //
    private IntDList computeBlockBoundaries(List<Variant> variants) {
        minValidSample = Math.round(variants.get(0).getGenotypes().size() * minValidSamplePercent);
        int numVariants = variants.size();

        IntDList boundaries = IntDList.init();
        if (numVariants == 0) return boundaries;
        if (numVariants == 1) {
            boundaries.add(0);
            boundaries.add(1);
            return boundaries;
        }

        boundaries.add(0);
        float currentR2 = initR2;

        for (int i = 0; i < numVariants; i++) {
            int screenLength = calculateScreenLength(variants, i, numVariants);
            if (screenLength == 0) continue;

            if (isViolatedInScreen(variants, i, screenLength, currentR2)) {
                int lastBoundary = boundaries.lastGet(0);
                if (checkReverseViolation(variants, lastBoundary, i, screenLength, currentR2)) {
                    boundaries.add(i + 1);
                }
            }
        }


        if (boundaries.lastGet(0) != numVariants) {
            boundaries.add(numVariants);
        }

        // 递归分解大块
        IntDList newBoundaries = IntDList.init();
        newBoundaries.add(boundaries.get(0));

        for (int i = 0; i < boundaries.size() - 1; i++) {
            int start = boundaries.get(i);
            int end = boundaries.get(i + 1);
            int blockSize = end - start;

            if (blockSize > maxBlockSize) {
                newBoundaries.addAll(recursiveSplit(variants, start, end, initR2));
            } else {
                newBoundaries.add(end);
            }
        }

        return mergeSmallBlocks(newBoundaries);
    }

    /**
     * 合并过小的 LD block 分界点。
     */
    public IntDList mergeSmallBlocks(IntDList boundaries) {
        if (minBlockSize <= 1) {
            return boundaries;
        }

        IntDList merged = IntDList.init();
        merged.add(boundaries.get(0));
        int prevIndex = 0;
        int i = 1;

        while (i < boundaries.size()) {
            if (boundaries.get(i) - boundaries.get(prevIndex) >= minBlockSize) {
                int j = i + 1;
                while (j < boundaries.size() && boundaries.get(j) - boundaries.get(j - 1) < minBlockSize) {
                    j++;
                }
                if (boundaries.get(j - 1) - boundaries.get(i) < minBlockSize) {
                    merged.add(boundaries.get(j - 1));
                    prevIndex = j - 1;
                } else {
                    merged.add(boundaries.get(i));
                    prevIndex = i;
                }
                i = prevIndex + 1;
                continue;
            }
            i++;
        }

        if (merged.lastGet(0) != boundaries.lastGet(0)) {
            if (boundaries.lastGet(0) - merged.lastGet(0) <= minBlockSize) {
                if (merged.lastGet(0) > 0) {
                    merged.lastSet(0, boundaries.lastGet(0));
                } else {
                    merged.add(boundaries.lastGet(0));
                }
            } else {
                merged.add(boundaries.lastGet(0));
            }
        }

        return merged;
    }


    // ================== 区块递归计算核心算法 ================== //

    private IntDList recursiveSplit(List<Variant> variants, int start, int end, float currentR2) {
        IntDList internalBoundaries = IntDList.init(start);
        int pos = start;

        while (pos < end) {
            int screenLength = calculateScreenLength(variants, pos, end);
            if (screenLength == 0) {
                pos++;
                continue;
            }

            if (isViolatedInScreen(variants, pos, screenLength, currentR2)) {
                int reverseStart = internalBoundaries.isEmpty() ? start : internalBoundaries.lastGet(0);
                if (checkReverseViolation(variants, reverseStart, pos, screenLength, currentR2)) {
                    internalBoundaries.add(pos + 1);
                    pos++;
                    continue;
                }
            }
            pos++;
        }

        internalBoundaries.add(end);
        IntDList result = IntDList.init();
        int prev = start;
        for (int i = 0; i < internalBoundaries.size(); i++) {
            int next = internalBoundaries.get(i);
            int subBlockSize = next - prev;
            if (subBlockSize > maxBlockSize && currentR2 + incR2 <= maxR2) {
                result.addAll(recursiveSplit(variants, prev, next, currentR2 + incR2));
            } else {
                result.add(next);
            }
            prev = next;
        }

        return result;
    }

    private int calculateScreenLength(List<Variant> variants, int currentIndex, int end) {
        Variant current = variants.get(currentIndex);
        int count = 0;
        for (int j = currentIndex + 1; j < Math.min(variants.size(), end); j++) {
            Variant next = variants.get(j);
            if (next.getChromosome() != current.getChromosome()) break;
            if (next.getPosition() - current.getPosition() > windowSize) break;
            count++;
        }
        return count;
    }

    private boolean checkReverseViolation(List<Variant> variants, int reverseStart, int currentIndex, int screenLength, float currentR2) {
        for (int k = currentIndex - 1; k >= reverseStart; k--) {
            double totalViolation = 0;
            double normalization = 1 - Math.pow(decayFactor, screenLength);

            for (int j = 1; j <= screenLength; j++) {
                int targetIndex = currentIndex + j;
                if (targetIndex >= variants.size()) break;

                float r2 = computeR2(variants, k, targetIndex);
                if (r2 > currentR2) {
                    totalViolation += (1 - decayFactor) * Math.pow(decayFactor, j - 1) / normalization;
                    if (totalViolation > violatorPercent) {
                        return false;
                    }
                }
            }
        }
        return true;
    }

    private boolean isViolatedInScreen(List<Variant> variants, int startIndex, int screenLength, float currentR2) {
        double totalViolation = 0;
        double normalization = 1 - Math.pow(decayFactor, screenLength);

        for (int j = 1; j <= screenLength; j++) {
            int targetIndex = startIndex + j;
            if (targetIndex >= variants.size()) break;

            float r2 = computeR2(variants, startIndex, targetIndex);
            if (r2 > currentR2) {
                totalViolation += (1 - decayFactor) * Math.pow(decayFactor, j - 1) / normalization;
                if (totalViolation > violatorPercent) {
                    return false;
                }
            }
        }
        return true;
    }


    private float computeR2(List<Variant> variants, int index1, int index2) {
        IRecord record = GenotypeLD.INSTANCE.map(variants.get(index1), variants.get(index2));
        if ((int) record.get("VALID_N") >= minValidSample) {
            return record.get("R^2");
        }
        return Float.NaN;
    }
}
