package edu.sysu.pmglab.kggsv.task.merge.gene.collection;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;

/**
 * 记录基因批次状态及维护转录本 (RNA) 与基因之间的映射关系
 * 
 * @author Wenjie Peng
 * @create 2025-12-28
 */
public class LoadedGeneBatchForGeneCenteredMerge {
    int totalGenes;
    int minRefLine;
    int maxRefLine;
    DList<RefGeneElement> geneElements;

    private final IntDList rnaToGeneMapping;
    private final IntDList rnaToLocalRNAIdxMapping;
    private final DList<IntDList> geneToRNAMapping;
    private static final LoadedGeneBatchForGeneCenteredMerge instance = new LoadedGeneBatchForGeneCenteredMerge();

    private LoadedGeneBatchForGeneCenteredMerge() {
        geneElements = DList.init();
        geneToRNAMapping = DList.init();
        rnaToGeneMapping = IntDList.init();
        rnaToLocalRNAIdxMapping = IntDList.init();
    }

    public static LoadedGeneBatchForGeneCenteredMerge init(int minRefRNALine, int maxRefRNALine,
                                                           DList<RefGeneElement> geneElements) {
        instance.clear();
        instance.minRefLine = minRefRNALine;
        instance.maxRefLine = maxRefRNALine;
        instance.geneElements = geneElements;
        instance.totalGenes = geneElements.size();

        // 构建 RNA 映射
        for (int geneIndex = 0; geneIndex < instance.totalGenes; geneIndex++) {
            RefGeneElement gene = geneElements.get(geneIndex);
            IntDList rnaIndices = gene.getRelativeRNAIndices();
            instance.geneToRNAMapping.add(rnaIndices);
        }

        // 构建反向映射：RNA -> Gene
        instance.buildRNAToGeneMapping();
        return instance;
    }

    /**
     * 构建 RNA -> Gene 的映射（用于快速查找）
     */
    private void buildRNAToGeneMapping() {
        int expectedSize = maxRefLine - minRefLine;
        // 保证容量充足且被重置
        rnaToGeneMapping.clear();
        rnaToLocalRNAIdxMapping.clear();
        for (int i = 0; i < expectedSize; i++) {
            rnaToGeneMapping.add(-1);
            rnaToLocalRNAIdxMapping.add(-1);
        }
        
        // 填充映射
        for (int geneIdx = 0; geneIdx < totalGenes; geneIdx++) {
            IntDList relatedRNAIndexes = geneToRNAMapping.get(geneIdx);
            for (int i = 0; i < relatedRNAIndexes.size(); i++) {
                int rnaLine = relatedRNAIndexes.get(i);
                rnaToGeneMapping.set(rnaLine, geneIdx);
                rnaToLocalRNAIdxMapping.set(rnaLine, i);
            }
        }
    }

    /**
     * 根据RNA行号获取所属基因索引
     */
    public RefGeneElement getGeneByRNA(int rnaLine) {
        int geneIdx = rnaToGeneMapping.get(rnaLine);
        return geneIdx != -1 ? geneElements.get(geneIdx) : null;
    }

    /**
     * 根据 batch 内相对 RNA 行号，返回其在所属基因 relatedRNAList 中的局部下标。
     */
    public int getLocalRNAIndex(int rnaLine) {
        return rnaToLocalRNAIdxMapping.get(rnaLine);
    }

    public int getMinRefLine() {
        return minRefLine;
    }

    public int getMaxRefLine() {
        return maxRefLine;
    }

    public RefGeneElement getGeneElement(int geneIdx) {
        return geneElements.get(geneIdx);
    }

    /**
     * 强力清理，帮助 GC 回收大规模对象
     */
    private void clear() {
        geneToRNAMapping.clear();
        rnaToGeneMapping.clear();
        rnaToLocalRNAIdxMapping.clear();
        if (geneElements != null) {
            geneElements = null;
        }
    }
}