package edu.sysu.pmglab.kggsv.task.merge.gene.collection;

import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;

/**
 * 结构体：存储参考基因及对应相关联的 RNA 记录
 * 
 * @author Wenjie Peng
 * @create 2025-12-28
 */
public class RefGeneElement {
    String geneName;
    boolean isCoding;
    int startPos, endPos;
    IntDList relativeRNAIndices = IntDList.init();
    DList<SourceRNARecordWithSVRange> relatedRNAList = DList.init();

    final static String CODING_GENE = "Coding";
    final static String NON_CODING_GENE = "NonCoding";

    public RefGeneElement(String geneName) {
        this.geneName = geneName;
    }

    public IntDList getRelativeRNAIndices() {
        return relativeRNAIndices;
    }

    public DList<SourceRNARecordWithSVRange> getRelatedRNAList() {
        return relatedRNAList;
    }

    public int getRNACount() {
        return relativeRNAIndices.size();
    }

    public String getGeneName() {
        return geneName;
    }

    public String getChromosomeName() {
        return relatedRNAList.get(0).getChr();
    }

    public int getStartPos() {
        return startPos;
    }

    public int getEndPos() {
        return endPos;
    }

    public String getCodingSituation() {
        return isCoding ? CODING_GENE : NON_CODING_GENE;
    }

    /**
     * 清空基因元素，用于复用时避免 relatedRNAList 越积越多导致 OOM。
     */
    public void clear() {
        relativeRNAIndices.clear();
        relatedRNAList.clear();
    }

    public void clearSVIndexByRNAIndex(int rnaIndex, int individualIndex) {
        if (rnaIndex >= 0 && rnaIndex < relatedRNAList.size()) {
            relatedRNAList.get(rnaIndex).clearSVIndexEncoded(individualIndex);
        }
    }

    public int[] getSVRangeTo(int rnaLocalIndex, int individualIndex, int[] range) {
        int encodedRange = relatedRNAList.get(rnaLocalIndex).getSVIndexEncoded(individualIndex);
        return SVIndexRangeEncoding.getRangeTo(encodedRange, range);
    }

    public void setGeneName(String geneName) {
        this.geneName = geneName;
    }

    public void record(int rnaIndex, int individualIndex, int svIndex) {
        relatedRNAList.get(rnaIndex).recordSVIndex(individualIndex, svIndex);
    }

    public void addRNARecord(int relativeIndexOfRNAInBatch, SourceRNARecordWithSVRange rnaRecordWithSVRange) {
        if (relatedRNAList.isEmpty()) {
            isCoding = false;
            startPos = Integer.MAX_VALUE;
            endPos = Integer.MIN_VALUE;
        }
        this.isCoding |= rnaRecordWithSVRange.record.isCodingRNA();
        IntInterval range = rnaRecordWithSVRange.record.getRange();
        this.startPos = Math.min(startPos, range.start());
        this.endPos = Math.max(endPos, range.end());
        
        this.relatedRNAList.add(rnaRecordWithSVRange);
        this.relativeRNAIndices.add(relativeIndexOfRNAInBatch);
    }
}