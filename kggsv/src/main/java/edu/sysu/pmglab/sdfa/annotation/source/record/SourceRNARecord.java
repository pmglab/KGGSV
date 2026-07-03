package edu.sysu.pmglab.sdfa.annotation.source.record;

import edu.sysu.pmglab.easytools.calculator.TranscriptCalculator;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.sdfa.annotation.source.SourceHeader;

/**
 * @author Wenjie Peng
 * @create 2024-09-07 07:52
 * @description
 */
public class SourceRNARecord implements SourceRecord {
    String chr;
    byte strand;
    int[] exons;
    int numOfRNAForGene;
    volatile TranscriptCalculator calc;
    String nameOfRNA, nameOfGene;
    IntInterval codingRange, range;
    int indexOfRNA, indexOfFile, indexOfContig;

    public static int UPSTREAM_DISTANCE = 2000;
    public static int DOWNSTREAM_DISTANCE = 2000;

    @Override
    public int getIndexOfFile() {
        return indexOfFile;
    }

    @Override
    public int getIndexOfContig() {
        return indexOfContig;
    }

    public static SourceRNARecord loadCoordinateFromPartialReader(IRecord record) {
        SourceRNARecord rnaRecord = new SourceRNARecord();
        rnaRecord.indexOfContig = record.get(0);
        rnaRecord.range = record.get(1);
        return rnaRecord;
    }

    @Override
    public IntInterval getInterval() {
        return range;
    }

    @Override
    public SourceRNARecord setIndexOfFile(int indexOfFile) {
        this.indexOfFile = indexOfFile;
        return this;
    }

    public static SourceRNARecord load(IRecord record) {
        SourceRNARecord rnaRecord = new SourceRNARecord();
        rnaRecord.nameOfGene = record.get(1);
        rnaRecord.numOfRNAForGene = record.get(2);
        rnaRecord.indexOfRNA = record.get(3);
        rnaRecord.nameOfRNA = record.get(4);
        rnaRecord.strand = (byte) (int) record.get(5);
        rnaRecord.range = record.get(6);
        rnaRecord.codingRange = record.get(7);
        rnaRecord.exons = ((IntDList) record.get(8)).toArray();
        return rnaRecord;
    }

    public static SourceRNARecord load(IRecord record, SourceHeader header) {
        SourceRNARecord rnaRecord = new SourceRNARecord();
        rnaRecord.chr = header.getChromosomeBySourceIndex(record.get(0)).getName();
        rnaRecord.nameOfGene = record.get(1);
        rnaRecord.numOfRNAForGene = record.get(2);
        rnaRecord.indexOfRNA = record.get(3);
        rnaRecord.nameOfRNA = record.get(4);
        rnaRecord.strand = (byte) (int) record.get(5);
        rnaRecord.range = record.get(6);
        rnaRecord.codingRange = record.get(7);
        rnaRecord.exons = ((IntDList) record.get(8)).toArray();
        return rnaRecord;
    }

    public byte getStrand() {
        return strand;
    }

    public int[] getExons() {
        return exons;
    }

    public String getNameOfRNA() {
        return nameOfRNA;
    }

    public String getNameOfGene() {
        return nameOfGene;
    }

    public IntInterval getCodingRange() {
        return codingRange;
    }

    public IntInterval getRange() {
        return range;
    }

    public int getIndexOfRNA() {
        return indexOfRNA;
    }

    public static int getUpstreamDistance() {
        return UPSTREAM_DISTANCE;
    }

    public static int getDownstreamDistance() {
        return DOWNSTREAM_DISTANCE;
    }

    /**
     * 懒加载 {@link TranscriptCalculator}；热路径无锁（仅在首次创建时同步），
     * 避免基因中心合并任务中大量线程在已初始化转录本上反复抢同一把监视器锁。
     */
    public TranscriptCalculator getCalc() {
        TranscriptCalculator local = calc;
        if (local != null) {
            return local;
        }
        synchronized (this) {
            if (calc == null) {
                calc = new TranscriptCalculator(this);
            }
            return calc;
        }
    }

    public String geneRNAName() {
        return nameOfGene + ":" + nameOfRNA;
    }

    public void clear() {
        calc = null;
        exons = null;
        range = null;
        codingRange = null;
    }

    public static void setUpstreamDistance(int upstreamDistance) {
        UPSTREAM_DISTANCE = upstreamDistance;
    }

    public static void setDownstreamDistance(int downstreamDistance) {
        DOWNSTREAM_DISTANCE = downstreamDistance;
    }

    public boolean isCodingRNA() {
        return codingRange.start() != codingRange.end();
    }

    public IntInterval getWholeRange() {
        return new IntInterval(range.start() - UPSTREAM_DISTANCE, range.end() + DOWNSTREAM_DISTANCE);
    }

    public int getNumOfRNAForGene() {
        return numOfRNAForGene;
    }

    public int lenOfUTR5() {
        if (isCodingRNA()) {
            int start = codingRange.start();
            int end = codingRange.end();
            int numOfExons = exons.length / 2;
            int len = 0;
            switch (strand) {
                case (byte) 1:
                    // "-"
                    for (int i = 0; i < numOfExons; i++) {
                        int tmpStart = exons[2 * i];
                        int tmpEnd = exons[2 * i + 1];
                        if (tmpStart >= end) {
                            len += tmpEnd - tmpStart;
                        } else if (tmpEnd >= end) {
                            len += tmpEnd - end;
                        }
                    }
                    break;
                case (byte) 0:
                    // "+"
                    for (int i = 0; i < numOfExons; i++) {
                        int tmpStart = exons[2 * i];
                        int tmpEnd = exons[2 * i + 1];
                        if (tmpEnd <= start) {
                            len += tmpEnd - tmpStart;
                        } else if (tmpStart <= start) {
                            len += tmpStart - start;
                        }
                    }
                    break;
                default:
                    return -1;
            }
            return len;
        }
        return -1;
    }

    public int lenOfUTR3() {
        if (isCodingRNA()) {
            int start = codingRange.start();
            int end = codingRange.end();
            int numOfExons = exons.length / 2;
            int len = 0;
            switch (strand) {
                case (byte) 0:
                    // "+"
                    for (int i = 0; i < numOfExons; i++) {
                        int tmpStart = exons[2 * i];
                        int tmpEnd = exons[2 * i + 1];
                        if (tmpStart >= end) {
                            len += tmpEnd - tmpStart;
                        } else if (tmpEnd >= end) {
                            len += tmpEnd - end;
                        }
                    }
                    break;
                case (byte) 1:
                    // "-"
                    for (int i = 0; i < numOfExons; i++) {
                        int tmpStart = exons[2 * i];
                        int tmpEnd = exons[2 * i + 1];
                        if (tmpEnd <= start) {
                            len += tmpEnd - tmpStart;
                        } else if (tmpStart <= start) {
                            len += tmpStart - start;
                        }
                    }
                    break;
                default:
                    return -1;
            }
            return len;
        }
        return -1;
    }

    public int lenOfIntro() {
        int len = 0;
        int size = exons.length / 2;
        for (int i = 0; i < size - 1; i++) {
            len += exons[2 * i + 2] - exons[2 * i + 1];
        }
        return len;
    }

    public int lenOfCodingExon() {
        int len = 0;
        int codingStart = codingRange.start();
        int codingEnd = codingRange.end();
        int numOfExons = exons.length / 2;
        for (int i = 0; i < numOfExons; i++) {
            int tmpStart = exons[2 * i];
            int tmpEnd = exons[2 * i + 1];
            if (tmpStart > codingStart) {
                if (tmpStart > codingEnd) {
                    continue;
                } else {
                    if (tmpEnd > codingEnd) {
                        len += codingEnd - tmpStart;
                    } else {
                        len += tmpEnd - tmpStart;
                    }
                }
            } else {
                if (tmpEnd > codingStart) {
                    if (tmpEnd > codingEnd) {
                        len += codingEnd - codingStart;
                    } else {
                        len += tmpEnd - codingStart;
                    }
                }
            }
        }
        return len;
    }

    public int lenOfExon() {
        int len = 0;
        int numOfExons = exons.length / 2;
        for (int i = 0; i < numOfExons; i++) {
            int tmpStart = exons[2 * i];
            int tmpEnd = exons[2 * i + 1];
            len += Math.abs(tmpEnd - tmpStart);
        }
        return len;
    }

    public SourceRNARecord setChr(String chr) {
        this.chr = chr;
        return this;
    }

    public String getChr() {
        return chr;
    }
}
