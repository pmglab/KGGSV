package edu.sysu.pmglab.kggsv.task.merge.gene.collection;

import edu.sysu.pmglab.easytools.calculator.TranscriptCalculator;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRNARecord;
import java.util.Arrays;

/**
 * 为每个转录本记录「各样本在当前 SV 缓存中的索引范围」。
 * <p>
 * 分段页式数组：已分配的页在 {@link #init} 中用 {@link Arrays#fill} 清零复用，减少批次间重复分配。
 * 新建页时在 {@code synchronized(this)} 下挂载；对 {@code page[offset]} 的更新依赖任务按样本下标分片、
 * 同一下标单线程写入的调度约定。GCLocker 还与 JNI/堆分配等有关，并非仅靠本结构即可保证消除。
 * </p>
 *
 * @author Wenjie Peng
 * @create 2025-12-28
 */
public class SourceRNARecordWithSVRange extends SourceRNARecord {

    /**
     * 单人 SV 缓存在 {@link SVIndexRangeEncoding} 中可记录的最大下标（含），与 15 位 Min/Max 一致。
     */
    public static final int MAX_PACKABLE_SV_CACHE_INDEX = SVIndexRangeEncoding.MAX_PACKABLE_SV_INDEX;

    private static final int PAGE_SHIFT = 10; // 2^10 = 1024
    private static final int PAGE_MASK = 1023; // 0x3FF
    private static final int PAGE_SIZE = 1024;

    private final int numOfIndividuals;
    private volatile int[][] pages;

    volatile SourceRNARecord record;

    public SourceRNARecordWithSVRange(SourceRNARecord record, int numOfIndividuals) {
        this.record = record;
        this.numOfIndividuals = numOfIndividuals;
        // 仅在对象首次构建时分配外层指针数组
        this.pages = new int[(numOfIndividuals >> PAGE_SHIFT) + 1][];
    }

    /**
     * 须在批内并行开始前、单线程环境下调用。
     */
    public void init(SourceRNARecord record) {
        this.record = record;
        
        for (int i = 0; i < this.pages.length; i++) {
            int[] page = this.pages[i];
            if (page != null) {
                Arrays.fill(page, 0);
            }
        }
    }

    public void recordSVIndex(int individualIndex, int svIndex) {
        if (individualIndex < 0 || individualIndex >= numOfIndividuals) {
            throw new ArrayIndexOutOfBoundsException(
                    "individualIndex=" + individualIndex + " numOfIndividuals=" + numOfIndividuals);
        }
        int pageIdx = individualIndex >> PAGE_SHIFT;
        int offset = individualIndex & PAGE_MASK;

        int[] page = pages[pageIdx];
        if (page == null) {
            synchronized (this) {
                page = pages[pageIdx];
                if (page == null) {
                    page = new int[PAGE_SIZE];
                    pages[pageIdx] = page;
                }
            }
        }

        int oldVal = page[offset];
        page[offset] = SVIndexRangeEncoding.processEncodedValue(oldVal, svIndex);
    }

    public int getSVIndexEncoded(int individualIndex) {
        if (individualIndex < 0 || individualIndex >= numOfIndividuals) {
            return 0;
        }
        int pageIdx = individualIndex >> PAGE_SHIFT;
        int[] page = pages[pageIdx];
        if (page == null) {
            return 0; // 该段区间没有任何样本包含 SV
        }
        return page[individualIndex & PAGE_MASK];
    }

    public void clearSVIndexEncoded(int individualIndex) {
        if (individualIndex < 0 || individualIndex >= numOfIndividuals) {
            return;
        }
        int pageIdx = individualIndex >> PAGE_SHIFT;
        int[] page = pages[pageIdx];
        if (page != null) {
            page[individualIndex & PAGE_MASK] = 0;
        }
    }

    @Override
    public TranscriptCalculator getCalc() {
        return record.getCalc();
    }

    @Override
    public String getChr() {
        return record.getChr();
    }
}