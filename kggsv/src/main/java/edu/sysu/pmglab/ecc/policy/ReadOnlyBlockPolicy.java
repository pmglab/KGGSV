package edu.sysu.pmglab.ecc.policy;

import edu.sysu.pmglab.ecc.compressor.ICompressor;
import edu.sysu.pmglab.ecc.compressor.IDecompressor;
import gnu.trove.map.TObjectIntMap;

import java.io.File;

/**
 * {@link ECCBlockPolicy} 的只读视图实现。
 *
 * <p>
 * 本类通过包装一个底层 {@link ECCBlockPolicy} 实例（{@code inner}），
 * 将所有<strong>只读访问行为</strong>委托给该实例，
 * </p>
 */
class ReadOnlyBlockPolicy implements ECCBlockPolicy {
    /**
     * 被包装的底层策略对象。
     *
     * <p>
     * 所有只读查询操作均直接委托给该对象；
     * 所有修改操作在本类中被禁止。
     * </p>
     */
    final ECCBlockPolicy inner;

    /**
     * 构造一个基于给定策略对象的只读视图。
     *
     * @param inner 被包装的策略对象，必须为非 {@code null}
     * @throws NullPointerException 若 {@code inner} 为 {@code null}
     */
    public ReadOnlyBlockPolicy(ECCBlockPolicy inner) {
        if (inner == null) {
            throw new NullPointerException("Inner ECCBlockPolicy cannot be null");
        }
        this.inner = inner;
    }

    @Override
    public int getMaxCachedFileHandlesPerThread() {
        return this.inner.getMaxCachedFileHandlesPerThread();
    }

    @Override
    public int getPreferredRecordsPerBlock() {
        return this.inner.getPreferredRecordsPerBlock();
    }

    @Override
    public int getMaxMemoryPerBlock() {
        return this.inner.getMaxMemoryPerBlock();
    }

    @Override
    public int getPreferredFlushMemory() {
        return this.inner.getPreferredFlushMemory();
    }

    @Override
    public int getMaxRecordsPerBlock() {
        return this.inner.getMaxRecordsPerBlock();
    }

    @Override
    public int getFixedRecordsPerBlock() {
        return this.inner.getFixedRecordsPerBlock();
    }

    @Override
    public int getDefaultCompressionLevel() {
        return this.inner.getDefaultCompressionLevel();
    }

    @Override
    public int getCompressorLevel(String group) {
        return this.inner.getCompressorLevel(group);
    }

    @Override
    public TObjectIntMap<String> getCompressorLevels() {
        return this.inner.getCompressorLevels();
    }

    @Override
    public Class<? extends ICompressor> getCompressor() {
        return this.inner.getCompressor();
    }

    @Override
    public Class<? extends IDecompressor> getDecompressor() {
        return this.inner.getDecompressor();
    }

    @Override
    public File getCache() {
        return this.inner.getCache();
    }

    /**
     * 返回自身。
     *
     * <p>
     * 当前对象已经是只读视图，因此无需再次包装。
     * </p>
     *
     * @return 当前只读策略对象
     */
    @Override
    public ECCBlockPolicy asUnmodifiable() {
        return this;
    }

    @Override
    public ECCBlockPolicy snapshot() {
        return this.inner.snapshot();
    }

    @Override
    public boolean shouldSealBlock(int currentRecordCount, int currentMemoryUsage) {
        return this.inner.shouldSealBlock(currentRecordCount, currentMemoryUsage);
    }
}
