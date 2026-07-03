package edu.sysu.pmglab.ecc.policy;

import edu.sysu.pmglab.ecc.compressor.ICompressor;
import edu.sysu.pmglab.ecc.compressor.IDecompressor;
import gnu.trove.map.TObjectIntMap;

import java.io.File;

/**
 * ECC 写入与读取策略接口。
 *
 * <p>
 * 定义逻辑块构建过程中的记录数量限制、内存限制、
 * 压缩配置以及自适应封块策略等核心参数。
 * </p>
 */
public interface ECCBlockPolicy {
    /**
     * 块策略的默认实现。
     */
    ECCBlockPolicy DEFAULT = new ReadOnlyBlockPolicy(new BlockPolicy()) {
        @Override
        public ECCBlockPolicy snapshot() {
            return this;
        }
    };

    /**
     * 获取单线程允许缓存的最大 IO 句柄数。
     *
     * @return 最大缓存句柄数
     */
    int getMaxCachedFileHandlesPerThread();

    /**
     * 获取推荐的块记录数阈值。
     *
     * <p>
     * 当当前块记录数达到该值，且内存占用同时达到
     * {@link #getPreferredFlushMemory()} 时，
     * 将触发块封存（seal）。
     * </p>
     *
     * @return 推荐记录数阈值
     */
    int getPreferredRecordsPerBlock();

    /**
     * 获取单个块允许的最大内存占用（未压缩）。
     *
     * <p>
     * 当内存占用超过该值时，将立即强制封块。
     * </p>
     *
     * @return 最大内存占用（字节数）
     */
    int getMaxMemoryPerBlock();

    /**
     * 获取推荐的刷块内存阈值。
     *
     * <p>
     * 该值与 {@link #getPreferredRecordsPerBlock()}
     * 共同构成推荐封块条件。
     * </p>
     *
     * @return 推荐内存阈值（字节数）
     */
    int getPreferredFlushMemory();

    /**
     * 获取单个块允许的最大记录数。
     *
     * <p>
     * 当记录数达到该值时，将立即强制封块。
     * </p>
     *
     * @return 最大记录数
     */
    int getMaxRecordsPerBlock();

    /**
     * 获取固定记录数配置。
     *
     * <p>
     * 当该值大于 0 时，将启用固定记录数模式，
     * 并忽略自适应封块策略。
     * </p>
     *
     * @return 固定记录数；-1 表示未启用
     */
    int getFixedRecordsPerBlock();

    /**
     * 获取默认压缩级别。
     *
     * @return 默认压缩级别
     */
    int getDefaultCompressionLevel();

    /**
     * 获取指定字段组的压缩级别。
     *
     * @param group 字段组名
     * @return 压缩级别；若未设置则返回默认级别
     */
    int getCompressorLevel(String group);

    /**
     * 获取所有已配置字段组的压缩级别。
     *
     * @return 所有字段组的压缩级别映射
     */
    TObjectIntMap<String> getCompressorLevels();

    /**
     * 获取压缩器类型。
     *
     * @return 压缩器 Class 对象
     */
    Class<? extends ICompressor> getCompressor();

    /**
     * 获取解压器类型。
     *
     * @return 解压器 Class 对象
     */
    Class<? extends IDecompressor> getDecompressor();

    /**
     * 获取临时缓存目录。
     *
     * @return cache 目录
     */
    File getCache();

    /**
     * 返回不可修改的只读策略视图。
     *
     * @return 只读 {@link ECCBlockPolicy} 实例
     */
    ECCBlockPolicy asUnmodifiable();

    /**
     * 冻结当前策略为不可变快照。
     *
     * @return 策略快照
     */
    default ECCBlockPolicy snapshot() {
        return new ReadOnlyBlockPolicy(new BlockPolicy().copyFrom(this)) {
            @Override
            public ECCBlockPolicy snapshot() {
                return this;
            }
        };
    }

    /**
     * 判断当前逻辑块是否需要封存（seal）。
     *
     * <p>
     * 封块条件包括：
     * </p>
     *
     * <ul>
     *     <li>达到固定记录数；</li>
     *     <li>超过最大内存限制；</li>
     *     <li>超过最大记录数限制；</li>
     *     <li>同时达到推荐记录数与推荐内存阈值。</li>
     * </ul>
     *
     * @param currentRecordCount 当前块记录数
     * @param currentMemoryUsage 当前块内存占用（字节数）
     * @return 是否需要封块
     */
    default boolean shouldSealBlock(int currentRecordCount, int currentMemoryUsage) {
        int fixed = getFixedRecordsPerBlock();
        if (fixed > 0) {
            return currentRecordCount >= fixed;
        }

        if (currentMemoryUsage >= getMaxMemoryPerBlock()) {
            return true;
        }

        if (currentRecordCount >= getMaxRecordsPerBlock()) {
            return true;
        }

        return currentRecordCount >= getPreferredRecordsPerBlock()
                && currentMemoryUsage >= getPreferredFlushMemory();
    }
}