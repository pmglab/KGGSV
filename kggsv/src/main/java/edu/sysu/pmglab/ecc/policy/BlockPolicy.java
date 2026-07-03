package edu.sysu.pmglab.ecc.policy;

import edu.sysu.pmglab.RuntimeProperty;
import edu.sysu.pmglab.ecc.compressor.ICompressor;
import edu.sysu.pmglab.ecc.compressor.IDecompressor;
import edu.sysu.pmglab.ecc.compressor.empty.EmptyCompressor;
import edu.sysu.pmglab.ecc.compressor.empty.EmptyDecompressor;
import edu.sysu.pmglab.ecc.compressor.zstd.ZSTDCompressor;
import edu.sysu.pmglab.ecc.compressor.zstd.ZSTDDecompressor;
import edu.sysu.pmglab.io.FileUtils;
import gnu.trove.TCollections;
import gnu.trove.map.TObjectIntMap;
import gnu.trove.map.hash.TObjectIntHashMap;

import java.io.File;


/**
 * ECC 文件构建策略。
 *
 * <p>
 * 该类定义 ECC 构建阶段的块生成、压缩以及缓存行为，
 * 包括记录数阈值、内存阈值、压缩器配置与临时文件路径等参数。
 * </p>
 */
public final class BlockPolicy implements ECCBlockPolicy {
    /**
     * 特定字段组的压缩级别映射。
     */
    final TObjectIntMap<String> levels = new TObjectIntHashMap<>(0);

    /**
     * 推荐块记录数。
     *
     * <p>
     * 当记录数达到该阈值且内存占用达到
     * {@link #preferredFlushMemory} 时，
     * 当前块会被优先封存。
     * </p>
     */
    int preferredRecordsPerBlock = 16384;

    /**
     * 推荐刷块内存阈值（未压缩）。
     *
     * <p>
     * 默认值为 512KB。
     * </p>
     */
    int preferredFlushMemory = 1024 * 512;

    /**
     * 单个块允许的最大内存占用（未压缩）。
     *
     * <p>
     * 超过该值后会强制封存当前块。
     * </p>
     */
    int maxMemoryPerBlock = preferredFlushMemory * 128;

    /**
     * 单个块允许的最大记录数。
     *
     * <p>
     * 即使未达到推荐内存阈值，
     * 超过该值后仍会强制封存当前块。
     * </p>
     */
    int maxRecordsPerBlock = preferredRecordsPerBlock * 8;

    /**
     * 固定块记录数。
     *
     * <p>
     * 默认值为 -1，表示关闭固定块模式。
     * 当该值大于 0 时，ECC 将忽略动态刷块策略，
     * 仅按固定记录数生成块。
     * </p>
     */
    int fixedRecordsPerBlock = -1;

    /**
     * 单线程读取过程中允许缓存的最大 IO 句柄数。
     *
     * <p>
     * ECC Reader 在读取多个底层文件组成的逻辑数据流时，
     * 会维护一个最近使用（LRU）文件句柄缓存。
     * 当访问新的底层文件时：
     * </p>
     *
     * <ul>
     *     <li>若缓存中已存在对应句柄，则直接复用；</li>
     *     <li>若缓存未满，则打开新句柄并加入缓存；</li>
     *     <li>若缓存已满，则关闭最久未使用的句柄后再打开新句柄。</li>
     * </ul>
     *
     * <p>
     * 该参数控制单个 Reader 线程能够同时持有的最大文件句柄数，
     * 用于在随机访问性能与系统文件描述符资源之间进行平衡。
     * </p>
     */
    int maxCachedFileHandlesPerThread = 1;

    /**
     * 压缩器实现类。
     */
    Class<? extends ICompressor> compressor = ZSTDCompressor.class;

    /**
     * 解压器实现类。
     */
    Class<? extends IDecompressor> decompressor = ZSTDDecompressor.class;

    /**
     * 默认压缩级别。
     */
    int defaultCompressionLevel = ICompressor.getDefaultCompressionLevel(compressor);

    /**
     * 临时文件缓存目录。
     */
    File cache = RuntimeProperty.GLOBAL_PROJECT_DATA_CACHE;

    /**
     * 只读视图缓存。
     */
    ECCBlockPolicy viewer;

    /**
     * 设置单线程允许缓存的最大 IO 句柄数。
     *
     * <p>
     * 该值用于控制 Reader 内部文件句柄缓存大小。
     * 较大的值能够减少频繁打开/关闭文件带来的开销，
     * 但会占用更多操作系统文件描述符资源。
     * </p>
     *
     * @param value 最大缓存句柄数
     * @return 当前策略对象
     */
    public BlockPolicy setMaxCachedFileHandlesPerThread(int value) {
        if (value < 1 || value > 4096) {
            throw new IllegalArgumentException(
                    "Max cached file handles per thread must be between 1 and 4096"
            );
        }

        this.maxCachedFileHandlesPerThread = value;
        return this;
    }

    @Override
    public int getMaxCachedFileHandlesPerThread() {
        return this.maxCachedFileHandlesPerThread;
    }

    /**
     * 设置推荐块记录数。
     *
     * @param records 推荐记录数，范围 [32, 262144]
     * @return 当前策略对象
     */
    public BlockPolicy setPreferredRecordsPerBlock(int records) {
        if (records < 32 || records > 262144) {
            throw new IllegalArgumentException(
                    "Preferred records per block must be between 32 and 262144"
            );
        }

        this.preferredRecordsPerBlock = records;

        // 动态扩展最大记录数
        if (this.maxRecordsPerBlock < records) {
            this.maxRecordsPerBlock = records * 8;
        }

        return this;
    }

    @Override
    public int getPreferredRecordsPerBlock() {
        return this.preferredRecordsPerBlock;
    }

    /**
     * 设置最大块内存占用。
     *
     * @param maxMemoryBytes 最大内存（字节）
     * @return 当前策略对象
     */
    public BlockPolicy setMaxMemoryPerBlock(int maxMemoryBytes) {
        if (maxMemoryBytes < 1024 * 1024 || maxMemoryBytes > 256 * 1024 * 1024) {
            throw new IllegalArgumentException(
                    "Max memory per block must be between 1MB and 256MB"
            );
        }

        this.maxMemoryPerBlock = maxMemoryBytes;
        return this;
    }

    @Override
    public int getMaxMemoryPerBlock() {
        return this.maxMemoryPerBlock;
    }

    /**
     * 设置推荐刷块内存阈值。
     *
     * @param minMemoryBytes 推荐刷块内存（字节）
     * @return 当前策略对象
     */
    public BlockPolicy setPreferredFlushMemory(int minMemoryBytes) {
        if (minMemoryBytes < 64 * 1024 || minMemoryBytes > 256 * 1024 * 1024) {
            throw new IllegalArgumentException(
                    "Preferred flush memory must be between 64KB and 256MB"
            );
        }

        this.preferredFlushMemory = minMemoryBytes;

        // 动态扩展最大内存
        if (this.maxMemoryPerBlock < minMemoryBytes) {
            this.maxMemoryPerBlock = minMemoryBytes * 128;
        }

        return this;
    }

    @Override
    public int getPreferredFlushMemory() {
        return this.preferredFlushMemory;
    }

    /**
     * 设置最大块记录数。
     *
     * @param records 最大记录数
     * @return 当前策略对象
     */
    public BlockPolicy setMaxRecordsPerBlock(int records) {
        if (records < 32 || records > 262144) {
            throw new IllegalArgumentException(
                    "Max records per block must be between 32 and 262144"
            );
        }

        if (records < this.preferredRecordsPerBlock) {
            throw new IllegalArgumentException(
                    "Max records per block cannot be smaller than preferred records per block"
            );
        }

        this.maxRecordsPerBlock = records;
        return this;
    }

    @Override
    public int getMaxRecordsPerBlock() {
        return this.maxRecordsPerBlock;
    }

    /**
     * 设置固定块记录数。
     *
     * @param records 固定记录数；-1 表示关闭
     * @return 当前策略对象
     */
    public BlockPolicy setFixedRecordsPerBlock(int records) {
        if (records < -1) {
            throw new IllegalArgumentException(
                    "Fixed records per block must be -1 or a non-negative integer"
            );
        }

        this.fixedRecordsPerBlock = records;
        return this;
    }

    @Override
    public int getFixedRecordsPerBlock() {
        return this.fixedRecordsPerBlock;
    }

    /**
     * 设置字段组压缩级别。
     *
     * @param group 字段组名
     * @param level 压缩级别；-1 表示移除覆盖配置
     * @return 当前策略对象
     */
    public BlockPolicy setCompressorLevel(String group, int level) {
        if (level == -1) {
            this.levels.remove(group);
        } else {
            this.levels.put(group, level);
        }

        return this;
    }

    /**
     * 设置默认压缩级别。
     *
     * @param level 压缩级别
     * @return 当前策略对象
     */
    public BlockPolicy setDefaultCompressionLevel(int level) {
        this.defaultCompressionLevel = level;
        return this;
    }

    @Override
    public int getDefaultCompressionLevel() {
        return this.defaultCompressionLevel;
    }

    @Override
    public int getCompressorLevel(String group) {
        return this.levels.containsKey(group)
                ? this.levels.get(group)
                : this.defaultCompressionLevel;
    }

    @Override
    public TObjectIntMap<String> getCompressorLevels() {
        return TCollections.unmodifiableMap(this.levels);
    }

    /**
     * 设置压缩器（类名）。
     *
     * @param path 压缩器类路径
     * @return 当前策略对象
     */
    public BlockPolicy setCompressor(String path) throws ClassNotFoundException {
        this.compressor = path == null
                ? EmptyCompressor.class
                : (Class<? extends ICompressor>) Class.forName(path);

        this.defaultCompressionLevel =
                ICompressor.getDefaultCompressionLevel(this.compressor);

        return this;
    }

    /**
     * 设置压缩器。
     *
     * @param compressor 压缩器类型
     * @return 当前策略对象
     */
    public BlockPolicy setCompressor(Class<? extends ICompressor> compressor) {
        this.compressor = compressor == null
                ? EmptyCompressor.class
                : compressor;

        this.defaultCompressionLevel =
                ICompressor.getDefaultCompressionLevel(this.compressor);

        return this;
    }

    @Override
    public Class<? extends ICompressor> getCompressor() {
        return this.compressor;
    }

    /**
     * 设置解压器（类名）。
     *
     * @param path 解压器类路径
     * @return 当前策略对象
     */
    public BlockPolicy setDecompressor(String path) throws ClassNotFoundException {
        this.decompressor = path == null
                ? EmptyDecompressor.class
                : (Class<? extends IDecompressor>) Class.forName(path);

        return this;
    }

    /**
     * 设置解压器。
     *
     * @param decompressor 解压器类型
     * @return 当前策略对象
     */
    public BlockPolicy setDecompressor(Class<? extends IDecompressor> decompressor) {
        this.decompressor = decompressor == null
                ? EmptyDecompressor.class
                : decompressor;

        return this;
    }

    @Override
    public Class<? extends IDecompressor> getDecompressor() {
        return this.decompressor;
    }

    /**
     * 设置缓存目录。
     *
     * @param path 缓存目录路径
     * @return 当前策略对象
     */
    public BlockPolicy setCache(String path) {
        if (path == null || path.isEmpty()) {
            throw new IllegalArgumentException(
                    "Cache path cannot be null or empty"
            );
        }

        this.cache = new File(path);
        return this;
    }

    @Override
    public File getCache() {
        FileUtils.ensureDirExists(this.cache);
        this.cache.deleteOnExit();
        return this.cache;
    }

    /**
     * 从另一个策略对象复制配置。
     *
     * @param policy 源策略
     * @return 当前策略对象
     */
    public BlockPolicy copyFrom(ECCBlockPolicy policy) {
        if (policy != null && policy != this && policy != this.viewer) {
            this.levels.clear();
            this.levels.putAll(policy.getCompressorLevels());

            this.maxCachedFileHandlesPerThread = policy.getMaxCachedFileHandlesPerThread();
            this.preferredRecordsPerBlock = policy.getPreferredRecordsPerBlock();
            this.maxMemoryPerBlock = policy.getMaxMemoryPerBlock();
            this.preferredFlushMemory = policy.getPreferredFlushMemory();
            this.maxRecordsPerBlock = policy.getMaxRecordsPerBlock();
            this.fixedRecordsPerBlock = policy.getFixedRecordsPerBlock();
            this.defaultCompressionLevel = policy.getDefaultCompressionLevel();

            this.compressor = policy.getCompressor();
            this.decompressor = policy.getDecompressor();

            this.cache = policy.getCache();
        }

        return this;
    }

    @Override
    public ECCBlockPolicy asUnmodifiable() {
        if (this.viewer == null) {
            this.viewer = new ReadOnlyBlockPolicy(this);
        }

        return this.viewer;
    }
}
