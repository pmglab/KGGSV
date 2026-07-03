package edu.sysu.pmglab.ecc;

import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.ecc.compressor.ICompressor;
import edu.sysu.pmglab.ecc.compressor.empty.EmptyCompressor;
import edu.sysu.pmglab.ecc.field.FieldAccessor;
import edu.sysu.pmglab.ecc.field.IFieldGroupMeta;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.utils.ResourceHandle;

import java.io.Closeable;
import java.io.IOException;

/**
 * ECC 数据块编码器。
 *
 * <p>该类负责将多条记录（{@link IRecord}）按照指定的字段集合
 * 编码并压缩为一个完整的 {@link ECCBlock}。</p>
 *
 * <p>编码过程为逐字段累积数据：
 * 每个字段由独立的 {@link ECCFieldEncoder} 负责缓存，
 * 在 {@link #flush()} 或 {@link #flushTo(ECCBlockWriter)} 时统一压缩并写出。</p>
 *
 * <h3>资源管理策略</h3>
 * <ul>
 *   <li>压缩器可以由外部传入并共享，也可以由编码器内部创建并管理；</li>
 *   <li>是否在 {@link #close()} 时释放压缩器由构造参数决定。</li>
 * </ul>
 *
 * <h3>使用约束</h3>
 * <ul>
 *   <li>通过 {@link #encode(IRecord)} 写入记录；</li>
 *   <li>在关闭前必须调用 {@link #flush()} 或 {@link #flushTo(ECCBlockWriter)}；</li>
 *   <li>若存在未刷新的数据直接关闭，将抛出 {@link IllegalStateException}。</li>
 * </ul>
 */
public final class ECCBlockEncoder implements FieldAccessor, Closeable {
    /**
     * 压缩器资源句柄，用于管理压缩器的获取与生命周期。
     */
    final ResourceHandle<ICompressor> compressor;

    /**
     * 字段集合快照，字段顺序决定最终数据块中的字段存储顺序。
     */
    final IFieldGroupMeta fields;

    /**
     * 每个字段对应的独立编码器。
     */
    final ECCFieldEncoder[] encoders;

    /**
     * 已写入的记录数。
     */
    int currentRecordCount = 0;

    /**
     * 当前累计的内存使用量（未压缩数据大小）。
     */
    int currentMemoryUsage = 0;

    /**
     * 是否已关闭。
     */
    private volatile boolean isClosed = false;

    /**
     * 压缩数据缓存区。
     */
    final ByteStream buffer = new ByteStream();

    /**
     * 使用默认压缩器构造编码器.
     *
     * @param fields 字段组元信息（会调用 {@link IFieldGroupMeta#snapshot()} 生成快照）
     * @throws IllegalArgumentException 若字段组为空
     */
    public ECCBlockEncoder(IFieldGroupMeta fields) {
        this(fields, null, true);
    }

    /**
     * 使用指定压缩器构造编码器.
     *
     * @param fields     字段组元信息
     * @param compressor 压缩器对象，如果为 {@code null} 使用默认（不压缩）压缩器构造编码器
     * @param autoClose  指定是否由当前实例负责压缩器的关闭
     * @throws IllegalArgumentException 若字段组为空
     */
    public ECCBlockEncoder(IFieldGroupMeta fields, ICompressor compressor, boolean autoClose) {
        this.fields = fields.snapshot();
        if (this.fields.numOfFields() == 0) {
            throw new IllegalArgumentException("Cannot create ECCBlockEncoder: field group contains no fields");
        }

        if (compressor == null) {
            // 内部创建
            this.compressor = new ResourceHandle<>(EmptyCompressor.INSTANCE, true);
        } else {
            // 外部传入
            this.compressor = new ResourceHandle<>(compressor, autoClose);
        }

        this.encoders = new ECCFieldEncoder[this.fields.numOfFields()];
        for (int i = 0; i < this.encoders.length; i++) {
            this.encoders[i] = new ECCFieldEncoder(this.fields.getField(i));
        }
    }

    /**
     * 将一条记录写入编码器.
     *
     * @param record 输入的记录（字段顺序需与 {@link IFieldGroupMeta} 定义一致）
     * @throws IllegalStateException 若编码器已关闭
     */
    public void encode(IRecord record) {
        if (this.isClosed) {
            throw new IllegalStateException("IO Stream closed");
        }

        for (ECCFieldEncoder encoder : this.encoders) {
            this.currentMemoryUsage += encoder.encode(record);
        }
        this.currentRecordCount++;
    }

    /**
     * 刷新缓存并生成一个完整的数据块.
     *
     * @return 生成的 {@link ECCBlock}; 若无记录则返回 {@code null}
     * @throws IllegalStateException 若编码器已关闭
     */
    public ECCBlock flush() {
        if (this.isClosed) {
            throw new IllegalStateException("IO Stream closed");
        }

        if (this.currentRecordCount == 0) {
            // 此时不写入数据, 不产生数据块
            return null;
        }

        try {
            // 预留 4 字节 * 字段个数的空间
            // [长度][长度]...[数据][数据]...
            this.buffer.clear();
            int pLength = 0;
            int pData = 4 * this.encoders.length;
            for (ECCFieldEncoder encoder : this.encoders) {
                // 数据写入起点
                this.buffer.wSeek(pData);
                int size = this.compressor.get().compressTo(encoder.flush(), this.buffer);
                this.buffer.wSeek(pLength);
                this.buffer.putInt32Unchecked(size);
                pLength += 4;
                pData += size;
            }

            // 产生块对象
            this.buffer.wSeek(pData);
            return new ECCBlock(this.currentRecordCount, this.fields, this.buffer.asBytes(true));
        } finally {
            this.currentMemoryUsage = 0;
            this.currentRecordCount = 0;
        }
    }

    /**
     * 刷新缓存并将数据块直接写入外部输出器.
     *
     * @param writer 块写入器
     * @return 写入的记录数; 若无记录则返回 {@code 0}
     * @throws IOException           写入失败
     * @throws IllegalStateException 若编码器已关闭
     */
    public int flushTo(ECCBlockWriter writer) throws IOException {
        if (this.isClosed) {
            throw new IllegalStateException("IO Stream closed");
        }

        if (this.currentRecordCount == 0) {
            // 此时不写入数据, 不产生数据块
            return 0;
        }

        try {
            // 预留 4 字节 * 字段个数的空间
            // [长度][长度]...[数据][数据]...
            this.buffer.clear();
            int pLength = 0;
            int pData = 4 * this.encoders.length;
            for (ECCFieldEncoder encoder : this.encoders) {
                // 数据写入起点
                this.buffer.wSeek(pData);
                int size = this.compressor.get().compressTo(encoder.flush(), this.buffer);
                this.buffer.wSeek(pLength);
                this.buffer.putInt32Unchecked(size);
                pLength += 4;
                pData += size;
            }

            // 产生块对象
            this.buffer.wSeek(pData);
            writer.write(this.currentRecordCount, this.fields, this.buffer.asBytes());
            return this.currentRecordCount;
        } finally {
            this.currentMemoryUsage = 0;
            this.currentRecordCount = 0;
        }
    }

    /**
     * 获取当前已缓存的内存使用量（未压缩数据大小, 单位: 字节）.
     */
    public int currentMemoryUsage() {
        return this.currentMemoryUsage;
    }

    /**
     * 获取当前已写入但尚未刷新的记录数.
     */
    public int currentRecordCount() {
        return this.currentRecordCount;
    }

    @Override
    public IFieldGroupMeta getFields() {
        return this.fields;
    }

    /**
     * 关闭编码器并释放资源.
     *
     * <p>若存在未刷新的数据, 将抛出异常. </p>
     *
     * @throws IllegalStateException 若存在未刷新的数据
     */
    @Override
    public synchronized void close() {
        if (!this.isClosed) {
            try {
                // 检查未刷新的数据（除非编码器已损坏）
                if (this.currentRecordCount > 0 || this.currentMemoryUsage > 0) {
                    throw new IllegalStateException(
                            "Cannot close encoder with unflushed data. " +
                                    "Records pending: " + this.currentRecordCount +
                                    ", Uncompressed data size: " + this.currentMemoryUsage + " bytes. " +
                                    "Invoke flush() before closing."
                    );
                }

                // 正常关闭资源
                if (this.compressor.isManaged()) {
                    this.compressor.get().close();
                }

                for (int i = 0; i < this.encoders.length; i++) {
                    if (this.encoders[i] != null) {
                        this.encoders[i].close();
                        this.encoders[i] = null;
                    }
                }

                this.buffer.close();
            } finally {
                this.isClosed = true;  // 标记为已关闭
            }
        }
    }

    /**
     * 获取当前编码器绑定的记录容器
     *
     * @return {@link BoxRecord} 实例
     */
    public BoxRecord getRecord() {
        return new BoxRecord(this.fields);
    }
}
