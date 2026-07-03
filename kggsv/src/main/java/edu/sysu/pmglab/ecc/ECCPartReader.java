package edu.sysu.pmglab.ecc;

import edu.sysu.pmglab.ecc.compressor.IDecompressor;
import edu.sysu.pmglab.ecc.compressor.empty.EmptyDecompressor;
import edu.sysu.pmglab.ecc.field.FieldAccessor;
import edu.sysu.pmglab.ecc.field.FieldFilter;
import edu.sysu.pmglab.ecc.field.IFieldGroupMeta;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.record.Record;
import edu.sysu.pmglab.io.reader.MultiReaderStream;

import java.io.Closeable;
import java.io.IOException;

/**
 * ECC 字段组级别的数据读取器。
 *
 * <p>
 * 该类基于 {@link ECCHeaders} 提供的块级索引信息，
 * 按字段组从 ECC 数据表中加载数据块，并支持按全局记录索引访问单条记录。
 * 实现上通过缓存当前块，避免重复解码。
 */
public final class ECCPartReader implements Closeable, FieldAccessor {
    /**
     * 实际参与解码与返回的字段集合。
     * <p>
     * 由 {@link #filter} 从表字段中派生，若未指定过滤器则等同于表字段全集。
     */
    final IFieldGroupMeta selected;

    /**
     * ECC 数据表的块头信息集合。
     * <p>
     * 提供块的物理位置、大小以及记录索引范围等元信息。
     */
    final ECCHeaders headers;

    /**
     * 字段过滤器。
     * <p>
     * 用于限定需要加载和解码的字段子集，{@code null} 表示不做筛选。
     */
    final FieldFilter filter;

    /**
     * 块级数据读取器。
     * <p>
     * 负责根据块索引或记录索引定位并读取原始块数据。
     */
    final ECCBlockReader reader;

    /**
     * 块级解码器。
     * <p>
     * 将已加载的数据块解码为记录级可访问的数据结构。
     */
    final ECCBlockDecoder decoder;

    /**
     * 当前读取器是否已关闭。
     */
    private volatile boolean isClosed = false;

    /**
     * 当前缓存的块头信息。
     * <p>
     * 若后续访问的记录仍位于该块中，则无需重新加载与解码。
     */
    ECCHeader header;

    /**
     * 构造一个字段组读取器，读取全部字段，使用默认解压器。
     *
     * @param headers ECC 数据表的块头信息
     */
    public ECCPartReader(ECCHeaders headers) {
        this(headers, null, null, null, true);
    }

    /**
     * 构造一个字段组读取器，读取全部字段，并指定解压器。
     *
     * @param headers      ECC 数据表的块头信息
     * @param decompressor 解压器实例，{@code null} 表示使用 {@link EmptyDecompressor}
     * @param autoClose    是否由本实例负责解压器的关闭
     */
    public ECCPartReader(ECCHeaders headers, IDecompressor decompressor, boolean autoClose) {
        this(headers, null, decompressor, null, autoClose);
    }


    /**
     * 构造一个字段组读取器，读取全部字段，并指定解压器。
     *
     * @param headers      ECC 数据表的块头信息
     * @param decompressor 解压器实例，{@code null} 表示使用 {@link EmptyDecompressor}
     * @param reader       读取器实例
     * @param autoClose    是否由本实例负责解压器的关闭
     */
    public ECCPartReader(ECCHeaders headers, IDecompressor decompressor, MultiReaderStream reader, boolean autoClose) {
        this(headers, null, decompressor, reader, autoClose);
    }

    /**
     * 构造一个字段组读取器，并指定字段过滤器。
     *
     * @param headers ECC 数据表的块头信息
     * @param filter  字段过滤器，{@code null} 表示读取所有字段
     */
    public ECCPartReader(ECCHeaders headers, FieldFilter filter) {
        this(headers, filter, null, null, true);
    }

    /**
     * 构造一个字段组读取器，并指定字段过滤器与解压器。
     *
     * @param headers      ECC 数据表的块头信息
     * @param filter       字段过滤器，{@code null} 表示读取所有字段
     * @param decompressor 解压器实例，{@code null} 表示使用 {@link EmptyDecompressor}
     * @param reader       读取器实例
     * @param autoClose    是否由本实例负责解压器和读取器的关闭
     */
    public ECCPartReader(ECCHeaders headers, FieldFilter filter, IDecompressor decompressor, MultiReaderStream reader, boolean autoClose) {
        this.filter = filter;
        this.headers = headers;
        if (this.filter == null) {
            // 没有筛选字段
            this.selected = this.headers.getFields();
        } else {
            IFieldGroupMeta selected = this.headers.getFields().subset(this.filter);
            if (selected.contentEquals(this.headers.getFields())) {
                // 此过滤实际上不起作用
                this.selected = this.headers.getFields();
            } else {
                this.selected = selected;
            }
        }

        this.reader = new ECCBlockReader(this.headers, reader, autoClose);
        this.decoder = new ECCBlockDecoder(this.selected, decompressor, autoClose);
    }

    /**
     * 按全局记录索引读取一条记录，并写入给定的记录容器。
     *
     * @param recordIndex 全局记录索引（从 0 开始）
     * @param record      目标记录容器
     * @return 若成功读取到记录返回 {@code true}；若不存在对应记录返回 {@code false}
     * @throws IOException 读取或解码过程中发生 I/O 错误
     */
    public boolean read(long recordIndex, IRecord record) throws IOException {
        if (this.isClosed) {
            throw new IllegalStateException("IO Stream closed");
        }

        if (this.header == null || !this.header.contains(recordIndex)) {
            // 搜索包含指定记录的块
            if (!record.containsGroup(this.selected.groupName())) {
                // 不包含此字段组, 虚拟填充任务
                if (recordIndex < 0 || recordIndex >= this.reader.numOfRecords()) {
                    // 范围溢出, 不可能完成填充任务
                    return false;
                } else {
                    return true;
                }
            } else {
                ECCHeader hit = this.reader.seekByRecordIndex(recordIndex);

                if (hit == null) {
                    // 未命中, 通常是范围溢出
                    return false;
                }

                // 标记块头
                this.header = hit;

                // 加载此数据块
                long pointer = this.reader.tell();
                if (!this.reader.readAndDecode(this.filter, this.decoder)) {
                    throw new IOException(String.format(
                            "Failed to read block at index %d for record %d",
                            pointer,
                            recordIndex
                    ));
                }
            }
        }

        // 计算相对索引
        int relativeIndex = (int) (recordIndex - header.minRecordIndex());

        // 读入数据
        this.decoder.read(relativeIndex, record);
        return true;
    }

    /**
     * 按全局记录索引读取一条记录，并返回新的记录对象。
     *
     * <p>
     * 若不存在包含该索引的块，则返回一个字段值均为 {@code null} 的记录对象。
     *
     * @param recordIndex 全局记录索引（从 0 开始）
     * @return 对应的记录对象，或一个空值记录
     * @throws IOException 读取或解码过程中发生 I/O 错误
     */
    public IRecord read(long recordIndex) throws IOException {
        if (this.isClosed) {
            throw new IllegalStateException("IO Stream closed");
        }

        if (this.header == null || !this.header.contains(recordIndex)) {
            // 搜索包含指定记录的块
            ECCHeader hit = this.reader.seekByRecordIndex(recordIndex);

            if (hit == null) {
                // 没有此块, 此时设置字段值为 null
                return new Record(this.selected);
            }

            // 标记块头
            this.header = hit;

            // 加载此数据块
            long pointer = this.reader.tell();
            if (!this.reader.readAndDecode(this.filter, this.decoder)) {
                throw new IOException(String.format(
                        "Failed to read block at index %d for record %d",
                        pointer,
                        recordIndex
                ));
            }
        }

        // 计算相对索引
        int relativeIndex = (int) (recordIndex - header.minRecordIndex());

        // 读入数据
        IRecord record = new Record(this.selected);
        this.decoder.read(relativeIndex, record);
        return record;
    }

    /**
     * 按块索引读取完整的数据块。
     *
     * @param blockIndex 块索引（从 0 开始）
     * @return 对应的块对象；若索引无效返回 {@code null}
     * @throws IOException 读取过程中发生 I/O 错误
     */
    public ECCBlock readBlock(int blockIndex) throws IOException {
        if (this.isClosed) {
            throw new IllegalStateException("IO Stream closed");
        }

        this.header = this.reader.seek(blockIndex);
        if (this.header == null) {
            return null;
        } else {
            return this.reader.read(this.filter);
        }
    }

    @Override
    public IFieldGroupMeta getFields() {
        return this.selected;
    }

    /**
     * 创建一个与当前读取器字段组一致的新记录容器。
     *
     * @return 新的记录容器
     */
    public BoxRecord getRecord() {
        return new BoxRecord(this.selected);
    }

    /**
     * 返回当前数据表件包含的块数量。
     */
    public int numOfBlocks() {
        return this.headers.numOfBlocks();
    }

    /**
     * 获取当前数据表包含的记录总数。
     *
     * @return 记录总数
     */
    public long numOfRecords() {
        return this.header.numOfRecords();
    }

    /**
     * 获取此读取器绑定的块头信息。
     *
     * @return 此读取器绑定的块头信息
     */
    public ECCHeaders getHeaders() {
        return this.headers;
    }

    /**
     * 关闭读取器并释放相关资源。
     * <p>
     * 非共享资源（解压器、缓冲区等）将在此方法中关闭.
     * 多次调用是幂等的。
     */
    @Override
    public synchronized void close() throws IOException {
        if (!this.isClosed) {
            try {
                this.reader.close();
                this.decoder.close();
                this.header = null;
            } finally {
                this.isClosed = true;
            }
        }
    }
}
