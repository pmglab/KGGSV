package edu.sysu.pmglab.ecc;

import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.ecc.field.FieldAccessor;
import edu.sysu.pmglab.ecc.field.FieldFilter;
import edu.sysu.pmglab.ecc.field.IFieldGroupMeta;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.io.reader.ISeekableReaderStream;
import edu.sysu.pmglab.io.reader.MultiReaderStream;
import edu.sysu.pmglab.utils.ResourceHandle;
import edu.sysu.pmglab.utils.ValueUtils;

import java.io.Closeable;
import java.io.IOException;

/**
 * 基于块（block）的 ECC 数据读取器。
 *
 * <p>
 * 该类以 {@link ECCHeader} 描述的块索引为基础，
 * 按块顺序或按定位条件从 ECC 数据表中读取原始块数据，
 * 并支持按字段过滤读取或直接将块数据交由解码器处理。
 * </p>
 */
public final class ECCBlockReader implements FieldAccessor, Closeable {
    /**
     * 底层输入流的资源句柄，用于管理读取目标及其生命周期。
     */
    final ResourceHandle<MultiReaderStream> input;

    /**
     * 表示“不保留任何字段”的空块占位数据。
     *
     * <p>
     * 该字节序列仅包含字段长度表（全部为 0），
     * 用于构造逻辑上的空块结果，并不对应真实编码块。
     * </p>
     */
    final Bytes EMPTY_BLOCK;

    /**
     * 全部块的头信息集合。
     */
    final ECCHeaders headers;

    /**
     * 当前块中各字段的字节长度表。
     *
     * <p>
     * 下标对应字段 ID，值为该字段在当前块中的数据长度。
     * </p>
     */
    final int[] lengths;

    /**
     * 字段是否在当前读取中被保留的标记数组。
     */
    final boolean[] retains;

    /**
     * 数据缓存区。
     */
    final ByteStream buffer = new ByteStream();

    /**
     * 当前读取位置对应的块索引。
     *
     * <p>-1 表示读取器已关闭。</p>
     */
    int blockIndex = 0;

    /**
     * 使用指定的块头信息构造块读取器。
     *
     * @param headers 块头信息集合
     */
    public ECCBlockReader(ECCHeaders headers) {
        this.headers = headers;
        this.lengths = new int[headers.numOfFields()];
        this.retains = new boolean[this.lengths.length];
        this.input = new ResourceHandle<>(new MultiReaderStream(), true);
        this.EMPTY_BLOCK = new Bytes(this.lengths.length * 4);
    }

    /**
     * 使用指定的块头信息构造块读取器。
     *
     * @param headers   块头信息集合
     * @param reader    输入流, 不能为空
     * @param autoClose 是否由当前实例负责关闭输出流
     */
    public ECCBlockReader(ECCHeaders headers, MultiReaderStream reader, boolean autoClose) {
        if (reader == null) {
            throw new IllegalArgumentException("Input stream cannot be null");
        }

        this.headers = headers;
        this.lengths = new int[headers.numOfFields()];
        this.retains = new boolean[this.lengths.length];
        this.input = new ResourceHandle<>(reader, autoClose);
        this.EMPTY_BLOCK = new Bytes(this.lengths.length * 4);
    }

    /**
     * 读取下一个完整数据块。
     *
     * @return 数据块；若已到末尾则返回 {@code null}
     * @throws IOException IO 错误
     */
    public ECCBlock read() throws IOException {
        return read(null);
    }

    /**
     * 读取下一个块, 仅保留满足条件的字段。
     *
     * @param filter 字段过滤器, 若为 {@code null} 则保留全部字段
     * @return {@link ECCBlock} 对象; 若已到末尾, 则返回 {@code null}
     * @throws IOException           IO 错误
     * @throws IllegalStateException 读取器已关闭
     */
    public ECCBlock read(FieldFilter filter) throws IOException {
        if (this.blockIndex == -1) {
            throw new IllegalStateException("IO Stream closed");
        }

        if (this.blockIndex >= 0 && this.blockIndex < this.headers.numOfBlocks()) {
            int count = 0;
            for (int i = 0; i < this.lengths.length; i++) {
                if (filter == null || filter.filter(i, getField(i))) {
                    this.retains[i] = true;
                    count++;
                } else {
                    this.retains[i] = false;
                }
            }

            try {
                ECCHeader header = this.headers.getBlock(this.blockIndex);

                if (count == 0) {
                    // 不需要任何数据
                    return new ECCBlock(header.numOfRecords(), header.getFields(), this.EMPTY_BLOCK);
                } else if (count == this.lengths.length) {
                    // 需要所有数据, 整个块都载入
                    ISeekableReaderStream input = this.input.get().active(header.source());
                    input.seek(header.pointer());
                    byte[] buffer = new byte[header.length()];
                    ValueUtils.accuratelyRead(input, buffer, 0, header.length());
                    return new ECCBlock(header.numOfRecords(), header.getFields(), new Bytes(buffer));
                } else {
                    // 筛选数据
                    ISeekableReaderStream input = this.input.get().active(header.source());
                    input.seek(header.pointer());

                    // 读取长度
                    this.buffer.clear();
                    ValueUtils.accuratelyRead(input, this.buffer, 4 * this.lengths.length);
                    for (int i = 0; i < this.lengths.length; i++) {
                        this.lengths[i] = this.buffer.getInt32();
                    }
                    this.buffer.clear();

                    // 读取数据并填充至 buffer
                    int pLength = 0;
                    int pData = 4 * this.lengths.length;
                    for (int i = 0; i < this.lengths.length; i++) {
                        this.buffer.wSeek(pData);
                        if (this.retains[i]) {
                            ValueUtils.accuratelyRead(input, this.buffer, this.lengths[i]);
                            this.buffer.wSeek(pLength);
                            this.buffer.putInt32Unchecked(this.lengths[i]);
                            pLength += 4;
                            pData += this.lengths[i];
                            count--;

                            if (count == 0) {
                                for (int j = i + 1; j < this.lengths.length; j++) {
                                    this.buffer.putInt32Unchecked(0);
                                    pLength += 4;
                                }
                                break;
                            }
                        } else {
                            input.skip(this.lengths[i]);
                            this.buffer.wSeek(pLength);
                            this.buffer.putInt32Unchecked(0);
                            pLength += 4;
                        }
                    }

                    this.buffer.wSeek(pData);
                    return new ECCBlock(header.numOfRecords(), header.getFields(), buffer.asBytes(true));
                }
            } finally {
                this.blockIndex++;
            }
        } else {
            return null;
        }
    }

    /**
     * 读取下一个块并传递给解码器。
     *
     * @param decoder 块解码器
     * @return {@code true} 成功读取; {@code false} 已到末尾
     * @throws IOException           IO 错误
     * @throws IllegalStateException 读取器已关闭
     */
    public boolean readAndDecode(ECCBlockDecoder decoder) throws IOException {
        return readAndDecode(null, decoder);
    }

    /**
     * 读取下一个块, 仅保留满足条件的字段, 并传递给解码器。
     *
     * @param filter  字段过滤器, 若为 {@code null} 则保留全部字段
     * @param decoder 块解码器
     * @return {@code true} 成功读取; {@code false} 已到末尾
     * @throws IOException           IO 错误
     * @throws IllegalStateException 读取器已关闭
     */
    public boolean readAndDecode(FieldFilter filter, ECCBlockDecoder decoder) throws IOException {
        if (this.blockIndex == -1) {
            throw new IllegalStateException("IO Stream closed");
        }

        if (this.blockIndex >= 0 && this.blockIndex < this.headers.numOfBlocks()) {
            try {
                if (decoder == null) {
                    return true;
                }

                int count = 0;
                for (int i = 0; i < this.lengths.length; i++) {
                    if (filter == null || filter.filter(i, getField(i))) {
                        this.retains[i] = true;
                        count++;
                    } else {
                        this.retains[i] = false;
                    }
                }

                ECCHeader header = this.headers.getBlock(this.blockIndex);
                if (count == 0) {
                    // 不需要任何数据
                    decoder.load(new ECCBlock(header.numOfRecords(), header.getFields(), this.EMPTY_BLOCK));
                } else if (count == this.lengths.length) {
                    // 需要所有数据
                    this.buffer.clear();
                    ISeekableReaderStream input = this.input.get().active(header.source());
                    input.seek(header.pointer());
                    ValueUtils.accuratelyRead(input, this.buffer, header.length());
                    decoder.load(new ECCBlock(header.numOfRecords(), header.getFields(), this.buffer.asBytes()));
                } else {
                    // 筛选数据
                    ISeekableReaderStream input = this.input.get().active(header.source());
                    input.seek(header.pointer());

                    // 读取长度
                    this.buffer.clear();
                    ValueUtils.accuratelyRead(input, this.buffer, 4 * this.lengths.length);
                    for (int i = 0; i < this.lengths.length; i++) {
                        this.lengths[i] = this.buffer.getInt32();
                    }
                    this.buffer.clear();

                    // 读取数据并填充至 buffer
                    int pLength = 0;
                    int pData = 4 * this.lengths.length;
                    for (int i = 0; i < this.lengths.length; i++) {
                        this.buffer.wSeek(pData);
                        if (this.retains[i]) {
                            ValueUtils.accuratelyRead(input, this.buffer, this.lengths[i]);
                            this.buffer.wSeek(pLength);
                            this.buffer.putInt32Unchecked(this.lengths[i]);
                            pLength += 4;
                            pData += this.lengths[i];
                            count--;

                            if (count == 0) {
                                for (int j = i + 1; j < this.lengths.length; j++) {
                                    this.buffer.putInt32Unchecked(0);
                                    pLength += 4;
                                }
                                break;
                            }
                        } else {
                            input.skip(this.lengths[i]);
                            this.buffer.wSeek(pLength);
                            this.buffer.putInt32Unchecked(0);
                            pLength += 4;
                        }
                    }

                    this.buffer.wSeek(pData);
                    decoder.load(new ECCBlock(header.numOfRecords(), header.getFields(), this.buffer.asBytes()));
                }
                return true;
            } finally {
                this.blockIndex++;
            }
        } else {
            return false;
        }
    }

    /**
     * 将读取位置跳转到指定块索引。
     *
     * <p>
     * 若索引超出合法范围，将被裁剪到 {@code [0, numOfBlocks]}。
     * </p>
     *
     * @param blockIndex 目标块索引
     * @return 跳转后的块头信息；若定位到末尾则返回 {@code null}
     * @throws IllegalStateException 读取器已关闭
     */
    public ECCHeader seek(int blockIndex) {
        if (this.blockIndex == -1) {
            throw new IllegalStateException("IO Stream closed");
        }

        // 限定块范围, 并返回对应的 header 对象
        this.blockIndex = ValueUtils.valueOf(blockIndex, 0, this.headers.numOfBlocks());

        if (this.blockIndex == this.headers.numOfBlocks()) {
            // 已经被定位到最末位, 此时返回 null 对象
            return null;
        } else {
            return this.headers.getBlock(this.blockIndex);
        }
    }

    /**
     * 将读取位置跳转到包含指定记录索引的块。
     *
     * @param recordIndex 全局记录索引
     * @return 对应的块头信息；若未找到则返回 {@code null}
     * @throws IllegalStateException 读取器已关闭
     */
    public ECCHeader seekByRecordIndex(long recordIndex) {
        if (this.blockIndex == -1) {
            throw new IllegalStateException("IO Stream closed");
        }

        int find = this.headers.findBlockIndexForRecord(recordIndex, this.blockIndex);
        if (find == -1) {
            // 没有找到, 不进行任何跳转
            return null;
        } else {
            // 切换块索引位置
            this.blockIndex = find;

            // 获得块头信息
            return this.headers.getBlock(this.blockIndex);
        }
    }

    /**
     * 返回当前块索引位置。
     *
     * @return 当前块索引；-1 表示读取器已关闭
     */
    public int tell() {
        return this.blockIndex;
    }

    /**
     * 返回块的总数量。
     *
     * @return 块总数
     */
    public int numOfBlocks() {
        return this.headers.numOfBlocks();
    }

    @Override
    public IFieldGroupMeta getFields() {
        return this.headers.getFields();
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
     * 获取一个新的记录容器, 字段组与解码器一致。
     *
     * @return {@link BoxRecord} 实例
     */
    public BoxRecord getRecord() {
        return new BoxRecord(this.headers.getFields());
    }

    /**
     * 获取当前字段组包含的记录总数。
     *
     * @return 记录总数
     */
    public long numOfRecords() {
        return this.headers.numOfRecords();
    }

    /**
     * 判断是否仍存在可读取的下一个块。
     *
     * @return {@code true} 表示仍有未读取的块
     * @throws IllegalStateException 读取器已关闭
     */
    public boolean hasNext() {
        if (this.blockIndex == -1) {
            throw new IllegalStateException("IO Stream closed");
        }

        return this.blockIndex >= 0 && this.blockIndex < this.headers.numOfBlocks();
    }

    /**
     * 关闭读取器并释放相关资源。
     * <p>若输入流是外部传入的共享对象, 则不会主动关闭该流. </p>
     *
     * @throws IOException 关闭底层流时发生错误
     */
    @Override
    public synchronized void close() throws IOException {
        if (this.blockIndex != -1) {
            try {
                if (this.input.isManaged()) {
                    this.input.get().close();
                }
                this.buffer.close();
            } finally {
                this.blockIndex = -1;
            }
        }
    }
}
