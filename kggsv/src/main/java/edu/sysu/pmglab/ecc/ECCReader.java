package edu.sysu.pmglab.ecc;

import edu.sysu.pmglab.container.interval.LongInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.pointer.Pointer;
import edu.sysu.pmglab.ecc.compressor.IDecompressor;
import edu.sysu.pmglab.ecc.field.FieldAccessor;
import edu.sysu.pmglab.ecc.field.IFieldGroupMeta;
import edu.sysu.pmglab.ecc.field.IFieldSchema;
import edu.sysu.pmglab.ecc.policy.BlockPolicy;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.record.Record;
import edu.sysu.pmglab.ecc.scanner.RecordScanner;
import edu.sysu.pmglab.ecc.scanner.ScanDecision;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.MultiReaderStream;

import java.io.Closeable;
import java.io.IOException;
import java.util.Iterator;
import java.util.NoSuchElementException;

/**
 * ECC 文件顺序读取器。
 *
 * <p>
 * {@code ECCReader} 根据 {@link ECCInputOption} 提供的字段选择和读取策略，
 * 按记录索引顺序读取 ECC 数据表中的记录。
 * </p>
 *
 * <p>
 * 读取过程由内部 {@link Pointer} 控制，用于维护当前位置、可读区间及分区读取行为。
 * </p>
 */
public final class ECCReader implements Iterable<IRecord>, FieldAccessor, Closeable {
    /**
     * 输入配置参数快照。
     */
    final ECCInputOption option;

    /**
     * 记录读取指针。
     */
    final Pointer pointer;

    /**
     * 各字段组对应的分部读取器。
     */
    final DList<ECCPartReader> parts;

    /**
     * 共享解压器实例。
     */
    final IDecompressor decompressor;

    /**
     * 多路可复用的底层输入流管理器。
     */
    final MultiReaderStream reader;

    /**
     * 读取器关闭标志。
     */
    volatile boolean isClosed = false;

    /**
     * 基于实时文件创建读取器实例。
     *
     * <p>内部会使用该文件构建默认的 {@link ECCInputOption}，
     * 并在构造过程中对配置进行快照，以防止运行期被修改。</p>
     *
     * @param file 输入的 ECC 实时文件
     * @throws IllegalArgumentException 当 {@code file} 为空时抛出
     */
    public ECCReader(LiveFile file) {
        this(new ECCInputOption(file));
    }

    /**
     * 基于数据表创建读取器实例。
     *
     * <p>内部会使用该数据表构建默认的 {@link ECCInputOption}，
     * 并在构造过程中对配置进行快照，以防止运行期被修改。</p>
     *
     * @param table 输入的 ECC 数据表
     * @throws IllegalArgumentException 当 {@code table} 为空时抛出
     */
    public ECCReader(ECCTable table) {
        this(new ECCInputOption(table));
    }

    /**
     * 基于输入配置创建读取器。
     *
     * <p>构造过程中会对配置参数进行快照，以防止运行期修改。</p>
     *
     * @param option 输入配置参数
     * @throws IllegalArgumentException 参数为空时抛出
     */
    public ECCReader(ECCInputOption option) {
        if (option == null) {
            throw new IllegalArgumentException("ECCInputOption must not be null");
        }

        this.option = option.snapshot();
        this.decompressor = IDecompressor.getInstance(this.option.getPolicy().getDecompressor());
        this.reader = new MultiReaderStream(this.option.getPolicy().getMaxCachedFileHandlesPerThread());
        this.pointer = new Pointer(option.available());
        this.parts = DList.init(this.option.numOfFieldGroups());
        for (IFieldGroupMeta group : this.option.getFieldGroups()) {
            // 从 Table 中获取头信息
            ECCHeaders headers = this.option.source().getHeaders(group.groupName());

            // 字段状态
            boolean all = true;
            boolean[] status = new boolean[headers.numOfFields()];
            for (int j = 0; j < status.length; j++) {
                if (this.option.containsField(headers.getField(j))) {
                    status[j] = true;
                } else {
                    status[j] = false;
                    all = false;
                }
            }

            this.parts.add(new ECCPartReader(headers, all ? null : (index, field) -> status[index], this.decompressor, this.reader, false));
        }
    }

    /**
     * 获取绑定的输入配置（快照）。
     *
     * @return 输入配置参数
     */
    public ECCInputOption getInputOption() {
        return this.option;
    }

    @Override
    public IFieldSchema getFields() {
        return this.option.getFields();
    }

    /**
     * 创建一个与当前字段集合匹配的记录容器。
     *
     * @return 可复用的记录容器
     */
    public BoxRecord getRecord() {
        return this.option.getRecord();
    }

    /**
     * 读取下一条记录。
     *
     * @return 记录对象；若已到末尾返回 {@code null}
     * @throws IOException           IO 错误
     * @throws IllegalStateException 若读取器已关闭
     */
    public IRecord read() throws IOException {
        if (this.isClosed) {
            throw new IllegalStateException("ECCReader is closed");
        }

        if (this.pointer.hasNext()) {
            try {
                IRecord record = new Record(this.option.getFields());
                for (ECCPartReader part : this.parts) {
                    if (!part.read(this.pointer.tell(), record)) {
                        throw new IOException("Failed to read record from field group: " + part.getHeaders().groupName());
                    }
                }

                return record;
            } finally {
                this.pointer.next();
            }
        }

        return null;
    }

    /**
     * 读取下一条记录到指定容器。
     *
     * @param record 目标记录容器
     * @return 是否成功读取
     * @throws IOException           IO 错误
     * @throws IllegalStateException 若读取器已关闭
     */
    public boolean read(IRecord record) throws IOException {
        if (this.isClosed) {
            throw new IllegalStateException("ECCReader is closed");
        }

        if (this.pointer.hasNext()) {
            try {
                if (record.getFields() == this.option.getFields()) {
                    for (ECCPartReader part : this.parts) {
                        if (!part.read(this.pointer.tell(), record)) {
                            throw new IOException("Failed to read record from field group: " + part.getHeaders().groupName());
                        }
                    }
                } else {
                    int numOfFieldGroups = record.numOfFieldGroups();
                    if (numOfFieldGroups > 0) {
                        for (ECCPartReader part : this.parts) {
                            if (record.containsGroup(part.getHeaders().groupName())) {
                                if (!part.read(this.pointer.tell(), record)) {
                                    throw new IOException("Failed to read record from field group: " + part.getHeaders().groupName());
                                }
                                numOfFieldGroups--;
                                if (numOfFieldGroups == 0) {
                                    break;
                                }
                            }
                        }
                    }
                }

                return true;
            } finally {
                this.pointer.next();
            }
        }

        return false;
    }

    /**
     * @return 当前指针的副本
     */
    public Pointer getPointer() {
        return this.pointer.clone();
    }

    /**
     * @return 是否仍有记录可读
     */
    public boolean hasNext() {
        return !this.isClosed && this.pointer.hasNext();
    }

    /**
     * @return 剩余可读记录数
     */
    public long remaining() {
        return this.isClosed ? 0 : this.pointer.remaining();
    }

    /**
     * @return 当前可读区间（左闭右开）
     */
    public LongInterval available() {
        return this.pointer.available();
    }

    /**
     * 设置读取区间。
     *
     * @param min 起始索引（含）
     * @param max 结束索引（不含）
     * @return 当前读取器
     */
    public ECCReader limit(long min, long max) {
        if (this.isClosed) {
            throw new IllegalStateException("ECCReader is closed");
        }

        this.pointer.limit(min, max);
        return this;
    }

    /**
     * 设置读取区间。
     *
     * @param interval 左闭右开的索引区间
     * @return 当前读取器
     */
    public ECCReader limit(LongInterval interval) {
        if (this.isClosed) {
            throw new IllegalStateException("ECCReader is closed");
        }

        this.pointer.limit(interval);
        return this;
    }

    /**
     * 清除读取区间限制。
     *
     * @return 当前读取器
     */
    public ECCReader clearLimit() {
        if (this.isClosed) {
            throw new IllegalStateException("ECCReader is closed");
        }

        this.pointer.clearLimit();
        return this;
    }

    /**
     * 移动指针到指定位置。
     *
     * @param pointer 目标索引
     * @return 当前读取器
     */
    public ECCReader seek(long pointer) {
        if (this.isClosed) {
            throw new IllegalStateException("ECCReader is closed");
        }

        this.pointer.seek(pointer);
        return this;
    }

    /**
     * @return 当前指针位置
     */
    public long tell() {
        return this.pointer.tell();
    }

    /**
     * @return 是否已关闭
     */
    public boolean isClosed() {
        return this.isClosed;
    }

    @Override
    public synchronized void close() throws IOException {
        if (!this.isClosed) {
            try {
                for (ECCPartReader part : this.parts) {
                    part.close();
                }

                this.parts.close();
                this.reader.close();
                this.decompressor.close();
            } finally {
                this.isClosed = true;
            }
        }
    }

    /**
     * 将读取器按记录区间拆分为多个子读取器。
     *
     * @param nParts 拆分数量
     * @return 只读的子读取器列表
     * @throws IOException IO 错误
     */
    public DList<ECCReader> part(int nParts) throws IOException {
        try {
            if (this.isClosed) {
                throw new IllegalStateException("ECCReader is closed");
            }

            DList<Pointer> pointers = getPointer().part(nParts);
            if (pointers.isEmpty()) {
                return DList.init(0);
            }
            DList<ECCReader> readers = DList.init(pointers.size());
            for (Pointer pointer : pointers) {
                readers.add(new ECCReader(this.option).limit(pointer.available()));
            }
            return readers;
        } finally {
            close();
        }
    }

    /**
     * 顺序扫描记录，并由回调对象控制扫描流程。
     *
     * <p>
     * 该方法从当前指针位置开始，按记录索引递增顺序扫描数据。
     * 每读取一条记录，都会调用 {@link RecordScanner#scan(long, IRecord)}，
     * 并根据其返回的 {@link ScanDecision} 决定是否继续扫描以及是否调整指针位置。
     * </p>
     *
     * <p>
     * 需要注意的是，在调用 {@link RecordScanner#scan(long, IRecord)} 时，
     * 内部指针已经推进至下一条记录位置，传入的 {@code pointer}
     * 表示当前已读取记录的索引。
     * </p>
     *
     * @param scanner 扫描回调，不可为 {@code null}
     * @return 最后一次扫描返回的决策；若扫描自然结束则返回 {@code null}
     * @throws IOException              IO 错误
     * @throws IllegalArgumentException 若 {@code scanner} 为 {@code null}
     */
    public ScanDecision scan(RecordScanner scanner) throws IOException {
        if (scanner == null) {
            throw new IllegalArgumentException("record scanner must not be null");
        }

        // 执行搜索
        BoxRecord record = scanner.getRecord();
        if (record == null) {
            record = new BoxRecord(this.option.getFields());
        }

        long reset = this.pointer.tell();
        while (read(record)) {
            long pointer = this.pointer.tell() - 1;
            ScanDecision signal = scanner.scan(pointer, record);
            if (signal == null || signal == ScanDecision.CONTINUE) {
                // 继续向后搜索
                continue;
            } else if (signal == ScanDecision.STOP) {
                // 停止搜索
                return ScanDecision.STOP;
            } else if (signal == ScanDecision.STOP_AND_REWIND) {
                this.pointer.seek(pointer);
                return ScanDecision.STOP_AND_REWIND;
            } else if (signal == ScanDecision.STOP_AND_RESET) {
                this.pointer.seek(reset);
                return ScanDecision.STOP_AND_RESET;
            } else if (signal == ScanDecision.STOP_AND_SEEK_TO_START) {
                this.pointer.seek(0);
                return ScanDecision.STOP_AND_SEEK_TO_START;
            } else if (signal == ScanDecision.STOP_AND_SEEK_TO_END) {
                this.pointer.seek(Long.MAX_VALUE);
                return ScanDecision.STOP_AND_SEEK_TO_END;
            } else {
                throw new IllegalStateException("Unexpected scan decision: " + signal);
            }
        }

        return null;
    }

    @Override
    public Iterator<IRecord> iterator() {
        return new Iterator<IRecord>() {
            /**
             * 复用容器
             */
            final BoxRecord record = getRecord();

            @Override
            public boolean hasNext() {
                return ECCReader.this.hasNext();
            }

            @Override
            public IRecord next() {
                try {
                    boolean flag = ECCReader.this.read(this.record);
                    if (flag) {
                        return this.record;
                    } else {
                        throw new NoSuchElementException();
                    }
                } catch (IOException e) {
                    throw new RuntimeException("I/O error occurred while reading ECC records during iteration");
                }
            }
        };
    }
}
