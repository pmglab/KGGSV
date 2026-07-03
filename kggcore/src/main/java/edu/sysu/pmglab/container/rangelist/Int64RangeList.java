package edu.sysu.pmglab.container.rangelist;

import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.interval.LongInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.LongDList;
import edu.sysu.pmglab.utils.Assert;
import gnu.trove.iterator.TLongIterator;

import java.util.Comparator;
import java.util.Iterator;
import java.util.NoSuchElementException;
import java.util.RandomAccess;

/**
 * 一种用于高效存储非负整数的紧凑型数据结构，通过识别并合并连续整数区间（range），
 * 将相邻或重复的值聚合在一起以减少内存占用。
 */
public class Int64RangeList implements RandomAccess {
    /**
     * 按 {@code start} 升序、再按 {@code end} 升序的比较器，
     * 用于对桶（Bucket）进行排序。
     */
    private static final Comparator<Bucket> COMPARATOR = new Comparator<Bucket>() {
        final Comparator<Bucket> comparator = Comparator.comparingLong((Bucket o) -> o.start).thenComparingLong(o -> o.end);

        @Override
        public int compare(Bucket o1, Bucket o2) {
            return comparator.compare(o1, o2);
        }
    };

    /**
     * 当前所有区间展开后的元素总数量。
     */
    private long size;

    /**
     * 存储所有区间桶（Bucket），每个桶表示一个连续整数区间及其重复次数。
     */
    private final DList<Bucket> buckets;

    /**
     * 构造一个空的 Int64RangeList。
     */
    public Int64RangeList() {
        this.size = 0L;
        this.buckets = DList.init();
    }

    /**
     * 内部构造器。
     *
     * @param size    元素总数量
     * @param buckets 区间桶列表
     */
    private Int64RangeList(long size, DList<Bucket> buckets) {
        this.size = size;
        this.buckets = buckets;
    }

    /**
     * 从三元组数组 [start, end, count] 解析生成 {@code Int64RangeList}。
     *
     * @param arrays 三元组数组（长度必须为 3 的倍数）
     * @return 解码得到的 {@code Int64RangeList}
     * @throws UnsupportedOperationException 若数组长度不是 3 的倍数
     */
    public static Int64RangeList decode(long[] arrays) {
        if (arrays == null || arrays.length == 0) {
            return new Int64RangeList();
        }

        if (arrays.length % 3 != 0) {
            throw new UnsupportedOperationException(
                    "Invalid array length: must be a multiple of 3, but got " + arrays.length
            );
        }

        Int64RangeList list = new Int64RangeList();
        for (int i = 0; i < arrays.length; i += 3) {
            long start = arrays[i];
            long end = arrays[i + 1];
            long count = arrays[i + 2];

            list.add0(start, end, count);
        }

        return list;
    }

    /**
     * 从二进制 {@link Bytes} 数据解码生成 {@code Int64RangeList}。
     *
     * @param byteCode 二进制数据
     * @return 解码得到的 {@code Int64RangeList}
     */
    public static Int64RangeList decode(Bytes byteCode) {
        Int64RangeList list = new Int64RangeList();
        ByteStream reader = byteCode.toReaderStream();
        while (reader.rRemaining() > 0) {
            long start = reader.getVarInt64();
            long end = reader.getVarInt64();
            long count = reader.getVarInt64();

            list.add0(start, end, count);
        }
        reader.close();
        return list.asUnmodifiable();
    }

    /**
     * 对内部所有区间进行排序并重新压缩。
     *
     * <p>
     * 排序语义：
     * </p>
     *
     * <ul>
     *     <li>所有 bucket 会被视为展开后的整数流；</li>
     *     <li>排序后重新聚合为区间 + count 形式；</li>
     *     <li>不会真正展开所有整数值；</li>
     *     <li>采用 weighted interval sweep-line 算法完成重建。</li>
     * </ul>
     *
     * <p>
     * 例如：
     * </p>
     *
     * <pre>
     * [1-3] x2
     * [2-4] x1
     * </pre>
     *
     * 等价于：
     *
     * <pre>
     * 1,2,3,1,2,3,2,3,4
     * </pre>
     *
     * 排序后重新压缩为：
     *
     * <pre>
     * [1-1] x2
     * [2-3] x3
     * [4-4] x1
     * </pre>
     *
     * <p>
     * 时间复杂度：
     * </p>
     *
     * <pre>
     * O(n log n)
     * </pre>
     *
     * 其中 n 为 bucket 数量。
     */
    public void sort() {
        if (this.buckets.isEmpty() || this.buckets.size() == 1) {
            return;
        }

        /**
         * sweep-line event:
         *
         * start     -> +count
         * end + 1   -> -count
         */
        DList<Event> events = DList.init(this.buckets.size() * 2);

        for (Bucket bucket : this.buckets) {
            // entering interval
            events.add(new Event(bucket.start, bucket.count));

            // leaving interval
            if (bucket.end != Long.MAX_VALUE) {
                events.add(new Event(bucket.end + 1L, -bucket.count));
            }
        }

        // sort events by coordinate
        events.sort(Comparator.comparingLong(o -> o.position));

        Int64RangeList ordered = new Int64RangeList();

        long active = 0L;
        int index = 0;

        while (index < events.size()) {
            long currentPos = events.get(index).position;

            /**
             * merge same-position events
             */
            long delta = 0L;

            while (index < events.size()
                    && events.get(index).position == currentPos) {
                delta += events.get(index).delta;
                index++;
            }

            active += delta;

            /**
             * no next interval
             */
            if (index >= events.size()) {
                break;
            }

            long nextPos = events.get(index).position;

            /**
             * active interval:
             *
             * [currentPos, nextPos - 1]
             */
            if (active > 0 && currentPos <= nextPos - 1L) {
                ordered.add0(
                        currentPos,
                        nextPos - 1L,
                        active
                );
            }
        }

        // replace buckets
        this.buckets.clear();
        this.buckets.addAll(ordered.buckets);

        // recompute size
        this.size = ordered.size;
    }

    /**
     * sweep-line event
     */
    private static class Event {
        /**
         * coordinate
         */
        final long position;

        /**
         * count delta
         */
        final long delta;

        Event(long position, long delta) {
            this.position = position;
            this.delta = delta;
        }
    }

    /**
     * 返回指定索引位置的整数值。
     *
     * @param index 索引位置（从 0 开始）
     * @return 索引位置的值
     * @throws ArrayIndexOutOfBoundsException 当索引超出范围
     */
    public long get(long index) {
        if (index >= 0 && index < size) {
            long count = 0;
            for (Bucket bucket : buckets) {
                long rangeSize = (bucket.getEnd() - bucket.getStart()) + 1;
                long rangeCount = rangeSize * bucket.getCount();
                if (index < count + rangeCount) {
                    return (bucket.start + ((index - count) % rangeSize));
                }

                count = count + rangeCount;
            }
        }
        throw new ArrayIndexOutOfBoundsException(String.valueOf(index));
    }

    /**
     * 添加一个整数值。连续递增的值会被自动合并为区间。
     *
     * @param varInt 要添加的值
     * @return 本对象
     * @throws OutOfMemoryError 超出最大容量
     */
    private Int64RangeList add0(long varInt, long times) {
        if (times > 0) {
            if (buckets.isEmpty()) {
                buckets.add(new Bucket(varInt, varInt, times));
            } else {
                // 尝试往最后一个桶追加数据
                if (buckets.lastGet(0).tryToAdd(varInt, times)) {
                    while (buckets.size() >= 2) {
                        if (buckets.lastGet(1).tryToAdd(buckets.lastGet(0))) {
                            buckets.popLast();
                        } else {
                            break;
                        }
                    }
                } else {
                    // 无法合并至最后的桶
                    buckets.add(new Bucket(varInt, varInt, times));
                }
            }

            this.size = Math.addExact(this.size, times);
        } else if (times < 0) {
            throw new IllegalArgumentException("times must be greater than 0, but got " + times);
        }
        return this;
    }

    /**
     * 添加数据, 连续递增的数据会被合并到同一个区间
     *
     * @return 当前实例
     */
    private Int64RangeList add0(long start, long end, long times) {
        if (times > 0) {
            if (buckets.isEmpty()) {
                buckets.add(new Bucket(start, end, times));
            } else {
                if (buckets.lastGet(0).tryToAdd(start, end, times)) {
                    while (buckets.size() >= 2) {
                        if (buckets.lastGet(1).tryToAdd(buckets.lastGet(0))) {
                            buckets.popLast();
                        } else {
                            break;
                        }
                    }
                } else {
                    // 生成新桶之前, 检查上一批数据是否相同, 可以进一步合并桶
                    buckets.add(new Bucket(start, end, times));
                }
            }

            for (int i = 0; i < times; i++) {
                this.size = Math.addExact(this.size, end - start + 1L);
            }
        } else if (times < 0) {
            throw new IllegalArgumentException("times must be greater than 0, but got " + times);
        }
        return this;
    }

    /**
     * 添加一个整数值。连续递增的值会被自动合并为区间。
     *
     * @param varInt 要添加的值
     * @return 本对象
     * @throws OutOfMemoryError 超出最大容量
     */
    public Int64RangeList add(long varInt) {
        add0(varInt, 1);
        return this;
    }

    /**
     * 添加一组整数值。
     *
     * @param varInts 整数数组
     * @return 本对象
     * @throws OutOfMemoryError 超出最大容量
     */
    public Int64RangeList adds(long[] varInts) {
        for (long value : varInts) {
            add0(value, 1);
        }
        return this;
    }

    /**
     * 合并另一个 {@code Int64RangeList} 的所有数据。
     *
     * @param varInts 另一个 {@code Int64RangeList}
     * @return 本对象
     * @throws OutOfMemoryError 超出最大容量
     */
    public Int64RangeList adds(Int64RangeList varInts) {
        for (Bucket bucket : varInts.buckets) {
            add0(bucket.start, bucket.end, bucket.count);
        }

        return this;
    }

    /**
     * 添加一个区间内的所有整数。
     *
     * @param interval 区间对象
     * @return 本对象
     */
    public Int64RangeList addInterval(LongInterval interval) {
        return add0(interval.start(), interval.end(), 1);
    }

    /**
     * 添加一个区间内的所有整数。
     *
     * @param start 区间起点（含）
     * @param end   区间终点（含）
     * @return 本对象
     */
    public Int64RangeList addInterval(long start, long end) {
        return add0(start, end, 1);
    }

    /**
     * @return 当前存储的总元素个数
     */
    public long size() {
        return this.size;
    }

    /**
     * 判断是否包含指定值。
     *
     * @param value 指定的整数值
     * @return 是否包含该值
     */
    public boolean contains(long value) {
        for (Bucket interval : this.buckets) {
            if (interval.start <= value && interval.end >= value) {
                return true;
            }
        }

        return false;
    }

    /**
     * 将当前对象编码为三元组数组 [start, end, count]。
     *
     * @return 三元组数组
     */
    public long[] encode() {
        long[] returns = new long[this.buckets.size() * 3];

        for (int bucketIndex = 0; bucketIndex < this.buckets.size(); bucketIndex++) {
            Bucket bucket = this.buckets.get(bucketIndex);
            returns[bucketIndex * 3] = bucket.start;
            returns[bucketIndex * 3 + 1] = bucket.end;
            returns[bucketIndex * 3 + 2] = bucket.count;
        }
        return returns;
    }

    /**
     * 将当前对象编码为二进制并写入到指定的 ByteStream 容器中。
     *
     * @param container 输出容器
     * @return 写入的字节数
     */
    public int encodeTo(ByteStream container) {
        int length = 0;

        for (int bucketIndex = 0; bucketIndex < this.buckets.size(); bucketIndex++) {
            Bucket bucket = this.buckets.get(bucketIndex);

            length += container.putVarInt64(bucket.start);
            length += container.putVarInt64(bucket.end);
            length += container.putVarInt64(bucket.count);
        }

        return length;
    }

    /**
     * 清空所有数据。
     *
     * @return 本对象
     */
    public Int64RangeList clear() {
        this.buckets.clear();
        this.size = 0L;
        return this;
    }

    /**
     * 返回一个按值迭代所有元素的迭代器。
     *
     * @return TLongIterator 迭代器
     */
    public TLongIterator iterator() {
        return new TLongIterator() {
            private final Iterator<Int64RangeList.Bucket> outerIterator = buckets.iterator();
            private TLongIterator innerIterator = null;

            @Override
            public boolean hasNext() {
                while ((innerIterator == null || !innerIterator.hasNext()) && outerIterator.hasNext()) {
                    innerIterator = outerIterator.next().iterator();
                }
                return innerIterator != null && innerIterator.hasNext();
            }

            @Override
            public void remove() {
                throw new UnsupportedOperationException();
            }

            @Override
            public long next() {
                if (!hasNext()) {
                    throw new NoSuchElementException();
                }
                return innerIterator.next();
            }
        };
    }

    /**
     * 将所有元素展开为 LongList。
     *
     * @return 包含所有元素的 LongList
     * @throws OutOfMemoryError 当元素数量过多时抛出
     */
    public LongDList toList() {
        if (size() >= Long.MAX_VALUE - 2) {
            throw new OutOfMemoryError();
        }
        LongDList list = LongDList.init((int) size());
        for (Bucket bucket : this.buckets) {
            for (int i = 0; i < bucket.count; i++) {
                for (long value = bucket.start; value <= bucket.end; value++) {
                    list.add(value);
                }
            }
        }

        return list;
    }

    @Override
    public String toString() {
        if (size == 0) {
            return "";
        }

        ByteStream buffer = new ByteStream();
        for (Bucket bucket : this.buckets) {
            if (bucket.start == bucket.end) {
                for (int i = 0; i < bucket.count; i++) {
                    for (long value = bucket.start; value <= bucket.end; value++) {
                        buffer.putText(value);
                        buffer.write(',');
                    }
                }
            } else {
                for (int i = 0; i < bucket.count; i++) {
                    buffer.putText(bucket.start);
                    buffer.write('-');
                    buffer.putText(bucket.end);
                    buffer.write(',');
                }
            }
        }

        if (buffer.length() > 0) {
            buffer.wSeek(buffer.wTell() - 1);
        }
        return buffer.asBytes().toString();
    }

    /**
     * 将对象内容以文本形式导出为 {@link Bytes}。
     *
     * @return 文本格式内容
     */
    public Bytes toBytes() {
        if (size == 0) {
            return Bytes.EMPTY;
        }

        ByteStream buffer = new ByteStream();
        for (Bucket bucket : this.buckets) {
            if (bucket.start == bucket.end) {
                for (int i = 0; i < bucket.count; i++) {
                    for (long value = bucket.start; value <= bucket.end; value++) {
                        buffer.putText(value);
                        buffer.write(',');
                    }
                }
            } else {
                for (int i = 0; i < bucket.count; i++) {
                    buffer.putText(bucket.start);
                    buffer.write('-');
                    buffer.putText(bucket.end);
                    buffer.write(',');
                }
            }
        }

        if (buffer.length() > 0) {
            buffer.wSeek(buffer.wTell() - 1);
        }
        return buffer.asBytes();
    }

    /**
     * 返回一个不可变的视图对象。
     * 对该视图对象的修改操作会抛出 {@link UnsupportedOperationException}。
     *
     * @return 不可变对象
     */
    public Int64RangeList asUnmodifiable() {
        return new Int64RangeList(size, buckets) {
            @Override
            public Int64RangeList add(long varInt) {
                throw new UnsupportedOperationException();
            }

            @Override
            public Int64RangeList adds(long[] varInts) {
                throw new UnsupportedOperationException();
            }

            @Override
            public Int64RangeList addInterval(LongInterval interval) {
                throw new UnsupportedOperationException();
            }

            @Override
            public Int64RangeList addInterval(long start, long end) {
                throw new UnsupportedOperationException();
            }

            @Override
            public Int64RangeList clear() {
                throw new UnsupportedOperationException();
            }

            @Override
            public Int64RangeList asUnmodifiable() {
                return this;
            }
        };
    }

    /**
     * 表示一个值区间桶。
     * 每个桶表示 [start, end] 范围内的连续整数，重复 count 次。
     */
    private static class Bucket implements Comparable<Bucket> {
        /**
         * 区间起点（包含）
         */
        private long start;

        /**
         * 区间终点（包含）
         */
        private long end;

        /**
         * 重复次数
         */
        private long count;

        /**
         * 构造一个单值桶
         */
        public Bucket(long value) {
            Assert.that(value >= 0, "start and end must be non-negative");
            this.start = value;
            this.end = value;
            this.count = 1;
        }

        /**
         * 构造一个重复次数为 1 的区间桶。
         *
         * @param start 起点
         * @param end   终点
         */
        public Bucket(long start, long end) {
            Assert.that(start >= 0 && end >= 0, "start and end must be non-negative");
            Assert.that(start <= end, "start must not be greater than end");
            this.start = start;
            this.end = end;
            this.count = 1;
        }

        /**
         * 构造一个带重复次数的区间桶。
         *
         * @param start 起点
         * @param end   终点
         * @param count 重复次数
         */
        public Bucket(long start, long end, long count) {
            Assert.that(start >= 0 && end >= 0, "start and end must be non-negative");
            Assert.that(start <= end, "start must not be greater than end");
            Assert.that(count >= 1, "count must be ≥ 1");
            this.start = start;
            this.end = end;
            this.count = count;
        }

        /**
         * @return 起点
         */
        public long getEnd() {
            return this.end;
        }

        /**
         * @return 终点
         */
        public long getStart() {
            return this.start;
        }

        /**
         * @return 重复次数
         */
        public long getCount() {
            return this.count;
        }

        /**
         * 尝试向桶中追加一个值。
         * 若与现有区间连续或相同则合并，否则返回 false。
         */
        public boolean tryToAdd(long value, long times) {
            Assert.that(times >= 1);

            if (this.start == this.end) {
                // 这是一个单值桶
                if (this.start == value) {
                    // 重复值, 扩展桶计数
                    this.count = Math.addExact(this.count, times);
                    return true;
                } else if (this.end < Long.MAX_VALUE && this.end + 1 == value && this.count == 1 && times == 1) {
                    // 非重复值, 但是可以扩展边界
                    this.end = value;
                    return true;
                }
            } else if (this.count == 1 && times == 1 && this.end < Long.MAX_VALUE && this.end + 1 == value) {
                // 非单值桶 <start>-<end>
                this.end = value;
                return true;
            }

            return false;
        }

        /**
         * 尝试向桶中追加一个区间。
         * 若与现有区间连续或相同则合并，否则返回 false。
         */
        public boolean tryToAdd(long start, long end, long times) {
            if (start == end) {
                return tryToAdd(start, times);
            }

            Assert.that(times >= 1);
            Assert.that(start < end);
            if (this.start == start && this.end == end) {
                // 重复内容
                this.count = Math.addExact(this.count, times);
                return true;
            } else if (this.count == 1 && times == 1 && this.end < Long.MAX_VALUE && this.end + 1 == start) {
                // 非重复内容, 但是可以扩展
                this.end = end;
                return true;
            }

            return false;
        }

        /**
         * 尝试合并另一个桶的区间。
         */
        public boolean tryToAdd(Bucket bucket) {
            return tryToAdd(bucket.start, bucket.end, bucket.count);
        }

        /**
         * 返回一个迭代器，依次遍历该区间中所有值（按重复次数展开）。
         *
         * @return TLongIterator
         */
        public TLongIterator iterator() {
            return new TLongIterator() {
                long c = 0;
                long p = start;

                @Override
                public boolean hasNext() {
                    return c < count;
                }

                @Override
                public void remove() {
                    throw new UnsupportedOperationException();
                }

                @Override
                public long next() {
                    try {
                        return p;
                    } finally {
                        p++;
                        if (p > end) {
                            c++;
                            p = start;
                        }
                    }
                }
            };
        }

        @Override
        public int compareTo(Bucket o) {
            int status = Long.compare(start, o.start);
            if (status == 0) {
                status = Long.compare(end, o.end);
            }

            return status;
        }

        @Override
        public String toString() {
            ByteStream buffer = new ByteStream();
            if (this.start == this.end) {
                for (int i = 0; i < this.count; i++) {
                    for (long value = this.start; value <= this.end; value++) {
                        buffer.putText(value);
                        buffer.write(',');
                    }
                }
            } else {
                for (int i = 0; i < this.count; i++) {
                    buffer.putText(this.start);
                    buffer.write('-');
                    buffer.putText(this.end);
                    buffer.write(',');
                }
            }

            if (buffer.length() > 0) {
                buffer.wSeek(buffer.wTell() - 1);
            }
            return buffer.asBytes().toString();
        }
    }
}
