package edu.sysu.pmglab.ecc;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.type.Box;
import edu.sysu.pmglab.ecc.type.encoder.Encoder;

/**
 * 单字段编码器。
 *
 * <p>
 * 该类负责从记录或直接给定的值中提取指定字段的数据，
 * 通过字段类型对应的 {@link Box} 进行装箱，
 * 并交由 {@link Encoder} 完成序列化写入。
 * </p>
 *
 * <p>
 * 编码器内部可维护编码缓存，支持多次 {@link #encode(IRecord)}
 * 后通过 {@link #flush()} 统一导出编码结果。
 * </p>
 */
public final class ECCFieldEncoder {
    /**
     * 字段元信息，用于定位记录中的字段并确定类型。
     */
    final FieldMeta field;

    /**
     * 字段值装箱器。
     *
     * <p>
     * 用于在编码过程中临时承载字段值，可被反复复用。
     * </p>
     */
    @SuppressWarnings("rawtypes")
    final Box box;

    /**
     * 字段编码器实例，负责将装箱后的字段值序列化为字节流。
     */
    @SuppressWarnings("rawtypes")
    final Encoder encoder;

    /**
     * 构造器方法
     *
     * @param field 字段元信息对象
     */
    public ECCFieldEncoder(FieldMeta field) {
        this.field = field;
        this.box = field.type().newBox();
        this.encoder = this.box.newSeqEncoder();
    }

    /**
     * 关闭字段编码器
     * <p>
     * 释放内部资源并重置装箱器状态.
     */
    public synchronized void close() {
        this.encoder.close();
        this.box.init();
    }

    /**
     * 编码一条记录中的字段值。
     *
     * <p>
     * 从给定记录中提取该字段的值写入装箱器，
     * 并调用编码器完成序列化。
     * 若 {@code record} 为 {@code null}，则编码缺失值。
     * </p>
     *
     * @param record 输入记录，允许为 {@code null}
     * @return 本次编码写入的字节数
     */
    public int encode(IRecord record) {
        if (record == null) {
            box.init();
        } else {
            record.setToBox(field, box);
        }

        return encoder.encode(box);
    }

    /**
     * 直接编码指定的字段值。
     *
     * <p>
     * 将值写入装箱器后调用编码器完成序列化。
     * </p>
     *
     * @param value 字段值对象
     * @return 本次编码写入的字节数
     */
    public int encodeValue(Object value) {
        return encoder.encode(box.set(value));
    }

    /**
     * 刷新并输出缓存区数据
     * <p>
     * 将编码器内部缓存中的数据导出为 {@link Bytes} 对象.
     *
     * @return 当前缓存区中的字节数据
     */
    public Bytes flush() {
        return encoder.flush();
    }
}
