package edu.sysu.pmglab.kgg.io;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.io.text.reader.CustomSeparator;
import edu.sysu.pmglab.io.text.reader.ISeparator;

import java.util.Collection;

/**
 * 通用分隔符探测器：按行内容自动选择制表符、空格或逗号分隔。
 */
public class OrderSeparator implements ISeparator {
    private CustomSeparator inner = null;

    /**
     * 将一行字节数据拆分为字段集合。
     *
     * @param bytes 原始行字节
     * @param collection 输出字段集合
     */
    @Override
    public void splitTo(Bytes bytes, Collection<Bytes> collection) {
        if (inner == null) {
            if (bytes.indexOf((byte) '\t') != -1) {
                inner = new CustomSeparator((byte) '\t');
            } else if (bytes.indexOf((byte) ' ') != -1) {
                inner = new CustomSeparator((byte) ' ');
            } else if (bytes.indexOf((byte) ',') != -1) {
                inner = new CustomSeparator((byte) ',');
            } else {
                // 兼容历史行为：默认退化到系统默认分隔器
                inner = new CustomSeparator();
            }
        }
        inner.splitTo(bytes, collection);
    }
}
