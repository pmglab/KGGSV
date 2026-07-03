package edu.sysu.pmglab.sdfa.sdf.conversion.type.metrics;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.type.FieldType;

/**
 * @author Wenjie Peng
 * @create 2024-12-18 00:09
 * @description
 */
public abstract class SingleIntValueBox implements GTMetric {
    IntDList value;
    String briefName;
    String description;
    private final FieldType baseType = FieldType.int32List;

    public SingleIntValueBox() {
        value = IntDList.init();
    }

    public FieldType getFieldType() {
        return FieldType.varInt32;
    }

    public abstract SingleIntValueBox newInstance();

    public Bytes encode() {
        if (value == null || value.size() == 0) {
            return Bytes.EMPTY;
        }
        Bytes res = baseType.encode(value);
        value.clear();
        return res;
    }

    public SingleIntValueBox decode(Bytes codec) {
        if (codec.equals(Bytes.EMPTY)) {
            return null;
        }
        value = baseType.decode(codec);
        return this;
    }

    public void add(Bytes item) {
        if (item.startsWith(Constant.PERIOD)) {
            value.add(-1);
        } else {
            value.add(GTMetric.getIntByDefault(item));
        }
    }
    @Override
    public int size() {
        return value.size();
    }

    @Override
    public void clear() {
        value.clear();
    }

    @Override
    public String get(int sampleIndex) {
        return String.valueOf(value.get(sampleIndex));
    }

    @Override
    public void readItemByIndexTo(int index, ByteStream cache) {
        cache.write(ASCIIUtility.toASCII(value.get(index)));
    }
}
