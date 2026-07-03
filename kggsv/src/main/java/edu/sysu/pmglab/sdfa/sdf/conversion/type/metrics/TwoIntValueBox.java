package edu.sysu.pmglab.sdfa.sdf.conversion.type.metrics;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.bytecode.BytesSplitter;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.type.FieldType;

/**
 * @author Wenjie Peng
 * @create 2024-12-19 19:49
 * @description
 */
public abstract class TwoIntValueBox implements GTMetric {
    IntDList value;
    String briefName;
    String description;
    private FieldType baseType = FieldType.int32List;
    private BytesSplitter splitter = new BytesSplitter(Constant.COMMA);

    public TwoIntValueBox() {
        value = IntDList.init();
    }

    @Override
    public Bytes encode() {
        if (value == null || value.size() == 0) {
            return Bytes.EMPTY;
        }
        Bytes res = baseType.encode(value);
        value.clear();
        return res;
    }

    @Override
    public TwoIntValueBox decode(Bytes codec) {
        if (codec.equals(Bytes.EMPTY)) {
            return null;
        }

        value = baseType.decode(codec);
        return this;
    }

    @Override
    public String get(int sampleIndex) {
        return value.get(sampleIndex * 2) + "," + value.get(sampleIndex * 2 + 1);
    }

    @Override
    public int size() {
        return value.size() / 2;
    }

    @Override
    public void clear() {
        value.clear();
    }

    @Override
    public void add(Bytes value) {
        splitter.init(value);
        while (splitter.hasNext()) {
            Bytes item = splitter.next();
            if (item.startsWith(Constant.PERIOD)) {
                this.value.add(-1);
            } else {
                this.value.add(GTMetric.getIntByDefault(item));
            }
        }
    }

    @Override
    public void readItemByIndexTo(int sampleIndex, ByteStream cache) {
        cache.write(ASCIIUtility.toASCII(value.get(sampleIndex * 2)));
        cache.write(Constant.COMMA);
        cache.write(ASCIIUtility.toASCII(value.get(sampleIndex * 2 + 1)));
    }
}