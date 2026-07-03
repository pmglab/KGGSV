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
 * @create 2024-12-19 20:13
 * @description
 */
public abstract class ThreeIntValueBox implements GTMetric {
    IntDList value;
    String briefName;
    String description;
    private FieldType baseType = FieldType.int32List;
    private BytesSplitter splitter = new BytesSplitter(Constant.COMMA);

    public ThreeIntValueBox() {
        value = IntDList.init();
    }

    @Override
    public Bytes encode() {
        if (value == null || value.size() == 0) {
            return Bytes.EMPTY;
        }
        return baseType.encode(value);
    }

    @Override
    public ThreeIntValueBox decode(Bytes codec) {
        if (codec.equals(Bytes.EMPTY)) {
            return null;
        }

        // FIXME
        value = baseType.decode(codec);
        return this;
    }

    @Override
    public String get(int sampleIndex) {
        int base = sampleIndex * 3;
        return value.get(base) + "," +
                value.get(base + 1) + "," +
                value.get(base + 2);
    }

    @Override
    public int size() {
        return value.size() / 3;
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
        int base = sampleIndex * 3;
        cache.write(ASCIIUtility.toASCII(value.get(base)));
        cache.write(Constant.COMMA);
        cache.write(ASCIIUtility.toASCII(value.get(base+1)));
        cache.write(Constant.COMMA);
        cache.write(ASCIIUtility.toASCII(value.get(base+2)));
    }
}
