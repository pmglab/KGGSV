package edu.sysu.pmglab.sdfa.sdf.conversion.type.metrics;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.type.basic.StringBox;
import edu.sysu.pmglab.ecc.type.list.ListBox;


/**
 * @author Wenjie Peng
 * @create 2024-12-19 19:54
 * @description
 */
public abstract class SingleStringValue implements GTMetric {
    DList<String> value;
    String briefName;
    String description;
    private ListBox<String> container = new ListBox<>(new StringBox());

    public SingleStringValue() {
        value = DList.init();
    }

    @Override
    public abstract SingleStringValue newInstance();

    @Override
    public Bytes encode() {
        if (value == null || value.isEmpty()) {
            return Bytes.EMPTY;
        }

        return container.set(value).getAndEncode();
    }

    @Override
    public GTMetric decode(Bytes codec) {
        if (value == null || value.isEmpty()) {
            return null;
        }

        container.decodeAndSet(codec);
        value = container.get();
        return this;
    }

    @Override
    public String get(int sampleIndex) {
        return value.get(sampleIndex);
    }

    public static class SingleStringValueBoxInstance extends SingleStringValue {

        @Override
        public String getBriefName() {
            return briefName;
        }

        @Override
        public String getDescription() {
            return description;
        }

        @Override
        public SingleStringValue newInstance() {
            return new SingleStringValueBoxInstance();
        }

        @Override
        public void add(Bytes value) {
            this.value.add(value.toString());
        }

        public SingleStringValueBoxInstance setBriefName(String briefName) {
            this.briefName = briefName;
            return this;
        }

        public SingleStringValueBoxInstance setDescription(String description) {
            this.description = description;
            return this;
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
    public void readItemByIndexTo(int sampleIndex, ByteStream cache) {
        cache.write(ASCIIUtility.toASCII(value.get(sampleIndex), Constant.CHAR_SET));
    }
}
