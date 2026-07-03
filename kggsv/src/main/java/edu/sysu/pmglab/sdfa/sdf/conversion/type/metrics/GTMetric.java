package edu.sysu.pmglab.sdfa.sdf.conversion.type.metrics;

import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;

/**
 * @author Wenjie Peng
 * @create 2024-12-18 00:05
 * @description
 */
public interface GTMetric {
    String getBriefName();

    /**
     * here we use description from UKBB
     *
     * @return description for current format attribute
     */
    String getDescription();

    GTMetric newInstance();

    String get(int sampleIndex);

    void readItemByIndexTo(int sampleIndex, ByteStream cache);

    int size();

    void clear();

    void add(Bytes value);

    Bytes encode();

    GTMetric decode(Bytes codec);

    static int getIntByDefault(Bytes value) {
        try {
            return value.parseTextToInt();
        } catch (NumberFormatException e) {
            return -1;
        }
    }

    static float getFloatByDefault(Bytes value) {
        try {
            return value.parseTextToFloat();
        } catch (NumberFormatException e) {
            return -1f;
        }
    }
}
