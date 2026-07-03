package edu.sysu.pmglab.sdfa.input.vcf.parser;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.bytecode.BytesSplitter;
import edu.sysu.pmglab.container.indexable.*;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.info.INFOParser;

import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2025-12-08 16:12
 * @description
 */
public class SVINFOParser implements INFOParser {

    final IndexableSet<String> infoKeys = new LinkedSet<>();
    static ConcurrentLinkedSet<String> DROPPED_INFO_KEYS = new ConcurrentLinkedSet<>();

    @Override
    public Map<String, Bytes> parse(Bytes info) {
        if (info.length() != 0 && (info.length() != 1 || info.byteAt(0) != 46)) {
            IndexableMap<String, Bytes> dict = new DynamicIndexableMap<>(infoKeys);
            BytesSplitter splitter = (new BytesSplitter((byte) 59)).init(info);

            while (splitter.hasNext()) {
                Bytes sequence = splitter.next();
                if (sequence.length() > 0) {
                    int equalIndex = sequence.indexOf((byte) 61);
                    String key;
                    if (equalIndex == -1) {
                        key = sequence.toString();
                        int index = infoKeys.indexOf(key);
                        if (index == -1) {
                            infoKeys.add(key);
                            dict.put(key, null);
                        } else {
                            dict.putByIndex(index, null);
                        }
                    } else {
                        key = sequence.subBytes(0, equalIndex).toString();
                        int index = infoKeys.indexOf(key);
                        if (index == -1) {
                            infoKeys.add(key);
                            dict.put(key, sequence.subBytes(equalIndex + 1));
                        } else {
                            dict.putByIndex(index, sequence.subBytes(equalIndex + 1));
                        }
                    }
                }
            }
            if (dict.isEmpty()) {
                return IndexableMap.EMPTY();
            } else {
                return dict.asUnmodifiable();
            }
        } else {
            return IndexableMap.EMPTY();
        }
    }

    @Override
    public Map<String, String> parse(String s) {
        return Map.of();
    }

    public IndexableSet<String> getInfoKeys() {
        return infoKeys;
    }

    public static void addDroppedINFOKey(String infoKey) {
        DROPPED_INFO_KEYS.add(infoKey);
    }

    public static ConcurrentLinkedSet<String> getDroppedInfoKeys() {
        return DROPPED_INFO_KEYS;
    }
}
