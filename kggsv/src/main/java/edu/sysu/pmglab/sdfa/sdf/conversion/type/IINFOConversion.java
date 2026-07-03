package edu.sysu.pmglab.sdfa.sdf.conversion.type;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
import edu.sysu.pmglab.container.indexable.IndexableMap;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.input.vcf.parser.SVINFOParser;

/**
 * @author Wenjie Peng
 * @create 2025-07-14 14:33
 * @description
 */
public class IINFOConversion {
    final IndexableSet<String> infoKeys;
    IndexableMap<String, Bytes> properties;
    IndexableSet<String> redundantAttr = SVINFOParser.getDroppedInfoKeys();

    public IINFOConversion(IndexableSet<String> infoKeys) {
        this.infoKeys = infoKeys;
        properties = new DynamicIndexableMap<>(this.infoKeys);
    }

    public int indexOfKey(String key) {
        if (infoKeys == null || infoKeys.isEmpty()) {
            return -1;
        }
        return infoKeys.indexOf(key);
    }

    public IINFOConversion setProperties(IndexableMap<String, Bytes> value) {
        this.properties = value;
        return this;
    }

    public IndexableMap<String, Bytes> setProperties(DList<Bytes> values) {
        properties.clear();
        if (values == null || values.isEmpty()) {
            return properties;
        }
        int counter = 0;
        for (Bytes value : values) {
            properties.putByIndex(counter++, value);
        }
        return properties;
    }

    public DList<Bytes> getValidValues() {
        if (properties == null || properties.isEmpty()) {
            return DList.EMPTY();
        }
        DList<Bytes> result = DList.init();
        int size = properties.size();
        for (int i = 0; i < size; i++) {
            String key = properties.keyOfIndex(i);
            if (!redundantAttr.contains(key)) {
                Bytes value = properties.getByIndex(i);
                result.add(value == null ? null : value.detach());
            }
        }
        return result;
    }

    public IINFOConversion newInstance() {
        return new IINFOConversion(infoKeys);
    }
}
