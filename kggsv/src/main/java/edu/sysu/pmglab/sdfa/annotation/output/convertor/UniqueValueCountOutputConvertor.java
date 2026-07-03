package edu.sysu.pmglab.sdfa.annotation.output.convertor;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.record.IRecord;

/**
 * @author Wenjie Peng
 * @create 2024-09-09 02:36
 * @description
 */
public class UniqueValueCountOutputConvertor implements OutputConvertor {
    IntDList counts = IntDList.init();
    ByteStream cache = new ByteStream();
    LinkedSet<Object> keys = new LinkedSet<>();

    @Override
    public Bytes output(DList<IRecord> relatedSourceRecords, int columnRelatedIndex) {
        keys.clear();
        cache.clear();
        counts.clear();
        for (IRecord record : relatedSourceRecords) {
            Object value = record.get(columnRelatedIndex);
            int index = keys.indexOf(value);
            if (index == -1) {
                counts.add(1);
                keys.add(value);
            } else {
                counts.set(index, counts.get(index) + 1);
            }
        }
        int size = keys.size();
        for (int i = 0; i < size; i++) {
            cache.write(ASCIIUtility.toASCII(keys.valueOf(i).toString(),Constant.CHAR_SET));
            cache.write(Constant.LEFT_BRACE);
            cache.write(ASCIIUtility.toASCII(counts.get(i)));
            cache.write(Constant.RIGHT_BRACE);
            if (i != size - 1) {
                cache.write(Constant.SEMICOLON);
            }
        }
        return cache.asBytes(false);
    }

    @Override
    public Bytes output(DList<IRecord> relatedSourceRecords, IntDList columnRelatedIndexes) {
        return output(relatedSourceRecords, columnRelatedIndexes.get(0));
    }
}
