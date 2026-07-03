package edu.sysu.pmglab.sdfa.annotation.output.convertor;

import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.record.IRecord;

/**
 * @author Wenjie Peng
 * @create 2024-09-09 02:28
 * @description
 */
public class CountValueOutputConvertor implements OutputConvertor {
    ByteStream cache = new ByteStream();
    @Override
    public Bytes output(DList<IRecord> relatedSourceRecords, int columnRelatedIndex) {
        cache.clear();
        cache.write(ASCIIUtility.toASCII(relatedSourceRecords.size()));
        return cache.asBytes(false);
    }

    @Override
    public Bytes output(DList<IRecord> relatedSourceRecords, IntDList columnRelatedIndexes) {
        cache.clear();
        cache.write(ASCIIUtility.toASCII(relatedSourceRecords.size()));
        return cache.asBytes(false);
    }
}
