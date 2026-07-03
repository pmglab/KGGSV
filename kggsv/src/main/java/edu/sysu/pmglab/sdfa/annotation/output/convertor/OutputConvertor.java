package edu.sysu.pmglab.sdfa.annotation.output.convertor;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.record.IRecord;

/**
 * @author Wenjie Peng
 * @create 2024-09-09 01:21
 * @description
 */
public interface OutputConvertor {

    default Bytes output(DList<IRecord> relatedSourceRecords, int columnRelatedIndex){
        return null;
    }
    default Bytes output(DList<IRecord> relatedSourceRecords, IntDList columnRelatedIndexes){
        return null;
    }
}
