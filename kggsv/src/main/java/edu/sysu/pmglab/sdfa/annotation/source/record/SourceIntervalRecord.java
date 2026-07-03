package edu.sysu.pmglab.sdfa.annotation.source.record;

import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.record.IRecord;

/**
 * @author Wenjie Peng
 * @create 2024-09-07 07:37
 * @description
 */
public class SourceIntervalRecord implements SourceRecord {
    int indexOfFile;
    int indexOfContig;
    DList<Object> record;
    IntInterval coordinate;


    @Override
    public int getIndexOfFile() {
        return indexOfFile;
    }

    @Override
    public int getIndexOfContig() {
        return indexOfContig;
    }

    @Override
    public SourceIntervalRecord setIndexOfFile(int indexOfFile) {
        this.indexOfFile = indexOfFile;
        return this;
    }

    @Override
    public IntInterval getInterval() {
        return coordinate;
    }

    @Override
    public int getLen() {
        return coordinate.end() - coordinate.start();
    }

    public static SourceIntervalRecord loadCoordinate(IRecord record) {
        SourceIntervalRecord returns = new SourceIntervalRecord();
        returns.indexOfContig = record.get(0);
        returns.coordinate = new IntInterval(record.get(1), record.get(2));
        return returns;
    }

    public static SourceIntervalRecord loadRecord(IRecord record, int startIndex) {
        DList<Object> items = DList.init(record.numOfFields() - startIndex);
        for (int i = startIndex; i < record.numOfFields(); i++) {
            items.set(i, record.get(i));
        }
        return new SourceIntervalRecord().setRecord(items);
    }

    public SourceIntervalRecord setRecord(DList<Object> record) {
        this.record = record;
        return this;
    }

    public DList<Object> getRecord() {
        return record;
    }

    public static SourceIntervalRecord load(IRecord record){
        SourceIntervalRecord returns = new SourceIntervalRecord();
        returns.indexOfContig = record.get(0);
        returns.coordinate = new IntInterval(record.get(1), record.get(2));
        DList<Object> properties = DList.init();
        for (int i = 3; i < record.numOfFields(); i++) {
            properties.add(record.get(i));
        }
        returns.record = properties;
        return returns;
    }
}
