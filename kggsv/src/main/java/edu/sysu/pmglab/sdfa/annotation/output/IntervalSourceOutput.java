package edu.sysu.pmglab.sdfa.annotation.output;

import edu.sysu.pmglab.easytools.container.circularqueue.ReusableRecordCircularQueue;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCTableLoader;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.annotation.output.frame.IntervalSourceOutputFrame;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.annotation.source.Source;
import edu.sysu.pmglab.sdfa.annotation.source.SourceHeader;

import java.io.IOException;
import java.util.function.BiFunction;

/**
 * @author Wenjie Peng
 * @create 2024-09-10 01:20
 * @description
 */
public class IntervalSourceOutput implements SourceOutput {
    LiveFile file;
    SourceHeader meta;
    ECCReader reader;
    int[] currentRange;
    int[] needLoadPointerRange;
    IntervalSourceOutputFrame frame;
    private Bytes emptyAnnotationResult;
    ReusableRecordCircularQueue reusableCircularQueue;
    BiFunction<StandardDecompositionSV, IRecord, Boolean> furtherOverlap;

    DList<IRecord> tmpRecordList = DList.init();

    protected IntervalSourceOutput() {

    }

    public static IntervalSourceOutput of(Source source) throws IOException {
        IntervalSourceOutput sourceOutput = new IntervalSourceOutput();
        sourceOutput.file = source.getFile();
        sourceOutput.meta = source.getSourceMeta();
        sourceOutput.furtherOverlap = source.getFurtherOverlap();
        sourceOutput.frame = ((IntervalSourceOutputFrame) source.getSourceOutputFrame()).optimize();
        sourceOutput.emptyAnnotationResult = sourceOutput.frame.buildEmptyAnnotation();
        sourceOutput.reusableCircularQueue = new ReusableRecordCircularQueue();
        IntDList pureLoadIndexes = sourceOutput.frame.getPureLoadIndexes();
        ECCTable table = new ECCTableLoader()
                .addRecordsFrom(source.getFile(), null)
                .addOptionsFrom(source.getFile(), null)
                .build();
        IntDList copy = IntDList.copyOf(pureLoadIndexes.toArray());
        copy.sort();
        ECCInputOption eccInputOption = new ECCInputOption(table, false);
        for (int i = 0; i < copy.size(); i++) {
            eccInputOption.addField(table.getField(copy.get(i)));
        }
        sourceOutput.reader = eccInputOption.instance();
        sourceOutput.reader.close();
        return sourceOutput;
    }

    public boolean accept(IntInterval range) throws IOException {
        int startPointer = range.start();
        if (startPointer == -1) {
            return false;
        }
        int endPointer = range.end();
        reader = new ECCReader(reader.getInputOption());
        if (startPointer >= reader.tell()) {
            reusableCircularQueue.clear();
            reader.seek(startPointer);
        }
        reader.limit(range.start(), endPointer + 1);
        IRecord record;
        while ((record = reader.read()) != null) {
            reusableCircularQueue.enqueue(record);
        }
        return true;
    }

    public boolean writeAnnotation(StandardDecompositionSV sdsv, ByteStream cache) {
        int size = reusableCircularQueue.size();
        boolean existAnnotation = false;
        DList<IRecord> records = DList.init(size);
        if (furtherOverlap == null) {
            existAnnotation = true;
            records = DList.init();
            for (int i = 0; i < size; i++) {
                records.add(reusableCircularQueue.get(i));
            }
        } else {
            for (int i = 0; i < size; i++) {
                IRecord sourceRecord = reusableCircularQueue.get(i);
                Boolean overlap = furtherOverlap.apply(sdsv, sourceRecord);
                if (overlap) {
                    existAnnotation = true;
                    records.add(sourceRecord);
                }
            }
        }
        if (existAnnotation) {
            frame.write(records, cache);
        }
        if (!existAnnotation) {
            cache.write(emptyAnnotationResult);
        }
        return existAnnotation;
    }

    public Bytes getEmptyAnnotationResult() {
        return emptyAnnotationResult;
    }


    @Override
    public void expand(int startPointer, int endPointer) {
        if (this.needLoadPointerRange == null) {
            needLoadPointerRange = new int[]{startPointer, endPointer};
            return;
        }
        needLoadPointerRange[1] = Math.max(needLoadPointerRange[1], endPointer);
    }

    @Override
    public void mapPointer() throws IOException {
        if (needLoadPointerRange == null) {
            return;
        }
        IRecord record = reader.getRecord();
        if (currentRange == null || needLoadPointerRange[0] > currentRange[1]) {
            // all loaded data will be dropped
            reader = new ECCReader(reader.getInputOption());
            reader.limit(needLoadPointerRange[0], needLoadPointerRange[1] + 1);
            reusableCircularQueue.clear();
            int numOfNeedLoadedRecords = needLoadPointerRange[1] - needLoadPointerRange[0] + 1;
            for (int i = 0; i < numOfNeedLoadedRecords; i++) {
                reader.read(record);
                reusableCircularQueue.enqueue(record);
            }
            reader.close();
            if (currentRange == null) {
                currentRange = new int[2];
            }
            currentRange[0] = needLoadPointerRange[0];
            currentRange[1] = needLoadPointerRange[1];
            needLoadPointerRange = null;
            return;
        }
        if (needLoadPointerRange[1] <= currentRange[1]) {
            // loaded data can be reused
            // first drop unused loaded data
            for (int i = 0; i < needLoadPointerRange[0] - currentRange[0]; i++) {
                reusableCircularQueue.dequeue();
            }
        } else {
            // first drop partial loaded data
            for (int i = 0; i < needLoadPointerRange[0] - currentRange[0]; i++) {
                reusableCircularQueue.dequeue();
            }
            // load new data
            reader = new ECCReader(reader.getInputOption());
            reader.limit(currentRange[1] + 1, needLoadPointerRange[1] + 1);
            int numOfNeedLoadedSize = needLoadPointerRange[1] - currentRange[1];
            for (int i = 0; i < numOfNeedLoadedSize; i++) {
                reader.read(record);
                reusableCircularQueue.enqueue(record);
            }
            reader.close();
            currentRange[1] = needLoadPointerRange[1];
        }
        currentRange[0] = needLoadPointerRange[0];
        needLoadPointerRange = null;
    }

    public int numOfNeededRecords() {
        if (needLoadPointerRange == null) {
            return currentRange == null ? 0 : currentRange[1] - currentRange[0] + 1;
        }
        if (currentRange == null) {
            return needLoadPointerRange[1] - needLoadPointerRange[0] + 1;
        }
        return Math.max(needLoadPointerRange[1], currentRange[1]) - needLoadPointerRange[0] + 1;
    }

    @Override
    public boolean writeAnnotation(StandardDecompositionSV sdsv, ByteStream cache, int startPointer, int endPointer) {
        if (startPointer == -1) {
            cache.write(emptyAnnotationResult);
            return false;
        }
        int numOfDropRecords = startPointer - currentRange[0];
        int numOfRelatedRecords = endPointer - startPointer + 1;
        tmpRecordList.clear();
        if (furtherOverlap == null) {
            for (int i = 0; i < numOfDropRecords; i++) {
                reusableCircularQueue.dequeue();
                currentRange[0] = currentRange[0] + 1;
            }
            for (int i = 0; i < numOfRelatedRecords; i++) {
                tmpRecordList.add(reusableCircularQueue.get(i));
            }
        } else {
            for (int i = 0; i < numOfDropRecords; i++) {
                reusableCircularQueue.dequeue();
                currentRange[0] = currentRange[0] + 1;
            }
            for (int i = 0; i < numOfRelatedRecords; i++) {
                IRecord sourceRecord = reusableCircularQueue.get(i);
                Boolean overlap = furtherOverlap.apply(sdsv, sourceRecord);
                if (overlap) {
                    tmpRecordList.add(sourceRecord);
                }
            }
        }
        if (!tmpRecordList.isEmpty()) {
            frame.write(tmpRecordList, cache);
            return true;
        } else {
            cache.write(emptyAnnotationResult);
            return false;
        }
    }

    @Override
    public Bytes getHeader() {
        return frame.getHeader();
    }
}

