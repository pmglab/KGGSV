package edu.sysu.pmglab.easytools.container.sv;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.annotation.output.SourceOutput;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;

import java.io.IOException;
import java.util.Arrays;

/**
 * @author Wenjie Peng
 * @create 2024-09-13 10:12
 * @description
 */
public class SDSVLoserTree {
    protected int lastIndex;
    protected int rootIndex;
    protected final int numFiles;
    protected final SDFReader[] readers;
    protected final DList<LiveFile> files;
    protected final int[] loserTreeIndexes;
    protected final SDFReaderMode readerMode;
    protected final StandardDecompositionSV[] records;

    public SDSVLoserTree(int numFiles, SDFReaderMode readerMode) {
        this.numFiles = numFiles;
        this.readerMode = readerMode;
        this.files = DList.init(numFiles);
        this.readers = new SDFReader[numFiles];
        this.loserTreeIndexes = new int[numFiles];
        this.records = new StandardDecompositionSV[numFiles];
    }

    public SDSVLoserTree(DList<SDFReader> readers, SDFReaderMode readerMode, String contigName) throws IOException {
        this.files = null;
        this.readerMode = readerMode == null ? SDFReaderMode.MERGE : readerMode;
        this.numFiles = readers.size();
        this.records = new StandardDecompositionSV[this.numFiles];
        this.readers = new SDFReader[this.numFiles];
        this.loserTreeIndexes = new int[this.numFiles];
        for (int i = 0; i < this.numFiles; i++) {
            SDFReader sdfReader = readers.get(i);
            sdfReader = new SDFReader(sdfReader.getFile(), this.readerMode);
            SDFReader limit = sdfReader.limit(contigName);
            if (limit == null) {
                sdfReader.limit(0, 0);
                records[i] = null;
                continue;
            }
            records[i] = sdfReader.read();
            sdfReader.close();
            this.readers[i] = sdfReader;
        }
        initializeLoserTree();
    }

    public SDSVLoserTree(DList<LiveFile> files, SDFReaderMode readerMode) throws IOException {
        this.files = files;
        this.numFiles = files.size();
        this.readerMode = readerMode;
        this.records = new StandardDecompositionSV[this.numFiles];
        this.readers = new SDFReader[this.numFiles];
        this.loserTreeIndexes = new int[this.numFiles];

        initializeReaders();
        initializeLoserTree();
    }

    private void initializeReaders() throws IOException {
        for (int i = 0; i < numFiles; i++) {
            SDFReader reader = new SDFReader(files.get(i), readerMode);
            readers[i] = reader;
            records[i] = reader.read();
            reader.close();
        }
    }

    protected void initializeLoserTree() {
        int winner = 0;
        for (int i = 1; i < numFiles; i++) {
            if (beat(i, winner)) {
                winner = i;
            }
        }
        // 非叶子节点初始化为冠军节点
        Arrays.fill(loserTreeIndexes, winner);
        // 插入每个文件的初始记录，调整败者树
        for (int i = numFiles - 1; i >= 0; i--) {
            adjust(i);  // 调整树结构，使其保持败者树的性质
        }
    }

    // 调整败者树，更新胜者和败者
    protected void adjust(int fileIndex) {
        // 从当前节点的父节点开始调整
        int parent = (fileIndex + numFiles) >> 1;
        while (parent > 0) {
            // 不断向上调整直到根节点
            int loserIndex = loserTreeIndexes[parent];
            if (beat(loserIndex, fileIndex)) {
                loserTreeIndexes[parent] = fileIndex;
                fileIndex = loserIndex;
            }
            // 移动到上一个父节点
            parent >>= 1;
        }
        rootIndex = fileIndex;  // 直接赋值
        loserTreeIndexes[0] = fileIndex;
    }

    public boolean getMinRecords(int numOfRecords, DList<StandardDecompositionSV> collectedSDSVList,
                                 IntDList fileIDList, DList<SourceOutput> sourceOutputList) throws IOException {
        int fileID;
        int annotationSize;
        int startPointer, endPointer;
        for (int i = 0; i < numOfRecords; i++) {
            if (records[rootIndex] == null) {
                // finish reading
                return false;
            }
            // get min record
            fileID = rootIndex;
            StandardDecompositionSV minRecord = records[rootIndex];
            // update loser tree
            SDFReader reader = readers[rootIndex];
            if (reader.isClosed()) {
                reader.openLastWithLimit();
            }
            records[rootIndex] = reader.read();
            adjust(rootIndex);
            reader.close();
            // judge annotation
            IntDList annotationIndexes = minRecord.getAnnotationIndexes();
            if ((annotationSize = annotationIndexes.size()) == 0) {
                continue;
            }
            for (int j = 0; j < annotationSize / 2; j++) {
                startPointer = annotationIndexes.get(2 * j);
                if (startPointer == -1) {
                    continue;
                }
                endPointer = annotationIndexes.get(2 * j + 1);
                sourceOutputList.get(j).expand(startPointer, endPointer);

            }
            collectedSDSVList.add(minRecord);
            fileIDList.add(fileID);
        }
        return true;
    }


    // 获取下一个最小的记录
    public StandardDecompositionSV getNextMinRecord() throws IOException {
        if (records[rootIndex] == null) {
            // 所有文件都处理完毕
            return null;
        }
        // 当前的最小值
        StandardDecompositionSV minRecord = records[rootIndex].setFileIndex(rootIndex);
        lastIndex = rootIndex;
        // 从胜者文件中读取下一条记录
        SDFReader reader = readers[rootIndex];
        if (reader.isClosed()) {
            reader.openLastWithLimit();
        }
        records[rootIndex] = reader.read();
        // 调整败者树
        adjust(rootIndex);
        return minRecord;
    }

    public int getNextMinRecordIndex() {
        return rootIndex;
    }

    protected boolean beat(int index1, int index2) {
        StandardDecompositionSV var1 = records[index1];
        StandardDecompositionSV var2 = records[index2];
        if (var1 == null)
            return false;
        if (var2 == null)
            return true;
        // 这里, 当叶节点数据相等时比较分支索引是为了实现排序算法的稳定性
        int status = var1.getCoordinate().compareTo(var2.getCoordinate());
        return status != 0 ? status < 0 : index1 < index2;
    }

    // 关闭所有文件流
    public void close() throws IOException {
        for (SDFReader reader : readers) {
            if (!reader.isClosed())
                reader.close();
        }
    }

    public int getLastIndex() {
        return lastIndex;
    }
}

