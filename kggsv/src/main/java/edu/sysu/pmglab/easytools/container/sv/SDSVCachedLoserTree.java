package edu.sysu.pmglab.easytools.container.sv;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.annotation.output.SourceOutput;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;

import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2024-10-08 01:58
 * @description
 */
public class SDSVCachedLoserTree extends SDSVLoserTree {
    final int perCacheCount;
    DList<DList<StandardDecompositionSV>> cache = DList.init();
    public static int TOTAL_SV_CACHE_THRESHOLD = 16384;

    public SDSVCachedLoserTree(DList<SDFReader> readers, SDFReaderMode readerMode, String contigName) throws IOException {
        super(readers.size(), readerMode);
        cache.clear();
        this.perCacheCount = TOTAL_SV_CACHE_THRESHOLD / this.numFiles;
        DList<SDFReader> initializedReaders = initializeReaders(readers, contigName);
        cacheAndPrepareReaders(initializedReaders);
        initializeLoserTree();
    }

    public SDSVCachedLoserTree(DList<LiveFile> files, SDFReaderMode readerMode) throws IOException {
        super(files.size(), readerMode);
        this.perCacheCount = TOTAL_SV_CACHE_THRESHOLD / this.numFiles;
        cache.clear();
        DList<SDFReader> readers = DList.init(files.size());
        for (LiveFile file : files) {
            SDFReader sdfReader = new SDFReader(file, readerMode);
            readers.add(sdfReader);
        }
        cacheAndPrepareReaders(readers);
        initializeLoserTree();
    }


    @Override
    public boolean getMinRecords(int numOfRecords, DList<StandardDecompositionSV> collectedSDSVList, IntDList fileIDList, DList<SourceOutput> sourceOutputList) throws IOException {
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
            updateTree(rootIndex);
            // judge annotation
            IntDList annotationIndexes = minRecord.getAnnotationIndexes();
            if (annotationIndexes == null || (annotationSize = annotationIndexes.size()) == 0) {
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

    @Override
    public StandardDecompositionSV getNextMinRecord() throws IOException {
        if (records[rootIndex] == null) {
            // 所有文件都处理完毕
            return null;
        }
        // 当前的最小值
        StandardDecompositionSV minRecord = records[rootIndex].setFileIndex(rootIndex);
        lastIndex = rootIndex;
        // 先检查缓存，如果没有再从胜者文件中读取下一条记录
        updateTree(rootIndex);
        return minRecord;
    }

    public static void setTotalSvCacheThreshold(int totalSVCacheThreshold) {
        TOTAL_SV_CACHE_THRESHOLD = totalSVCacheThreshold;
    }


    protected void updateTree(int index) throws IOException {
        DList<StandardDecompositionSV> svs = cache.get(index);
        if (!svs.isEmpty()) {
            records[rootIndex] = svs.popFirst();
        } else {
            SDFReader reader = readers[rootIndex];
            if (reader.isClosed()) {
                reader.openLastWithLimit();
            }
            for (int i = 0; i < perCacheCount; i++) {
                StandardDecompositionSV sv = reader.read();
                if (sv == null) {
                    break;
                }
                svs.add(sv);
            }
            reader.close();
            records[rootIndex] = svs.isEmpty() ? null : svs.popFirst();
        }
        adjust(rootIndex);
    }


    /**
     * limit the reading range of sdf file at contigName
     *
     * @param readers
     * @param contigName limit contig name
     * @return
     * @throws IOException
     */
    private DList<SDFReader> initializeReaders(DList<SDFReader> readers, String contigName) throws IOException {
        DList<SDFReader> initializedReaders = DList.init(readers.size());
        for (int i = 0; i < readers.size(); i++) {
            SDFReader sdfReader = readers.get(i);
            if (contigName != null) {
                sdfReader = sdfReader.instancePart();
                SDFReader limit = sdfReader.limit(contigName);
                if (limit == null) {
                    sdfReader.limit(0, 0);
                }
                sdfReader.close();
            }
            initializedReaders.add(sdfReader);
        }
        return initializedReaders;
    }

    private void cacheAndPrepareReaders(DList<SDFReader> readers) throws IOException {
        cache.clear();
        int loadCacheCount = 0;
        int reallocateCacheCount = 0;
        for (int i = 0; i < this.numFiles; i++) {
            SDFReader sdfReader = readers.get(i);
            DList<StandardDecompositionSV> currCache = DList.init();
            cache.add(currCache);
            sdfReader.openLastWithLimit();
            for (int j = 0; j < perCacheCount + reallocateCacheCount; j++) {
                StandardDecompositionSV sdsv = sdfReader.read();
                if (sdsv == null) {
                    break;
                }
                currCache.add(sdsv);
                loadCacheCount++;
            }
            reallocateCacheCount = (perCacheCount + reallocateCacheCount - loadCacheCount) / this.numFiles;
            loadCacheCount = 0;
            records[i] = currCache.isEmpty() ? null : currCache.popFirst();  // Use remove(0) instead of popFirst() for ArrayList.
            this.readers[i] = sdfReader;
            sdfReader.close();
        }
    }
}
