package edu.sysu.pmglab.sdfa.nagf;

import edu.sysu.pmglab.easytools.container.sv.SDFManager;
import edu.sysu.pmglab.easytools.container.sv.SingleSDFManager;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.bytecode.StringSplitter;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Pipeline;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.sdfa.nagf.reference.RefGenomicElementManager;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.io.File;
import java.util.HashSet;
import java.util.concurrent.atomic.AtomicInteger;

/**
 * @author Wenjie Peng
 * @create 2024-09-27 00:39
 * @description manager svs from all annotated sdf files
 */
public class AnnotatedSDFManager {
    private static AnnotatedSDFManager instance;
    private static HashSet<SVType> loadedSVTypes;
    private DList<SDSVGenomicIndexedAnnotation> fileIndexedAnnotation;


    /**
     * collect all annotated sdf files
     *
     * @param annotatedDir
     * @param readerMode
     * @return
     */
    public static DList<Pipeline> initTasks(File annotatedDir, File annotatedCacheDir, SDFReaderMode readerMode) {
        if (instance != null) {
            return DList.EMPTY();
        }
        DList<Pipeline> tasks = DList.init();
        AtomicInteger cacheCount = new AtomicInteger(0);
        instance = new AnnotatedSDFManager();
        instance.fileIndexedAnnotation = DList.init();
        LinkedSet<SingleSDFManager> fileManagers = SDFManager.getInstance().getFileManagers();
        int size = fileManagers.size();
        for (int i = 0; i < size; i++) {
            int finalI = i;
            tasks.add(new Pipeline((status, context) -> {
                SingleSDFManager singleFileSDSVManager = fileManagers.valueOf(finalI);
                LiveFile sdfFile = singleFileSDSVManager.getFile();
                singleFileSDSVManager.clearReader();
                String name = sdfFile.name();
                File annotatedLiveFile = FileUtils.getSubFile(annotatedDir, name);
                if (!annotatedLiveFile.exists()) {
                    annotatedLiveFile = FileUtils.getSubFile(annotatedCacheDir, name);
                    cacheCount.incrementAndGet();
                }
                SDFReader sdfReader = new SDFReader(LiveFile.of(annotatedLiveFile.getAbsolutePath()), readerMode);
                instance.add(new SDSVGenomicIndexedAnnotation(singleFileSDSVManager.getIndex(), sdfReader));
                sdfReader.close();
            }));
        }
        tasks.add(Pipeline.WAIT_FOR_ALL);
        tasks.add(new Pipeline((status, context) -> {
            instance.fileIndexedAnnotation.sort(SDSVGenomicIndexedAnnotation::compareTo);
            if (cacheCount.get() != 0) {
                LogBackOptions.getRootLogger().info("Detect " + cacheCount.get() + " annotated files in the cached annotated repository.");
            }
        }));
        return tasks;
    }

    public static ITask initTasksFromPacker(Packer packerFile, SDFReaderMode readerMode) {
        if (instance != null) {
            return ((status, context) -> {
            });
        }
        instance = new AnnotatedSDFManager();
        instance.fileIndexedAnnotation = DList.init();
        return ((status, context) -> {
            if (SDFManager.getInstance() == null) {
                SDFManager.loadFromPacker(packerFile);
            }
            LinkedSet<SingleSDFManager> fileManagers = SDFManager.getInstance().getFileManagers();
            int size = fileManagers.size();
            for (int i = 0; i < size; i++) {
                SDFReader sdfReader = new SDFReader(packerFile.get(i), readerMode);
                instance.add(new SDSVGenomicIndexedAnnotation(i, sdfReader));
                sdfReader.close();
            }
        });
    }

    public DList<StandardDecompositionSV> getSDSVByFileID(int fileID) {
        return fileIndexedAnnotation.get(fileID).sdsvCache;
    }

    static class SDSVGenomicIndexedAnnotation implements Comparable<SDSVGenomicIndexedAnnotation> {
        final int fileID;
        long startPoint = 0;
        DList<StandardDecompositionSV> sdsvCache;

        final SDFReader reader;
        final long numOfRecords;

        public SDSVGenomicIndexedAnnotation(int fileID, SDFReader reader) {
            this.reader = reader;
            this.fileID = fileID;
            this.sdsvCache = DList.init();
            this.numOfRecords = reader.numOfRecords();
        }

        /**
         * continue loading the sdsv from the last start pointer until the start sdsv annotation index is larger than or equal to maxRefIndex
         * at the same time, the related sdsv is registered into the related sdsv index cache of responding rna elements
         *
         * @param minRefIndex min reference rna index
         * @param maxRefIndex max reference rna index
         * @return ITask object
         */
        public ITask updateSDSVIndexInRelatedRefRNA(int minRefIndex, int maxRefIndex) {
            return ((status, context) -> {
                // 内存泄漏修复：使用 try-finally 确保 reader 总是被关闭
                try {
                    dropTopNoAnnotationSDSVs(minRefIndex);
                    // seek th pointer reference file to [minRefIndex, maxRefIndex)
                    reader.open();
                    reader.limit(startPoint, reader.numOfRecords());

                    int indexOfSDSV = 0;
                    int size = sdsvCache.size();

                    RefGenomicElementManager refGenomicElementManager = RefGenomicElementManager.getInstance();
                    if (size != 0) {
                        for (int i = 0; i < size; i++) {
                            IntDList annotationIndexes = sdsvCache.get(i).getAnnotationIndexes();
                            int updateFlag = updateRefRNARelatedSDSV(
                                    annotationIndexes, indexOfSDSV++,
                                    minRefIndex, maxRefIndex,
                                    refGenomicElementManager
                            );
                            // annotation start index beyond with maxRefIndex
                            if (updateFlag == 0) {
                                // 内存泄漏修复：提前返回前关闭 reader
                                reader.close();
                                return;
                            }
                        }
                    }
                    StandardDecompositionSV sdsv;
                    while ((sdsv = reader.read()) != null) {
                        if (loadedSVTypes != null && !loadedSVTypes.contains(sdsv.getType())) {
                            continue;
                        }
                        IntDList annotationIndexes = sdsv.getAnnotationIndexes();
                        int updateFlag = updateRefRNARelatedSDSV(annotationIndexes, indexOfSDSV++, minRefIndex, maxRefIndex, refGenomicElementManager);
                        // no overlap with [minRefIndex, maxRefIndex)
                        switch (updateFlag){
                            case -1:
                                indexOfSDSV--;
                                break;
                            case 0:
                                sdsvCache.add(sdsv);
                                startPoint = reader.tell();
                                reader.close();
                                return;
                            case 1:
                                sdsvCache.add(sdsv);
                                break;
                            default:
                                break;
                        }
                    }
                } finally {
                    // 内存泄漏修复：确保 reader 总是被关闭，即使发生异常或正常结束
                    // 注意：reader 是 final 字段，不会为 null，只需要检查是否已关闭
                    try {
                        if (!reader.isClosed()) {
                            reader.close();
                        }
                    } catch (Exception e) {
                        // 忽略关闭时的异常，避免影响主流程
                    }
                }
            });
        }

        public boolean check() {
            return startPoint < numOfRecords;
        }

        /**
         * update reference RNA with related SDSV indexes
         *
         * @param annotationIndexes sdsv related SV
         * @param indexOfSDSV       corresponding sdsv index in the cache list
         * @param minRefIndex       collected min reference pointer index
         * @param maxRefIndex       collected max reference pointer index
         * @return -1 represents no annotation, 0 represents no overlap, 1 represents overlapping and having been updated
         */
        private int updateRefRNARelatedSDSV(IntDList annotationIndexes, int indexOfSDSV,
                                            int minRefIndex, int maxRefIndex, RefGenomicElementManager refGenomicElementManager) {
            // no annotation
            if (annotationIndexes == null || annotationIndexes.isEmpty()) {
                return -1;
            }
            int relatedStartRefIndexInSV = annotationIndexes.get(0);
            // no overlap
            if (relatedStartRefIndexInSV >= maxRefIndex) {
                return 0;
            }
            // update sdsv index in ref element list
            int relatedEndRefIndexInSV = annotationIndexes.get(1);
            int adjustedStart = Math.max(minRefIndex, relatedStartRefIndexInSV) - minRefIndex;
            int adjustedEnd = Math.min(maxRefIndex - 1, relatedEndRefIndexInSV) - minRefIndex;
            refGenomicElementManager.updateRelatedSDSVInRefRNA(
                    adjustedStart, adjustedEnd, fileID, indexOfSDSV
            );
            return 1;
        }

        /**
         * drop SV whose annotation indexes are less than current reference index, minRefIndex
         *
         * @param minRefIndex
         */
        protected void dropTopNoAnnotationSDSVs(int minRefIndex) {
            int size = sdsvCache.size();
            while (size > 0) {
                IntDList annotationIndexes = sdsvCache.get(0).getAnnotationIndexes();
                if (annotationIndexes.get(1) < minRefIndex) {
                    sdsvCache.popFirst();
                    size--;
                } else {
                    return;
                }
            }
        }

        /**
         * 内存优化：更积极地清理 sdsvCache 中不再需要的 SV
         * 不仅清理小于 minRefIndex 的 SV，还清理那些已经处理完且不再需要的 SV
         *
         * @param minRefIndex 当前处理的最小 RNA 索引
         * @param maxProcessedRefIndex 已经处理完的最大 RNA 索引（用于更积极的清理）
         */
        protected void aggressiveDropSDSVs(int minRefIndex, int maxProcessedRefIndex) {
            int size = sdsvCache.size();
            int droppedCount = 0;
            // 清理所有小于 maxProcessedRefIndex 的 SV（这些已经处理完，不再需要）
            while (size > 0) {
                IntDList annotationIndexes = sdsvCache.get(0).getAnnotationIndexes();
                // 如果 SV 的结束索引小于已处理的最大索引，说明已经完全处理完，可以删除
                if (annotationIndexes.get(1) < maxProcessedRefIndex) {
                    sdsvCache.popFirst();
                    size--;
                    droppedCount++;
                } else {
                    // 如果还有未处理的 SV，停止清理
                    break;
                }
            }
            // 性能优化：平衡缓存大小和内存控制
            // 对于大规模样本，限制每个文件的 sdsvCache 最大大小为 5000（从10000降低到5000）
            // 这样可以减少内存占用，同时仍然保持较好的性能
            // 5000个SV × 5万个文件 × 2KB ≈ 500GB（理论最大），但实际会及时清理
            final int MAX_CACHE_SIZE = 5000;
            if (sdsvCache.size() > MAX_CACHE_SIZE) {
                // 保留最新的 MAX_CACHE_SIZE 个 SV，删除最旧的
                int toRemove = sdsvCache.size() - MAX_CACHE_SIZE;
                for (int i = 0; i < toRemove; i++) {
                    sdsvCache.popFirst();
                }
            }
        }

        public SDFReader getReader() {
            return reader;
        }

        @Override
        public int compareTo(SDSVGenomicIndexedAnnotation o) {
            return Integer.compare(fileID, o.fileID);
        }
    }

    /**
     * for all sdf file, the related sdsv is registered into the related sdsv index cache of responding rna elements
     *
     * @param minRefIndex
     * @param maxRefIndex
     * @return a list tasks for all sdf files
     */
    public DList<ITask> buildNet(int minRefIndex, int maxRefIndex) {
        DList<ITask> tasks = DList.init();
        for (SDSVGenomicIndexedAnnotation sdsvGenomicIndexedAnnotation : fileIndexedAnnotation) {
            if (sdsvGenomicIndexedAnnotation.check()) {
                tasks.add(
                        sdsvGenomicIndexedAnnotation.updateSDSVIndexInRelatedRefRNA(minRefIndex, maxRefIndex)
                );
            }
        }
        if (tasks.isEmpty()) {
            return null;
        }
        return tasks;
    }


    public static AnnotatedSDFManager getInstance() {
        return instance;
    }

    public int numOfSamples() {
        return fileIndexedAnnotation.size();
    }

    public SDFReader getReaderByIndex(int index) {
        return fileIndexedAnnotation.get(index).reader;
    }

    public int sizeOfAnnotationFile() {
        return fileIndexedAnnotation.size();
    }

    private synchronized void add(SDSVGenomicIndexedAnnotation item) {
        this.fileIndexedAnnotation.add(item);
    }

    public static synchronized void setLoadedSVTypes(String calcSVTypes) {
        StringSplitter splitter = new StringSplitter(',');
        splitter.init(calcSVTypes);
        loadedSVTypes = new HashSet<>();
        while (splitter.hasNext()) {
            String type = splitter.next().trim();
            SVType svTypeSign = SVType.getByName(type);
            if (svTypeSign != null && !svTypeSign.equals(SVType.UNKNOWN)) {
                loadedSVTypes.add(svTypeSign);
            }
        }
    }

    /**
     * 内存优化：清理所有文件的 sdsvCache 中不再需要的 SV
     * 对于大规模样本（如5万人），每个文件都有自己的 sdsvCache，可能累积大量内存
     * 这个方法会清理所有文件中已经处理完的 SV，释放内存
     *
     * @param minRefIndex 当前处理的最小 RNA 索引（用于兼容性，实际使用 maxProcessedRefIndex）
     * @param maxProcessedRefIndex 已经处理完的最大 RNA 索引（用于更积极的清理）
     *                             所有结束索引小于此值的 SV 都可以安全删除
     */
    public void clearOldSDSVCache(int minRefIndex, int maxProcessedRefIndex) {
        if (fileIndexedAnnotation == null) {
            return;
        }
        // 串行清理所有文件的 sdsvCache
        // 对于大规模样本（5万人=5万个文件），串行清理更安全，避免并发问题
        // 虽然可能稍慢，但可以确保数据一致性
        long totalCleared = 0;
        for (SDSVGenomicIndexedAnnotation annotation : fileIndexedAnnotation) {
            if (annotation != null && annotation.sdsvCache != null) {
                int beforeSize = annotation.sdsvCache.size();
                annotation.aggressiveDropSDSVs(minRefIndex, maxProcessedRefIndex);
                int afterSize = annotation.sdsvCache.size();
                totalCleared += (beforeSize - afterSize);
            }
        }
        // 如果清理了大量 SV，记录日志（可选，避免日志过多）
        // if (totalCleared > 10000) {
        //     LogBackOptions.getRootLogger().debug("Cleared {} SV objects from sdsvCache", totalCleared);
        // }
    }

    /**
     * 内存优化：获取所有文件的 sdsvCache 总大小，用于监控内存使用
     *
     * @return 所有文件的 sdsvCache 中 SV 的总数量
     */
    public long getTotalSDSVCacheSize() {
        if (fileIndexedAnnotation == null) {
            return 0;
        }
        long totalSize = 0;
        for (SDSVGenomicIndexedAnnotation annotation : fileIndexedAnnotation) {
            if (annotation != null && annotation.sdsvCache != null) {
                totalSize += annotation.sdsvCache.size();
            }
        }
        return totalSize;
    }
}
