package edu.sysu.pmglab.kggsv.task.merge.individual.index.bin;

import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.IndexFile;

import java.util.Comparator;
import java.util.Map;
import java.util.PriorityQueue;
import java.util.concurrent.ConcurrentHashMap;

/**
 * @author Wenjie Peng
 * @create 2025-10-30 23:41
 * @description
 */
public class BinManager {
    int numOfMaxLoadedSV;
    DList<IndexFile> indexFileList;
    private static BinManager instance = null;
    private static final Map<String, Integer> chromosomeMaxCoordinateMap = new ConcurrentHashMap<>();

    private BinManager() {

    }

    public static BinManager init(int numOfIndexFile, int numOfMaxLoadedSV) {
        if (instance == null) {
            instance = new BinManager();
            instance.numOfMaxLoadedSV = numOfMaxLoadedSV;
            instance.indexFileList = DList.wrap(new IndexFile[numOfIndexFile]);
        }
        return instance;
    }

    public static BinManager getInstance() {
        return instance;
    }

    public static void setChromosomeMaxCoordinatePos(String chromosome, int coordinate) {
        chromosomeMaxCoordinateMap.put(chromosome, coordinate);
    }

    public synchronized void set(int index, IndexFile indexFile) {
        indexFileList.set(index, indexFile);
    }

    /**
     * 渐进式的进行搜索：然后需要保存搜索的所有CoordinateBin(主要记录其中的coordinateStart, coordinateEnd, trueMinPos, trueMaxEnd, numOfSV)
     *
     * @param chromosome
     * @return
     */
    public Map.Entry<MergeBin, DList<CoordinateBinWithIndex>> nextMergeBin(String chromosome) {
        int size = indexFileList.size();
        // 记录来自不同文件中的CoordinateBin, 这些bin组成了MergeBin
        DList<CoordinateBinWithIndex> mergedBinList = DList.init();
        // 按coordinateEnd降序排列(最小coordinateEnd在堆顶)
        PriorityQueue<CoordinateBinWithIndex> endPosOrderQueue = new PriorityQueue<>(Comparator.comparingInt(CoordinateBinWithIndex::getCoordinateEnd));
        for (int i = 0; i < size; i++) {
            IndexFile indexFile = indexFileList.get(i);
            CoordinateBin coordinateBin = indexFile.popFirstCoordinateBin(chromosome);
            if (coordinateBin != null) {
                endPosOrderQueue.add(new CoordinateBinWithIndex(i, coordinateBin));
            }
        }
        // 如果没有任何bin, 当前所有文件的chromosomeBin中的CoordinateBin都已经遍历结束
        if (endPosOrderQueue.isEmpty()) {
            return null;
        }
        // 选择coordinateEnd最小的bin作为hook (锚点), 并加入mergedList中
        CoordinateBinWithIndex first = endPosOrderQueue.poll();
        MergeBin hook = new MergeBin(first.bin);
        mergedBinList.add(first);
        CoordinateBin coordinateBin = indexFileList.get(first.fileIndex).popFirstCoordinateBin(chromosome);
        if (coordinateBin != null) {
            endPosOrderQueue.add(new CoordinateBinWithIndex(first.fileIndex, coordinateBin));
        }
        // 确定hook后需要依次peek endPosDisorderQueue,如果其堆顶的coordinateEnd与hook相等直接加入
        int equalEndCoordinateCount = mergeEqualIdealEndBins(chromosome, hook, endPosOrderQueue, mergedBinList);
        // 合并所有与hook重叠的bins (start < hook.trueEnd)
        int overlappedCount = mergeOverlappingBins(chromosome, hook, endPosOrderQueue, mergedBinList);
        // 3. 然后判断当前hook的numOfSV是否超过MAX_LOADED_SV_NUM
        // 5. 循环扩展,直到首次超过MAX_LOADED_SV_NUM
        MergeBin pre = null;
        while (hook.numOfSV < numOfMaxLoadedSV) {
            // 尝试扩展到下一个最小coordinateEnd
            pre = hook.copy();
            boolean expanded = expandToNextIdealEnd(
                    chromosome, hook, endPosOrderQueue, mergedBinList
            );

            if (!expanded) {
                break; // 没有更多bins可扩展
            }
            // 每次扩展idealEnd后:
            // 1) 再合并与新idealEnd相等的bins
            equalEndCoordinateCount = mergeEqualIdealEndBins(chromosome, hook, endPosOrderQueue, mergedBinList);
            // 2) 先合并与新trueEnd重叠的bins
            overlappedCount = mergeOverlappingBins(chromosome, hook, endPosOrderQueue, mergedBinList);
            // 检查是否首次超过阈值
            if (hook.numOfSV >= numOfMaxLoadedSV) {
                break;
            }
        }
        DList<CoordinateBinWithIndex> rollBackBins = DList.init();
//        if (pre != null && !pre.equals(hook)) {
//            int rollBackSize = overlappedCount + equalEndCoordinateCount;
//            for (int i = 0; i < rollBackSize; i++) {
//                rollBackBins.add(mergedBinList.popLast());
//            }
//            hook = pre;
//        }

        while (!endPosOrderQueue.isEmpty()) {
            CoordinateBinWithIndex poll = endPosOrderQueue.poll();
            indexFileList.get(poll.fileIndex).insertFirst(chromosome, poll.bin);
        }

        for (int i = 0; i < rollBackBins.size(); i++) {
            CoordinateBinWithIndex var = rollBackBins.get(i);
            indexFileList.get(var.fileIndex).insertFirst(chromosome, var.bin);
        }

        MergeBin finalHook = hook;
        return new Map.Entry<MergeBin, DList<CoordinateBinWithIndex>>() {
            @Override
            public MergeBin getKey() {
                return finalHook;
            }

            @Override
            public DList<CoordinateBinWithIndex> getValue() {
                return mergedBinList;
            }

            @Override
            public DList<CoordinateBinWithIndex> setValue(DList<CoordinateBinWithIndex> value) {
                throw new UnsupportedOperationException();
            }
        };
    }

    /**
     * 回退操作: 移除最后一批与idealCoordinateEnd相同的bins
     */
    private void rollBack(
            String chromosome,
            DList<CoordinateBinWithIndex> mergedBinList,
            MergeBin hook) {

        if (mergedBinList.isEmpty()) {
            return;
        }

        // 找到当前idealEnd对应的bins
        int currentIdealEnd = hook.idealCoordinateEnd;
        DList<CoordinateBinWithIndex> rollbackBins = DList.init();

        // 从后向前查找所有end等于currentIdealEnd的bins
        while (!mergedBinList.isEmpty()) {
            CoordinateBinWithIndex last = mergedBinList.get(mergedBinList.size() - 1);
            if (last.getCoordinateEnd() == currentIdealEnd) {
                last = mergedBinList.popLast();
                rollbackBins.add(last);
                hook.numOfSV -= last.numOfSV();
                continue;
            }
            break;
        }

        // 放回文件
        for (CoordinateBinWithIndex bin : rollbackBins) {
            indexFileList.get(bin.fileIndex).insertFirst(chromosome, bin.bin);
        }

        // 重新计算hook的idealEnd和trueEnd
        if (!mergedBinList.isEmpty()) {
            // 找到最后一个被扩展的idealEnd
            int maxIdealEnd = Integer.MIN_VALUE;
            int maxTrueEnd = Integer.MIN_VALUE;

            for (CoordinateBinWithIndex bin : mergedBinList) {
                maxIdealEnd = Math.max(maxIdealEnd, bin.getCoordinateEnd());
                maxTrueEnd = Math.max(maxTrueEnd, bin.getCoordinateEnd());
            }

            hook.idealCoordinateEnd = maxIdealEnd;
            hook.trueCoordinateEnd = maxTrueEnd;
            // 需要重新检查是否有bins在trueEnd之前开始(处理回退后的重叠)
            // 这里简化处理,假设回退不会影响重叠状态
        }
    }

    /**
     * 合并所有与hook.idealCoordinateEnd相等的bins
     * <p>
     * 关键点: 使用idealCoordinateEnd判断,不使用trueCoordinateEnd
     */
    private int mergeEqualIdealEndBins(
            String chromosome,
            MergeBin hook,
            PriorityQueue<CoordinateBinWithIndex> endPosQueue,
            DList<CoordinateBinWithIndex> mergedBinList) {
        int count = 0;
        CoordinateBinWithIndex peek = endPosQueue.peek();

        while (peek != null && peek.getBin().getCoordinateEnd() == hook.idealCoordinateEnd) {
            CoordinateBinWithIndex poll = endPosQueue.poll();
            // 合并到hook
            hook.coordinateStart = Math.min(hook.coordinateStart, poll.getCoordinateStart());
            hook.trueCoordinateEnd = Math.max(hook.trueCoordinateEnd, poll.getBin().getTrueMaxEnd());
            hook.numOfSV += poll.numOfSV();

            mergedBinList.add(poll);

            // 读取下一个bin
            CoordinateBin nextBin = indexFileList.get(poll.fileIndex)
                    .popFirstCoordinateBin(chromosome);
            if (nextBin != null) {
                endPosQueue.add(new CoordinateBinWithIndex(poll.fileIndex, nextBin));
            }
            peek = endPosQueue.peek();
            count++;
        }
        return count;
    }

    /**
     * 合并所有与hook重叠的bins (start < hook.trueCoordinateEnd)
     * <p>
     * 关键点: 使用trueCoordinateEnd判断重叠,不使用idealCoordinateEnd
     */
    private int mergeOverlappingBins(
            String chromosome,
            MergeBin hook,
            PriorityQueue<CoordinateBinWithIndex> endPosQueue,
            DList<CoordinateBinWithIndex> mergedBinList) {
        int count = 0;
        DList<CoordinateBinWithIndex> tempList = DList.init();
        while (!endPosQueue.isEmpty()) {
            CoordinateBinWithIndex peek = endPosQueue.peek();
            // 关键: 使用trueCoordinateEnd判断重叠
            if (peek.getBin().getCoordinateStart() <= hook.idealCoordinateEnd) {
                count++;
                CoordinateBinWithIndex poll = endPosQueue.poll();
                // 合并到hook
                hook.coordinateStart = Math.min(hook.coordinateStart, poll.getCoordinateStart());
                hook.trueCoordinateEnd = Math.max(hook.trueCoordinateEnd, poll.getBin().getTrueMaxEnd());
                hook.numOfSV += poll.numOfSV();

                mergedBinList.add(poll);
                // 读取下一个fileID bin
                CoordinateBin nextBin = indexFileList.get(poll.fileIndex)
                        .popFirstCoordinateBin(chromosome);
                if (nextBin != null) {
                    endPosQueue.add(new CoordinateBinWithIndex(poll.fileIndex, nextBin));
                }
            } else {
                tempList.add(endPosQueue.poll());
            }
        }

        // 重新入队
        endPosQueue.addAll(tempList);
        return count;
    }

    /**
     * 扩展到下一个最小coordinateEnd
     * <p>
     * 关键点: 更新idealCoordinateEnd,作为下一轮扩展的基准
     */
    private boolean expandToNextIdealEnd(
            String chromosome,
            MergeBin hook,
            PriorityQueue<CoordinateBinWithIndex> endPosQueue,
            DList<CoordinateBinWithIndex> mergedBinList) {

        if (endPosQueue.isEmpty()) {
            return false;
        }

        // 取出下一个coordinateEnd最小的bin
        CoordinateBinWithIndex next = endPosQueue.poll();

        // 关键: 更新idealCoordinateEnd为next的end
        hook.idealCoordinateEnd = next.getCoordinateEnd();

        // 合并到hook
        hook.coordinateStart = Math.min(hook.coordinateStart, next.getCoordinateStart());
        hook.trueCoordinateEnd = Math.max(hook.trueCoordinateEnd, next.getCoordinateEnd());
        hook.numOfSV += next.numOfSV();

        mergedBinList.add(next);

        // 读取下一个bin
        CoordinateBin nextBin = indexFileList.get(next.fileIndex)
                .popFirstCoordinateBin(chromosome);
        if (nextBin != null) {
            endPosQueue.add(new CoordinateBinWithIndex(next.fileIndex, nextBin));
        }

        return true;
    }

    public DList<String> obtainValidChromosome() {
        LinkedSet<String> allChromosomeList = new LinkedSet<>();
        for (int i = 0; i < indexFileList.size(); i++) {
            IndexFile indexFile = indexFileList.get(i);
            if (indexFile != null) {
                allChromosomeList.addAll(indexFile.getChromosomeNames());
            }
        }
        return DList.wrap(allChromosomeList.toArray(new String[0]));
    }

    public static class CoordinateBinWithIndex {
        int fileIndex;
        CoordinateBin bin;

        public CoordinateBinWithIndex(int fileIndex, CoordinateBin bin) {
            this.fileIndex = fileIndex;
            this.bin = bin;
        }

        public int getCoordinateStart() {
            return bin.getCoordinateStart();
        }

        public int numOfSV() {
            return bin.numOfSV;
        }

        public void merge(CoordinateBinWithIndex binWithIndex) {
            bin = bin.merge(binWithIndex.bin);
        }

        public int getCoordinateEnd() {
            return bin.getCoordinateEnd();
        }

        public int getFileIndex() {
            return fileIndex;
        }

        public CoordinateBin getBin() {
            return bin;
        }

        public int getStartPointer() {
            return bin.getPointerStart();
        }

        public int getEndPointer() {
            return bin.getPointerEnd();
        }
    }
}
