package edu.sysu.pmglab.kggsv.task.merge.individual.method.collection;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.bin.BinManager;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.bin.MergeBin;
import gnu.trove.map.hash.TIntObjectHashMap;

import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2025-10-31 13:11
 * @description
 */
public class ChromosomeSVCollection {
    MultiBinSSVCollector svCollector;
    private static final ChromosomeSVCollection instance = new ChromosomeSVCollection();

    private ChromosomeSVCollection() {
        svCollector = new MultiBinSSVCollector();
    }

    public TIntObjectHashMap<BinManager.CoordinateBinWithIndex> getRelatedSDFBin(Map.Entry<MergeBin, DList<BinManager.CoordinateBinWithIndex>> mergeBinEntry) {
        MergeBin mergeBin = mergeBinEntry.getKey();
        DList<BinManager.CoordinateBinWithIndex> mergedCoordinateBins = mergeBinEntry.getValue();
        svCollector.trueEndPosition = mergeBin.getTrueCoordinateEnd();
        svCollector.idealEndPosition = mergeBin.getIdealCoordinateEnd();
        TIntObjectHashMap<BinManager.CoordinateBinWithIndex> fileIndexCoordinateBinMap = new TIntObjectHashMap<>();
        for (int i = 0; i < mergedCoordinateBins.size(); i++) {
            BinManager.CoordinateBinWithIndex coordinateBinWithIndex = mergedCoordinateBins.get(i);
            int fileIndex = coordinateBinWithIndex.getFileIndex();
            BinManager.CoordinateBinWithIndex var = fileIndexCoordinateBinMap.get(fileIndex);
            if (var != null) {
                var.merge(coordinateBinWithIndex);
                fileIndexCoordinateBinMap.put(fileIndex, var);
            } else {
                fileIndexCoordinateBinMap.put(fileIndex, coordinateBinWithIndex);
            }
        }
        return fileIndexCoordinateBinMap;
    }

    public static ChromosomeSVCollection getInstance() {
        return instance;
    }

    public int size() {
        return svCollector.getSimpleStandardDecompositionMap().values().stream().mapToInt(DList::size).sum();
    }

    /**
     * 关键优化：完全清理所有状态，释放内存
     * 清空 SV 数据、锁对象映射，避免内存累积
     */
    public void clear() {
        // 清空所有收集的 SV 数据
        svCollector.getSimpleStandardDecompositionMap().clear();
        // 关键优化：清空锁对象映射，避免内存累积
        // 锁对象虽然小，但在处理大量染色体时会累积
        svCollector.getSimpleLocks().clear();
        // 清空排序状态映射
        svCollector.getNeedsSortByEnd().clear();
    }

    public MultiBinSSVCollector getSVCollector() {
        return svCollector;
    }
}
