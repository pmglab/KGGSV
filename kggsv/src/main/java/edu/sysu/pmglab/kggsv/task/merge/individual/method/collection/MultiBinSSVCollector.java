package edu.sysu.pmglab.kggsv.task.merge.individual.method.collection;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.kggsv.setting.command.merge.sv.MergeMethodParam;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.kggsv.setting.command.merge.sv.FixedThresholdMerge;
import gnu.trove.set.hash.TIntHashSet;

import java.util.Comparator;
import java.util.HashMap;
import java.util.Map;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.atomic.AtomicBoolean;

/**
 * @author Wenjie Peng
 * @create 2025-10-31 12:53
 * @description 高性能同步版本的 MultiBinSSVCollector
 */
public class MultiBinSSVCollector {
    int idealEndPosition;
    int trueEndPosition;

    // 使用 ConcurrentHashMap 提供线程安全的基础
    private final ConcurrentHashMap<SVType, DList<StandardDecompositionSV>> simpleStandardDecompositionMap = new ConcurrentHashMap<>();

    // 为每个 SVType 提供独立的锁对象，减少锁竞争
    private final ConcurrentHashMap<SVType, Object> simpleLocks = new ConcurrentHashMap<>();

    // 关键优化：跟踪每个 SVType 的列表是否需要排序（按 End 坐标）
    // 避免重复排序，大幅提升性能
    private final ConcurrentHashMap<SVType, AtomicBoolean> needsSortByEnd = new ConcurrentHashMap<>();

    private static final Comparator<StandardDecompositionSV> DETERMINISTIC_SV_ORDER = (a, b) -> {
        int c = Integer.compare(a.getCoordinate().getEnd(), b.getCoordinate().getEnd());
        if (c != 0) return c;
        c = Integer.compare(a.getCoordinate().getPos(), b.getCoordinate().getPos());
        if (c != 0) return c;
        c = Integer.compare(a.getLength(), b.getLength());
        if (c != 0) return c;
        c = Integer.compare(a.getFileIndex(), b.getFileIndex());
        if (c != 0) return c;
        // 最后使用坐标染色体索引兜底，避免 compare==0 过多导致的非确定顺序
        return Integer.compare(
                a.getCoordinate().getChromosome().getIndex(),
                b.getCoordinate().getChromosome().getIndex()
        );
    };
    private final ConcurrentHashMap<SVType,TIntHashSet> idsAfterLastLoadedSVInDifferentType = new ConcurrentHashMap<>();

    /**
     * 关键优化：批量接受多个 SV，减少锁竞争
     * 对于5万个文件的场景，批量处理可以大幅减少锁获取次数
     */
    public void acceptBatch(DList<StandardDecompositionSV> batch) {
        if (batch == null || batch.isEmpty()) {
            return;
        }

        // 按 SVType 分组（仅当前线程使用，无需 ConcurrentHashMap）
        Map<SVType, DList<StandardDecompositionSV>> grouped = new HashMap<>();
        for (int i = 0; i < batch.size(); i++) {
            StandardDecompositionSV sv = batch.get(i);
            SVType type = sv.getType();
            grouped.computeIfAbsent(type, k -> DList.init()).add(sv);
        }

        // 对每个类型批量添加
        for (SVType type : grouped.keySet()) {
            DList<StandardDecompositionSV> svsToAdd = grouped.get(type);
            if (svsToAdd == null || svsToAdd.isEmpty()) {
                continue;
            }

            Object lock = simpleLocks.computeIfAbsent(type, k -> new Object());
            synchronized (lock) {
                DList<StandardDecompositionSV> svs = simpleStandardDecompositionMap.computeIfAbsent(type, k -> DList.init());
                // 批量添加，减少锁内操作
                for (int i = 0; i < svsToAdd.size(); i++) {
                    svs.add(svsToAdd.get(i));
                }
                // 标记需要排序
                if (!idsAfterLastLoadedSVInDifferentType.containsKey(type)) {
                    idsAfterLastLoadedSVInDifferentType.put(type, new TIntHashSet());
                }
                needsSortByEnd.computeIfAbsent(type, k -> new AtomicBoolean(true)).set(true);
            }
        }
    }

    public ConcurrentHashMap<SVType, DList<StandardDecompositionSV>> getSimpleStandardDecompositionMap() {
        return simpleStandardDecompositionMap;
    }

    /**
     * 获取锁对象映射（用于清理）
     */
    public ConcurrentHashMap<SVType, Object> getSimpleLocks() {
        return simpleLocks;
    }

    /**
     * 获取排序状态映射（用于清理）
     */
    public ConcurrentHashMap<SVType, AtomicBoolean> getNeedsSortByEnd() {
        return needsSortByEnd;
    }

    public DList<StandardDecompositionSV> getSimpleStandardizedSVWithinBinCoordinate(SVType svType) {
        DList<StandardDecompositionSV> svs = simpleStandardDecompositionMap.get(svType);
        if (svs != null && !svs.isEmpty()) {
            // 对读取操作也需要同步保护
            Object lock = simpleLocks.computeIfAbsent(svType, k -> new Object());
            synchronized (lock) {
                if (svs.isEmpty()) {
                    return null;
                }

                // 关键优化：只在需要时排序，避免重复排序
                AtomicBoolean needsSort = needsSortByEnd.get(svType);
                if (needsSort != null && needsSort.get()) {
                    // 对于大列表，在锁内排序；对于小列表，可以考虑复制后排序
                    // 但为了保持一致性，这里在锁内排序
                    svs.sort(DETERMINISTIC_SV_ORDER);
                    needsSort.set(false);
                }

                // 快速路径：如果第一个元素的 end 已经超过阈值，直接返回 null
                if (!svs.isEmpty()) {
                    StandardDecompositionSV first = svs.get(0);
                    if (first.getCoordinate().getEnd() > idealEndPosition - FixedThresholdMerge.getMergedDistance()) {
                        return null;
                    }
                }
                DList<StandardDecompositionSV> popSVs = DList.init();
                while (!svs.isEmpty()) {
                    StandardDecompositionSV sv = svs.get(0);
                    if (sv.getCoordinate().getEnd() <= idealEndPosition - FixedThresholdMerge.getMergedDistance()) {
                        popSVs.add(svs.popFirst());
                        continue;
                    }
                    break;
                }

                if (popSVs.isEmpty()) {
                    return null;
                }
                TIntHashSet idsAfterLastLoadedSV = idsAfterLastLoadedSVInDifferentType.get(svType);
                boolean enableMergeSameSample = FixedThresholdMerge.enableMergeSameSample();
                //StandardDecompositionSV lastLoadedSV = popSVs.getLast();
                StandardDecompositionSV lastLoadedSV = popSVs.get(popSVs.size() - 1);
                if(!enableMergeSameSample) {
                    idsAfterLastLoadedSV.clear();
                    idsAfterLastLoadedSV.add(lastLoadedSV.getFileIndex());
                }
                int lastEnd = lastLoadedSV.getCoordinate().getEnd();
                while(!svs.isEmpty()) {
                    //StandardDecompositionSV sv = svs.getFirst();
                    StandardDecompositionSV sv = svs.get(0);
//                    if (enableMergeSameSample || !idsAfterLastLoadedSV.contains(sv.getFileIndex())) {
                        if (sv.getCoordinate().getEnd() - lastEnd <= FixedThresholdMerge.getMergedDistance()) {
                            sv = svs.popFirst();
                            popSVs.add(sv);
                            lastEnd = sv.getCoordinate().getEnd();
                            if(!enableMergeSameSample) idsAfterLastLoadedSV.add(sv.getFileIndex());
                            continue;
//                        }
                    }
                    break;
                }
                return popSVs;
            }
        }
        return null;
    }

    public void setIdealEndPosition2Max() {
        idealEndPosition = Integer.MAX_VALUE;
    }
}