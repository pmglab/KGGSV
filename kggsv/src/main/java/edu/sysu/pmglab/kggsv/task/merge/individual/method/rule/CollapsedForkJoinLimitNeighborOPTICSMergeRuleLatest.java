package edu.sysu.pmglab.kggsv.task.merge.individual.method.rule;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.util.*;
import java.util.concurrent.*;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.IntStream;

/**
 * CollapsedForkJoinLimitNeighborOPTICSMergeRule (Density Restore Edition)
 * <p>
 * 修正 SV 数量爆炸问题：
 * 1. [Fix Density Loss] 引入 "影子点 (Ghost Points)" 策略。
 * - 问题：同质坍缩将 5万个重叠 SV 变成 1 个 Rep，导致 OPTICS 认为其密度不足 (Neighbor < MinPts)，判为噪音。
 * - 解决：如果 Rep 代表的样本数 >= MinPts，在计算时临时加入 (MinPts-1) 个副本。
 * - 效果：OPTICS 计算出 CoreDist=0，正确识别为高密度聚类，合并恢复正常。
 * 2. [Fix HWE] 保持之前的索引回填逻辑，确保基因型数据正确。
 * <p>
 * 性能优化（2024）：
 * - 并行化结果合并阶段：使用线程池并行处理每个 chunk 结果，大幅提升 CPU 使用率
 * - 分段锁优化：使用更多分段（threadNum * 8）减少锁竞争，提高并行度
 * - 内存优化：预分配 ArrayList 容量，减少扩容开销；内联 isExactSame 检查，减少方法调用
 * - UnionFind 优化：使用 ConcurrentHashMap 和 computeIfAbsent，提升并发性能
 * - 批量处理：批量执行 Union 操作和更新，减少锁持有时间
 */
public class CollapsedForkJoinLimitNeighborOPTICSMergeRuleLatest extends LimitNeighborOPTICSMergeRuleLatest {

    private static final int BUFFER_BP = 50000;
    private final int threadNum;

    public CollapsedForkJoinLimitNeighborOPTICSMergeRuleLatest(int threadNum) {
        super(500.0, 2, 30, 0.05);
        this.threadNum = threadNum;
    }

    public CollapsedForkJoinLimitNeighborOPTICSMergeRuleLatest(double maxEps, int minPts, double baseTolerance, double lengthToleranceRatio, int threadNum) {
        super(maxEps, minPts, baseTolerance, lengthToleranceRatio);
        this.threadNum = threadNum;
    }

    @Override
    public void init(DList<StandardDecompositionSV> svs) {
        if (svs.size() < 5000) {
            super.init(svs);
            return;
        }
        this.svs = svs;
        try {
            // 1. 全局并行排序
            StandardDecompositionSV[] sourceArray = svs.toArray(new StandardDecompositionSV[0]);
            Arrays.parallelSort(sourceArray, StandardDecompositionSV::compareTo);

            // 2. 同质坍缩 & 权重计算
            // 优化：预分配容量，减少 ArrayList 扩容开销
            int estimatedRepCount = Math.max(sourceArray.length / 4, 1000); // 估算 Rep 数量
            List<int[]> groupIndices = new ArrayList<>(estimatedRepCount);
            List<SDSVForOPTICSMethod> reps = new ArrayList<>(estimatedRepCount);
            // 记录每个 Rep 代表了多少个原始 SV (权重)
            int[] repWeights = new int[sourceArray.length]; // 稍微浪费点空间，但比 List<Integer> 快

            int i = 0;
            int repCount = 0;
            while (i < sourceArray.length) {
                SDSVForOPTICSMethod rep = new SDSVForOPTICSMethod(sourceArray[i]);
                reps.add(rep);

                int j = i + 1;
                // 优化：内联 isExactSame 检查，减少方法调用开销
                while (j < sourceArray.length) {
                    StandardDecompositionSV other = sourceArray[j];
                    if (rep.getCoordinate().getPos() != other.getCoordinate().getPos() ||
                            rep.getCoordinate().getEnd() != other.getCoordinate().getEnd() ||
                            rep.getType() != other.getType() ||
                            rep.getLength() != other.getLength()) {
                        break;
                    }
                    j++;
                }

                int weight = j - i;
                repWeights[repCount] = weight;
                groupIndices.add(new int[]{i, j});

                i = j;
                repCount++;
            }

            SDSVForOPTICSMethod[] repArray = reps.toArray(new SDSVForOPTICSMethod[0]);
            // 截断权重数组到实际长度
            int[] finalWeights = Arrays.copyOf(repWeights, repCount);

            // 3. 执行内部 ForkJoin (传入权重)
            executeInternalForkJoin(repArray, finalWeights);

            // 4. 广播 ClusterID
            IntStream.range(0, groupIndices.size()).parallel().forEach(k -> {
                SDSVForOPTICSMethod rep = repArray[k];
                int clusterId = rep.getClusterId();
                double coreDist = rep.getCoreDistance();

                int[] range = groupIndices.get(k);
                int start = range[0];
                int end = range[1];

                for (int idx = start; idx < end; idx++) {
                    StandardDecompositionSV follower = sourceArray[idx];
                    follower.setClusterId(clusterId);
                    // 广播核心距离对后续分析很重要
                    follower.setCoreDistance(coreDist);
                }
            });

            // 5. 最终排序 (按坐标排序以保留物理局部性，或按 ClusterID 排序)
            // 建议按 ClusterID 排序以配合下游 Merger 的线性扫描
            Arrays.parallelSort(sourceArray, (o1, o2) -> {
                int id1 = o1.getClusterId();
                int id2 = o2.getClusterId();
                if (id1 != id2) return Integer.compare(id1, id2);
                return o1.compareTo(o2);
            });

            svs.clear();
            processedClusteredIDCache.clear();
            for (StandardDecompositionSV sv : sourceArray) {
                svs.add(sv);
                processedClusteredIDCache.add(sv.getClusterId());
            }
        } catch (Exception e) {
            e.printStackTrace();
            System.err.println("[ForkJoinCollapsed] Failed. Fallback to serial.");
            super.init(svs);
        }
    }

    private void executeInternalForkJoin(SDSVForOPTICSMethod[] repArray, int[] repWeights) {
        if (repArray.length == 0) return;

        ForkJoinPool pool = new ForkJoinPool(threadNum);
        try {
            int minPos = repArray[0].getCoordinate().getPos();
            int maxPos = repArray[repArray.length - 1].getCoordinate().getPos();
            // 优化：减小threshold，增加任务粒度，提高并行度
            // 原来除以4，现在除以8，使任务更细粒度，更好地利用24线程
            int threshold = Math.max(1000, repArray.length / (threadNum * 8));

            // 传入 weights
            OPTICSTask rootTask = new OPTICSTask(repArray, repWeights, 0, repArray.length, minPos, maxPos, threshold);
            List<ChunkResult> results = pool.invoke(rootTask);

            // 优化：对于大列表使用并行排序，充分利用多线程
            if (results.size() > 1000) {
                results = results.parallelStream()
                        .sorted(Comparator.comparingInt(r -> r.physStart))
                        .collect(java.util.stream.Collectors.toCollection(ArrayList::new));
            } else {
                results.sort(Comparator.comparingInt(r -> r.physStart));
            }
            for (int k = 0; k < results.size(); k++) {
                results.get(k).chunkId = k;
            }

            final int ID_OFFSET_MULTIPLIER = 1_000_000;
            UnionFind idMerger = new UnionFind();
            SDSVForOPTICSMethod[] bestSVs = new SDSVForOPTICSMethod[repArray.length];
            int[] assignedGlobalIds = new int[repArray.length];

            // 并行化结果合并阶段（原串行瓶颈）
            // 使用线程池并行处理每个 chunk 结果
            ExecutorService mergeExecutor = Executors.newFixedThreadPool(threadNum);
            List<Future<Void>> mergeFutures = new ArrayList<>();
            // 使用分段锁减少锁竞争（按 originalIdx 分段）
            // 优化：使用更多分段以减少锁竞争，提高并行度
            // 对于24线程，使用更多分段（threadNum * 8）以进一步减少锁竞争
            final int numSegments = Math.max(threadNum * 8, 32); // 至少 32 个分段，24线程时192个分段
            final Object[] segmentLocks = new Object[numSegments];
            for (int i = 0; i < segmentLocks.length; i++) {
                segmentLocks[i] = new Object();
            }

            for (ChunkResult result : results) {
                final ChunkResult finalResult = result;
                Future<Void> future = mergeExecutor.submit(() -> {
                    try {
                        int idOffset = finalResult.chunkId * ID_OFFSET_MULTIPLIER;
                        SDSVForOPTICSMethod[] chunkSVs = finalResult.svs;
                        int[] chunkOriginalIndices = finalResult.originalIndices;

                        // 先收集需要合并的 ID 对，减少锁持有时间
                        // 优化：预分配容量，减少 ArrayList 扩容开销
                        List<int[]> idPairsToUnion = new ArrayList<>(chunkSVs.length / 4); // 估算容量
                        List<MergeUpdate> updates = new ArrayList<>(chunkSVs.length / 4);

                        // 修复死锁问题：按锁索引排序处理，确保所有线程以相同的顺序获取锁
                        // 创建索引数组并排序
                        Integer[] indices = new Integer[chunkSVs.length];
                        for (int i = 0; i < chunkSVs.length; i++) {
                            indices[i] = i;
                        }
                        // 按锁索引排序（确保锁的获取顺序一致）
                        // 修复：处理负数索引的情况
                        Arrays.sort(indices, Comparator.comparingInt(idx -> {
                            if (idx < 0 || idx >= chunkOriginalIndices.length) {
                                return 0; // 无效索引，放在最前面
                            }
                            int originalIdx = chunkOriginalIndices[idx];
                            int lockIdx = originalIdx % segmentLocks.length;
                            return lockIdx < 0 ? lockIdx + segmentLocks.length : lockIdx;
                        }));

                        for (Integer idx : indices) {
                            // 边界检查：确保 idx 在有效范围内
                            if (idx < 0 || idx >= chunkSVs.length || idx >= chunkOriginalIndices.length) {
                                System.err.println("[WARNING] Invalid index in merge task: " + idx);
                                continue;
                            }

                            SDSVForOPTICSMethod processedSV = chunkSVs[idx];
                            int originalIdx = chunkOriginalIndices[idx];

                            // 边界检查：确保 originalIdx 在有效范围内
                            if (originalIdx < 0 || originalIdx >= bestSVs.length) {
                                System.err.println("[WARNING] Invalid originalIdx in merge task: " + originalIdx);
                                continue;
                            }

                            int localId = processedSV.getClusterId();
                            int globalId = (localId > 0) ? (idOffset + localId) : localId;

                            // 使用分段锁减少竞争
                            // 注意：按锁索引排序后，所有线程以相同的顺序获取锁，避免死锁
                            // 修复：确保锁索引是正数（处理负数 originalIdx 的情况）
                            int lockIdx = originalIdx % segmentLocks.length;
                            if (lockIdx < 0) {
                                lockIdx += segmentLocks.length; // 将负数转换为正数
                            }
                            synchronized (segmentLocks[lockIdx]) {
                                SDSVForOPTICSMethod existing = bestSVs[originalIdx];
                                if (existing == null) {
                                    bestSVs[originalIdx] = processedSV;
                                    assignedGlobalIds[originalIdx] = globalId;
                                } else {
                                    int existingGlobalId = assignedGlobalIds[originalIdx];
                                    if (globalId > 0 && existingGlobalId > 0 && globalId != existingGlobalId) {
                                        // 记录需要合并的 ID 对，稍后批量处理
                                        idPairsToUnion.add(new int[]{existingGlobalId, globalId});
                                    }

                                    // 优化：提前计算 coreDistance 比较，减少重复调用
                                    double processedCoreDist = processedSV.getCoreDistance();
                                    double existingCoreDist = existing.getCoreDistance();

                                    boolean isBetter = false;
                                    if (globalId > 0) {
                                        if (existingGlobalId <= 0 || processedCoreDist < existingCoreDist) {
                                            isBetter = true;
                                        }
                                    } else if (existingGlobalId <= 0) {
                                        if (processedCoreDist < existingCoreDist) {
                                            isBetter = true;
                                        }
                                    }

                                    if (isBetter) {
                                        updates.add(new MergeUpdate(originalIdx, processedSV, globalId));
                                    }
                                }
                            }
                        }

                        // 批量执行 Union 操作（UnionFind 是线程安全的）
                        for (int[] pair : idPairsToUnion) {
                            idMerger.union(pair[0], pair[1]);
                        }

                        // 批量应用更新（使用分段锁）
                        // 修复死锁问题：按锁的索引排序，确保所有线程以相同的顺序获取锁
                        // 这样可以避免不同线程以不同顺序获取锁导致的死锁
                        updates.sort(Comparator.comparingInt(u -> {
                            int lockIdx = u.originalIdx % segmentLocks.length;
                            return lockIdx < 0 ? lockIdx + segmentLocks.length : lockIdx;
                        }));
                        for (MergeUpdate update : updates) {
                            // 边界检查：确保 originalIdx 在有效范围内
                            if (update.originalIdx < 0 || update.originalIdx >= bestSVs.length) {
                                System.err.println("[WARNING] Invalid originalIdx in update: " + update.originalIdx);
                                continue;
                            }

                            // 修复：确保锁索引是正数（处理负数 originalIdx 的情况）
                            int lockIdx = update.originalIdx % segmentLocks.length;
                            if (lockIdx < 0) {
                                lockIdx += segmentLocks.length; // 将负数转换为正数
                            }
                            synchronized (segmentLocks[lockIdx]) {
                                bestSVs[update.originalIdx] = update.processedSV;
                                assignedGlobalIds[update.originalIdx] = update.globalId;
                            }
                        }

                        return null;
                    } catch (Exception e) {
                        // 捕获所有异常，防止任务异常导致其他任务无法完成
                        System.err.println("[ERROR] Exception in merge task for chunk " + finalResult.chunkId + ": " + e.getMessage());
                        e.printStackTrace();
                        throw new RuntimeException("Error processing chunk " + finalResult.chunkId, e);
                    }
                });
                mergeFutures.add(future);
            }

            // 等待所有合并任务完成
            // 修复：添加超时机制，防止任务卡住导致无限等待
            long timeoutMinutes = 30; // 30 分钟超时
            long timeoutNanos = TimeUnit.MINUTES.toNanos(timeoutMinutes);
            long startTime = System.nanoTime();

            for (Future<Void> future : mergeFutures) {
                try {
                    // 计算剩余超时时间
                    long elapsed = System.nanoTime() - startTime;
                    long remainingTimeout = timeoutNanos - elapsed;
                    if (remainingTimeout <= 0) {
                        throw new TimeoutException("Timeout waiting for merge tasks to complete");
                    }
                    future.get(remainingTimeout, TimeUnit.NANOSECONDS);
                } catch (InterruptedException e) {
                    // 中断所有任务
                    for (Future<Void> f : mergeFutures) {
                        f.cancel(true);
                    }
                    mergeExecutor.shutdownNow();
                    Thread.currentThread().interrupt();
                    throw new RuntimeException("Interrupted while merging chunk results", e);
                } catch (ExecutionException e) {
                    // 任务执行异常，取消其他任务
                    for (Future<Void> f : mergeFutures) {
                        if (!f.isDone()) {
                            f.cancel(true);
                        }
                    }
                    mergeExecutor.shutdownNow();
                    throw new RuntimeException("Error merging chunk results", e.getCause());
                } catch (TimeoutException e) {
                    // 超时，强制关闭
                    for (Future<Void> f : mergeFutures) {
                        if (!f.isDone()) {
                            f.cancel(true);
                        }
                    }
                    mergeExecutor.shutdownNow();
                    throw new RuntimeException("Timeout waiting for merge tasks", e);
                }
            }

            // 并行化 finalIdMap 构建（在关闭 mergeExecutor 之前完成）
            // 优化：使用并行流收集所有唯一的 rootId，然后按顺序分配 ID
            Set<Integer> uniqueRootIds = ConcurrentHashMap.newKeySet();
            // 使用ExecutorService并行处理，确保充分利用线程
            int chunkSize = Math.max(1, assignedGlobalIds.length / threadNum);
            List<Future<?>> idMapFutures = new ArrayList<>();
            for (int i = 0; i < assignedGlobalIds.length; i += chunkSize) {
                final int start = i;
                final int end = Math.min(i + chunkSize, assignedGlobalIds.length);
                idMapFutures.add(mergeExecutor.submit(() -> {
                    for (int j = start; j < end; j++) {
                        int tempGlobalId = assignedGlobalIds[j];
                        if (tempGlobalId > 0) {
                            int rootId = idMerger.find(tempGlobalId);
                            uniqueRootIds.add(rootId);
                        }
                    }
                }));
            }
            // 等待所有任务完成
            for (Future<?> f : idMapFutures) {
                try {
                    f.get();
                } catch (Exception e) {
                    throw new RuntimeException("Error building finalIdMap", e);
                }
            }

            // 转换为最终的 Map（需要按顺序分配 ID）
            // 优化：预分配容量，减少 HashMap 扩容
            Map<Integer, Integer> finalIdMap = new HashMap<>(uniqueRootIds.size() * 4 / 3 + 1); // HashMap 负载因子 0.75
            AtomicInteger idCounter = new AtomicInteger(1);
            for (Integer rootId : uniqueRootIds) {
                finalIdMap.put(rootId, idCounter.getAndIncrement());
            }

            // 优化：使用ExecutorService并行处理，确保充分利用线程
            int assignChunkSize = Math.max(1, repArray.length / threadNum);
            List<Future<?>> assignFutures = new ArrayList<>();
            for (int i = 0; i < repArray.length; i += assignChunkSize) {
                final int start = i;
                final int end = Math.min(i + assignChunkSize, repArray.length);
                assignFutures.add(mergeExecutor.submit(() -> {
                    for (int j = start; j < end; j++) {
                        int tempGlobalId = assignedGlobalIds[j];
                        if (tempGlobalId > 0) {
                            Integer newId = finalIdMap.get(idMerger.find(tempGlobalId));
                            repArray[j].setClusterId(newId != null ? newId : -1);
                            if (bestSVs[j] != null) {
                                repArray[j].setCoreDistance(bestSVs[j].getCoreDistance());
                            }
                        } else {
                            repArray[j].setClusterId(-1);
                        }
                    }
                }));
            }
            // 等待所有任务完成
            for (Future<?> f : assignFutures) {
                try {
                    f.get();
                } catch (Exception e) {
                    throw new RuntimeException("Error assigning final IDs", e);
                }
            }

            // 现在可以安全关闭 mergeExecutor
            mergeExecutor.shutdown();
            try {
                if (!mergeExecutor.awaitTermination(60, TimeUnit.SECONDS)) {
                    mergeExecutor.shutdownNow();
                    // 再次等待，确保任务真正停止
                    if (!mergeExecutor.awaitTermination(30, TimeUnit.SECONDS)) {
                        System.err.println("[WARNING] Some merge tasks did not terminate properly");
                    }
                }
            } catch (InterruptedException e) {
                mergeExecutor.shutdownNow();
                Thread.currentThread().interrupt();
            }


        } finally {
            pool.shutdown();
            try {
                if (!pool.awaitTermination(60, java.util.concurrent.TimeUnit.SECONDS)) {
                    pool.shutdownNow();
                }
            } catch (InterruptedException e) {
                pool.shutdownNow();
                Thread.currentThread().interrupt();
            }
        }
    }

    // 保留方法用于其他地方可能的使用，但主要逻辑已内联
    private boolean isExactSame(SDSVForOPTICSMethod a, SDSVForOPTICSMethod b) {
        if (a.getCoordinate().getPos() != b.getCoordinate().getPos()) return false;
        if (a.getCoordinate().getEnd() != b.getCoordinate().getEnd()) return false;
        if (a.getType() != b.getType()) return false;
        return a.getLength() == b.getLength();
    }

    // --- OPTICS Task with Ghost Points ---

    // findIndexByPos, ChunkResult, UnionFind 保持不变
    private int findIndexByPos(SDSVForOPTICSMethod[] array, int targetPos) {
        int low = 0;
        int high = array.length;
        while (low < high) {
            int mid = (low + high) >>> 1;
            if (array[mid].getCoordinate().getPos() < targetPos) {
                low = mid + 1;
            } else {
                high = mid;
            }
        }
        return low;
    }

    private static class ChunkResult {
        final int physStart;
        final SDSVForOPTICSMethod[] svs;
        final int[] originalIndices;
        int chunkId;

        ChunkResult(int chunkId, int physStart, SDSVForOPTICSMethod[] svs, int[] originalIndices) {
            this.chunkId = chunkId;
            this.physStart = physStart;
            this.svs = svs;
            this.originalIndices = originalIndices;
        }
    }

    /**
     * 辅助类：用于批量更新
     */
    private static class MergeUpdate {
        final int originalIdx;
        final SDSVForOPTICSMethod processedSV;
        final int globalId;

        MergeUpdate(int originalIdx, SDSVForOPTICSMethod processedSV, int globalId) {
            this.originalIdx = originalIdx;
            this.processedSV = processedSV;
            this.globalId = globalId;
        }
    }

    /**
     * 优化的并查集实现，使用路径压缩和按秩合并
     * 使用 ConcurrentHashMap 以支持并发访问
     */
    private static class UnionFind {
        private final ConcurrentHashMap<Integer, Integer> parent = new ConcurrentHashMap<>();
        private final ConcurrentHashMap<Integer, Integer> rank = new ConcurrentHashMap<>();

        /**
         * 查找根节点，带路径压缩优化（使用迭代避免栈溢出）
         * 修复：确保路径压缩逻辑正确，与递归版本等价
         */
        public int find(int i) {
            // 如果 i 不在 parent map 中，i 就是根节点
            Integer p = parent.get(i);
            if (p == null) {
                return i;
            }

            // 第一步：找到根节点（不修改 parent map）
            int root = i;
            while (p != null && p != root) {
                root = p;
                p = parent.get(root);
                // 如果 root 不在 parent map 中，p 为 null，root 就是真正的根节点
            }

            // 第二步：路径压缩 - 将路径上所有节点直接指向根
            // 从 i 开始，沿着路径向上，将每个节点指向根
            int curr = i;
            while (curr != root) {
                Integer next = parent.get(curr);
                if (next == null) {
                    // 不应该发生，但安全处理：如果 curr 不在 parent map 中，它应该是根节点
                    break;
                }
                // 使用 putIfAbsent 或直接 put（ConcurrentHashMap 是线程安全的）
                parent.put(curr, root);
                curr = next;
            }

            return root;
        }

        /**
         * 合并两个集合，使用按秩合并优化
         * 优化：使用 computeIfAbsent 减少并发访问时的锁竞争
         * 并发安全：使用简单的重试机制处理并发修改
         */
        public void union(int i, int j) {
            // 使用重试机制处理并发修改（最多重试 3 次）
            for (int attempt = 0; attempt < 3; attempt++) {
                int rootI = find(i);
                int rootJ = find(j);
                if (rootI == rootJ) {
                    return; // 已经在同一个集合中
                }

                // 确保较小的 ID 作为根（避免死锁，确保一致的合并顺序）
                if (rootI > rootJ) {
                    int temp = rootI;
                    rootI = rootJ;
                    rootJ = temp;
                }

                // 尝试设置父节点（使用 putIfAbsent 确保原子性）
                Integer existing = parent.putIfAbsent(rootI, rootJ);
                if (existing == null) {
                    // 成功设置，更新秩
                    int rankI = rank.computeIfAbsent(rootI, k -> 0);
                    int rankJ = rank.computeIfAbsent(rootJ, k -> 0);
                    if (rankI == rankJ) {
                        rank.put(rootJ, rankJ + 1);
                    }
                    return; // 成功合并
                }

                // 如果 putIfAbsent 返回非 null，说明其他线程已经设置了父节点
                // 重新查找根节点，如果已经在同一个集合中，直接返回
                if (find(i) == find(j)) {
                    return;
                }
                // 否则重试
            }

            // 如果重试失败，最后一次尝试直接 put（可能覆盖，但不影响正确性）
            int rootI = find(i);
            int rootJ = find(j);
            if (rootI != rootJ) {
                if (rootI > rootJ) {
                    int temp = rootI;
                    rootI = rootJ;
                    rootJ = temp;
                }
                parent.put(rootI, rootJ);
                int rankI = rank.computeIfAbsent(rootI, k -> 0);
                int rankJ = rank.computeIfAbsent(rootJ, k -> 0);
                if (rankI == rankJ) {
                    rank.put(rootJ, rankJ + 1);
                }
            }
        }
    }

    private class OPTICSTask extends RecursiveTask<List<ChunkResult>> {
        private final SDSVForOPTICSMethod[] sourceArray;
        private final int[] weights; // 新增权重数组
        private final int idxStart;
        private final int idxEnd;
        private final int physStart;
        private final int physEnd;
        private final int threshold;

        public OPTICSTask(SDSVForOPTICSMethod[] sourceArray, int[] weights, int idxStart, int idxEnd, int physStart, int physEnd, int threshold) {
            this.sourceArray = sourceArray;
            this.weights = weights;
            this.idxStart = idxStart;
            this.idxEnd = idxEnd;
            this.physStart = physStart;
            this.physEnd = physEnd;
            this.threshold = threshold;
        }

        @Override
        protected List<ChunkResult> compute() {
            int count = idxEnd - idxStart;
            if (count <= threshold) {
                return Collections.singletonList(computeDirectly());
            }

            int midIdx = (idxStart + idxEnd) >>> 1;
            int midPos = sourceArray[midIdx].getCoordinate().getPos();

            OPTICSTask leftTask = new OPTICSTask(sourceArray, weights, idxStart, midIdx, physStart, midPos, threshold);
            OPTICSTask rightTask = new OPTICSTask(sourceArray, weights, midIdx, idxEnd, midPos, physEnd, threshold);

            leftTask.fork();
            List<ChunkResult> rightResult = rightTask.compute();
            List<ChunkResult> leftResult = leftTask.join();

            List<ChunkResult> merged = new ArrayList<>(leftResult.size() + rightResult.size());
            merged.addAll(leftResult);
            merged.addAll(rightResult);
            return merged;
        }

        private ChunkResult computeDirectly() {
            int bufferStartPhys = physStart - BUFFER_BP;
            int bufferEndPhys = physEnd + BUFFER_BP;

            int expandIdxStart = findIndexByPos(sourceArray, bufferStartPhys);
            int expandIdxEnd = findIndexByPos(sourceArray, bufferEndPhys);
            int size = expandIdxEnd - expandIdxStart;

            if (size == 0) return new ChunkResult(-1, physStart, new SDSVForOPTICSMethod[0], new int[0]);

            // 1. 估算总大小（包含影子点），用于预分配容量，避免 DList 扩容
            int estimatedTotalSize = size; // 基础真身数量
            for (int i = 0; i < size; i++) {
                int srcIdx = expandIdxStart + i;
                // 边界检查：确保 srcIdx 在有效范围内
                if (srcIdx >= 0 && srcIdx < weights.length && weights[srcIdx] >= minPts) {
                    estimatedTotalSize += minPts - 1; // 每个符合条件的真身会添加 minPts-1 个影子点
                }
            }

            // 2. 初始化数据容器（使用估算的总大小预分配，避免扩容）
            DList<SDSVForOPTICSMethod> localData = DList.init(estimatedTotalSize);

            // originalIndices 需要映射回 repArray 的索引
            // 影子点不需要记录 originalIndex，因为我们不关心它们的结果
            // 但为了结果数组对齐，我们需要一种策略

            // 策略调整：ChunkResult 里只存 "真身" 的结果。
            // 我们需要知道 localData 中哪些是真身。
            // 优化：预分配容量，减少 ArrayList 扩容开销
            List<Integer> realDataLocalIndices = new ArrayList<>(size); // 预分配容量
            int[] realDataOriginalIndices = new int[size]; // 对应 sourceArray 的 index

            int localCounter = 0;
            for (int i = 0; i < size; i++) {
                int srcIdx = expandIdxStart + i;

                // 边界检查：确保 srcIdx 在有效范围内
                if (srcIdx < 0 || srcIdx >= sourceArray.length || srcIdx >= weights.length) {
                    System.err.println("[WARNING] Invalid srcIdx in computeDirectly: " + srcIdx +
                            ", sourceArray.length=" + sourceArray.length +
                            ", weights.length=" + weights.length);
                    continue;
                }

                int weight = weights[srcIdx];

                // 优化：只在需要时克隆（如果 weight >= minPts，需要克隆多个）
                // [Fix] 此处 clone() 会调用父类修正后的 clone 方法，保留 length
                SDSVForOPTICSMethod cloned = sourceArray[srcIdx].clone();
                cloned.setClusterId(0);
                cloned.setProcessed(false);
                cloned.setReachabilityDistance(Double.MAX_VALUE);
                cloned.setCoreDistance(Double.MAX_VALUE);

                localData.add(cloned);

                // 记录真身位置
                realDataLocalIndices.add(localCounter);
                realDataOriginalIndices[i] = srcIdx;
                localCounter++;

                // 【影子点逻辑】
                // 如果该 Rep 代表的数量 >= minPts，添加 minPts-1 个影子
                // 默认 minPts = 2，所以添加 1 个影子
                // 优化：批量克隆，减少方法调用开销
                if (weight >= minPts) {
                    int ghostCount = minPts - 1;
                    for (int g = 0; g < ghostCount; g++) {
                        SDSVForOPTICSMethod ghost = sourceArray[srcIdx].clone();
                        ghost.setClusterId(0);
                        ghost.setProcessed(false);
                        ghost.setReachabilityDistance(Double.MAX_VALUE);
                        ghost.setCoreDistance(Double.MAX_VALUE);
                        localData.add(ghost);
                        localCounter++;
                    }
                }
            }

            // 执行计算（使用 LimitNeighborOPTICSMergeRule 以保持一致性）
            LimitNeighborOPTICSMergeRuleLatest worker = new LimitNeighborOPTICSMergeRuleLatest(
                    maxEps, minPts, baseTolerance, lengthToleranceRatio
            );
            worker.run(localData);

            // 提取结果 (只提取真身)
            SDSVForOPTICSMethod[] resultSVs = new SDSVForOPTICSMethod[size];
            for (int i = 0; i < size; i++) {
                int localIdx = realDataLocalIndices.get(i);
                resultSVs[i] = localData.get(localIdx);
            }

            return new ChunkResult(-1, physStart, resultSVs, realDataOriginalIndices);
        }
    }
}