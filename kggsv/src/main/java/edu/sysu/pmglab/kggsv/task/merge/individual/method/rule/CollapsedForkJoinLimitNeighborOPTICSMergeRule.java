package edu.sysu.pmglab.kggsv.task.merge.individual.method.rule;

import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.kggsv.setting.command.merge.sv.PicoMerge;

import java.util.*;
import java.util.concurrent.*;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.locks.ReentrantLock;
import java.util.stream.IntStream;

/**
 * CollapsedForkJoinLimitNeighborOPTICSMergeRule (Density Restore Edition)
 * * 修正 SV 数量爆炸问题：
 * * 1. [Fix Density Loss] 引入 "影子点 (Ghost Points)" 策略。
 * * - 问题：同质坍缩将 5万个重叠 SV 变成 1 个 Rep，导致 OPTICS 认为其密度不足 (Neighbor < MinPts)，判为噪音。
 * * - 解决：如果 Rep 代表的样本数 >= MinPts，在计算时临时加入 (MinPts-1) 个副本。
 * * - 效果：OPTICS 计算出 CoreDist=0，正确识别为高密度聚类，合并恢复正常。
 * <p>
 * Update 2026-01-27:
 * 1. [Fix Zombie Threads] Replaced synchronized with ReentrantLock to allow timeout interruption.
 * 2. [Fuzzy Collapsing] Added 'maxDiff' support. SVs within maxDiff bp are pre-collapsed into a single representative.
 * This significantly reduces the dataset size for OPTICS while preserving density via Ghost Points.
 * <p>
 * Performance (2026):
 * - Dedicated {@link ForkJoinPool} for OPTICS only; shutdown before post-processing.
 * - Large-array final sort uses {@link Arrays#parallelSort} after pool shutdown (no thread oversubscription).
 * - {@code forkJoinLeafThreshold} (PicoMerge CLI): leaf rep-count before split; 0 = auto.
 *   Smaller → finer chunks, closer to legacy accuracy; larger → faster, slight risk in ultra-dense bins.
 * - {@code forceSameStartEndMerge} (PicoMerge CLI): when true, INS with identical start/end merge regardless of length.
 */


public class CollapsedForkJoinLimitNeighborOPTICSMergeRule extends LimitNeighborOPTICSMergeRule {

    /** 超过此规模用 JDK parallelSort；仅在 OPTICS 池关闭后调用，避免与 ForkJoinPool 叠线程 */
    private static final int PARALLEL_SORT_THRESHOLD = 500_000;
    /** 物理 span 上 rep/bp 达到此值才走致密 expand 路径 */
    private static final double DENSE_REPS_PER_BP = 1.0;
    /** leaf 核心 rep 数之外，expand 窗口额外允许的上下文 rep 数 */
    private static final int OPTICS_EXPAND_CONTEXT_REPS = 3000;
    /** 单叶 OPTICS 本地点数（含 ghost）硬上限，防止异常数据 OOM */
    private static final int OPTICS_LOCAL_POINT_SAFETY_CAP = 12_000;

    private final int threadNum;
    private final int collapseDist;
    private final int bufferBp;
    /** &gt;0 固定 leaf 阈值；0 自动 */
    private final int forkJoinLeafThreshold;
    private final int forkJoinLeafThresholdMin;
    private final int forkJoinLeafAutoDivisor;
    private final int forkJoinLeafThresholdMax;
    private final int forkJoinMinLeavesPerThread;
    /** INS：start+end 相同时忽略 length 差异而合并 */
    private boolean forceSameStartEndMerge = false;
    private final ThreadLocal<LimitNeighborOPTICSMergeRule> opticsWorkerLocal = ThreadLocal.withInitial(() ->
            new LimitNeighborOPTICSMergeRule(maxEps, minPts, baseTolerance, lengthToleranceRatio, maxNeighbors, enableMergeSameSample, forceSameStartEndMerge));
    private static final Comparator<StandardDecompositionSV> DETERMINISTIC_SV_ORDER = (a, b) -> {
        int c = Integer.compare(a.getCoordinate().getPos(), b.getCoordinate().getPos());
        if (c != 0) return c;
        c = Integer.compare(a.getCoordinate().getEnd(), b.getCoordinate().getEnd());
        if (c != 0) return c;
        c = Integer.compare(a.getLength(), b.getLength());
        if (c != 0) return c;
        c = Integer.compare(a.getFileIndex(), b.getFileIndex());
        if (c != 0) return c;
        return Integer.compare(
                a.getCoordinate().getChromosome().getIndex(),
                b.getCoordinate().getChromosome().getIndex()
        );
    };
    private static final Comparator<StandardDecompositionSV> CLUSTER_THEN_SV_ORDER = (o1, o2) -> {
        int id1 = o1.getClusterId();
        int id2 = o2.getClusterId();
        if (id1 != id2) return Integer.compare(id1, id2);
        return o1.compareTo(o2);
    };

    public CollapsedForkJoinLimitNeighborOPTICSMergeRule(int threadNum) {
        this(PicoMerge.getRadius(), PicoMerge.getMinNeighbor(), PicoMerge.getBaseTolerance(), PicoMerge.getLengthToleranceRatio(), PicoMerge.getDensityCap(), PicoMerge.getCollapsedDist(), PicoMerge.isEnableMergeSameSample(), PicoMerge.isForceSameStartEndMerge(), threadNum);
    }

    public CollapsedForkJoinLimitNeighborOPTICSMergeRule(double maxEps, int minPts, double baseTolerance, double lengthToleranceRatio, int maxNeighbors, int collapseDist, boolean enableMergeSameSample, int threadNum) {
        this(maxEps, minPts, baseTolerance, lengthToleranceRatio, maxNeighbors, collapseDist, enableMergeSameSample, false, threadNum);
    }

    public CollapsedForkJoinLimitNeighborOPTICSMergeRule(double maxEps, int minPts, double baseTolerance, double lengthToleranceRatio, int maxNeighbors, int collapseDist, boolean enableMergeSameSample, boolean forceSameStartEndMerge, int threadNum) {
        super(maxEps, minPts, baseTolerance, lengthToleranceRatio, maxNeighbors, enableMergeSameSample);
        this.threadNum = threadNum;
        this.collapseDist = collapseDist;
        this.forceSameStartEndMerge = forceSameStartEndMerge;
        // 提供充足的 Buffer 防止边界切割引发的聚类断裂
        this.bufferBp = Math.max(10000, (int) (this.maxEps * 5.0));
        this.forkJoinLeafThreshold = PicoMerge.getForkJoinLeafThreshold();
        this.forkJoinLeafThresholdMin = PicoMerge.getForkJoinLeafThresholdMin();
        this.forkJoinLeafAutoDivisor = PicoMerge.getForkJoinLeafAutoDivisor();
        this.forkJoinLeafThresholdMax = PicoMerge.getForkJoinLeafThresholdMax();
        this.forkJoinMinLeavesPerThread = PicoMerge.getForkJoinMinLeavesPerThread();
    }

    /**
     * ForkJoin 叶子 rep 索引跨度阈值：区间长度 &lt;= threshold 时不再拆分。
     * 必须设上限，否则 rep 总数极大时 threshold 可达数十万，整染色体仅数 leaf → 单核 OPTICS 数小时。
     */
    private int resolveLeafThreshold(int repCount) {
        int minLeaves = Math.max(threadNum * forkJoinMinLeavesPerThread, 8);
        int capFromMinLeaves = Math.max(512, (repCount + minLeaves - 1) / minLeaves);

        int resolved;
        if (forkJoinLeafThreshold > 0) {
            resolved = forkJoinLeafThreshold;
        } else {
            int divisor = Math.max(forkJoinLeafAutoDivisor, 1);
            resolved = Math.max(forkJoinLeafThresholdMin, repCount / Math.max(threadNum * divisor, 1));
        }
        return Math.max(512, Math.min(resolved, Math.min(forkJoinLeafThresholdMax, capFromMinLeaves)));
    }

    private static boolean isDenseByRepsPerBp(int coreCount, int coreSpanBp) {
        if (coreCount < 256) {
            return false;
        }
        return (double) coreCount / Math.max(coreSpanBp, 1) >= DENSE_REPS_PER_BP;
    }

    private void sortSvArray(StandardDecompositionSV[] array, Comparator<StandardDecompositionSV> comparator) {
        if (array.length <= 1) {
            return;
        }
        if (array.length >= PARALLEL_SORT_THRESHOLD) {
            Arrays.parallelSort(array, comparator);
        } else {
            Arrays.sort(array, comparator);
        }
    }

    private void broadcastClusterIds(StandardDecompositionSV[] repArray, List<int[]> groupIndices,
                                     StandardDecompositionSV[] sourceArray) {
        int groups = groupIndices.size();
        if (groups <= 4096 || threadNum <= 1) {
            for (int k = 0; k < groups; k++) {
                applyGroupCluster(repArray, groupIndices, sourceArray, k);
            }
            return;
        }
        IntStream.range(0, groups).parallel().forEach(k ->
                applyGroupCluster(repArray, groupIndices, sourceArray, k));
    }

    private static void replaceSvsFromArray(DList<StandardDecompositionSV> svs, StandardDecompositionSV[] sourceArray) {
        svs.clear();
        final int batch = 500_000;
        if (sourceArray.length <= batch) {
            svs.addAll(Arrays.asList(sourceArray));
            return;
        }
        List<StandardDecompositionSV> view = Arrays.asList(sourceArray);
        for (int i = 0; i < sourceArray.length; i += batch) {
            int end = Math.min(i + batch, sourceArray.length);
            svs.addAll(view.subList(i, end));
        }
    }

    private static void shutdownForkJoinPool(ForkJoinPool pool) {
        pool.shutdown();
        try {
            if (!pool.awaitTermination(60, TimeUnit.SECONDS)) {
                pool.shutdownNow();
            }
        } catch (InterruptedException ie) {
            pool.shutdownNow();
            Thread.currentThread().interrupt();
        }
    }

    private static void applyGroupCluster(StandardDecompositionSV[] repArray, List<int[]> groupIndices,
                                          StandardDecompositionSV[] sourceArray, int k) {
        StandardDecompositionSV rep = repArray[k];
        int clusterId = rep.getClusterId();
        double coreDist = rep.getCoreDistance();
        int[] range = groupIndices.get(k);
        for (int idx = range[0]; idx < range[1]; idx++) {
            StandardDecompositionSV follower = sourceArray[idx];
            follower.setClusterId(clusterId);
            follower.setCoreDistance(coreDist);
        }
    }

    @Override
    public void init(DList<StandardDecompositionSV> svs) {
        if (svs.size() <= 5000) {
            super.init(svs);
            return;
        }
        this.svs = svs;
        StandardDecompositionSV[] sourceArray = svs.toArray(new StandardDecompositionSV[0]);
        ForkJoinPool pool = new ForkJoinPool(threadNum);
        ForkJoinPool opticsPool = pool;
        try {
            sortSvArray(sourceArray, DETERMINISTIC_SV_ORDER);

            int estimatedRepCount = Math.max(sourceArray.length / 4, 1000);
            List<int[]> groupIndices = new ArrayList<>(estimatedRepCount);
            List<StandardDecompositionSV> reps = new ArrayList<>(estimatedRepCount);
            int[] repWeights = new int[sourceArray.length];

            int i = 0;
            int repCount = 0;
            while (i < sourceArray.length) {
                StandardDecompositionSV rep = sourceArray[i];
                reps.add(rep);
                int j = i + 1;
                while (j < sourceArray.length) {
                    StandardDecompositionSV other = sourceArray[j];
                    if (rep.getType() != other.getType()) break;
                    if (!rep.getCoordinate().getChromosome().equals(other.getCoordinate().getChromosome())) break;

                    int posDiff = other.getCoordinate().getPos() - rep.getCoordinate().getPos();
                    if (posDiff > collapseDist) break;

                    int endDiff = Math.abs(rep.getCoordinate().getEnd() - other.getCoordinate().getEnd());
                    if (endDiff > collapseDist) break;

                    if (!forceSameStartEndMerge || rep.getType() != SVType.INS) {
                        if (Math.abs(rep.getLength() - other.getLength()) > collapseDist) {
                            break;
                        }
                    }
                    j++;
                }

                int weight = j - i;
                repWeights[repCount] = weight;
                groupIndices.add(new int[]{i, j});

                i = j;
                repCount++;
            }

            StandardDecompositionSV[] repArray = reps.toArray(new StandardDecompositionSV[0]);
            int[] finalWeights = Arrays.copyOf(repWeights, repCount);

            int leafThreshold = resolveLeafThreshold(repCount);
//            LogBackOptions.getRootLogger().info(String.format(
//                    "[OPTICS-FJ] svs=%d reps=%d threads=%d leafThreshold=%d (estLeaves~%d) presort=%dms collapse=%dms",
//                    sourceArray.length,
//                    repCount,
//                    threadNum,
//                    leafThreshold,
//                    Math.max(1, (repCount + leafThreshold - 1) / leafThreshold),
//                    (tSort1 - t0) / 1_000_000L,
//                    (tCollapse - tSort1) / 1_000_000L));

            executeInternalForkJoin(opticsPool, repArray, finalWeights, leafThreshold);

            shutdownForkJoinPool(opticsPool);
            opticsPool = null;

            broadcastClusterIds(repArray, groupIndices, sourceArray);
            sortSvArray(sourceArray, CLUSTER_THEN_SV_ORDER);
            replaceSvsFromArray(svs, sourceArray);
//            LogBackOptions.getRootLogger().info(String.format(
//                    "[OPTICS-FJ] post broadcast=%dms finalSort=%dms replace=%dms svs=%d",
//                    (tBroadcast - tPost0) / 1_000_000L,
//                    (tFinalSort - tBroadcast) / 1_000_000L,
//                    (tReplace - tFinalSort) / 1_000_000L,
//                    sourceArray.length));

        } catch (Exception e) {
            LogBackOptions.getRootLogger().error("[ForkJoinCollapsed] Failed/Timed out. Fallback to serial processing.", e);
            super.init(svs);
        } finally {
            if (opticsPool != null) {
                shutdownForkJoinPool(opticsPool);
            }
        }
    }

    @SuppressWarnings("resource")
    private void executeInternalForkJoin(ForkJoinPool pool, StandardDecompositionSV[] repArray, int[] repWeights,
                                         int leafThreshold) {
        if (repArray.length == 0) return;

        ExecutorService mergeExecutor = Executors.newFixedThreadPool(threadNum);
        try {
            int minPos = repArray[0].getCoordinate().getPos();
            int maxPos = repArray[repArray.length - 1].getCoordinate().getPos();

            OPTICSTask rootTask = new OPTICSTask(repArray, repWeights, 0, repArray.length, minPos, maxPos, leafThreshold);
            List<ChunkResult> results = pool.invoke(rootTask);

            results.sort(Comparator.comparingInt(r -> r.physStart));
            for (int k = 0; k < results.size(); k++) results.get(k).chunkId = k;

//            LogBackOptions.getRootLogger().info(String.format(
//                    "[OPTICS-FJ] optics leaves=%d mergeChunks=%d optics=%dms",
//                    results.size(),
//                    results.size(),
//                    (tOpticsEnd - tOpticsStart) / 1_000_000L));

            final int ID_OFFSET_MULTIPLIER = 1_000_000;

            // 【统计学 6-Sigma 防御塔】
            // 3.5 * maxEps 完美容纳单个簇，一旦跨越必是异簇贪吃蛇，直接斩断
            BoundingBoxUnionFind idMerger = new BoundingBoxUnionFind(this.maxEps * 3.5, forceSameStartEndMerge);

            StandardDecompositionSV[] bestSVs = new StandardDecompositionSV[repArray.length];
            int[] assignedGlobalIds = new int[repArray.length];

            List<Future<Void>> mergeFutures = new ArrayList<>(results.size());
            final int numSegments = Math.max(threadNum * 4, 16);
            final ReentrantLock[] segmentLocks = new ReentrantLock[numSegments];
            for (int i = 0; i < segmentLocks.length; i++) segmentLocks[i] = new ReentrantLock();

            for (ChunkResult result : results) {
                final ChunkResult finalResult = result;
                mergeFutures.add(mergeExecutor.submit(() -> {
                    try {
                        if (Thread.currentThread().isInterrupted()) return null;

                        int idOffset = finalResult.chunkId * ID_OFFSET_MULTIPLIER;
                        StandardDecompositionSV[] chunkSVs = finalResult.svs;
                        int[] chunkOriginalIndices = finalResult.originalIndices;

                        List<int[]> idPairsToUnion = new ArrayList<>(chunkSVs.length / 4);
                        List<MergeUpdate> updates = new ArrayList<>(chunkSVs.length / 4);

                        Integer[] indices = new Integer[chunkSVs.length];
                        for (int i = 0; i < chunkSVs.length; i++) indices[i] = i;

                        Arrays.sort(indices, Comparator.comparingInt(idx -> {
                            if (idx < 0 || idx >= chunkOriginalIndices.length) return 0;
                            int lockIdx = chunkOriginalIndices[idx] % segmentLocks.length;
                            return lockIdx < 0 ? lockIdx + segmentLocks.length : lockIdx;
                        }));

                        int cursor = 0;
                        while (cursor < indices.length) {
                            Integer idxObj = indices[cursor];
                            if (idxObj == null || idxObj < 0 || idxObj >= chunkSVs.length || idxObj >= chunkOriginalIndices.length) {
                                cursor++;
                                continue;
                            }
                            int idx0 = idxObj;
                            int originalIdx0 = chunkOriginalIndices[idx0];
                            int seg = originalIdx0 % segmentLocks.length;
                            if (seg < 0) seg += segmentLocks.length;

                            int runEnd = cursor + 1;
                            while (runEnd < indices.length) {
                                Integer idxObj2 = indices[runEnd];
                                if (idxObj2 == null || idxObj2 < 0 || idxObj2 >= chunkSVs.length || idxObj2 >= chunkOriginalIndices.length) {
                                    runEnd++;
                                    continue;
                                }
                                int seg2 = chunkOriginalIndices[idxObj2] % segmentLocks.length;
                                if (seg2 < 0) seg2 += segmentLocks.length;
                                if (seg2 != seg) break;
                                runEnd++;
                            }

                            ReentrantLock lock = segmentLocks[seg];
                            lock.lockInterruptibly();
                            try {
                                for (int p = cursor; p < runEnd; p++) {
                                    Integer idx = indices[p];
                                    if (idx == null || idx < 0 || idx >= chunkSVs.length || idx >= chunkOriginalIndices.length) continue;

                                    StandardDecompositionSV processedSV = chunkSVs[idx];
                                    int originalIdx = chunkOriginalIndices[idx];
                                    int localId = processedSV.getClusterId();
                                    int globalId = (localId > 0) ? (idOffset + localId) : localId;

                                    StandardDecompositionSV existing = bestSVs[originalIdx];
                                    if (existing == null) {
                                        bestSVs[originalIdx] = processedSV;
                                        assignedGlobalIds[originalIdx] = globalId;
                                        if (globalId > 0) idMerger.expandBox(globalId, processedSV);
                                    } else {
                                        int existingGlobalId = assignedGlobalIds[originalIdx];

                                        if (globalId > 0) idMerger.expandBox(globalId, processedSV);
                                        if (existingGlobalId > 0) idMerger.expandBox(existingGlobalId, existing);

                                        if (globalId > 0 && existingGlobalId > 0 && globalId != existingGlobalId) {
                                            idPairsToUnion.add(new int[]{existingGlobalId, globalId});
                                        }

                                        double processedCoreDist = processedSV.getCoreDistance();
                                        double existingCoreDist = existing.getCoreDistance();

                                        boolean isBetter = false;
                                        if (globalId > 0) {
                                            if (existingGlobalId <= 0 || processedCoreDist < existingCoreDist)
                                                isBetter = true;
                                        } else if (existingGlobalId <= 0) {
                                            if (processedCoreDist < existingCoreDist) isBetter = true;
                                        }

                                        if (isBetter) updates.add(new MergeUpdate(originalIdx, processedSV, globalId));
                                    }
                                }
                            } finally {
                                lock.unlock();
                            }
                            cursor = runEnd;
                        }

                        // Chunk 缝合时进行 2D Bounding Box 严密审核
                        for (int[] pair : idPairsToUnion) idMerger.union(pair[0], pair[1]);

                        if (!updates.isEmpty()) {
                            updates.sort(Comparator.comparingInt(u -> {
                                int lockIdx = u.originalIdx % segmentLocks.length;
                                return lockIdx < 0 ? lockIdx + segmentLocks.length : lockIdx;
                            }));
                            int uCursor = 0;
                            while (uCursor < updates.size()) {
                                MergeUpdate u0 = updates.get(uCursor);
                                int seg = u0.originalIdx % segmentLocks.length;
                                if (seg < 0) seg += segmentLocks.length;
                                int uEnd = uCursor + 1;
                                while (uEnd < updates.size()) {
                                    MergeUpdate ux = updates.get(uEnd);
                                    int seg2 = ux.originalIdx % segmentLocks.length;
                                    if (seg2 < 0) seg2 += segmentLocks.length;
                                    if (seg2 != seg) break;
                                    uEnd++;
                                }

                                ReentrantLock lock = segmentLocks[seg];
                                lock.lockInterruptibly();
                                try {
                                    for (int p = uCursor; p < uEnd; p++) {
                                        MergeUpdate update = updates.get(p);
                                        bestSVs[update.originalIdx] = update.processedSV;
                                        assignedGlobalIds[update.originalIdx] = update.globalId;
                                        if (update.globalId > 0) idMerger.expandBox(update.globalId, update.processedSV);
                                    }
                                } finally {
                                    lock.unlock();
                                }
                                uCursor = uEnd;
                            }
                        }

                        return null;
                    } catch (InterruptedException e) {
                        Thread.currentThread().interrupt();
                        throw new RuntimeException("Merge interrupted", e);
                    } catch (Exception e) {
                        throw new RuntimeException("Error processing chunk " + finalResult.chunkId, e);
                    }
                }));
            }

            long timeoutMinutes = 60;
            long timeoutNanos = TimeUnit.MINUTES.toNanos(timeoutMinutes);
            long startTime = System.nanoTime();

            for (Future<Void> future : mergeFutures) {
                long elapsed = System.nanoTime() - startTime;
                long remainingTimeout = timeoutNanos - elapsed;
                if (remainingTimeout <= 0) throw new TimeoutException("Timeout waiting for merge tasks");
                future.get(remainingTimeout, TimeUnit.NANOSECONDS);
            }

            Set<Integer> uniqueRootIds = ConcurrentHashMap.newKeySet();
            int chunkSize = Math.max(1, assignedGlobalIds.length / threadNum);
            List<Future<?>> idMapFutures = new ArrayList<>();
            for (int i = 0; i < assignedGlobalIds.length; i += chunkSize) {
                final int start = i;
                final int end = Math.min(i + chunkSize, assignedGlobalIds.length);
                idMapFutures.add(mergeExecutor.submit(() -> {
                    for (int j = start; j < end; j++) {
                        if (Thread.currentThread().isInterrupted()) break;
                        int tempGlobalId = assignedGlobalIds[j];
                        if (tempGlobalId > 0) uniqueRootIds.add(idMerger.find(tempGlobalId));
                    }
                    return null;
                }));
            }
            for (Future<?> f : idMapFutures) f.get();

            Map<Integer, Integer> finalIdMap = new HashMap<>(uniqueRootIds.size() * 4 / 3 + 1);
            AtomicInteger idCounter = new AtomicInteger(1);
            for (Integer rootId : uniqueRootIds) finalIdMap.put(rootId, idCounter.getAndIncrement());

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
                            if (bestSVs[j] != null) repArray[j].setCoreDistance(bestSVs[j].getCoreDistance());
                        } else {
                            repArray[j].setClusterId(-1);
                        }
                    }
                    return null;
                }));
            }
            for (Future<?> f : assignFutures) f.get();

//            LogBackOptions.getRootLogger().info(String.format(
//                    "[OPTICS-FJ] merge=%dms idMap+assign done reps=%d",
//                    (tMergeEnd - tMergeStart) / 1_000_000L,
//                    repArray.length));

        } catch (InterruptedException | TimeoutException | ExecutionException e) {
            throw new RuntimeException("Merge failed", e);
        } finally {
            mergeExecutor.shutdown();
            try {
                if (!mergeExecutor.awaitTermination(60, TimeUnit.SECONDS)) {
                    mergeExecutor.shutdownNow();
                }
            } catch (InterruptedException ie) {
                mergeExecutor.shutdownNow();
                Thread.currentThread().interrupt();
            }
        }
    }

    private int findIndexByPos(StandardDecompositionSV[] array, int targetPos) {
        int low = 0;
        int high = array.length;
        while (low < high) {
            int mid = (low + high) >>> 1;
            if (array[mid].getCoordinate().getPos() < targetPos) low = mid + 1;
            else high = mid;
        }
        return low;
    }

    private int opticExpandCount(StandardDecompositionSV[] array, int physStart, int physEnd, int bufBp) {
        int es = findIndexByPos(array, physStart - bufBp);
        int ee = findIndexByPos(array, physEnd + bufBp);
        return ee - es;
    }

    /**
     * 在极高密度区，固定 bufferBp 会使 expandIdx 跨度极大；在仍覆盖 [idxStart,idxEnd) 的前提下选尽量大的物理 buffer，
     * 使展开 rep 数不超过 repCap；若无法满足则按索引截断（依赖后续 chunk 合并与 union 纠错）。
     */
    private int[] resolveOpticsExpandWindow(StandardDecompositionSV[] array, int physStart, int physEnd,
                                            int idxStart, int idxEnd, int maxBufferBp, int repCap) {
        int corePhysStart = array[idxStart].getCoordinate().getPos();
        int corePhysEnd = array[idxEnd - 1].getCoordinate().getPos();
        int coreSpan = corePhysEnd - corePhysStart;
        int coreCount = idxEnd - idxStart;

        // 致密热点：高 rep/bp 且物理 span 小；稀疏长 span 不走此路径（避免 276 reps / 283kb 误伤）
        int densePhysLimit = Math.min(maxBufferBp, (int) (maxEps * 4));
        if (isDenseByRepsPerBp(coreCount, coreSpan) && coreSpan <= densePhysLimit) {
            int denseCap = Math.min(repCap, coreCount + Math.min(512, Math.max(128, coreCount / 8)));
            return opticExpandIndexClamp(array, idxStart, idxEnd, denseCap);
        }

        physStart = corePhysStart;
        physEnd = corePhysEnd;

        if (opticExpandCount(array, physStart, physEnd, maxBufferBp) <= repCap) {
            int es = findIndexByPos(array, physStart - maxBufferBp);
            int ee = findIndexByPos(array, physEnd + maxBufferBp);
            return new int[]{es, ee, maxBufferBp};
        }

        int posStart = array[idxStart].getCoordinate().getPos();
        int posEndLast = array[idxEnd - 1].getCoordinate().getPos();
        int minBufLeft = Math.max(0, physStart - posStart);
        int minBufRight = Math.max(0, posEndLast - physEnd);
        int minBuf = Math.max(minBufLeft, minBufRight);

        if (minBuf > maxBufferBp) {
            return opticExpandIndexClamp(array, idxStart, idxEnd, repCap);
        }

        int lo = minBuf, hi = maxBufferBp, best = -1;
        while (lo <= hi) {
            int mid = (lo + hi) >>> 1;
            int cnt = opticExpandCount(array, physStart, physEnd, mid);
            if (cnt <= repCap) {
                best = mid;
                lo = mid + 1;
            } else {
                hi = mid - 1;
            }
        }

        if (best < 0) {
            return opticExpandIndexClamp(array, idxStart, idxEnd, repCap);
        }

        int b = best;
        int es = findIndexByPos(array, physStart - b);
        int ee = findIndexByPos(array, physEnd + b);

        while ((es > idxStart || ee < idxEnd) && b < maxBufferBp) {
            b++;
            es = findIndexByPos(array, physStart - b);
            ee = findIndexByPos(array, physEnd + b);
            if (ee - es > repCap) {
                return opticExpandIndexClamp(array, idxStart, idxEnd, repCap);
            }
        }

        if (es > idxStart || ee < idxEnd || ee - es > repCap) {
            return opticExpandIndexClamp(array, idxStart, idxEnd, repCap);
        }
        return new int[]{es, ee, b};
    }

    private static int[] opticExpandIndexClamp(StandardDecompositionSV[] array, int idxStart, int idxEnd, int repCap) {
        int es = Math.max(0, idxEnd - repCap);
        int ee = Math.min(array.length, es + repCap);
        if (ee < idxEnd) {
            ee = idxEnd;
            es = Math.max(0, ee - repCap);
        }
        if (es > idxStart) {
            es = idxStart;
            ee = Math.min(array.length, es + repCap);
        }
        return new int[]{es, ee, -1};
    }

    /** 在 rep 索引轴上找最大物理间隙处切分，尽量在稀疏区切开以利于并行。 */
    private int findBestPhysicalGapSplit(StandardDecompositionSV[] array, int idxStart, int idxEnd, int leafThreshold) {
        int minSide = Math.max(leafThreshold / 8, 64);
        if (idxEnd - idxStart <= minSide * 2) {
            return (idxStart + idxEnd) >>> 1;
        }
        int bestIdx = (idxStart + idxEnd) >>> 1;
        int bestGap = -1;
        for (int i = idxStart + minSide; i < idxEnd - minSide; i++) {
            int gap = array[i].getCoordinate().getPos() - array[i - 1].getCoordinate().getPos();
            if (gap > bestGap) {
                bestGap = gap;
                bestIdx = i;
            }
        }
        int minGapRequired = Math.max(collapseDist * 4, 200);
        if (bestGap >= minGapRequired) {
            return bestIdx;
        }
        return (idxStart + idxEnd) >>> 1;
    }

    private static class ChunkResult {
        final int physStart;
        final StandardDecompositionSV[] svs;
        final int[] originalIndices;
        int chunkId;

        ChunkResult(int chunkId, int physStart, StandardDecompositionSV[] svs, int[] originalIndices) {
            this.chunkId = chunkId;
            this.physStart = physStart;
            this.svs = svs;
            this.originalIndices = originalIndices;
        }
    }

    private static class MergeUpdate {
        final int originalIdx;
        final StandardDecompositionSV processedSV;
        final int globalId;

        MergeUpdate(int originalIdx, StandardDecompositionSV processedSV, int globalId) {
            this.originalIdx = originalIdx;
            this.processedSV = processedSV;
            this.globalId = globalId;
        }
    }

    /**
     * 【二维统计学防浪堤】
     * 不仅防御 Position 跨度，同时防御 Length 跨度！
     */
    private static class BoundingBoxUnionFind {
        private final ConcurrentHashMap<Integer, Integer> parent = new ConcurrentHashMap<>();
        private final ConcurrentHashMap<Integer, int[]> boxes = new ConcurrentHashMap<>();
        private final double maxClusterSpan;
        private final boolean forceSameStartEndMerge;
        private final ReentrantLock[] unionStripeLocks;

        public BoundingBoxUnionFind(double maxClusterSpan, boolean forceSameStartEndMerge) {
            this.maxClusterSpan = maxClusterSpan;
            this.forceSameStartEndMerge = forceSameStartEndMerge;
            int stripes = 256;
            this.unionStripeLocks = new ReentrantLock[stripes];
            for (int i = 0; i < stripes; i++) {
                unionStripeLocks[i] = new ReentrantLock();
            }
        }

        public void expandBox(int globalId, StandardDecompositionSV sv) {
            int[] box = boxes.computeIfAbsent(globalId, k -> new int[]{sv.getCoordinate().getPos(), sv.getCoordinate().getPos(), sv.getCoordinate().getEnd(), sv.getCoordinate().getEnd(), sv.getLength(), sv.getLength()});
            synchronized (box) {
                box[0] = Math.min(box[0], sv.getCoordinate().getPos());
                box[1] = Math.max(box[1], sv.getCoordinate().getPos());
                box[2] = Math.min(box[2], sv.getCoordinate().getEnd());
                box[3] = Math.max(box[3], sv.getCoordinate().getEnd());
                box[4] = Math.min(box[4], sv.getLength());
                box[5] = Math.max(box[5], sv.getLength());
            }
        }

        public int find(int i) {
            Integer p = parent.get(i);
            if (p == null) return i;
            int root = i;
            while (p != null && p != root) {
                root = p;
                p = parent.get(root);
            }
            int curr = i;
            while (curr != root) {
                Integer next = parent.get(curr);
                if (next == null) break;
                parent.put(curr, root);
                curr = next;
            }
            return root;
        }

        public boolean union(int i, int j) {
            for (int attempt = 0; attempt < 128; attempt++) {
                int rootI = find(i);
                int rootJ = find(j);
                if (rootI == rootJ) return true;

                int li = rootI % unionStripeLocks.length;
                int lj = rootJ % unionStripeLocks.length;
                if (li < 0) li += unionStripeLocks.length;
                if (lj < 0) lj += unionStripeLocks.length;
                ReentrantLock first = unionStripeLocks[Math.min(li, lj)];
                ReentrantLock second = unionStripeLocks[Math.max(li, lj)];
                first.lock();
                try {
                    if (second != first) second.lock();
                    try {
                        rootI = find(i);
                        rootJ = find(j);
                        if (rootI == rootJ) return true;

                        int nli = rootI % unionStripeLocks.length;
                        int nlj = rootJ % unionStripeLocks.length;
                        if (nli < 0) nli += unionStripeLocks.length;
                        if (nlj < 0) nlj += unionStripeLocks.length;
                        if ((nli != li) || (nlj != lj)) {
                            Thread.onSpinWait();
                            continue;
                        }

                        int[] boxI = boxes.get(rootI);
                        int[] boxJ = boxes.get(rootJ);

                        if (boxI != null && boxJ != null) {
                            // 1. 位置防御
                            int newMinPos = Math.min(boxI[0], boxJ[0]);
                            int newMaxPos = Math.max(boxI[1], boxJ[1]);
                            if (newMaxPos - newMinPos > maxClusterSpan) return false;

                            // 2. 长度防御 (致密区分离重叠簇的核心法宝；forceSameStartEndMerge 时允许同 start/end 不同 length)
                            if (!forceSameStartEndMerge) {
                                int newMinLen = Math.min(boxI[4], boxJ[4]);
                                int newMaxLen = Math.max(boxI[5], boxJ[5]);
                                if (newMaxLen - newMinLen > maxClusterSpan) return false;
                            }

                            // 3. End 防御 (因为是 Pos+Len 的结合体，方差更大，宽限 1.5 倍)
                            int newMinEnd = Math.min(boxI[2], boxJ[2]);
                            int newMaxEnd = Math.max(boxI[3], boxJ[3]);
                            if (newMaxEnd - newMinEnd > maxClusterSpan * 1.5) return false;

                            synchronized (boxI) {
                                boxI[0] = newMinPos;
                                boxI[1] = newMaxPos;
                                boxI[2] = newMinEnd;
                                boxI[3] = newMaxEnd;
                                if (!forceSameStartEndMerge) {
                                    int newMinLen = Math.min(boxI[4], boxJ[4]);
                                    int newMaxLen = Math.max(boxI[5], boxJ[5]);
                                    boxI[4] = newMinLen;
                                    boxI[5] = newMaxLen;
                                } else {
                                    boxI[4] = Math.min(boxI[4], boxJ[4]);
                                    boxI[5] = Math.max(boxI[5], boxJ[5]);
                                }
                            }
                        }
                        parent.put(rootJ, rootI);
                    } finally {
                        if (second != first) second.unlock();
                    }
                } finally {
                    first.unlock();
                }
                return true;
            }
            return false;
        }
    }

    private class OPTICSTask extends RecursiveTask<List<ChunkResult>> {
        private final StandardDecompositionSV[] sourceArray;
        private final int[] weights;
        private final int idxStart;
        private final int idxEnd;
        private final int physStart;
        private final int physEnd;
        private final int threshold;

        public OPTICSTask(StandardDecompositionSV[] sourceArray, int[] weights, int idxStart, int idxEnd, int physStart, int physEnd, int threshold) {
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

            int splitIdx = findBestPhysicalGapSplit(sourceArray, idxStart, idxEnd, threshold);
            if (splitIdx <= idxStart || splitIdx >= idxEnd) {
                splitIdx = (idxStart + idxEnd) >>> 1;
            }
            int splitPos = sourceArray[splitIdx].getCoordinate().getPos();
            OPTICSTask leftTask = new OPTICSTask(sourceArray, weights, idxStart, splitIdx, physStart, splitPos, threshold);
            OPTICSTask rightTask = new OPTICSTask(sourceArray, weights, splitIdx, idxEnd, splitPos, physEnd, threshold);
            leftTask.fork();
            rightTask.fork();
            List<ChunkResult> rightResult = rightTask.join();
            List<ChunkResult> leftResult = leftTask.join();
            List<ChunkResult> merged = new ArrayList<>(leftResult.size() + rightResult.size());
            merged.addAll(leftResult);
            merged.addAll(rightResult);
            return merged;
        }

        private ChunkResult computeDirectly() {
            int corePhysStart = sourceArray[idxStart].getCoordinate().getPos();
            int corePhysEnd = sourceArray[idxEnd - 1].getCoordinate().getPos();

            int count = idxEnd - idxStart;
            int dynamicRepCap = Math.min(PicoMerge.getOpticsExpandRepCap(), count + OPTICS_EXPAND_CONTEXT_REPS);

            int[] win = resolveOpticsExpandWindow(sourceArray, corePhysStart, corePhysEnd, idxStart, idxEnd, bufferBp, dynamicRepCap);
            int expandIdxStart = win[0];
            int expandIdxEnd = win[1];
            int size = expandIdxEnd - expandIdxStart;
            if (size == 0) return new ChunkResult(-1, physStart, new StandardDecompositionSV[0], new int[0]);

            int estimatedTotalSize = size;
            for (int i = 0; i < size; i++) {
                int srcIdx = expandIdxStart + i;
                if (srcIdx >= 0 && srcIdx < weights.length && weights[srcIdx] >= minPts)
                    estimatedTotalSize += minPts - 1;
            }

            DList<StandardDecompositionSV> localData = DList.init(estimatedTotalSize);
            List<Integer> realDataLocalIndices = new ArrayList<>(size);
            int[] realDataOriginalIndices = new int[size];

            int localCounter = 0;
            for (int i = 0; i < size; i++) {
                int srcIdx = expandIdxStart + i;
                if (srcIdx < 0 || srcIdx >= sourceArray.length || srcIdx >= weights.length) {
                    throw new IllegalStateException(
                            "OPTICS expand index out of bounds: srcIdx=" + srcIdx
                                    + " repLen=" + sourceArray.length + " weightLen=" + weights.length);
                }

                int weight = weights[srcIdx];
                StandardDecompositionSV cloned = sourceArray[srcIdx].clone();
                cloned.setClusterId(0);
                cloned.setProcessed(false);
                cloned.setReachabilityDistance(Double.MAX_VALUE);
                cloned.setCoreDistance(Double.MAX_VALUE);

                localData.add(cloned);
                realDataLocalIndices.add(localCounter);
                realDataOriginalIndices[i] = srcIdx;
                localCounter++;

                if (weight >= minPts) {
                    int ghostCount = minPts - 1;
                    if (localCounter + ghostCount > OPTICS_LOCAL_POINT_SAFETY_CAP) {
                        ghostCount = Math.max(0, OPTICS_LOCAL_POINT_SAFETY_CAP - localCounter);
                    }
                    for (int g = 0; g < ghostCount; g++) {
                        StandardDecompositionSV ghost = sourceArray[srcIdx].clone();
                        ghost.setClusterId(0);
                        ghost.setProcessed(false);
                        ghost.setReachabilityDistance(Double.MAX_VALUE);
                        ghost.setCoreDistance(Double.MAX_VALUE);
                        localData.add(ghost);
                        localCounter++;
                    }
                }
            }

            LimitNeighborOPTICSMergeRule worker = opticsWorkerLocal.get();
            worker.run(localData);
//            if (workerMs >= 30_000) {
//                int coreSpan = corePhysEnd - corePhysStart;
//                String effBuf = win[2] >= 0 ? Integer.toString(win[2]) : "idxClamp";
//                LogBackOptions.getRootLogger().warn(String.format(
//                        "[OPTICS-FJ][slow-leaf] idx=[%d,%d) phys=[%d,%d) coreSpan=%dbp bufferEffBp=%s expandIdx=[%d,%d) repsInWindow=%d opticsPoints=%d worker=%dms",
//                        idxStart, idxEnd, corePhysStart, corePhysEnd, coreSpan, effBuf,
//                        expandIdxStart, expandIdxEnd, size, localCounter, workerMs));
//            }

            StandardDecompositionSV[] resultSVs = new StandardDecompositionSV[size];
            for (int i = 0; i < size; i++) {
                int localIdx = realDataLocalIndices.get(i);
                resultSVs[i] = localData.get(localIdx);
            }
            return new ChunkResult(-1, physStart, resultSVs, realDataOriginalIndices);
        }
    }

}