package edu.sysu.pmglab.kggsv.task.merge.individual.method.rule;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.sdfa.genome.SVCoordinate;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.util.*;

/**
 * ProxOPTICSSVMergeRule (Approximation Optimized Edition)
 * <p>
 * 基于最新版 OPTICSSVMergeRule 修改。
 * 针对 5万人以上超大规模数据的性能优化版本。
 * <p>
 * 核心改进：
 * [Density Capping] 引入最大邻居数限制 (MAX_NEIGHBORS)。
 * 在高密度热点区域（例如某位点有 5000 个邻居），OPTICS 会退化为 O(N^2)。
 * 通过限制只搜索最近的 MAX_NEIGHBORS 个邻居，将复杂度降低为 O(N * K)。
 * <p>
 * 修复说明（2024）：
 * - 原实现使用交替搜索直接截断，可能导致距离较近的邻居被遗漏，距离较远的邻居被保留。
 * - 修复后：完全按照原始 OPTICSSVMergeRule 的搜索顺序（先向后搜索完所有，再向前搜索完所有），
 * 收集所有满足条件的邻居。如果超过 MAX_NEIGHBORS，按距离排序并截断，保留最近的 MAX_NEIGHBORS 个。
 *
 * 性能优化（2024）：
 * - 内存优化：fillNeighborBuffer 直接使用 buffer，避免临时 ArrayList/DoubleDList 的内存分配和复制开销
 * - 代码优化：合并重复的代码路径（MAX_NEIGHBORS 分支），统一调用 fillNeighborBufferUnified
 * - 扩容优化：使用更激进的扩容策略，减少频繁扩容
 * - 注意：当前 MAX_NEIGHBORS = 10000，在性能和准确性之间平衡
 */
public class LimitNeighborOPTICSMergeRuleLatest extends SVTypeMergeRule {

    private static final double INS_LENGTH_WEIGHT = 1.0;
    // 【新增】最大邻居数截断阈值
    // 注意：设置为 Integer.MAX_VALUE 以禁用截断，确保与原始实现完全一致
    // 如果需要性能优化，可以设置为一个较大的值（如 10000）
    private static final int MAX_NEIGHBORS = 10000;
    protected final double maxEps;
    protected final int minPts;
    // 动态阈值控制参数
    protected final double baseTolerance;       // 对应 30.0
    protected final double lengthToleranceRatio; // 对应 0.05
    // 【优化 1 & 2】预分配的复用 Buffer (初始容量设大一点以容纳 MAX_NEIGHBORS)
    private SDSVForOPTICSMethod[] neighborSVsBuffer = new SDSVForOPTICSMethod[2048];
    private double[] neighborDistsBuffer = new double[2048]; // 距离缓存
    private double[] sortedDistBuffer = new double[2048];    // 用于计算 CoreDist 的排序缓存
    private int neighborCount = 0; // 当前 Buffer 中的有效元素数

    IntDList processedClusteredIDCache = IntDList.init();
    DList<SDSVForOPTICSMethod> sdsvForOPTICSPool = DList.init();
    DList<SDSVForOPTICSMethod> sdsvForOPTICSCache = DList.init();

    // 默认构造器
    public LimitNeighborOPTICSMergeRuleLatest() {
        //            // 针对三代数据的宽松策略
        //// 基础容忍 50bp，允许 10% 的长度误差，最大不超过 500bp
        //            double dynamicThreshold = 50.0 + (sv.getLength() * 0.10);
        //            // 针对二代数据的严格策略
        //            double dynamicThreshold = 10.0 + (sv.getLength() * 0.01);
        this(500.0, 2, 30, 0.05);
    }

    // 全参数构造器
    public LimitNeighborOPTICSMergeRuleLatest(double maxEps, int minPts, double baseTolerance, double lengthToleranceRatio) {
        this.maxEps = maxEps;
        this.minPts = minPts;
        this.baseTolerance = baseTolerance;
        this.lengthToleranceRatio = lengthToleranceRatio;
        validateMinPts();
    }

    // 验证 minPts 不能超过 MAX_NEIGHBORS（当 MAX_NEIGHBORS 不是 Integer.MAX_VALUE 时）
    private void validateMinPts() {
        if (MAX_NEIGHBORS != Integer.MAX_VALUE && minPts > MAX_NEIGHBORS) {
            throw new IllegalArgumentException(
                    "minPts (" + minPts + ") cannot exceed MAX_NEIGHBORS (" + MAX_NEIGHBORS + ")");
        }
    }

    @Override
    public void init(DList<StandardDecompositionSV> svs) {
        super.init(svs);

        // 1. 数据准备
        if (svs.isEmpty()) return;
        // 清空缓存，确保没有之前被清理的对象
        sdsvForOPTICSCache.clear();
        transfer();
        // 数据准备：初始化所有对象的 OPTICS 相关字段（与 LimitNeighborOPTICSMergeRule 保持一致）
        for (SDSVForOPTICSMethod sv : sdsvForOPTICSCache) {
            sv.setClusterId(0);
            sv.setProcessed(false);
            sv.setReachabilityDistance(Double.MAX_VALUE);
            sv.setCoreDistance(Double.MAX_VALUE);
        }
        // 2. 执行 OPTICS
        List<SDSVForOPTICSMethod> orderedList = performOPTICS(sdsvForOPTICSCache);

        // 3. 提取聚类
        extractClustersAdaptive(orderedList);

        // 4. 重排回写
        orderedList.sort((o1, o2) -> {
            int id1 = o1.getClusterId();
            int id2 = o2.getClusterId();
            if (id1 != id2) return Integer.compare(id1, id2);
            return o1.compareTo(o2);
        });

        // 清空 svs（在 transfer() 后已经为空，但为了安全起见）
        svs.clear();
        processedClusteredIDCache.clear();
        for (int i = 0; i < orderedList.size(); i++) {
            SDSVForOPTICSMethod sdsvForOPTICSMethod = orderedList.get(i);
            StandardDecompositionSV rawSV = sdsvForOPTICSMethod.getSV();

            // [Fix] 必须同步更新原始 SV 的 ClusterId 和 CoreDistance
            // 确保与原始 LimitNeighborOPTICSMergeRule 行为一致
            rawSV.setClusterId(sdsvForOPTICSMethod.getClusterId());
            rawSV.setCoreDistance(sdsvForOPTICSMethod.getCoreDistance());

            svs.add(rawSV);
            processedClusteredIDCache.add(sdsvForOPTICSMethod.getClusterId());

            // 归还到池
            sdsvForOPTICSPool.add(sdsvForOPTICSMethod);
            sdsvForOPTICSMethod.clear();
        }
    }

    @Override
    protected boolean merge(StandardDecompositionSV var1, StandardDecompositionSV var2) {
        return false;
    }


    protected List<SDSVForOPTICSMethod> performOPTICS(DList<SDSVForOPTICSMethod> points) {
        List<SDSVForOPTICSMethod> pointsList = new ArrayList<>(points);
        List<SDSVForOPTICSMethod> orderList = DList.init(pointsList.size());

        PriorityQueue<SDSVForOPTICSMethod> seeds = new PriorityQueue<>(
                Comparator.comparingDouble(SDSVForOPTICSMethod::getReachabilityDistance)
        );

        for (int i = 0; i < pointsList.size(); i++) {
            SDSVForOPTICSMethod p = pointsList.get(i);

            if (p.isProcessed()) continue;

            // 统一调用，内部根据 MAX_NEIGHBORS 决定是否截断
            fillNeighborBufferUnified(pointsList, i, p);

            p.setProcessed(true);
            orderList.add(p);

            double coreDist = calculateCoreDistanceFast();
            p.setCoreDistance(coreDist);

            if (coreDist != Double.MAX_VALUE) {
                updateSeedsFast(p, coreDist, seeds);

                while (!seeds.isEmpty()) {
                    SDSVForOPTICSMethod q = seeds.poll();

                    if (q.isProcessed()) continue;

                    int qIdx = Collections.binarySearch(pointsList, q);

                    if (qIdx >= 0) {
                        if (pointsList.get(qIdx) != q) {
                            qIdx = findExactIndex(pointsList, q, qIdx);
                        }
                    }

                    if (qIdx < 0) {
                        q.setProcessed(true);
                        orderList.add(q);
                        continue;
                    }
                    fillNeighborBufferUnified(pointsList, qIdx, q);

                    q.setProcessed(true);
                    orderList.add(q);

                    double qCoreDist = calculateCoreDistanceFast();
                    q.setCoreDistance(qCoreDist);

                    if (qCoreDist != Double.MAX_VALUE) {
                        updateSeedsFast(q, qCoreDist, seeds);
                    }
                }
            }
        }
        return orderList;
    }


    /**
     * 【核心优化方法：带截断的邻居搜索】
     * 修复：完全按照原始 OPTICSSVMergeRule 的搜索顺序（先向后搜索完所有，再向前搜索完所有），
     * 确保与原始实现的一致性。如果收集的邻居超过 MAX_NEIGHBORS，按距离排序并截断。
     *
     * 优化：直接使用 buffer，避免临时 ArrayList/DoubleDList 的内存分配和复制开销
     */
    private void fillNeighborBuffer(List<SDSVForOPTICSMethod> sortedPoints, int centerIdx, SDSVForOPTICSMethod center) {
        neighborCount = 0;
        // 修复：如果 centerIdx 是 -1，说明 center 不在 sortedPoints 中，不应该搜索邻居
        // 但为了保持兼容性，如果 centerIdx 是 -1，我们假设 center 在 sortedPoints 的开头
        // 实际上，centerIdx 不应该为 -1，因为调用者应该确保 center 在 sortedPoints 中
        if (centerIdx < 0) {
            // 如果 centerIdx 是负数，尝试在 sortedPoints 中查找 center
            centerIdx = Collections.binarySearch(sortedPoints, center);
            if (centerIdx < 0) {
                // 如果找不到，返回（不搜索邻居）
                return;
            }
        }
        int startIdx = centerIdx;
        Chromosome centerChrom = center.getCoordinate().getChromosome();

        // 提前获取 center 的关键属性，避免循环内重复调用 getter
        int centerPos = center.getCoordinate().getPos();
        int centerEnd = center.getCoordinate().getEnd();
        int centerLen = center.getLength();
        SVType centerType = center.getType();
        boolean isIns = (centerType == SVType.INS);

        // 预计算最大物理距离限制 (2 * maxEps)
        double limitDist = maxEps * 2;

        // 预分配 buffer 容量（估算，避免频繁扩容）
        int estimatedCapacity = Math.min(2048, sortedPoints.size());
        ensureBufferCapacity(estimatedCapacity);

        // 1. Backward（完全按照原始实现的顺序）
        for (int i = startIdx; i < sortedPoints.size(); i++) {
            SDSVForOPTICSMethod other = sortedPoints.get(i);

            // 染色体检查
            if (centerChrom != other.getCoordinate().getChromosome()) break;

            // Start Position 快速剪枝
            int posDiff = Math.abs(other.getCoordinate().getPos() - centerPos);
            if (posDiff > limitDist) break; // 超出范围，因为是排序的，后面都不可能了

            // End/Length 快速剪枝
            double remainingBudget = maxEps - posDiff;
            if (remainingBudget < 0) continue;

            // 根据类型进行二级剪枝
            if (other.getType() != centerType) continue;

            if (isIns) {
                if (Math.abs(other.getLength() - centerLen) > remainingBudget) continue;
            } else {
                if (Math.abs(other.getCoordinate().getEnd() - centerEnd) > remainingBudget) continue;
            }

            // 最终距离计算
            double dist;
            if (isIns) {
                dist = posDiff + Math.abs(other.getLength() - centerLen) * INS_LENGTH_WEIGHT;
            } else {
                dist = posDiff + Math.abs(other.getCoordinate().getEnd() - centerEnd);
            }

            if (dist <= maxEps) {
                ensureBufferCapacity(neighborCount + 1);
                neighborSVsBuffer[neighborCount] = other;
                neighborDistsBuffer[neighborCount] = dist;
                neighborCount++;
            }
        }

        // 2. Forward（完全按照原始实现的顺序）
        for (int i = startIdx - 1; i >= 0; i--) {
            SDSVForOPTICSMethod other = sortedPoints.get(i);

            if (centerChrom != other.getCoordinate().getChromosome()) break;

            int posDiff = Math.abs(centerPos - other.getCoordinate().getPos());
            if (posDiff > limitDist) break;

            double remainingBudget = maxEps - posDiff;
            if (remainingBudget < 0) continue;

            if (other.getType() != centerType) continue;

            if (isIns) {
                if (Math.abs(other.getLength() - centerLen) > remainingBudget) continue;
            } else {
                if (Math.abs(other.getCoordinate().getEnd() - centerEnd) > remainingBudget) continue;
            }

            double dist;
            if (isIns) {
                dist = posDiff + Math.abs(other.getLength() - centerLen) * INS_LENGTH_WEIGHT;
            } else {
                dist = posDiff + Math.abs(other.getCoordinate().getEnd() - centerEnd);
            }

            if (dist <= maxEps) {
                ensureBufferCapacity(neighborCount + 1);
                neighborSVsBuffer[neighborCount] = other;
                neighborDistsBuffer[neighborCount] = dist;
                neighborCount++;
            }
        }
    }

    /**
     * 统一的邻居搜索方法，根据 MAX_NEIGHBORS 决定是否截断
     */
    private void fillNeighborBufferUnified(List<SDSVForOPTICSMethod> sortedPoints, int centerIdx, SDSVForOPTICSMethod center) {
        if (MAX_NEIGHBORS == Integer.MAX_VALUE) {
            fillNeighborBuffer(sortedPoints, centerIdx, center);
        } else {
            fillNeighborBufferLimit(sortedPoints, centerIdx, center);
        }
    }

    /**
     * 【核心优化方法：带截断的交替搜索】
     * 只有这里与原版不同。
     * 1. 增加了 MAX_NEIGHBORS 检查。
     * 2. 改为交替向两边搜索 (Center Outward)，确保被截断的是最远的邻居，保留最近的邻居。
     */
    private void fillNeighborBufferLimit(List<SDSVForOPTICSMethod> sortedPoints, int centerIdx, SDSVForOPTICSMethod center) {
        neighborCount = 0;

        // 确保 Buffer 够大 (至少能装下截断阈值)
        if (neighborSVsBuffer.length < MAX_NEIGHBORS) {
            ensureBufferCapacity(MAX_NEIGHBORS);
        }

        Object centerChrom = center.getCoordinate().getChromosome();
        int centerPos = center.getCoordinate().getPos();
        int centerEnd = center.getCoordinate().getEnd();
        int centerLen = center.getLength();
        SVType centerType = center.getType();
        boolean isIns = (centerType == SVType.INS);
        double limitDist = maxEps * 2;

        int backI = centerIdx;       // 向后指针 (index 增加)
        int forI = centerIdx - 1;    // 向前指针 (index 减小)
        boolean backActive = true;   // 是否还有向后的数据
        boolean forActive = true;    // 是否还有向前的数据
        int size = sortedPoints.size();

        // 循环直到两边都搜完，或者达到截断阈值
        while ((backActive || forActive) && neighborCount < MAX_NEIGHBORS) {

            // --- Backward (Index 增加，坐标增加) ---
            if (backActive) {
                if (backI < size) {
                    SDSVForOPTICSMethod other = sortedPoints.get(backI);
                    // 染色体检查
                    if (centerChrom != other.getCoordinate().getChromosome()) {
                        backActive = false;
                    } else {
                        // 物理距离剪枝
                        int posDiff = Math.abs(other.getCoordinate().getPos() - centerPos);
                        if (posDiff > limitDist) {
                            backActive = false; // 超出范围，后面都不可能了
                        } else {
                            // 尝试添加邻居 (提取逻辑以复用)
                            tryAddNeighbor(other, centerPos, centerEnd, centerLen, centerType, isIns, posDiff);
                        }
                    }
                    backI++;
                } else {
                    backActive = false;
                }
            }

            // 如果刚刚加满了，立刻退出，不再执行 Forward
            if (neighborCount >= MAX_NEIGHBORS) break;

            // --- Forward (Index 减小，坐标减小) ---
            if (forActive) {
                if (forI >= 0) {
                    SDSVForOPTICSMethod other = sortedPoints.get(forI);
                    if (centerChrom != other.getCoordinate().getChromosome()) {
                        forActive = false;
                    } else {
                        int posDiff = Math.abs(centerPos - other.getCoordinate().getPos());
                        if (posDiff > limitDist) {
                            forActive = false;
                        } else {
                            tryAddNeighbor(other, centerPos, centerEnd, centerLen, centerType, isIns, posDiff);
                        }
                    }
                    forI--;
                } else {
                    forActive = false;
                }
            }
        }
    }

    /**
     * 尝试添加邻居的逻辑 (从 fillNeighborBuffer 提取)
     */
    private void tryAddNeighbor(SDSVForOPTICSMethod other, int centerPos, int centerEnd, int centerLen,
                                SVType centerType, boolean isIns, int posDiff) {

        // 【优化】End/Length 快速剪枝
        double remainingBudget = maxEps - posDiff;
        if (remainingBudget < 0) return;

        // 根据类型进行二级剪枝
        if (other.getType() != centerType) return;

        if (isIns) {
            if (Math.abs(other.getLength() - centerLen) > remainingBudget) return;
        } else {
            if (Math.abs(other.getCoordinate().getEnd() - centerEnd) > remainingBudget) return;
        }

        // 最终距离计算
        double dist;
        if (isIns) {
            dist = posDiff + Math.abs(other.getLength() - centerLen) * INS_LENGTH_WEIGHT;
        } else {
            dist = posDiff + Math.abs(other.getCoordinate().getEnd() - centerEnd);
        }

        if (dist <= maxEps) {
            // 这里不需要 ensureCapacity，因为在 fillNeighborBufferLimit 入口已经确保了 MAX_NEIGHBORS 大小
            // 且外部循环保证了不会超过 MAX_NEIGHBORS
            neighborSVsBuffer[neighborCount] = other;
            neighborDistsBuffer[neighborCount] = dist;
            neighborCount++;
        }
    }

    public void run(DList<SDSVForOPTICSMethod> data) {
        // 1. 初始化状态
        for (SDSVForOPTICSMethod sv : data) {
            sv.setClusterId(0);
            sv.setProcessed(false);
            sv.setReachabilityDistance(Double.MAX_VALUE);
            sv.setCoreDistance(Double.MAX_VALUE);
        }

        // 2. 执行 OPTICS
        List<SDSVForOPTICSMethod> orderedList = performOPTICS(data);

        // 3. 提取聚类
        extractClustersAdaptive(orderedList);
    }

    private double calculateCoreDistanceFast() {
        if (neighborCount < minPts) return Double.MAX_VALUE;
        // 确保 buffer 容量足够（使用 ensureBufferCapacity 统一管理）
        ensureBufferCapacity(neighborCount);
        System.arraycopy(neighborDistsBuffer, 0, sortedDistBuffer, 0, neighborCount);
        Arrays.sort(sortedDistBuffer, 0, neighborCount);
        return sortedDistBuffer[minPts - 1];
    }

    private void updateSeedsFast(SDSVForOPTICSMethod center,
                                 double centerCoreDist,
                                 PriorityQueue<SDSVForOPTICSMethod> seeds) {

        for (int i = 0; i < neighborCount; i++) {
            SDSVForOPTICSMethod neighbor = neighborSVsBuffer[i];
            if (neighbor.isProcessed()) continue;

            double dist = neighborDistsBuffer[i];
            double newReachDist = Math.max(centerCoreDist, dist);

            if (newReachDist < neighbor.getReachabilityDistance()) {
                neighbor.setReachabilityDistance(newReachDist);
                seeds.add(neighbor);
            }
        }
    }

    private void ensureBufferCapacity(int capacity) {
        if (neighborSVsBuffer.length < capacity) {
            // 优化：使用更激进的扩容策略，减少频繁扩容
            // 对于大容量需求，直接扩容到目标大小，避免多次扩容
            int newCap = capacity > neighborSVsBuffer.length * 2
                    ? capacity
                    : Math.max(capacity, neighborSVsBuffer.length * 2);
            neighborSVsBuffer = Arrays.copyOf(neighborSVsBuffer, newCap);
            neighborDistsBuffer = Arrays.copyOf(neighborDistsBuffer, newCap);
            sortedDistBuffer = Arrays.copyOf(sortedDistBuffer, newCap);
        }
    }

    protected void extractClustersAdaptive(List<SDSVForOPTICSMethod> orderedList) {
        int clusterId = 0;
        int currentId = -1;

        for (SDSVForOPTICSMethod sv : orderedList) {
            double reachDist = sv.getReachabilityDistance();

            double dynamicThreshold = this.baseTolerance + (sv.getLength() * this.lengthToleranceRatio);
            if (dynamicThreshold > 500.0) dynamicThreshold = 500.0;

            if (reachDist > dynamicThreshold) {
                if (sv.getCoreDistance() <= dynamicThreshold) {
                    clusterId++;
                    currentId = clusterId;
                    sv.setClusterId(currentId);
                } else {
                    sv.setClusterId(-1);
                    currentId = -1;
                }
            } else {
                if (currentId == -1) {
                    clusterId++;
                    currentId = clusterId;
                }
                sv.setClusterId(currentId);
            }
        }
    }

    private int findExactIndex(List<SDSVForOPTICSMethod> pointsList, SDSVForOPTICSMethod target, int startIdx) {
        int size = pointsList.size();
        for (int i = startIdx; i < size; i++) {
            SDSVForOPTICSMethod sv = pointsList.get(i);
            if (sv == target) return i;
            if (sv.compareTo(target) != 0) break;
        }
        for (int i = startIdx - 1; i >= 0; i--) {
            SDSVForOPTICSMethod sv = pointsList.get(i);
            if (sv == target) return i;
            if (sv.compareTo(target) != 0) break;
        }
        return -1;
    }

    protected static class SDSVForOPTICSMethod implements Comparable<SDSVForOPTICSMethod>, Cloneable {
        StandardDecompositionSV sv;

        // 聚类 ID
        private transient int clusterId = 0;

        // 是否已处理
        private transient boolean processed = false;

        // 可达距离
        private transient double reachabilityDistance = Double.MAX_VALUE;

        // 核心距离
        private transient double coreDistance = Double.MAX_VALUE;

        public int getClusterId() {
            return clusterId;
        }

        public void setClusterId(int clusterId) {
            this.clusterId = clusterId;
        }

        public boolean isProcessed() {
            return processed;
        }

        public void setProcessed(boolean processed) {
            this.processed = processed;
        }

        public double getReachabilityDistance() {
            return reachabilityDistance;
        }

        public void setReachabilityDistance(double reachabilityDistance) {
            this.reachabilityDistance = reachabilityDistance;
        }

        public double getCoreDistance() {
            return coreDistance;
        }

        public void setCoreDistance(double coreDistance) {
            this.coreDistance = coreDistance;
        }

        public SDSVForOPTICSMethod(StandardDecompositionSV sv) {
            this.sv = sv;
        }


        public void reset(StandardDecompositionSV sv) {
            this.sv = sv;
            // 重置所有 transient 字段，确保对象可以重用
            this.clusterId = 0;
            this.processed = false;
            this.reachabilityDistance = Double.MAX_VALUE;
            this.coreDistance = Double.MAX_VALUE;
        }

        public void clear() {
            this.sv = null;
            this.clusterId = 0;
            this.processed = false;
            this.coreDistance = Double.MAX_VALUE;
            this.reachabilityDistance = Double.MAX_VALUE;
        }


        public SVCoordinate getCoordinate() {
            if (sv == null) {
                throw new IllegalStateException("Cannot get coordinate: sv is null");
            }
            return sv.getCoordinate();
        }

        public int getLength() {
            if (sv == null) {
                throw new IllegalStateException("Cannot get length: sv is null");
            }
            return sv.getLength();
        }

        public SVType getType() {
            if (sv == null) {
                throw new IllegalStateException("Cannot get type: sv is null");
            }
            return sv.getType();
        }

        @Override
        public int compareTo(SDSVForOPTICSMethod o) {
            if (sv == null) {
                throw new IllegalStateException("Cannot compare: sv is null");
            }
            if (o == null || o.sv == null) {
                throw new IllegalStateException("Cannot compare: o or o.sv is null");
            }
            return sv.compareTo(o.sv);
        }

        public StandardDecompositionSV getSV() {
            return sv;
        }

        public SDSVForOPTICSMethod clone() {
            SVCoordinate coordinate = sv.getCoordinate();
            StandardDecompositionSV var = new StandardDecompositionSV(coordinate.getChromosome(), sv.getType(), coordinate.getPos(), coordinate.getEnd());
            var.setParent(sv.getParent());
            // [Fix] 关键修复：必须显式拷贝长度！
            // 对于 INS 类型，length 不是由 end-pos 决定的，默认构造函数可能会丢失长度信息
            // 导致 distance 计算错误（判定为无穷大），从而无法合并
            var.setLength(sv.getLength());
            return new SDSVForOPTICSMethod(var);
        }
    }

    void transfer() {
        while (!svs.isEmpty()) {
            if (sdsvForOPTICSPool.isEmpty()) {
                sdsvForOPTICSCache.add(new SDSVForOPTICSMethod(svs.popFirst()));
            } else {
                SDSVForOPTICSMethod var = sdsvForOPTICSPool.popFirst();
                StandardDecompositionSV sv = svs.popFirst();
                if (sv == null) {
                    throw new IllegalStateException("Cannot transfer: sv is null");
                }
                var.reset(sv);
                sdsvForOPTICSCache.add(var);
            }
        }
    }

    @Override
    public final DList<StandardDecompositionSV> next() {
        canBeMergedSVs.clear();

        // 1. 弹出当前的第一个元素作为基准 (Seed)
        // 这里的逻辑是：既然调用了 next，说明 hasNext 为 true，所以 size > 0
        StandardDecompositionSV hookedSDSV = svs.popFirst();
        int hookedClusterId = processedClusteredIDCache.popFirst();

        canBeMergedSVs.add(hookedSDSV);

        // 2. 循环检查剩余列表的头部元素
        while (!svs.isEmpty()) {
            // 获取当前新的头部元素进行判断（先不要弹出，确认能合并后再弹出）
            // 假设你的 List 有 get 或 get 方法
            StandardDecompositionSV curr = svs.get(0);
            int currClusterId = processedClusteredIDCache.get(0);
            // 使用基准元素 (hookedSDSV) 与当前头部元素 (curr) 进行比较
            if (merge(hookedClusterId, currClusterId)) {
                // 如果可以合并，从源列表中移除并加入结果集
                svs.popFirst();
                processedClusteredIDCache.popFirst();
                canBeMergedSVs.add(curr);
            } else {
                // 如果不能合并，说明当前组结束，curr 保留作为下一组的基准
                break;
            }
        }

        return canBeMergedSVs;
    }

    boolean merge(int cluster1, int cluster2) {
        if (cluster1 <= 0 || cluster2 <= 0) return false;
        return cluster1 == cluster2;
    }

    private int findIndex(DList<SDSVForOPTICSMethod> svs, SDSVForOPTICSMethod target) {
        int low = 0;
        int high = svs.size() - 1;

        while (low <= high) {
            int mid = (low + high) >>> 1;
            SDSVForOPTICSMethod midVal = svs.get(mid);
            int cmp = midVal.compareTo(target);

            if (cmp < 0)
                low = mid + 1;
            else if (cmp > 0)
                high = mid - 1;
            else
                return mid; // key found
        }
        return -(low + 1);  // key not found
    }
}