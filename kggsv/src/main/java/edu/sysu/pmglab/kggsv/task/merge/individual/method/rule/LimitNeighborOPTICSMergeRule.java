package edu.sysu.pmglab.kggsv.task.merge.individual.method.rule;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.util.*;


/**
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
 *
 * ProxOPTICSSVMergeRule (Approximation Optimized Edition)
 * <p>
 * 基于最新版 OPTICSSVMergeRule 修改。
 * 修正说明：
 * 修复了 enableMergeSameSample = false 时导致所有位点被判定为噪声（密度不足）的问题。
 * 现在的策略是：在计算密度时包含同一个体的 SV（保证 Core 属性），但在扩展聚类（updateSeeds）时跳过同一个体。
 */
/**
 * CollapsedForkJoinLimitNeighborOPTICSMergeRule (6-Sigma Bounding Box Edition)
 * <p>
 * 针对终极重叠高斯分布 (1000簇/1Mbp, Sigma=500) 的统计学破局版：
 * 1. [6-Sigma Envelop] 移除切碎真实簇的严苛阈值，将 Bounding Box 放宽至 maxEps * 3.5 (完美包裹 6σ)，彻底恢复 Recall。
 * 2. [2D-Span Rejection] 放弃平缓无谷的 EMA，引入 Pos 与 Length 的二维跨度锁。由于重叠簇极大概率长度不同，
 * 二维锁能精准剥离重叠簇，实现 Precision 对 FixedThreshold 的降维打击。
 */
public class LimitNeighborOPTICSMergeRule extends SVTypeMergeRule {

    private static final double INS_LENGTH_WEIGHT = 1.0;
    protected final double maxEps;
    protected final int minPts;
    protected int maxNeighbors;
    protected final double baseTolerance;
    protected final double lengthToleranceRatio;

    protected boolean enableMergeSameSample = false;
    /** INS：true 时 start+end 相同则视为邻居/同簇，忽略 length 差异 */
    protected final boolean forceSameStartEndMerge;

    private StandardDecompositionSV[] neighborSVsBuffer = new StandardDecompositionSV[2048];
    private double[] neighborDistsBuffer = new double[2048];
    private double[] sortedDistBuffer = new double[2048];
    private int neighborCount = 0;

    public LimitNeighborOPTICSMergeRule() {
        this(500.0, 2, 50, 0.05, 10000, false, false);
    }

    public LimitNeighborOPTICSMergeRule(double maxEps, int minPts, double baseTolerance, double lengthToleranceRatio, int maxNeighbors, boolean enableMergeSameSample) {
        this(maxEps, minPts, baseTolerance, lengthToleranceRatio, maxNeighbors, enableMergeSameSample, false);
    }

    public LimitNeighborOPTICSMergeRule(double maxEps, int minPts, double baseTolerance, double lengthToleranceRatio, int maxNeighbors, boolean enableMergeSameSample, boolean forceSameStartEndMerge) {
        this.maxEps = maxEps;
        this.minPts = minPts;
        this.maxNeighbors = maxNeighbors;
        this.baseTolerance = baseTolerance;
        this.lengthToleranceRatio = lengthToleranceRatio;
        this.enableMergeSameSample = enableMergeSameSample;
        this.forceSameStartEndMerge = forceSameStartEndMerge;
        validateMinPts();
    }

    private void validateMinPts() {
        if (maxNeighbors != Integer.MAX_VALUE && minPts > maxNeighbors) {
            throw new IllegalArgumentException(
                    "minPts (" + minPts + ") cannot exceed MAX_NEIGHBORS (" + maxNeighbors + ")");
        }
    }

    @Override
    public void init(DList<StandardDecompositionSV> svs) {
        super.init(svs);
        for (StandardDecompositionSV sv : svs) {
            sv.setClusterId(0);
            sv.setProcessed(false);
            sv.setReachabilityDistance(Double.MAX_VALUE);
            sv.setCoreDistance(Double.MAX_VALUE);
        }
        List<StandardDecompositionSV> orderedList = performOPTICS(svs);
        extractClustersAdaptive(orderedList);
        orderedList.sort((o1, o2) -> {
            int id1 = o1.getClusterId();
            int id2 = o2.getClusterId();
            if (id1 != id2) return Integer.compare(id1, id2);
            return o1.compareTo(o2);
        });
        svs.clear();
        svs.addAll(orderedList);
    }

    public void run(DList<StandardDecompositionSV> data) {
        for (StandardDecompositionSV sv : data) {
            sv.setClusterId(0);
            sv.setProcessed(false);
            sv.setReachabilityDistance(Double.MAX_VALUE);
            sv.setCoreDistance(Double.MAX_VALUE);
        }
        List<StandardDecompositionSV> orderedList = performOPTICS(data);
        extractClustersAdaptive(orderedList);
    }

    protected List<StandardDecompositionSV> performOPTICS(DList<StandardDecompositionSV> points) {
        List<StandardDecompositionSV> pointsList = new ArrayList<>(points);
        List<StandardDecompositionSV> orderList = DList.init(pointsList.size());

        PriorityQueue<StandardDecompositionSV> seeds = new PriorityQueue<>(
                Comparator.comparingDouble(StandardDecompositionSV::getReachabilityDistance)
        );

        for (int i = 0; i < pointsList.size(); i++) {
            StandardDecompositionSV p = pointsList.get(i);
            if (p.isProcessed()) continue;

            fillNeighborBufferUnified(pointsList, i, p);

            p.setProcessed(true);
            orderList.add(p);

            double coreDist = calculateCoreDistanceFast();
            p.setCoreDistance(coreDist);

            if (coreDist != Double.MAX_VALUE) {
                updateSeedsFast(p, coreDist, seeds);

                while (!seeds.isEmpty()) {
                    StandardDecompositionSV q = seeds.poll();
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

    private void updateSeedsFast(StandardDecompositionSV center, double centerCoreDist, PriorityQueue<StandardDecompositionSV> seeds) {
        int centerFileIndex = center.getParent().getFileIndex();
        for (int i = 0; i < neighborCount; i++) {
            StandardDecompositionSV neighbor = neighborSVsBuffer[i];
            if (!enableMergeSameSample) {
                if (centerFileIndex == neighbor.getParent().getFileIndex()) {
                    continue;
                }
            }
            if (neighbor.isProcessed()) continue;

            double dist = neighborDistsBuffer[i];
            double newReachDist = Math.max(centerCoreDist, dist);

            if (newReachDist < neighbor.getReachabilityDistance()) {
                neighbor.setReachabilityDistance(newReachDist);
                seeds.add(neighbor);
            }
        }
    }

    private void fillNeighborBufferUnified(List<StandardDecompositionSV> sortedPoints, int centerIdx, StandardDecompositionSV center) {
        neighborCount = 0;
        if (centerIdx < 0) {
            centerIdx = Collections.binarySearch(sortedPoints, center);
            if (centerIdx < 0) return;
        }

        Chromosome centerChrom = center.getCoordinate().getChromosome();
        int centerPos = center.getCoordinate().getPos();
        int centerEnd = center.getCoordinate().getEnd();
        int centerLen = center.getLength();
        SVType centerType = center.getType();
        boolean isIns = (centerType == SVType.INS);

        // 性能与准确性保障：由于 dist 至少包含 posDiff，因此 posDiff > maxEps 的点绝无可能入选。
        double limitDist = maxEps;
        int size = sortedPoints.size();

        for (int i = centerIdx; i < size; i++) {
            StandardDecompositionSV other = sortedPoints.get(i);
            if (centerChrom != other.getCoordinate().getChromosome()) break;
            int posDiff = Math.abs(other.getCoordinate().getPos() - centerPos);
            if (posDiff > limitDist) break;
            tryAddNeighbor(other, centerPos, centerEnd, centerLen, centerType, isIns, posDiff);
        }

        for (int i = centerIdx - 1; i >= 0; i--) {
            StandardDecompositionSV other = sortedPoints.get(i);
            if (centerChrom != other.getCoordinate().getChromosome()) break;
            int posDiff = Math.abs(centerPos - other.getCoordinate().getPos());
            if (posDiff > limitDist) break;
            tryAddNeighbor(other, centerPos, centerEnd, centerLen, centerType, isIns, posDiff);
        }

        if (maxNeighbors != Integer.MAX_VALUE && neighborCount > maxNeighbors) {
            sortNeighbors(0, neighborCount - 1);
            neighborCount = maxNeighbors;
        }
    }

    private void tryAddNeighbor(StandardDecompositionSV other, int centerPos, int centerEnd, int centerLen,
                                SVType centerType, boolean isIns, int posDiff) {
        double remainingBudget = maxEps - posDiff;
        if (remainingBudget < 0) return;
        if (other.getType() != centerType) return;

        if (isIns && forceSameStartEndMerge
                && other.getCoordinate().getPos() == centerPos
                && other.getCoordinate().getEnd() == centerEnd) {
            double dist = posDiff;
            if (dist <= maxEps) {
                ensureBufferCapacity(neighborCount + 1);
                neighborSVsBuffer[neighborCount] = other;
                neighborDistsBuffer[neighborCount] = dist;
                neighborCount++;
            }
            return;
        }

        if (isIns) {
            if (Math.abs(other.getLength() - centerLen) > remainingBudget) return;
        } else {
            if (Math.abs(other.getCoordinate().getEnd() - centerEnd) > remainingBudget) return;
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

    private void sortNeighbors(int left, int right) {
        if (left >= right) return;
        double pivot = neighborDistsBuffer[(left + right) / 2];
        int i = left, j = right;
        while (i <= j) {
            while (neighborDistsBuffer[i] < pivot) i++;
            while (neighborDistsBuffer[j] > pivot) j--;
            if (i <= j) {
                StandardDecompositionSV tempSV = neighborSVsBuffer[i];
                neighborSVsBuffer[i] = neighborSVsBuffer[j];
                neighborSVsBuffer[j] = tempSV;

                double tempDist = neighborDistsBuffer[i];
                neighborDistsBuffer[i] = neighborDistsBuffer[j];
                neighborDistsBuffer[j] = tempDist;
                i++;
                j--;
            }
        }
        sortNeighbors(left, j);
        sortNeighbors(i, right);
    }

    private double calculateCoreDistanceFast() {
        if (neighborCount < minPts) return Double.MAX_VALUE;
        ensureBufferCapacity(neighborCount);
        System.arraycopy(neighborDistsBuffer, 0, sortedDistBuffer, 0, neighborCount);
        Arrays.sort(sortedDistBuffer, 0, neighborCount);
        return sortedDistBuffer[minPts - 1];
    }

    private void ensureBufferCapacity(int capacity) {
        if (neighborSVsBuffer.length < capacity) {
            int newCap = capacity > neighborSVsBuffer.length * 2
                    ? capacity
                    : Math.max(capacity, neighborSVsBuffer.length * 2);
            neighborSVsBuffer = Arrays.copyOf(neighborSVsBuffer, newCap);
            neighborDistsBuffer = Arrays.copyOf(neighborDistsBuffer, newCap);
            sortedDistBuffer = Arrays.copyOf(sortedDistBuffer, newCap);
        }
    }

    protected void extractClustersAdaptive0(List<StandardDecompositionSV> orderedList) {
        int clusterId = 0;
        int currentId = -1;

        final double MAX_CLUSTER_SPAN = this.maxEps * 3.5;
        int clusterMinPos = -1, clusterMaxPos = -1;
        int clusterMinEnd = -1, clusterMaxEnd = -1;
        int clusterMinLen = -1, clusterMaxLen = -1;

        for (StandardDecompositionSV sv : orderedList) {
            double reachDist = sv.getReachabilityDistance();

            // 放宽阈值底线，极度保护高方差簇的连通性 (保 Recall)
            double dynamicThreshold = this.baseTolerance + (sv.getLength() * this.lengthToleranceRatio);
            dynamicThreshold = Math.max(dynamicThreshold, this.maxEps * 0.8);
            dynamicThreshold = Math.min(dynamicThreshold, this.maxEps);

            boolean breakCluster = false;

            if (reachDist > dynamicThreshold) {
                breakCluster = true;
            } else if (currentId != -1) {
                // 二维物理截断 (保 Precision)
                int newMinPos = Math.min(clusterMinPos, sv.getCoordinate().getPos());
                int newMaxPos = Math.max(clusterMaxPos, sv.getCoordinate().getPos());
                if ((newMaxPos - newMinPos) > MAX_CLUSTER_SPAN) breakCluster = true;
                else {
                    int newMinLen = Math.min(clusterMinLen, sv.getLength());
                    int newMaxLen = Math.max(clusterMaxLen, sv.getLength());
                    if (!forceSameStartEndMerge && (newMaxLen - newMinLen) > MAX_CLUSTER_SPAN) breakCluster = true;
                    else {
                        int newMinEnd = Math.min(clusterMinEnd, sv.getCoordinate().getEnd());
                        int newMaxEnd = Math.max(clusterMaxEnd, sv.getCoordinate().getEnd());
                        if ((newMaxEnd - newMinEnd) > MAX_CLUSTER_SPAN * 1.5) breakCluster = true;
                    }
                }
            }

            if (breakCluster) {
                if (sv.getCoreDistance() <= dynamicThreshold) {
                    clusterId++;
                    currentId = clusterId;
                    sv.setClusterId(currentId);
                    clusterMinPos = clusterMaxPos = sv.getCoordinate().getPos();
                    clusterMinEnd = clusterMaxEnd = sv.getCoordinate().getEnd();
                    clusterMinLen = clusterMaxLen = sv.getLength();
                } else {
                    sv.setClusterId(-1);
                    currentId = -1;
                }
            } else {
                if (currentId == -1) {
                    clusterId++;
                    currentId = clusterId;
                    clusterMinPos = clusterMaxPos = sv.getCoordinate().getPos();
                    clusterMinEnd = clusterMaxEnd = sv.getCoordinate().getEnd();
                    clusterMinLen = clusterMaxLen = sv.getLength();
                } else {
                    clusterMinPos = Math.min(clusterMinPos, sv.getCoordinate().getPos());
                    clusterMaxPos = Math.max(clusterMaxPos, sv.getCoordinate().getPos());
                    clusterMinEnd = Math.min(clusterMinEnd, sv.getCoordinate().getEnd());
                    clusterMaxEnd = Math.max(clusterMaxEnd, sv.getCoordinate().getEnd());
                    clusterMinLen = Math.min(clusterMinLen, sv.getLength());
                    clusterMaxLen = Math.max(clusterMaxLen, sv.getLength());
                }
                sv.setClusterId(currentId);
            }
        }
    }



    protected void extractClustersAdaptive(List<StandardDecompositionSV> orderedList) {
        int clusterId = 0;
        int currentId = -1;

        // 终极物理包络线：由 2D-Span Pruning 兜底 (3.5 * 1000 = 3500bp)
        final double MAX_CLUSTER_SPAN = this.maxEps * 3.5;
        int clusterMinPos = -1, clusterMaxPos = -1;
        int clusterMinEnd = -1, clusterMaxEnd = -1;
        int clusterMinLen = -1, clusterMaxLen = -1;

        for (StandardDecompositionSV sv : orderedList) {
            double reachDist = sv.getReachabilityDistance();

            // 1. 核心理论：基于长度的自适应阈值
            double dynamicThreshold = this.baseTolerance + (sv.getLength() * this.lengthToleranceRatio);

            // 2. 高斯长尾弹性缓冲 (Elastic Tail Buffer)
            // 为了吸收像 sigma=100 这样的高斯离散长尾，我们给定一个软下界。
            // 这个下界远小于原来的 0.8*maxEps(800)，但足以容纳长读长测序的局部断点漂移。
            double searchThreshold = Math.max(dynamicThreshold, this.baseTolerance * 4.0); // 50 * 4 = 200bp
            searchThreshold = Math.min(searchThreshold, this.maxEps); // 绝对不能超过 OPTICS 最大半径

            boolean breakCluster = false;

            // 3. 边界判定与二维物理截断
            if (reachDist > searchThreshold) {
                // 如果相邻点距离超出了弹性缓冲，认为彻底进入了真真空地带，切断！
                breakCluster = true;
            } else if (currentId != -1) {
                // 如果距离达标，必须经过 2D-Span Bounding Box 的终极审判
                int newMinPos = Math.min(clusterMinPos, sv.getCoordinate().getPos());
                int newMaxPos = Math.max(clusterMaxPos, sv.getCoordinate().getPos());
                if ((newMaxPos - newMinPos) > MAX_CLUSTER_SPAN) breakCluster = true;
                else {
                    int newMinLen = Math.min(clusterMinLen, sv.getLength());
                    int newMaxLen = Math.max(clusterMaxLen, sv.getLength());
                    if (!forceSameStartEndMerge && (newMaxLen - newMinLen) > MAX_CLUSTER_SPAN) breakCluster = true;
                    else {
                        int newMinEnd = Math.min(clusterMinEnd, sv.getCoordinate().getEnd());
                        int newMaxEnd = Math.max(clusterMaxEnd, sv.getCoordinate().getEnd());
                        // 末端坐标由于不确定性更大，容差略微放宽 (1.5倍)
                        if ((newMaxEnd - newMinEnd) > MAX_CLUSTER_SPAN * 1.5) breakCluster = true;
                    }
                }
            }

            // 4. 执行状态更新
            if (breakCluster) {
                // 如果该点自身有足够的核心密度，则它成为新簇的起点
                if (sv.getCoreDistance() <= searchThreshold) {
                    clusterId++;
                    currentId = clusterId;
                    sv.setClusterId(currentId);
                    clusterMinPos = clusterMaxPos = sv.getCoordinate().getPos();
                    clusterMinEnd = clusterMaxEnd = sv.getCoordinate().getEnd();
                    clusterMinLen = clusterMaxLen = sv.getLength();
                } else {
                    sv.setClusterId(-1); // 标记为孤立噪声
                    currentId = -1;
                }
            } else {
                if (currentId == -1) {
                    clusterId++;
                    currentId = clusterId;
                    clusterMinPos = clusterMaxPos = sv.getCoordinate().getPos();
                    clusterMinEnd = clusterMaxEnd = sv.getCoordinate().getEnd();
                    clusterMinLen = clusterMaxLen = sv.getLength();
                } else {
                    // 吸纳该点，撑开当前簇的包围盒
                    clusterMinPos = Math.min(clusterMinPos, sv.getCoordinate().getPos());
                    clusterMaxPos = Math.max(clusterMaxPos, sv.getCoordinate().getPos());
                    clusterMinEnd = Math.min(clusterMinEnd, sv.getCoordinate().getEnd());
                    clusterMaxEnd = Math.max(clusterMaxEnd, sv.getCoordinate().getEnd());
                    clusterMinLen = Math.min(clusterMinLen, sv.getLength());
                    clusterMaxLen = Math.max(clusterMaxLen, sv.getLength());
                }
                sv.setClusterId(currentId);
            }
        }
    }

    private int findExactIndex(List<StandardDecompositionSV> pointsList, StandardDecompositionSV target, int startIdx) {
        int size = pointsList.size();
        for (int i = startIdx; i < size; i++) {
            StandardDecompositionSV sv = pointsList.get(i);
            if (sv == target) return i;
            if (sv.compareTo(target) != 0) break;
        }
        for (int i = startIdx - 1; i >= 0; i--) {
            StandardDecompositionSV sv = pointsList.get(i);
            if (sv == target) return i;
            if (sv.compareTo(target) != 0) break;
        }
        return -1;
    }

    @Override
    protected boolean merge(StandardDecompositionSV var1, StandardDecompositionSV var2) {
        int id1 = var1.getClusterId();
        int id2 = var2.getClusterId();
        if (id1 <= 0 || id2 <= 0) return false;
        return id1 == id2;
    }
}