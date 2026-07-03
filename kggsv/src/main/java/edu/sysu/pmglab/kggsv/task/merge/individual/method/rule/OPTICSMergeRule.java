package edu.sysu.pmglab.kggsv.task.merge.individual.method.rule;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.genome.SVCoordinate;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.util.*;

/**
 * 高性能版 OPTICS 算法实现
 *
 * 优化特性：
 * 1. 使用 Buffer 复用替代 ArrayList 分配。
 * 2. 距离计算结果缓存，避免重复 Math.abs 运算。
 */
public class OPTICSMergeRule extends SVTypeMergeRule {

    protected final double maxEps;
    protected final int minPts;
    private static final double INS_LENGTH_WEIGHT = 1.0;

    // 动态阈值控制参数
    protected final double baseTolerance;       // 对应 30.0
    protected final double lengthToleranceRatio; // 对应 0.05


    // 【优化 1 & 2】预分配的复用 Buffer，避免千万次 ArrayList 创建
    private StandardDecompositionSV[] neighborSVsBuffer = new StandardDecompositionSV[1024];
    private double[] neighborDistsBuffer = new double[1024]; // 距离缓存
    private double[] sortedDistBuffer = new double[1024];    // 用于计算 CoreDist 的排序缓存
    private int neighborCount = 0; // 当前 Buffer 中的有效元素数

    // 默认构造器 (适合混合数据/三代数据)
    public OPTICSMergeRule() {
        // 针对三代数据的宽松策略
        // 基础容忍 50bp，允许 10% 的长度误差，最大不超过 500bp
        // double dynamicThreshold = 50.0 + (sv.getLength() * 0.10);
        // 针对二代数据的严格策略
        // double dynamicThreshold = 10.0 + (sv.getLength() * 0.01);
        this(500.0, 2, 30, 0.05);

    }

    // 全参数构造器
    public OPTICSMergeRule(double maxEps, int minPts, double baseTolerance, double lengthToleranceRatio) {
        this.maxEps = maxEps;
        this.minPts = minPts;
        this.baseTolerance = baseTolerance;
        this.lengthToleranceRatio = lengthToleranceRatio;
    }

    @Override
    public void init(DList<StandardDecompositionSV> svs) {
        super.init(svs);

        // 1. 数据准备
        if (svs.isEmpty()) return;
        for (StandardDecompositionSV sv : svs) {
            sv.setClusterId(0);
            sv.setProcessed(false);
            sv.setReachabilityDistance(Double.MAX_VALUE);
            sv.setCoreDistance(Double.MAX_VALUE);
        }

        // 2. 执行 OPTICS
        List<StandardDecompositionSV> orderedList = performOPTICS(svs);

        // 3. 提取聚类
        extractClustersAdaptive(orderedList);

        // 4. 重排回写
        orderedList.sort((o1, o2) -> {
            int id1 = o1.getClusterId();
            int id2 = o2.getClusterId();
            if (id1 != id2) return Integer.compare(id1, id2);
            return o1.compareTo(o2);
        });

        svs.clear();
        svs.addAll(orderedList);
    }

    /**
     * 【新增方法】公开的执行入口，用于并行任务中在新实例上调用
     * 不涉及 DList 操作，只处理 List
     */
    public void run(DList<StandardDecompositionSV> data) {
        // 1. 初始化状态
        for (StandardDecompositionSV sv : data) {
            sv.setClusterId(0);
            sv.setProcessed(false);
            sv.setReachabilityDistance(Double.MAX_VALUE);
            sv.setCoreDistance(Double.MAX_VALUE);
        }

        // 2. 执行 OPTICS
        List<StandardDecompositionSV> orderedList = performOPTICS(data);

        // 3. 提取聚类
        extractClustersAdaptive(orderedList);

        // 并行版不需要在此处重排回写，只需要对象上的 ClusterID 被更新即可
    }

    protected List<StandardDecompositionSV> performOPTICS(DList<StandardDecompositionSV> points) {
        // 【关键修复】将 DList 转换为 ArrayList 以支持高效的随机访问
        // Collections.binarySearch 和多次 get() 操作需要 RandomAccess 接口
        List<StandardDecompositionSV> pointsList = new ArrayList<>(points);

        List<StandardDecompositionSV> orderList = DList.init(pointsList.size());

        // 优先队列，按 Reachability Distance 排序 (最小堆)
        PriorityQueue<StandardDecompositionSV> seeds = new PriorityQueue<>(
                Comparator.comparingDouble(StandardDecompositionSV::getReachabilityDistance)
        );

        for (int i = 0; i < pointsList.size(); i++) {
            StandardDecompositionSV p = pointsList.get(i);

            if (p.isProcessed()) continue;

            // 【优化 1】填充 Buffer，同时计算距离
            fillNeighborBuffer(pointsList, i, p);

            p.setProcessed(true);
            orderList.add(p);

            // 【优化 3】基于缓存的距离快速计算 CoreDistance
            double coreDist = calculateCoreDistanceFast();
            p.setCoreDistance(coreDist);

            if (coreDist != Double.MAX_VALUE) {
                // 【优化 1】updateSeeds 直接读取 Buffer 中的距离，不再重新计算
                updateSeedsFast(p, coreDist, seeds);

                while (!seeds.isEmpty()) {
                    StandardDecompositionSV q = seeds.poll();

                    // PriorityQueue 不支持更新 Key，所以使用 Lazy Deletion 策略
                    if (q.isProcessed()) continue;

                    // 1. 二分查找找到 q 的大概位置 (基于坐标 compareTo)
                    // 使用 ArrayList 以支持高效的 binarySearch
                    int qIdx = Collections.binarySearch(pointsList, q);

                    // 2. [关键修正] 解决多 SV 坐标重叠导致的索引不准确问题
                    // binarySearch 可能返回多个相同坐标元素中的任意一个
                    // 必须确保找到的 pointsList.get(qIdx) == q (引用相同)
                    if (qIdx >= 0) {
                        if (pointsList.get(qIdx) != q) {
                            // 当前索引不是 q，需要查找正确的引用
                            // 优化：先向后查找（通常更可能），再向前查找
                            qIdx = findExactIndex(pointsList, q, qIdx);
                        }
                    }

                    if (qIdx < 0) {
                        // 异常情况兜底：如果找不到索引，标记已处理并跳过扩展
                        q.setProcessed(true);
                        orderList.add(q);
                        continue;
                    }

                    // 3. 扩展 q 的邻居
                    // 复用同一个 Buffer，覆盖旧数据
                    fillNeighborBuffer(pointsList, qIdx, q);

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
     * 【核心优化方法】
     * 替代原本的 regionQuery。
     * 直接将邻居填充到成员变量 Buffer 中，并同步记录距离。
     * 保持内联实现以避免方法调用开销。
     */
    private void fillNeighborBuffer(List<StandardDecompositionSV> sortedPoints, int centerIdx, StandardDecompositionSV center) {
        neighborCount = 0;
        int startIdx = (centerIdx == -1) ? 0 : centerIdx;
        Object centerChrom = center.getCoordinate().getChromosome();

        // 提前获取 center 的关键属性，避免循环内重复调用 getter
        int centerPos = center.getCoordinate().getPos();
        int centerEnd = center.getCoordinate().getEnd(); // 对 INS 可能是 pos+1
        int centerLen = center.getLength();
        SVType centerType = center.getType();
        boolean isIns = (centerType == SVType.INS);

        // 预计算最大物理距离限制 (2 * maxEps)
        double limitDist = maxEps * 2;

        // 1. Backward
        for (int i = startIdx; i < sortedPoints.size(); i++) {
            StandardDecompositionSV other = sortedPoints.get(i);

            // 染色体检查 (假设 sortedPoints 已按染色体排序，且 Chromosome 对象引用相同)
            if (centerChrom != other.getCoordinate().getChromosome()) break;

            // Start Position 快速剪枝
            int posDiff = Math.abs(other.getCoordinate().getPos() - centerPos);
            if (posDiff > limitDist) break; // 超出范围，因为是排序的，后面都不可能了

            // 【新增优化】End/Length 快速剪枝 (廉价过滤)
            double remainingBudget = maxEps - posDiff;
            if (remainingBudget < 0) continue; // 理论上 posDiff > maxEps 已经可以 continue 了，但为了保险

            // 根据类型进行二级剪枝
            if (other.getType() != centerType) continue; // 类型不同直接跳过

            if (isIns) {
                // 对于 INS，距离 = PosDiff + |LenDiff|
                // 所以要求 |LenDiff| <= remainingBudget
                if (Math.abs(other.getLength() - centerLen) > remainingBudget) continue;
            } else {
                // 对于 DEL/INV 等，距离 = PosDiff + |EndDiff|
                // 所以要求 |EndDiff| <= remainingBudget
                if (Math.abs(other.getCoordinate().getEnd() - centerEnd) > remainingBudget) continue;
            }

            // 只有通过了上述所有廉价检查，才进行最终的距离计算 (其实此时几乎肯定满足了)
            // 但为了保留 INS_LENGTH_WEIGHT 等细节，还是调一下或者直接计算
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

        // 2. Forward (逻辑同上，方向相反)
        for (int i = startIdx - 1; i >= 0; i--) {
            StandardDecompositionSV other = sortedPoints.get(i);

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
     * 【优化方法】
     * 直接在 neighborDistsBuffer 上操作，无需对象交互
     */
    private double calculateCoreDistanceFast() {
        if (neighborCount < minPts) return Double.MAX_VALUE;

        // 我们不能直接对 neighborDistsBuffer 排序，因为那会破坏它与 SVBuffer 的对应关系
        // 所以复制一份到 sortedDistBuffer
        ensureBufferCapacity(neighborCount); // 确保 sortedBuffer 也够大
        System.arraycopy(neighborDistsBuffer, 0, sortedDistBuffer, 0, neighborCount);

        // 对原始 double 数组排序，非常快
        Arrays.sort(sortedDistBuffer, 0, neighborCount);

        return sortedDistBuffer[minPts - 1];
    }

    /**
     * 【优化方法】
     * 利用缓存的距离更新种子
     */
    private void updateSeedsFast(StandardDecompositionSV center,
                                 double centerCoreDist,
                                 PriorityQueue<StandardDecompositionSV> seeds) {

        for (int i = 0; i < neighborCount; i++) {
            StandardDecompositionSV neighbor = neighborSVsBuffer[i];
            if (neighbor.isProcessed()) continue;

            // 直接读取缓存距离，省去了 calculateDistance 的开销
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
            int newCap = Math.max(capacity, neighborSVsBuffer.length * 2);
            // 扩容所有相关 Buffer
            neighborSVsBuffer = Arrays.copyOf(neighborSVsBuffer, newCap);
            neighborDistsBuffer = Arrays.copyOf(neighborDistsBuffer, newCap);
            sortedDistBuffer = Arrays.copyOf(sortedDistBuffer, newCap);
        }
    }

    // --- 提取与合并逻辑保持不变 ---
    protected void extractClustersAdaptive(List<StandardDecompositionSV> orderedList) {
        int clusterId = 0;
        int currentId = -1;

        for (StandardDecompositionSV sv : orderedList) {
            double reachDist = sv.getReachabilityDistance();

            double dynamicThreshold = this.baseTolerance + (sv.getLength() * this.lengthToleranceRatio);
            if (dynamicThreshold > 500.0) dynamicThreshold = 500.0; // 封顶，防止超长 SV 吞噬一切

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

    /**
     * 【优化】在 binarySearch 结果附近查找精确的索引（引用匹配）
     */
    private int findExactIndex(List<StandardDecompositionSV> pointsList, StandardDecompositionSV target, int startIdx) {
        int size = pointsList.size();

        // 先向后查找
        for (int i = startIdx; i < size; i++) {
            StandardDecompositionSV sv = pointsList.get(i);
            if (sv == target) {
                return i; // 找到精确匹配
            }
            if (sv.compareTo(target) != 0) {
                break; // 已经超出相同坐标的范围
            }
        }

        // 向后没找到，向前查找
        for (int i = startIdx - 1; i >= 0; i--) {
            StandardDecompositionSV sv = pointsList.get(i);
            if (sv == target) {
                return i; // 找到精确匹配
            }
            if (sv.compareTo(target) != 0) {
                break; // 已经超出相同坐标的范围
            }
        }

        // 极罕见情况：找不到精确匹配
        return -1;
    }

    @Override
    protected boolean merge(StandardDecompositionSV var1, StandardDecompositionSV var2) {
        int id1 = var1.getClusterId();
        int id2 = var2.getClusterId();
        if (id1 <= 0 || id2 <= 0) return false;
        return id1 == id2;
    }

    private double calculateDistance(StandardDecompositionSV sv1, StandardDecompositionSV sv2) {
        if (sv1.getType() != sv2.getType()) return Double.MAX_VALUE;
        SVCoordinate c1 = sv1.getCoordinate();
        SVCoordinate c2 = sv2.getCoordinate();
        if (!c1.getChromosome().equals(c2.getChromosome())) return Double.MAX_VALUE;

        if (sv1.getType() == SVType.INS) {
            return Math.abs(c1.getPos() - c2.getPos()) + Math.abs(sv1.getLength() - sv2.getLength()) * INS_LENGTH_WEIGHT;
        }
        return Math.abs(c1.getPos() - c2.getPos()) + Math.abs(c1.getEnd() - c2.getEnd());
    }
}