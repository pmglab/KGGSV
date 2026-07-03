package edu.sysu.pmglab.kggsv.task.merge.individual.method.rule;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.util.*;

/**
 * 基于模拟 SV 的系统性评估类。
 * <p>
 * 使用正态分布（可调方差）模拟具有不确定边界的 SV，
 * 对比 CollapsedForkJoinLimitNeighborOPTICSMergeRule 与 FixedThresholdSVMergeRule
 * 在 SV 合并任务上的 Precision / Recall。
 *
 * 说明：
 * 1. 这是一个独立可运行的测试类（包含 main），不依赖 JUnit。
 * 2. 不区分 SV 类型，这里统一使用 DEL 类型与同一条染色体，只考察位置 / 长度扰动带来的边界不确定性。
 * 3. 通过成对比较的方式计算 Precision / Recall：同一真实事件内的所有 SV 组合视为“正样本对”。
 */
public class CollapsedForkJoinLimitNeighborOPTICSMergeRuleTest {

    /**
     * 每个模拟 SV 的元信息，用于生成真值簇与评估。
     */
    private static class SimulatedSV {
        final StandardDecompositionSV sv;
        final int trueClusterId;
        final int globalIndex;

        SimulatedSV(StandardDecompositionSV sv, int trueClusterId, int globalIndex) {
            this.sv = sv;
            this.trueClusterId = trueClusterId;
            this.globalIndex = globalIndex;
        }
    }

    public static void main(String[] args) {
        CollapsedForkJoinLimitNeighborOPTICSMergeRuleTest test = new CollapsedForkJoinLimitNeighborOPTICSMergeRuleTest();
        test.run();
    }

    /**
     * 顶层入口：在多组方差参数下，对两个合并规则进行对比评估。
     */
    public void run() {
        //numClusters 从 100 增加到 1000,改变了「事件在同一条染色体上的空间分布密度」
        int numClusters = 500;          // 真实事件个数
        int svPerCluster = 50;           // 每个事件的观测 SV 数量
        int repeats = 3;                // 每个参数配置重复次数，平滑随机性

        double[] sigmaPosList = {10, 50,150};   // 位置扰动标准差
        double[] sigmaLenList = {15, 70,200};   // 长度扰动标准差

        System.out.println("=== CollapsedForkJoinLimitNeighborOPTICSMergeRule vs FixedThresholdSVMergeRule ===");
        System.out.println("真实簇数=" + numClusters + ", 每簇 SV 数=" + svPerCluster + ", 重复次数=" + repeats);
        System.out.println();

        for (double sigmaPos : sigmaPosList) {
            for (double sigmaLen : sigmaLenList) {
                runOneSetting(numClusters, svPerCluster, sigmaPos, sigmaLen, repeats);
            }
        }
    }

    private void runOneSetting(int numClusters,
                               int svPerCluster,
                               double sigmaPos,
                               double sigmaLen,
                               int repeats) {
        Random random = new Random(2026L);

        double collapsedPrecisionSum = 0.0;
        double collapsedRecallSum = 0.0;
        double fixedPrecisionSum = 0.0;
        double fixedRecallSum = 0.0;

        for (int r = 0; r < repeats; r++) {
            List<SimulatedSV> simulated = simulateSVs(numClusters, svPerCluster, sigmaPos, sigmaLen, random);

            // 构建真值对集（同一 trueClusterId 的所有无序对）
            Set<Long> truthPairs = buildTruthPairs(simulated);

            // 准备两份数据副本，避免规则在同一列表上互相影响
            DList<StandardDecompositionSV> dataForCollapsed = DList.init(simulated.size());
            DList<StandardDecompositionSV> dataForFixed = DList.init(simulated.size());
            for (SimulatedSV s : simulated) {
                dataForCollapsed.add(s.sv);
                dataForFixed.add(s.sv);
            }

            // 评估 CollapsedForkJoinLimitNeighborOPTICSMergeRule
            CollapsedForkJoinLimitNeighborOPTICSMergeRule collapsedRule =
                    new CollapsedForkJoinLimitNeighborOPTICSMergeRule(
                            /* maxEps */ 1000,
                            /* minPts */ 2,
                            /* baseTolerance */ 50,
                            /* lengthToleranceRatio */ 0.05,
                            /* maxNeighbors */ 10000,
                            /* collapseDist */ 1,
                            /* enableMergeSameSample */ false,
                            /* threadNum */ Runtime.getRuntime().availableProcessors()
                    );
            Metrics collapsedMetrics = evaluateRule(collapsedRule, dataForCollapsed, simulated, truthPairs);
            collapsedPrecisionSum += collapsedMetrics.precision;
            collapsedRecallSum += collapsedMetrics.recall;

            // 评估 FixedThresholdSVMergeRule
            FixedThresholdSVMergeRule fixedRule = new FixedThresholdSVMergeRule();
            Metrics fixedMetrics = evaluateRule(fixedRule, dataForFixed, simulated, truthPairs);
            fixedPrecisionSum += fixedMetrics.precision;
            fixedRecallSum += fixedMetrics.recall;
        }

        double collapsedPrecisionAvg = collapsedPrecisionSum / repeats;
        double collapsedRecallAvg = collapsedRecallSum / repeats;
        double fixedPrecisionAvg = fixedPrecisionSum / repeats;
        double fixedRecallAvg = fixedRecallSum / repeats;




        System.out.println("方差设置: sigmaPos=" + sigmaPos + ", sigmaLen=" + sigmaLen);

// 计算 CollapsedForkJoin 的 F1 值
        double collapsedF1 = (collapsedPrecisionAvg + collapsedRecallAvg) == 0
                ? 0
                : 2 * collapsedPrecisionAvg * collapsedRecallAvg / (collapsedPrecisionAvg + collapsedRecallAvg);
        System.out.printf(Locale.US,
                "  CollapsedForkJoin: Precision=%.4f, Recall=%.4f, F1=%.4f%n",
                collapsedPrecisionAvg, collapsedRecallAvg, collapsedF1);

// 计算 FixedThreshold 的 F1 值
        double fixedF1 = (fixedPrecisionAvg + fixedRecallAvg) == 0
                ? 0
                : 2 * fixedPrecisionAvg * fixedRecallAvg / (fixedPrecisionAvg + fixedRecallAvg);
        System.out.printf(Locale.US,
                "  FixedThreshold   : Precision=%.4f, Recall=%.4f, F1=%.4f%n",
                fixedPrecisionAvg, fixedRecallAvg, fixedF1);


        System.out.println();
    }

    /**
     * 使用正态分布模拟一组 SV。
     *
     * @param numClusters   真实事件个数
     * @param svPerCluster  每个事件内包含的 SV 数
     * @param sigmaPos      起始位点扰动的标准差
     * @param sigmaLen      长度扰动的标准差
     */
    private List<SimulatedSV> simulateSVs(int numClusters,
                                          int svPerCluster,
                                          double sigmaPos,
                                          double sigmaLen,
                                          Random random) {
        List<SimulatedSV> res = new ArrayList<>(numClusters * svPerCluster);
        int globalIndex = 0;

        for (int clusterId = 0; clusterId < numClusters; clusterId++) {
            // 为每个真实事件随机生成一个基础位置和基础长度
            int basePos = 1000 + random.nextInt(1_000_000);
            int baseLen = 50 + random.nextInt(10_000);

            // System.out.println("basePos=" + basePos + ", baseLen=" + baseLen);
            for (int i = 0; i < svPerCluster; i++) {
                int noisyPos = (int) Math.round(basePos + random.nextGaussian() * sigmaPos);
                int noisyLen = (int) Math.round(baseLen + random.nextGaussian() * sigmaLen);
                if (noisyLen < 10) {
                    noisyLen = 10;
                }
                if (noisyPos < 1) {
                    noisyPos = 1;
                }
                int noisyEnd = noisyPos + noisyLen;

                // 这里统一用 DEL 类型，不在测试中区分 SV 类型
                StandardDecompositionSV sv = new StandardDecompositionSV("chr1", SVType.DEL, noisyPos, noisyEnd);
                sv.setLength(noisyLen);
                // 为不同“样本”设置 fileIndex，便于 enableMergeSameSample 逻辑（此处仅为完整性）
                sv.setFileIndex(i);

                res.add(new SimulatedSV(sv, clusterId, globalIndex));
                globalIndex++;
            }
        }

        return res;
    }

    /**
     * 构建“真值对”集合：同一真实簇内的所有无序 SV 对。
     */
    private Set<Long> buildTruthPairs(List<SimulatedSV> svs) {
        Map<Integer, List<Integer>> clusterToIndices = new HashMap<>();
        for (SimulatedSV s : svs) {
            clusterToIndices.computeIfAbsent(s.trueClusterId, k -> new ArrayList<>()).add(s.globalIndex);
        }

        Set<Long> pairs = new HashSet<>();
        for (List<Integer> indices : clusterToIndices.values()) {
            int size = indices.size();
            for (int i = 0; i < size; i++) {
                for (int j = i + 1; j < size; j++) {
                    int a = indices.get(i);
                    int b = indices.get(j);
                    pairs.add(pairKey(a, b));
                }
            }
        }
        return pairs;
    }

    /**
     * 将 (i, j)（i < j）编码为一个 long，用于在 Set 中存储无序对。
     */
    private long pairKey(int i, int j) {
        if (i > j) {
            int tmp = i;
            i = j;
            j = tmp;
        }
        return (((long) i) << 32) | (j & 0xffffffffL);
    }

    /**
     * 对一个 SVTypeMergeRule 实例进行评估，返回 Precision / Recall 指标。
     */
    private Metrics evaluateRule(SVTypeMergeRule rule,
                                 DList<StandardDecompositionSV> data,
                                 List<SimulatedSV> simulated,
                                 Set<Long> truthPairs) {
        // 建立 StandardDecompositionSV -> 全局索引 的映射，用 IdentityHashMap 保持对象身份
        IdentityHashMap<StandardDecompositionSV, Integer> indexMap = new IdentityHashMap<>();
        for (SimulatedSV s : simulated) {
            indexMap.put(s.sv, s.globalIndex);
        }

        // 运行初始化（内部会进行排序 / 聚类等）
        rule.init(data);

        // 收集预测的“合并对”：同一 next() 返回列表中的所有成对组合
        Set<Long> predictedPairs = new HashSet<>();
        while (rule.hasNext()) {
            DList<StandardDecompositionSV> group = rule.next();
            int size = group.size();
            if (size <= 1) {
                continue;
            }
            for (int i = 0; i < size; i++) {
                StandardDecompositionSV a = group.get(i);
                Integer ia = indexMap.get(a);
                if (ia == null) {
                    continue;
                }
                for (int j = i + 1; j < size; j++) {
                    StandardDecompositionSV b = group.get(j);
                    Integer ib = indexMap.get(b);
                    if (ib == null) {
                        continue;
                    }
                    predictedPairs.add(pairKey(ia, ib));
                }
            }
        }

        // 计算 Precision / Recall
        int tp = 0;
        int fp = 0;
        for (Long p : predictedPairs) {
            if (truthPairs.contains(p)) {
                tp++;
            } else {
                fp++;
            }
        }

        int fn = 0;
        for (Long t : truthPairs) {
            if (!predictedPairs.contains(t)) {
                fn++;
            }
        }

        double precision = tp + fp == 0 ? 1.0 : (tp * 1.0) / (tp + fp);
        double recall = tp + fn == 0 ? 1.0 : (tp * 1.0) / (tp + fn);

        return new Metrics(precision, recall);
    }

    private static class Metrics {
        final double precision;
        final double recall;

        Metrics(double precision, double recall) {
            this.precision = precision;
            this.recall = recall;
        }
    }
}

