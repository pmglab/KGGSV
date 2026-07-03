package edu.sysu.pmglab.kggsv.task.merge.individual.method.rule;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.genome.SVCoordinate;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.kggsv.setting.command.merge.sv.FixedThresholdMerge;

import java.util.BitSet;

/**
 * @author Wenjie Peng
 * @create 2025-11-17 14:33
 * @description
 */
public class FixedThresholdSVMergeRule extends SVTypeMergeRule {
    BitSet idRecord = new BitSet();
    boolean enableMergeSameSample = FixedThresholdMerge.enableMergeSameSample();

    /**
     * 默认按照位置进行合并
     *
     * @param var1 SV1
     * @param var2 SV2
     * @return
     */
    @Override
    protected boolean merge(StandardDecompositionSV var1, StandardDecompositionSV var2) {
        int distance = FixedThresholdMerge.getMergedDistance();
        SVCoordinate coordinate1 = var1.getCoordinate();
        SVCoordinate coordinate2 = var2.getCoordinate();
        return Math.abs(coordinate1.getPos() - coordinate2.getPos()) <= distance &&
                Math.abs(coordinate1.getEnd() - coordinate2.getEnd()) <= distance;
    }

    @Override
    public DList<StandardDecompositionSV> next() {
        canBeMergedSVs.clear();
        if(!enableMergeSameSample) idRecord.clear();
        // 1. 弹出当前的第一个元素作为基准 (Seed)
        // 这里的逻辑是：既然调用了 next，说明 hasNext 为 true，所以 size > 0
        StandardDecompositionSV hookedSDSV = svs.popFirst();
        canBeMergedSVs.add(hookedSDSV);

        // 2. 循环检查剩余列表的头部元素
        int fileIndex = -1;
        while (!svs.isEmpty()) {
            // 获取当前新的头部元素进行判断（先不要弹出，确认能合并后再弹出）
            // 假设你的 List 有 get 或 get 方法
            StandardDecompositionSV curr = svs.get(0);
            if (!enableMergeSameSample) {
                fileIndex = curr.getParent().getFileIndex();
                if (idRecord.get(fileIndex)) {
                    // 来源于同个样本的SV不合并
                    break;
                }
            }
            // 使用基准元素 (hookedSDSV) 与当前头部元素 (curr) 进行比较
            if (merge(curr, hookedSDSV)) {
                // 如果可以合并，从源列表中移除并加入结果集
                svs.popFirst();
                canBeMergedSVs.add(curr);
                if(!enableMergeSameSample) idRecord.set(fileIndex);
            } else {
                // 如果不能合并，说明当前组结束，curr 保留作为下一组的基准
                break;
            }
        }

        return canBeMergedSVs;
    }

}
