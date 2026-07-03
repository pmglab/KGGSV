package edu.sysu.pmglab.kggsv.task.merge.individual.method.rule;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.util.Iterator;

/**
 * @author Wenjie Peng
 * @create 2025-11-17 14:31
 * @description
 */
public abstract class SVTypeMergeRule implements Iterator<DList<StandardDecompositionSV>> {

    DList<StandardDecompositionSV> svs;

    // 每次 next 返回的缓冲区
    DList<StandardDecompositionSV> canBeMergedSVs = DList.init();

    public void init(DList<StandardDecompositionSV> svs) {
        // 排序是必要的，因为 merge 通常依赖于有序性
        svs.sort(StandardDecompositionSV::compareTo);
        this.svs = svs;
        // 不再需要 hook = 0
    }

    protected abstract boolean merge(StandardDecompositionSV var1, StandardDecompositionSV var2);

    @Override
    public final boolean hasNext() {
        // 只要列表不为空且有元素，就可以继续处理
        return svs != null && !svs.isEmpty();
    }

    @Override
    public DList<StandardDecompositionSV> next() {
        canBeMergedSVs.clear();

        // 1. 弹出当前的第一个元素作为基准 (Seed)
        // 这里的逻辑是：既然调用了 next，说明 hasNext 为 true，所以 size > 0
        StandardDecompositionSV hookedSDSV = svs.popFirst();
        canBeMergedSVs.add(hookedSDSV);

        // 2. 循环检查剩余列表的头部元素
        while (!svs.isEmpty()) {
            // 获取当前新的头部元素进行判断（先不要弹出，确认能合并后再弹出）
            // 假设你的 List 有 get 或 get 方法
            StandardDecompositionSV curr = svs.get(0);

            // 使用基准元素 (hookedSDSV) 与当前头部元素 (curr) 进行比较
            if (merge(curr, hookedSDSV)) {
                // 如果可以合并，从源列表中移除并加入结果集
                svs.popFirst();
                canBeMergedSVs.add(curr);
            } else {
                // 如果不能合并，说明当前组结束，curr 保留作为下一组的基准
                break;
            }
        }

        return canBeMergedSVs;
    }
}