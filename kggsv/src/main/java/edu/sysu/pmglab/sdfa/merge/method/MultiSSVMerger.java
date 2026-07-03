package edu.sysu.pmglab.sdfa.merge.method;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.util.HashMap;

/**
 * @author Wenjie Peng
 * @create 2024-10-07 02:05
 * @description
 */
public interface MultiSSVMerger {

    HashMap<String, MultiSSVMerger> multiSSVMergerCache = new HashMap<>();
    MultiSSVMerger DEFAULT_MULTI_ORDER_SSV_MERGER = (curr, canBeMergedSDSVList) -> {
        TwoSSVMerger twoSsvMerger = TwoSSVMerger.getByDefault(curr.getType().getName());
        return twoSsvMerger.merge(curr, canBeMergedSDSVList.get(0));
    };

    boolean merge(StandardDecompositionSV curr, DList<StandardDecompositionSV> canBeMergedSDSVList);

    static boolean add(String nameOfMerger, MultiSSVMerger merger) {
        MultiSSVMerger multiSSVMerger = multiSSVMergerCache.get(nameOfMerger);
        if (multiSSVMerger == null) {
            multiSSVMergerCache.put(nameOfMerger, merger);
            return true;
        } else {
            return false;
        }
    }

    static MultiSSVMerger getByDefault(String nameOfMerger) {
        return multiSSVMergerCache.getOrDefault(nameOfMerger, DEFAULT_MULTI_ORDER_SSV_MERGER);
    }
}

