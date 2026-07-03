package edu.sysu.pmglab.sdfa.merge.method;

import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.genome.SV;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.util.HashMap;

/**
 * @author Wenjie Peng
 * @create 2024-09-26 00:33
 * @description
 */
public interface TwoCSVMerger {
    int CSV_COORDINATE_DEFAULT_BIAS = 1000;
    HashMap<String, TwoCSVMerger> complexSVMergeCache = new HashMap<>();

    TwoCSVMerger DEFAULT_CSV_MERGER = (var1, var2) -> {
        DList<StandardDecompositionSV> svs1 = var1.getStandardDecompositionSVList();
        DList<StandardDecompositionSV> svs2 = var2.getStandardDecompositionSVList();
        int size1 = svs1.size();
        int size2 = svs2.size();
        if (size1 != size2) {
            return false;
        }
        boolean merge;
        for (int i = 0; i < size1; i++) {
            StandardDecompositionSV sdsv1 = svs1.get(i);
            StandardDecompositionSV sdsv2 = svs2.get(i);
            if (sdsv1.getType() != sdsv2.getType()){
                return false;
            }
            if (sdsv1.getCoordinate().getChromosome() != sdsv2.getCoordinate().getChromosome()) {
                return false;
            }
            IntInterval coordinate1 = sdsv1.getCoordinate().getCoordinateInterval();
            IntInterval coordinate2 = sdsv2.getCoordinate().getCoordinateInterval();
            merge = Math.abs(coordinate1.start() - coordinate2.start()) <= CSV_COORDINATE_DEFAULT_BIAS &&
                    Math.abs(coordinate1.end() - coordinate2.end()) <= CSV_COORDINATE_DEFAULT_BIAS;
            if (!merge) {
                return false;
            }
        }
        return true;
    };

    boolean merge(SV var1, SV var2);

    static void addCSVMerge(String name, TwoCSVMerger twoCsvMerger) {
        complexSVMergeCache.put(name, twoCsvMerger);
    }

    static TwoCSVMerger getByDefault(String nameOfCSVType) {
        if (nameOfCSVType ==  null){
            return DEFAULT_CSV_MERGER;
        }
        TwoCSVMerger twoCsvMerger = complexSVMergeCache.get(nameOfCSVType);
        return twoCsvMerger == null ? DEFAULT_CSV_MERGER : twoCsvMerger;
    }
}
