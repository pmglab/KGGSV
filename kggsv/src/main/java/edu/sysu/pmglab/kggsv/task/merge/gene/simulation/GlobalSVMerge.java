package edu.sysu.pmglab.kggsv.task.merge.gene.simulation;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.merge.method.TwoSSVMerger;
import edu.sysu.pmglab.sdfa.merge.output.MultiSSVOutputter;
import gnu.trove.map.hash.TIntObjectHashMap;

/**
 * @author Wenjie Peng
 * @create 2025-08-26 18:50
 * @description
 */
public class GlobalSVMerge {
    int sampleSize;
    ByteStream cache;
    TIntObjectHashMap<DList<StandardDecompositionSV>> typeSDSVListMap = new TIntObjectHashMap<>();

    public GlobalSVMerge(DList<StandardDecompositionSV> sdsvList, ByteStream cache, int sampleSize) {
        for (int i = 0; i < sdsvList.size(); i++) {
            StandardDecompositionSV sdsv = sdsvList.get(i);
            SVType type = sdsv.getType();
            DList<StandardDecompositionSV> cacheSDSVList;
            if (typeSDSVListMap.containsKey(type.getIndex())) {
                cacheSDSVList = typeSDSVListMap.get(type.getIndex());
            } else {
                cacheSDSVList = DList.init();
                typeSDSVListMap.put(type.getIndex(), cacheSDSVList);
            }
            cacheSDSVList.add(sdsv);
        }
        int[] typeIndexes = typeSDSVListMap.keys();
        for (int i = 0; i < typeIndexes.length; i++) {
            int k = typeIndexes[i];
            DList<StandardDecompositionSV> v = typeSDSVListMap.get(k);
            if (v != null && !v.isEmpty()) {
                v.sort(StandardDecompositionSV::compareTo);
            }
        }
        this.cache = cache;
        this.sampleSize = sampleSize;
        MultiSSVOutputter.initSupportRecords(sampleSize);
    }


    public void merge() {
        int[] typeIndexes = typeSDSVListMap.keys();
        for (int i = 0; i < typeIndexes.length; i++) {
            int typeIndex = typeIndexes[i];
            SVType type = SVType.getByIndex(typeIndex);

            TwoSSVMerger mergeMethod = TwoSSVMerger.getByDefault(type.getName());
            MultiSSVOutputter multiOutputter = MultiSSVOutputter.getByDefault(type.getName());
            multiOutputter.initCacheGenotypes(sampleSize);

            DList<StandardDecompositionSV> v = typeSDSVListMap.get(typeIndex);
            if (v == null || v.isEmpty()) {
                continue;
            }
            while (!v.isEmpty()) {
                DList<StandardDecompositionSV> mergedSVList = DList.init();
                StandardDecompositionSV first = v.get(0);
                int index = 1;
                while (true) {
                    if (v.size() > index) {
                        boolean canMerge = mergeMethod.merge(first, v.get(index));
                        if (canMerge) {
                            index++;
                            continue;
                        }
                    }
                    break;
                }
                mergedSVList.addAll(v.popFirst(index, true));
                ByteStream tmpCache = new ByteStream();
                multiOutputter.output(mergedSVList, tmpCache);
                cache.write(tmpCache.asBytes(false));
                cache.write(Constant.NEWLINE);
                mergedSVList.clear();
            }
        }
        typeSDSVListMap.clear();
    }
}
