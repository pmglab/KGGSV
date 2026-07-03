package edu.sysu.pmglab.sdfa.merge.manner;

import edu.sysu.pmglab.container.list.DList;
import gnu.trove.set.hash.TIntHashSet;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.merge.method.MultiSSVMerger;

/**
 * @author Wenjie Peng
 * @create 2024-10-04 19:57
 * @description
 */
public class SSVTypeMerger {
    final int typeIndex;
    final String nameOfType;
    TIntHashSet existFileIDSet;
    DList<StandardDecompositionSV> ssvList;

    private DList<StandardDecompositionSV> popSSVList = DList.init();

    public SSVTypeMerger(SVType svType) {
        this.ssvList = DList.init();
        this.typeIndex = svType.getIndex();
        this.nameOfType = svType.getName();
        this.existFileIDSet = new TIntHashSet();
    }

    public void clear() {
        ssvList.clear();
        existFileIDSet.clear();
    }

    public DList<StandardDecompositionSV> merge(StandardDecompositionSV sdsv) {
        if (ssvList.isEmpty()) {
            ssvList.add(sdsv);
            return null;
        }
        MultiSSVMerger merger = MultiSSVMerger.getByDefault(nameOfType);
        boolean merge = merger.merge(sdsv, ssvList);
        if (merge) {
            ssvList.add(sdsv);
            return null;
        } else {
            int size = ssvList.size();
            for (int i = 0; i < size; i++) {
                popSSVList.add(ssvList.popFirst());
            }
            ssvList.add(sdsv);
            return popSSVList;
        }
    }

    public DList<StandardDecompositionSV> getSSVList() {
        return ssvList;
    }
}
