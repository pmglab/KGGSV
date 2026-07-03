package edu.sysu.pmglab.kggsv.task.merge.individual.index.bin;

import edu.sysu.pmglab.container.list.DList;

/**
 * @author Wenjie Peng
 * @create 2025-10-30 22:49
 * @description
 */
public class ChromosomeBin {
    DList<CoordinateBin> bins = DList.init();

    public void add(CoordinateBin coordinateBin) {
        bins.add(coordinateBin);
    }

    public int size() {
        return bins.size();
    }

    public CoordinateBin popFirst() {
        if (bins == null || bins.isEmpty()) {
            return null;
        }
        return bins.popFirst();
    }


    public void insertFirst(CoordinateBin coordinateBin){
        int size = bins.size();
        bins.add(coordinateBin);
        for (int i = 0; i < size; i++) {
            bins.add(bins.popFirst());
        }
    }

    public CoordinateBin peek(int index){
        return bins.get(index);
    }
}
