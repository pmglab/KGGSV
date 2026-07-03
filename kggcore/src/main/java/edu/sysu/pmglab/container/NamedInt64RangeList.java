package edu.sysu.pmglab.container;


import edu.sysu.pmglab.container.rangelist.Int64RangeList;
import gnu.trove.iterator.TLongIterator;

public class NamedInt64RangeList extends Int64RangeList {
    String name;

    public NamedInt64RangeList() {
    }

    public NamedInt64RangeList(String name) {
        this.name = name;
    }

    public NamedInt64RangeList(String name, Int64RangeList sources) {
        this.name = name;
        if (sources != null && sources.size() > 0) {
            TLongIterator iterator = sources.iterator();
            while (iterator.hasNext()) {
                add(iterator.next());
            }
        }
    }

    public String getName() {
        return name;
    }

    public static NamedInt64RangeList decode(String name, long[] encodedSeqs) {
        Int64RangeList pointRange=Int64RangeList.decode(encodedSeqs);
        return new NamedInt64RangeList(name, pointRange);
    }

//    public NamedInt64RangeList sort() {
//        LongDList temp = LongDList.init();
//        if (temp != null && temp.size() > 0) {
//            TLongIterator iterator = iterator();
//            while (iterator.hasNext()) {
//                add(iterator.next());
//            }
//            temp.sort();
//            clear();
//            iterator = temp.iterator();
//            while (iterator.hasNext()) {
//                add(iterator.next());
//            }
//        }
//        return this;
//    }
}
