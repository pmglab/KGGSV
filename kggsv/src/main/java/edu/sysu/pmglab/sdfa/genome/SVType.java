package edu.sysu.pmglab.sdfa.genome;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.AliasedSet;
import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
import edu.sysu.pmglab.container.list.DList;

/**
 * @author Wenjie Peng
 * @create 2025-08-11 04:49
 * @description
 */
public class SVType {
    final int index;
    final Type type;
    final String name;
    final boolean isComplex;
    final boolean spanChromosome;
    private DList<SVType> subTypes;


    private static final AliasedSet<SVType> types_1 = new AliasedSet<>();
    private static final DynamicIndexableMap<Bytes, SVType> types_2 = new DynamicIndexableMap<>();

    private static final AliasedSet<SVType> typesOfSSV_1 = new AliasedSet<>();
    private static final DynamicIndexableMap<Bytes, SVType> typesOfSSV_2 = new DynamicIndexableMap<>();

    private static final AliasedSet<SVType> typesOfCSV_1 = new AliasedSet<>();
    private static final DynamicIndexableMap<Bytes, SVType> typesOfCSV_2 = new DynamicIndexableMap<>();

    public static SVType BND;
    public static SVType INV;
    public static SVType DEL;
    public static SVType INS;

    public static final SVType UNKNOWN = new SVType("unknown", false, false, -1, null);


    private SVType(String name, boolean isComplex, boolean spanChromosome, int index, Type type) {
        this.name = name;
        this.index = index;
        this.type = type;
        this.isComplex = isComplex;
        this.spanChromosome = spanChromosome;
    }

    public static SVType add(String name, boolean isComplex, boolean spanChromosome, Type parent) {
        if (name == null) {
            throw new UnsupportedOperationException("Can't add NULL value into SV types");
        }
        int index = types_1.indexOf(name);
        if (index != -1) {
            return types_1.valueOf(index);
        } else {
            synchronized (types_1) {
                SVType type = new SVType(name, isComplex, spanChromosome, types_1.size(), parent);
                if (isComplex) {
                    synchronized (typesOfCSV_1) {
                        typesOfCSV_1.alias(type, name);
                        typesOfCSV_2.put(new Bytes(name), type);
                    }
                } else {
                    synchronized (typesOfSSV_1) {
                        typesOfSSV_1.alias(type, name);
                        typesOfSSV_2.put(new Bytes(name), type);
                    }
                }
                types_1.alias(type, name);
                types_2.put(new Bytes(name), type);
                return type;
            }
        }
    }

    public boolean isComplex() {
        return isComplex;
    }

    public boolean spanChromosome() {
        return spanChromosome;
    }

    public void alias(String... names) {
        synchronized (types_1) {
            for (String name : names) {
                types_1.alias(this,name);
                types_2.put(new Bytes(name), this);
            }
        }
        if (isComplex) {
            synchronized (typesOfCSV_1) {
                typesOfCSV_1.alias(this,name);
                typesOfCSV_2.put(new Bytes(name), this);
            }
        } else {
            synchronized (typesOfSSV_1) {
                typesOfSSV_1.alias(this,name);
                typesOfSSV_2.put(new Bytes(name), this);
            }
        }
    }

    static {
        add("BND", true, true, Type.REARRANGEMENT_VAR).alias("Bnd", "bnd");
        BND = getByName("BND");
        add("CNV", false, false, Type.COPY_NUMBER_VAR).alias("cnv");
        add("DEL", false, false, Type.COPY_NUMBER_VAR).alias("del", "deletion", "Deletion", "copy number loss");
        DEL = getByName("DEL");
        add("DUP:INT", false, false, Type.COPY_NUMBER_VAR).alias("interval_duplication", "interval duplication");
        add("DUP:INV", false, false, Type.COPY_NUMBER_VAR).alias("INVDUP", "INV/INVDUP", "DUPINV", "inverted_duplication", "inverted duplication");
        add("DUP", false, false, Type.COPY_NUMBER_VAR).alias("DUP:TANDEM", "Duplication", "tDUP", "tandem_duplication", "tandem duplication");
        add("DUP/INS", true, false, Type.COMPLEX_VAR).alias("dup/ins");
        add("INS", false, false, Type.REARRANGEMENT_VAR).alias("ins", "insertion", "Insertion");
        INS = getByName("INS");
        add("INV", false, false, Type.REARRANGEMENT_VAR).alias("inv", "inversion", "Inversion");
        INV = getByName("INV");
        add("MEI", false, false, Type.REARRANGEMENT_VAR).alias("mei", "mobile element insertion", "mobile element insert", "mobile_element_insertion", "INS:ME", "INS:MEI");
        add("INS:LINE1", false, false, Type.REARRANGEMENT_VAR).alias("line1", "INS:ME:LINE1", "line");
        add("INS:ALU", false, false, Type.REARRANGEMENT_VAR).alias("alu", "INS:ME:ALU");
        add("INS:SVA", false, false, Type.REARRANGEMENT_VAR).alias("sva", "INS:ME:SVA");
        add("DEL:LINE1", false, false, Type.COPY_NUMBER_VAR).alias("DEL_LINE1");
        add("DEL:ALU", false, false, Type.COPY_NUMBER_VAR).alias("DEL_ALU");
        add("DEL:SVA", false, false, Type.COPY_NUMBER_VAR).alias("DEL_SVA");
        add("MCNV", false, false, Type.COPY_NUMBER_VAR).alias("mcnv");
        add("TRA", true, true, Type.REARRANGEMENT_VAR).alias("deletion_insertion", "delins", "DELINS", "TRA", "TRA:delins", "tra", "traslocation", "Reciprocal translocation", "reciprocal translocation", "reciprocal_translocation");
        add("DEL/INV", true, false, Type.REARRANGEMENT_VAR).alias("del/inv");
        add("CPT", true, false, Type.REARRANGEMENT_VAR).alias("CPX");
        add("CTX", true, false, Type.REARRANGEMENT_VAR);
        add("CSV:INS", true, false, Type.COMPLEX_VAR);
        add("CSV:CNV", true, false, Type.COMPLEX_VAR);
        add("CSV:DEL", true, false, Type.COMPLEX_VAR);
        add("CSV:INV", true, false, Type.COMPLEX_VAR);
        add("CSV:INVDUP", true, false, Type.COMPLEX_VAR);
        add("CSV:DUP", true, false, Type.COMPLEX_VAR).alias("CSV:tDUP");
    }


    public enum Type {
        COMPLEX_VAR,
        COPY_NUMBER_VAR,
        REARRANGEMENT_VAR;
    }


    private static class CSVType {
        final String name;
        DList<SVType> subTypes;

        private CSVType(SVType... subTypes) {
            this.subTypes = DList.wrap(subTypes);
            StringBuilder builder = new StringBuilder();
            DList<SVType> wrappedTypes = DList.wrap(subTypes);
            builder.append("CSV:");
            for (int i = 0; i < wrappedTypes.size(); i++) {
                String subName = wrappedTypes.get(i).name;
                add(subName, true, true, Type.COMPLEX_VAR);
                builder.append(subName);
                if (i != wrappedTypes.size() - 1) {
                    builder.append("-");
                }
            }
            this.name = builder.toString();
            builder.delete(0, builder.length());
        }

        public SVType indexOf(int index) {
            return subTypes.get(index);
        }
    }

    public static SVType addCSVType(SVType... subTypes) {
        CSVType csvType = new CSVType(subTypes);
        SVType newType = add(csvType.name, true, false, Type.COMPLEX_VAR);
        newType.subTypes = csvType.subTypes;
        return newType;
    }

    public static SVType getByName(String name) {
        int index = types_1.indexOf(name);
        if (index < 0) {
            throw new IndexOutOfBoundsException("No such SV Type: " + name);
        }
        return types_1.valueOf(index);
    }

    public static SVType getByName(Bytes name) {
        return types_2.get(name);
    }

    public SVType getSubTypeByIndex(int index) {
        if (subTypes == null) {
            return this;
        }
        return subTypes.get(index);
    }

    public int getIndex() {
        return index;
    }

    public String toString() {
        return this.name;
    }

    public int hashCode() {
        return this.name.hashCode();
    }

    public boolean equals(Object o) {
        if (this == o) {
            return true;
        } else if (o != null && this.getClass() == o.getClass()) {
            SVType that = (SVType) o;
            return this.name.equals(that.name);
        } else {
            return false;
        }
    }

    public static SVType getByIndex(int index) {
        return types_1.valueOf(index);
    }

    public static void main(String[] args) {
//        Collection<SVType> values = types_1.stream().toList();
//        Iterator<SVType> iterator = values.iterator();
//        while (iterator.hasNext()) {
//            System.out.println(iterator.next().name);
//        }
//        System.out.println("****************************");
//        values = types_1.stream().toArray();
//        iterator = values.iterator();
//        while (iterator.hasNext()) {
//            System.out.println(iterator.next().name);
//        }
    }

    public String getName() {
        return name;
    }
}
