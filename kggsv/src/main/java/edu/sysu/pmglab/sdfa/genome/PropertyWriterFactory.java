package edu.sysu.pmglab.sdfa.genome;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;

/**
 * @author Wenjie Peng
 * @create 2025-08-12 15:19
 * @description
 */
class PropertyWriterFactory {

    private PropertyWriterFactory() {
        throw new UnsupportedOperationException();
    }

    static void checkAndWrite(Object item, ByteStream cache) {
        if (item == null) {
            cache.write(Constant.PERIOD);
        }else if (item instanceof Bytes item1) {
            if (item1.length() == 0) {
                cache.write(Constant.PERIOD);
            } else {
                cache.write(item1);
            }
        } else {
            cache.write(ASCIIUtility.toASCII(item.toString(), Constant.CHAR_SET));
        }
        cache.write(Constant.TAB);
    }

    static void checkAndWriteINFO(IndexableSet<String> infoKeys, DynamicIndexableMap info, ByteStream cache) {
        int size = info.size();
        for (int i = 0; i < size; i++) {
            Object value = info.getByIndex(i);
            if (value == null) {
                continue;
            }
            cache.write(ASCIIUtility.toASCII(infoKeys.valueOf(i), Constant.CHAR_SET));
            cache.write(Constant.EQUAL);
            if (value instanceof Bytes v1){
                cache.write(v1);
            }else {
                cache.write(ASCIIUtility.toASCII(value.toString(), Constant.CHAR_SET));
            }
            cache.write(Constant.SEMICOLON);
        }
        cache.write(Constant.TAB);
    }

    static void checkAndWriteINFO(SV sv, Object item, ByteStream cache) {
        DList<StandardDecompositionSV> standardDecompositionSVList = sv.getStandardDecompositionSVList();
        for (int i = 0; i < standardDecompositionSVList.size(); i++) {
            StandardDecompositionSV sdsv = standardDecompositionSVList.get(i);
            SVCoordinate coordinate = sdsv.getCoordinate();
            int len = sdsv.length();
            int pos = coordinate.getPos();
            int end = coordinate.getEnd();
            SVType type = sdsv.getType();
            cache.write(ASCIIUtility.toASCII(i == 0 ? "SVTYPE=" : "SVTYPE" + (i + 1) + "=", Constant.CHAR_SET));
            cache.write(ASCIIUtility.toASCII(type.name, Constant.CHAR_SET));
            cache.write(Constant.SEMICOLON);
            if (i != 0) {
                cache.write(ASCIIUtility.toASCII("CHR" + (i + 1) + "=", Constant.CHAR_SET));
                cache.write(ASCIIUtility.toASCII(coordinate.getChromosomeName(), Constant.CHAR_SET));
                cache.write(Constant.SEMICOLON);
            }
            if (i != 0) {
                cache.write(ASCIIUtility.toASCII("POS" + (i + 1) + "=", Constant.CHAR_SET));
                cache.write(ASCIIUtility.toASCII(pos));
                cache.write(Constant.SEMICOLON);
            }
            if (end != -1) {
                cache.write(ASCIIUtility.toASCII(i == 0 ? "END=" : "END" + (i + 1) + "=", Constant.CHAR_SET));
                cache.write(ASCIIUtility.toASCII(end));
                cache.write(Constant.SEMICOLON);
            }
            if (len != -1) {
                cache.write(ASCIIUtility.toASCII(i == 0 ? "SVLEN=" : "SVLEN" + (i + 1) + "=", Constant.CHAR_SET));
                cache.write(ASCIIUtility.toASCII(len));
                cache.write(Constant.SEMICOLON);
            }

        }
        if (item != null) {
            DynamicIndexableMap<String, Object> info = (DynamicIndexableMap<String, Object>) item;
            int size = info.size();
            for (int i = 0; i < size; i++) {
                Object value = info.getByIndex(i);
                if (value != null) {
                    cache.write(ASCIIUtility.toASCII(info.keyOfIndex(i).toString(), Constant.CHAR_SET));
                    cache.write(Constant.EQUAL);
                    cache.write(ASCIIUtility.toASCII(value.toString(), Constant.CHAR_SET));
                    cache.write(Constant.SEMICOLON);
                }
            }
        }
        cache.write(Constant.TAB);
    }

    static void checkAndWriteGTs(IGenotypes genotypes, ByteStream cache) {
        if (genotypes == null || genotypes.size() == 0) {
            cache.write(Genotype.MISSING.toASCII(false));
            return;
        }
        int size = genotypes.size();
        boolean isPhased = genotypes.isPhased();
        for (int i = 0; i < size; i++) {
            Genotype genotype = genotypes.get(i);
//            if (genotype == Genotype.MISSING) {
//                genotype = GenotypeConstant.Wild_TYPE_Homozygous;
//            }
            cache.write(ASCIIUtility.toASCII(genotype.toString(isPhased), Constant.CHAR_SET));
            if (i != size - 1) {
                cache.write(Constant.TAB);
            }
        }
    }

}
