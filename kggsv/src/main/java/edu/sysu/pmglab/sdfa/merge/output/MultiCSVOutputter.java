package edu.sysu.pmglab.sdfa.merge.output;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.constant.VCFConstant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.sdfa.genome.SV;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.text.DecimalFormat;
import java.util.HashMap;
import java.util.concurrent.atomic.AtomicInteger;

/**
 * @author Wenjie Peng
 * @create 2024-10-07 03:09
 * @description
 */
public interface MultiCSVOutputter {
    ByteStream cache = new ByteStream();
    IntDList supportRecords = IntDList.init();
    SVType type = SVType.getByName("CSV");
    DecimalFormat df = new DecimalFormat("0.##");
    AtomicInteger count = new AtomicInteger(0);
    HashMap<String, MultiCSVOutputter> outputter = new HashMap<>();

    DynamicIndexableMap<String, Bytes> fixedInfo = new DynamicIndexableMap<>(
            new LinkedSet<>(new String[]{
                    VCFConstant.INFOKey.END,
                    VCFConstant.INFOKey.SVLEN,
                    VCFConstant.INFOKey.SVTYPE,
                    MultiSSVOutputter.CI_POS, MultiSSVOutputter.CI_END, MultiSSVOutputter.CI_LEN,
                    MultiSSVOutputter.STD_POS, MultiSSVOutputter.STD_END, MultiSSVOutputter.STD_LEN,
                    MultiSSVOutputter.SUPP_VEC
            })
    );

    // default outputter
    MultiCSVOutputter DEFAULT_CSV_MERGED_OUTPUT = (canBeMergedCSVs, cache) -> {
        SV complexSV = canBeMergedCSVs.get(0);
        int size = canBeMergedCSVs.size();
        int numOfSubSVs = complexSV.size();
        IntDList posList = IntDList.init(size);
        IntDList endList = IntDList.init(size);
        IntDList lenList = IntDList.init(size);
        for (int i = 0; i < size; i++) {
            posList.add(0);
            endList.add(0);
            lenList.add(0);
        }
        for (SV canBeMergedCSV : canBeMergedCSVs) {
            DList<StandardDecompositionSV> svs = canBeMergedCSV.getStandardDecompositionSVList();
            for (int i = 0; i < numOfSubSVs; i++) {
                posList.set(i, posList.get(0) + svs.get(i).getCoordinate().getPos());
                endList.set(i, endList.get(0) + svs.get(i).getCoordinate().getEnd());
                lenList.set(i, lenList.get(0) + svs.get(i).length());
            }
        }
        // mean
        for (int i = 0; i < numOfSubSVs; i++) {
            posList.set(i, posList.get(i) / size);
            endList.set(i, endList.get(i) / size);
            lenList.set(i, lenList.get(i) / size);
        }
        for (int i = 0; i < numOfSubSVs; i++) {
            fixedInfo.put(VCFConstant.POS + (i + 1), writeAndClear(cache, posList.get(i)));
            fixedInfo.put(VCFConstant.INFOKey.END + (i + 1), writeAndClear(cache, endList.get(i)));
            fixedInfo.put(VCFConstant.INFOKey.SVLEN + (i + 1), writeAndClear(cache, lenList.get(i)));
        }
        fixedInfo.put(VCFConstant.INFOKey.SVTYPE, writeAndClear(cache, type.getName()));
        StandardDecompositionSV csvInSSVContent = new StandardDecompositionSV(
                complexSV.get(0).getCoordinate().getChromosome(),
                type,
                posList.get(0),endList.get(0)
                );
        csvInSSVContent.setProperty(VCFConstant.ID, "SDFA." + count.incrementAndGet())
                .setProperty(VCFConstant.ALT, "<CSV>")
                .setProperty(VCFConstant.INFO, fixedInfo);
        csvInSSVContent.getParent().toVCFRecord(cache);
    };


    void outputTo(DList<SV> canBeMergedCSVs, ByteStream cache);

    static MultiCSVOutputter getByDefault(String nameOfCSVType) {
        return outputter.getOrDefault(nameOfCSVType, DEFAULT_CSV_MERGED_OUTPUT);
    }

    static void initSupportRecords(int numOfSamples) {
        for (int i = 0; i < numOfSamples; i++) {
            supportRecords.add(0);
        }
    }

    static Bytes writeAndClear(ByteStream cache, int value) {
        cache.write(ASCIIUtility.toASCII(value));
        Bytes transferValue = cache.asBytes(true);
        cache.clear();
        return transferValue;
    }

    static Bytes writeAndClear(ByteStream cache, float value) {
        cache.write((ASCIIUtility.toASCII(df.format(value), Constant.CHAR_SET)));
        Bytes transferValue = cache.asBytes(true);
        cache.clear();
        return transferValue;
    }

    static Bytes writeAndClear(ByteStream cache, String value) {
        cache.write(ASCIIUtility.toASCII(value, Constant.CHAR_SET));
        Bytes transferValue = cache.asBytes(true);
        cache.clear();
        return transferValue;
    }

    static Bytes writeAndClear(ByteStream cache, int ci_min, int ci_max) {
        cache.write(ASCIIUtility.toASCII(ci_min));
        cache.write(Constant.COMMA);
        cache.write(ASCIIUtility.toASCII(ci_max));
        Bytes transferValue = cache.asBytes(true);
        cache.clear();
        return transferValue;
    }

    static Bytes writeAndClear(ByteStream cache, IntDList values) {
        for (int i = 0; i < values.size(); i++) {
            cache.write(ASCIIUtility.toASCII(values.get(i)));
            values.set(i, 0);
        }
        Bytes transferValue = cache.asBytes(true);
        cache.clear();
        return transferValue;
    }
}

