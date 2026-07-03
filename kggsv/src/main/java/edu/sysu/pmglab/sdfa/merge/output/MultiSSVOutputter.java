package edu.sysu.pmglab.sdfa.merge.output;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.constant.GenotypeConstant;
import edu.sysu.pmglab.easytools.constant.VCFConstant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.ByteDList;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.type.basic.BooleanBox;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.container.ConstantGenotypes;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.text.DecimalFormat;
import java.util.HashMap;
import java.util.concurrent.atomic.AtomicInteger;

/**
 * @author Wenjie Peng
 * @create 2024-10-07 03:09
 * @description
 */
public interface MultiSSVOutputter {

    ByteStream cache = new ByteStream();
    IntDList supportRecords = IntDList.init();
    IntDList encodeGenotypes = IntDList.init();
    ByteDList genotypeChangeFlag = ByteDList.init();
    DecimalFormat df = MultiCSVOutputter.df;

    BooleanBox dropSupportReads = new BooleanBox();

    String CI_POS = "CI_POS";
    String CI_END = "CI_END";
    String CI_LEN = "CI_LEN";
    String STD_POS = "STD_POS";
    String STD_END = "STD_END";
    String STD_LEN = "STD_LEN";
    String SUPP_VEC = "SUPP_VEC";
    AtomicInteger count = new AtomicInteger(0);

    HashMap<String, MultiSSVOutputter> outputter = new HashMap<>();
    LinkedSet<String> INFO_FIELDS = new LinkedSet<>(
            new String[]{
                    VCFConstant.INFOKey.END, VCFConstant.INFOKey.SVLEN, VCFConstant.INFOKey.SVTYPE,
                    CI_POS, CI_END, CI_LEN, STD_POS, STD_END, STD_LEN, SUPP_VEC
            }
    );
    DynamicIndexableMap<String, Bytes> fixedInfo = new DynamicIndexableMap<>(INFO_FIELDS);


    // default outputter
    MultiSSVOutputter DEFAULT_SSV_MERGED_OUTPUT = new DefaultSSVMergedOutputter();

    void initCacheGenotypes(int sampleSize);

    void output(DList<StandardDecompositionSV> canBeMergedSSVs, ByteStream cache);

    static MultiSSVOutputter getByDefault(String nameOfSSVType) {
        return outputter.getOrDefault(nameOfSSVType, DEFAULT_SSV_MERGED_OUTPUT);
    }

    static void initSupportRecords(int numOfSamples) {
        for (int i = 0; i < numOfSamples; i++) {
            supportRecords.add(0);
            genotypeChangeFlag.add((byte) 0);
            encodeGenotypes.add(GenotypeConstant.Wild_TYPE_Homozygous.hashCode());
        }
    }

    static Bytes writeAndClear(ByteStream cache, int value) {
        cache.write(ASCIIUtility.toASCII(value));
        Bytes transferValue = cache.asBytes(true);
        cache.clear();
        return transferValue;
    }

    static Bytes writeAndClear(ByteStream cache, float value) {
        cache.write(ASCIIUtility.toASCII(df.format(value), Constant.CHAR_SET));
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
        if (values == null) {
            return new Bytes("NULL");
        }
        for (int i = 0; i < values.size(); i++) {
            cache.write(ASCIIUtility.toASCII(values.get(i)));
            values.set(i, 0);
        }
        Bytes transferValue = cache.asBytes(true);
        cache.clear();
        return transferValue;
    }

    ConstantGenotypes getMergedGenotypes();

    class DefaultSSVMergedOutputter implements MultiSSVOutputter {
        ConstantGenotypes genotypes;

        @Override
        public void initCacheGenotypes(int sampleSize) {
            genotypes = new ConstantGenotypes(sampleSize);
        }

        @Override
        public void output(DList<StandardDecompositionSV> canBeMergedSSVs, ByteStream cache) {
            genotypes = new ConstantGenotypes(genotypes.size());
            StandardDecompositionSV first = canBeMergedSSVs.get(0);

            int pos, end, length;
            int maxPos = Integer.MIN_VALUE, maxEnd = Integer.MIN_VALUE, maxLen = Integer.MIN_VALUE;
            int minPos = Integer.MAX_VALUE, minEnd = Integer.MAX_VALUE, minLen = Integer.MAX_VALUE;
            float stdPos, stdEnd, stdLen;
            long sumPos = 0, sumEnd = 0, sumLen = 0, numOfSV = canBeMergedSSVs.size();
            float sumPosValueSquare = 0, sumLenValueSquare = 0, sumEndValueSquare = 0;
            for (StandardDecompositionSV canBeMergedSSV : canBeMergedSSVs) {
                int fileID = canBeMergedSSV.getFileIndex();
                Genotype genotype = canBeMergedSSV.getGenotypes().get(0);
                // genotype
                int supports = supportRecords.get(fileID);
                if (supports == 0) {
                    genotypes.set(fileID, genotype);
                } else {
                    Genotype lastGenotype = genotypes.get(fileID);
                    genotypes.set(
                            fileID,
                            genotype.intcode() > lastGenotype.intcode() ?
                                    genotype : lastGenotype
                    );
                }
                supportRecords.set(fileID, supports + 1);
                pos = canBeMergedSSV.getCoordinate().getPos();
                end = canBeMergedSSV.getCoordinate().getEnd();
                length = canBeMergedSSV.length();
                minPos = Math.min(minPos, pos);
                minEnd = Math.min(minEnd, end);
                minLen = Math.min(minLen, length);

                maxPos = Math.max(pos, maxPos);
                maxEnd = Math.max(end, maxEnd);
                maxLen = Math.max(length, maxLen);

                sumPos += pos;
                sumLen += length;
                sumEnd += end;
                sumPosValueSquare += Math.pow(pos, 2);
                sumEndValueSquare += Math.pow(end, 2);
                sumLenValueSquare += Math.pow(length, 2);
            }
            pos = (int) (sumPos / numOfSV);
            end = (int) (sumEnd / numOfSV);
            length = (int) (sumLen / numOfSV);
            if (numOfSV == 1) {
                stdPos = 0;
                stdEnd = 0;
                stdLen = 0;
            } else {
                double varPos = sumPosValueSquare / numOfSV - Math.pow(pos, 2);
                stdPos = varPos <= 0 ? 0 : (float) Math.sqrt(varPos);
                double varEnd = sumEndValueSquare / numOfSV - Math.pow(end, 2);
                stdEnd = varEnd <= 0 ? 0 : (float) Math.sqrt(varEnd);
                double varLen = sumLenValueSquare / numOfSV - Math.pow(length, 2);
                stdLen = varLen <= 0 ? 0 : (float) Math.sqrt(varLen);
            }
            // end, len, type, CI_POS, CI_END, CI_LEN, STD_POS, STD_END, STD_LEN, SUPP_VEC
            fixedInfo.putByIndex(0, writeAndClear(cache, end));
            fixedInfo.putByIndex(1, writeAndClear(cache, length));
            fixedInfo.putByIndex(2, writeAndClear(cache, first.getType().getName()));
            fixedInfo.putByIndex(3, writeAndClear(cache, minPos - pos, maxPos - pos));
            fixedInfo.putByIndex(4, writeAndClear(cache, minEnd - end, maxEnd - end));
            fixedInfo.putByIndex(5, writeAndClear(cache, minLen - length, maxLen - length));
            fixedInfo.putByIndex(6, writeAndClear(cache, stdPos));
            fixedInfo.putByIndex(7, writeAndClear(cache, stdEnd));
            fixedInfo.putByIndex(8, writeAndClear(cache, stdLen));
            fixedInfo.putByIndex(9, writeAndClear(cache, dropSupportReads.get() ? null : supportRecords));
            StandardDecompositionSV completeSDSV = new StandardDecompositionSV(first.getCoordinate().getChromosome(), first.getType(), pos, end);
            completeSDSV.setProperty(VCFConstant.ID, new Bytes("SDFA." + count.incrementAndGet()))
                    .setProperty(VCFConstant.ALT, new Bytes("<" + first.getType().getName() + ">"))
                    .setProperty(VCFConstant.INFO, fixedInfo)
                    .setGenotypes(genotypes);
            completeSDSV.toVCFRecord(cache);
        }

        @Override
        public ConstantGenotypes getMergedGenotypes() {
            return genotypes;
        }
    }

    static void dropSupportReads() {
        dropSupportReads.set(true);
    }
}
