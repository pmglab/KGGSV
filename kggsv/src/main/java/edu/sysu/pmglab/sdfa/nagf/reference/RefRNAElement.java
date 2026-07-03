package edu.sysu.pmglab.sdfa.nagf.reference;

import edu.sysu.pmglab.easytools.constant.GenotypeConstant;
import edu.sysu.pmglab.easytools.container.ConcurrentBitSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRNARecord;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.nagf.AnnotatedSDFManager;
import edu.sysu.pmglab.sdfa.nagf.numeric.process.RNAAffectedCalculator;

import java.util.Arrays;
import java.util.HashSet;

/**
 * @author Wenjie Peng
 * @create 2024-09-27 00:54
 * @description
 */
public class RefRNAElement {
    int sampleSize;
    SourceRNARecord rnaRecord;
    IntDList relatedIndividualFileIndexList;
    ConcurrentBitSet relatedIndividualFileIndexStorage;
    DList<int[]> overlappedSDSVRangeInDifferentSDSVCache;
    private static final HashSet<Genotype> EMPTY_GTY = new HashSet<>();

    static {
        EMPTY_GTY.add(GenotypeConstant.Wild_TYPE_Homozygous);
        EMPTY_GTY.add(GenotypeConstant.Missing_Wild_TYPE_1);
        EMPTY_GTY.add(GenotypeConstant.Missing_Wild_TYPE_2);
        EMPTY_GTY.add(GenotypeConstant.MISSING_GTY);
    }

    public RefRNAElement(int sizeOfSample) {
        this.sampleSize = sizeOfSample;
        overlappedSDSVRangeInDifferentSDSVCache = DList.init(sizeOfSample);
        for (int i = 0; i < sizeOfSample; i++) {
            overlappedSDSVRangeInDifferentSDSVCache.add(new int[]{-1, -1});
        }
        relatedIndividualFileIndexList = IntDList.init(sizeOfSample);
        relatedIndividualFileIndexStorage = new ConcurrentBitSet(sampleSize);
    }

    /**
     * add related sdsv index in the corresponding file cache
     *
     * @param fileID
     * @param indexOfSDSV
     */
    public void updateRelatedSDSVIndex(int fileID, int indexOfSDSV) {
        relatedIndividualFileIndexStorage.set(fileID);
        int[] intInterval = overlappedSDSVRangeInDifferentSDSVCache.get(fileID);
        if (intInterval[0] == -1) {
            // init index range
            overlappedSDSVRangeInDifferentSDSVCache.set(fileID, new int[]{indexOfSDSV, indexOfSDSV});
        } else {
            // update max SDSV index
            intInterval[1] = indexOfSDSV;
        }
    }


    public void setRnaRecord(SourceRNARecord rnaRecord) {
        this.rnaRecord = rnaRecord;
    }

    public RefRNAElement setOverlappedSDSVRangeInDifferentSDSVCache(DList<int[]> overlappedSDSVRangeInDifferentSDSVCache) {
        this.overlappedSDSVRangeInDifferentSDSVCache = overlappedSDSVRangeInDifferentSDSVCache;
        return this;
    }

    public String getNumOfGene() {
        return rnaRecord.getNameOfGene();
    }

    /**
     * TODO: need to be overridden when inputting is population or single vcf ...
     * update numeric values in multiple VCF files as input
     *
     * @param rnaAffectedCalculator
     * @param numericValues
     */
    public void updateNumericValues(RNAAffectedCalculator rnaAffectedCalculator, DList<float[]> numericValues) {
        int startIndex, endIndex;
        for (int fileID = 0; fileID < sampleSize; fileID++) {
            if (relatedIndividualFileIndexStorage.get(fileID)) {
                int[] range = overlappedSDSVRangeInDifferentSDSVCache.get(fileID);
                startIndex = range[0];
                endIndex = range[1];
                DList<StandardDecompositionSV> sdsvByFileID = AnnotatedSDFManager.getInstance().getSDSVByFileID(fileID);
                float[] numericValueInFile = numericValues.get(fileID);
                for (int svIndex = startIndex; svIndex <= endIndex; svIndex++) {
                    StandardDecompositionSV sdsv = sdsvByFileID.get(svIndex);
                    float[] affect = rnaAffectedCalculator.affect(sdsv, rnaRecord);
                    for (int affectedIndex = 0; affectedIndex < affect.length; affectedIndex++) {
                        numericValueInFile[affectedIndex] += affect[affectedIndex];
                        numericValueInFile[affectedIndex] = Math.min(1f, numericValueInFile[affectedIndex]);
                    }
                }
                range[0] = -1;
                range[1] = -1;
                relatedIndividualFileIndexStorage.clear(fileID);
            }
        }
    }

    /**
     * update numeric values using the file ID when inputting multiple VCF files
     *
     * @param rnaAffectedCalculator
     * @param numericValues
     */
    public void updateNumericValuesForMultiVCF(RNAAffectedCalculator rnaAffectedCalculator, DList<float[]> numericValues) {
        int startIndex, endIndex;
        AnnotatedSDFManager instance = AnnotatedSDFManager.getInstance();
        int size = relatedIndividualFileIndexList.size();
        for (int i = 0; i < size; i++) {
            int fileID = relatedIndividualFileIndexList.get(i);
            int[] range = overlappedSDSVRangeInDifferentSDSVCache.get(fileID);
            startIndex = range[0];
            endIndex = range[1];
            DList<StandardDecompositionSV> sdsvByFileID = instance.getSDSVByFileID(fileID);
            float[] numericValueInFile = numericValues.get(fileID);
            float[] affectedCache = new float[7];
            for (int svIndex = startIndex; svIndex <= endIndex; svIndex++) {
                StandardDecompositionSV sdsv = sdsvByFileID.get(svIndex);
                // FIXME: here we can get gtys
//                Genotype gty = sdsv.getGenotypes().get(0);
//                if (gty == GenotypeConstant.MISSING_GTY) {
//                    continue;
//                }
                float[] affect = rnaAffectedCalculator.writeAffectTo(sdsv, rnaRecord, affectedCache);
                for (int affectedIndex = 0; affectedIndex < affect.length; affectedIndex++) {
                    float v = affect[affectedIndex];
                    float outputV = numericValueInFile[affectedIndex];
                    if (v != 0 && outputV != 1) {
                        outputV += v;
                        numericValueInFile[affectedIndex] = Math.min(1f, outputV);
                    }
                }
                Arrays.fill(affectedCache, 0f);
            }
            // 将RNA在这个文件中的相关SV的索引设置为-1
            range[0] = -1;
            range[1] = -1;
        }
    }

    /**
     * update numeric values using the genotypes when inputting one population VCF file. Furthermore, `updateFileIndex` was updated for recording updated samples ID.
     *
     * @param rnaAffectedCalculator
     * @param numericValues
     */
    public void updateNumericValuesForPopulation(RNAAffectedCalculator rnaAffectedCalculator, DList<float[]> numericValues) {
        int startIndex, endIndex;
        int[] range = overlappedSDSVRangeInDifferentSDSVCache.get(0);
        startIndex = range[0];
        endIndex = range[1];
        // for population mode, there is only one file existing
        DList<StandardDecompositionSV> sdsvByFileID = AnnotatedSDFManager.getInstance().getSDSVByFileID(0);
        for (int svIndex = startIndex; svIndex <= endIndex; svIndex++) {
            StandardDecompositionSV sdsv = sdsvByFileID.get(svIndex);
            IGenotypes genotypes = sdsv.getGenotypes();
            int sampleSize = genotypes.size();
            float[] affect = rnaAffectedCalculator.affect(sdsv, rnaRecord);
            for (int sampleIndex = 0; sampleIndex < sampleSize; sampleIndex++) {
//                Genotype gty = genotypes.get(sampleIndex);
                // not in ./. 0/. ./0 0/0
                // FIXME: update with boolean array
                relatedIndividualFileIndexStorage.set(sampleIndex);
                float[] numericValueInSample = numericValues.get(sampleIndex);
                for (int affectedIndex = 0; affectedIndex < affect.length; affectedIndex++) {
                    numericValueInSample[affectedIndex] += affect[affectedIndex];
                    if (numericValueInSample[affectedIndex] >= 1f) {
                        numericValueInSample[affectedIndex] = 1f;
                    }
                }

            }
        }
        range[0] = -1;
        range[1] = -1;
    }

    public boolean isCodingRNA() {
        return rnaRecord.isCodingRNA();
    }

    public String getNameOfRNA() {
        return rnaRecord.getNameOfRNA();
    }

    public IntDList buildRelatedFileIndexList() {
        relatedIndividualFileIndexList.clear();
        for (int i = 0; i < sampleSize; i++) {
            if (relatedIndividualFileIndexStorage.get(i)) {
                relatedIndividualFileIndexList.add(i);
            }
        }
        return relatedIndividualFileIndexList;
    }

    public void clearFileIndexMark() {
        relatedIndividualFileIndexStorage.clearAll();
    }

    public String getChrName() {
        return rnaRecord.getChr();
    }

    public int getPos() {
        return rnaRecord.getRange().start();
    }

    public int getEnd() {
        return rnaRecord.getRange().end();
    }
}
