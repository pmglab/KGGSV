package edu.sysu.pmglab.sdfa.nagf.numeric.output;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.sdfa.nagf.numeric.process.GeneAffectedCalculator;
import edu.sysu.pmglab.sdfa.nagf.numeric.process.RNAAffectedCalculator;
import edu.sysu.pmglab.sdfa.nagf.reference.RefRNAElement;

import java.io.IOException;
import java.util.Arrays;

/**
 * @author Wenjie Peng
 * @create 2024-11-13 20:27
 * @description contain a gene feature for output line
 */
public class OutputNumericGeneFeature extends AbstractOutputNumericFeature {
    String chr;
    int pos, end;
    protected String geneName;
    protected boolean codingGene;
    /**
     * multiple RNAs in the current gene
     */
    protected DList<RefRNAElement> subRNAs;
    protected DList<float[]> rnaNumericValueList;

    public OutputNumericGeneFeature() {
        this.subRNAs = DList.init();
    }

    @Override
    public boolean calcForPopulationVCF() {
        RNAAffectedCalculator rnaAffectedCalculator = RNAAffectedCalculator.getByDefault(rnaAffectedCalculatorName);
        GeneAffectedCalculator geneAffectedCalculator = GeneAffectedCalculator.getByDefault(geneAffectedCalculatorName);
        boolean hasOutput = false;
        for (int i = 0; i < subRNAs.size(); i++) {
            RefRNAElement subRNA = subRNAs.get(i);
            IntDList relatedFileIndexList = subRNA.buildRelatedFileIndexList();
            int size = relatedFileIndexList.size();
            if (size == 0) {
                continue;
            }
            // here only contains one file ID
            hasOutput = true;
            subRNA.updateNumericValuesForPopulation(rnaAffectedCalculator, rnaNumericValueList);
            for (int j = 0; j < size; j++) {
                int updatedSampleIndex = relatedFileIndexList.get(j);
                float[] subjectOverlap = rnaNumericValueList.get(updatedSampleIndex);
                validWriteStatsForEachColInLine.set(updatedSampleIndex, (byte) 1);
                geneAffectedCalculator.merge(numericValueListInOutputLine.get(updatedSampleIndex), subjectOverlap);
                Arrays.fill(subjectOverlap, 0);
            }
            relatedFileIndexList.clear();
        }
        return hasOutput;
    }

    @Override
    public boolean calcForMultiVCF() {
        RNAAffectedCalculator rnaAffectedCalculator = RNAAffectedCalculator.getByDefault(rnaAffectedCalculatorName);
        GeneAffectedCalculator geneAffectedCalculator = GeneAffectedCalculator.getByDefault(geneAffectedCalculatorName);
        boolean hasOutput = false;
        int loadSize = subRNAs.size();
        for (int i = 0; i < loadSize; i++) {
            RefRNAElement subRNA = subRNAs.get(i);
            IntDList relatedFileIndexList = subRNA.buildRelatedFileIndexList();
            int size = relatedFileIndexList.size();
            if (size == 0) {
                continue;
            }
            hasOutput = true;
            subRNA.updateNumericValuesForMultiVCF(rnaAffectedCalculator, rnaNumericValueList);
            for (int j = 0; j < size; j++) {
                int updatedFileID = relatedFileIndexList.get(j);
                float[] subjectOverlap = rnaNumericValueList.get(updatedFileID);
                geneAffectedCalculator.merge(numericValueListInOutputLine.get(updatedFileID), subjectOverlap);
                Arrays.fill(subjectOverlap, 0);
            }
            subRNA.clearFileIndexMark();
        }
        return hasOutput;
    }

    /**
     * load a reference gene from a list of reference rna
     *
     * @param loadedRefRNAElement
     * @return
     */
    @Override
    public boolean acceptOne(DList<RefRNAElement> loadedRefRNAElement) {
        subRNAs.clear();
        int numOfLoadedRefRNA = loadedRefRNAElement.size();
        if (numOfLoadedRefRNA == 0) {
            return false;
        }
        RefRNAElement refRNAElement = loadedRefRNAElement.popFirst();
        subRNAs.add(refRNAElement);
        chr = refRNAElement.getChrName();
        pos = refRNAElement.getPos();
        end = refRNAElement.getEnd();
        geneName = refRNAElement.getNumOfGene();
        codingGene = refRNAElement.isCodingRNA();
        int endLoop = numOfLoadedRefRNA - 1, count = 0;
        while (!loadedRefRNAElement.isEmpty()) {
            RefRNAElement var = loadedRefRNAElement.popFirst();
            if (geneName.equals(var.getNumOfGene())) {
                subRNAs.add(var);
                pos = Math.min(var.getPos(), pos);
                end = Math.max(var.getEnd(), end);
                codingGene = codingGene || var.isCodingRNA();
            } else {
                loadedRefRNAElement.add(var);
            }
            count++;
            if (count >= endLoop) {
                break;
            }
        }
        return true;
    }

    /**
     * write the gene attribute at the beginning of each line
     *
     * @param cache write buffer cache
     */
    @Override
    public void writeFeatureInfo(ByteStream cache) {
        cache.write(ASCIIUtility.toASCII(geneName, Constant.CHAR_SET));
        cache.write(Constant.TAB);
        cache.write(codingGene ? Constant.CODING : Constant.NON_CODING);
        cache.write(Constant.TAB);
    }

    @Override
    public void writeFeatureInfo(IRecord record) throws IOException {
        record.set(0, chr);
        record.set(1, pos);
        record.set(2, end);
        record.set(3, geneName);
        record.set(4, codingGene ? Constant.STRING_CODING : Constant.STRING_NON_CODING);
    }

    @Override
    public void initSampleSize(int numOfSamples) {
        super.initSampleSize(numOfSamples);
        this.rnaNumericValueList = DList.init(numOfSamples);
        int sizeOfOutput = affectedNumericConvertor.sizeOfConversionArray();
        for (int i = 0; i < numOfSamples; i++) {
            rnaNumericValueList.add(new float[sizeOfOutput]);
        }
    }

    public String getGeneName() {
        return geneName;
    }
}
