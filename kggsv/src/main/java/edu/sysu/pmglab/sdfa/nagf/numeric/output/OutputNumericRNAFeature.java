package edu.sysu.pmglab.sdfa.nagf.numeric.output;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.sdfa.nagf.numeric.process.RNAAffectedCalculator;
import edu.sysu.pmglab.sdfa.nagf.reference.RefRNAElement;

import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2024-11-13 23:45
 * @description
 */
public class OutputNumericRNAFeature extends AbstractOutputNumericFeature {
    RefRNAElement refRNAElement;

    @Override
    public boolean acceptOne(DList<RefRNAElement> loadedRefRNAElement) {
        if (loadedRefRNAElement.isEmpty()) {
            return false;
        }
        refRNAElement = loadedRefRNAElement.popFirst();
        return true;
    }

    /**
     * check whether the rna has related sdsv and calculate numeric annotation when existing
     *
     * @return true means there are sdsv(s) related about this rna and calculate the numeric annotation, and false means the inversion
     */
    public boolean calcForPopulationVCF() {
        IntDList relatedFileIndexList = refRNAElement.buildRelatedFileIndexList();
        int size = relatedFileIndexList.size();
        if (size == 0) {
            return false;
        }
        refRNAElement.updateNumericValuesForPopulation(RNAAffectedCalculator.getByDefault(rnaAffectedCalculatorName), numericValueListInOutputLine);
        relatedFileIndexList.clear();
        return true;
    }

    /**
     * check whether the rna has related sdsv and calculate numeric annotation when existing
     *
     * @return true means there are sdsv(s) related about this rna and calculate the numeric annotation, and false means the inversion
     */
    public boolean calcForMultiVCF() {
        IntDList relatedFileIndexList = refRNAElement.buildRelatedFileIndexList();
        if (relatedFileIndexList.isEmpty()) {
            return false;
        }
        refRNAElement.updateNumericValuesForMultiVCF(
                RNAAffectedCalculator.getByDefault(rnaAffectedCalculatorName), numericValueListInOutputLine
        );
        relatedFileIndexList.clear();
        return true;
    }

    @Override
    public void writeFeatureInfo(ByteStream cache) {
        cache.write(ASCIIUtility.toASCII(refRNAElement.getNumOfGene(),Constant.CHAR_SET));
        cache.write(Constant.TAB);
        cache.write(ASCIIUtility.toASCII(refRNAElement.getNameOfRNA(),Constant.CHAR_SET));
        cache.write(Constant.TAB);
        cache.write(refRNAElement.isCodingRNA() ? Constant.CODING : Constant.NON_CODING);
        cache.write(Constant.TAB);
    }

    @Override
    public void writeFeatureInfo(IRecord record) throws IOException {
        record.set(0, refRNAElement.getNumOfGene());
        record.set(1, refRNAElement.getNameOfRNA());
        record.set(2,refRNAElement.isCodingRNA() ? Constant.STRING_CODING : Constant.STRING_NON_CODING);
    }
}
