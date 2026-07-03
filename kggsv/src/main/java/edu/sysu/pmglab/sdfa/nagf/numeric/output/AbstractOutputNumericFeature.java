package edu.sysu.pmglab.sdfa.nagf.numeric.output;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.list.ByteDList;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.sdfa.nagf.numeric.process.AffectedNumericConvertor;
import edu.sysu.pmglab.sdfa.nagf.numeric.process.AffectedNumericFilter;
import edu.sysu.pmglab.sdfa.nagf.reference.RefRNAElement;

import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2024-11-13 19:41
 * @description
 */
public abstract class AbstractOutputNumericFeature {
    static int sampleSize;
    static int numericSize;

    protected ByteStream cache = new ByteStream();
    protected ByteDList validWriteStatsForEachColInLine;
    public DList<float[]> numericValueListInOutputLine;

    public static String rnaAffectedCalculatorName;
    public static String geneAffectedCalculatorName;
    public static String affectedNumericFilterName;
    public static String affectedNumericConvertorName;
    protected AffectedNumericFilter affectedNumericFilter;
    protected AffectedNumericConvertor affectedNumericConvertor;


    abstract public boolean calcForPopulationVCF();

    abstract public boolean calcForMultiVCF();

    /**
     * load a reference element for output line
     *
     * @param loadedRefRNAElement
     * @return true means there are reference element existing in the cache, false means the inversion
     */
    abstract public boolean acceptOne(DList<RefRNAElement> loadedRefRNAElement);


    /**
     * write the reference element attributes at the beginning of each line
     *
     * @param cache
     * @throws IOException
     */
    abstract public void writeFeatureInfo(ByteStream cache) throws IOException;

    /**
     * write the reference element attributes into the record
     *
     * @throws IOException
     */
    abstract public void writeFeatureInfo(IRecord record) throws IOException;


    /**
     * init numeric annotation convertor and filter functions for each reference element line
     *
     * @param numOfSamples
     */
    public void initSampleSize(int numOfSamples) {
        affectedNumericFilter = AffectedNumericFilter.getByDefault(affectedNumericFilterName);
        affectedNumericConvertor = AffectedNumericConvertor.getByDefault(affectedNumericConvertorName);
        numericSize = affectedNumericConvertor.sizeOfConversionArray();
        sampleSize = numOfSamples;
        numericValueListInOutputLine = DList.init(numOfSamples);
        int sizeOfOutput = affectedNumericConvertor.sizeOfConversionArray();
        for (int i = 0; i < sizeOfOutput; i++) {
            cache.write(Constant.ZERO);
            if (i != sizeOfOutput - 1) {
                cache.write(Constant.COMMA);
            }
        }
        cache.clear();
        for (int i = 0; i < numOfSamples; i++) {
            numericValueListInOutputLine.add(new float[sizeOfOutput]);
        }
    }

    public static void setRnaAffectedCalculatorName(String rnaAffectedCalculatorName) {
        AbstractOutputNumericFeature.rnaAffectedCalculatorName = rnaAffectedCalculatorName;
    }

    public static void setGeneAffectedCalculatorName(String geneAffectedCalculatorName) {
        AbstractOutputNumericFeature.geneAffectedCalculatorName = geneAffectedCalculatorName;
    }

    public static void setAffectedNumericFilterName(String affectedNumericFilterName) {
        AbstractOutputNumericFeature.affectedNumericFilterName = affectedNumericFilterName;
    }

    public static void setAffectedNumericConvertorName(String affectedNumericConvertorName) {
        AbstractOutputNumericFeature.affectedNumericConvertorName = affectedNumericConvertorName;
    }


    public ByteStream getCache() {
        return cache;
    }

    public ByteDList getValidWriteStatsForEachColInLine() {
        return validWriteStatsForEachColInLine;
    }

    public DList<float[]> getNumericValueListInOutputLine() {
        return numericValueListInOutputLine;
    }


    public static String getRnaAffectedCalculatorName() {
        return rnaAffectedCalculatorName;
    }

    public static String getGeneAffectedCalculatorName() {
        return geneAffectedCalculatorName;
    }

    public static String getAffectedNumericFilterName() {
        return affectedNumericFilterName;
    }

    public static String getAffectedNumericConvertorName() {
        return affectedNumericConvertorName;
    }

    public AffectedNumericFilter getAffectedNumericFilter() {
        return affectedNumericFilter;
    }

    public AffectedNumericConvertor getAffectedNumericConvertor() {
        return affectedNumericConvertor;
    }
}
