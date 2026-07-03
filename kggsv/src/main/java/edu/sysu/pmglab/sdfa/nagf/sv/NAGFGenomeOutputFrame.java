package edu.sysu.pmglab.sdfa.nagf.sv;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.calculator.TranscriptCalculator;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.annotation.output.frame.GenomeSourceOutputFrame;
import edu.sysu.pmglab.sdfa.annotation.source.SourceHeader;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRNARecord;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.nagf.numeric.process.AffectedNumericConvertor;

/**
 * @author Wenjie Peng
 * @create 2024-11-15 19:04
 * @description
 */
public class NAGFGenomeOutputFrame extends GenomeSourceOutputFrame {
    static boolean geneLevel;
    String affectedNumericConvertorName = "full";
    private static DList<Bytes> nagfOutputColumnNames = DList.wrap(
            new Bytes[]{
                    new Bytes("NAGF_Values")
            }
    );

    public NAGFGenomeOutputFrame(SourceHeader sourceHeader) {
        super(sourceHeader);
    }

    public DList<Bytes> getOutputColumnNames() {
        return nagfOutputColumnNames;
    }

    @Override
    public void write(StandardDecompositionSV sv, DList<SourceRNARecord> records, int startIndex, int endIndex, ByteStream cache) {
        AffectedNumericConvertor affectedNumericConvertor = AffectedNumericConvertor.getByDefault(affectedNumericConvertorName);
        if (geneLevel) {
            SourceRNARecord firstSourceRecord = records.get(0);
            String geneName = firstSourceRecord.getNameOfGene();
            float[] numericValues = firstSourceRecord.getCalc().locateProportion(sv);
            for (int i = startIndex + 1; i <= endIndex; i++) {
                int index = i - startIndex;
                SourceRNARecord sourceRNARecord = records.get(index);
                if (sourceRNARecord.getNameOfGene().equals(geneName)) {
                    float[] tmpNumericValues = sourceRNARecord.getCalc().locateProportion(sv);
                    // inverse all the transcript
                    if (tmpNumericValues == TranscriptCalculator.EMPTY_ZERO_COVERAGE){
                        continue;
                    }
                    for (int j = 0; j < numericValues.length; j++) {
                        float val = tmpNumericValues[j];
                        if (val > numericValues[j]) {
                            numericValues[j] = val > 1f ? 1f : val;
                        }
                    }
                } else {
                    cache.write(ASCIIUtility.toASCII(geneName, Constant.CHAR_SET));
                    cache.write(Constant.COLON);
                    cache.write(ASCIIUtility.toASCII(affectedNumericConvertor.convert(numericValues), Constant.CHAR_SET));
                    cache.write(Constant.SEMICOLON);
                    geneName = sourceRNARecord.getNameOfGene();
                    numericValues = sourceRNARecord.getCalc().locateProportion(sv);
                }
            }
            cache.write(ASCIIUtility.toASCII(geneName, Constant.CHAR_SET));
            cache.write(Constant.COLON);
            cache.write(ASCIIUtility.toASCII(affectedNumericConvertor.convert(numericValues), Constant.CHAR_SET));
            cache.write(Constant.SEMICOLON);
        } else {
            // rna level
            for (int i = startIndex; i <= endIndex; i++) {
                int index = i - startIndex;
                SourceRNARecord sourceRNARecord = records.get(index);
                float[] numericValues = sourceRNARecord.getCalc().locateProportion(sv);
                cache.write(ASCIIUtility.toASCII(sourceRNARecord.geneRNAName(), Constant.CHAR_SET));
                cache.write(Constant.COLON);
                cache.write(ASCIIUtility.toASCII(affectedNumericConvertor.convert(numericValues), Constant.CHAR_SET));
                cache.write(Constant.SEMICOLON);
            }
        }
    }

    public NAGFGenomeOutputFrame setAffectedNumericConvertorName(String affectedNumericConvertorName) {
        this.affectedNumericConvertorName = affectedNumericConvertorName;
        return this;
    }
}
