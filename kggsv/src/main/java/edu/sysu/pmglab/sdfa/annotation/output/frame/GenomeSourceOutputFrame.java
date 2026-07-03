package edu.sysu.pmglab.sdfa.annotation.output.frame;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.calculator.TranscriptCalculator;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.annotation.source.SourceHeader;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRNARecord;

/**
 * @author Wenjie Peng
 * @create 2024-09-18 02:14
 * @description
 */
public class GenomeSourceOutputFrame implements SourceOutputFrame<SourceRNARecord> {
    protected final SourceHeader sourceHeader;
    private static int MAX_OUTPUT_RECORD = 5;
    private static final DList<Bytes> outputColumnNames = DList.wrap(new Bytes("Range"));

    public GenomeSourceOutputFrame(SourceHeader sourceHeader) {
        this.sourceHeader = sourceHeader;
    }

    public DList<Bytes> getOutputColumnNames() {
        return outputColumnNames;
    }

    public void write(StandardDecompositionSV sv, DList<SourceRNARecord> records, int startIndex, int endIndex, ByteStream cache) {
        int size = endIndex - startIndex + 1;
        TranscriptCalculator[] calcs = new TranscriptCalculator[size];
        DList<TranscriptCalculator.TranscriptRegion>[] overlapsList = new DList[size];
        int endLoop = size - 1;
        float[] overlappedValues = new float[7];
        int[] overlappedLengthList = new int[7];
        for (int i = startIndex; i <= endIndex; i++) {
            int index = i - startIndex;
            SourceRNARecord sourceRNARecord = records.get(index);
            TranscriptCalculator calc = sourceRNARecord.getCalc();
            calcs[i - startIndex] = calc;
            DList<TranscriptCalculator.TranscriptRegion> overlaps = calc.overlap(sv);
            cache.write(ASCIIUtility.toASCII(sourceRNARecord.geneRNAName(), Constant.CHAR_SET));
            cache.write(Constant.COLON);
            cache.write(ASCIIUtility.toASCII(calc.locateRange(overlaps, sv.getCoordinate()), Constant.CHAR_SET));

            cache.write(Constant.AT);
            overlapsList[i - startIndex] = overlaps;
            calcs[i - startIndex].locateProportionWithoutCache(overlapsList[i - startIndex], sv, overlappedValues, overlappedLengthList);
            TranscriptCalculator.parseOverlapFloatDList(overlappedValues, cache);
            if (i != endLoop) {
                cache.write(Constant.SEMICOLON);
            }
        }
    }

    public void write(StandardDecompositionSV sv, DList<SourceRNARecord> records, int startIndex, int endIndex, ByteStream cache, boolean rough) {
        DList<String> relatedGenes = DList.init();
        int size = endIndex - startIndex + 1;
//        TranscriptCalculator[] calcs = new TranscriptCalculator[size];
//        DList<TranscriptCalculator.TranscriptRegion>[] overlapsList = new List[size];
//        int endLoop = size - 1;
//        float[] overlappedValues = new float[7];
        for (int i = startIndex; i <= endIndex; i++) {
            int index = i - startIndex;
            SourceRNARecord sourceRNARecord = records.get(index);
            if (relatedGenes.isEmpty()) {
                relatedGenes.add(sourceRNARecord.getNameOfGene());
            } else {
                if (!relatedGenes.get(relatedGenes.size() - 1).equals(sourceRNARecord.getNameOfGene())) {
                    relatedGenes.add(sourceRNARecord.getNameOfGene());
                }
            }
//            TranscriptCalculator calc = sourceRNARecord.getCalc();
//            calcs[i - startIndex] = calc;
//            DList<TranscriptCalculator.TranscriptRegion> overlaps = calc.overlap(sv);
//            cache.write(ASCIIUtility.toASCII(sourceRNARecord.geneRNAName(), Constant.CHAR_SET));
//            cache.write(Constant.COLON);
//            cache.write(ASCIIUtility.toASCII(calc.locateRange(overlaps, sv.getCoordinate()), Constant.CHAR_SET));
//
//            cache.write(Constant.AT);
//            overlapsList[i - startIndex] = overlaps;
//            calcs[i-startIndex].locateProportion(overlapsList[i-startIndex], sv, overlappedValues);
//            TranscriptCalculator.parseOverlapFloatDList(overlappedValues, cache);
//            if (i != endLoop) {
//                cache.write(Constant.SEMICOLON);
//            }
        }
        int size1 = relatedGenes.size();
        if (size1 >= MAX_OUTPUT_RECORD) {
            for (int j = 0; j < 2; j++) {
                cache.write(ASCIIUtility.toASCII(relatedGenes.get(j), Constant.CHAR_SET));
                cache.write(Constant.SEMICOLON);
            }
            cache.write(Constant.PERIOD);
            cache.write(Constant.PERIOD);
            cache.write(Constant.PERIOD);
            cache.write(Constant.SEMICOLON);
            cache.write(ASCIIUtility.toASCII(relatedGenes.get(size1 - 2), Constant.CHAR_SET));
            cache.write(Constant.SEMICOLON);
            cache.write(ASCIIUtility.toASCII(relatedGenes.get(size1 - 1), Constant.CHAR_SET));
        } else {
            for (int j = 0; j < size1; j++) {
                cache.write(ASCIIUtility.toASCII(relatedGenes.get(j), Constant.CHAR_SET));
                if (j != size1 - 1) {
                    cache.write(Constant.SEMICOLON);
                }
            }
        }
    }

}
