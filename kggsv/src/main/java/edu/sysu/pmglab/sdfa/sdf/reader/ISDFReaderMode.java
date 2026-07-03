package edu.sysu.pmglab.sdfa.sdf.reader;

import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.sdfa.SDFHeader;
import edu.sysu.pmglab.sdfa.SDFReaderOption;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

/**
 * @author Wenjie Peng
 * @create 2025-04-27 09:21
 * @description
 */
public interface ISDFReaderMode {

    default int indexOfCoordinate() {
        return 0;
    }

    default int indexOfLength() {
        return 1;
    }

    default int indexOfType() {
        return 2;
    }

    default int indexOfGT() {
        return 3;
    }

    default int indexOfGTMetrics() {
        return 4;
    }

    default int indexOfID() {
        return 5;
    }

    default int indexOfREF() {
        return 6;
    }

    default int indexOfALT() {
        return 7;
    }

    default int indexOfQUAL() {
        return 8;
    }

    default int indexOfFILTER() {
        return 9;
    }

    default int indexOfINFO() {
        return 10;
    }

    default int indexOfCSVLocation() {
        return 11;
    }

    default int indexOfAnnotationIndexes() {
        return 12;
    }

    FieldCollection getMandatoryFields();

    StandardDecompositionSV parse(BoxRecord record, SDFReaderOption option, SDFHeader header);

    SDFReaderMode instance();

    default void parseCSV(StandardDecompositionSV sdsv, IRecord record, SDFHeader header) {
        IntDList CSVLocation = record.get(indexOfCSVLocation());
        if (CSVLocation != null && !CSVLocation.isEmpty()) {
            if (sdsv.getCSVMarker() == -1) {
                // 第一次初始化SV的CSV marker和跨染色体列表
                int size = CSVLocation.size();
                sdsv.setCSVMarker(CSVLocation.get(0));
                Chromosome[] chromosomes = new Chromosome[size - 1];
                int currIndex = 0;
                for (int i = 1; i < size; i++) {
                    int index = CSVLocation.get(i);
                    if (index != -1) {
                        chromosomes[i - 1] = header.convertLocalChromosomeIndex2ChromosomeName(index);
                    } else {
                        currIndex = i - 1;
                        chromosomes[i - 1] = sdsv.getCoordinate().getChromosome();
                    }
                }
                sdsv.setSpanChromosomes(chromosomes);
                sdsv.getParent().rearrange(size - 1, sdsv, currIndex);
            }
        }
    }

    FieldMeta[] getMandatoryFieldArray();

    boolean contains(FieldMeta field);
}
