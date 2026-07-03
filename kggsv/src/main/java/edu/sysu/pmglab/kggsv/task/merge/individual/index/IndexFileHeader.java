package edu.sysu.pmglab.kggsv.task.merge.individual.index;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.meta.ECCOptions;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.bin.ChromosomeBin;

/**
 * @author Wenjie Peng
 * @create 2025-10-31 15:17
 * @description
 */
public class IndexFileHeader {
    IndexableSet<String> chromosomeList;
    DList<IntInterval> pointerRangeInEachChromosome;
    DList<IntInterval> minMaxCoordinateBinRangeInEachChromosome;

    public static String POINTER_TAG = "POINTER";
    public static String POSITION_TAG = "POSITION";
    public static String CHROMOSOME_TAG = "CHROMOSOME";

    public IndexFileHeader() {
        chromosomeList = new LinkedSet<>();
        pointerRangeInEachChromosome = DList.init();
        minMaxCoordinateBinRangeInEachChromosome = DList.init();
    }

    public static ECCOptions buildOptions(IndexFile indexFile) {
        ECCOptions options = new ECCOptions();
        IndexFileHeader header = indexFile.header;
        int startPointerOfIndexFile = 0, endPointerOfIndexFile = 0;
        IndexableSet<String> chromosomeNameList = new LinkedSet<>(indexFile.chromosomeBinMap.keySet());
        for (int i = 0; i < chromosomeNameList.size(); i++) {
            ChromosomeBin chromosomeBin = indexFile.chromosomeBinMap.get(chromosomeNameList.valueOf(i));
            int size = chromosomeBin.size();
            startPointerOfIndexFile = endPointerOfIndexFile;
            endPointerOfIndexFile += size;
            header.pointerRangeInEachChromosome.add(
                    new IntInterval(startPointerOfIndexFile, endPointerOfIndexFile)
            );
            header.minMaxCoordinateBinRangeInEachChromosome.add(
                    new IntInterval(
                            chromosomeBin.peek(0).getCoordinateStart(),
                            chromosomeBin.peek(size - 1).getCoordinateEnd()
                    )
            );
        }
        options.add(new ECCOptionItem(CHROMOSOME_TAG, FieldType.stringIndexableSet, chromosomeNameList));
        for (int i = 0; i < chromosomeNameList.size(); i++) {
            String chromosome = chromosomeNameList.valueOf(i);
            options.add(
                    new ECCOptionItem(
                            POINTER_TAG + "_" + chromosome,
                            FieldType.intInterval,
                            header.pointerRangeInEachChromosome.get(i)
                    )
            );
            options.add(
                    new ECCOptionItem(
                            POSITION_TAG + "_" + chromosome,
                            FieldType.intInterval,
                            header.minMaxCoordinateBinRangeInEachChromosome.get(i)
                    )
            );
        }
        return options;
    }

    public static IndexFileHeader parse(ECCOptions options) {
        IndexFileHeader indexFileHeader = new IndexFileHeader();
        ECCOptionItem metas = options.get(CHROMOSOME_TAG);
        if (metas == null) {
            return null;
        }
        IndexableSet<String> value = options.get(CHROMOSOME_TAG).value();
        indexFileHeader.chromosomeList.addAll(value);
        for (int i = 0; i < value.size(); i++) {
            String chromosome = value.valueOf(i);
            IntInterval var1 = options.get(POINTER_TAG + "_" + chromosome).value();
            IntInterval var2 = options.get(POSITION_TAG + "_" + chromosome).value();
            indexFileHeader.pointerRangeInEachChromosome.add(var1);
            indexFileHeader.minMaxCoordinateBinRangeInEachChromosome.add(var2);
        }
        return indexFileHeader;
    }

}
