package edu.sysu.pmglab.sdfa.nagf.numeric;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.calculator.TranscriptCalculator;
import edu.sysu.pmglab.easytools.container.sv.SDFManager;
import edu.sysu.pmglab.easytools.container.sv.SingleSDFManager;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.FloatDList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.writer.ChannelWriterStream;
import edu.sysu.pmglab.io.writer.WriterStream;
import edu.sysu.pmglab.sdfa.nagf.numeric.output.AbstractOutputNumericFeature;
import edu.sysu.pmglab.sdfa.nagf.numeric.process.AffectedNumericConvertor;
import edu.sysu.pmglab.sdfa.nagf.numeric.process.AffectedNumericFilter;
import edu.sysu.pmglab.sdfa.nagf.AnnotatedSDFManager;

import java.io.File;
import java.io.IOException;
import java.util.Arrays;
import java.util.HashSet;

/**
 * @author Wenjie Peng
 * @create 2025-10-19 17:08
 * @description
 */
public class PSTROutputManager {
    final int sampleSize;
    final int regionSize;
    final boolean textMode;
    int regionStartColInECC = 5;
    final boolean isOnePopulationMode;

    final Bytes TEXT_EMPTY_COL_IN_LINE;
    final float[] ECC_EMPTY_REGION_FLOAT_LIST;

    File eccOutputFile;
    DList<FloatDList> eccCache;
    private ECCWriter eccWriter;
    private ECCOutputOption eccOutputOption;

    File textOutputFile;
    ByteStream textCache;
    private WriterStream textWriter;

    private static PSTROutputManager instance = null;
    private static final String INDIVIDUAL_TAG = "INDIVIDUAL";

    private PSTROutputManager(int sampleSize, int regionSize, boolean isOnePopulationMode,
                              File outputDir, boolean textMode) throws IOException {
        this.textMode = textMode;
        this.sampleSize = sampleSize;
        this.regionSize = regionSize;
        this.isOnePopulationMode = isOnePopulationMode;
        this.eccOutputFile = FileUtils.getSubFile(outputDir, "gene_pstr.ecc");
        this.textOutputFile = FileUtils.getSubFile(outputDir, "gene_pstr.tsv");
        // init for ecc
        eccCache = DList.init(regionSize);
        eccOutputOption = new ECCOutputOption(eccOutputFile);
        for (int i = 0; i < regionSize; i++) {
            eccCache.add(FloatDList.wrap(new float[sampleSize]));
        }
        ECC_EMPTY_REGION_FLOAT_LIST = new float[sampleSize];

        // init for text
        if (textMode) {
            textWriter = new WriterStream(new ChannelWriterStream(textOutputFile));
            textCache = new ByteStream();
            for (int i = 0; i < regionSize; i++) {
                textCache.write(Constant.ZERO);
                if (i != regionSize - 1) {
                    textCache.write(Constant.COMMA);
                }
            }
            TEXT_EMPTY_COL_IN_LINE = textCache.asBytes(true);
            textCache.clear();
        } else {
            textCache = null;
            textWriter = null;
            TEXT_EMPTY_COL_IN_LINE = null;
        }
    }

    public static final PSTROutputManager of(int sampleSize, int regionSize, boolean isOnePopulationMode,
                                             File outputDir, boolean textMode) throws IOException {
        if (instance != null) {
            return instance;
        }
        return (instance = new PSTROutputManager(sampleSize, regionSize, isOnePopulationMode, outputDir, textMode));
    }

    public void write(AbstractOutputNumericFeature numericFeature) throws IOException {
        int endLoop = sampleSize - 1;
        boolean hasAnnotation = false;
        BoxRecord record = eccWriter.getRecord();
        numericFeature.writeFeatureInfo(record);
        if (textMode) numericFeature.writeFeatureInfo(textCache);
        AffectedNumericFilter affectedNumericFilter = numericFeature.getAffectedNumericFilter();
        DList<float[]> numericValueListInOutputLine = numericFeature.getNumericValueListInOutputLine();
        AffectedNumericConvertor affectedNumericConvertor = numericFeature.getAffectedNumericConvertor();
        boolean needFilter = affectedNumericFilter != null;

        for (int sampleIndex = 0; sampleIndex < sampleSize; sampleIndex++) {
            float[] curr = numericValueListInOutputLine.get(sampleIndex);
            if (!needFilter || affectedNumericFilter.filter(curr)) {
                hasAnnotation = true;
            }
            merge2RegionBySampleIndex(sampleIndex, curr);
            if (textMode) {
                affectedNumericConvertor.convertTo(curr, textCache);
                textCache.write(sampleIndex != endLoop ? Constant.TAB : Constant.NEWLINE);
            }
            Arrays.fill(curr, 0);
        }
        if (hasAnnotation) {
            processECCWriteAndClear(record, true);
//            if (textMode) {
//                processTextWriterAndClear(numericValueListInOutputLine, relatedFileIndexSet);
//            }
        } else {
            processECCWriteAndClear(record, false);
//            if (textMode) textCache.clear();
        }
    }


    private void merge2RegionBySampleIndex(int individualIndex, float[] individualPanAnnotation) {
        for (int i = 0; i < individualPanAnnotation.length; i++) {
            eccCache.get(i).set(individualIndex, individualPanAnnotation[i]);
        }
    }

    private void processECCWriteAndClear(IRecord record, boolean write) throws IOException {
        if (write) {
            for (int i = regionStartColInECC; i < regionStartColInECC + regionSize; i++) {
                record.set(i, eccCache.get(i - regionStartColInECC));
            }
            eccWriter.write(record);
        }
        for (int i = 0; i < regionSize; i++) {
            FloatDList var = eccCache.get(i);
            for (int j = 0; j < sampleSize; j++) {
                var.set(j, 0);
            }
        }
    }

    private void processTextWriterAndClear(DList<float[]> numericValueListInOutputLine, IntDList updateFileIndexSet) throws IOException {
        textWriter.write(textCache.asBytes(false));
        for (int i = 0; i < updateFileIndexSet.size(); i++) {
            int updatedSampleID = updateFileIndexSet.get(i);
            Arrays.fill(numericValueListInOutputLine.get(updatedSampleID), 0);
        }
    }

    public void finishNAGFProcess() throws IOException {
        if (textMode) textWriter.close();
        eccWriter.close();
        eccCache = null;
        LogBackOptions.getRootLogger().info("The PSTR program finished.");
    }

    public void initHeader(boolean geneLevel) throws IOException {
        AnnotatedSDFManager annotatedSDFManager = AnnotatedSDFManager.getInstance();
        int fileSize = SDFManager.getInstance().numOfFileSize();
        if (geneLevel) {
            // gene level
            if (textMode) textWriter.write(ASCIIUtility.toASCII("#Gene\tIsCoding\t", Constant.CHAR_SET));
            eccOutputOption.addField("Gene", "StartPosition", FieldType.varInt32)
                    .addField("Gene", "EndPosition", FieldType.varInt32)
                    .addField("Gene", "Name", FieldType.string)
                    .addField("Gene", "IsCoding", FieldType.string);
            for (int i = 0; i < regionSize; i++) {
                eccOutputOption.addField("Region", TranscriptCalculator.getCalculationRegionNameByIndex(i), FieldType.float32List);
            }
        } else {
            // rna level
            if (textMode) textWriter.write(ASCIIUtility.toASCII("#Gene\tRNA\tIsCoding\t", Constant.CHAR_SET));
            eccOutputOption.addField("Gene", "name", FieldType.string)
                    .addField("Gene", "RNA", FieldType.string)
                    .addField("Gene", "isCoding", FieldType.string);
        }
        eccWriter = eccOutputOption.instance();
        if (isOnePopulationMode) {
            IndexableSet<String> individuals = annotatedSDFManager.getReaderByIndex(0).getIndividuals();
            eccWriter.addOption(new ECCOptionItem(INDIVIDUAL_TAG, FieldType.stringIndexableSet, individuals));
            int sampleSize = individuals.size();
            if (textMode) {
                for (int i = 0; i < sampleSize; i++) {
                    textWriter.write(ASCIIUtility.toASCII(individuals.valueOf(i), Constant.CHAR_SET));
                    textWriter.write(i != sampleSize - 1 ? Constant.TAB : Constant.NEWLINE);
                }
            }
        } else {
            boolean overlap = false;
            HashSet<String> sampleNameSet = new HashSet<>();
            DList<String> sampleNames = DList.init(fileSize);
            for (int i = 0; i < fileSize; i++) {
                SingleSDFManager singleSDFManager = SDFManager.getInstance().getFileManagers().valueOf(i);
                IndexableSet<String> individuals = singleSDFManager.getIndividuals();
                if (individuals == null && singleSDFManager.isFromPacker()) {
                    String name = singleSDFManager.getReader().getFile().name();
                    sampleNames.add(name);
                    sampleNameSet.add(name);
                } else {
                    int size = individuals.size();
                    for (int j = 0; j < size; j++) {
                        String sample = individuals.valueOf(j).toString();
                        if (sampleNameSet.contains(sample)) {
                            overlap = true;
                            break;
                        }
                        sampleNames.add(sample);
                        sampleNameSet.add(sample);
                    }
                    if (overlap) {
                        break;
                    }
                }
            }
            IndexableSet<String> individualNames = new LinkedSet<>();
            if (sampleNames.size() != fileSize) {
                // sample name overlaps
                sampleNames.close();
                for (int i = 0; i < fileSize; i++) {
                    String fileName = annotatedSDFManager.getReaderByIndex(i).getFile().path();
                    if (textMode) {
                        textWriter.write(ASCIIUtility.toASCII(fileName, Constant.CHAR_SET));
                        textWriter.write(i != fileSize - 1 ? Constant.TAB : Constant.NEWLINE);
                    }
                    individualNames.add(fileName);
                }
                eccWriter.addOption(new ECCOptionItem(INDIVIDUAL_TAG, FieldType.stringIndexableSet, individualNames));
            } else {
                if (textMode) {
                    for (int i = 0; i < fileSize; i++) {
                        textWriter.write(ASCIIUtility.toASCII(sampleNames.get(i), Constant.CHAR_SET));
                        textWriter.write(i != fileSize - 1 ? Constant.TAB : Constant.NEWLINE);
                    }
                }
                individualNames.addAll(sampleNames);
                eccWriter.addOption(new ECCOptionItem(INDIVIDUAL_TAG, FieldType.stringIndexableSet, individualNames));
                sampleNames.close();
            }
        }
    }

    public static PSTROutputManager getInstance() {
        return instance;
    }
}
