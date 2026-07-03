package edu.sysu.pmglab.sdfa.nagf.reference;

import edu.sysu.pmglab.easytools.container.sv.SDFManager;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.nagf.numeric.PSTROutputManager;
import edu.sysu.pmglab.sdfa.nagf.numeric.output.AbstractOutputNumericFeature;
import edu.sysu.pmglab.sdfa.nagf.numeric.output.OutputNumericGeneFeature;
import edu.sysu.pmglab.sdfa.nagf.numeric.output.OutputNumericRNAFeature;
import gnu.trove.map.hash.TObjectIntHashMap;
import edu.sysu.pmglab.sdfa.annotation.source.SourceHeader;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRNARecord;
import edu.sysu.pmglab.sdfa.nagf.AnnotatedSDFManager;
import edu.sysu.pmglab.sdfa.nagf.NAGFMode;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2024-11-15 01:14
 * @description manager the input and output of reference elements
 */
public class RefGenomicElementManager {
    SourceHeader header;
    protected IRecord record;
    protected ECCReader refGeneReader;
    protected boolean isPopulationMode = false;

    protected int sizeOfSample;
    protected boolean geneLevel;
    protected int numOfLoadRefRNA = 500;
    protected DList<RefRNAElement> loadedRNAList;
    protected TObjectIntHashMap<String> geneNameRNACountMap;
    protected AbstractOutputNumericFeature outputNumericFeatureInstance;

    protected static RefGenomicElementManager instance;

    protected RefGenomicElementManager(ECCReader refGeneReader, boolean geneLevel) {
        this.geneLevel = geneLevel;
        this.loadedRNAList = DList.init();
        this.refGeneReader = refGeneReader;
        this.record = refGeneReader.getRecord();
        this.header = SourceHeader.load(refGeneReader.getInputOption().getOptions());
        this.outputNumericFeatureInstance = geneLevel ? new OutputNumericGeneFeature() : new OutputNumericRNAFeature();
    }

    /**
     * load property transcripts from reference genome
     *
     * @param minRefIndex the min pointer
     * @param maxRefIndex the max pointer
     * @return the property pointer interval for loading; if more than the max pointer, return null
     */
    public IntInterval loadRefRNA(int minRefIndex, int maxRefIndex, boolean geneLevel) throws IOException {
        int numOfRecords = (int) refGeneReader.getInputOption().numOfRecords();
        if (refGeneReader.isClosed() || minRefIndex >= numOfRecords) {
            // closed or has read all
            return null;
        }
        int trueMaxRefIndex = Math.min(maxRefIndex, numOfRecords);
        if (trueMaxRefIndex <= minRefIndex) {
            return null;
        }
        // load new reference transcripts
        int numOfLoadedRNAInCurrLoop = 0;
        int numOfPreLoadedRNAList = loadedRNAList.size();
        for (; numOfLoadedRNAInCurrLoop < trueMaxRefIndex - minRefIndex; numOfLoadedRNAInCurrLoop++) {
            boolean read = refGeneReader.read(record);
            if (!read) {
                break;
            }
            if (numOfPreLoadedRNAList <= numOfLoadedRNAInCurrLoop) {
                // 当加载数量超过已有容器容量时, 需要进行扩容
                loadedRNAList.add(new RefRNAElement(sizeOfSample));
            }
            SourceRNARecord rnaRecord = SourceRNARecord.load(record, header);
            if (geneLevel) {
                processForGeneLevelLoad(rnaRecord, geneNameRNACountMap);
            }
            loadedRNAList.get(numOfLoadedRNAInCurrLoop).setRnaRecord(rnaRecord);
        }
        if (geneLevel) {
            while (geneNameRNACountMap.size() != 0) {
                // 存在某些基因的RNA没有被加载
                boolean read = refGeneReader.read(record);
                if (!read) {
                    break;
                }
                if (numOfPreLoadedRNAList <= numOfLoadedRNAInCurrLoop) {
                    // 当加载数量超过已有容器容量时, 需要进行扩容
                    loadedRNAList.add(new RefRNAElement(sizeOfSample));
                    numOfPreLoadedRNAList++;
                }
                SourceRNARecord rnaRecord = SourceRNARecord.load(record, header);
                processForGeneLevelLoad(rnaRecord, geneNameRNACountMap);
                loadedRNAList.get(numOfLoadedRNAInCurrLoop).setRnaRecord(rnaRecord);
                numOfLoadedRNAInCurrLoop++;
                trueMaxRefIndex++;
            }
        }
        // 删除没有复用的部分
        int numToRemove = loadedRNAList.size() - numOfLoadedRNAInCurrLoop;
        for (int i = 0; i < numToRemove; i++) {
            RefRNAElement refRNAElement = loadedRNAList.popLast();
            refRNAElement = null;
        }
        //endregion
        return new IntInterval(minRefIndex, trueMaxRefIndex);
    }

    public void processForGeneLevelLoad(SourceRNARecord rnaRecord, TObjectIntHashMap<String> geneNameRNACountMap) {
        int numOfRNAForGene = rnaRecord.getNumOfRNAForGene();
        if (numOfRNAForGene != 1) {
            String nameOfGene = rnaRecord.getNameOfGene();
            int currNumOfRNAForGene = geneNameRNACountMap.get(nameOfGene);
            if (currNumOfRNAForGene == -1) {
                geneNameRNACountMap.put(nameOfGene, numOfRNAForGene);
            } else if (currNumOfRNAForGene == rnaRecord.getIndexOfRNA() + 1) {
                geneNameRNACountMap.remove(nameOfGene);
            }
        }
    }

    public static RefGenomicElementManager getInstance() {
        return instance;
    }

    /**
     * update current SDSV index in all related RNA elements
     *
     * @param startIndexOfRNA
     * @param endIndexOfRNA
     * @param fileID
     * @param indexOfSDSVInCache
     */
    public void updateRelatedSDSVInRefRNA(int startIndexOfRNA, int endIndexOfRNA, int fileID, int indexOfSDSVInCache) {
        for (int i = startIndexOfRNA; i <= endIndexOfRNA; i++) {
            loadedRNAList.get(i).updateRelatedSDSVIndex(fileID, indexOfSDSVInCache);
        }
    }

    /**
     * set the size of loading RNAs in a batch
     *
     * @param numOfLoadRefRNA
     * @return
     */
    public RefGenomicElementManager setNumOfLoadRefRNA(int numOfLoadRefRNA) {
        this.numOfLoadRefRNA = numOfLoadRefRNA;
        if (geneLevel) {
            geneNameRNACountMap = new TObjectIntHashMap<>((int) (1.5 * numOfLoadRefRNA), 0.75f, -1);
        }
        return this;
    }

    /**
     * accept one numeric feature and write out
     *
     * @throws IOException
     */
    public void calcNumericValues() throws IOException {
        // try to extract an output element from list
        boolean containOutput;
        while (outputNumericFeatureInstance.acceptOne(loadedRNAList)) {
            if (isPopulationMode) {
                containOutput = outputNumericFeatureInstance.calcForPopulationVCF();
            } else {
                containOutput = outputNumericFeatureInstance.calcForMultiVCF();
            }
            if (containOutput) {
                PSTROutputManager.getInstance().write(outputNumericFeatureInstance);
            }
        }
    }

    /**
     * prepare for numeric annotation:
     * 1. initialize the reference genome file and determine whether to use gene or RNA as a line output;
     * 2. initialize the output file and its header;
     * 3. specify the number of output columns and the calculation and filter functions for numeric annotation;
     * if not multiple file input, `initHeader()` and `setSizeOfSample()` need to be overridden
     *
     * @param refGenomePath reference genome file
     * @param outputDir     output dir
     * @param geneLevel     line format
     * @throws IOException
     */
    public static RefGenomicElementManager init(File refGenomePath, File outputDir, boolean geneLevel, NAGFMode mode) throws IOException {
        if (instance != null) {
            return instance;
        }
        int sizeOfSample = SDFManager.getInstance().numOfFileSize();
        boolean isOnePopulationMode = mode == NAGFMode.One_Population_VCF;
        if (isOnePopulationMode) {
            sizeOfSample = AnnotatedSDFManager.getInstance().getReaderByIndex(0).getIndividuals().size();
        }
        instance = new RefGenomicElementManager(new ECCReader(new ECCTable(LiveFile.of(refGenomePath.getAbsolutePath()))), geneLevel)
                .setSizeOfSample(sizeOfSample)
                .setMode(mode);
        instance.outputNumericFeatureInstance.initSampleSize(sizeOfSample);
        PSTROutputManager.of(sizeOfSample, 7, isOnePopulationMode, outputDir, false).initHeader(geneLevel);
        return instance;
    }


    /**
     * 1. specify the output columns;
     * 2. specify the calculation and filter functions for numeric annotation;
     *
     * @param sizeOfSample
     */
    public RefGenomicElementManager setSizeOfSample(int sizeOfSample) {
        this.sizeOfSample = sizeOfSample;
        return this;
    }

    public RefGenomicElementManager setMode(NAGFMode mode) {
        this.isPopulationMode = mode == NAGFMode.One_Population_VCF;
        return this;
    }
}
