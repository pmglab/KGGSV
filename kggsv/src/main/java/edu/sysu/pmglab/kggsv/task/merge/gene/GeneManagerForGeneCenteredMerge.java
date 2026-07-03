package edu.sysu.pmglab.kggsv.task.merge.gene;

import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.kggsv.task.merge.gene.collection.RefGeneElement;
import edu.sysu.pmglab.kggsv.task.merge.gene.collection.SourceRNARecordWithSVRange;
import edu.sysu.pmglab.sdfa.annotation.source.SourceHeader;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRNARecord;
import gnu.trove.map.hash.TObjectIntHashMap;

import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-12-27 13:47
 * @description
 */
public class GeneManagerForGeneCenteredMerge {
    int numOfLoadedRNA;
    SourceHeader header;
    int numOfIndividuals = -1;
    ECCReader refGenomeReader;
    DList<RefGeneElement> loadedGeneBatch = DList.init();
    DList<RefGeneElement> reusableGeneBatch = DList.init();
    DList<SourceRNARecordWithSVRange> reusableRNABatch = DList.init();
    TObjectIntHashMap<String> geneNameRNACountMap = new TObjectIntHashMap<>(100, 0.75f, -1);
    TObjectIntHashMap<String> geneNameGeneIndexMap = new TObjectIntHashMap<>(100, 0.75f, -1);

    private static volatile GeneManagerForGeneCenteredMerge instance = null;

    private GeneManagerForGeneCenteredMerge() {
    }

    public static GeneManagerForGeneCenteredMerge init(String refGenomeFilePath, int numOfLoadedRNA) throws IOException {
        if (instance == null) {
            instance = new GeneManagerForGeneCenteredMerge();
            try {
                instance.numOfLoadedRNA = numOfLoadedRNA;
                ECCTable table = new ECCTable(refGenomeFilePath);
                instance.refGenomeReader = new ECCReader(table);
                instance.header = SourceHeader.load(table.getOptions());
                instance.numOfIndividuals = IndividualManagerForGeneCenteredMerge.getInstance().numOfIndividuals();
            } catch (IOException e) {
                throw new UnsupportedOperationException("The reference genome file could not be read.");
            }
        }
        return instance;
    }

    public IntInterval loadRefRNA(int minRefIndex, int maxRefIndex) throws IOException {
        int numOfRecords = (int) refGenomeReader.getInputOption().numOfRecords();
        if (refGenomeReader.isClosed() || minRefIndex >= numOfRecords) {
            // 完成收集
            return null;
        }
        int trueMaxRefIndex = Math.min(maxRefIndex, numOfRecords);
        if (trueMaxRefIndex <= minRefIndex) {
            return null;
        }
        IRecord record = refGenomeReader.getRecord();
        int numOfLoadedRNAInCurrLoop = 0;
        for (; numOfLoadedRNAInCurrLoop < trueMaxRefIndex - minRefIndex; numOfLoadedRNAInCurrLoop++) {
            boolean read = refGenomeReader.read(record);
            if (!read) {
                break;
            }
            SourceRNARecord rnaRecord = SourceRNARecord.load(record, header);
            collectRNA(numOfLoadedRNAInCurrLoop, rnaRecord);
        }
        while (!geneNameRNACountMap.isEmpty()) {
            // 存在某些基因的RNA没有被加载
            boolean read = refGenomeReader.read(record);
            if (!read) {
                break;
            }
            SourceRNARecord rnaRecord = SourceRNARecord.load(record, header);
            collectRNA(numOfLoadedRNAInCurrLoop, rnaRecord);
            trueMaxRefIndex++;
            numOfLoadedRNAInCurrLoop++;
        }
        // 避免在高频 IO 循环里强制触发 GC（会显著拉高 CPU 且增加停顿）
        return new IntInterval(minRefIndex, trueMaxRefIndex);
    }

    private void collectRNA(int index, SourceRNARecord rnaRecord) {
        RefGeneElement refGeneElement;
        int numOfRNAForGene = rnaRecord.getNumOfRNAForGene();
        String nameOfGene = rnaRecord.getNameOfGene();
        if (numOfRNAForGene == 1) {
            // 单RNA基因，直接添加
            refGeneElement = fetchGeneElement(nameOfGene);
            refGeneElement.addRNARecord(index, fetchRNARecord(rnaRecord));
            loadedGeneBatch.add(refGeneElement);
            return;
        }
        // 多RNA基因
        int rnaCountInMap = geneNameRNACountMap.get(nameOfGene);
        if (rnaCountInMap == -1) {
            // 第一次遇到该基因
            refGeneElement = fetchGeneElement(nameOfGene);
            refGeneElement.addRNARecord(index, fetchRNARecord(rnaRecord));
            loadedGeneBatch.add(refGeneElement);
            geneNameRNACountMap.put(nameOfGene, numOfRNAForGene);
            geneNameGeneIndexMap.put(nameOfGene, loadedGeneBatch.size() - 1);
        } else {
            // 已存在该基因
            refGeneElement = loadedGeneBatch.get(geneNameGeneIndexMap.get(nameOfGene));
            int currRNAIndex = rnaRecord.getIndexOfRNA();
            refGeneElement.addRNARecord(index, fetchRNARecord(rnaRecord));
            // 检查是否已收集完该基因的所有RNA
            if (currRNAIndex == numOfRNAForGene - 1) {
                geneNameRNACountMap.remove(nameOfGene);
                geneNameGeneIndexMap.remove(nameOfGene);
            }
        }
    }

    public long numOfAllRNAs() {
        return refGenomeReader.getInputOption().numOfRecords();
    }

    public void cycle() {
        while (!loadedGeneBatch.isEmpty()) {
            RefGeneElement refGeneElement = loadedGeneBatch.popFirst();
            reusableGeneBatch.add(refGeneElement);
            DList<SourceRNARecordWithSVRange> relatedRNAList = refGeneElement.getRelatedRNAList();
            while (!relatedRNAList.isEmpty()) {
                reusableRNABatch.add(relatedRNAList.popFirst());
            }
        }
    }

    private RefGeneElement fetchGeneElement(String geneName) {
        RefGeneElement refGeneElement;
        if (reusableGeneBatch.isEmpty()) {
            refGeneElement = new RefGeneElement(geneName);
        } else {
            refGeneElement = reusableGeneBatch.popFirst();
            refGeneElement.setGeneName(geneName);
            refGeneElement.clear();
        }
        return refGeneElement;
    }

    private SourceRNARecordWithSVRange fetchRNARecord(SourceRNARecord rnaRecord) {
        SourceRNARecordWithSVRange rnaRecordWithSVRange;
        if (!reusableRNABatch.isEmpty()) {
            rnaRecordWithSVRange = reusableRNABatch.popFirst();
            rnaRecordWithSVRange.init(rnaRecord);
        } else {
            rnaRecordWithSVRange = new SourceRNARecordWithSVRange(rnaRecord, numOfIndividuals);
        }
        return rnaRecordWithSVRange;
    }
}
