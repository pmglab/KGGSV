package edu.sysu.pmglab.kggsv.task.merge.gene.output;

import edu.sysu.pmglab.easytools.calculator.TranscriptCalculator;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.FloatDList;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.kggsv.task.merge.gene.calculation.GeneImpactAggregator;
import edu.sysu.pmglab.kggsv.task.merge.gene.collection.RefGeneElement;

import java.io.File;
import java.io.IOException;
import java.util.concurrent.atomic.AtomicBoolean;

/**
 * @author Wenjie Peng
 * @create 2025-12-27 16:00
 * @description
 */
public class PanAnnotationGeneOutputManager {
    IRecord record;
    ECCWriter writer;
    AtomicBoolean[] updateStatus;
    int dimension, numOfIndividuals;
    // 一共有N个维度,所有样本的同一个维度存储在一个FloatDList中
    volatile DList<float[]> panAnnotationInGeneCalculatedDimension;

    FloatDList emptyCache;

    private static volatile PanAnnotationGeneOutputManager INSTANCE;

    public static PanAnnotationGeneOutputManager init(int numOfIndividuals, File outputECCFile) throws IOException {
        if (INSTANCE == null) {
            int dimension = GeneImpactAggregator.getInstance().getOutputDimension();
            INSTANCE = new PanAnnotationGeneOutputManager();

            INSTANCE.dimension = dimension;
            INSTANCE.numOfIndividuals = numOfIndividuals;
            INSTANCE.updateStatus = new AtomicBoolean[dimension];
            INSTANCE.emptyCache = FloatDList.wrap(new float[numOfIndividuals]);
            INSTANCE.panAnnotationInGeneCalculatedDimension = DList.init(dimension);
            for (int i = 0; i < dimension; i++) {
                INSTANCE.updateStatus[i] = new AtomicBoolean(false);
                INSTANCE.panAnnotationInGeneCalculatedDimension.add(new float[numOfIndividuals]);
            }
            ECCOutputOption eccOutputOption = new ECCOutputOption(outputECCFile)
                    .addField("Gene", "Chromosome", FieldType.string)
                    .addField("Gene", "StartPosition", FieldType.varInt32)
                    .addField("Gene", "EndPosition", FieldType.varInt32)
                    .addField("Gene", "Name", FieldType.string)
                    .addField("Gene", "IsCoding", FieldType.string);
            for (int i = 0; i < INSTANCE.dimension; i++) {
                eccOutputOption.addField("Region", TranscriptCalculator.getCalculationRegionNameByIndex(i), FieldType.float32List);
            }
            INSTANCE.writer = eccOutputOption.instance();
            INSTANCE.record = INSTANCE.writer.getRecord();
        }
        return INSTANCE;
    }

    public void setPanAnnotationValueByIndividualIndex(int individualIndex, float[] values) {
        for (int i = 0; i < dimension; i++) {
            float value = values[i];
            if (value != 0f) {
                updateStatus[i].set(true);
            }
            panAnnotationInGeneCalculatedDimension.get(i)[individualIndex] = value;
        }
    }

    public void outputCurrentPanAnnotation(RefGeneElement geneElement) throws IOException {
        boolean output = false;
        for (int i = 0; i < dimension; i++) {
            if (updateStatus[i].get()) {
                output = true;
                float[] dimensionArray = panAnnotationInGeneCalculatedDimension.get(i);
                record.set(5 + i, FloatDList.wrap(dimensionArray, 0, dimensionArray.length));
            } else {
                record.set(5 + i, emptyCache);
            }
        }
        if (output) {
            record.set(0, geneElement.getChromosomeName());
            record.set(1, geneElement.getStartPos());
            record.set(2, geneElement.getEndPos());
            record.set(3, geneElement.getGeneName());
            record.set(4, geneElement.getCodingSituation());
            writer.write(record);
            for (int i = 0; i < dimension; i++) {
                if (updateStatus[i].get()) {
                    updateStatus[i].set(false);
                }
            }
        }
    }

    public void finish() throws IOException {
        writer.close();
    }
}
