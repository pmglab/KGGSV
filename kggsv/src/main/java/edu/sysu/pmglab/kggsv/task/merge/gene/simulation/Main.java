package edu.sysu.pmglab.kggsv.task.merge.gene.simulation;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.calculator.TranscriptCalculator;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.FloatDList;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.writer.ChannelWriterStream;
import edu.sysu.pmglab.io.writer.WriterStream;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRNARecord;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.patr.simulation.GeneSelector;
import edu.sysu.pmglab.sdfa.patr.simulation.GlobalSVMerge;
import edu.sysu.pmglab.sdfa.patr.simulation.PhenotypeSimulator;
import edu.sysu.pmglab.sdfa.patr.simulation.SVSimulator;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-08-26 15:06
 * @description
 */
public class Main {
    public static void main(String[] args) throws IOException {
        // extra
        boolean mergedVCF = true;
        // option
        float h2 = 0f;
        float prevalence = 0.01f;
        float threshold = 0.01f;

        int simulation = 1000;
        int chooseSize = 1000;
        int sizeOfPopulation = 50000;
        int calculateIndex = TranscriptCalculator.EXON_INDEX;
        String regionName = TranscriptCalculator.getCalculationRegionNameByIndex(calculateIndex);
        // input
        String gnomADCCFFile = "/Users/wenjiepeng/Desktop/SDFA_4.1/test/patr/gnomAD_AF_info.sdf";
        String refGenomeFile = "/Users/wenjiepeng/Desktop/SDFA_4.1/test/annotation/resource/ccf/refGene_kggseq_version.txt.ccf";
        // output
        ByteStream cache = new ByteStream();
        String root = "/Users/wenjiepeng/Desktop/SDFA_4.1/test/patr/simulation_100/";
        String suffix = "sample_size_" + sizeOfPopulation +
                "_choose_size_" + chooseSize +
                "_h2_" + h2 +
                "_threshold_" + threshold +
                "_simulation_" + simulation +
                "_region_" + regionName;

        String phenotypePath = root + suffix + "_phenotype.txt";
        String outputRegionBasedFile = root + suffix + "_region_based_file.txt";
        // init
        SVSimulator svSimulator = new SVSimulator(LiveFile.of(gnomADCCFFile));
        GeneSelector geneSelector = new GeneSelector(LiveFile.of(refGenomeFile));
        PhenotypeSimulator phenotypeSimulator = new PhenotypeSimulator(h2, prevalence).setThreshold(threshold);

        WriterStream phenotypeWriter = new WriterStream(new ChannelWriterStream(new File(phenotypePath)));
        WriterStream regionWriter = new WriterStream(new ChannelWriterStream(new File(outputRegionBasedFile)));

        ProgressBar successBar = new ProgressBar.Builder()
                .setTextRenderer("Success Simulation")
                .setInitialMax(simulation * sizeOfPopulation)
                .start();
        int failCount = 0;
        int simulationIndex = 0;
        try {
            while (true) {
                // gene selection
                SourceRNARecord rnaRecord = geneSelector.randRecord();
                // global SV generation
                DList<StandardDecompositionSV> globalTrueSVList = svSimulator.randGlobalTrueSVList(rnaRecord, calculateIndex);
                if (globalTrueSVList == null){
                    continue;
                }
                // store true pan-annotation
                FloatDList truePopulationPanAnnotationList = FloatDList.init(sizeOfPopulation);
                // record true pan-annotation of different samples
                for (int sampleIndex = 0; sampleIndex < sizeOfPopulation; sampleIndex++) {
                    svSimulator.initSampleTrueSVList(sampleIndex);
                    truePopulationPanAnnotationList.add(svSimulator.calculate(sampleIndex));
                }
                // generate phenotypes and samples
                phenotypeSimulator.buildPhenotype(truePopulationPanAnnotationList).sample(chooseSize / 2);
                if (!phenotypeSimulator.finishDisease()) {
                    failCount++;
                    if (failCount % 10 == 0) {
                        LogBackOptions.getRootLogger().info("Fail " + failCount + " times simulation.");
                    }
                    continue;
                }
                successBar.step(sizeOfPopulation);
                // store the biased pan-annotation
                FloatDList biasPopulationPanAnnotationList = FloatDList.init(chooseSize);
                // store the merged SVs
                DList<StandardDecompositionSV> allSubjects = !mergedVCF ? null : DList.init();
                for (int chooseIndex = 0; chooseIndex < chooseSize; chooseIndex++) {
                    int sampleIndex = phenotypeSimulator.getSampleIndexBySampledIndex(chooseIndex);
                    DList<StandardDecompositionSV> biasedSVList = svSimulator.biasTrueSimulatedSVs(sampleIndex, chooseIndex);
                    if (mergedVCF && allSubjects != null) {
                        allSubjects.addAll(biasedSVList);
                    }
                    biasPopulationPanAnnotationList.add(geneSelector.calcPanAnnotation(biasedSVList, calculateIndex));
                }
                // write phenotype
                writePhenotype(phenotypeWriter, chooseSize, cache);
                // write region txt
                cache.write(ASCIIUtility.toASCII(biasPopulationPanAnnotationList.joinToString("\t"), Constant.CHAR_SET));
                cache.write(Constant.NEWLINE);
                regionWriter.write(cache.asBytes(false));
                cache.clear();
                regionWriter.flush();
                // obtain merged VCF
                if (mergedVCF) {
                    String mergedVCFPath = root + suffix + "_population_merged_simulation_" + simulationIndex + ".vcf";
                    WriterStream mergedVCFWriter = mergedVCF ? new WriterStream(new ChannelWriterStream(new File(mergedVCFPath))) : null;
                    GlobalSVMerge globalSVMerge = new GlobalSVMerge(allSubjects, cache, chooseSize);
                    globalSVMerge.merge();
                    mergedVCFWriter.write(cache.asBytes(false));
                    cache.clear();
                    mergedVCFWriter.flush();
                    mergedVCFWriter.close();
                }
                simulationIndex++;
                if (simulationIndex >= sizeOfPopulation) {
                    break;
                }
            }
        } finally {
            regionWriter.flush();
            phenotypeWriter.flush();

            regionWriter.close();
            phenotypeWriter.close();
        }
    }

    public static void writePhenotype(WriterStream writerStream, int chooseSize, ByteStream cache) throws IOException {
        for (int i = 0; i < chooseSize / 2; i++) {
            cache.write(Constant.ZERO);
            cache.write(Constant.TAB);
        }
        int endLoop = chooseSize / 2 - 1;
        for (int i = 0; i < chooseSize / 2; i++) {
            cache.write(Constant.ONE);
            if (i != endLoop) {
                cache.write(Constant.TAB);
            }
        }
        cache.write(Constant.NEWLINE);
        writerStream.write(cache.asBytes(false));
        cache.clear();
        writerStream.flush();
    }

}
