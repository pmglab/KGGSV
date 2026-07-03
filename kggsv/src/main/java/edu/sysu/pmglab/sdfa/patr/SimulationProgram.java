package edu.sysu.pmglab.sdfa.patr;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.calculator.TranscriptCalculator;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.commandparser.CommandProgram;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.FloatDList;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.writer.ChannelWriterStream;
import edu.sysu.pmglab.io.writer.WriterStream;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.patr.simulation.GeneSelector;
import edu.sysu.pmglab.sdfa.patr.simulation.GlobalSVMerge;
import edu.sysu.pmglab.sdfa.patr.simulation.PhenotypeSimulator;
import edu.sysu.pmglab.sdfa.patr.simulation.SVSimulator;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRNARecord;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.merge.output.MultiSSVOutputter;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-08-30 07:58
 * @description
 */
public class SimulationProgram extends CommandProgram {
    @Option(names = {"--output-dir", "-o"}, required = true)
    String outputDir;
    @Option(names = {"--gnomAD-file"}, required = true)
    String gnomADFile;
    @Option(names = {"--refGene-file"}, required = true)
    String genomeFile;
    @Option(names = {"--h2"})
    float h2 = 0.001f;
    @Option(names = {"--prevalence"})
    float prevalence = 0.01f;
    @Option(names = {"--threshold"})
    float threshold = 0.01f;
    @Option(names = {"--simulation-times"})
    int simulation = 1000;
    @Option(names = {"--choose-size"})
    int chooseSize = 1000;
    @Option(names = {"--population-size"})
    int sizeOfPopulation = 250000;

    @Option(names = {"--region"})
    String region = "exon";


    public static void main(String[] args) throws IOException {
        MultiSSVOutputter.dropSupportReads();
        SimulationProgram program = new SimulationProgram();
        program.parse(args);
        // extra
        boolean mergedVCF = true;
        // option
        float h2 = program.h2;
        float threshold = program.threshold;
        float prevalence = program.prevalence;

        String regionName = program.region;
        int simulation = program.simulation;
        int chooseSize = program.chooseSize;
        int sizeOfPopulation = program.sizeOfPopulation;
        int calculateIndex = TranscriptCalculator.indexOfCalculationRegionName(program.region);
        // input
        String gnomADCCFFile = program.gnomADFile;
        String refGenomeFile = program.genomeFile;
        // output
        ByteStream cache = new ByteStream();
        String root = program.outputDir;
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
                if (globalTrueSVList == null) {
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
//                        LogBackOptions.getRootLogger().info("Fail " + failCount + " times simulation.");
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
                    writeHeader(mergedVCFWriter, chooseSize);
                    GlobalSVMerge globalSVMerge = new GlobalSVMerge(allSubjects, cache, chooseSize);
                    globalSVMerge.merge();
                    mergedVCFWriter.write(cache.asBytes(false));
                    cache.clear();
                    mergedVCFWriter.flush();
                    mergedVCFWriter.close();
                }
                simulationIndex++;
                if (simulationIndex >= simulation) {
                    break;
                }
            }
        } finally {
            regionWriter.flush();
            regionWriter.close();

            phenotypeWriter.flush();
            phenotypeWriter.close();
        }
    }

    private static void writeHeader(WriterStream mergedVCFWriter, int chooseSize) throws IOException {
        mergedVCFWriter.write(ASCIIUtility.toASCII("##fileformat=VCFv4.2",Constant.CHAR_SET));
        mergedVCFWriter.write(Constant.NEWLINE);
        ByteStream cache = new ByteStream();
        cache.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t".getBytes());
        for (int i = 0; i < chooseSize; i++) {
            cache.write(("SAMPLE_"+(i+1)).getBytes());
            if (i != chooseSize-1){
                cache.write(Constant.TAB);
            }
        }
        mergedVCFWriter.write(cache.asBytes(false));
        mergedVCFWriter.write(Constant.NEWLINE);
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
