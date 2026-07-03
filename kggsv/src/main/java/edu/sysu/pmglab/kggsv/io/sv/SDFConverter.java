package edu.sysu.pmglab.kggsv.io.sv;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.toolkit.option.bridge.IBridge;
import edu.sysu.pmglab.ecc.toolkit.option.input.InputOption;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.function.filter.Filter;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.IHardCallFilter;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.IHardCallJointFilter;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.genotyping.GTGenotyping;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.scanner.individual.Individual;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.sdfa.SDFOutputOption;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.genome.SV;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.input.vcf.VCFInputOption;
import edu.sysu.pmglab.sdfa.input.vcf.parser.genotype.StandardVCFGenotypeParser1;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.LongAdder;

/**
 * @author Wenjie Peng
 * @create 2025-11-27 11:15
 * @description
 */
@FunctionalInterface
public interface SDFConverter {
    AtomicBoolean showSVLoadInfo = new AtomicBoolean(true);
    AtomicInteger svLoadInfoShownCount = new AtomicInteger(0);
    AtomicInteger svLoadInfoMaxCount = new AtomicInteger(Integer.MAX_VALUE);

    static void configureSVLoadInfoQuota(int maxCount) {
        svLoadInfoShownCount.set(0);
        svLoadInfoMaxCount.set(Math.max(0, maxCount));
    }

    static boolean tryConsumeSVLoadInfoQuota() {
        while (true) {
            int shown = svLoadInfoShownCount.get();
            int max = svLoadInfoMaxCount.get();
            if (shown >= max) {
                return false;
            }
            if (svLoadInfoShownCount.compareAndSet(shown, shown + 1)) {
                return true;
            }
        }
    }

    static SDFReader convert2SDFByDefault(InputStream inputStream, LiveFile inputFilePath,
                                          File outputFile, int actualThreadNum) throws IOException {
        VCFInputOption vcfInputOption;
        GlobalFilterSummaryInConverter globalFilterSummaryInConverter = GlobalFilterSummaryInConverter.getInstance();
        if (inputStream != null) {
            vcfInputOption = new VCFInputOption(inputStream);
        } else {
            vcfInputOption = new VCFInputOption(inputFilePath.path());
        }
        Processor.addInput(vcfInputOption.setGenotypeParser(i -> {
                    StandardVCFGenotypeParser1 parser = new StandardVCFGenotypeParser1(i, false)
                            .addGenotyping(new GTGenotyping(true));
                    // Dynamically add genotype controllers
                    for (String keyword : globalFilterSummaryInConverter.getGenotypeControllers().keySet()) {
                        parser.addController(new IHardCallFilter() {
                            final IHardCallFilter controller = globalFilterSummaryInConverter.getGenotypeControllers().get(keyword).create();
                            final LongAdder counter = globalFilterSummaryInConverter.getGtyFilterCounters().get(keyword);

                            @Override
                            public String getKeyWord() {
                                return keyword;
                            }

                            @Override
                            public boolean filter(Bytes bytes, Genotype genotype) {
                                boolean retain = controller.filter(bytes, genotype);
                                if (globalFilterSummaryInConverter.isShowGTY_QCMetrics() && !retain) {
                                    counter.increment();
                                }
                                return retain;
                            }
                        });
                    }

                    for (String keyword : globalFilterSummaryInConverter.getGenotypeJointControllers().keySet()) {
                        parser.addJointController(new IHardCallJointFilter() {
                            final IHardCallJointFilter controller = globalFilterSummaryInConverter.getGenotypeJointControllers().get(keyword).create();
                            final LongAdder counter = globalFilterSummaryInConverter.getGtyFilterCounters().get(keyword);

                            @Override
                            public boolean filter(Individual individual, Genotype genotype) {
                                boolean retain = controller.filter(individual, genotype);
                                if (globalFilterSummaryInConverter.isShowGTY_QCMetrics() && !retain) {
                                    counter.increment();
                                }
                                return retain;
                            }

                            @Override
                            public boolean isApplicable(IndexableSet<String> metrics) {
                                return controller.isApplicable(metrics);
                            }
                        });
                    }

                    return parser;
                }))
                .setOutput(new SDFOutputOption(outputFile)
                                .addMeta(RefGenomeVersion.hg38 + "_CHROM", null) // Example meta, adjust as needed
                                .disableINFO(false)
                                .addIndividuals(vcfInputOption.getIndividuals())
                                // .addMetas(vcfInputOption.getMetas())
                                .disableGTMetrics(false)
//                , (inputs, output) -> {
                        // Copy subject and meta information from input to output
//                    output.addIndividuals(inputs.get(0).getIndividuals());
//                    output.addMetas(inputs.get(0).getMeta());
                )
                .bridge(() -> new IBridge<SV, StandardDecompositionSV, SDFOutputOption>() {
                    @Override
                    public void initialize(InputOption<SV> input, SDFOutputOption output) {
                    }

                    @Override
                    public DList<StandardDecompositionSV> bridges(long pointer, SV sv) {
                        // Apply variant-level filters
                        for (Filter<SV> controller : globalFilterSummaryInConverter.getVariantControllerInstances()) {
                            if (!controller.filter(sv)) {
                                return null; // Discard variant if it fails any filter
                            }
                        }
                        // Update shared counters (LongAdder is thread-safe and efficient)
                        if (globalFilterSummaryInConverter.isShowGTY_QCMetrics()) {
                            globalFilterSummaryInConverter.getTotalMissingGTY().add(sv.getGenotypes().counter().getAC(-1));
                            globalFilterSummaryInConverter.getTotalMissingGTY().add(sv.getGenotypes().size() * 2L);
                        }
                        return sv.getStandardDecompositionSVList();
                    }

                    @Override
                    public void release() {
                    }
                })
//                .aDListener(new Processor.InputOutputListener())
                .submit(actualThreadNum);

        // After successful conversion, record the task completion
        if (inputStream != null) {
            inputStream.close();
        }
        // Log summary information after conversion or loading
        SDFReader sdfReader = new SDFReader(LiveFile.of(outputFile.getAbsolutePath()));
        sdfReader.close();
        if (showSVLoadInfo.get() && tryConsumeSVLoadInfoQuota()) {
            KggAppRuntime.GlobalLogger.info("{} variants from {} are successfully converted/loaded to {}.",
                    sdfReader.numOfRecords(),
                    inputFilePath,
                    outputFile
            );
        }
        return sdfReader;
    }

    DList<SDFReader> convert(LiveFile inputPath, File outputDir) throws IOException;
}

