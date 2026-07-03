package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.interval.DoubleInterval;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCTableLoader;
import edu.sysu.pmglab.ecc.chunk.config.OptionConfig;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.meta.ECCOptionUtils;
import edu.sysu.pmglab.ecc.meta.ECCOptions;
import edu.sysu.pmglab.ecc.toolkit.option.bridge.IBridge;
import edu.sysu.pmglab.ecc.toolkit.option.input.InputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.VCFInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.GECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.target.PackedEntryTarget;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.function.configurator.BiConfigurator;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.genotype.GenotypeModel;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.container.DosageGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.container.VCFMetricGenotypes;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.MetricGenotypeParser;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.ADFilter;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.DPFilter;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.IDosageFilter;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.genotyping.IGenotyping;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.scanner.Metric;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.scanner.individual.Individual;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.genomic.GenomicInput;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.livefile.LocalFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.Utility;
import edu.sysu.pmglab.kgg.io.UniqueFileNameGenerator;
import edu.sysu.pmglab.kgg.option.RuntimeOptions;
import edu.sysu.pmglab.kgg.option.VCFQualityControlOptions;
import edu.sysu.pmglab.objectpool.LazyObjectArray;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.packer.writer.PackerWriter;
import edu.sysu.pmglab.progressbar.MultiProgressBar;
import edu.sysu.pmglab.progressbar.TextProgressRenderers;

import java.io.File;
import java.io.IOException;
import java.text.DecimalFormat;
import java.util.Arrays;
import java.util.Optional;
import java.util.concurrent.atomic.LongAdder;
import java.util.function.Supplier;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;

/**
 * 将 VCF 文件转换为 GTB 文件的任务对象
 * 最终输出: OutputFileNameSet.class 对象
 * <p>
 * --input file0 -> /kggsnv_putput/ConvertVCF2GECCTask/
 * --input file1 file2 -> /kggsnv_putput/ConvertVCF2GECCTask/PreConvertedTask/ -> /kggsnv_putput/ConvertVCF2GECCTask/
 * --input file3 file4 -> /kggsnv_putput/ConvertVCF2GECCTask/PreConvertedTask/ -> /kggsnv_putput/ConvertVCF2GECCTask/
 */
public class ConvertVCF2GECCTask implements ITask {
    /**
     * 输入文件名
     */
    final GenomicInput<LiveFile> vcfs;

    /**
     * 输出文件夹
     */
    final File outputDir;


    RuntimeOptions runtimeOptions;
    VCFQualityControlOptions vcfSuppOptions;

    /**
     * 将 MAF 文件转换为 GTB 文件
     *
     * @param vcfs      输入文件信息 (待转换文件)
     * @param workspace 输出数据文件夹, 由上层任务决定
     */
    public ConvertVCF2GECCTask(VCFQualityControlOptions vcfSuppOptions, RuntimeOptions runtimeOptions, GenomicInput<LiveFile> vcfs, File workspace) {
        this.outputDir = FileUtils.getSubFile(workspace, this.getClass().getSimpleName());

        FileUtils.ensureDirExists(this.outputDir);
        this.vcfs = vcfs;
        this.runtimeOptions = runtimeOptions;
        this.vcfSuppOptions = vcfSuppOptions;
    }


    public void execute(Status status, Context context) throws Exception, Error {
        final VCFQualityControlOptions.GenotypeParserWithListener gtyParser = vcfSuppOptions.getGenotypeParser();
        final VCFQualityControlOptions.VariantControllerWithListener variantFilterInVCF = vcfSuppOptions.getVariantController();
        // final VariantParserWithListener variantFilterOverall = ...

        // 使用 LongAdder 替代 AtomicLong
        LongAdder totalMissingGTY = new LongAdder();
        LongAdder totalOriginGTY = new LongAdder();

        LongAdder filteredVariantNum = new LongAdder();

        DList<ECCTable> convertedInputFiles = DList.init();
        boolean isConverted = false;
        String fileExtensionName = runtimeOptions.packGtyData ? ".gecc.pack" : ".gecc";

        for (int sourceIndex = 0; sourceIndex < this.vcfs.numOfSources(); sourceIndex++) {
            LiveFile vcf = this.vcfs.getSource(sourceIndex);
            File currentOutputFile = new File(this.outputDir, UniqueFileNameGenerator.generateWithExtension(vcf, fileExtensionName, "vcf", "vcf.gz", "vcf.bgz"));
            TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(vcf), digest());

            Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);
            // && outputPathOpt.get().getPath().equals(currentOutputFile.getCanonicalPath())
            if (outputPathOpt.isPresent()) {
                Packer packer = new Packer();
                LiveFile reuseOutput = new LocalFile(outputPathOpt.get());
                packer.unpack(reuseOutput, LiveFile.of(reuseOutput.path() + ".pix"));
                reuseOutput = packer.get(0);
                //Assume there is only one ecc

                ECCTable output = new ECCTableLoader().addRecordsFrom(reuseOutput).addOptionsFrom(reuseOutput, new OptionConfig() {
                    @Override
                    public Iterable<ECCOptionItem> convert(LiveFile source, ECCOptions options) {
                        return ECCOptionUtils.include(options, VariantPlugin.INDIVIDUAL_OPTION_KEY, VariantPlugin.INDEXER.getName());
                    }
                }).addOption(ECCOptionItem.of("GECC_SOURCE_PATH", outputPathOpt.get().getPath())).build();


                IndexableSet<String> outputIndividuals = output.attach(VariantPlugin.class).getIndividuals();
                boolean individualEquals = outputIndividuals.size() == this.vcfs.getIndividuals().size();
                if (individualEquals) {
                    for (int i = 0; i < outputIndividuals.size(); i++) {
                        if (!outputIndividuals.valueOf(i).equals(this.vcfs.getIndividuals().valueOf(i))) {
                            individualEquals = false;
                            break;
                        }
                    }
                }

                if (individualEquals) {
                    convertedInputFiles.add(output);
                    continue;
                } else {
                    FileUtils.delete(currentOutputFile);
                }
            }
            //outputPathOpt.ifPresent(file -> currentOutputFile = file);

//            if (this.vcfs.useCache()) {
//                currentOutputFile = FileUtils.getSubFile(this.outputDir, vcf.getName());
//                if (currentOutputFile.exists()) {
//                }
//            }

            if (FileUtils.isBGZCompressed(vcf)) {
                if (!FileUtils.withExtension(vcf.path(), ".gz", ".bgz")) {
                    KggAppRuntime.GlobalLogger.warn("The file {} is compressed in blocks but not standard extension name!", vcf.path());
                }
            } else if (FileUtils.isGZCompressed(vcf)) {
                KggAppRuntime.GlobalLogger.warn("The file {} is NOT compressed in (64KB likely) blocks and cannot be processed in parallel!", vcf.name());
                if (!FileUtils.withExtension(vcf.path(), ".gz", ".bgz")) {
                    KggAppRuntime.GlobalLogger.warn("The file {} is compressed in GZIP but not standard extension name!", vcf.path());
                }
            }


            try (MultiProgressBar bar = new MultiProgressBar.Builder().setRenderers(new TextProgressRenderers().add("Input", "variants", true).add("Output", "variants", true)).start()) {
                GECCOutputOption outputOption;
                PackerWriter packer = null;
                if (runtimeOptions.packGtyData) {
                    packer = new PackerWriter(currentOutputFile.getCanonicalPath());
                    String uid = currentOutputFile.getName();
                    uid = uid.substring(0, uid.lastIndexOf('.'));
                    outputOption = new GECCOutputOption(new PackedEntryTarget(packer, uid)
                            .setCrypto(runtimeOptions.getCryptoMethod(), runtimeOptions.getCryptoKey(currentOutputFile.getName(), 12)));
                } else {
                    outputOption = new GECCOutputOption(currentOutputFile);
                }

                if (vcfSuppOptions.gtyModel == GenotypeModel.DOSAGE) {
                    Processor.addInput(new VCFInputOption(vcf).setGenotypeParser((s) -> new MetricGenotypeParser(s, false)))
                            .setOutput(outputOption).
                            configureWithFirstInput((BiConfigurator<VCFInputOption, GECCOutputOption>) (input, output) -> {
                                output.addIndividuals(input.getIndividuals());
                                output.addOption(ECCOptionItem.of("GECC_SOURCE_PATH", currentOutputFile.getPath()));
                            }).setTaskPerThread(10).bridge(() -> new IBridge<Variant, Variant, GECCOutputOption>() {
                                final DList<IGenotyping> genotypings = DList.init();
                                final DList<IDosageFilter> allFilters = DList.init();
                                final DList<IDosageFilter> activeFilters = DList.init();
                                LazyObjectArray<DosageGenotypes> reusedGenotypes;

                                @Override
                                public void initialize(InputOption<Variant> input, GECCOutputOption output) throws IOException {
                                    for (Supplier<IGenotyping> genotyping : vcfSuppOptions.typings) {
                                        genotypings.add(genotyping.get());
                                    }
                                    reusedGenotypes = new LazyObjectArray<>(() -> new DosageGenotypes(output.numOfIndividuals()));

                                    if (!vcfSuppOptions.disableQC) {
                                        if (vcfSuppOptions.gtyDp != 0) {
                                            allFilters.add(new DPFilter(vcfSuppOptions.gtyDp));
                                            allFilters.add(new ADFilter(vcfSuppOptions.gtyDp));
                                        }
                                    }
                                }

                                @Override
                                public Iterable<Variant> bridges(long pointer, Variant variant) throws IOException {
                                    bar.step(1, 0);
                                    DList<Variant> standards = DList.init();
                                    VCFMetricGenotypes sourceGty = (VCFMetricGenotypes) variant.getGenotypes();

                                    IGenotyping active = null;
                                    for (IGenotyping genotyping : genotypings) {
                                        if (sourceGty.containsMetric(genotyping.getKeyWord())) {
                                            active = genotyping;
                                            break;
                                        }
                                    }

                                    int activeIndex = active == null ? -1 : sourceGty.indexOfMetric(active.getKeyWord());

                                    activeFilters.clear();
                                    for (IDosageFilter filter : allFilters) {
                                        if (sourceGty.containsMetric(filter.getKeyWord())) {
                                            activeFilters.add(filter);
                                        }
                                    }

                                    reusedGenotypes.resize(variant.numOfAlleles() - 1);
                                    for (int i = 1; i < variant.numOfAlleles(); i++) {
                                        String ref = variant.alleleOfIndex(0);
                                        String alt = variant.alleleOfIndex(i);

                                        DosageGenotypes gty = reusedGenotypes.get(i - 1);
                                        if (activeIndex != -1) {
                                            for (int j = 0; j < gty.size(); j++) {
                                                Individual individual = sourceGty.getIndividual(j);
                                                float dosage = Float.NaN;

                                                if (!individual.isEmpty()) {
                                                    Metric metric = individual.get(activeIndex);
                                                    dosage = active.asDosage(metric.asBytes(), i);
                                                    if (!Float.isNaN(dosage)) {
                                                        for (IDosageFilter filter : activeFilters) {
                                                            if (!filter.filter(individual.get(filter.getKeyWord()).asBytes(), dosage)) {
                                                                dosage = Float.NaN;
                                                                break;
                                                            }
                                                        }
                                                    }
                                                }

                                                gty.setDosage(j, dosage);
                                            }
                                        }

                                        Variant standard = new Variant(variant.getCoordinate()).addAllele(ref).addAllele(alt).setGenotypes(gty);

                                        if (!variantFilterInVCF.filter(standard)) {
                                            filteredVariantNum.increment();
                                            continue;
                                        }

//                                        totalMissingGTY.add(2L * input.getGenotypes().counter().count(Genotype.MISSING) +
//                                                input.getGenotypes().counter().count(genotype -> genotype.getAN() == 1));
//                                        totalOriginGTY.add(input.getGenotypes().size() * 2L);

                                        bar.step(0, 1);
                                        standards.add(standard);
                                    }

                                    reusedGenotypes.clear();
                                    return standards;
                                }

                                @Override
                                public void release() {
                                    reusedGenotypes.close();
                                }
                            }).submit(runtimeOptions.threads);
                    isConverted = true;
                } else {
                    Processor.addInput(new VCFInputOption(vcf).setGenotypeParser(gtyParser)).
                            setOutput(outputOption).configureWithFirstInput((BiConfigurator<VCFInputOption, GECCOutputOption>) (input, output) -> {
                        output.addIndividuals(input.getIndividuals());
                        output.addOption(ECCOptionItem.of("GECC_SOURCE_PATH", currentOutputFile.getPath()));
                    }).setTaskPerThread(20).bridge(() -> new IBridge<Variant, Variant, GECCOutputOption>() {
                        @Override
                        public Variant bridge(long pointer, Variant input) {
                            bar.step(1, 0);
                            if (!variantFilterInVCF.filter(input)) {
                                filteredVariantNum.increment();
                                return null;
                            }

                            totalMissingGTY.add(2L * input.getGenotypes().counter().count(Genotype.MISSING) + input.getGenotypes().counter().count(genotype -> genotype.getAN() == 1));
                            totalOriginGTY.add(input.getGenotypes().size() * 2L);

                            bar.step(0, 1);
                            return input;
                        }
                    }).submit(runtimeOptions.threads);
                    isConverted = true;
                }
                if (packer != null) {
                    packer.close();
                }
            }
            ECCTable output;
            if (runtimeOptions.packGtyData) {
                Packer packer = new Packer();
                packer.unpack(LiveFile.of(currentOutputFile.getCanonicalPath()),
                        LiveFile.of(currentOutputFile.getCanonicalPath() + ".pix"));
                //Assume there is only one ecc
                output = new ECCTable(packer.get(0));
            } else {
                output = new ECCTable(currentOutputFile);
            }

            convertedInputFiles.add(output);
            completeTaskResult.setOutputPath(currentOutputFile.getCanonicalPath());
            globalTaskTracker().recordTaskCompletion(completeTaskResult);
            KggAppRuntime.GlobalLogger.info("{} variants of {} subjects that passed QC are stored in {} with {} coordinates.\n", output.numOfRecords(), this.vcfs.numOfIndividuals(), currentOutputFile, this.vcfs.refGenomeVersion());
        }

        this.vcfs.setECCTables(convertedInputFiles.toArray(new ECCTable[0]));

        String outQCInfo = "";
        if (!vcfSuppOptions.disableQC) {
            if (totalOriginGTY.sum() > 0) {
                outQCInfo += "\n  " + totalMissingGTY + "/" + totalOriginGTY + "(" + new DecimalFormat("#.##%").format(((double) totalMissingGTY.sum()) / totalOriginGTY.sum()) + ")" + " genotypes with low quality are changed to non-call";
            }

            if (filteredVariantNum.sum() > 0) {
                outQCInfo += "\n  " + filteredVariantNum.sum() + " variants are excluded by variant-level QC in VCF.";
            }

            if (vcfSuppOptions.showGTY_QCMetrics) {
                long count = gtyParser.count("GQ");
                if (count > 0) {
                    outQCInfo += "\n  " + count + " genotypes with low quality (Phred Quality Score < " + vcfSuppOptions.gtyGq + ") are changed to non-call";
                }

                count = gtyParser.count("DP");
                if (count > 0) {
                    outQCInfo += "\n  " + count + " genotypes with read depth < " + vcfSuppOptions.gtyDp + " are changed to non-call";
                }

                count = gtyParser.count("PL");
                if (count > 0) {
                    // LPL
                    outQCInfo += "\n  " + count + " genotypes with high probability to be confusing (Phred-scaled likelihoods < " + vcfSuppOptions.gtyPl + ") are changed to non-call";
                }
                count = gtyParser.count("AD");
                if (count > 0) {
                    outQCInfo += "\n  " + count + " genotypes with the fraction of the reads carrying alternative allele > " + vcfSuppOptions.gtyAdHomRef + " at a reference-allele homozygous genotype" + " or < " + vcfSuppOptions.gtyAdHomAlt + " at an alternative-allele homozygous genotype" + " or < " + vcfSuppOptions.gtyAdHet + " at a heterozygous genotype are changed to non-call";
                }
            }

            long count = variantFilterInVCF.count("MQ");
            if (count > 0) {
                outQCInfo += "\n  " + count + " variants with low mapping quality (mapping quality score < " + vcfSuppOptions.mq + ") are excluded";
            }

            // QUAL
            count = variantFilterInVCF.count("QUAL");
            if (count > 0) {
                outQCInfo += "\n  " + count + " variants with low sequencing quality (Phred Quality Score < " + vcfSuppOptions.qual + ") are excluded";
            }

            // FS
            count = variantFilterInVCF.count("FS");
            if (count > 0) {
                outQCInfo += "\n  " + count + " variants with the overall strand bias Phred-scaled p-value (using Fisher's exact test) over " + vcfSuppOptions.fs + " are excluded";
            }


            // AF
            count = variantFilterInVCF.count("AF");
            if (count > 0) {
                DoubleInterval value = vcfSuppOptions.af;
                outQCInfo += "\n  " + count + " variants with the alternative allele frequency (AF) outside the range [" + value.start() + "," + value.end() + "] are excluded";
            }

            // AC
            count = variantFilterInVCF.count("AC");
            if (count > 0) {
                IntInterval value = vcfSuppOptions.ac;
                outQCInfo += "\n  " + count + " variants with the alternative allele count (AC) outside the range [" + value.start() + "," + value.end() + "] are excluded";
            }

            // AN
            count = variantFilterInVCF.count("AN");
            if (count > 0) {
                IntInterval value = vcfSuppOptions.an;
                outQCInfo += "\n  " + count + " variants with the non-missing allele number (AN) outside the range [" + value.start() + "," + value.end() + "] are excluded";
            }

            // FILTER
            count = variantFilterInVCF.count("FILTER");
//            if (count > 0) {
//                DList<String> value = vcfSuppOptions.seqFilter;
//                outQCInfo += "\n  " + count + " variants NOT with the filter label [" + value.joinToString(",") + "] are excluded";
//            }


//                if (countSeqInfo.sum() > 0) {
//                    outQCInfo += "\n  " + countSeqInfo.sum() + " variants with the information field contain or do not contain (starts with ^) " + options.value("--seq-info") + " are excluded";
//                }
            if (!outQCInfo.isEmpty()) {
                KggAppRuntime.GlobalLogger.info("Quality Control Summaries: {}", outQCInfo);
            }
        }

        context.put("UpdatedBaseVariantSet", isConverted);
        //in the updated version, there is always only a vcf file

        // 多个文件输入时, 需要检查样本顺序和数量是否一致
        // 设置全局上下文容器参数
        context.put("ConvertedInputGECCWithGty", vcfs);
    }

    private String digest() {
        DList<Supplier<IGenotyping>> typings = vcfSuppOptions.typings;
        StringBuilder outQCInfo = new StringBuilder();
        for (Supplier<IGenotyping> supplier : typings) {
            IGenotyping genotyping = supplier.get();
            if (genotyping != null) {
                outQCInfo.append(genotyping.getKeyWord()).append("|");
            }
        }

        String codes = vcfs.getFileUniqueCharacters() + "|" + outQCInfo + vcfSuppOptions.disableQC + "|" + vcfSuppOptions.gtyGq + "|" + vcfSuppOptions.gtyDp + "|" + vcfSuppOptions.gtyAdHomRef + "|" + vcfSuppOptions.gtyAdHomAlt + "|" + vcfSuppOptions.gtyAdHet + "|" + vcfSuppOptions.gtyPl + "|" + vcfSuppOptions.af + "|" + vcfSuppOptions.ac + "|" + vcfSuppOptions.an + "|" + Arrays.toString(vcfSuppOptions.infoQC) + "|" + vcfSuppOptions.mq + "|" + vcfSuppOptions.fs + "|" + vcfSuppOptions.gtyModel + "|" + vcfSuppOptions.phased + "|" + vcfSuppOptions.qual;
        return ITrack.digest(codes);
        //   vcfSuppOptions.seqFilter);
    }
}
