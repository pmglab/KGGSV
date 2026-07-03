package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.interval.FloatInterval;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.toolkit.option.bridge.IBridge;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.InputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.GECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.target.PackedEntryTarget;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.function.configurator.BiConfigurator;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.counter.ICounter;
import edu.sysu.pmglab.gecc.qualitycontrol.HardyWeinbergCalculator;
import edu.sysu.pmglab.gecc.toolkit.liftover.LiftOver;
import edu.sysu.pmglab.io.*;
import edu.sysu.pmglab.io.genomic.GenomicInput;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.option.KggIoOptionBundles;
import edu.sysu.pmglab.kgg.setting.GlobalAnnotationGenomeVersion;
import edu.sysu.pmglab.packer.PackedEntry;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.packer.TaggedFile;
import edu.sysu.pmglab.packer.writer.PackerWriter;
import edu.sysu.pmglab.progressbar.MultiProgressBar;
import edu.sysu.pmglab.progressbar.TextProgressRenderers;

import java.io.File;
import java.util.HashMap;
import java.util.Map;
import java.util.Optional;
import java.util.Set;
import java.util.concurrent.atomic.LongAdder;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;

/**
 * 第一步：生成基础注释文件。
 * 负责读取VCF/GTB，处理样本（包括读取ped文件），执行通用QC，并计算全体样本的统计数据。
 */
public class GenerateAnnotationBaseTask implements ITask {
    final DList<GenomicInput<?>> inputs;
    final File outputGTYFile;
    final boolean needGTY;
    final FieldMeta RefHomGtyNum_ALL = FieldMeta.of("GTY_SUM@RefHomGtyNum_ALL", FieldType.varInt32);
    final FieldMeta HetGtyNum_ALL = FieldMeta.of("GTY_SUM@HetGtyNum_ALL", FieldType.varInt32);
    final FieldMeta AltHomGtyNum_ALL = FieldMeta.of("GTY_SUM@AltHomGtyNum_ALL", FieldType.varInt32);
    final FieldMeta MissingGtyNum_ALL = FieldMeta.of("GTY_SUM@MissingGtyNum_ALL", FieldType.varInt32);
    final FieldMeta NonMissingGtyNum_ALL = FieldMeta.of("GTY_SUM@NonMissingGtyNum_ALL", FieldType.varInt32);
    final FieldMeta AltAlleleFreq_ALL = FieldMeta.of("GTY_SUM@A1F", FieldType.float32);
    final KggIoOptionBundles io;
    final boolean appendAltAlleleFreq;
    File outputFile;


    public GenerateAnnotationBaseTask(KggIoOptionBundles io, File outputDir, boolean needGTY, GenomicInput<?>[] inputs) {
        this(io, outputDir, needGTY, inputs, false);
    }

    public GenerateAnnotationBaseTask(KggIoOptionBundles io, File outputDir, boolean needGTY, GenomicInput<?>[] inputs,
                                      boolean appendAltAlleleFreq) {
        outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
        FileUtils.ensureDirExists(outputDir);

        this.inputs = DList.wrap(inputs);
        // 使用一个更明确的中间文件名
        if (io.runtimeOptions.packGtyData) {
            this.outputGTYFile = new File(FileUtils.getSubFile(outputDir.getPath(), OutputFileNameSet.getAnnotationGtyFileName()) + ".pack");
        } else {
            this.outputGTYFile = new File(FileUtils.getSubFile(outputDir.getPath(), OutputFileNameSet.getAnnotationGtyFileName()));
        }
        this.outputFile = new File(FileUtils.getSubFile(outputDir.getPath(), OutputFileNameSet.getAnnotationFileName()));

        this.needGTY = needGTY;
        this.io = io;
        this.appendAltAlleleFreq = appendAltAlleleFreq;
    }

    @Override
    public void execute(Status status, Context context) throws Exception {
        boolean anyLiftover = false;
        IndexableSet<String> allIndividualsFromGtyInputs = new LinkedSet<>();
        for (GenomicInput<?> input : this.inputs) {
            allIndividualsFromGtyInputs.addAll(input.getIndividuals());
            if (input.refGenomeVersion() != GlobalAnnotationGenomeVersion.refGenomeVersion) {
                anyLiftover = true;
            }
        }

        IntDList gtbIDofPedSubs;
        int allSubjectsSize;
        boolean noPedFile = false;

        // 解析表型文件（如果提供）
        IndexableSet<String> allIndividualsFromPedFamInputs;
        InputPhenotypeFileSet pedPhenoFileSet = io.inputOptions.phenoFileSet;
        if (pedPhenoFileSet != null) {
            GlobalPedIndividuals.append(pedPhenoFileSet);
            KggAppRuntime.GlobalLogger.info("Using {} phenotype name(s): {}; {} covariable name(s): {}", GlobalPedIndividuals.getPhenotypeNames().size(), GlobalPedIndividuals.getPhenotypeNames(),
                    GlobalPedIndividuals.getCovariableNames().size(), GlobalPedIndividuals.getCovariableNames());
            Set<String> subjectWithNas = GlobalPedIndividuals.getSubjectWithNas();
            if (!subjectWithNas.isEmpty()) {
                StringBuilder builder = new StringBuilder();
                int len = 2, inc = 0;
                for (String subject : subjectWithNas) {
                    builder.append(subject);
                    builder.append(", ");
                    inc++;
                    if (inc > len) {
                        break;
                    }
                }
                if (!builder.isEmpty()) {
                    builder.delete(builder.length() - 2, builder.length());
                }
                if (subjectWithNas.size() > len) {
                    builder.append(", ...");
                }

                KggAppRuntime.GlobalLogger.warn("The following {} subject IDs are ignored due to missing phenotype or covariable values: {}", subjectWithNas.size(), builder);
            }

            allIndividualsFromPedFamInputs = GlobalPedIndividuals.getIndividuals().getUIDs();
            gtbIDofPedSubs = allIndividualsFromPedFamInputs.findIndicesIn(allIndividualsFromGtyInputs);
            int subjectNum = GlobalPedIndividuals.size();

            if (gtbIDofPedSubs == null) {
                gtbIDofPedSubs = IntDList.init();
                for (int i = 0; i < subjectNum; i++) gtbIDofPedSubs.add(i);
            } else {
                IntDList unavailableIDs = IntDList.copyOf(gtbIDofPedSubs.where(value -> value == -1));
                if (unavailableIDs.size() == subjectNum) {
                    KggAppRuntime.GlobalLogger.error("All subject IDs in the ped-file are unavailable in genotype file. Aborting.");
                    System.exit(-1);
                }
                IndexableSet<String> unavailableUIDs = new LinkedSet<>();
                if (!unavailableIDs.isEmpty()) {
                    try (ByteStream buffer = new ByteStream()) {
                        for (int i = 0; i < unavailableIDs.size(); i++) {
                            String UID = GlobalPedIndividuals.getIndividuals().getUIDs().valueOf(unavailableIDs.get(i));
                            unavailableUIDs.add(UID);
                            if (i < 10) {
                                buffer.putText(UID);
                                buffer.putText(", ");
                            }
                        }

                        if (unavailableIDs.size() > 10) {
                            buffer.putText(" ...");
                        }
                        int n = GlobalPedIndividuals.removeUnavailableUIDs(unavailableUIDs);
                        allIndividualsFromPedFamInputs = GlobalPedIndividuals.getIndividuals().getUIDs();
                        gtbIDofPedSubs = allIndividualsFromPedFamInputs.findIndicesIn(allIndividualsFromGtyInputs);
                        KggAppRuntime.GlobalLogger.warn("The following {} subject IDs in pedigree file are unavailable in genotype file and REMOVED:\n{}", unavailableIDs.size(), buffer.asBytes());
                    }
                }
            }

            //the unavailable UIDs are removed by  GlobalPedIndividuals.removeUnavailableUIDs
            allSubjectsSize = gtbIDofPedSubs.size();
            KggAppRuntime.GlobalLogger.info("{} subjects with genotypes are available for analysis.", allSubjectsSize);
            context.put("gtbIDofPedSubs", gtbIDofPedSubs);
        } else {
            allIndividualsFromPedFamInputs = null;

            noPedFile = true;
            gtbIDofPedSubs = null;
            allSubjectsSize = allIndividualsFromGtyInputs.size();
            if (needGTY) {
                GlobalPedIndividuals.appendUniqueIDs(allIndividualsFromGtyInputs);
                KggAppRuntime.GlobalLogger.info("{} subjects with genotypes are available in the genotype file(s).", allSubjectsSize);
            }
        }

        // 将样本信息传递给下一个任务
        context.put("allSubjectsSize", allSubjectsSize);
        context.put("noPedFile", noPedFile);

        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        if (updatedVariantSet == null) updatedVariantSet = false;
        boolean needRedo = updatedVariantSet;

        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(),
                ITrack.digest(pedPhenoFileSet == null ? "." : pedPhenoFileSet.hashCodeSetting()), digest(allIndividualsFromPedFamInputs));
        Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);
        needRedo = needRedo || outputPathOpt.isEmpty();
        if (!needRedo) {
            context.put("AnnotationBaseVariantFile", outputFile);
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
            context.put("AnnotationBaseVariantGtyFile", outputGTYFile);
            return;
        }

        LongAdder countSnp = new LongAdder(), countIndel = new LongAdder(), countAlleleNum = new LongAdder();
        LongAdder countHweFail = new LongAdder(), countObsFail = new LongAdder(), countMaf = new LongAdder(), countAlt = new LongAdder(), countMinAC = new LongAdder();
        LongAdder countExcludedByRegionExcludes = new LongAdder(), countExcludedByRegionIncludes = new LongAdder(), countExcludedByLiftOverFail = new LongAdder();
        LongAdder countComplementaryAllele = new LongAdder();


        DList<FieldMeta> fieldMetasToAdd = DList.init();
        fieldMetasToAdd.add(RefHomGtyNum_ALL);
        fieldMetasToAdd.add(HetGtyNum_ALL);
        fieldMetasToAdd.add(AltHomGtyNum_ALL);
        fieldMetasToAdd.add(MissingGtyNum_ALL);
        fieldMetasToAdd.add(NonMissingGtyNum_ALL);
        if (appendAltAlleleFreq) {
            fieldMetasToAdd.add(AltAlleleFreq_ALL);
        }

        // 设置通用QC参数
        boolean needHweFilter = !Double.isNaN(io.popupQCOptions.hwe) && allSubjectsSize > 0;
        double hweThreshold = needHweFilter ? io.popupQCOptions.hwe : 0;
        boolean needNonMissingRateFilter = !Double.isNaN(io.popupQCOptions.minObsRate) && allSubjectsSize > 0;
        float nonMissingRate = needNonMissingRateFilter ? io.popupQCOptions.minObsRate : 0;
        boolean needLocalMafFilter = io.popupQCOptions.localMaf != null && allSubjectsSize > 0;
        FloatInterval localMafCut = needLocalMafFilter ? io.popupQCOptions.localMaf : null;
        boolean needLocalAltFilter = io.popupQCOptions.localAf != null && allSubjectsSize > 0;
        FloatInterval localAltCut = needLocalAltFilter ? io.popupQCOptions.localAf : null;

        boolean isOnlySNP = io.genomicQCOptions.onlySnp;
        boolean isOnlyIndel = io.genomicQCOptions.onlyIndel;
        boolean excludeComplementaryAllele = io.genomicQCOptions.excludeComplementaryAllele;
        IntInterval alleleNumbers = io.genomicQCOptions.rangeOfAlleleNum;
        int minAC = io.popupQCOptions.localAltCount;
        int threadNum = io.runtimeOptions.threads;

        String sourceGtyFilePath = needGTY ? outputGTYFile.getCanonicalPath() : null;

        IntDList finalGtbIDofPedSubs = gtbIDofPedSubs;
        DList<String> gtySourceFileIDs = DList.init();
        GECCOutputOption geccOutputOption = new GECCOutputOption(this.outputFile);
        PackerWriter packerWriter = null;
        if (needGTY) {
            gtySourceFileIDs.add(sourceGtyFilePath);
            packerWriter = new PackerWriter(outputGTYFile.getCanonicalPath());
            String fileNameTag = outputGTYFile.getName();
            fileNameTag = fileNameTag.substring(0, fileNameTag.lastIndexOf('.'));
            geccOutputOption = new GECCOutputOption(new PackedEntryTarget(packerWriter, fileNameTag)
                    .setCrypto(io.runtimeOptions.getCryptoMethod(), io.runtimeOptions.getCryptoKey(outputGTYFile.getName(), 12)));
        }
        int finalAllSubjectsSize = allSubjectsSize;
        try (MultiProgressBar bar = new MultiProgressBar.Builder().setRenderers(new TextProgressRenderers().add("Input", "variants").add("Output", "variants")).start();) {
            Map<InputOption<Variant>, GenomicInput<?>> inputMapper = new HashMap<>();
            DList<GECCInputOption> inputs = DList.init();
            for (GenomicInput<?> input : this.inputs) {
                for (ECCTable ecc : input.getStandardECCTables()) {
                    if (ecc.numOfRecords() > 0) {
                        GECCInputOption option = new GECCInputOption(ecc);
                        inputMapper.put(option, input);
                        inputs.add(option);
                    }
                }
            }

            Processor.addInputs(inputs)
                    .setOutput(geccOutputOption.addField("SOURCE", "FILE_ID", FieldType.string)
                                    .addField("SOURCE", "FILE_POINTER", FieldType.varInt64)
                                    .addField(anyLiftover ? FieldMeta.of("ORIGINAL_GENOME_VERSION", FieldType.string) : null).addField(anyLiftover ? FieldMeta.of("ORIGINAL_CHROM", FieldType.chromosome) : null).addField(anyLiftover ? FieldMeta.of("ORIGINAL_POS", FieldType.varInt32) : null).addMeta("SourcePath", outputFile.getCanonicalPath()).addFields(fieldMetasToAdd).addIndividuals(allIndividualsFromPedFamInputs == null ? allIndividualsFromGtyInputs : allIndividualsFromPedFamInputs)
                            //.addOption(ECCOptionItem.of(VariantPlugin.INDIVIDUAL_OPTION_KEY, allIndividualsFromGtyInputs))
                    )
                    .bridge(() -> new IBridge<Variant, Variant, GECCOutputOption>() {
                        String geccPath;
                        LiftOver liftOver;
                        RefGenomeVersion refG;
                        Map<Chromosome, IntIntervalTree<Void>> excludes;
                        Map<Chromosome, IntIntervalTree<Void>> includes;
                        IndexableSet<String> currentIndividuals;
                        IntDList individualsMasker;

                        @Override
                        public void initialize(InputOption<Variant> input, GECCOutputOption output) {
                            GECCInputOption gecc = (GECCInputOption) input;
                            GenomicInput<?> g = inputMapper.get(input);
                            refG = g.refGenomeVersion();
                            liftOver = g.refGenomeVersion().to(GlobalAnnotationGenomeVersion.refGenomeVersion);
//                            excludes = g.getExcludedRegion();
//                            includes = g.getIncludedRegion();
                            if (io.genomicQCOptions.excludedRegions == null || io.genomicQCOptions.excludedRegions.isEmpty()) {
                                excludes = null;
                            } else {
                                excludes = io.genomicQCOptions.excludedRegions;
                            }
                            if (io.genomicQCOptions.includedRegions == null || io.genomicQCOptions.includedRegions.isEmpty()) {
                                includes = null;
                            } else {
                                includes = io.genomicQCOptions.includedRegions;
                            }
                            currentIndividuals = gecc.getIndividuals();
                            if (!needGTY) {
                                gtySourceFileIDs.add(geccPath = gecc.getOptions().getValue("GECC_SOURCE_PATH"));
                            }

                            individualsMasker = allIndividualsFromGtyInputs.findIndicesIn(currentIndividuals);
                        }

                        @Override
                        public Iterable<Variant> bridges(long pointer, Variant variant) {
                            try {
                                variant.setGenotypes(variant.getGenotypes().subGenotypes(individualsMasker));
                                bar.step(1, 0);

                                variant.prune();

                                if (excludes != null) {
                                    IntIntervalTree<?> region = excludes.get(variant.getChromosome());
                                    if (region != null) {
                                        if (region.contains(variant.getPosition())) {
                                            countExcludedByRegionExcludes.increment();
                                            return null;
                                        }
                                    }
                                }

                                if (includes != null && (!includes.containsKey(variant.getChromosome()) || !includes.get(variant.getChromosome()).contains(variant.getPosition()))) {
                                    countExcludedByRegionIncludes.increment();
                                    return null;
                                }

                                if (alleleNumbers != null) {
                                    IndexableSet<String> alleles = variant.getAlleles();
                                    if (alleles == null || !alleleNumbers.contains(alleles.size())) {
                                        countAlleleNum.increment();
                                        return null;
                                    }
                                }
                                if (excludeComplementaryAllele) {
                                    IndexableSet<String> alleles = variant.getAlleles();
                                    if (alleles != null && alleles.size() >= 2
                                            && isReverseComplementarySequences(alleles.valueOf(0), alleles.valueOf(1))) {
                                        countComplementaryAllele.increment();
                                        return null;
                                    }
                                }

                                if (liftOver != LiftOver.ITSELF) {
                                    variant.setProperty("ORIGINAL_GENOME_VERSION", refG.toString());
                                    variant.setProperty("ORIGINAL_POS", variant.getPosition());
                                    variant.setProperty("ORIGINAL_CHROM", variant.getChromosome());
                                    variant = liftOver.convert(variant);
                                    if (variant == null) {
                                        countExcludedByLiftOverFail.increment();
                                        return null;
                                    }
                                }

                                if (needGTY) {
                                    variant.setProperty("SOURCE@FILE_ID", sourceGtyFilePath);
                                    variant.setProperty("SOURCE@FILE_POINTER", -1);
                                } else {
                                    variant.setProperty("SOURCE@FILE_ID", geccPath);
                                    variant.setProperty("SOURCE@FILE_POINTER", pointer);
                                }

                                // 如果有ped文件，则按ped文件中的样本顺序和子集提取基因型
                                if (finalGtbIDofPedSubs != null) {
                                    IGenotypes gty = variant.getGenotypes().subGenotypes(finalGtbIDofPedSubs);
                                    variant.setGenotypes(gty);
                                }

                                bar.step(Math.max(1, variant.numOfAlleles() - 1), 0);
                                DList<Variant> returns = variant.biallelic(Variant.BiallelicMode.SET_TO_MISSING).filter(v -> {
                                    if (isOnlySNP) {
                                        for (String allele : v.getAlleles()) {
                                            if (allele.length() > 1 || !Variant.isStandardAllele(allele)) {
                                                countSnp.increment();
                                                return false;
                                            }
                                        }
                                    }
                                    if (isOnlyIndel) {
                                        if (v.alleleOfIndex(0).length() == v.alleleOfIndex(1).length()) {
                                            countIndel.increment();
                                            return false;
                                        }
                                        for (String allele : v.getAlleles()) {
                                            if (!Variant.isStandardAllele(allele) || !(allele.length() > 1 && allele.length() <= 50)) {
                                                countIndel.increment();
                                                return false;
                                            }
                                        }
                                    }

                                    ICounter genotypeCounter = v.getGenotypes().counter();
                                    int ALL_COUNT_AA = genotypeCounter.count(Genotype.of(0, 0));
                                    int ALL_COUNT_AB = genotypeCounter.count(Genotype.of(0, 1)) + genotypeCounter.count(Genotype.of(1, 0));
                                    int ALL_COUNT_BB = genotypeCounter.count(Genotype.of(1, 1));
                                    int ALL_COUNT_AC = genotypeCounter.getAC(1);
                                    int ALL_COUNT_AN = genotypeCounter.getAN();

                                    if (ALL_COUNT_AC < minAC) {
                                        countMinAC.increment();
                                        return false;
                                    }

                                    float ALL_COUNT_AF = ALL_COUNT_AN == 0 ? 0 : (float) ALL_COUNT_AC / (float) ALL_COUNT_AN;

                                    // 通用QC
                                    if (needNonMissingRateFilter && ((float) (ALL_COUNT_AN / (finalAllSubjectsSize * 2.0)) < nonMissingRate)) {
                                        countObsFail.increment();
                                        return false;
                                    }
                                    if (needLocalAltFilter && !localAltCut.contains(ALL_COUNT_AF)) {
                                        countAlt.increment();
                                        return false;
                                    }
                                    if (needLocalMafFilter) {
                                        float variantMaf = ALL_COUNT_AF > 0.5 ? 1 - ALL_COUNT_AF : ALL_COUNT_AF;
                                        if (!localMafCut.contains(variantMaf)) {
                                            countMaf.increment();
                                            return false;
                                        }
                                    }
                                    if (needHweFilter && ALL_COUNT_AN > 0 && ALL_COUNT_AC > 0 && HardyWeinbergCalculator.calculate(ALL_COUNT_AA, ALL_COUNT_AB, ALL_COUNT_BB, true) < hweThreshold) {
                                        countHweFail.increment();
                                        return false;
                                    }

                                    v.setProperty(RefHomGtyNum_ALL.fullName(), ALL_COUNT_AA);
                                    v.setProperty(HetGtyNum_ALL.fullName(), ALL_COUNT_AB);
                                    v.setProperty(AltHomGtyNum_ALL.fullName(), ALL_COUNT_BB);
                                    v.setProperty(MissingGtyNum_ALL.fullName(), finalAllSubjectsSize - ALL_COUNT_AA - ALL_COUNT_AB - ALL_COUNT_BB);
                                    v.setProperty(NonMissingGtyNum_ALL.fullName(), ALL_COUNT_AA + ALL_COUNT_AB + ALL_COUNT_BB);
                                    if (appendAltAlleleFreq) {
                                        int nonMissing = ALL_COUNT_AA + ALL_COUNT_AB + ALL_COUNT_BB;
                                        float altAlleleFreq = nonMissing == 0
                                                ? Float.NaN
                                                : (float) (0.5 * ALL_COUNT_AB + ALL_COUNT_BB) / nonMissing;
                                        v.setProperty(AltAlleleFreq_ALL.fullName(), altAlleleFreq);
                                    }
                                    if (!needGTY) {
                                        v.setGenotypes(null);
                                    }
                                    return true;
                                });

                                if (returns.isEmpty()) {
                                    return null;
                                }
                                bar.step(0, returns.size());
                                return returns;
                            } catch (RuntimeException e) {
                                String info = variant.getChromosome() + ":" + variant.getPosition();
                                throw new RuntimeException(info + ":" + e);
                            }
                        }
                    }).submit(threadNum);
            if (packerWriter != null) {
                packerWriter.close();
                Packer packer = new Packer();
                packer.unpack(LiveFile.of(outputGTYFile.getCanonicalPath()), LiveFile.of(outputGTYFile.getCanonicalPath() + ".pix"));
                //Assume there is only one ecc
                TaggedFile gtyFilePath = packer.get(0);
                GECCSorter.sortAndPack(gtyFilePath, threadNum, outputGTYFile.getCanonicalPath(), ((PackedEntry) gtyFilePath).cryptoMethod(), ((PackedEntry) gtyFilePath).cryptoKey());
                packer.clear();
            } else {
                GECCSorter.sort(this.outputFile, threadNum);
            }

        }

        context.put("UpdatedBaseVariantSet", true);

        if (needGTY) {
            context.put("AnnotationBaseVariantGtyFile", outputGTYFile);
            Packer packer = new Packer();
            packer.unpack(LiveFile.of(outputGTYFile.getCanonicalPath()), LiveFile.of(outputGTYFile.getCanonicalPath() + ".pix"));
            final TaggedFile gtyFilePath1 = packer.get(0);
            Processor.addInput(new GECCInputOption(gtyFilePath1, false, true))
                    .setOutput(new GECCOutputOption(outputFile))
                    .configureWithFirstInput((BiConfigurator<GECCInputOption, GECCOutputOption>) (input, output) -> {
                        output.addFields(input.getFields());
                        output.addMetas(input.getMetas());
                        output.addMeta("SourcePath", input.getOptions().getValue("SourcePath"));
                        output.addOption(ECCOptionItem.of("SOURCE@FILE_ID", gtySourceFileIDs));
                    }).bridge(() -> new IBridge<Variant, Variant, GECCOutputOption>() {
                        @Override
                        public Variant bridge(long pointer, Variant variant) {
                            variant.setProperty("SOURCE@FILE_POINTER", pointer);
                            variant.setProperty("SOURCE@FILE_ID", gtyFilePath1.path());
                            return variant;
                        }
                    }).submit(threadNum);
        }

        ECCTable manager = new ECCTable(this.outputFile);
        completeTaskResult.setOutputPath(outputFile.getCanonicalPath());
        globalTaskTracker().recordTaskCompletion(completeTaskResult);
        StringBuilder outVFInfoBuilder = new StringBuilder();
        // ALLELE_NUM

        if (countAlleleNum.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countAlleleNum.sum()).append(" variants with alleles numbers beyond the range <").append(io.genomicQCOptions.rangeOfAlleleNum).append("> are excluded.");
        if (countExcludedByRegionExcludes.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countExcludedByRegionExcludes.sum()).append(" variants falling in excluded regions are excluded.");
        if (countExcludedByRegionIncludes.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countExcludedByRegionIncludes.sum()).append(" variants outside included regions are excluded.");
        if (countExcludedByLiftOverFail.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countExcludedByLiftOverFail.sum()).append(" variants failing liftOver conversion are excluded.");
        if (countSnp.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countSnp.sum()).append(" non-SNP variants are excluded by --onlySnp filter.");
        if (countIndel.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countIndel.sum()).append(" non-InDel variants are excluded by --onlyIndel filter.");
        if (countComplementaryAllele.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countComplementaryAllele.sum()).append(" variants with reverse-complementary alleles are excluded.");
        if (countMinAC.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countMinAC.sum()).append(" variants with alternate allele count < ").append(io.popupQCOptions.localAltCount).append(" are excluded.");
        if (countObsFail.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countObsFail.sum()).append(" variants with call rate < ").append(io.popupQCOptions.minObsRate * 100).append("% are excluded.");
        if (countHweFail.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countHweFail.sum()).append(" variants with Hardy-Weinberg test P < ").append(io.popupQCOptions.hwe).append(" are excluded.");
        if (countAlt.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countAlt.sum()).append(" variants with alternate allele frequency outside ").append(io.popupQCOptions.localAf).append(" are excluded.");
        if (countMaf.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countMaf.sum()).append(" variants with minor allele frequency outside ").append(io.popupQCOptions.localMaf).append(" are excluded.");

        long retainedVariantNum = manager.numOfRecords();
        long detailedExcludedVariantNum = countAlleleNum.sum()
                + countExcludedByRegionExcludes.sum()
                + countExcludedByRegionIncludes.sum()
                + countExcludedByLiftOverFail.sum()
                + countSnp.sum()
                + countIndel.sum()
                + countComplementaryAllele.sum()
                + countMinAC.sum()
                + countObsFail.sum()
                + countHweFail.sum()
                + countAlt.sum()
                + countMaf.sum();
        long excludedVariantNum = detailedExcludedVariantNum;
        String outVFInfo = outVFInfoBuilder.toString();
        KggAppRuntime.GlobalLogger.info("{} variants are retained in {} after filtrating out {} variants: {}",
                retainedVariantNum, outputFile.getName(), excludedVariantNum, outVFInfo.isEmpty() ? "No detailed exclusion counters." : outVFInfo);
        context.put("AnnotationBaseVariantFile", outputFile);
        context.put("AnnotationBaseVariantSet", manager);
        if (needGTY) {
            context.put("AnnotationBaseVariantGtyFile", outputGTYFile);
        }
    }

    private String digest(IndexableSet<String> uIDS) {
        StringBuilder sb = new StringBuilder(256);
        GenomicInput<?>[] inputs = io.inputOptions.inputGTYFiles;
        for (GenomicInput<?> input : inputs) {
            if (input.type() == GenomicFileType.VCF) {

            }
            DList<String> sourcePaths = input.sourcePaths();
            sb.append(sourcePaths.toString());
            sb.append('|');
            sb.append(input.refGenomeVersion());
        }

        sb.append('|').append(io.genomicQCOptions.rangeOfAlleleNum)
                .append('|').append(io.genomicQCOptions.onlySnp)
                .append('|').append(io.genomicQCOptions.onlyIndel)
                .append('|').append(io.genomicQCOptions.excludeComplementaryAllele)
                .append('|').append(io.popupQCOptions.hwe)
                .append('|').append(io.popupQCOptions.minObsRate)
                .append('|').append(io.popupQCOptions.localMaf)
                .append('|').append(io.popupQCOptions.localAf)
                .append('|').append(io.popupQCOptions.localAltCount)
                .append('|').append(io.genomicQCOptions.excludedRegions.toString())
                .append('|').append(io.genomicQCOptions.includedRegions.toString())
                .append('|').append(needGTY)
                .append('|').append(appendAltAlleleFreq)
                .append('|').append(uIDS == null ? "." : uIDS.toString());
        return ITrack.digest(sb.toString());
    }

    private static boolean isReverseComplementarySequences(String bstr1, String bstr2) {
        if (bstr1 == null || bstr1.isEmpty() || bstr2 == null || bstr2.isEmpty()) {
            return false;
        }
        if (bstr2.length() != bstr1.length()) {
            return false;
        }
        String str1 = bstr1.toUpperCase();
        String str2 = bstr2.toUpperCase();
        int len = str1.length() - 1;
        for (int i = len; i >= 0; i--) {
            char c = str1.charAt(i);
            switch (c) {
                case 'A':
                    if (str2.charAt(len - i) != 'T') return false;
                    break;
                case 'T':
                    if (str2.charAt(len - i) != 'A') return false;
                    break;
                case 'G':
                    if (str2.charAt(len - i) != 'C') return false;
                    break;
                case 'C':
                    if (str2.charAt(len - i) != 'G') return false;
                    break;
                case 'R':
                    if (str2.charAt(len - i) != 'Y') return false;
                    break;
                case 'Y':
                    if (str2.charAt(len - i) != 'R') return false;
                    break;
                case '[':
                    if (str2.charAt(len - i) != ']') return false;
                    break;
                case ']':
                    if (str2.charAt(len - i) != '[') return false;
                    break;
                default:
                    // 不进行任何操作
            }
        }
        return true;
    }
}