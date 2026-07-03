package edu.sysu.pmglab.kggsv.task;


import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.interval.FloatInterval;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.indexer.ECCIndexBuilder;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.meta.ECCOptions;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.bridge.IBridge;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.InputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.target.PackedEntryTarget;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.function.configurator.BiConfigurator;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.coordinate.CoordinateInterval;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.codec.GenotypesBox;
import edu.sysu.pmglab.gecc.genome.genotype.counter.ICounter;
import edu.sysu.pmglab.gecc.qualitycontrol.HardyWeinbergCalculator;
import edu.sysu.pmglab.gecc.toolkit.liftover.LiftOver;
import edu.sysu.pmglab.io.*;
import edu.sysu.pmglab.io.genomic.ECCPackInput;
import edu.sysu.pmglab.io.genomic.GenomicInput;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.option.PopupQCOptions;
import edu.sysu.pmglab.kgg.setting.GlobalAnnotationGenomeVersion;
import edu.sysu.pmglab.kggsv.Utility;
import edu.sysu.pmglab.kggsv.io.SVECCSorter;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;
import edu.sysu.pmglab.packer.PackedEntry;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.packer.TaggedFile;
import edu.sysu.pmglab.packer.writer.PackerWriter;
import edu.sysu.pmglab.progressbar.MultiProgressBar;
import edu.sysu.pmglab.progressbar.TextProgressRenderers;
import edu.sysu.pmglab.sdfa.SDFHeader;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFField;

import java.io.File;
import java.io.IOException;
import java.util.*;
import java.util.concurrent.atomic.LongAdder;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;

/**
 * 第一步：生成基础注释文件。
 * 负责读取VCF/GTB，处理样本（包括读取ped文件），执行通用QC，并计算全体样本的统计数据。
 */
public class GenerateAnnotationBaseECCTask implements ITask {
    final DList<GenomicInput<?>> inputs;
    final File outputGTYFile;
    final boolean needGTY;
    final FieldMeta RefHomGtyNum_ALL = FieldMeta.of("GTY_SUM@RefHomGtyNum_ALL", FieldType.varInt32);
    final FieldMeta HetGtyNum_ALL = FieldMeta.of("GTY_SUM@HetGtyNum_ALL", FieldType.varInt32);
    final FieldMeta AltHomGtyNum_ALL = FieldMeta.of("GTY_SUM@AltHomGtyNum_ALL", FieldType.varInt32);
    final FieldMeta MissingGtyNum_ALL = FieldMeta.of("GTY_SUM@MissingGtyNum_ALL", FieldType.varInt32);
    final FieldMeta NonMissingGtyNum_ALL = FieldMeta.of("GTY_SUM@NonMissingGtyNum_ALL", FieldType.varInt32);
    final GeneralIOOptions io;
    File outputFile;


    public GenerateAnnotationBaseECCTask(File outputDir, GeneralIOOptions io, boolean needGTY) {
        outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
        FileUtils.ensureDirExists(outputDir);
        this.io = io;
        this.inputs = DList.wrap(io.getInputGtyFiles());
        // 使用一个更明确的中间文件名
        this.outputFile = new File(FileUtils.getSubFile(outputDir.getPath(), OutputFileNameSet.getAnnotationFileName()));
        if (io.runtimeGroup.packGtyData) {
            this.outputGTYFile = new File(FileUtils.getSubFile(outputDir.getPath(), OutputFileNameSet.getAnnotationGtyFileName() + ".pack"));
        } else {
            this.outputGTYFile = new File(FileUtils.getSubFile(outputDir.getPath(), OutputFileNameSet.getAnnotationGtyFileName()));
        }
        this.needGTY = needGTY;

    }

    @Override
    public void execute(Status status, Context context) throws Exception {
        boolean anyLiftover = false;
        IndexableSet<String> allIndividualsFromGtyInputs = new LinkedSet<>();
        if (inputs.isEmpty()) {
            //It means that the genotype data are directly from Merging
            File inputFile = context.cast("AnnotationBaseVariantSet");
            Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
            File currentOutputFile = outputFile;

            Packer packer = new Packer();
            packer.unpack(LiveFile.of(inputFile.getCanonicalPath()), LiveFile.of(inputFile.getCanonicalPath() + ".pix"));
            //Assume there is only one ecc
            ECCTable eccTable = new ECCTable(packer.get(0));
            IndexableSet<String> individuals = eccTable.getOption("INDIVIDUAL");
            allIndividualsFromGtyInputs.addAll(individuals);
            PopupQCOptions cohortQCMertix = io.popupQCOptions;
            TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), digest(cohortQCMertix));
            Optional<File> outputPathOpt = KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);
            outputPathOpt.ifPresent(file -> outputFile = file);

            if (updatedVariantSet != null && !updatedVariantSet && outputPathOpt.isPresent() && this.outputFile.exists()) {
                context.put("UpdatedBaseVariantSet", updatedVariantSet);
                context.put("AnnotationBaseVariantSet", this.outputFile);
                return;
            }
            //sudo input
            inputs.add(new ECCPackInput(DList.singleton(inputFile.getPath()), GlobalAnnotationGenomeVersion.refGenomeVersion, null, null));
        } else {
            for (GenomicInput<?> input : this.inputs) {
                allIndividualsFromGtyInputs.addAll(input.getIndividuals());
                if (input.refGenomeVersion() != GlobalAnnotationGenomeVersion.refGenomeVersion) {
                    anyLiftover = true;
                }
            }
        }

        IntDList gtyIndexofPedSubs;
        int effectiveSubjectNum = 0;
        boolean noPedFile = false;

        // 解析表型文件（如果提供）
        IndexableSet<String> allIndividualsFromPedFamInputs;
        InputPhenotypeFileSet pedPhenoFileSet = io.getPhenotypeInputGroup().phenotypeFileSet;
        if (pedPhenoFileSet != null) {
            if (GlobalPedIndividuals.getIndividuals().isEmpty()) {
                GlobalPedIndividuals.append(pedPhenoFileSet);
            }
            KggAppRuntime.GlobalLogger.info("Using {} phenotype name(s): {}; {} covariable name(s): {}", GlobalPedIndividuals.getPhenotypeNames().size(),
                    GlobalPedIndividuals.getPhenotypeNames(), GlobalPedIndividuals.getCovariableNames().size(), GlobalPedIndividuals.getCovariableNames());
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
            gtyIndexofPedSubs = allIndividualsFromPedFamInputs.findIndicesIn(allIndividualsFromGtyInputs);
            int subjectNum = GlobalPedIndividuals.size();

            if (gtyIndexofPedSubs == null) {
                gtyIndexofPedSubs = IntDList.init();
                for (int i = 0; i < subjectNum; i++) gtyIndexofPedSubs.add(i);
                effectiveSubjectNum = subjectNum;
            } else {
                IntDList pedSubIDsWithoutGty = IntDList.copyOf(gtyIndexofPedSubs.where(value -> value == -1));
                if (pedSubIDsWithoutGty.size() == subjectNum) {
                    KggAppRuntime.GlobalLogger.error("All subject IDs in the ped-file are unavailable in genotype file. Aborting.");
                    System.exit(-1);
                }
                IndexableSet<String> allUIDInPed = GlobalPedIndividuals.getIndividuals().getUIDs();
                IndexableSet<String> uIDInPedWithoutGty = new LinkedSet<>();

                if (!pedSubIDsWithoutGty.isEmpty()) {
                    try (ByteStream buffer = new ByteStream()) {
                        for (int i = 0; i < pedSubIDsWithoutGty.size(); i++) {
                            String UID = allUIDInPed.valueOf(pedSubIDsWithoutGty.get(i));
                            uIDInPedWithoutGty.add(UID);
                            if (i < 10) {
                                buffer.putText(UID);
                                if (buffer.length() > 0) {
                                    buffer.putText(", ");
                                }
                            }
                        }
                        if (pedSubIDsWithoutGty.size() > 10) {
                            buffer.putText(" ...");
                        }
                        KggAppRuntime.GlobalLogger.warn("The following {} subject IDs in pedigree file are unavailable in genotype file:\n{}", pedSubIDsWithoutGty.size(), buffer.asBytes());
                    }

                }
                effectiveSubjectNum = subjectNum - uIDInPedWithoutGty.size();
                GlobalPedIndividuals.removeUnavailableUIDs(uIDInPedWithoutGty);
                //update the index accordingly

                IntDList filtered = IntDList.init();
                for (int i = 0; i < gtyIndexofPedSubs.size(); i++) {
                    int v = gtyIndexofPedSubs.get(i);
                    if (v != -1) {
                        filtered.add(v);
                    }
                }
                //  gtyIndexofPedSubs.clear();
                gtyIndexofPedSubs = filtered;
                // gtyIndexofPedSubs.addAll(filtered);
                //  filtered.clear();
            }
            KggAppRuntime.GlobalLogger.info("{} subjects with genotypes are available for analysis.", effectiveSubjectNum);
        } else {
            allIndividualsFromPedFamInputs = null;

            noPedFile = true;
            gtyIndexofPedSubs = null;
            effectiveSubjectNum = allIndividualsFromGtyInputs.size();
            if (needGTY) {
                GlobalPedIndividuals.appendUniqueIDs(allIndividualsFromGtyInputs);
                KggAppRuntime.GlobalLogger.info("{} subjects with genotypes are available in the genotype file(s).", effectiveSubjectNum);
            }
        }

        // 将样本信息传递给下一个任务
        context.put("allSubjectsSize", effectiveSubjectNum);
        context.put("noPedFile", noPedFile);

        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        if (updatedVariantSet == null) updatedVariantSet = false;
        boolean needRedo = updatedVariantSet;

        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), ITrack.digest(pedPhenoFileSet == null ? "." : pedPhenoFileSet.hashCodeSetting()), digest(allIndividualsFromPedFamInputs));
        Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);
        needRedo = needRedo || outputPathOpt.isEmpty();
        if (!needRedo) {
            context.put("AnnotationBaseVariantSet", outputFile);
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
            context.put("AnnotationBaseVariantGtyFile", outputGTYFile);
            context.put("packIndivIndexesInPed", generatePedIndivIndexesinPack(outputFile, allIndividualsFromPedFamInputs));
            return;
        }
        LongAdder countSnp = new LongAdder(), countIndel = new LongAdder(), countAlleleNum = new LongAdder();
        LongAdder countHweFail = new LongAdder(), countObsFail = new LongAdder(), countMaf = new LongAdder(), countAlt = new LongAdder(), countMinAC = new LongAdder();
        LongAdder countExcludedByRegionExcludes = new LongAdder(), countExcludedByRegionIncludes = new LongAdder(), countExcludedByLiftOverFail = new LongAdder();
        LongAdder countExcludedBySvType = new LongAdder();
        LongAdder countInputVariants = new LongAdder(), countRetainedVariants = new LongAdder();

        Set<Integer> allowedSvTypeIndices = null;
        String[] svTypeOption = io.genomicQCOptions.svTypes;
        if (svTypeOption != null && svTypeOption.length > 0) {
            DList<String> tokens = DList.init();
            for (String segment : svTypeOption) {
                if (segment == null) {
                    continue;
                }
                for (String piece : segment.split(",")) {
                    String t = piece.trim();
                    if (!t.isEmpty()) {
                        tokens.add(t);
                    }
                }
            }
            if (!tokens.isEmpty()) {
                allowedSvTypeIndices = new HashSet<>();
                DList<String> resolvedNames = DList.init();
                for (int i = 0; i < tokens.size(); i++) {
                    String token = tokens.get(i);
                    try {
                        SVType st = SVType.getByName(token);
                        allowedSvTypeIndices.add(st.getIndex());
                        resolvedNames.add(st.getName());
                    } catch (IndexOutOfBoundsException e) {
                        throw new ParameterException("Invalid --sv-type token \"" + token + "\": expected registered SV type names such as DEL, INS, INV, DUP.");
                    }
                }
                KggAppRuntime.GlobalLogger.info("SV type filter: retaining only {}.", resolvedNames);
            }
        }
        final Set<Integer> allowedSvTypeIndicesForBridge = allowedSvTypeIndices;

        DList<FieldMeta> fieldMetasToAdd = DList.init();
        fieldMetasToAdd.add(RefHomGtyNum_ALL);
        fieldMetasToAdd.add(HetGtyNum_ALL);
        fieldMetasToAdd.add(AltHomGtyNum_ALL);
        fieldMetasToAdd.add(MissingGtyNum_ALL);
        fieldMetasToAdd.add(NonMissingGtyNum_ALL);

        // 设置通用QC参数
        boolean needHweFilter = !Double.isNaN(io.popupQCOptions.hwe) && effectiveSubjectNum > 0;
        double hweThreshold = needHweFilter ? io.popupQCOptions.hwe : 0;
        boolean needNonMissingRateFilter = !Double.isNaN(io.popupQCOptions.minObsRate) && effectiveSubjectNum > 0;
        float nonMissingRate = needNonMissingRateFilter ? io.popupQCOptions.minObsRate : 0;
        boolean needLocalMafFilter = io.popupQCOptions.localMaf != null && effectiveSubjectNum > 0;
        FloatInterval localMafCut = needLocalMafFilter ? io.popupQCOptions.localMaf : null;
        boolean needLocalAltFilter = io.popupQCOptions.localAf != null && effectiveSubjectNum > 0;
        FloatInterval localAltCut = needLocalAltFilter ? io.popupQCOptions.localAf : null;

        int minAC = io.popupQCOptions.localAltCount;
        int threadNum = io.runtimeGroup.threads;

        String sourceGtyFilePath = needGTY ? outputGTYFile.getCanonicalPath() : null;


        int finalAllSubjectsSize = effectiveSubjectNum;
        MultiProgressBar bar = new MultiProgressBar.Builder().setRenderers(new TextProgressRenderers().add("Input", "variants").add("Output", "variants")).start();
        Map<InputOption<BoxRecord>, GenomicInput<?>> inputMapper = new HashMap<>();
        DList<ECCInputOption> inputs = DList.init();
        DList<SDFHeader> inputHeads = DList.init();
        for (GenomicInput<?> input : this.inputs) {
            boolean anyShard = false;
            for (ECCTable ecc : input.getStandardECCTables()) {
                if (ecc.numOfRecords() > 0) {
                    anyShard = true;
                    ECCInputOption option = new ECCInputOption(ecc);
                    inputMapper.put(option, input);
                    inputs.add(option);
                }
            }
            if (anyShard) {
                SDFHeader varHeader = SDFHeader.load(((ECCTable) input.getSource(0)).getOptions());
                inputHeads.add(varHeader);
            }
        }
        SDFHeader sdfHeader = inputHeads.get(0);
        for (int i = 1; i < inputHeads.size(); i++) {
            sdfHeader = SDFHeader.mergeHeader(sdfHeader, inputHeads.get(i));
        }
        ECCOutputOption geccOutputOption = new ECCOutputOption(this.outputFile);
        PackerWriter packerWriter = null;
        DList<String> gtySourceFileIDs = DList.init();
        if (needGTY) {
            gtySourceFileIDs.add(sourceGtyFilePath);
            packerWriter = new PackerWriter(outputGTYFile.getCanonicalPath());
            String fileNameTag = outputGTYFile.getName();
            fileNameTag = fileNameTag.substring(0, fileNameTag.lastIndexOf('.'));
            geccOutputOption = new ECCOutputOption(new PackedEntryTarget(packerWriter, fileNameTag)
                    .setCrypto(io.runtimeGroup.getCryptoMethod(), io.runtimeGroup.getCryptoKey(outputGTYFile.getName(), 12)));
        }

        SDFHeader finalSdfHeader = sdfHeader;
        IntDList finalGtyIndexofPedSubs = gtyIndexofPedSubs;
        Processor.addInputs(inputs)
                .setOutput(geccOutputOption
                                .addFields(SDFField.LOCATION_GROUP.getMetas())
                                .addFields(SDFField.GENOTYPE_GROUP.getMetas())
                                .addField("SOURCE", "FILE_ID", FieldType.string)
                                .addField("SOURCE", "FILE_POINTER", FieldType.varInt64)
                                .addField(anyLiftover ? FieldMeta.of("ORIGINAL_GENOME_VERSION", FieldType.string) : null)
                                .addField(anyLiftover ? FieldMeta.of("ORIGINAL_CHROM", FieldType.chromosome) : null)
                                .addField(anyLiftover ? FieldMeta.of("ORIGINAL_POS", FieldType.varInt32) : null)
                                .addMeta("SourcePath", outputFile.getCanonicalPath())
                                .addFields(fieldMetasToAdd)
                                .addIndexer(ECCIndexBuilder.named("CHROMOSOME_RANGE")
                                        .tagBy(record -> {
                                            IntDList coord = record.get("LOCATION@coordinate");
                                            return finalSdfHeader.convertLocalChromosomeIndex2ChromosomeName(coord.get(0)).getName();
                                        }, FieldType.string)
                                        .valueBy(record -> {
                                            IntDList coord = record.get("LOCATION@coordinate");
                                            return new IntInterval(coord.get(1), coord.get(2));
                                        }, FieldType.intInterval)
                                        .flushByBucketSize(8192)
                                )
                        //.addOption(ECCOptionItem.of(VariantPlugin.INDIVIDUAL_OPTION_KEY, allIndividualsFromGtyInputs))
                )
                .configureWithFirstInput(new BiConfigurator<ECCInputOption, ECCOutputOption>() {
                    @Override
                    public void configure(ECCInputOption input, ECCOutputOption output) {
                        output.addOption(ECCOptionItem.of(VariantPlugin.INDIVIDUAL_OPTION_KEY, GlobalPedIndividuals.getIndividuals().getUIDs()));
                        ECCOptions eccOptionItems = finalSdfHeader.buildOptions(true, true);
                        eccOptionItems.remove(VariantPlugin.INDIVIDUAL_OPTION_KEY);
                        output.addOptions(eccOptionItems);
                    }
                })
                .bridge(() -> new IBridge<>() {
                    final GenotypesBox encoder = new GenotypesBox();
                    final ByteStream gtyBuffer = new ByteStream();
                    String eccPath;
                    LiftOver liftOver;
                    RefGenomeVersion refG;
                    Map<Chromosome, IntIntervalTree<Void>> excludes;
                    Map<Chromosome, IntIntervalTree<Void>> includes;
                    IndexableSet<String> currentIndividuals;
                    BoxRecord output;


                    @Override
                    public void initialize(InputOption<BoxRecord> input, ECCOutputOption output) {
                        ECCInputOption gecc = (ECCInputOption) input;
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


                        currentIndividuals = gecc.getOptions().getValue(VariantPlugin.INDIVIDUAL_OPTION_KEY);
                        if (!needGTY) {
                            gtySourceFileIDs.add(eccPath = gecc.getOptions().getValue("ECC_SOURCE_PATH"));
                        }

                        this.output = output.getRecord();
                    }

                    @Override
                    public IRecord bridge(long pointer, BoxRecord variant) {
                        countInputVariants.increment();
                        bar.step(1, 0);
                        IntDList coordinate = variant.get("LOCATION", "coordinate");
                        int svTypeIdx = variant.get("LOCATION", "type");
                        if (allowedSvTypeIndicesForBridge != null && !allowedSvTypeIndicesForBridge.contains(svTypeIdx)) {
                            countExcludedBySvType.increment();
                            return null;
                        }
                        // Chromosome chromosome = Chromosome.get(coordinate.get(0));
                        Chromosome chromosome = finalSdfHeader.convertLocalChromosomeIndex2ChromosomeName(coordinate.get(0));
                        int posStart = coordinate.get(1);
                        int posEnd = coordinate.get(2);
                        Bytes codedGty = variant.get("GENOTYPE", "genotype");
                        //because of this, the new genotype array is strickly consistent with the Ped file
                        IGenotypes genotypes = encoder.decodeAndSet(codedGty).get().subGenotypes(finalGtyIndexofPedSubs);
                        try {
                            gtyBuffer.clear();
                            encoder.set(genotypes).getAndEncodeTo(gtyBuffer);
                            this.output.set("GENOTYPE", "genotype", gtyBuffer.asBytes());

                            if (excludes != null) {
                                IntIntervalTree<?> region = excludes.get(chromosome);
                                if (region != null) {
                                    if (region.overlaps(posStart, posEnd)) {
                                        countExcludedByRegionExcludes.increment();
                                        return null;
                                    }
                                }
                            }

                            if (includes != null) {
                                IntIntervalTree<?> region = includes.get(chromosome);
                                if (region == null || !region.overlaps(posStart, posEnd)) {
                                    countExcludedByRegionIncludes.increment();
                                    return null;
                                }
                            }

//                                if (alleleNumbers != null) {
//                                    IndexableSet<String> alleles = variant.getAlleles();
//                                    if (alleles == null || !alleleNumbers.contains(alleles.size())) {
//                                        countAlleleNum.increment();
//                                        return null;
//                                    }
//                                }

                            if (liftOver != LiftOver.ITSELF) {
                                this.output.set("ORIGINAL_GENOME_VERSION", refG.toString());
                                this.output.set("ORIGINAL_POS_START", posStart);
                                this.output.set("ORIGINAL_POS_END", posEnd);
                                this.output.set("ORIGINAL_CHROM", chromosome);
                                CoordinateInterval converted = liftOver.convert(new CoordinateInterval(chromosome, posStart, posEnd));
                                if (converted == null) {
                                    countExcludedByLiftOverFail.increment();
                                    return null;
                                }

                                chromosome = converted.getChromosome();
                                posStart = converted.getStartPosition().getPosition();
                                posEnd = converted.getEndPosition().getPosition();
                                //FIXME chromosome.getIndex() may be different from that  in finalSdfHeader
                                coordinate.set(0, chromosome.getIndex());
                                coordinate.set(1, posStart);
                                coordinate.set(2, posEnd);
                            }

                            if (needGTY) {
                                this.output.set("SOURCE@FILE_ID", sourceGtyFilePath);
                                this.output.set("SOURCE@FILE_POINTER", -1);
                            } else {
                                this.output.set("SOURCE@FILE_ID", eccPath);
                                this.output.set("SOURCE@FILE_POINTER", pointer);
                            }

                            // 如果有ped文件，则按ped文件中的样本顺序和子集提取基因型
//                                if (finalGtbIDofPedSubs != null) {
//                                    IGenotypes gty = variant.getGenotypes().subGenotypes(finalGtbIDofPedSubs);
//                                    variant.setGenotypes(gty);
//                                }

                            ICounter genotypeCounter = genotypes.counter();
                            int ALL_COUNT_AA = genotypeCounter.count(Genotype.of(0, 0));
                            int ALL_COUNT_AB = genotypeCounter.count(Genotype.of(0, 1)) + genotypeCounter.count(Genotype.of(1, 0));
                            int ALL_COUNT_BB = genotypeCounter.count(Genotype.of(1, 1));
                           //note: it many be incorrect if there are multiple alleles
                            int ALL_COUNT_AC = genotypeCounter.getAC(1);
                            int ALL_COUNT_AN = genotypeCounter.getAN();
                            if (!needGTY) {
                                this.output.set("GENOTYPE", "genotype", null);
                            }
                            if (ALL_COUNT_AC < minAC) {
                                countMinAC.increment();
                                return null;
                            }

                            float ALL_COUNT_AF = ALL_COUNT_AN == 0 ? 0 : (float) ALL_COUNT_AC / (float) ALL_COUNT_AN;

                            // 通用QC
                            if (needNonMissingRateFilter && ((float) (ALL_COUNT_AN / (finalAllSubjectsSize * 2.0)) < nonMissingRate)) {
                                countObsFail.increment();
                                return null;
                            }
                            if (needLocalAltFilter && !localAltCut.contains(ALL_COUNT_AF)) {
                                countAlt.increment();
                                return null;
                            }
                            if (needLocalMafFilter) {
                                float variantMaf = ALL_COUNT_AF > 0.5 ? 1 - ALL_COUNT_AF : ALL_COUNT_AF;
                                if (!localMafCut.contains(variantMaf)) {
                                    countMaf.increment();
                                    return null;
                                }
                            }
                            if (needHweFilter && ALL_COUNT_AN > 0 && ALL_COUNT_AC > 0 && HardyWeinbergCalculator.calculate(ALL_COUNT_AA, ALL_COUNT_AB, ALL_COUNT_BB, true) < hweThreshold) {
                                countHweFail.increment();
                                return null;
                            }

                            this.output.set(RefHomGtyNum_ALL.fullName(), ALL_COUNT_AA);
                            this.output.set(HetGtyNum_ALL.fullName(), ALL_COUNT_AB);
                            this.output.set(AltHomGtyNum_ALL.fullName(), ALL_COUNT_BB);
                            this.output.set(MissingGtyNum_ALL.fullName(), finalAllSubjectsSize - ALL_COUNT_AA - ALL_COUNT_AB - ALL_COUNT_BB);
                            this.output.set(NonMissingGtyNum_ALL.fullName(), ALL_COUNT_AA + ALL_COUNT_AB + ALL_COUNT_BB);
                            bar.step(0, 1);
                            countRetainedVariants.increment();
                            this.output.set("LOCATION", "coordinate", coordinate);
                            this.output.set("LOCATION", "length", variant.get("LOCATION", "length"));
                            this.output.set("LOCATION", "type", variant.get("LOCATION", "type"));
                            return this.output;
                        } catch (RuntimeException e) {
                            String info = chromosome + ":" + posStart + "-" + posEnd;
                            throw new RuntimeException(info + ":" + e);
                        }
                    }
                }).submit(threadNum);
        // SDFReader.refreshChromosomePointerRanges("packed://" + outputGTYFile.getCanonicalPath() + ":sv.annot.gyt.hg38.ecc", true);
//            GECCSorter.sort(this.outputFile, threadNum);
        bar.close();

        if (packerWriter != null) {
            packerWriter.close();
            Packer packer = new Packer();
            packer.unpack(LiveFile.of(outputGTYFile.getCanonicalPath()), LiveFile.of(outputGTYFile.getCanonicalPath() + ".pix"));
            //Assume there is only one ecc
            TaggedFile gtyFilePath = packer.get(0);
            SVECCSorter.sortAndPack(gtyFilePath, finalSdfHeader, threadNum, outputGTYFile.getCanonicalPath(), ((PackedEntry) gtyFilePath).cryptoMethod(), ((PackedEntry) gtyFilePath).cryptoKey());
            packer.clear();
        } else {
            SVECCSorter.sort(this.outputFile, finalSdfHeader, threadNum);
        }

        if (needGTY) {
            context.put("AnnotationBaseVariantGtyFile", outputGTYFile);
            final String gtyFilePath = "packed://" + outputGTYFile.getCanonicalPath() + ":sv.annot.gyt.hg38.ecc";
            LiveFile.register(gtyFilePath, LiveFile.of(gtyFilePath));

            Processor.addInput(new ECCInputOption(new ECCTable(gtyFilePath), true))
                    .setOutput(new ECCOutputOption(outputFile))
                    .configureWithFirstInput((BiConfigurator<ECCInputOption, ECCOutputOption>) (input, output) -> {
                        output.addFields(input.getFields().subset((index, field) -> !field.groupName().equals("GENOTYPE")));
                        output.addMetas(input.getMetas());
                        output.addOptions(input.getOptions());
                        // output.addOption(ECCOptionItem.of("SOURCE@FILE_ID", gtyFilePath));
                    }).bridge(() -> new IBridge<BoxRecord, IRecord, ECCOutputOption>() {
                        BoxRecord output;

                        @Override
                        public void initialize(InputOption<BoxRecord> input, ECCOutputOption output) {
                            this.output = output.getRecord();
                        }

                        @Override
                        public IRecord bridge(long pointer, BoxRecord record) throws IOException {
                            record.set("SOURCE@FILE_POINTER", pointer);
                            record.set("SOURCE@FILE_ID", gtyFilePath);
                            return record;
                        }
                    }).submit(threadNum);

            // ECCSorter.setInput(this.outputFile).setOutput(this.outputFile). threadNum);
        }
        context.put("UpdatedBaseVariantSet", true);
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
        if (countExcludedBySvType.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countExcludedBySvType.sum()).append(" variants with SV types outside the allowed set (--sv-type) are excluded.");
        if (countSnp.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countSnp.sum()).append(" SNP variants are excluded.");
        if (countIndel.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countIndel.sum()).append(" InDel variants are excluded.");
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

        long inputVariantNum = countInputVariants.sum();
        long retainedVariantNum = countRetainedVariants.sum();
        long excludedVariantNum = inputVariantNum - retainedVariantNum;
        long detailedExcludedVariantNum = countAlleleNum.sum()
                + countExcludedByRegionExcludes.sum()
                + countExcludedByRegionIncludes.sum()
                + countExcludedByLiftOverFail.sum()
                + countExcludedBySvType.sum()
                + countSnp.sum()
                + countIndel.sum()
                + countMinAC.sum()
                + countObsFail.sum()
                + countHweFail.sum()
                + countAlt.sum()
                + countMaf.sum();
        if (excludedVariantNum > detailedExcludedVariantNum) {
            outVFInfoBuilder.append("\n  ").append(excludedVariantNum - detailedExcludedVariantNum).append(" variants are excluded by uncategorized filters.");
        }
        String outVFInfo = outVFInfoBuilder.toString();
        KggAppRuntime.GlobalLogger.info("{} variants are retained in {} after filtrating out {} variants: {}",
                retainedVariantNum, outputFile.getName(), excludedVariantNum, outVFInfo.isEmpty() ? "No detailed exclusion counters." : outVFInfo);

        context.put("AnnotationBaseVariantSet", outputFile);
        context.put("packIndivIndexesInPed", generatePedIndivIndexesinPack(outputFile, allIndividualsFromPedFamInputs));
        if (needGTY) {
            context.put("AnnotationBaseVariantGtyFile", outputGTYFile);
        }
    }

    private IntDList generatePedIndivIndexesinPack(File inputFile, IndexableSet<String> pedIndividuals) throws IOException {
        ECCTable eccTable = new ECCTable(inputFile);
        IndexableSet<String> packIndividuals = eccTable.getOption("INDIVIDUAL");
        if (pedIndividuals == null) {
            //It means no pedigree file
            int packSize = packIndividuals.size();
            IntDList indexes = IntDList.init(packSize);
            for (int i = 0; i < packSize; i++) {
                indexes.add(i);
            }
            return indexes;
        }
        IntDList indexes = pedIndividuals.findIndicesIn(packIndividuals);
        if (indexes == null) {
            int packSize = packIndividuals.size();
            indexes = IntDList.init(packSize);
            for (int i = 0; i < packSize; i++) {
                indexes.add(i);
            }
        }
        return indexes;
    }

    private String digest(PopupQCOptions cohortQCMertix) {
        StringBuilder sb = new StringBuilder(256);
        sb.append('|').append(cohortQCMertix.hwe).append('|').append(cohortQCMertix.minObsRate).append('|').append(cohortQCMertix.localMaf).append('|').append(cohortQCMertix.localAf);
        return ITrack.digest(sb.toString());
    }

    private String digest(IndexableSet<String> uIDS) {
        StringBuilder sb = new StringBuilder(256);
        GenomicInput<?>[] inputs = io.getInputGtyFiles();
        for (GenomicInput<?> input : inputs) {
            if (input.type() == GenomicFileType.VCF) {

            }
            DList<String> sourcePaths = input.sourcePaths();
            sb.append(sourcePaths.toString());
            sb.append('|');
            sb.append(input.refGenomeVersion());
        }

        sb.append('|').append(io.genomicQCOptions.onlySnp).append('|').append(io.genomicQCOptions.onlyIndel).
                append('|').append(io.popupQCOptions.hwe).append('|').append(io.popupQCOptions.minObsRate).append('|').
                append(io.popupQCOptions.localMaf).append('|').append(io.popupQCOptions.localAf).append('|').
                append(io.popupQCOptions.localAltCount).append(uIDS == null ? "." : uIDS.toString());
        sb.append('|').append(io.genomicQCOptions.svTypes == null ? "." : Arrays.toString(io.genomicQCOptions.svTypes));

        sb.append('|').append(io.genomicQCOptions.excludedRegions.toString())
                .append('|').append(io.genomicQCOptions.includedRegions.toString());
        return ITrack.digest(sb.toString());
    }
}