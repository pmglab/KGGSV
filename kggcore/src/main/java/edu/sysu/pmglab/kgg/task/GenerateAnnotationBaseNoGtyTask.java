package edu.sysu.pmglab.kgg.task;


import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.toolkit.option.bridge.IBridge;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.InputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.GECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.gecc.toolkit.liftover.LiftOver;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.GECCSorter;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.option.KggIoOptionBundles;
import edu.sysu.pmglab.kgg.option.VCFQualityControlOptions;
import edu.sysu.pmglab.io.genomic.GenomicInput;
import edu.sysu.pmglab.kgg.setting.GlobalAnnotationGenomeVersion;

import java.io.File;
import java.util.HashMap;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.atomic.LongAdder;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;

/**
 * 生成注释文件
 */
public class GenerateAnnotationBaseNoGtyTask implements ITask {
    /**
     * 输出文件
     */
    final DList<GenomicInput<?>> inputs;
    File outputFile;


    /**
     * 累计突变计数标签信息
     */
    DList<FieldMeta> fieldMetasToAdd;
    RefGenomeVersion fromGenomeVersion;
    KggIoOptionBundles io;
    VCFQualityControlOptions vcfQualityControlOptions;

    /**
     * 连接多个 gtb 文件, 生成中间注释文件对象
     *
     * @param outputDir 输出数据文件夹, 由上层任务决定
     */
    public GenerateAnnotationBaseNoGtyTask(KggIoOptionBundles io, VCFQualityControlOptions vcfQualityControlOptions, File outputDir,
                                           DList<FieldMeta> fields, RefGenomeVersion fromGenomeVersion, DList<GenomicInput<?>> inputs) {
        outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
        FileUtils.ensureDirExists(outputDir);

        this.inputs = inputs;
        this.outputFile = new File(FileUtils.getSubFile(outputDir.getPath(), OutputFileNameSet.getAnnotationFileName()));
        this.fieldMetasToAdd = fields;
        this.fromGenomeVersion = fromGenomeVersion;
        this.io = io;
        this.vcfQualityControlOptions = vcfQualityControlOptions;
    }


    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        IntInterval alleleNumbers = io.genomicQCOptions.rangeOfAlleleNum;

        GenomicInput<?> processedFileSet = context.cast("ConvertedInputGECCWithGty");
        boolean anyLiftover = false;
        IndexableSet<String> allIndividualsFromGtyInputs = new LinkedSet<>();
        for (GenomicInput<?> input : this.inputs) {
            allIndividualsFromGtyInputs.addAll(input.getIndividuals());
            if (input.refGenomeVersion() != GlobalAnnotationGenomeVersion.refGenomeVersion) {
                anyLiftover = true;
            }
        }


        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        if (updatedVariantSet == null) {
            updatedVariantSet = false;
        }
        // boolean needRedo = updatedVariantSet || !this.outputFile.exists() || !track.contains(digest(this.outputFile, options, processedFileSet));
        boolean needRedo = updatedVariantSet;
        needRedo = needRedo || !this.outputFile.exists();

        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(),
                String.valueOf(processedFileSet.hashCode()), digest());
        Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);


        needRedo = needRedo || !outputPathOpt.isPresent();

        //这些变量是为统计参数过滤效果预留的（log文件）
        LongAdder countSnp = new LongAdder(), countIndel = new LongAdder(), countAlleleNum = new LongAdder();

        if (needRedo) {
            boolean isOnlySNP = io.genomicQCOptions.onlySnp;
            boolean isOnlyIndel = io.genomicQCOptions.onlyIndel;
            int threadNum = io.runtimeOptions.threads;
            ECCTable[] manger = processedFileSet.getStandardECCTables();

            final LiftOver liftOver = processedFileSet.refGenomeVersion().to(io.inputOptions.globalAnnotationGenomeVersion);

            boolean needUpdate = false;
            if (liftOver != LiftOver.ITSELF || isOnlySNP || isOnlyIndel) {
                needUpdate = true;
            }


            Map<InputOption<Variant>, GenomicInput<?>> inputMapper = new HashMap<>();
            DList<GECCInputOption> inputs = DList.init();
            for (GenomicInput<?> input: this.inputs) {
                for (ECCTable ecc: input.getStandardECCTables()) {
                    GECCInputOption option = new GECCInputOption(ecc);
                    inputMapper.put(option, input);
                    inputs.add(option);
                }
            }
            Processor.addInputs(inputs)
                    .setOutput(new GECCOutputOption(this.outputFile)
                            .addField("SOURCE", "FILE_ID", FieldType.string)
                            .addField("SOURCE", "FILE_POINTER", FieldType.varInt64)
                            .addField(anyLiftover ? FieldMeta.of("ORIGINAL_GENOME_VERSION", FieldType.string) : null)
                            .addField(anyLiftover ? FieldMeta.of("ORIGINAL_CHROM", FieldType.chromosome) : null)
                            .addField(anyLiftover ? FieldMeta.of("ORIGINAL_POS", FieldType.varInt32) : null)
                            .addFields(fieldMetasToAdd)
                            .addOption(ECCOptionItem.of(VariantPlugin.INDIVIDUAL_OPTION_KEY, allIndividualsFromGtyInputs))
                    )
                    .bridge(() -> new IBridge<Variant, Variant, GECCOutputOption>() {
                        LiftOver liftOver;
                        RefGenomeVersion refG;
                        Map<Chromosome, IntIntervalTree<?>> excludes;
                        Map<Chromosome, IntIntervalTree<?>> includes;
                        IndexableSet<String> currentIndividuals;

                        @Override
                        public void initialize(InputOption<Variant> input, GECCOutputOption output) {
                            GECCInputOption gecc = (GECCInputOption) input;
                            GenomicInput<?> g = inputMapper.get(input);
                            refG = g.refGenomeVersion();
                            liftOver = g.refGenomeVersion().to(GlobalAnnotationGenomeVersion.refGenomeVersion);
                            excludes = g.getExcludedRegion();
                            includes = g.getIncludedRegion();
                            currentIndividuals = gecc.getIndividuals();
                        }

                        @Override
                        public Iterable<Variant> bridges(long pointer, Variant variant) {
                            //exclude variants in non-standard chromosomes
                            if (alleleNumbers != null) {
                                IndexableSet<String> alleles = variant.getAlleles();
                                if (alleles == null || !alleleNumbers.contains(alleles.size())) {
                                    countAlleleNum.increment();
                                    return null;
                                }
                            }

                            if (liftOver != LiftOver.ITSELF) {
                                variant = liftOver.convert(variant);
                                if (variant == null) {
                                    return null;
                                }
                            }

                            if (excludes != null && excludes.containsKey(variant.getChromosome()) && excludes.get(variant.getChromosome()).contains(variant.getPosition()))
                                return null;
                            if (includes != null && (!includes.containsKey(variant.getChromosome()) || !includes.get(variant.getChromosome()).contains(variant.getPosition())))
                                return null;


                            if (liftOver != LiftOver.ITSELF) {
                                variant = liftOver.convert(variant);
                            }

                            DList<Variant> returns = variant.biallelic(Variant.BiallelicMode.SET_TO_MISSING).filter(v -> {
                                if (isOnlySNP) {
                                    for (String allele : v.getAlleles()) {
                                        if (allele.length() > 1 || !Variant.isStandardAllele(allele)) {
                                            return false;
                                        }
                                    }
                                    countSnp.increment();
                                }

                                if (isOnlyIndel) {
                                    if (v.alleleOfIndex(0).length() == v.alleleOfIndex(1).length()) {
                                        return false;
                                    }
                                    for (String allele : v.getAlleles()) {
                                        if (!Variant.isStandardAllele(allele)) {
                                            // <CNV> A
                                            return false;
                                        }
                                        if (!(allele.length() > 1 && allele.length() <= 50)) {
                                            return false;
                                        }
                                    }
                                    countIndel.increment();
                                }
                                return true;
                            });

                            if (returns.isEmpty()) {
                                return null;
                            }

                            return returns;
                        }
                    })
                    .submit(threadNum);

            GECCSorter.sort(this.outputFile, threadNum);

            // 提取坐标, liftover, 排序, 生成注释文件 (./kggsnv/GenerateBaseAnnotatedFile/result.anno.gtb)
            completeTaskResult.setOutputPath(outputFile.getCanonicalPath());
            globalTaskTracker().recordTaskCompletion(completeTaskResult);
            context.put("UpdatedBaseVariantSet", true);

            String outVFInfo = "";
            if (countSnp.sum() > 0) {
                outVFInfo += "\n  " + countSnp.sum() + " SNP variants are retained.";
            }
            if (countIndel.sum() > 0) {
                outVFInfo += "\n  " + countIndel.sum() + " InDel variants are retained.";
            }

            if (!outVFInfo.isEmpty()) {
                KggAppRuntime.GlobalLogger.info("Variant Filtration Summaries: {}", outVFInfo);
            }

            context.put("UpdatedBaseVariantSet", true);
        } else {
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
        }
        ECCTable manager = new ECCTable(this.outputFile);
        //KggAppRuntime.GlobalLogger.info("{} variants that passed variant filtration are stored in {}.", manager.numOfRecords(), manager.getFile().getPath());
        context.put("AnnotationBaseVariantFile", manager);
    }

    private String digest() {
        StringBuilder sb = new StringBuilder();
        sb.append(io.genomicQCOptions.rangeOfAlleleNum).append("|");
        sb.append(io.genomicQCOptions.onlySnp).append("|");
        sb.append(io.genomicQCOptions.onlyIndel);
        return ITrack.digest(sb.toString());
    }

}
