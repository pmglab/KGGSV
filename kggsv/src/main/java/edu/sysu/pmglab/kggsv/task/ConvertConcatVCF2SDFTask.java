package edu.sysu.pmglab.kggsv.task;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.GECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.target.PackedEntryTarget;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.ThreadQueue;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.function.configurator.BiConfigurator;
import edu.sysu.pmglab.function.filter.Filter;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.IHardCallFilter;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.IHardCallJointFilter;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kggsv.io.InputType;
import edu.sysu.pmglab.kggsv.io.sv.GlobalFilterSummaryInConverter;
import edu.sysu.pmglab.kggsv.io.sv.SDFConverter;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;
import edu.sysu.pmglab.kggsv.setting.SVFileOption;
import edu.sysu.pmglab.kggsv.setting.command.SVFileSetInputGroup;
import edu.sysu.pmglab.kggsv.setting.command.VCFQCOptions;
import edu.sysu.pmglab.objectpool.ObjectFactory;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.packer.TaggedFile;
import edu.sysu.pmglab.packer.crypto.UIDGenerator;
import edu.sysu.pmglab.packer.writer.PackedEntryIndexer;
import edu.sysu.pmglab.packer.writer.PackerWriter;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.SDFReader;

import java.io.File;
import java.io.IOException;
import java.text.DecimalFormat;
import java.util.HashMap;
import java.util.LinkedList;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.concurrent.atomic.LongAdder;


/**
 * 将 VCF 文件转换为 SDF 文件的任务对象
 * 最终输出: OutputFileNameSet.class 对象
 */
public class ConvertConcatVCF2SDFTask implements ITask {
    /**
     * 输入文件名
     */
    final SVFileOption inputSVFileOption;
    final File outputDir;
    int threads;
    boolean inputOnePack;
    // Note needGTY_QCMetrics=true may decrease the speed in parallel computing because of thread synchronizing
    RefGenomeVersion refG;
    VCFQCOptions vcfOptions;
    File concatSDFFile;
    boolean showGenotypeQCMetrics;
    RefGenomeVersion globalAnnotationGenomeVersion;
    String cryptoMethod;
    String cryptoKay;

    public ConvertConcatVCF2SDFTask(int threads, SVFileSetInputGroup inputSVGroup,
                                    VCFQCOptions vcfOptions, File outputDir, boolean mkdir) {
        if (mkdir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.threads = threads;
        this.inputOnePack = false;
        this.outputDir = outputDir;
        this.vcfOptions = vcfOptions;
        this.showGenotypeQCMetrics = true;
        GlobalFilterSummaryInConverter.init(showGenotypeQCMetrics);
        this.inputSVFileOption = inputSVGroup.getInputFromSVFiles();

        this.refG = this.inputSVFileOption.getRefG();
        this.globalAnnotationGenomeVersion = inputSVGroup.globalAnnotationGenomeVersion;

        GlobalFilterSummaryInConverter.init(showGenotypeQCMetrics);
        SDFConverter.showSVLoadInfo.set(true);
        GlobalFilterSummaryInConverter globalFilterSummaryInConverter = GlobalFilterSummaryInConverter.getInstance();

        if (!vcfOptions.disableQC) {
            // 加入gty filter
            for (ObjectFactory<IHardCallFilter> genotypeController : vcfOptions.getGenotypeControllers()) {
                globalFilterSummaryInConverter.addGtyFilter(genotypeController);
            }

            for (ObjectFactory<IHardCallJointFilter> genotypeController : vcfOptions.getGenotypeJointControllers()) {
                globalFilterSummaryInConverter.addGtyJointFilter(genotypeController);
            }
            // 加入SV filter
//            DList<Filter<SV>> variantControllers = vcfOptions.getVariantControllers();
//            for (Filter<SV> variantController : variantControllers) {
//                globalFilterSummaryInConverter.addSVFilter(variantController);
//            }
        }
    }

    public ConvertConcatVCF2SDFTask(GeneralIOOptions generalIOOptions, VCFQCOptions vcfOptions, File outputDir, boolean makeDir) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputDir = outputDir;
        this.vcfOptions = vcfOptions;
        this.inputOnePack = generalIOOptions.inputOnePack();

        this.threads = generalIOOptions.runtimeGroup.threads;
        this.cryptoMethod = generalIOOptions.runtimeGroup.getCryptoMethod();
        this.cryptoKay = generalIOOptions.runtimeGroup.getCryptoKey(outputDir.getName(), 12);
        this.showGenotypeQCMetrics = vcfOptions.showGTY_QCMetrics;

        SVFileSetInputGroup SVFileSetInputGroup = generalIOOptions.getSVInputTypeGroup();
        this.inputSVFileOption = SVFileSetInputGroup.getInputFromSVFiles();
        this.refG = this.inputSVFileOption.getRefG();
        this.globalAnnotationGenomeVersion = SVFileSetInputGroup.globalAnnotationGenomeVersion;

        GlobalFilterSummaryInConverter.init(showGenotypeQCMetrics);
        SDFConverter.showSVLoadInfo.set(generalIOOptions.showFileLoadInfo);
        GlobalFilterSummaryInConverter globalFilterSummaryInConverter = GlobalFilterSummaryInConverter.getInstance();

        if (!vcfOptions.disableQC) {
            // 加入gty filter
            for (ObjectFactory<IHardCallFilter> genotypeController : vcfOptions.getGenotypeControllers()) {
                globalFilterSummaryInConverter.addGtyFilter(genotypeController);
            }

            for (ObjectFactory<IHardCallJointFilter> genotypeController : vcfOptions.getGenotypeJointControllers()) {
                globalFilterSummaryInConverter.addGtyJointFilter(genotypeController);
            }
            // 加入SV filter
//            DList<Filter<SV>> variantControllers = vcfOptions.getVariantControllers();
//            for (Filter<SV> variantController : variantControllers) {
//                globalFilterSummaryInConverter.addSVFilter(variantController);
//            }
        }

    }

    public static void main0(String[] args) throws IOException {
        PackerWriter writer = new PackerWriter("out1");
        writer.add(TaggedFile.wrap("1", LiveFile.of("/data/MyJava/idea/kgg/data/FY23.ped")), "SHUFFLE", "1234");
        writer.add(TaggedFile.wrap("2", LiveFile.of("/data/MyJava/idea/kgg/data/FY23.ped")));
        writer.close();

        Packer packer = new Packer().unpack(LiveFile.of("out1"), LiveFile.of("out1.pix"));
        System.out.println(packer.get("1").openReaderStream().read(8192));
    }

    public void execute(Status status, Context context) throws Exception, Error {
        if (inputOnePack) {
            return;
        }
        File concatSDFPixFile = FileUtils.getSubFile(outputDir.getParentFile(), CollectSDFTask.SDF_PACKER_PIX_SUFFIX);

        try {
            String inputParamFileMD5 = digestAllFileMetas();
            TaskTracker.TaskResult completeTaskResultAll = new TaskTracker.TaskResult(
                    this.getClass().getName(),
                    ".",
                    inputParamFileMD5 // Recalculate or pass if already computed
            );

            Optional<File> outputPathOpt = KggAppRuntime.globalTaskTracker().checkTask(completeTaskResultAll);
            outputPathOpt.ifPresent(file -> concatSDFFile = file);
            if (concatSDFFile == null) {
                concatSDFFile = FileUtils.getSubFile(outputDir.getParentFile(), CollectSDFTask.SDF_PACKER_SUFFIX);
            }

            if (outputPathOpt.isPresent() && concatSDFFile.exists()) {
                context.put("AnnotationBaseVariantSet", concatSDFFile);
                context.put("UpdatedBaseVariantSet", false);
                return;
            }


            ThreadQueue threadPool = new ThreadQueue(threads);

            InputType inputType = inputSVFileOption.getType();
            RefGenomeVersion refG = inputSVFileOption.getRefG();
            DList<SVFileOption.SVFileInstance> inputFiles = inputSVFileOption.inputFiles;
            String inputParamMD5 = digestSDFQCMatrix();
            final int previousSVLoadInfoMaxCount = SDFConverter.svLoadInfoMaxCount.get();
            final int minLogFileNum = 3;
            final int perFileLogCap = inputFiles.size() > minLogFileNum ? minLogFileNum : Integer.MAX_VALUE;
            // if (SDFConverter.showSVLoadInfo.get() && inputFiles.size() > minLogFileNum)
            if (inputFiles.size() > minLogFileNum) {
                KggAppRuntime.GlobalLogger.info(
                        "Detected {} input files (>{}): only the first {} per-file conversion/load summaries will be shown.",
                        inputFiles.size(), minLogFileNum, minLogFileNum
                );
            }
            SDFConverter.configureSVLoadInfoQuota(perFileLogCap);
            GlobalFilterSummaryInConverter globalFilterSummaryInConverter = GlobalFilterSummaryInConverter.getInstance();
            globalFilterSummaryInConverter.startProgress();
            try {
                for (int i = 0; i < inputFiles.size(); i++) {
                    threadPool.addTask(new ConvertSingleFileThread(
                            outputDir, inputParamMD5, inputType, refG,
                            globalAnnotationGenomeVersion, inputFiles.get(i)
                    ));
                }
                threadPool.close();
            } finally {
                SDFConverter.configureSVLoadInfoQuota(previousSVLoadInfoMaxCount);
            }
            globalFilterSummaryInConverter.endProgress();

            String outQCInfo = "";
            if (!vcfOptions.disableQC) {
                long totalOriginGTY = globalFilterSummaryInConverter.getTotalOriginGTY().sum();
                if (totalOriginGTY > 0) {
                    long totalMissingGTY = globalFilterSummaryInConverter.getTotalMissingGTY().sum();
                    outQCInfo += "\n  " + globalFilterSummaryInConverter.getTotalMissingGTY() + "/" +
                            globalFilterSummaryInConverter.getTotalOriginGTY() +
                            "(" + new DecimalFormat("#.##%").format(((double) totalMissingGTY) / totalOriginGTY) + ")" + " genotypes with low quality are changed to non-call";
                }
                if (showGenotypeQCMetrics) {
                    Map<String, LongAdder> gtyFilterCounters = globalFilterSummaryInConverter.getGtyFilterCounters();
                    if (gtyFilterCounters.containsKey("GQ") && gtyFilterCounters.get("GQ").sum() > 0) {
                        outQCInfo += "\n  " + gtyFilterCounters.get("GQ").sum() + " genotypes with low quality (Phred Quality Score < " + vcfOptions.gtyGq + ") are changed to non-call";
                    }
                    if (gtyFilterCounters.containsKey("DP") && gtyFilterCounters.get("DP").sum() > 0) {
                        outQCInfo += "\n  " + gtyFilterCounters.get("DP").sum() + " genotypes with read depth < " + vcfOptions.gtyDp + " are changed to non-call";
                    }
                    String tag = "edu.sysu.pmglab.sdfa.input.vcf.quantitycontrol.genotype.DPJointFilter";
                    if (gtyFilterCounters.containsKey(tag) && gtyFilterCounters.get(tag).sum() > 0) {
                        outQCInfo += "\n  " + gtyFilterCounters.get(tag).sum() + " genotypes with read depth < " + vcfOptions.gtyDp + " are changed to non-call";
                    }


                    if (gtyFilterCounters.containsKey("FT") && gtyFilterCounters.get("PL").sum() > 0) {
                        outQCInfo += "\n  " + gtyFilterCounters.get("FT").sum() + " genotypes which do not match any of the specified values (" + new LinkedList<>(vcfOptions.gtyFt) + ") are changed to non-call";
                    }
                    if (gtyFilterCounters.containsKey("PL") && gtyFilterCounters.get("PL").sum() > 0) {
                        outQCInfo += "\n  " + gtyFilterCounters.get("PL").sum() + " genotypes with high probability to be confusing (Phred-scaled likelihoods < " + vcfOptions.gtyPl + ") are changed to non-call";
                    }
                    if (gtyFilterCounters.containsKey("AD") && gtyFilterCounters.get("AD").sum() > 0) {
                        outQCInfo += "\n  " + gtyFilterCounters.get("AD").sum() + " genotypes with the fraction of the reads carrying alternative allele > " + vcfOptions.gtyAdHomRef + " at a reference-allele homozygous genotype" + " or < " + vcfOptions.gtyAdHomAlt + " at an alternative-allele homozygous genotype" + " or < " + vcfOptions.gtyAdHet + " at a heterozygous genotype are changed to non-call";
                    }
                }

//                if (countSeqInfo.sum() > 0) {
//                    outQCInfo += "\n  " + countSeqInfo.sum() + " variants with the information field contain or do not contain (starts with ^) " + options.value("--seq-info") + " are excluded";
//                }
                if (!outQCInfo.isEmpty()) {
                    KggAppRuntime.GlobalLogger.info("Quality Control Summaries: {}", outQCInfo);
                }
            }
            ConcurrentLinkedQueue<SDFReader> allSDFFiles = globalFilterSummaryInConverter.getAllSDFFiles();
            context.put("UpdatedBaseVariantSet", !allSDFFiles.isEmpty());

            if (!allSDFFiles.isEmpty()) {
                // TODO: append or not?
                Map<String, String> subjectSDFMap = new HashMap<>();

                // packer -> *.db, *.pix
                if (concatSDFPixFile.exists()) {
                    concatSDFFile.delete();
                }

                PackerWriter packer = new PackerWriter(concatSDFFile.getCanonicalPath(), FieldMeta.of(null, "TAG", FieldType.stringIndexableSet));
                for (SDFReader reader : allSDFFiles) {
                    // FIXME!!!
                    IndexableSet<String> subjectIDs = reader.getIndividuals();
                    if (subjectIDs == null || subjectIDs.isEmpty()) {
                        packer.add(TaggedFile.wrap(reader.getFile().name(), reader.getFile()), this.cryptoMethod, this.cryptoKay);
                    } else {
                        packer.add(TaggedFile.wrap(subjectIDs.valueOf(0), reader.getFile()).setProperty("TAG", subjectIDs), this.cryptoMethod, this.cryptoKay);
                    }
                    for (String subjectID : subjectIDs) {
                        subjectSDFMap.put(subjectID, reader.getFile().name());
                    }
                    // 当输入文件为SDF文件时, 不删除原始SDF文件
                    if (!inputType.equals(InputType.SDF)) {
                        LiveFile file = reader.getFile();
                        if (!file.name().endsWith(".vcf.gz")) {
                            // FileUtils.delete(file.path());
                        }
                    }
                }

                packer.close();
                allSDFFiles.clear();
                completeTaskResultAll.setOutputPath(concatSDFFile);
                KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResultAll);
                context.put("AnnotationBaseVariantSet", concatSDFFile);
                context.put("subjectSDFMap", subjectSDFMap);
                context.put("UpdatedBaseVariantSet", true);
            } else {
                throw new Exception("No SDF data");
            }
        } finally {
            if (context.get("AnnotationBaseVariantSet") == null) {
//                if (concatSDFFile != null && concatSDFFile.exists()) {
//                    concatSDFFile.delete();
//                }
//                if (concatSDFPixFile.exists()) {
//                    FileUtils.delete(concatSDFPixFile.getPath());
//                }
            }
        }
    }


//    /**
//     * Checks the compression of the input file and logs warnings if it's not optimally compressed (BGZ).
//     *
//     * @throws IOException
//     */
//    private int compressionTheadCheck(LiveFile inputFile, int presetTheadNum) throws IOException {
//
//        if (inputFile.isBGZCompressed()) {
//            if (!inputFile.withExtension(".gz", ".bgz")) {
//                KggAppRuntime.GlobalLogger.warn("The file {} is BGZIP compressed but does not have a standard extension (.gz, .bgz).", inputFile.name());
//            }
//            return 1;
//        } else if (inputFile.isGZCompressed()) {
//            KggAppRuntime.GlobalLogger.warn("The file {} is GZIP compressed, not BGZIP. It cannot be processed in parallel, which may impact performance.", inputFile.name());
//            return 1;
//        }
//        return presetTheadNum;
//    }

    private String replaceFileName(String fileName) {
        return fileName.replaceAll("hg19", "hg38").replaceAll("hg18", "hg38").replaceAll("hg36", "hg38").replaceAll("GRCh37", "hg38");
    }

    private String digestAllFileMetas() {
        String digest = inputSVFileOption.digestParamAndFile();
        return ITrack.digest(digest + "|" +
                        vcfOptions.disableQC + "|" + vcfOptions.gtyGq + "|" +
                        vcfOptions.gtyDp + "|" + vcfOptions.gtyAdHomRef + "|" +
                        vcfOptions.gtyAdHomAlt + "|" + vcfOptions.gtyAdHet + "|" + vcfOptions.gtyPl + "|"
                , this.cryptoMethod, this.cryptoKay,
                vcfOptions.mq, vcfOptions.fs, vcfOptions.qual
//                vcfOptions.af + "|" +
//                vcfOptions.ac + "|" +
//                vcfOptions.an + "|" +
//                vcfOptions.infoQC + "|" +
//                vcfOptions.mq + "|" +
//                vcfOptions.fs + "|" +
//                vcfOptions.qual + "|" +
//                vcfOptions.rangeOfAlleleNum + "|" +
//                vcfOptions.seqFilter
        );
    }

    private String digestSDFQCMatrix() {
        String digest = inputSVFileOption.digestParam();
        return ITrack.digest(digest + "|" +
                        vcfOptions.disableQC + "|" + vcfOptions.gtyGq + "|" +
                        vcfOptions.gtyDp + "|" + vcfOptions.gtyAdHomRef + "|" +
                        vcfOptions.gtyAdHomAlt + "|" + vcfOptions.gtyAdHet + "|" + vcfOptions.gtyPl + "|"
                , this.cryptoMethod, this.cryptoKay,
                vcfOptions.mq, vcfOptions.fs, vcfOptions.qual
//                vcfOptions.af + "|" +
//                vcfOptions.ac + "|" +
//                vcfOptions.an + "|" +
//                vcfOptions.infoQC + "|" +
//                vcfOptions.mq + "|" +
//                vcfOptions.fs + "|" +
//                vcfOptions.qual + "|" +
//                vcfOptions.rangeOfAlleleNum + "|" +
//                vcfOptions.seqFilter
        );
    }

    public static void main(String[] args) throws IOException {
        UIDGenerator generator =  new UIDGenerator("UKB_WES");
        ProgressBar bar = new ProgressBar.Builder().setTextRenderer("Processed", "variants").start();
        PackerWriter pw = new PackerWriter("/Users/zlb/数据/UKBB/WES/23158/ALL.hg38.gecc");
        ThreadQueue queue = new ThreadQueue();
        for (Chromosome chromosome : Chromosome.values()) {
            String path = "/Users/zlb/数据/UKBB/WES/23158/chr" + chromosome + ".hg38.gecc";
            if (LiveFile.exists(path)) {
                queue.addTask(new ITask() {
                    @Override
                    public void execute(Status status, Context context) throws Exception, Error {
                        Processor.addInput(new GECCInputOption(path))
                                .setOutput(new GECCOutputOption(new PackedEntryTarget(pw, "chr" + chromosome)
                                        .setCrypto("SHUFFLE@BIND", generator.encode("chr" + chromosome, 8))), new Filter<Variant>() {
                                    @Override
                                    public boolean filter(Variant input) {
                                        bar.step(1);
                                        return true;
                                    }
                                })
                                .configureWithFirstInput(new BiConfigurator<GECCInputOption, GECCOutputOption>() {
                                    @Override
                                    public void configure(GECCInputOption i, GECCOutputOption o) {
                                        o.addIndividuals(i.getIndividuals());
                                    }
                                })
                                .submit(1);
                    }
                });
            }
        }
        queue.close();
        bar.close();
        pw.close();
    }
}
