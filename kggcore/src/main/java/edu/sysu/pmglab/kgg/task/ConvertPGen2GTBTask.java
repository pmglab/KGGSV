package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.container.entry.TEntry;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.intervaltree.longtree.LongIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCTableLoader;
import edu.sysu.pmglab.ecc.toolkit.option.bridge.IBridge;
import edu.sysu.pmglab.ecc.toolkit.option.input.InputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.PLINKInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.VCFInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.GECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.function.configurator.BiConfigurator;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.genotype.GenotypeModel;
import edu.sysu.pmglab.gecc.toolkit.plink.PLINKFile;
import edu.sysu.pmglab.gecc.toolkit.plink.PLINKType;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.GenomicFileType;
import edu.sysu.pmglab.io.genomic.GenomicInput;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.Utility;
import edu.sysu.pmglab.kgg.io.UniqueFileNameGenerator;
import edu.sysu.pmglab.kgg.option.RuntimeOptions;
import edu.sysu.pmglab.progressbar.MultiProgressBar;
import edu.sysu.pmglab.progressbar.TextProgressRenderers;

import java.io.File;
import java.io.IOException;
import java.util.Optional;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;

/**
 * 将 PGEN 文件转换为 GTB 文件的任务对象
 * 最终输出: OutputFileNameSet.class 对象
 */
public class ConvertPGen2GTBTask implements ITask {
    /**
     * 输入文件名
     */
    final GenomicInput<PLINKFile> plinkFiles;

    /**
     * 输出文件夹
     */
    final File outputDir;
    //Note needGTY_QCMetrics=true may decrease the speed in parallel computing because of thread synchronizing
    boolean showGTY_QCMetrics = false;

    GenotypeModel model = GenotypeModel.HARDCALL;

    RuntimeOptions runtimeOptions;


    public ConvertPGen2GTBTask(RuntimeOptions runtimeOptions, GenomicInput<PLINKFile> plinkFiles, File workspace) {
        this.outputDir = FileUtils.getSubFile(workspace, this.getClass().getSimpleName());

        FileUtils.ensureDirExists(this.outputDir);
        this.plinkFiles = plinkFiles;
        this.runtimeOptions = runtimeOptions;
    }


    public void execute(Status status, Context context) throws Exception, Error {
        // PLINKFile.load("xxx", PLINKType.PGEN);
        // PLINKFile.load("xxx", PLINKType.BED);
        // PLINKReader reader = PLINKFile.load("xxx", PLINKType.BED).instance();

        ITrack track = context.getTracker();
        boolean isConverted = false;


        DList<ECCTable> convertedInputFiles = DList.init();

        long pointer = 0;
        LongIntervalTree<TEntry<String, Long>> sources = new LongIntervalTree<>();
        ECCTableLoader loader = new ECCTableLoader();
        for (int sourceIndex = 0; sourceIndex < this.plinkFiles.numOfSources(); sourceIndex++) {
            PLINKFile plinkFile = this.plinkFiles.getSource(sourceIndex);
            LiveFile filePath = LiveFile.of(plinkFile.getOptions().toString());
            File currentOutputFile = new File(this.outputDir, UniqueFileNameGenerator.generateWithExtension(filePath, ".gecc", "plinkFile", "plinkFile.gz", "plinkFile.bgz"));
            TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(filePath), digest());
            Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);
            if (outputPathOpt.isPresent() && outputPathOpt.get().getPath().equals(currentOutputFile.getPath())) {
                ECCTable output = new ECCTable(currentOutputFile);
                convertedInputFiles.add(output);

                sources.add(pointer, pointer + output.numOfRecords() - 1, new TEntry<>(currentOutputFile.getCanonicalPath(), pointer));
                pointer += output.numOfRecords();
                continue;
            }
            try (MultiProgressBar bar = new MultiProgressBar.Builder()
                    .setRenderers(new TextProgressRenderers()
                            .add("Input", "variants")
                            .add("Output", "variants")
                    )
                    .start()) {
                Processor.addInputs(plinkFiles.sources().map(file -> {
                            try {
                                return new PLINKInputOption(file.toString(), plinkFiles.type() == GenomicFileType.PLINK_BED ? PLINKType.BED : PLINKType.PGEN);
                            } catch (IOException e) {
                                throw new RuntimeException(e);
                            }
                        }))
                        .setOutput(new GECCOutputOption("TODO"))
                        .configureWithFirstInput((BiConfigurator<VCFInputOption, GECCOutputOption>) (input, output) -> {
                            output.addMetas(input.getMetas());
                            // ECCMetas meta = new ECCMetas(ECCOptionUtils.decode(new ECCTable(file).getOption("VCF_ORIGIN_META")));
                        })
                        .configure((inputs, output) -> {
                            for (InputOption<Variant> input : inputs) {
                                output.addIndividuals(((PLINKInputOption) input).getUIDs());
                            }
                        })
                        .bridge(() -> new IBridge<Variant, Variant, GECCOutputOption>() {
                            IndexableSet<String> individualsInInput;
                            IntDList individualMasker;

                            @Override
                            public void initialize(InputOption<Variant> input, GECCOutputOption output) {
                                individualsInInput = ((PLINKInputOption) input).getUIDs();
                                individualMasker = output.getIndividuals().findIndicesIn(individualsInInput);
                            }

                            @Override
                            public void release() {
                                individualMasker = null;
                                individualsInInput = null;
                            }

                            @Override
                            public Variant bridge(long p, Variant variant) {
                                bar.step(1, 0);


                                variant.setGenotypes(variant.getGenotypes().subGenotypes(individualMasker));
                                bar.step(0, 1);
                                return variant;
                            }
                        })
                        .submit(runtimeOptions.threads);
            }
        }


        context.put("UpdatedBaseVariantSet", isConverted);

        // 多个文件输入时, 需要检查样本顺序和数量是否一致
        // 设置全局上下文容器参数
        //context.put("ConvertedInputGECCWithGty", convertedFileSet);
    }


    private String replaceFileName(String fileName) {
        return fileName.replaceAll("hg19", "hg38")
                .replaceAll("hg18", "hg38")
                .replaceAll("hg36", "hg38")
                .replaceAll("GRCh37", "hg38");
    }


    private String digest() {
        return ITrack.digest(this.plinkFiles);
    }
}
