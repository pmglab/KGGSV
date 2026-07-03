package edu.sysu.pmglab.kggsv.task.merge.individual;

import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.Workflow;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kggsv.Utility;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;
import edu.sysu.pmglab.kggsv.setting.command.merge.sv.MergeMethod;
import edu.sysu.pmglab.kggsv.setting.command.merge.sv.MergeMethodParam;
import edu.sysu.pmglab.kggsv.task.merge.individual.base.IndividualManager;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.bin.BinManager;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.bin.MergeBin;
import edu.sysu.pmglab.kggsv.task.merge.individual.method.MergeManager;
import edu.sysu.pmglab.kggsv.task.merge.individual.method.collection.ChromosomeSVCollection;
import edu.sysu.pmglab.kggsv.task.merge.individual.method.collection.MultiBinSSVCollector;
import edu.sysu.pmglab.kggsv.task.merge.individual.method.output.DefaultMergedSVECCOutputRule;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.packer.TaggedFile;
import edu.sysu.pmglab.packer.writer.PackerWriter;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.SDFHeader;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.genome.SVCoordinate;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;
import gnu.trove.map.hash.TIntObjectHashMap;

import java.io.File;
import java.io.IOException;
import java.util.Map;
import java.util.Optional;


/**
 * @author Wenjie Peng
 * @create 2025-11-09 22:52
 * @description
 */
public class BatchBinMergeTask implements ITask {
    static Map<Chromosome, IntIntervalTree<Void>> excludedRegions;
    int threads;
    File outputFile;
    File outputDirPath;
    String mergeMethod;
    // index
    int numOfMaxLoadedSV;

    File outputDirPathForIndex;
    String cryptoMethod;
    String cryptoKey;

    public BatchBinMergeTask(File workspace, GeneralIOOptions generalIOOptions, boolean mkdirs) throws IOException {
        // index
        this.outputDirPathForIndex = FileUtils.getSubFile(workspace, this.getClass().getSimpleName());
        if (mkdirs) {
            this.outputDirPathForIndex.mkdirs();
        }
        outputFile = FileUtils.getSubFile(outputDirPathForIndex, BuildIndexFileTask.SUFFIX);
        this.numOfMaxLoadedSV = MergeMethodParam.numOfLoadedSV;

        this.threads = generalIOOptions.runtimeGroup.threads;
        this.mergeMethod = MergeMethodParam.mergeMethod;
        this.outputDirPath = FileUtils.getSubFile(workspace, this.getClass().getSimpleName());
        if (mkdirs) {
            this.outputDirPath.mkdirs();
        }
        DefaultMergedSVECCOutputRule.COORDINATE_CALCULATE_METHOD = MergeMethodParam.consensusPositionCalculationMethod;
        outputFile = FileUtils.getSubFile(outputDirPath, OutputFileNameSet.getAnnotationFileName() + ".pack");
        this.cryptoKey = generalIOOptions.runtimeGroup.getCryptoKey(outputFile.getCanonicalPath(), 12);
        this.cryptoMethod = generalIOOptions.runtimeGroup.getCryptoMethod();
    }

    /**
     * 读取某个SDF文件中位于mergeBin中的所有SV
     * 关键优化：使用批量接口减少锁竞争，提升性能
     *
     * @param workflow
     * @param fileIndex
     * @param bin
     * @param simpleSVCollector
     */
    private static void addReaderTask(Workflow workflow, IndividualManager individualManager, int fileIndex,
                                      BinManager.CoordinateBinWithIndex bin, MultiBinSSVCollector simpleSVCollector) {
        workflow.addTask((statusVar, contextVar) -> {
            SDFReader sdfReader = individualManager.acquireReaderByIndex(fileIndex, SDFReaderMode.MERGE);
            sdfReader.limit(bin.getStartPointer(), bin.getEndPointer());

            try {
                // 关键优化：使用批量收集，减少锁竞争
                // 对于5万个文件的场景，批量处理可以大幅减少锁获取次数
                DList<StandardDecompositionSV> batch = DList.init();
                final int BATCH_SIZE = 10000; // 批量大小，可根据实际情况调整

                StandardDecompositionSV sdsv;
                while ((sdsv = sdfReader.read()) != null) {
                    if (!filterInputSV(sdsv)) {
                        continue;
                    }

                    if (MergeManager.retainMergeTrace) {
                        sdsv.setProperty("Index", sdfReader.tell() - 1);
                    }
                    sdsv.setFileIndex(fileIndex);
                    batch.add(sdsv);

                    // 达到批量大小时，批量提交
                    if (batch.size() >= BATCH_SIZE) {
                        simpleSVCollector.acceptBatch(batch);
                        batch.clear();
                    }
                }

                // 处理剩余的 SV
                if (!batch.isEmpty()) {
                    simpleSVCollector.acceptBatch(batch);
                }
            } finally {
                individualManager.releaseReaderByIndex(fileIndex, sdfReader);
            }
        });
    }

    public static void setExcludedRegions(Map<Chromosome, IntIntervalTree<Void>> excludedRegions) {
        if (excludedRegions == null || excludedRegions.isEmpty()) return;
        BatchBinMergeTask.excludedRegions = excludedRegions;
    }

    protected static boolean filterInputSV(StandardDecompositionSV sv) {
        if (sv.getType() != SVType.INS && (sv.length() >= MergeMethodParam.maxSVLen || sv.length() <= MergeMethodParam.minSVLen)) {
            return false;
        }
        SVCoordinate coordinate = sv.getCoordinate();
        Chromosome chromosome = coordinate.getChromosome();
        if (excludedRegions == null || excludedRegions.isEmpty() || !excludedRegions.containsKey(chromosome)) {
            return true;
        }
        IntIntervalTree<Void> interval = excludedRegions.get(chromosome);
        if (interval == null) {
            // 这条染色体上的变异全部忽略
            return false;
        }
        return !interval.contains(coordinate.getCoordinateInterval().start(), coordinate.getCoordinateInterval().end());
    }

    private void prepareAllSDF(File inputFile, LiveFile packIndexFile) throws IOException {
        Packer packedFile = new Packer().unpack(LiveFile.of(inputFile.getCanonicalPath()), packIndexFile);
        IndividualManager.init(packedFile);
        LogBackOptions.getRootLogger().info("Initialized {} SDF entries (lazy reader mode, no preloading).", packedFile.size());
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        File inputFile = context.cast("AnnotationBaseVariantSet");
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        if (updatedVariantSet == null) {
            updatedVariantSet = false;
        }
        LiveFile packIndexFile = context.cast("AnnotationBaseVariantSetIndex");

        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(
                this.getClass().getName(),
                Utility.MD5File(inputFile, packIndexFile), digest());
        Optional<File> outputPathOpt = KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);
        if (!updatedVariantSet && outputPathOpt.isPresent() && outputFile.exists()) {
            context.put("UpdatedBaseVariantSet", false);
            context.put(SDF2BGZTask.class, outputPathOpt.get());
            context.put("AnnotationBaseVariantSet", this.outputFile);
            return;
        }

        prepareAllSDF(inputFile, packIndexFile);
        Workflow workflow = new Workflow(threads);
        BuildIndexFileTask buildIndexFileTask = new BuildIndexFileTask(
                threads, outputFile.getParentFile(), outputDirPathForIndex,
                inputFile, packIndexFile, numOfMaxLoadedSV, mergeMethod, excludedRegions
        ).setWorkflow(workflow);
        buildIndexFileTask.execute(status, context);
        if (BuildIndexFileTask.excludeSVNum.sum() > 0) {
            LogBackOptions.getRootLogger().info("{} non-Insertion SVs are excluded SV with length over {} or shorter than {}",
                    BuildIndexFileTask.excludeSVNum.sum(), MergeMethodParam.maxSVLen, MergeMethodParam.minSVLen);
        }


        // 初始化
        BinManager binManager = BinManager.getInstance();
        DList<String> allChromosomeBins = binManager.obtainValidChromosome();
        IndividualManager individualManager = IndividualManager.getInstance();
        MergeManager mergeManager = MergeManager.getInstance().initOutputDir(outputDirPath.getAbsolutePath()).initMergeMethod(mergeMethod);
        ChromosomeSVCollection chromosomeSVCollectionInstance = ChromosomeSVCollection.getInstance();

        LogBackOptions.getRootLogger().info("Starting SV merging process - processing windows chromosome by chromosome");
        // 依次对每个染色体进行合并
        while (!allChromosomeBins.isEmpty()) {
            String chromosome = allChromosomeBins.popFirst();
//            if (!chromosome.equals("2")) {
//                int sssss = 0;
//                continue;
//            }
            ProgressBar bar = new ProgressBar.Builder()
                    .setTextRenderer("Chromosome " + chromosome + " Merge Speed", "windows")
                    .start();
            Map.Entry<MergeBin, DList<BinManager.CoordinateBinWithIndex>> nextMergedBin = null, currMergeBin;
            try {
                while (true) {
                    if (nextMergedBin == null) {
                        nextMergedBin = binManager.nextMergeBin(chromosome);
                    }
                    currMergeBin = nextMergedBin;
                    nextMergedBin = binManager.nextMergeBin(chromosome);
                    if (currMergeBin != null) {
                        // 关键优化：改进任务分配策略，减少 workflow.execute() 调用
                        // 对于5万个文件的场景，减少同步开销可以显著提升性能
                        TIntObjectHashMap<BinManager.CoordinateBinWithIndex> relatedSDFBin = chromosomeSVCollectionInstance.getRelatedSDFBin(currMergeBin);
                        IntDList relatedFileIndexList = IntDList.wrap(relatedSDFBin.keys());
                        int numOfRelatedFile = relatedFileIndexList.size();

                        // 批量添加任务，减少 workflow.execute() 调用次数
                        // 使用更大的批次大小，充分利用线程池
                        int batchSize = Math.max(threads * 2, 100); // 至少是线程数的2倍，或100
                        int indexOfCurrSVLoadFile = 0;

                        while (indexOfCurrSVLoadFile < numOfRelatedFile) {
                            int tasksAdded = 0;
                            // 批量添加任务
                            while (indexOfCurrSVLoadFile < numOfRelatedFile && tasksAdded < batchSize) {
                                int fileIndex = relatedFileIndexList.get(indexOfCurrSVLoadFile);
                                BinManager.CoordinateBinWithIndex bin = relatedSDFBin.get(fileIndex);
                                if (bin != null) {
                                    addReaderTask(workflow, individualManager, fileIndex, bin,
                                            chromosomeSVCollectionInstance.getSVCollector()
                                    );
                                    tasksAdded++;
                                }
                                indexOfCurrSVLoadFile++;
                            }

                            // 执行一批任务
                            if (tasksAdded > 0) {
                                workflow.execute();
                                workflow.clearTasks();
                            }
                        }

                        // 开始进行SV的合并和输出
                        mergeManager.mergeAndWriteParallel(chromosomeSVCollectionInstance, threads);
                        workflow.execute();
                        workflow.clearTasks();
                        bar.step(1);
                        continue;
                    }
                    // 当没有下一个bin的时候需要把最大idealEndPosition调到最大来处理剩余所有的SV
                    chromosomeSVCollectionInstance.getSVCollector().setIdealEndPosition2Max();
                    mergeManager.mergeAndWriteParallel(chromosomeSVCollectionInstance, threads);
                    workflow.execute();
                    workflow.clearTasks();
                    bar.step(1);
                    break;
                }
            } finally {
                // 关键优化：确保每个染色体处理完成后立即清理所有数据，释放内存
                // 使用 finally 块确保即使发生异常也能清理
                chromosomeSVCollectionInstance.clear();
                bar.close();

                // 关键优化：提示 GC 回收内存（可选，但有助于及时释放大对象）
                // 在处理大量染色体时，及时释放内存可以避免 OOM
                if (!allChromosomeBins.isEmpty()) {
                    // 只在还有更多染色体需要处理时提示 GC
                    // 避免在最后一个染色体时不必要的 GC
                    System.gc();
                }
            }
        }
        mergeManager.finish();
        individualManager.clearReaderCache();
        // 合并多个type的result
        // LogBackOptions.getRootLogger().info("Start concatenating the merged results of different SV types.");
        File outputSDF = mergeManager.concatMergedRes(workflow);
        long SVNum = (new ECCTable(outputSDF)).numOfRecords();
        SDFHeader varHeader = SDFHeader.load((new ECCTable(outputSDF)).getOptions());

        LiveFile eccFile = LiveFile.of(outputSDF.getCanonicalPath());
        File outputPack = new File(outputSDF.getPath() + ".pack");
        PackerWriter writer = new PackerWriter(outputPack.getCanonicalPath(), outputPack + ".pix");
        writer.add(TaggedFile.wrap(eccFile.name(), eccFile), cryptoMethod, cryptoKey);
        writer.close();
        outputSDF.delete();
        Utility.sortEccPackerFile(outputPack, eccFile.name(), cryptoMethod, cryptoKey, varHeader, 4);
        this.outputFile = outputPack;
        completeTaskResult.setOutputPath(this.outputFile);
        KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResult);
        context.put("UpdatedBaseVariantSet", true);
        context.put(BatchBinMergeTask.class, this.outputFile);
        context.put("AnnotationBaseVariantSet", this.outputFile);
        LogBackOptions.getRootLogger().info("{} SVs obtained by the position-centered merging", SVNum);
    }


    String digest() {
        String sb = MergeMethod.get(mergeMethod).digest() +
                "," +
                DefaultMergedSVECCOutputRule.COORDINATE_CALCULATE_METHOD +
                "," + cryptoKey + "," + cryptoMethod + "," +
                (excludedRegions == null ? "." : excludedRegions.toString());
        return ITrack.digest(sb);
    }

}
