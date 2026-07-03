package edu.sysu.pmglab.kggsv.task.merge.gene;

import edu.sysu.pmglab.easytools.calculator.TranscriptCalculator;
import edu.sysu.pmglab.easytools.task.ProducerConsumerWorkFlow;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.intervaltree.inttree.IntNode;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.*;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kggsv.task.merge.gene.calculation.GeneCenteredCalculationContext;
import edu.sysu.pmglab.kggsv.task.merge.gene.collection.LoadedGeneBatchForGeneCenteredMerge;
import edu.sysu.pmglab.kggsv.task.merge.gene.collection.RefGeneElement;
import edu.sysu.pmglab.kggsv.task.merge.gene.output.PanAnnotationGeneOutputManager;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.annotation.preprocess.ConfigInput;
import edu.sysu.pmglab.sdfa.annotation.source.SourceManager;
import edu.sysu.pmglab.kggsv.Utility;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;

import java.io.File;
import java.util.Optional;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicReference;

/**
 * 按参考转录本批次加载基因，并行扫描各样本 SDF，写出基因层面 pan-annotation ECC。
 * <p>
 * 阶段 1 限制 SV 加载线程数以减轻 JNI/GC 压力；阶段 2 用固定线程池按基因并行计算并写出。
 * </p>
 *
 * @author Wenjie Peng
 * @create 2025-12-28
 */
public class PanAnnotationCalculateTask implements ITask {
    int thread;
    int numOfLoadedRNA;
    File outputDirPath;
    File refGenomeFile;
    File outputEccPath;

    int packedTaskSizePerTask = 200;

    /** 严格限制 JNI/IO 解压线程，防止 GCLocker 卡死 JVM 垃圾回收 */
    private static final int SV_LOAD_MAX_THREADS = 8;

    private static int progressStepForShard(int total, int numShards, int shardIndex) {
        if (numShards <= 0) {
            return total;
        }
        int base = total / numShards;
        int rem = total % numShards;
        return base + (shardIndex < rem ? 1 : 0);
    }

    public PanAnnotationCalculateTask(File workspace, GeneralIOOptions generalIOOptions, boolean mkdir) {
        this.thread = generalIOOptions.runtimeGroup.threads;
        this.numOfLoadedRNA = generalIOOptions.getGeneMergeGroup().numOfLoadedRNA;
        this.refGenomeFile = generalIOOptions.getAnnotationGroup().refResourcesConfig;
        this.outputDirPath = FileUtils.getSubFile(workspace, this.getClass().getSimpleName());
        if (mkdir) {
            this.outputDirPath.mkdirs();
        }
        outputEccPath = FileUtils.getSubFile(outputDirPath, "gene_pstr.ecc");
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        File inputFile = context.cast("AnnotationBaseVariantSet");

        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), digest());
        Optional<File> outputPathOpt = KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputEccPath = file);
        if (!updatedVariantSet && this.outputEccPath.exists() && outputPathOpt.isPresent()) {
            context.put("UpdatedBaseGeneSet", false);
            context.put("AnnotationBaseGeneSet", this.outputEccPath);
            return;
        }
        if (outputEccPath.exists()) {
            FileUtils.delete(outputEccPath);
        }

        Workflow workflow = new Workflow(thread);

        Boolean loadedRefGenome = context.cast("RefGenomeLoad");
        if (loadedRefGenome == null || !loadedRefGenome) {
            DList<Pipeline> pipelines = new ConfigInput(outputDirPath, LiveFile.of(refGenomeFile.getAbsolutePath()))
                    .annotationResourcePrepareTasks();
            for (Pipeline pipeline : pipelines) {
                workflow.addTask(pipeline);
            }
            workflow.execute();
            workflow.clearTasks();
        }

        Packer packedFile = new Packer().unpack(LiveFile.of(inputFile.getCanonicalPath()),
                LiveFile.exists(inputFile + ".pix") ? LiveFile.of(inputFile + ".pix") : null);
        IndividualManagerForGeneCenteredMerge individualManagerForGeneCenteredMerge = IndividualManagerForGeneCenteredMerge.getInstance();
        individualManagerForGeneCenteredMerge.prepareIndividualForGeneCenteredMerge(workflow, thread, packedFile);

        int minLoadedRNAIndex = 0, maxLoadedRNAIndex = 0;
        int numOfIndividuals = individualManagerForGeneCenteredMerge.numOfIndividuals;
        refGenomeFile = new File(SourceManager.getManager().getSourceByIndex(0).getFile().toString());

        PanAnnotationGeneOutputManager panAnnotationGeneOutputManager = PanAnnotationGeneOutputManager.init(numOfIndividuals, outputEccPath);
        GeneManagerForGeneCenteredMerge geneManagerForGeneCenteredMerge = GeneManagerForGeneCenteredMerge.init(refGenomeFile.getAbsolutePath(), numOfLoadedRNA);

        ProgressBar bar = new ProgressBar.Builder()
                .setInitialMax(geneManagerForGeneCenteredMerge.numOfAllRNAs())
                .setTextRenderer("Numeric annotation speed", "transcripts")
                .start();

        ProducerConsumerWorkFlow producerConsumerWorkFlow = new ProducerConsumerWorkFlow()
                .setPackedNumInOneTasks(packedTaskSizePerTask)
                .setNumOfAllTasks(numOfIndividuals);

        final int svLoadThreads = Math.max(1, Math.min(this.thread, SV_LOAD_MAX_THREADS));

        ExecutorService geneImpactComputePool = Executors.newFixedThreadPool(this.thread, r -> {
            Thread t = new Thread(r, "pan-gene-impact");
            t.setDaemon(false);
            return t;
        });
        
        try {
            batchLoop:
            while (true) {
                minLoadedRNAIndex = maxLoadedRNAIndex;
                maxLoadedRNAIndex = minLoadedRNAIndex + numOfLoadedRNA;
                IntInterval loadedRNALineRange = geneManagerForGeneCenteredMerge.loadRefRNA(minLoadedRNAIndex, maxLoadedRNAIndex);
                if (loadedRNALineRange == null) {
                    break batchLoop; 
                }
                maxLoadedRNAIndex = loadedRNALineRange.end();

                DList<RefGeneElement> loadedGeneBatch = geneManagerForGeneCenteredMerge.loadedGeneBatch;
                LoadedGeneBatchForGeneCenteredMerge loadedGeneBatchForGeneCenteredMerge =
                        LoadedGeneBatchForGeneCenteredMerge.init(minLoadedRNAIndex, maxLoadedRNAIndex, loadedGeneBatch);
                IndividualForGeneCenteredMerge.initCurrLoadedGenes(loadedGeneBatchForGeneCenteredMerge, thread);

                final int batchTranscriptSpan = loadedRNALineRange.end() - loadedRNALineRange.start();
                final int genesInBatch = loadedGeneBatch.size();
                final int progressSlots = genesInBatch + 1;
                final int perSlotBase = batchTranscriptSpan / progressSlots;
                final int perSlotExtraOne = batchTranscriptSpan % progressSlots;
                final int numIndividualShards = Math.max(1, (numOfIndividuals + packedTaskSizePerTask - 1) / packedTaskSizePerTask);

                // --- 阶段 1：受限读取文件 (SV) ---
                final int loadStepBudget = perSlotBase + (0 < perSlotExtraOne ? 1 : 0);
                final AtomicInteger loadShardIdx = new AtomicInteger(0);
                producerConsumerWorkFlow.setThreads(svLoadThreads);
                producerConsumerWorkFlow.init(workflow, (start, end) -> {
                    for (int i = start; i < end; i++) {
                        individualManagerForGeneCenteredMerge.getByIndex(i).loadSVForGeneBatch();
                    }
                    int s = loadShardIdx.getAndIncrement();
                    int inc = progressStepForShard(loadStepBudget, numIndividualShards, s);
                    if (inc != 0) {
                        synchronized (bar) {
                            bar.step(inc);
                        }
                    }
                });
                long tLoadStart = System.nanoTime();
                producerConsumerWorkFlow.execute();
                long tLoadEnd = System.nanoTime();

                // --- 阶段 2：全线程计算影响 ---
                long tComputeStart = System.nanoTime();
                final AtomicReference<Throwable> computeFailure = new AtomicReference<>();
                for (int geneIndex = 0; geneIndex < loadedGeneBatch.size(); geneIndex++) {
                    final int finalGeneIndex = geneIndex;
                    RefGeneElement refGeneElement = loadedGeneBatch.get(geneIndex);
                    final int slot = 1 + geneIndex;
                    final int geneStepBudget = perSlotBase + (slot < perSlotExtraOne ? 1 : 0);
                    final AtomicInteger geneShardIdx = new AtomicInteger(0);
                    final AtomicInteger sliceCounter = new AtomicInteger(0);
                    CountDownLatch geneLatch = new CountDownLatch(this.thread);
                    
                    for (int w = 0; w < this.thread; w++) {
                        geneImpactComputePool.submit(() -> {
                            int[] range = new int[]{-1, -1};
                            int[] overlappedLengthList = new int[7];
                            DList<IntNode<TranscriptCalculator.TranscriptRegion>> reusableOverlappedRegion = DList.init();
                            GeneCenteredCalculationContext contextLocal = GeneCenteredCalculationContext.getInstance();
                            
                            try {
                                while (computeFailure.get() == null) {
                                    int start = sliceCounter.getAndAdd(packedTaskSizePerTask);
                                    if (start >= numOfIndividuals) {
                                        break;
                                    }
                                    int end = Math.min(start + packedTaskSizePerTask, numOfIndividuals);
                                    
                                    float[] svImpact = contextLocal.acquireSVImpact();
                                    float[] rnaImpact = contextLocal.acquireRNAImpact();
                                    float[] geneImpact = contextLocal.acquireGeneImpact();

                                    for (int i = start; i < end; i++) {
                                        IndividualForGeneCenteredMerge individual = individualManagerForGeneCenteredMerge.getByIndex(i);
                                        individual.computeGeneImpact(finalGeneIndex, svImpact, rnaImpact, geneImpact, range, overlappedLengthList, reusableOverlappedRegion);
                                        panAnnotationGeneOutputManager.setPanAnnotationValueByIndividualIndex(i, geneImpact);
                                    }

                                    contextLocal.releaseSVImpact(svImpact);
                                    contextLocal.releaseRNAImpact(rnaImpact);
                                    contextLocal.releaseGeneImpact(geneImpact);

                                    int s = geneShardIdx.getAndIncrement();
                                    int inc = progressStepForShard(geneStepBudget, numIndividualShards, s);
                                    if (inc != 0) {
                                        synchronized (bar) {
                                            bar.step(inc);
                                        }
                                    }
                                }
                            } catch (Throwable t) {
                                computeFailure.compareAndSet(null, t);
                            } finally {
                                geneLatch.countDown();
                            }
                        });
                    }
                    geneLatch.await();
                    Throwable failed = computeFailure.get();
                    if (failed != null) {
                        if (failed instanceof Exception) {
                            throw (Exception) failed;
                        }
                        if (failed instanceof Error) {
                            throw (Error) failed;
                        }
                        throw new RuntimeException(failed);
                    }
                    panAnnotationGeneOutputManager.outputCurrentPanAnnotation(refGeneElement);
                }
                long tComputeEnd = System.nanoTime();
                KggAppRuntime.GlobalLogger.info(
                        "PanAnnotation batch ref [{}, {}) transcriptSpan={} genes={} individuals={} loadSV={}ms geneImpact={}ms",
                        loadedRNALineRange.start(), loadedRNALineRange.end(), batchTranscriptSpan, genesInBatch, numOfIndividuals,
                        (tLoadEnd - tLoadStart) / 1_000_000L, (tComputeEnd - tComputeStart) / 1_000_000L);

                geneManagerForGeneCenteredMerge.cycle();
            }
        } finally {
            geneImpactComputePool.shutdown();
            if (!geneImpactComputePool.awaitTermination(365, TimeUnit.DAYS)) {
                geneImpactComputePool.shutdownNow();
            }
        }

        bar.close();
        panAnnotationGeneOutputManager.finish();
        completeTaskResult.setOutputPath(this.outputEccPath);
        KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResult);
        context.put("UpdatedBaseGeneSet", true);
        context.put("AnnotationBaseGeneSet", this.outputEccPath);
    }

    String digest() {
        return ".";
    }
}