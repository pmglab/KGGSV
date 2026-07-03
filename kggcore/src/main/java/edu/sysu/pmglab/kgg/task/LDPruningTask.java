package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.container.LDPairs;
import edu.sysu.pmglab.container.LDPruner;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.indexer.ECCIndexer;
import edu.sysu.pmglab.ecc.indexer.bucket.RefinedBuckets;
import edu.sysu.pmglab.ecc.meta.ECCMetas;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.GECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.ThreadQueue;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.function.configurator.BiConfigurator;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.gecc.VariantReader;
import edu.sysu.pmglab.gecc.VariantWriter;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.linkagedisequilibrium.LDProperty;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.Utility;
import edu.sysu.pmglab.kgg.option.LDPruneOptions;
import edu.sysu.pmglab.objectpool.SlottedObjectPool;
import edu.sysu.pmglab.progressbar.MultiProgressBar;
import edu.sysu.pmglab.progressbar.TextProgressRenderers;
import gnu.trove.map.TIntObjectMap;
import gnu.trove.map.hash.THashMap;
import gnu.trove.map.hash.TIntObjectHashMap;
import gnu.trove.set.hash.TIntHashSet;

import java.io.File;
import java.io.IOException;
import java.util.*;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;

public class LDPruningTask implements ITask {

    private static final Comparator<LDPairs> LD_PAIRS_COMPARATOR = (t0, t1) -> {
        int size = t0.scores.length;
        for (int i = 0; i < size; i++) {
            double s0 = t0.scores[i];
            double s1 = t1.scores[i];
            boolean isNaN0 = Double.isNaN(s0);
            boolean isNaN1 = Double.isNaN(s1);
            if (isNaN0 != isNaN1) return isNaN0 ? -1 : 1;
            if (isNaN0) continue;
            int comp = Double.compare(s0, s1);
            if (comp != 0) return comp;
        }
        return 0;
    };
    private static final Comparator<Variant> VAR_FILE_ID_COMPARATOR = (o1, o2) -> {
        Object id1 = o1.getProperty("SOURCE@FILE_ID");
        Object id2 = o2.getProperty("SOURCE@FILE_ID");
        int cmp = String.valueOf(id1).compareTo(String.valueOf(id2));
        if (cmp == 0) {
            return Long.compare(o1.getProperty("SOURCE@FILE_POINTER"), o2.getProperty("SOURCE@FILE_POINTER"));
        }
        return cmp;
    };
    private final LDPruneOptions ldPruneOptions;
    private final String[] pFieldLabels;
    private final int[] leadPFieldIndexes;
    /**
     * When true, retain variants with p &lt;= threshold (significant IV LD clumping).
     * When false, retain variants with p &gt; threshold (init background IV set; old LDClumpingTask isLess=false).
     */
    private final boolean retainSignificantOnly;
    /**
     * When true, rank LD-linked variants by -log10(p) at rankScores[1] (MR IV LD clumping).
     * When false, use {@link LDPruneOptions#pruneScoreField} for LD pruning only.
     */
    private final boolean ldClumping;
    /**
     * When true, add GeneFeature@MarkGeneFeature to secondary LD ranking (old LDClumpingTask prioritizeGeneFeature).
     */
    private final boolean prioritizeGeneFeature;
    private final int threadNum;
    private File outputFile;

    public LDPruningTask(LDPruneOptions ldPruneOptions, String[] pFieldLabels, int[] leadPFieldIndexes,
                         File outputDir, boolean makeDir, int threadNum) {
        this(ldPruneOptions, pFieldLabels, leadPFieldIndexes, outputDir, makeDir, threadNum, true, false, false);
    }

    public LDPruningTask(LDPruneOptions ldPruneOptions, String[] pFieldLabels, int[] leadPFieldIndexes,
                         File outputDir, boolean makeDir, int threadNum, boolean retainSignificantOnly) {
        this(ldPruneOptions, pFieldLabels, leadPFieldIndexes, outputDir, makeDir, threadNum, retainSignificantOnly, false, false);
    }

    public LDPruningTask(LDPruneOptions ldPruneOptions, String[] pFieldLabels, int[] leadPFieldIndexes,
                         File outputDir, boolean makeDir, int threadNum, boolean retainSignificantOnly, boolean ldClumping) {
        this(ldPruneOptions, pFieldLabels, leadPFieldIndexes, outputDir, makeDir, threadNum, retainSignificantOnly, ldClumping, false);
    }

    public LDPruningTask(LDPruneOptions ldPruneOptions, String[] pFieldLabels, int[] leadPFieldIndexes,
                         File outputDir, boolean makeDir, int threadNum, boolean retainSignificantOnly,
                         boolean ldClumping, boolean prioritizeGeneFeature) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName());
        this.ldPruneOptions = ldPruneOptions;
        this.threadNum = threadNum;
        this.pFieldLabels = pFieldLabels;
        this.leadPFieldIndexes = leadPFieldIndexes;
        this.retainSignificantOnly = retainSignificantOnly;
        this.ldClumping = ldClumping;
        this.prioritizeGeneFeature = prioritizeGeneFeature;
    }

    /** Use {@code outputFile} as the exact output path (no default annotation filename). */
    public LDPruningTask(LDPruneOptions ldPruneOptions, String[] pFieldLabels, int[] leadPFieldIndexes,
                         File outputFile, int threadNum, boolean retainSignificantOnly, boolean ldClumping,
                         boolean prioritizeGeneFeature) {
        this.outputFile = outputFile;
        this.ldPruneOptions = ldPruneOptions;
        this.threadNum = threadNum;
        this.pFieldLabels = pFieldLabels;
        this.leadPFieldIndexes = leadPFieldIndexes;
        this.retainSignificantOnly = retainSignificantOnly;
        this.ldClumping = ldClumping;
        this.prioritizeGeneFeature = prioritizeGeneFeature;
    }

    @Override
    public void execute(Status lastReturn, Context context) throws Exception, Error {
        File inputFile = context.cast("AnnotationBaseVariantFile");
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), digest());
        Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);

        if (!this.outputFile.exists() || outputPathOpt.isEmpty()) {
            ECCTable inputTable = new ECCTable(inputFile);
            long initialVarNum = inputTable.numOfRecords();
            KggAppRuntime.GlobalLogger.info("Pruning variants ...");
            int subjectNumInRefVCF = context.cast("allSubjectsSize");
            processPruning(inputTable, subjectNumInRefVCF);
            completeTaskResult.setOutputPath(this.outputFile.getCanonicalPath());
            globalTaskTracker().recordTaskCompletion(completeTaskResult);

            ECCTable resultTable = new ECCTable(outputFile);
            String ldMode = ldClumping ? "LD clumping" : "LD pruning";
            if (retainSignificantOnly) {
                KggAppRuntime.GlobalLogger.info("{} out of {} variants are retained after {} with r^2 cutoff {} and p-value cutoff {} (p <= cutoff). ",
                        resultTable.numOfRecords(), initialVarNum, ldMode, ldPruneOptions.pruneR2, ldPruneOptions.pruneP);
            } else {
                KggAppRuntime.GlobalLogger.info("{} out of {} variants are retained after {} with r^2 cutoff {} and p-value cutoff {} (p > cutoff, background IV). ",
                        resultTable.numOfRecords(), initialVarNum, ldMode, ldPruneOptions.pruneR2, ldPruneOptions.pruneP);
            }
        }
        context.put("AnnotationBaseVariantFile", this.outputFile);
    }

    private void processPruning(ECCTable inputTable, int subjectNum) throws IOException {
        ECCIndexer<Chromosome, Integer> chromosomeTree = inputTable.attach(VariantPlugin.class).getIndexer();
        ECCMetas meta = inputTable.getMetas();

        SlottedObjectPool<LDProperty> ldPropertyObjectPool = new SlottedObjectPool<>(threadNum, 500, () -> new LDProperty(subjectNum));
        MultiProgressBar progressBar = new MultiProgressBar.Builder()
                .setRenderers(new TextProgressRenderers().add("ReadIn", "variants").add("Retained", "variants"))
                .start();

        int chromNum = chromosomeTree.getTags().size();
        DList<ECCTable> processedTables = DList.init();
        DList<File> tempFiles = DList.init();

        try {
            for (Chromosome chromosome : chromosomeTree.getTags()) {
                RefinedBuckets<Integer> buckets = chromosomeTree.getTag(chromosome);
                VariantReader chromReader = new VariantReader(inputTable).limit(buckets.getRecordIndexRange());
                File currentChromFile = (chromNum > 1) ? new File(outputFile + "." + chromosome.getName()) : outputFile;

                DList<VariantReader> parallelReaders = chromReader.part(threadNum);
                int actualPartNum = parallelReaders.size();

                VariantWriter parallelWriter = new VariantWriter(new GECCOutputOption(currentChromFile)
                        .addIndividuals(GlobalPedIndividuals.getIndividuals().getUIDs())
                        .addFields(inputTable.getFields())
                        .addMetas(meta), actualPartNum);

                BlockRange[] blockRanges = new BlockRange[actualPartNum];
                ThreadQueue threadPool = new ThreadQueue(actualPartNum);

                for (int i = 0; i < actualPartNum; i++) {
                    final int index = i;
                    blockRanges[i] = new BlockRange();
                    threadPool.addTask((status, ctx) -> {
                        pruningInBlocks(parallelReaders.get(index), progressBar, parallelWriter, index,
                                blockRanges[index], ldPropertyObjectPool);
                    });
                }
                threadPool.close();

                for (VariantReader r : parallelReaders) r.close();
                parallelReaders.clear();
                parallelWriter.close();

                DList<BlockRange> validRanges = DList.init();
                for (BlockRange range : blockRanges) {
                    if (range.isValid()) validRanges.add(range);
                }

                if (!validRanges.isEmpty()) {
                    pruningBetweenBlocks(currentChromFile, validRanges, ldPropertyObjectPool);
                }

                processedTables.add(new ECCTable(currentChromFile));
                tempFiles.add(currentChromFile);
                ldPropertyObjectPool.clear();
            }
        } finally {
            progressBar.close();
            ldPropertyObjectPool.clear();
        }

        if (chromNum > 1) {
            mergeChromosomeFiles(processedTables, tempFiles);
        }
    }

    /**
     * 合并多个染色体的临时文件到一个最终输出文件
     */
    private void mergeChromosomeFiles(DList<ECCTable> inputs, DList<File> tempFiles) throws IOException {
        Processor.addInputs(inputs.map(GECCInputOption::new))
                .setOutput(new GECCOutputOption(outputFile))
                .configureWithFirstInput((BiConfigurator<GECCInputOption, GECCOutputOption>) (input, output) -> {
                    output.addFields(input.getFields());
                    output.addMetas(input.getMetas());
                    output.addIndividuals(input.getIndividuals());
                })
                .submit(threadNum);

        // 删除临时文件
        for (File file : tempFiles) {
            file.delete();
        }
    }


    private void pruningInBlocks(VariantReader reader, MultiProgressBar progressBar, VariantWriter writer,
                                 int writerIndex, BlockRange rangeResult, SlottedObjectPool<LDProperty> pool) throws IOException {

        final double pThreshold = ldPruneOptions.pruneP;
        final float r2Cutoff = ldPruneOptions.pruneR2;
        final int windowSizeBP = ldPruneOptions.pruneWindow * 1000;
        final String[] pFieldsPrioritization = resolvePFieldsPrioritization();
        final String[] fieldsPrioritization = resolveFieldsPrioritization();

        // 配置保持：大 Batch 配合大 Map 阈值
        final int checkBatchSize = 1000;
        final int MAP_SIZE_LIMIT = 500000;

        final Map<String, VariantReader> gtyReaders = new THashMap<>();
        final TIntObjectMap<TIntHashSet> simplifiedLDUpper = new TIntObjectHashMap<>();
        final TIntObjectMap<TIntHashSet> simplifiedLDLower = new TIntObjectHashMap<>();

        DList<Variant> unpruned = DList.init();
        DList<Variant> prePruned = DList.init();

        try {
            int firstPosInBatch = 0;
            Variant variant;

            while ((variant = reader.read()) != null) {
                // 修正：只增加 ReadIn 计数，不增加 Retained 计数（由 writeVariants 负责）
                progressBar.step(1, 0);

                if (variant.numOfAlleles() <= 1) continue;
                if (!filterByPValue(variant, pThreshold)) continue;

                if (unpruned.isEmpty() && prePruned.isEmpty()) {
                    firstPosInBatch = variant.getPosition();
                }

                int distance = variant.getPosition() - firstPosInBatch;

                if (distance <= windowSizeBP) {
                    // --- 窗口内积累阶段 ---
                    unpruned.add(variant);

                    if (unpruned.size() >= checkBatchSize) {
                        // 1. 只处理新进来的这一批 (unpruned -> prePruned)
                        // 这里 flushAndClean 内部会做一次 ldPruning(unpruned)，这很快
                        flushAndClean(unpruned, prePruned, gtyReaders, pFieldsPrioritization, fieldsPrioritization, r2Cutoff, simplifiedLDUpper, simplifiedLDLower, pool);

                        // 【关键修正】：删除了这里对 prePruned 的全量修剪代码！
                        // 除非 prePruned 极大（防止 OOM），否则不要动它。

                        // OOM 防御：只有当 Map 真的太大时才清空
                        if (simplifiedLDUpper.size() > MAP_SIZE_LIMIT) {
                            simplifiedLDUpper.clear();
                            simplifiedLDLower.clear();
                        }

                        if (!prePruned.isEmpty()) firstPosInBatch = prePruned.get(0).getPosition();
                    }
                } else {
                    // --- 窗口滑动阶段 ---
                    unpruned.add(variant);

                    // 1. 先把新来的归并进去
                    flushAndClean(unpruned, prePruned, gtyReaders, pFieldsPrioritization, fieldsPrioritization, r2Cutoff, simplifiedLDUpper, simplifiedLDLower, pool);

                    // 2. 【必须步骤】现在需要写出数据了，必须对 prePruned 做全量修剪
                    // 确保即将写出的变异与当前窗口内的所有变异都比较过
                    DList<Variant> refined = LDPruner.ldPruning(prePruned, gtyReaders, pFieldsPrioritization, fieldsPrioritization, r2Cutoff,
                            VAR_FILE_ID_COMPARATOR, LD_PAIRS_COMPARATOR, simplifiedLDUpper, simplifiedLDLower, pool);

                    // 清理被丢弃的 Map
                    cleanDiscardedMaps(prePruned, refined, simplifiedLDUpper, simplifiedLDLower, pool);

                    prePruned.clear();
                    prePruned.addAll(refined);

                    // 3. 输出滑出窗口的安全变异
                    int safeIndex = 0;
                    while (safeIndex < prePruned.size() && (variant.getPosition() - prePruned.get(safeIndex).getPosition() > windowSizeBP)) {
                        safeIndex++;
                    }

                    if (safeIndex > 0) {
                        writeVariants(writer, writerIndex, prePruned, 0, safeIndex, rangeResult, progressBar, pool, simplifiedLDUpper, simplifiedLDLower);

                        if (safeIndex < prePruned.size()) {
                            DList<Variant> remaining = DList.init();
                            remaining.addAll(prePruned.subList(safeIndex, prePruned.size()));
                            prePruned.clear();
                            prePruned.addAll(remaining);
                        } else {
                            prePruned.clear();
                        }
                    }
                }
                if (!prePruned.isEmpty()) firstPosInBatch = prePruned.get(0).getPosition();
            }

            // --- 尾部处理 ---
            if (!unpruned.isEmpty()) {
                flushAndClean(unpruned, prePruned, gtyReaders, pFieldsPrioritization, fieldsPrioritization, r2Cutoff, simplifiedLDUpper, simplifiedLDLower, pool);
            }
            if (!prePruned.isEmpty()) {
                DList<Variant> finalPruned = LDPruner.ldPruning(prePruned, gtyReaders, pFieldsPrioritization, fieldsPrioritization, r2Cutoff,
                        VAR_FILE_ID_COMPARATOR, LD_PAIRS_COMPARATOR, simplifiedLDUpper, simplifiedLDLower, pool);
                writeVariants(writer, writerIndex, finalPruned, 0, finalPruned.size(), rangeResult, progressBar, pool, simplifiedLDUpper, simplifiedLDLower);
            }

        } finally {
            reader.close();
            for (VariantReader r : gtyReaders.values()) r.close();
        }
    }

    private void flushAndClean(DList<Variant> unpruned, DList<Variant> prePruned,
                               Map<String, VariantReader> readers, String[] pFields, String[] fields, float r2,
                               TIntObjectMap<TIntHashSet> uMap, TIntObjectMap<TIntHashSet> lMap, SlottedObjectPool<LDProperty> pool) throws IOException {
        DList<Variant> retained = LDPruner.ldPruning(unpruned, readers, pFields, fields, r2, VAR_FILE_ID_COMPARATOR, LD_PAIRS_COMPARATOR, uMap, lMap, pool);

        Set<Variant> retainedSet = new HashSet<>();
        for (Variant v : retained) retainedSet.add(v);

        for (Variant v : unpruned) {
            if (!retainedSet.contains(v)) {
                uMap.remove(v.getPosition());
                lMap.remove(v.getPosition());
                LDProperty prop = v.getProperty(LDProperty.class.getName());
                if (prop != null) pool.free(prop);
                v.setGenotypes(null);
            }
        }

        unpruned.clear();
        prePruned.addAll(retained);
    }

    private void cleanDiscardedMaps(DList<Variant> before, DList<Variant> after,
                                    TIntObjectMap<TIntHashSet> uMap, TIntObjectMap<TIntHashSet> lMap, SlottedObjectPool<LDProperty> pool) {
        if (before.size() == after.size()) return;

        int afterIdx = 0;
        for (int i = 0; i < before.size(); i++) {
            Variant v = before.get(i);
            if (afterIdx < after.size() && v == after.get(afterIdx)) {
                afterIdx++;
            } else {
                uMap.remove(v.getPosition());
                lMap.remove(v.getPosition());
                LDProperty prop = v.getProperty(LDProperty.class.getName());
                if (prop != null) pool.free(prop);
                v.setGenotypes(null);
            }
        }
    }

    private boolean filterByPValue(Variant variant, double threshold) {
        if (pFieldLabels == null) return true;
        for (int leadPFieldIndex : leadPFieldIndexes) {
            double p = variant.getProperty(pFieldLabels[leadPFieldIndex]);
            if (Double.isNaN(p)) {
                continue;
            }
            if (retainSignificantOnly) {
                if (p <= threshold) {
                    return true;
                }
            } else if (p > threshold) {
                return true;
            }
        }
        return false;
    }

    private void writeVariants(VariantWriter writer, int writerIdx, DList<Variant> source, int start, int end,
                               BlockRange range, MultiProgressBar bar, SlottedObjectPool<LDProperty> pool,
                               TIntObjectMap<TIntHashSet> uMap, TIntObjectMap<TIntHashSet> lMap) throws IOException {
        if (start >= end) return;
        if (range.minPos < 0) range.minPos = source.get(start).getPosition();
        range.maxPos = source.get(end - 1).getPosition();

        for (int i = start; i < end; i++) {
            Variant v = source.get(i);
            if (uMap != null) uMap.remove(v.getPosition());
            if (lMap != null) lMap.remove(v.getPosition());
            LDProperty prop = v.getProperty(LDProperty.class.getName());
            if (prop != null) pool.free(prop);
            v.setGenotypes(null);
            writer.write(writerIdx, v);
            bar.step(0, 1);
        }
    }

    private void pruningBetweenBlocks(File chromFile, DList<BlockRange> ranges, SlottedObjectPool<LDProperty> pool) throws IOException {
        final double pThreshold = ldPruneOptions.pruneP;
        final float r2Cutoff = ldPruneOptions.pruneR2;
        final int windowSizeBP = ldPruneOptions.pruneWindow * 1000;
        final String[] pFieldsPrioritization = resolvePFieldsPrioritization();
        final String[] fieldsPrioritization = resolveFieldsPrioritization();

        ECCTable table = new ECCTable(chromFile);
        VariantReader reader = new VariantReader(table);
        VariantWriter writer = new VariantWriter(new GECCOutputOption(chromFile)
                .addFields(table.getFields())
                .addMetas(table.getMetas()), ranges.size());

        int[][] boundaries = new int[ranges.size()][2];
        for (int i = 0; i < ranges.size(); i++) {
            BlockRange r = ranges.get(i);
            int s = r.minPos + windowSizeBP;
            int e = r.maxPos - windowSizeBP;
            boundaries[i][0] = s;
            boundaries[i][1] = Math.max(e, s);
        }
        Arrays.sort(boundaries, Comparator.comparingInt(a -> a[0]));

        DList<Variant> buffer = DList.init();
        DList<Variant> contextBuffer = DList.init();

        ThreadQueue subTaskQueue = new ThreadQueue(writer.numOfParts());
        int currentIntervalIdx = 0;
        int writerPartIdx = 0;

        try {
            Variant variant;
            while ((variant = reader.read()) != null) {
                if (variant.numOfAlleles() <= 1) continue;
                if (!filterByPValue(variant, pThreshold)) continue;

                int pos = variant.getPosition();
                int intervalEnd = boundaries[currentIntervalIdx][1];

                if (pos < intervalEnd || currentIntervalIdx == boundaries.length - 1) {
                    writer.write(writerPartIdx, variant);

                    if (currentIntervalIdx < boundaries.length - 1) {
                        int nextSeamStart = boundaries[currentIntervalIdx][1];
                        if (nextSeamStart - pos <= windowSizeBP) {
                            contextBuffer.add(variant);
                        } else {
                            if (!contextBuffer.isEmpty()) contextBuffer.clear();
                        }
                    }
                } else if (pos <= boundaries[currentIntervalIdx + 1][0]) {
                    buffer.add(variant);
                } else {
                    final int targetPartIdx = writerPartIdx;
                    DList<Variant> taskVariants = DList.init();
                    taskVariants.addAll(contextBuffer);
                    taskVariants.addAll(buffer);

                    subTaskQueue.addTask(new BoundaryPruneTask(taskVariants, contextBuffer.size(), pFieldsPrioritization, fieldsPrioritization, r2Cutoff, writer, targetPartIdx, pool));

                    buffer.clear();
                    contextBuffer.clear();

                    currentIntervalIdx++;
                    writerPartIdx++;

                    writer.write(writerPartIdx, variant);

                    // 修正：检查当前变异是否需要加入下一个 Context
                    if (currentIntervalIdx < boundaries.length - 1) {
                        int nextSeamStart = boundaries[currentIntervalIdx][1];
                        if (nextSeamStart - variant.getPosition() <= windowSizeBP) {
                            contextBuffer.add(variant);
                        }
                    }
                }
            }

            for (Variant v : buffer) {
                LDProperty prop = v.getProperty(LDProperty.class.getName());
                if (prop != null) pool.free(prop);
                v.setGenotypes(null);
                writer.write(writerPartIdx, v);
            }

        } finally {
            subTaskQueue.close();
            reader.close();
            writer.close();
        }
    }

    private String[] resolvePFieldsPrioritization() {
        if (!ldClumping || pFieldLabels == null) {
            return null;
        }
        return pFieldLabels;
    }

    private String[] resolveFieldsPrioritization() {
        String[] fields = ldPruneOptions.pruneScoreField;
        if (!prioritizeGeneFeature) {
            return fields;
        }
        if (fields == null || fields.length == 0) {
            return new String[]{"GeneFeature@MarkGeneFeature"};
        }
        for (String field : fields) {
            if (field.endsWith("@MarkGeneFeature")) {
                return fields;
            }
        }
        String[] merged = Arrays.copyOf(fields, fields.length + 1);
        merged[fields.length] = "GeneFeature@MarkGeneFeature";
        return merged;
    }

    private String digest() {
        StringBuilder sb = new StringBuilder(512);
        sb.append(ldPruneOptions.pruneP).append('|')
                .append(retainSignificantOnly).append('|')
                .append(ldClumping).append('|')
                .append(prioritizeGeneFeature).append('|')
                .append(ldPruneOptions.pruneWindow).append('|')
                .append(ldPruneOptions.pruneR2).append('|')
                .append(ldPruneOptions.associationOptionSet == null ? "." : ldPruneOptions.associationOptionSet.hashCode()).append('|')
                .append(pFieldLabels == null ? "." : Arrays.toString(pFieldLabels)).append('|')
                .append(ldPruneOptions.pruneScoreField == null ? "." : Arrays.toString(ldPruneOptions.pruneScoreField));
        return ITrack.digest(sb.toString());
    }

    private static class BlockRange {
        int minPos = -1;
        int maxPos = -1;

        boolean isValid() {
            return minPos != -1;
        }
    }

    private static class BoundaryPruneTask implements ITask {
        private final DList<Variant> variants;
        private final int contextSize;
        private final String[] pFields;
        private final String[] fields;
        private final float r2;
        private final VariantWriter writer;
        private final int writerPartIndex;
        private final SlottedObjectPool<LDProperty> pool;

        BoundaryPruneTask(DList<Variant> variants, int contextSize, String[] pFields, String[] fields, float r2,
                          VariantWriter writer, int index, SlottedObjectPool<LDProperty> pool) {
            this.variants = variants;
            this.contextSize = contextSize;
            this.pFields = pFields;
            this.fields = fields;
            this.r2 = r2;
            this.writer = writer;
            this.writerPartIndex = index;
            this.pool = pool;
        }

        @Override
        public void execute(Status status, Context context) throws Exception {
            TIntObjectMap<TIntHashSet> uMap = new TIntObjectHashMap<>();
            TIntObjectMap<TIntHashSet> lMap = new TIntObjectHashMap<>();
            Map<String, VariantReader> readers = new THashMap<>();

            Set<Variant> contextSet = new HashSet<>();
            for (int i = 0; i < contextSize; i++) {
                contextSet.add(variants.get(i));
            }

            try {
                DList<Variant> pruned = LDPruner.ldPruning(variants, readers, pFields, fields, r2, VAR_FILE_ID_COMPARATOR, LD_PAIRS_COMPARATOR, uMap, lMap, pool);

                for (Variant v : pruned) {
                    if (!contextSet.contains(v)) {
                        LDProperty prop = v.getProperty(LDProperty.class.getName());
                        if (prop != null) pool.free(prop);
                        v.setGenotypes(null);
                        writer.write(writerPartIndex, v);
                    }
                }
            } finally {
                for (VariantReader r : readers.values()) r.close();
            }
        }
    }
}