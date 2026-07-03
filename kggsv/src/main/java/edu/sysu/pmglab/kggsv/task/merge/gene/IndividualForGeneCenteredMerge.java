package edu.sysu.pmglab.kggsv.task.merge.gene;

import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.easytools.calculator.TranscriptCalculator;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.intervaltree.inttree.IntNode;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kggsv.task.merge.gene.calculation.GeneCenteredCalculationContext;
import edu.sysu.pmglab.kggsv.task.merge.gene.collection.LoadedGeneBatchForGeneCenteredMerge;
import edu.sysu.pmglab.kggsv.task.merge.gene.collection.RefGeneElement;
import edu.sysu.pmglab.kggsv.task.merge.gene.collection.SourceRNARecordWithSVRange;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRNARecord;
import edu.sysu.pmglab.sdfa.genome.SVCoordinate;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;

import java.io.IOException;
import java.util.Arrays;
import java.util.HashSet;
import java.util.Map;

public class IndividualForGeneCenteredMerge {
    int index;
    SDFReader reader;
    long startPoint = 0;
    static Map<Chromosome, IntIntervalTree<Void>> excludedRegions;
    static HashSet<SVType> loadedSVTypes = new HashSet<>();
    DList<StandardDecompositionSV> sdsvCache = DList.init();
    // 缓存annotation信息
    private final IntDList cachedAnnotationStarts = IntDList.init();
    private final IntDList cachedAnnotationEnds = IntDList.init();

    // 预加载策略: 先预加载N个SV, 然后一直弹出, 当最后剩余N/2个SV时再启动加载策略补充cache到N
    // 降低每个 individual 的 SV 预加载缓存上限，避免 numOfIndividuals 很大时常驻内存爆炸/OOM。
    // 如果 IO 变慢，你可以再在 20~50 之间调参。
    private static final int PRELOAD_BATCH_SIZE = 30;
    private static final int MIN_CACHE_CAPACITY = PRELOAD_BATCH_SIZE / 2;

    /** 距 {@link SourceRNARecordWithSVRange#MAX_PACKABLE_SV_CACHE_INDEX} 过近时告警（每轮 loadSV 至多一次） */
    private static final int SV_CACHE_NEAR_LIMIT_LEEWAY = 1000;

    private static LoadedGeneBatchForGeneCenteredMerge currLoadedGenes;

    private boolean warnedSvCacheNearLimitThisLoad;

    public static void initCurrLoadedGenes(LoadedGeneBatchForGeneCenteredMerge loadedGeneBatchForGeneCenteredMerge, int threads) {
        currLoadedGenes = loadedGeneBatchForGeneCenteredMerge;
        GeneCenteredCalculationContext.initializeWithThreads(threads);
    }

    public IndividualForGeneCenteredMerge(int index, LiveFile file) {
        this.index = index;
        try {
            reader = new SDFReader(file, SDFReaderMode.ANNOTATION_GT);
            reader.close();
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }

    /**
     * 优化版：批量预加载 + 边加载边构建索引
     */
    public void loadSVForGeneBatch() {
        try {
            warnedSvCacheNearLimitThisLoad = false;
            int minRefLine = currLoadedGenes.getMinRefLine();
            int maxRefLine = currLoadedGenes.getMaxRefLine();
            boolean beyondLoadedRange = processExistingCacheAndCheckCurrRange(minRefLine, maxRefLine);
            preloadSVBatch(minRefLine, maxRefLine, beyondLoadedRange);
        } catch (IOException e) {
            throw new UnsupportedOperationException(
                    "Encounter IO Exception in loading SVs from " + reader.getFile()
            );
        }
    }

    /**
     * 处理已缓存的SV
     *
     * @return 已处理的SV数量, 当数量小于0时即当前SV列表中已经存在远超当前加载RNA的索引
     */
    private boolean processExistingCacheAndCheckCurrRange(int minRefLine, int maxRefLine) {
        while (!cachedAnnotationEnds.isEmpty()) {
            int annotEnd = cachedAnnotationEnds.get(0);
            if (annotEnd < minRefLine) {
                sdsvCache.popFirst();
                cachedAnnotationStarts.popFirst();
                cachedAnnotationEnds.popFirst();
            } else {
                break;
            }
        }
        int count = 0, size = sdsvCache.size();
        for (int svIdx = 0; svIdx < size; svIdx++) {
            int svAnnotationStart = cachedAnnotationStarts.get(svIdx);
            int svAnnotationEnd = cachedAnnotationEnds.get(svIdx);

            // 跳过超出范围的SV
            if (svAnnotationStart >= maxRefLine) {
                count = count == 0 ? -1 : (count * -1);
                break;
            }

            if (svAnnotationEnd >= minRefLine) {
                int startRecordRNA = Math.max(svAnnotationStart, minRefLine);
                int endRecordRNA = Math.min(svAnnotationEnd, maxRefLine - 1);
                for (int i = startRecordRNA; i <= endRecordRNA; i++) {
                    int relativeRNAIndex = i - minRefLine;
                    recordSvHitForRelativeRnaLine(relativeRNAIndex, minRefLine, maxRefLine, svIdx);
                }
                count++;
            }
        }
        return count < 0;
    }

    /**
     * 预加载一批SV（批量IO）
     *
     * @return 是否还有更多SV可加载
     */
    private void preloadSVBatch(int minRefLine, int maxRefLine, boolean beyondLoadedRange) throws IOException {
        /* 当满足下列条件之一时不进行SV的阅读：
        / 1. 读完了所有SV;
        / 2. 当前批次SV已经超过了阅读区 且 缓存队列已经达到了MIN_CACHE_CAPACITY
        */
        if (startPoint >= reader.numOfRecords() ||
                (beyondLoadedRange && sdsvCache.size() >= MIN_CACHE_CAPACITY)) {
            return;
        }

        reader.open();
        reader.limit(startPoint, reader.numOfRecords());

        StandardDecompositionSV sdsv;
        boolean reachedBatchSize = false;
        boolean hasTypeFilter = !loadedSVTypes.isEmpty();

        while ((sdsv = reader.read()) != null) {
            // 统一的类型过滤
            if ((hasTypeFilter && !loadedSVTypes.contains(sdsv.getType())) || !filterInputSV(sdsv)) {
                continue;
            }

            IntDList annot = sdsv.getAnnotationIndexes();
            if (annot == null || annot.isEmpty()) {
                continue;
            }

            int svAnnotationStart = annot.get(0);
            int svAnnotationEnd = annot.get(1);

            int currentSVIdx = sdsvCache.size();
            if (currentSVIdx > SourceRNARecordWithSVRange.MAX_PACKABLE_SV_CACHE_INDEX) {
                throw new IllegalStateException(
                        "Individual " + index + " SV cache already at " + currentSVIdx
                                + " entries; next index would exceed packable max "
                                + SourceRNARecordWithSVRange.MAX_PACKABLE_SV_CACHE_INDEX
                                + " (15-bit SV range encoding). File=" + reader.getFile());
            }
            if (currentSVIdx >= SourceRNARecordWithSVRange.MAX_PACKABLE_SV_CACHE_INDEX - SV_CACHE_NEAR_LIMIT_LEEWAY
                    && !warnedSvCacheNearLimitThisLoad) {
                warnedSvCacheNearLimitThisLoad = true;
                KggAppRuntime.GlobalLogger.warn(
                        "Individual {} SV cache size {} is within {} of packable max {} (file {}). "
                                + "Further SVs may fail or require smaller cache / wider encoding.",
                        index, currentSVIdx, SV_CACHE_NEAR_LIMIT_LEEWAY,
                        SourceRNARecordWithSVRange.MAX_PACKABLE_SV_CACHE_INDEX, reader.getFile());
            }

            sdsvCache.add(sdsv);
            cachedAnnotationStarts.add(svAnnotationStart);
            cachedAnnotationEnds.add(svAnnotationEnd);

            // 检查是否达到批次大小
            if (!reachedBatchSize && currentSVIdx + 1 >= PRELOAD_BATCH_SIZE) {
                reachedBatchSize = true;
            }

            // 如果已达到批次大小且SV完全超出范围，停止
            if (reachedBatchSize && svAnnotationStart >= maxRefLine) {
                startPoint = reader.tell();
                break;
            }

            // 如果SV与当前批次有交集，构建索引
            if (!beyondLoadedRange && svAnnotationEnd >= minRefLine && svAnnotationStart < maxRefLine) {
                int startRecordRNA = Math.max(svAnnotationStart, minRefLine);
                int endRecordRNA = Math.min(svAnnotationEnd, maxRefLine - 1);

                for (int i = startRecordRNA; i <= endRecordRNA; i++) {
                    int relativeRNAIndex = i - minRefLine;
                    recordSvHitForRelativeRnaLine(relativeRNAIndex, minRefLine, maxRefLine, currentSVIdx);
                }
            }
        }

        startPoint = reader.tell();
        reader.close();
    }

    /**
     * 计算单个基因的影响
     */
    public void computeGeneImpact(int geneIdx, float[] svImpact, float[] rnaImpact,
                                  float[] geneImpact, int[] range, int[] overlappedLengthList,
                                  DList<IntNode<TranscriptCalculator.TranscriptRegion>> overlaps) {
        GeneCenteredCalculationContext geneCenteredCalculationContext = GeneCenteredCalculationContext.getInstance();
        int vectorDimension = geneCenteredCalculationContext.vectorDimension;
        RefGeneElement geneElement = currLoadedGenes.getGeneElement(geneIdx);
        DList<SourceRNARecordWithSVRange> rnaArray = geneElement.getRelatedRNAList();
        int numOfRNA = geneElement.getRNACount();
        // 当前RNA的总影响
        Arrays.fill(geneImpact, 0f);
        // 遍历每个RNA
        for (int rnaLocalIdx = 0; rnaLocalIdx < numOfRNA; rnaLocalIdx++) {
            // 获取该RNA在该样本中的SV索引范围
            int[] svRange = geneElement.getSVRangeTo(rnaLocalIdx, index, range);
            if (svRange != null) {
                int svEndIdx = svRange[1];
                int svStartIdx = svRange[0];
                SourceRNARecord rna = rnaArray.get(rnaLocalIdx);
                // 清零当前RNA的累积影响
                Arrays.fill(rnaImpact, 0f);
                // 遍历该RNA相关的所有SV，累加影响
                for (int svIdx = svStartIdx; svIdx <= svEndIdx; svIdx++) {
                    StandardDecompositionSV sdsv = sdsvCache.get(svIdx);
                    // 计算该SV对该RNA的影响
                    overlaps.clear();
                    Arrays.fill(svImpact, 0f);
                    rna.getCalc().locateProportionWithAllCache(sdsv, svImpact, overlappedLengthList, overlaps);
                    // 累加到当前RNA的总影响
                    for (int i = 0; i < vectorDimension; i++) {
                        float v = svImpact[i];
                        if (v != 0f) {
                            rnaImpact[i] += v;
                            rnaImpact[i] = Math.min(1f, rnaImpact[i]);
                        }
                    }
                }
                // 将当前RNA的影响聚合到基因级别（流式）
                for (int i = 0; i < vectorDimension; i++) {
                    float v1 = geneImpact[i];
                    if (v1 != 1f) {
                        float v2 = rnaImpact[i];
                        if (v2 != 0f) {
                            geneImpact[i] = Math.max(v2, v1);
                        }
                    }
                }
                // 算完之后清除该样本在该RNA上的相关SV索引
                geneElement.clearSVIndexByRNAIndex(rnaLocalIdx, index);
            }
        }

    }

    public int getIndex() {
        return index;
    }

    public static void setExcludedRegions(Map<Chromosome, IntIntervalTree<Void>> excludedRegions) {
        if (excludedRegions == null || excludedRegions.isEmpty()) return;
        IndividualForGeneCenteredMerge.excludedRegions = excludedRegions;
    }

    boolean filterInputSV(StandardDecompositionSV sv) {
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

    /**
     * 将当前样本 SV 命中写入对应基因/转录本；RNA→基因或局部下标映射缺失时打日志并跳过，避免 NPE。
     */
    private void recordSvHitForRelativeRnaLine(int relativeRNAIndex, int minRefLine, int maxRefLine, int svIdx) {
        RefGeneElement gene = currLoadedGenes.getGeneByRNA(relativeRNAIndex);
        if (gene == null) {
            KggAppRuntime.GlobalLogger.warn(
                    "No gene mapping for relative RNA index {} (batch ref lines [{}, {})), individual {}",
                    relativeRNAIndex, minRefLine, maxRefLine, index);
            return;
        }
        int rnaIndex = currLoadedGenes.getLocalRNAIndex(relativeRNAIndex);
        if (rnaIndex < 0) {
            KggAppRuntime.GlobalLogger.warn(
                    "relative RNA index {} not found in gene {} (individual {})",
                    relativeRNAIndex, gene.getGeneName(), index);
            return;
        }
        gene.record(rnaIndex, index, svIdx);
    }
}