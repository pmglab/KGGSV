package edu.sysu.pmglab.kggsv.task;

import edu.sysu.pmglab.bam.BamDepthExtractor;
import edu.sysu.pmglab.container.interval.FloatInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.IFieldSchema;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.target.PackedEntryTarget;
import edu.sysu.pmglab.ecc.toolkit.option.output.target.PackerTarget;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.ThreadQueue;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.container.Genotypes;
import edu.sysu.pmglab.gecc.genome.genotype.counter.ICounter;
import edu.sysu.pmglab.gecc.qualitycontrol.HardyWeinbergCalculator;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.option.PopupQCOptions;
import edu.sysu.pmglab.kggsv.Utility;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.packer.writer.PackerWriter;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.SDFHeader;
import edu.sysu.pmglab.sdfa.genome.SVType;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.*;
import java.util.concurrent.atomic.LongAdder;

/**
 * Case/Control Summary Quality Control & Regenotyping Task
 * Powered by Per-Sample Local Depth-Ratio Estimation (L-DRE) and Zero-Allocation Architecture.
 */
public class RegenotypeTask implements ITask {

    /**
     * 样本 ID 与 BAM 文件名（去扩展名）从头比对时，要求至少前若干字符完全一致。
     */
    private static final int REGENOTYPE_BAM_PREFIX_LEN = 6;
    private static final float EPS = 1e-6f;
    private static final float THETA_MIN_BG = 8.0f; // 局部背景必须达到的最低深度
    private static final float THETA_DISP = 3.5f;   // 局部背景允许的最大离散系数 (Variance/Mean)
    private static final float TAU_REF_NON_INS = 0.75f;

    // 新代码: 对应 1.5个标准差的置信度
    private static final float TAU_DEPTH_REF = 0.32f;
    //private static final float TAU_DEPTH_REF = 0.8f;

    private final GeneralIOOptions inputsOptions;
    String cryptoMethod;
    String cryptoKey;
    private File outputFile;


    public RegenotypeTask(File outputDir, GeneralIOOptions inputsOptions, boolean makeDir) throws IOException {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputFile = new File(FileUtils.getSubFile(outputDir.getPath(), OutputFileNameSet.getAnnotationFileName()));
        this.inputsOptions = inputsOptions;


        outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName() + ".pack");
        this.cryptoKey = inputsOptions.runtimeGroup.getCryptoKey(outputFile.getCanonicalPath(), 12);
        this.cryptoMethod = inputsOptions.runtimeGroup.getCryptoMethod();
    }

    private static SVType safeSvType(int typeIdx) {
        try {
            return SVType.getByIndex(typeIdx);
        } catch (RuntimeException e) {
            return SVType.UNKNOWN;
        }
    }

    private static String buildDepthMatrixKey(String chr, int start, int end, int typeIdx) {
        return chr + "|" + start + "|" + end + "|" + typeIdx;
    }

    private static float sanitize(float val) {
        return Float.isNaN(val) || val < 0 ? 0f : val;
    }

    private static float depthContinuityProbability(float targetDepth, float muBg, float varBg) {
        if (muBg <= EPS) return 0f;
        float v = Math.max(varBg, EPS);
        double p = Math.exp((-Math.pow(targetDepth - muBg, 2) / (2.0 * v)));
        return clamp01((float) p);
    }

    private static float breakpointIntegrityProxy(float altRate) {
        return clamp01(1.0f - altRate);
    }

    private static float lengthWeight(int svLength) {
        double l = Math.max(1.0, svLength);
        double logL = Math.log10(l);
        double logMid = 3.0;
        double k = 4.0;
        double w = 1.0 / (1.0 + Math.exp(-k * (logL - logMid)));
        return (float) Math.max(0.0, Math.min(1.0, w));
    }

    private static float clamp01(float x) {
        if (x < 0f) return 0f;
        return Math.min(x, 1f);
    }


    /**
     * 判断核心家系基因型是否<strong>必然</strong>违反孟德尔分离律（在给定观测与缺失不确定性下无任何合法亲本组合可解释子代）。
     * <p>
     * 返回值：{@code true} 表示可判定为违反；{@code false} 表示不违反或无法判断。
     * 仅当 {@link IGenotypes#size()} == 3 时参与判定，样本顺序约定为索引 0 子、1 母、2 父；其余样本数返回 {@code false}。
     * 等位基因限于 ref/alt（0 与 1）及缺失（-1）；含其他等位基因索引时返回 {@code false}（未知）。
     * 对缺失或半缺失基因型，在 {0,1} 上枚举所有与观测一致的潜在二倍体后再判定。
     * <p>
     * 显式充分条件（与另一半亲本是否缺失无关）：子代两侧等位基因均观测为 1 且母亲或父亲任一侧为确定 {@code 0/0} 时必违反；对称地，子为确定 {@code 0/0} 且任一侧亲为确定 {@code 1/1} 时必违反。
     */
    public static boolean violateMendelianLaw(IGenotypes genotypes) {
        if (genotypes == null || genotypes.size() != 3) {
            return false;
        }
        Genotype child = genotypes.get(0);
        Genotype mother = genotypes.get(1);
        Genotype father = genotypes.get(2);
        if (child.left() > 0 || child.right() > 0) {
            return (mother.left() == 0 && mother.right() == 0 && father.left() == 0 && father.right() == 0);
            //  return mother.left() != 1 && mother.right() != 1 && father.left() != 1 && father.right() != 1;
        } else {
            return false;
        }

//Only suitable for raw genotypes
//        if (child.left() <= 0 && child.right() <= 0) {
//            return false;
//        }
//        if (mother.left() != 0 || mother.right() != 0) {
//            return false;
//        }
//        if (father.left() != 0 || father.right() != 0) {
//            return false;
//        }
//        if (!biallelic01OrMissing(father) || !biallelic01OrMissing(mother) || !biallelic01OrMissing(child)) {
//            return false;
//        }
//        if (isDefiniteHomozygous(child, 1) && (isDefiniteHomozygous(mother, 0) || isDefiniteHomozygous(father, 0))) {
//            return true;
//        }
//        if (isDefiniteHomozygous(child, 0) && (isDefiniteHomozygous(mother, 1) || isDefiniteHomozygous(father, 1))) {
//            return true;
//        }
//        return !mendelianTrioPossiblyConsistent(father, mother, child);
    }

    /**
     * 两侧等位基因均非缺失且均为 {@code allele}（0 或 1），即确定纯合。
     */
    private static boolean isDefiniteHomozygous(Genotype g, int allele) {
        return g.left() == allele && g.right() == allele;
    }

    /**
     * 子代 unordered diploid (a,b) 是否可由父、母各提供一个等位基因构成。
     */
    private static boolean childDiploidFromGametes(int ca, int cb, int ga, int gb) {
        return (ga == ca && gb == cb) || (ga == cb && gb == ca);
    }

    private static boolean mendelianTrioPossiblyConsistent(Genotype father, Genotype mother, Genotype child) {
        int[][] fatherOpts = possibleDiploids01(father);
        int[][] motherOpts = possibleDiploids01(mother);
        int[][] childOpts = possibleDiploids01(child);
        for (int[] f : fatherOpts) {
            for (int[] m : motherOpts) {
                for (int[] c : childOpts) {
                    int fa = f[0], fb = f[1];
                    int ma = m[0], mb = m[1];
                    int ca = c[0], cb = c[1];
                    if (childDiploidFromGametes(ca, cb, fa, ma)) {
                        return true;
                    }
                    if (childDiploidFromGametes(ca, cb, fa, mb)) {
                        return true;
                    }
                    if (childDiploidFromGametes(ca, cb, fb, ma)) {
                        return true;
                    }
                    if (childDiploidFromGametes(ca, cb, fb, mb)) {
                        return true;
                    }
                }
            }
        }
        return false;
    }

    /**
     * 与观测一致的所有潜在二倍体 (a,b)，a&lt;=b，等位基因仅来自 {0,1}。
     * 完全缺失：三种基因型；半缺失：与已知等位基因相容的 (0/1, 0/1) 组合。
     */
    private static int[][] possibleDiploids01(Genotype g) {
        int l = g.left();
        int r = g.right();
        boolean ml = l < 0;
        boolean mr = r < 0;
        if (ml && mr) {
            return new int[][]{{0, 0}, {0, 1}, {1, 1}};
        }
        if (ml ^ mr) {
            int known = ml ? r : l;
            if (known != 0 && known != 1) {
                return new int[0][];
            }
            int other = 1 - known;
            return new int[][]{{Math.min(known, other), Math.max(known, other)}, {known, known}};
        }
        if (l != 0 && l != 1 || r != 0 && r != 1) {
            return new int[0][];
        }
        int a = Math.min(l, r);
        int b = Math.max(l, r);
        return new int[][]{{a, b}};
    }

    private static boolean biallelic01OrMissing(Genotype g) {
        int l = g.left();
        int r = g.right();
        if (l < 0 && r < 0) {
            return true;
        }
        if (l < 0 ^ r < 0) {
            int k = l < 0 ? r : l;
            return k == 0 || k == 1;
        }
        return (l == 0 || l == 1) && (r == 0 || r == 1);
    }

    private static String bamFileStem(File f) {
        String n = f.getName();
        int dot = n.lastIndexOf('.');
        return dot > 0 ? n.substring(0, dot) : n;
    }

    private static int commonPrefixLength(String a, String b) {
        int n = Math.min(a.length(), b.length());
        int i = 0;
        while (i < n && a.charAt(i) == b.charAt(i)) {
            i++;
        }
        return i;
    }

    private static List<File> resolveOrderedBamsFromDir(File inputBamDir, String[] subjectIDs) {
        if (inputBamDir == null) {
            KggAppRuntime.GlobalLogger.warn("[Regenotype] --input-bam-dir not set; skip depth extraction.");
            return null;
        }
        if (!inputBamDir.isDirectory()) {
            KggAppRuntime.GlobalLogger.warn("[Regenotype] --input-bam-dir is not a directory: {}; skip depth extraction.", inputBamDir);
            return null;
        }
        if (subjectIDs.length == 0) {
            KggAppRuntime.GlobalLogger.warn("[Regenotype] No samples in SDF header; skip depth extraction.");
            return null;
        }

        List<File> bamsInDir = new ArrayList<>();
        File[] listed = inputBamDir.listFiles();
        if (listed == null) {
            KggAppRuntime.GlobalLogger.warn("[Regenotype] Cannot list directory: {}; skip depth extraction.", inputBamDir);
            return null;
        }
        for (File f : listed) {
            if (!f.isFile()) {
                continue;
            }
            String low = f.getName().toLowerCase(Locale.ROOT);
            if (low.endsWith(".bam") || low.endsWith(".cram")) {
                bamsInDir.add(f);
            }
        }
        if (bamsInDir.isEmpty()) {
            KggAppRuntime.GlobalLogger.warn("[Regenotype] No .bam/.cram files under --input-bam-dir: {}; skip depth extraction.", inputBamDir);
            return null;
        }

        List<File> ordered = new ArrayList<>(subjectIDs.length);
        List<String> unmatchedSubjects = new ArrayList<>();

        for (String subjectId : subjectIDs) {
            if (subjectId.length() < REGENOTYPE_BAM_PREFIX_LEN) {
                KggAppRuntime.GlobalLogger.warn("[Regenotype] Sample ID \"{}\" length < {}; cannot apply {}-character prefix rule.",
                        subjectId, REGENOTYPE_BAM_PREFIX_LEN, REGENOTYPE_BAM_PREFIX_LEN);
                return null;
            }

            List<File> candidates = new ArrayList<>();
            for (File bam : bamsInDir) {
                String stem = bamFileStem(bam);
                if (stem.length() < REGENOTYPE_BAM_PREFIX_LEN) {
                    continue;
                }
                if (!subjectId.regionMatches(0, stem, 0, REGENOTYPE_BAM_PREFIX_LEN)) {
                    continue;
                }
                candidates.add(bam);
            }

            if (candidates.isEmpty()) {
                unmatchedSubjects.add(subjectId);
                continue;
            }

            File chosen;
            if (candidates.size() == 1) {
                chosen = candidates.get(0);
            } else {
                int bestLcp = -1;
                List<File> best = new ArrayList<>();
                for (File f : candidates) {
                    int lcp = commonPrefixLength(subjectId, bamFileStem(f));
                    if (lcp > bestLcp) {
                        bestLcp = lcp;
                        best.clear();
                        best.add(f);
                    } else if (lcp == bestLcp) {
                        best.add(f);
                    }
                }
                if (best.size() != 1) {
                    StringJoiner tieNames = new StringJoiner(", ");
                    for (File f : best) {
                        tieNames.add(f.getName());
                    }
                    KggAppRuntime.GlobalLogger.warn("[Regenotype] Ambiguous BAM match for sample \"{}\" (longest common prefix ties among: {}).",
                            subjectId, tieNames);
                    return null;
                }
                chosen = best.get(0);
            }
            ordered.add(chosen);
        }

        if (!unmatchedSubjects.isEmpty()) {
            if (unmatchedSubjects.size() == subjectIDs.length) {
                KggAppRuntime.GlobalLogger.warn("[Regenotype] No sample could be matched to any BAM/CRAM under {}; skip depth extraction.", inputBamDir);
            } else {
                KggAppRuntime.GlobalLogger.warn("[Regenotype] {} of {} sample(s) unmatched; cannot build column-aligned depth matrix. Skip depth extraction.",
                        unmatchedSubjects.size(), subjectIDs.length);
            }
            return null;
        }

        Set<File> seen = new HashSet<>();
        for (File f : ordered) {
            if (!seen.add(f)) {
                KggAppRuntime.GlobalLogger.warn("[Regenotype] Multiple sample IDs resolved to the same BAM file \"{}\"; matching is ambiguous. Skip depth extraction.",
                        f.getName());
                return null;
            }
        }

        return ordered;
    }

    /**
     * 判断是否具有强烈的突变物理证据 (深度发生了明确的偏移)
     */
    private static boolean isStrongVariantEvidenceNonIns(float targetDepth, float muBg, float sigmaBg, SVType svType) {
        if (muBg <= EPS) return false;

        // 引入泊松方差托底机制，防止极高均匀度区域(sigmaBg趋近于0)造成的 Z-score 极度放大假阳性
        float adjustedSigma = Math.max(sigmaBg, (float) Math.sqrt(muBg));
        float z = (targetDepth - muBg) / adjustedSigma;
        float ratio = targetDepth / muBg;

        String typeName = svType == null ? "" : svType.getName();

        // 除了统计学的 Z-score > 3 之外，绝对深度比 (Ratio) 必须符合生物学逻辑
        if ("DEL".equals(typeName)) {
            return z < -3.0f && ratio <= 0.80f;
        } else if ("DUP".equals(typeName)) {
            return z > 3.0f && ratio >= 1.20f;
        }
        return Math.abs(z) > 3.0f && (ratio <= 0.80f || ratio >= 1.20f);
    }

    /**
     * 判定为变异后，利用深度比与群体先验决定是 0/1 还是 1/1
     */
    private static Genotype chooseVariantGenotype(float targetDepth, float muBg, float altRate, SVType svType, Genotype het, Genotype homAlt) {
        float ratio = targetDepth / Math.max(muBg, EPS);
        String typeName = svType == null ? "" : svType.getName();

        if ("DEL".equals(typeName)) {
            // DEL 纯合缺失(1/1)理论上趋近于0，容忍测序残余（soft-clip溢出）设为 0.35
            return ratio < 0.35f ? homAlt : het;
        }
        if ("DUP".equals(typeName)) {
            // DUP 杂合理想比值为 1.5，纯合(1/1)通常 2.0 及以上
            return ratio > 1.75f ? homAlt : het;
        }

        // 兜底逻辑：对于罕见未知变异倾向于杂合，只有群体极高发才赋纯合
        return altRate >= 0.85f ? homAlt : het;
    }

    @Override
    public void execute(Status status, Context context) throws Exception {
        boolean enableRegenotyping = inputsOptions.getSVInputFileGroup().inputBamDir != null;
        if (!enableRegenotyping) return;
        File inputFile = context.cast("AnnotationBaseVariantSet");
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        File currentOutputFile = outputFile;
        PopupQCOptions cohortQCMertix = inputsOptions.popupQCOptions;

        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), digest(cohortQCMertix));
        Optional<File> outputPathOpt = KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);

        if (updatedVariantSet != null && !updatedVariantSet && outputPathOpt.isPresent() && this.outputFile.exists()) {
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
            context.put("AnnotationBaseVariantSet", this.outputFile);
            context.put(RegenotypeTask.class, this.outputFile);
            return;
        }

        try {
            Packer packer = new Packer();
            packer.unpack(LiveFile.of(inputFile.getCanonicalPath()), LiveFile.of(inputFile.getCanonicalPath() + ".pix"));
            ECCTable eccTable = new ECCTable(packer.get(0));
            SDFHeader varHeader = SDFHeader.load(eccTable.getOptions());
            outputFile = currentOutputFile;
            QCStatistics stats = new QCStatistics();
            SDFHeader sdfHeader = SDFHeader.load(eccTable.getOptions());

            DepthMatrix depthMatrix = null;

            KggAppRuntime.GlobalLogger.info("Regenotyping enabled. Executing Phase 1: Global depth extraction...");

            List<BamDepthExtractor.GenomicRegion> targetRegions = extractAllRegions(eccTable, sdfHeader);
            KggAppRuntime.GlobalLogger.info("Prepared {} SV regions for depth extraction.", targetRegions.size());

            String[] subjectIDs = sdfHeader.getIndividuals().toArray(new String[0]);
            File inputBamDir = inputsOptions.getSVInputFileGroup().inputBamDir;
            List<File> resolvedBams = resolveOrderedBamsFromDir(inputBamDir, subjectIDs);

            if (resolvedBams == null) {
                KggAppRuntime.GlobalLogger.warn("[Regenotype] Depth extraction skipped. Continuing regenotype task without per-sample depth matrix.");
                depthMatrix = null;
            } else {
                DList<File> bamFiles = DList.init();
                bamFiles.addAll(resolvedBams);
                String tempDir = FileUtils.getSubFile(outputFile.getParent(), "kggsv_depth_temp");
                String combinedMatrixFile = FileUtils.getSubFile(outputFile.getParent(), "kggsv_depth_combined.tsv");

                int maxIOThreads = inputsOptions.runtimeGroup.threads;
                boolean skipExisting = true;
                BamDepthExtractor extractor = new BamDepthExtractor();
                try {
                    extractor.extractAndMergeParalleled(
                            bamFiles,
                            new File("null"),
                            targetRegions,
                            tempDir,
                            combinedMatrixFile,
                            maxIOThreads,
                            skipExisting
                    );
                } catch (Exception e) {
                    KggAppRuntime.GlobalLogger.error("Failed to extract depth matrix!", e);
                    throw new RuntimeException("Depth extraction failed.", e);
                }

                depthMatrix = new DepthMatrix(combinedMatrixFile, subjectIDs);
                KggAppRuntime.GlobalLogger.info("Depth matrix loaded successfully. Starting Phase 2: Variant refinement.");
            }


            int nThreads = inputsOptions.runtimeGroup.threads;
            DList<ECCReader> readers = new ECCInputOption(eccTable).instance().part(nThreads);
            IFieldSchema sourceSchema = eccTable.getFields();
            ECCWriter writer = new ECCOutputOption(new PackerTarget(this.outputFile.getCanonicalPath(), "sv.annot.hg38.ecc")
                    .setCrypto(cryptoMethod, cryptoKey)).addFields(sourceSchema).instance(nThreads);
            writer.addOptions(eccTable.getOptions());
            writer.addMetas(eccTable.getMetas());

            ThreadQueue threadPool = new ThreadQueue(readers.size());
            //ProgressBar progressBar = new ProgressBar.Builder().setInitialMax(eccTable.numOfRecords()).setBarRenderer("SV Regenotyping", "SV").start();

            int numSamples = sdfHeader.getIndividuals().size();

            for (int i = 0; i < readers.size(); i++) {
                final int readerIndex = i;
                final DepthMatrix threadSafeMatrix = depthMatrix;
                threadPool.addTask((s, c) -> processPart(readers.get(readerIndex), sdfHeader, writer, readerIndex, sourceSchema, cohortQCMertix, stats, null, threadSafeMatrix, numSamples));
            }

            threadPool.close();
            writer.close();
            // progressBar.close();
            logQCResults(inputFile, stats, cohortQCMertix);

            String eccFileName = outputFile.getName();
            eccFileName = eccFileName.substring(0, eccFileName.lastIndexOf('.'));
            Utility.sortEccPackerFile(outputFile, eccFileName, cryptoMethod, cryptoKey, varHeader, 4);

            completeTaskResult.setOutputPath(this.outputFile);
            KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResult);
            context.put("UpdatedBaseVariantSet", true);
            context.put(RegenotypeTask.class, this.outputFile);
            context.put("AnnotationBaseVariantSet", this.outputFile);
        } catch (RuntimeException e) {
            e.printStackTrace();
            if (outputFile.exists()) outputFile.delete();
            throw new RuntimeException(e);
        }
    }

    private ECCWriter createECCWriter(PackerWriter packer, IFieldSchema sourceSchema, int nThreads) throws IOException {
        return new ECCOutputOption(new PackedEntryTarget(packer, "sv.annot.hg38.ecc")
                .setCrypto(cryptoMethod, cryptoKey)).addFields(sourceSchema).instance(nThreads);
    }

    private void processPart(ECCReader reader, SDFHeader sdfHeader, ECCWriter writer, int writerIndex,
                             IFieldSchema sourceSchema, PopupQCOptions filter, QCStatistics stats,
                             ProgressBar progressBar, DepthMatrix depthMatrix, int numSamples) throws IOException {

        IRecord recordRead = reader.getRecord();
        IRecord recordWrite = writer.getRecord();
        boolean failedAQC;

        Genotype[] threadLocalGenotypeBuffer = new Genotype[numSamples];

        while (reader.read(recordRead)) {
            for (FieldMeta fieldMeta : sourceSchema) {
                recordWrite.set(fieldMeta, recordRead.get(fieldMeta));
            }

            IntDList coordinate = recordRead.get("LOCATION", "coordinate");
            int typeIdx = recordRead.get("LOCATION", "type");
            SVType svType = safeSvType(typeIdx);
            int svLength = estimateSvLength(recordRead, coordinate, svType);

            IGenotypes genotypes = FieldType.genotypes.decode(recordRead.get(3));

            if (depthMatrix != null) {
                Chromosome chromosome = sdfHeader.convertLocalChromosomeIndex2ChromosomeName(coordinate.get(0));
                String svId = buildDepthMatrixKey(chromosome.getName(), coordinate.get(1), coordinate.get(2), typeIdx);

                float[] sampleDepthsAndBg = depthMatrix.getDepthsForSV(svId);

                if (sampleDepthsAndBg != null) {
                    IGenotypes genotypesOld = genotypes;
                    if (coordinate.get(1) == 134907819) {
                        int ssss = 0;
                    }
                    genotypes = refineGenotypes(genotypes, sampleDepthsAndBg, svType, svLength, threadLocalGenotypeBuffer);
//                    if (violateMendelianLaw(genotypesOld)) {
//                        int ssss = 0;
//                        System.out.println("Info: " + coordinate + "\tOld\t" + genotypesOld.toString());
//                    }
//                    if (violateMendelianLaw(genotypes)) {
//                        int ssss = 0;
//                        System.out.println("Info: " + coordinate + "\tNew\t" + genotypes.toString());
//                    }
//                    if (violateMendelianLaw(genotypesOld) && !violateMendelianLaw(genotypes)) {
//                        int ssss = 0;
//                        System.out.println("Improved: " + coordinate + "\t" + svType.toString() + "\tOld\t" + genotypesOld.toString() + "\tNew\t" + genotypes);
//                    } else if (!violateMendelianLaw(genotypesOld) && violateMendelianLaw(genotypes)) {
//                        int ssss = 0;
//                        System.out.println("Bad: " + coordinate + "\t" + svType.toString()+ "\tOld\t" + genotypesOld.toString() + "\tNew\t" + genotypes);
//                    } else if (violateMendelianLaw(genotypesOld) && violateMendelianLaw(genotypes)) {
//                        System.out.println("NODiff: " + coordinate+ "\t" + svType.toString() + "\tOld\t" + genotypesOld.toString() + "\tNew\t" + genotypes);
//
//                    }
                    recordWrite.set(3, FieldType.genotypes.encode(genotypes));
                }
            }


            failedAQC = false;
            GenotypeStats sampleStats = calculateGenotypeStats(genotypes);
            if (!checkGroupFilters(sampleStats, filter.minObsRate, filter.localAf, filter.localMaf, filter.hwe, stats.obsFail, stats.altFail, stats.mafFail, stats.hweFail)) {
                failedAQC = true;
            }

            if (!failedAQC) {
                writer.write(writerIndex, recordWrite);
            }
            if (progressBar != null) progressBar.step(1);
        }
        reader.close();
    }

    /**
     * L-DRE 核心修正逻辑
     * 关键更新 1：同时对 ./. 和 0/0 进行严苛的质量审查与拯救
     * 关键更新 2：平衡变异（INV/BND）与拷贝数变异（DEL/DUP）分流处理，防止原理性误判
     * 关键更新 3：引入物理深度 Ratio 绝对刚性保护，防止方差塌陷导致假阳性
     */
    private IGenotypes refineGenotypes(IGenotypes oldGenotypes, float[] depthsAndBg, SVType svType, int svLength, Genotype[] buffer) {
        if (oldGenotypes == null || depthsAndBg == null) return oldGenotypes;

        int numSamples = oldGenotypes.size();
        CohortFrequencies cohortFreq = calcCohortFrequencies(oldGenotypes);

        Genotype missingGT = Genotype.of(-1, -1);
        Genotype refHomGT = Genotype.of(0, 0);
        Genotype hetGT = Genotype.of(0, 1);
        Genotype altHomGT = Genotype.of(1, 1);

        boolean isModified = false;

        for (int i = 0; i < numSamples; i++) {
            Genotype gt = oldGenotypes.get(i);

            // 不仅拯救 ./.，也要审查 Caller 给出的 0/0 是否真正可信
            if (gt.equals(missingGT) || gt.equals(refHomGT)) {
                float targetDepth = sanitize(depthsAndBg[i * 3]);
                float muBg = sanitize(depthsAndBg[i * 3 + 1]);
                float varBg = sanitize(depthsAndBg[i * 3 + 2]);
                float sigmaBg = (float) Math.sqrt(varBg);

                // 1. Mappability Validity Exclusion (比对有效性排除)
                // 局部测序不稳或极其低覆盖，无论之前是什么，一律打回原形为 ./.
                float disp = muBg <= EPS ? Float.POSITIVE_INFINITY : varBg / Math.max(muBg, EPS);
                boolean validBg = muBg >= THETA_MIN_BG && disp <= THETA_DISP;
                if (!validBg) {
                    buffer[i] = missingGT;
                    if (!gt.equals(missingGT)) isModified = true;
                    continue;
                }

                // 核心测量值
                float pDepth = depthContinuityProbability(targetDepth, muBg, varBg);
                float depthRatio = targetDepth / Math.max(muBg, EPS);
                String typeName = svType == null ? "" : svType.getName();

                // ================== Decision Matrix for INS (插入) ==================
                if (svType == SVType.INS) {
                    boolean lowAlt = cohortFreq.altRate < 0.5f;
                    if (pDepth >= TAU_DEPTH_REF && lowAlt) {
                        buffer[i] = refHomGT;
                        if (!gt.equals(refHomGT)) isModified = true;
                    } else {
                        buffer[i] = missingGT; // 证据不足，统统降级为缺失
                        if (!gt.equals(missingGT)) isModified = true;
                    }
                    continue;
                }

                // ================== Decision Matrix for Balanced SVs (平衡变异：INV, BND) ==================
                boolean isBalancedSV = "INV".equals(typeName) || "BND".equals(typeName);
                if (isBalancedSV) {
                    // 平衡变异不改变拷贝数，深度比必然在 1.0 附近。因此不能用正常的深度连续性来证明它是 0/0。
                    // 仅当群体里几乎没人携带此变异时（作为孤立事件），我们才敢依据稳定的背景赋予 0/0。
                    if (cohortFreq.altRate <= 0.05f) {
                        buffer[i] = refHomGT;
                        if (!gt.equals(refHomGT)) isModified = true;
                    } else {
                        // 否则极有可能是上游 Caller 不敢报的 0/1 或 1/1，保守退回或保持 ./. (防止假阴性)
                        buffer[i] = missingGT;
                        if (!gt.equals(missingGT)) isModified = true;
                    }
                    continue;
                }

                // ================== Decision Matrix for Unbalanced SVs (拷贝数变异：DEL, DUP) ==================

                // 刚性保护 1：如果深度比例极其接近 1.0 (容差 15%)，毫无疑问没发生拷贝数改变，直接赐予 0/0
                if (depthRatio >= 0.85f && depthRatio <= 1.15f && targetDepth >= THETA_MIN_BG && pDepth >= 0.5f) {
                    buffer[i] = refHomGT;
                    if (!gt.equals(refHomGT)) isModified = true;
                    continue;
                }

                // 综合打分系统 (依靠长度与群体先验)
                float w = lengthWeight(svLength);
                float pBkpt = breakpointIntegrityProxy(cohortFreq.altRate);
                float sRef = w * pDepth + (1.0f - w) * pBkpt;

                // 判断是否仍有较强证据支持 0/0
                if (sRef >= TAU_REF_NON_INS && targetDepth >= THETA_MIN_BG) {
                    buffer[i] = refHomGT;
                    if (!gt.equals(refHomGT)) isModified = true;
                }
                // 刚性捕捉 2：检查是否发生了真实的拷贝数突变（捕捉遗漏的 0/1 或 1/1）
                else if (isStrongVariantEvidenceNonIns(targetDepth, muBg, sigmaBg, svType)) {
                    Genotype variantGt = chooseVariantGenotype(targetDepth, muBg, cohortFreq.altRate, svType, hetGT, altHomGT);
                    buffer[i] = variantGt;
                    if (!gt.equals(variantGt)) isModified = true;
                }
                // 处于灰色地带：不支持 0/0 也没发生强力拷贝数突变，为确保统计安全降级为缺失
                else {
                    buffer[i] = missingGT;
                    if (!gt.equals(missingGT)) isModified = true;
                }
            } else {
                // 对于原始已经是 0/1 和 1/1 的样本，上游通常有 Split-read 强证据，且容易因变异跨越区块导致深度波动，予以无条件保留
                buffer[i] = gt;
            }
        }

        if (!isModified) return oldGenotypes;

        Genotypes g = new Genotypes(numSamples, false);
        for (int i = 0; i < numSamples; i++) {
            g.set(i, buffer[i] == null ? Genotype.MISSING : buffer[i]);
        }
        return g;
    }

    private boolean checkGroupFilters(GenotypeStats s, Float minObsRate, FloatInterval localAf, FloatInterval localMaf, Double hweThreshold, LongAdder obsFail, LongAdder altAFFail, LongAdder mafFail, LongAdder hweFail) {
        if (minObsRate != null) {
            int total = s.aa + s.ab + s.bb + s.missing;
            float obsRate = total == 0 ? 0 : (1.0f - (float) s.missing / total);
            if (obsRate < minObsRate) {
                obsFail.increment();
                return false;
            }
        }
        if (localAf != null) {
            if (!localAf.contains(s.af)) {
                if (altAFFail != null) altAFFail.increment();
                return false;
            }
        }
        if (localMaf != null) {
            float maf = s.af > 0.5f ? 1 - s.af : s.af;
            if (!localMaf.contains(maf)) {
                if (mafFail != null) mafFail.increment();
                return false;
            }
        }
        if (hweThreshold != null && s.an > 0 && s.ac > 0) {
            double pValue = HardyWeinbergCalculator.calculate(s.aa, s.ab, s.bb, true);
            if (pValue < hweThreshold) {
                hweFail.increment();
                return false;
            }
        }
        return true;
    }

    private void logQCResults(File inputFile, QCStatistics stats, PopupQCOptions filter) {
        StringBuilder sb = new StringBuilder();
        appendLog(sb, stats.altFail.sum(), "variants in cohort with alternative allele frequency beyond < " + filter.localAf);
        appendLog(sb, stats.mafFail.sum(), "variants in cohort with minor allele frequency beyond < " + filter.localMaf);
        appendLog(sb, stats.obsFail.sum(), "variants in cohort with call rate < " + (Float.isNaN(filter.minObsRate) ? 0 : filter.minObsRate * 100) + "%");
        appendLog(sb, stats.hweFail.sum(), "variants in cohort with HWE P < " + filter.hwe);
        String log = sb.toString();
        if (!log.isEmpty()) {
            KggAppRuntime.GlobalLogger.info("Population filtration summary for {}: {}", inputFile.getName(), log);
        }
    }

    private void appendLog(StringBuilder sb, long count, String msg) {
        if (count > 0) sb.append("\n  ").append(count).append(" ").append(msg).append(" are excluded.");
    }

    private String digest(PopupQCOptions cohortQCMertix) {
        StringBuilder sb = new StringBuilder(256);
        sb.append('|').append(cohortQCMertix.hwe).append('|').append(cohortQCMertix.minObsRate).append('|').append(cohortQCMertix.localMaf).append('|').append(cohortQCMertix.localAf);
        return ITrack.digest(sb.toString());
    }

    private List<BamDepthExtractor.GenomicRegion> extractAllRegions(ECCTable table, SDFHeader sdfHeader) throws Exception {
        List<BamDepthExtractor.GenomicRegion> regions = new ArrayList<>((int) Math.max(16, table.numOfRecords()));
        try (ECCReader reader = new ECCInputOption(table).instance()) {
            IRecord record = reader.getRecord();
            while (reader.read(record)) {
                IntDList coordinate = record.get("LOCATION", "coordinate");
                Chromosome chromosome = sdfHeader.convertLocalChromosomeIndex2ChromosomeName(coordinate.get(0));
                int typeIdx = record.get("LOCATION", "type");

                String svId = buildDepthMatrixKey(chromosome.getName(), coordinate.get(1), coordinate.get(2), typeIdx);
                regions.add(new BamDepthExtractor.GenomicRegion(svId, chromosome.getName(), coordinate.get(1), coordinate.get(2)));
            }
        }
        return regions;
    }

    private int estimateSvLength(IRecord recordRead, IntDList coordinate, SVType svType) {
        try {
            Object lenObj = recordRead.get("LOCATION", "length");
            if (lenObj instanceof Number) {
                return Math.max(1, Math.abs(((Number) lenObj).intValue()));
            }
        } catch (Throwable ignored) {
        }
        int start = coordinate.get(1);
        int end = coordinate.get(2);
        if (svType == SVType.INS) return 1;
        return Math.max(1, Math.abs(end - start));
    }

    private GenotypeStats calculateGenotypeStats(IGenotypes genotypes) {
        ICounter counter = genotypes.counter();
        int aa = counter.count(Genotype.of(0, 0));
        int ab = counter.count(Genotype.of(0, 1)) + counter.count(Genotype.of(1, 0));
        int bb = counter.count(Genotype.of(1, 1));
        int missing = counter.count(Genotype.of(-1, -1));
        int ac = counter.getAC(1);
        int an = counter.getAN();
        return new GenotypeStats(aa, ab, bb, missing, ac, an);
    }

    private CohortFrequencies calcCohortFrequencies(IGenotypes oldGenotypes) {
        int n = oldGenotypes.size();
        Genotype miss = Genotype.of(-1, -1);
        Genotype ref = Genotype.of(0, 0);

        int nonMissing = 0;
        int refCount = 0;

        for (int i = 0; i < n; i++) {
            Genotype g = oldGenotypes.get(i);
            if (!g.equals(miss)) {
                nonMissing++;
                if (g.equals(ref)) refCount++;
            }
        }
        float refRate = nonMissing == 0 ? 0f : (float) refCount / nonMissing;
        float altRate = nonMissing == 0 ? 0f : 1.0f - refRate;
        return new CohortFrequencies(refRate, altRate);
    }

    private static class GenotypeStats {
        final int aa, ab, bb, missing, ac, an;
        final float af;

        GenotypeStats(int aa, int ab, int bb, int missing, int ac, int an) {
            this.aa = aa;
            this.ab = ab;
            this.bb = bb;
            this.missing = missing;
            this.ac = ac;
            this.an = an;
            this.af = an == 0 ? 0f : (float) ac / an;
        }
    }

    private static class QCStatistics {
        final LongAdder obsFail = new LongAdder();
        final LongAdder hweFail = new LongAdder();
        final LongAdder mafFail = new LongAdder();
        final LongAdder altFail = new LongAdder();
    }

    private static class CohortFrequencies {
        final float refRate;
        final float altRate;

        CohortFrequencies(float refRate, float altRate) {
            this.refRate = refRate;
            this.altRate = altRate;
        }
    }
}

class DepthMatrix {
    private final Map<String, Integer> rowKeyToIndex;
    private final float[][] flatMatrix;
    private final int numSamples;

    public DepthMatrix(String tsvFilePath, String[] sdfSampleNames) throws IOException {
        this.rowKeyToIndex = new HashMap<>(200000);
        this.numSamples = sdfSampleNames.length;

        int estimatedLines = 0;
        try (BufferedReader br = Files.newBufferedReader(Paths.get(tsvFilePath))) {
            while (br.readLine() != null) estimatedLines++;
        }
        estimatedLines = Math.max(1, estimatedLines - 1);

        this.flatMatrix = new float[estimatedLines][];

        try (BufferedReader br = Files.newBufferedReader(Paths.get(tsvFilePath))) {
            String headerLine = br.readLine();
            if (headerLine == null) return;

            String line;
            int rowIndex = 0;

            while ((line = br.readLine()) != null) {
                int firstTab = line.indexOf('\t');
                if (firstTab == -1) continue;
                String svId = line.substring(0, firstTab);

                int currentPos = firstTab + 1;
                for (int skip = 0; skip < 3; skip++) {
                    int nextTab = line.indexOf('\t', currentPos);
                    if (nextTab == -1) {
                        currentPos = line.length();
                        break;
                    }
                    currentPos = nextTab + 1;
                }

                float[] sampleData = new float[this.numSamples * 3];
                int sampleIdx = 0;
                int len = line.length();

                while (currentPos < len && sampleIdx < this.numSamples) {
                    int nextTab = line.indexOf('\t', currentPos);
                    if (nextTab == -1) nextTab = len;

                    int semi1 = line.indexOf(';', currentPos);
                    int semi2 = semi1 != -1 ? line.indexOf(';', semi1 + 1) : -1;

                    if (semi1 != -1 && semi2 != -1 && semi2 < nextTab) {
                        sampleData[sampleIdx * 3] = fastParseFloat(line, currentPos, semi1);
                        sampleData[sampleIdx * 3 + 1] = fastParseFloat(line, semi1 + 1, semi2);
                        sampleData[sampleIdx * 3 + 2] = fastParseFloat(line, semi2 + 1, nextTab);
                    } else {
                        sampleData[sampleIdx * 3] = fastParseFloat(line, currentPos, nextTab);
                        sampleData[sampleIdx * 3 + 1] = 0f;
                        sampleData[sampleIdx * 3 + 2] = 0f;
                    }

                    sampleIdx++;
                    currentPos = nextTab + 1;
                }

                this.rowKeyToIndex.put(svId, rowIndex);
                this.flatMatrix[rowIndex] = sampleData;
                rowIndex++;
            }
        }
    }

    public float[] getDepthsForSV(String svId) {
        Integer index = rowKeyToIndex.get(svId);
        return index != null ? flatMatrix[index] : null;
    }

    private float fastParseFloat(String s, int start, int end) {
        if (start >= end) return 0f;
        boolean negative = false;
        if (s.charAt(start) == '-') {
            negative = true;
            start++;
        }

        long integerPart = 0, fractionPart = 0;
        int fractionLen = 0;
        boolean inFraction = false;

        for (int i = start; i < end; i++) {
            char c = s.charAt(i);
            if (c == '.') {
                inFraction = true;
            } else if (c >= '0' && c <= '9') {
                if (inFraction) {
                    fractionPart = fractionPart * 10 + (c - '0');
                    fractionLen++;
                } else {
                    integerPart = integerPart * 10 + (c - '0');
                }
            } else if (c == 'e' || c == 'E' || c == 'n' || c == 'N') {
                try {
                    return Float.parseFloat(s.substring(start, end));
                } catch (NumberFormatException ex) {
                    return 0f;
                }
            }
        }
        double val = integerPart;
        if (fractionLen > 0) val += fractionPart / Math.pow(10, fractionLen);
        return (float) (negative ? -val : val);
    }
}