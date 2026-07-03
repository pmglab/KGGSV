package edu.sysu.pmglab.kggsv.task;

import edu.sysu.pmglab.annotation.database.DatabaseDescription;
import edu.sysu.pmglab.annotation.database.GeneFeatureDatabases;
import edu.sysu.pmglab.annotation.database.GeneFeatureDBUtility;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.rangelist.Int32RangeList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.meta.ECCOptions;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.option.AnnotationOptions;
import edu.sysu.pmglab.kggsv.Utility;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;
import edu.sysu.pmglab.kggsv.task.annotate.SvEccGeneFeaturePipeline;
import gnu.trove.iterator.TIntIterator;
import gnu.trove.set.TIntSet;
import gnu.trove.set.hash.TIntHashSet;

import java.io.File;
import java.io.IOException;
import java.util.Optional;
import java.util.Set;
import java.util.concurrent.atomic.LongAdder;

/**
 * 对 SV 整合后的 ECC 做 gene feature 注释（参考 {@link edu.sysu.pmglab.kgg.task.GeneFeatureAnnotationTask}），
 * 读入 {@code LOCATION@coordinate} / {@code LOCATION@type}，按区间与转录本求交；无 alt/ref 序列时仅用
 * {@link edu.sysu.pmglab.annotation.Transcript#findCrudeFeatureSV} 做外显子/内含子等区间注释（含 exonic），
 * 不做氨基酸层面推断，跨多外显子/多转录本时产生多条注释并在各数据库字段中保留。
 */
public class GeneFeatureAnnotationECCTask implements ITask {

    private File outputFile;
    private final AnnotationOptions annotationOptions;
    private final int threadNum;

    /**
     * @param outputDir 输出目录，由上层任务决定
     */
    public GeneFeatureAnnotationECCTask(AnnotationOptions annotationOptions, int threadNum, File outputDir, boolean makeDir) throws IOException {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName());
        this.annotationOptions = annotationOptions;
        this.threadNum = threadNum;
    }

    /**
     * 使用默认 {@link AnnotationOptions} 与 {@link GeneralIOOptions#runtimeGroup} 中的线程数（与旧构造兼容）。
     */
    public GeneFeatureAnnotationECCTask(File outputDir, GeneralIOOptions io, boolean makeDir) throws IOException {
        this(new AnnotationOptions(), io.runtimeGroup.threads, outputDir, makeDir);
    }

    @Override
    public void execute(Status status, Context context) throws Exception {
        File inputFile = context.cast("AnnotationBaseVariantSet");
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        if (updatedVariantSet == null) {
            updatedVariantSet = false;
        }

        IndexableSet<String> geneSymbolIDMap;
        IndexableSet<String> geneIDMap;
        IndexableSet<String> transcriptIDMap;
        TIntSet canonicalTranscriptIDSet;

        GeneFeatureDBUtility.INSTANCE.fillPathWithDefaultDatabases(annotationOptions.geneDatabase);
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), digest());
        Optional<File> outputPathOpt = KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);

        boolean needUpdate = updatedVariantSet || !this.outputFile.exists() || outputPathOpt.isEmpty();

        if (needUpdate) {
            geneSymbolIDMap = new LinkedSet<>();
            geneIDMap = new LinkedSet<>();
            transcriptIDMap = new LinkedSet<>();
            canonicalTranscriptIDSet = new TIntHashSet();
            GeneFeatureDBUtility.INSTANCE.getUnifiedIDs(annotationOptions.geneDatabase, geneSymbolIDMap, geneIDMap,
                    transcriptIDMap, canonicalTranscriptIDSet);

            int counterLen = edu.sysu.pmglab.annotation.VarGeneFeatureType.variantsCounterArrayLength();
            LongAdder[] variantsCounters = new LongAdder[counterLen];
            for (int ii = 0; ii < counterLen; ii++) {
                variantsCounters[ii] = new LongAdder();
            }
            int fullLen = edu.sysu.pmglab.annotation.VarGeneFeatureType.fullVariantsCounterArrayLength();
            LongAdder[] fullVariantsCounters = new LongAdder[fullLen];
            for (int ii = 0; ii < fullLen; ii++) {
                fullVariantsCounters[ii] = new LongAdder();
            }

            GeneFeatureDatabases geneFeatureDatabases = SvEccGeneFeaturePipeline.createGeneFeatureDatabaseShell(
                    annotationOptions, variantsCounters, fullVariantsCounters);
            geneFeatureDatabases.setIndexes(geneSymbolIDMap, geneIDMap, transcriptIDMap, canonicalTranscriptIDSet);
            geneFeatureDatabases.loadDefaultDatabases(annotationOptions.geneDatabase);

            SvEccGeneFeaturePipeline.run(inputFile, outputFile, annotationOptions,
                    geneSymbolIDMap, geneIDMap, transcriptIDMap, canonicalTranscriptIDSet,
                    geneFeatureDatabases, variantsCounters, fullVariantsCounters, threadNum);

            completeTaskResult.setOutputPath(this.outputFile.getCanonicalPath());
            KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResult);
            context.put("UpdatedBaseVariantSet", true);
        } else {
            this.outputFile = outputPathOpt.get();
            ECCTable manager = new ECCTable(this.outputFile);
            ECCOptions meta = manager.getOptions();
            geneSymbolIDMap = meta.getValue("$GeneSymbolIDMap");
            geneIDMap = meta.getValue("$GeneIDMap");
            transcriptIDMap = meta.getValue("$TranscriptIDMap");
            canonicalTranscriptIDSet = meta.getValue("$CanonicalTranscriptIDSet");
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
        }

        context.put("AnnotationBaseVariantSet", this.outputFile);
        context.put("geneSymbolIDMap", geneSymbolIDMap);
        context.put("geneIDMap", geneIDMap);
        context.put("transcriptIDMap", transcriptIDMap);
        context.put("canonicalTranscriptIDSet", canonicalTranscriptIDSet);
    }

    private String digest() throws IOException {
        StringBuilder dbCodes = new StringBuilder();
        for (DatabaseDescription dd : annotationOptions.geneDatabase) {
            dbCodes.append(dd.toString());
            dbCodes.append(";");
        }
        Int32RangeList featureIDDs = annotationOptions.geneFeatureIn;
        TIntIterator ids = featureIDDs.iterator();
        while (ids.hasNext()) {
            dbCodes.append(ids.next());
            dbCodes.append(";");
        }
        Set<String> excludedGenes = annotationOptions.geneExcluded;
        if (excludedGenes != null) {
            for (String gene : excludedGenes) {
                dbCodes.append(gene);
                dbCodes.append(";");
            }
        }
        StringBuilder sb = new StringBuilder();
        sb.append("SV_ECC|")
                .append(annotationOptions.downstreamDis).append("|")
                .append(annotationOptions.upstreamDis).append("|")
                .append(annotationOptions.splicingDis).append("|")
                .append(dbCodes);
        return ITrack.digest(sb.toString());
    }
}
