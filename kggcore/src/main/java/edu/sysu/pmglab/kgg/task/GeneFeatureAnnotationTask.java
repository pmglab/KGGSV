package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.annotation.database.DatabaseDescription;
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
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.Utility;
import edu.sysu.pmglab.kgg.option.AnnotationOptions;
import edu.sysu.pmglab.io.OutputFileNameSet;
import gnu.trove.iterator.TIntIterator;
import gnu.trove.set.TIntSet;
import gnu.trove.set.hash.TIntHashSet;

import java.io.File;
import java.io.IOException;
import java.util.Optional;
import java.util.Set;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;

/**
 * gene feature 注释
 */
public class GeneFeatureAnnotationTask implements ITask {
    /**
     * 输出文件
     */
    File outputFile;
    AnnotationOptions annotationOptions;
    int threadNum;

    /**
     * 进行 gene feature 注释
     *
     * @param outputDir 输出数据文件夹, 由上层任务决定
     */
    public GeneFeatureAnnotationTask(AnnotationOptions annotationOptions, int threadNum, File outputDir, boolean makeDir) throws IOException {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName());
        this.annotationOptions = annotationOptions;
        this.threadNum = threadNum;
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        // OptionValues options = context.cast(OptionValues.class);
        File inputFile = context.cast("AnnotationBaseVariantFile");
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
        Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);

        boolean needUpdate = updatedVariantSet || !this.outputFile.exists() || !outputPathOpt.isPresent();

        //needUpdate=false;
        if (needUpdate) {
            geneSymbolIDMap = new LinkedSet<>();
            geneIDMap = new LinkedSet<>();
            transcriptIDMap = new LinkedSet<>();
            canonicalTranscriptIDSet = new TIntHashSet();
            //Note in the reference gene the Transcript IDs are not  unique. Note: There can be multiple transcripts with the same ID but different coordinates
            GeneFeatureDBUtility.INSTANCE.getUnifiedIDs(annotationOptions.geneDatabase, geneSymbolIDMap, geneIDMap, transcriptIDMap, canonicalTranscriptIDSet);

            GeneFeatureDBUtility.INSTANCE.annotateTo(inputFile, outputFile, geneSymbolIDMap, geneIDMap,
                    transcriptIDMap, canonicalTranscriptIDSet, annotationOptions, threadNum);
            completeTaskResult.setOutputPath(this.outputFile.getCanonicalPath());
            globalTaskTracker().recordTaskCompletion(completeTaskResult);
            context.put("UpdatedBaseVariantSet", true);
        } else {
            this.outputFile=outputPathOpt.get();
            ECCTable manager = new ECCTable(this.outputFile);
            ECCOptions meta = manager.getOptions();
            geneSymbolIDMap = meta.getValue("$GeneSymbolIDMap");
            geneIDMap = meta.getValue("$GeneIDMap");
            transcriptIDMap = meta.getValue("$TranscriptIDMap");
            canonicalTranscriptIDSet = meta.getValue("$CanonicalTranscriptIDSet");
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
        }
        context.put("AnnotationBaseVariantFile", this.outputFile);
        // context.put("geneSymbMap", geneSymbMap);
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

        sb.append(annotationOptions.downstreamDis).append("|")
                .append(annotationOptions.upstreamDis).append("|")
                .append(annotationOptions.splicingDis).append("|")
                .append(dbCodes);

        return ITrack.digest(sb.toString());
    }
}
