package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.annotation.database.DatabaseDescription;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.NamedInt64RangeList;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.rangelist.Int64RangeList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.indexer.ECCIndexer;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.record.Record;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.GZIPReaderStream;
import edu.sysu.pmglab.io.reader.ReaderStream;
import edu.sysu.pmglab.io.text.reader.CustomSeparator;
import edu.sysu.pmglab.kgg.StatInGECC;
import edu.sysu.pmglab.kgg.io.OrderSeparator;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.Utility;
import edu.sysu.pmglab.kgg.option.AnnotationOptions;

import java.io.File;
import java.io.IOException;
import java.util.Map;
import java.util.Optional;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;

/**
 * 将变异分配到基因上
 */
public class AssignVar2GeneTask implements ITask {
    /**
     * 输出文件
     */
    File outputFile;

    AnnotationOptions annotationOptions;
    IndexableSet<String> candidateGenes;
    LiveFile candidateGeneFile;
    int threadNum;
    boolean considerRegionType = true;

    public AssignVar2GeneTask(AnnotationOptions annotationOptions, File outputDir, LiveFile candidateGeneFile, boolean considerRegionType, boolean makeDir, int threadNum) throws IOException {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputFile = new File(FileUtils.getSubFile(outputDir.getPath(), "genes.annot.hg38.ecc"));
        this.annotationOptions = annotationOptions;
        this.threadNum = threadNum;
        if (candidateGeneFile != null) {
            candidateGenes = readCandidateGenes(candidateGeneFile);
            this.candidateGeneFile = candidateGeneFile;
        }
        this.considerRegionType = considerRegionType;
    }

    public AssignVar2GeneTask(AnnotationOptions annotationOptions, File outputDir, boolean makeDir, int threadNum) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputFile = new File(FileUtils.getSubFile(outputDir.getPath(), "genes.annot.hg38.ecc"));
        this.annotationOptions = annotationOptions;
        this.threadNum = threadNum;
    }

    private IndexableSet<String> readCandidateGenes(LiveFile file) throws IOException {
        IndexableSet<String> idSet = new LinkedSet<>();
        try (ReaderStream fs = new ReaderStream(FileUtils.isGZCompressed(file) ? new GZIPReaderStream(file) : file.openReaderStream())) {
            CustomSeparator separator = new CustomSeparator(new OrderSeparator());
            // Read all subject IDs
            DList<Bytes> row;
            while (true) {
                Bytes line = fs.readline();
                if (line == null) break;
                row = separator.split(line);
                idSet.add(row.get(0).toString());
            }
        }
        return idSet;
    }

    @Override
    public void execute(Status lastReturn, Context context) throws Exception, Error {
        File inputFile = context.cast("AnnotationBaseVariantFile");
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        if (updatedVariantSet == null) {
            updatedVariantSet = false;
        }

        boolean needRedo = !this.outputFile.exists();
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), digest(inputFile), digest());
        Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);
        needRedo = needRedo || !outputPathOpt.isPresent();

        IndexableSet<String> geneSymbolIDMap = null;
        if (updatedVariantSet || needRedo) {
            boolean needFilterGene = false;
            if (candidateGenes != null) {
                needFilterGene = true;
                geneSymbolIDMap = context.cast("geneSymbolIDMap");
            }
            KggAppRuntime.GlobalLogger.info("Assign variants into genes ...");
            ECCTable manager = new ECCTable(inputFile);
            ECCIndexer<Chromosome, Integer> chromosomeTree = manager.attach(VariantPlugin.class).getIndexer();
            String[] geneFields = new String[]{"GeneFeature@HitGenes", "GeneFeature@HitGeneRegionTypes"};
            Map<String, Map<String, NamedInt64RangeList>> chromRegions = StatInGECC.assignVariant2GeneRegions(threadNum, manager, chromosomeTree,geneFields, considerRegionType);

            FieldCollection fields = new FieldSchema().addField("Basic@SymbolID", FieldType.varInt32).addField("Basic@GeneSubRegionTypeID", FieldType.varInt32).addField("Basic@Chromosome", FieldType.chromosome).addField("Basic@Start", FieldType.varInt32).addField("Basic@End", FieldType.varInt32).addField("Basic@OutcomeVarPointers", FieldType.int64RangeList).addField("Basic@ExplainVarPointers", FieldType.int64RangeList);
            ECCWriter writer = new ECCWriter(new ECCOutputOption(outputFile).addFields(fields));


            int geneNum = 0;

            Int64RangeList gr;

            Int64RangeList empty = new Int64RangeList();
            IRecord iRecord = new Record(fields);
            final String delimiter = "#";
            String geneSymbol;
            String[] items;
            for (String chromName : chromRegions.keySet()) {
                Map<String, NamedInt64RangeList> chromRegionsTmp = chromRegions.get(chromName);
                geneNum += chromRegionsTmp.size();
                for (Map.Entry<String, NamedInt64RangeList> entry : chromRegionsTmp.entrySet()) {
                    gr = entry.getValue();
                    if (gr != null) {
                        iRecord.set("Basic@OutcomeVarPointers", gr);
                    } else {
                        iRecord.set("Basic@OutcomeVarPointers", empty);
                    }
                    items = entry.getKey().split(delimiter);
                    if (needFilterGene) {
                        geneSymbol = geneSymbolIDMap.valueOf(Integer.parseInt(items[0]));
                        if (!candidateGenes.contains(geneSymbol)) {
                            continue;
                        }
                    }
                    iRecord.set("Basic@SymbolID", Integer.parseInt(items[0]));
                    if (items.length > 1) {
                        iRecord.set("Basic@GeneSubRegionTypeID", Integer.parseInt(items[1]));
                    } else {
                        iRecord.set("Basic@GeneSubRegionTypeID", -99999999);
                    }
                    iRecord.set("Basic@Chromosome", Chromosome.get(chromName));
                    iRecord.set("Basic@Start", -1);
                    iRecord.set("Basic@End", -1);
                    //FIXME
                    iRecord.set("Basic@ExplainVarPointers", empty);
                    writer.write(iRecord);
                }
            }
            writer.close();
            KggAppRuntime.GlobalLogger.info("{} gene regions are assigned are generated.", geneNum);
            completeTaskResult.setOutputPath(outputFile.getCanonicalPath());
            globalTaskTracker().recordTaskCompletion(completeTaskResult);
            context.put("UpdatedBaseGeneSet", true);
        } else {
            Boolean updatedGeneSet = context.cast("UpdatedBaseGeneSet");
            if (updatedGeneSet != null && updatedGeneSet) {
                //it means the gene set is updated elsewhere
                context.put("UpdatedBaseGeneSet", true);
            } else {
                context.put("UpdatedBaseGeneSet", false);
            }
        }
//This is for gene files; no need update the outputs
        // context.put("AnnotationBaseVariantFile", this.outputFile);
    }

    private String digest(File inputFile) throws IOException {
        return ITrack.digest(inputFile.getCanonicalPath(), inputFile.length(), inputFile.lastModified());
    }

    private String digest( )  {
        StringBuilder dbCodes = new StringBuilder();
        for (DatabaseDescription dd : annotationOptions.geneDatabase) {
            dbCodes.append(dd.toString());
            dbCodes.append(";");
        }
        if (candidateGeneFile != null) {
            dbCodes.append(candidateGeneFile.path());
            dbCodes.append(candidateGeneFile.lastModified());
            dbCodes.append(candidateGeneFile.size());
        }
        dbCodes.append(considerRegionType);
        return ITrack.digest(   annotationOptions.upstreamDis, annotationOptions.downstreamDis,
                annotationOptions.splicingDis, dbCodes.toString());
    }
}
