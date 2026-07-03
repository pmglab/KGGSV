package edu.sysu.pmglab.kggsv.task.annotate;

import edu.sysu.pmglab.annotation.GeneFeature;
import edu.sysu.pmglab.annotation.VarGeneFeatureType;
import edu.sysu.pmglab.annotation.database.GeneFeatureDatabases;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.rangelist.Int32RangeList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.meta.ECCOptionUtils;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.bridge.IBridge;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.InputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.kgg.io.EccWideTableSupport;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.option.AnnotationOptions;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.SDFHeader;
import edu.sysu.pmglab.sdfa.genome.SVType;
import gnu.trove.iterator.TIntIterator;
import gnu.trove.set.TIntSet;
import gnu.trove.set.hash.TIntHashSet;

import java.io.File;
import java.io.IOException;
import java.util.Set;
import java.util.concurrent.atomic.LongAdder;

/**
 * 对 SV 整合 ECC（SDF LOCATION/GENOTYPE 等字段组）做 gene feature 注释，
 * 字段与 {@link edu.sysu.pmglab.kgg.task.GeneFeatureAnnotationTask} / {@link GeneFeatureDatabases} 一致。
 * 无 VCF 级 ref/alt 序列时仅做基于坐标的 crude 注释（exonic/intronic 等），不做氨基酸损伤推断。
 */
public final class SvEccGeneFeaturePipeline {

    private static final String LOCATION_GROUP = "LOCATION";

    private SvEccGeneFeaturePipeline() {
    }

    private static FieldSchema locationInputFields(ECCTable table) {
        FieldSchema fields = new FieldSchema();
        fields.addField(table.getField(LOCATION_GROUP, "coordinate"));
        fields.addField(table.getField(LOCATION_GROUP, "type"));
        return fields;
    }

    /**
     * 创建数据库外壳；调用方需先 {@link GeneFeatureDatabases#setIndexes} 再 {@link GeneFeatureDatabases#loadDefaultDatabases}。
     */
    public static GeneFeatureDatabases createGeneFeatureDatabaseShell(AnnotationOptions annotationOptions,
                                                                      LongAdder[] variantsCounters,
                                                                      LongAdder[] fullVariantsCounters) {
        TIntSet selectedFeatureSet = new TIntHashSet();
        Int32RangeList featureIDDs = annotationOptions.geneFeatureIn;
        TIntIterator ids = featureIDDs.iterator();
        while (ids.hasNext()) {
            selectedFeatureSet.add(ids.next());
        }
        Set<String> excludedGenes = annotationOptions.geneExcluded;
        Set<String> retainedGenes = annotationOptions.geneRetained;

        GeneFeatureDatabases geneFeatureDatabases = new GeneFeatureDatabases(selectedFeatureSet, excludedGenes, retainedGenes,
                variantsCounters, fullVariantsCounters);
        geneFeatureDatabases.setDises(annotationOptions.upstreamDis, annotationOptions.downstreamDis, annotationOptions.splicingDis);
        return geneFeatureDatabases;
    }

    /**
     * @param geneFeatureDatabases 已 {@link GeneFeatureDatabases#setIndexes} 并 {@link GeneFeatureDatabases#loadDefaultDatabases}
     */
    public static void run(File inputFile, File outputFile, AnnotationOptions annotationOptions,
                           IndexableSet<String> geneSymbolIDMap, IndexableSet<String> geneIDMap,
                           IndexableSet<String> transcriptIDMap, TIntSet canonicalTranscriptIDSet,
                           GeneFeatureDatabases geneFeatureDatabases, LongAdder[] variantsCounters,
                           LongAdder[] fullVariantsCounters, int threadNum) throws IOException {
        ECCTable inputTable = new ECCTable(inputFile);
        long totalVarNum = inputTable.numOfRecords();
        SDFHeader sdfHeader = SDFHeader.load(inputTable.getOptions());

        TIntSet selectedForFilterMsg = new TIntHashSet();
        TIntIterator fit = annotationOptions.geneFeatureIn.iterator();
        while (fit.hasNext()) {
            selectedForFilterMsg.add(fit.next());
        }
        boolean willFilter = !selectedForFilterMsg.isEmpty()
                || annotationOptions.geneExcluded != null && !annotationOptions.geneExcluded.isEmpty()
                || annotationOptions.geneRetained != null && !annotationOptions.geneRetained.isEmpty();

        final FieldMeta coordinateField = inputTable.getField(LOCATION_GROUP, "coordinate");
        final FieldMeta typeField = inputTable.getField(LOCATION_GROUP, "type");
        FieldCollection geneFeatureFields = geneFeatureDatabases.getFields();

        runSinglePass(inputFile, outputFile, inputTable, coordinateField, typeField, geneFeatureFields,
                geneFeatureDatabases, geneSymbolIDMap, geneIDMap, transcriptIDMap, canonicalTranscriptIDSet,
                sdfHeader, totalVarNum, threadNum, willFilter, variantsCounters, fullVariantsCounters);
    }

    /** 列数 × 线程数超过 FD 预算时才走两阶段 merge，避免窄表场景下部分列读取的 record 布局问题。 */
    private static boolean needsWideTableMerge(ECCTable inputTable, int geneFeatureFieldCount, int threadNum) {
        long activePerWorker = (long) inputTable.getFields().numOfFields() + geneFeatureFieldCount;
        return activePerWorker * threadNum > EccWideTableSupport.DEFAULT_FD_BUDGET;
    }

    private static void runSinglePass(File inputFile, File outputFile, ECCTable inputTable,
                                      FieldMeta coordinateField, FieldMeta typeField, FieldCollection geneFeatureFields,
                                      GeneFeatureDatabases geneFeatureDatabases,
                                      IndexableSet<String> geneSymbolIDMap, IndexableSet<String> geneIDMap,
                                      IndexableSet<String> transcriptIDMap, TIntSet canonicalTranscriptIDSet,
                                      SDFHeader sdfHeader, long totalVarNum, int threadNum, boolean willFilter,
                                      LongAdder[] variantsCounters, LongAdder[] fullVariantsCounters) throws IOException {
        try (ProgressBar bar = new ProgressBar.Builder().setInitialMax(totalVarNum).setBarRenderer("GeneFeature (SV ECC)", "variants").start()) {
            Processor.addInput(new ECCInputOption(inputTable))
                    .setOutput(new ECCOutputOption(outputFile)
                            .addMetas(inputTable.getMetas())
                            .addOptions(ECCOptionUtils.exclude(inputTable.getOptions(), VariantPlugin.INDEXER.getName()))
                            .addFields(inputTable.getFields())
                            .addFields(geneFeatureFields)
                            .addOption(new ECCOptionItem("$GeneSymbolIDMap", FieldType.stringIndexableSet, geneSymbolIDMap))
                            .addOption(new ECCOptionItem("$GeneIDMap", FieldType.stringIndexableSet, geneIDMap))
                            .addOption(new ECCOptionItem("$TranscriptIDMap", FieldType.stringIndexableSet, transcriptIDMap))
                            .addOption(new ECCOptionItem("$CanonicalTranscriptIDSet", FieldType.int32Set, canonicalTranscriptIDSet)))
                    .bridge(() -> newGeneFeatureBridge(geneFeatureDatabases, sdfHeader, coordinateField, typeField, bar, true))
                    .submit(threadNum);
        }
        logCompletion(outputFile, totalVarNum, willFilter);
        printGeneFeatureSummary(variantsCounters, fullVariantsCounters);
    }


    private static IBridge<BoxRecord, IRecord, ECCOutputOption> newGeneFeatureBridge(
            GeneFeatureDatabases geneFeatureDatabases, SDFHeader sdfHeader,
            FieldMeta coordinateField, FieldMeta typeField, ProgressBar bar, boolean copyAllInputFields) {
        return new IBridge<>() {
            GeneFeatureDatabases.GeneFeatureReader reader;
            BoxRecord output;

            @Override
            public void initialize(InputOption<BoxRecord> input, ECCOutputOption outOpt) throws IOException {
                reader = geneFeatureDatabases.instance();
                output = outOpt.getRecord();
            }

            @Override
            public IRecord bridge(long pointer, BoxRecord inputRecord) {
                bar.step(1);
                IntDList coordinate = inputRecord.get(coordinateField);
                int typeIdx = inputRecord.get(typeField);
                if (copyAllInputFields) {
                    output.setFrom(inputRecord, true);
                } else {
                    output.set(coordinateField, coordinate);
                    output.set(typeField, typeIdx);
                }

                Chromosome chromosome = sdfHeader.convertLocalChromosomeIndex2ChromosomeName(coordinate.get(0));
                int posStart = coordinate.get(1);
                int posEnd = coordinate.get(2);

                SVType svType = safeSvType(typeIdx);
                boolean insLike = svType == SVType.INS;
                Byte wholeSv = wholeTranscriptFeatureIdForSvType(svType);

                DList<GeneFeature> features = reader.collectFeaturesForStructuralVariant(
                        chromosome, insLike, posStart, posEnd, ".", ".", wholeSv);
                boolean kept = reader.emitAnnotation(features, (k, v) -> sinkGeneProperty(output, k, v));
                if (!kept) {
                    return null;
                }
                return output;
            }

            @Override
            public void release() throws IOException {
                if (reader != null) {
                    reader.close();
                }
            }
        };
    }

    private static void logCompletion(File outputFile, long totalVarNum, boolean willFilter) throws IOException {
        if (willFilter) {
            ECCTable manager = new ECCTable(outputFile);
            long retainedVarNum = manager.numOfRecords();
            KggAppRuntime.GlobalLogger.info("{} out of {} SV records retained after filtering according to gene features.", retainedVarNum, totalVarNum);
        } else {
            KggAppRuntime.GlobalLogger.info("{} SV records are annotated with gene features.", totalVarNum);
        }
    }

    private static SVType safeSvType(int typeIdx) {
        try {
            return SVType.getByIndex(typeIdx);
        } catch (RuntimeException e) {
            return SVType.UNKNOWN;
        }
    }

    /**
     * ECC {@code LOCATION@type} → {@link VarGeneFeatureType#DEL_ALL} 等；与 {@link SVType} 一一对应，避免再拼 {@code <DEL>} 等字符串。
     */
    private static Byte wholeTranscriptFeatureIdForSvType(SVType svType) {
        if (svType == null || svType == SVType.UNKNOWN) {
            return null;
        }
        String name = svType.getName();
        if ("DEL".equals(name)) {
            return VarGeneFeatureType.DEL_ALL.getFeatureID();
        }
        if ("INV".equals(name)) {
            return VarGeneFeatureType.INV_ALL.getFeatureID();
        }
        if ("CNV".equals(name) || name.startsWith("DUP")) {
            return VarGeneFeatureType.DUP_ALL.getFeatureID();
        }
        return null;
    }

    private static void sinkGeneProperty(IRecord out, String propertyKey, Object value) {
        int at = propertyKey.indexOf('@');
        if (at <= 0) {
            return;
        }
        out.set(propertyKey.substring(0, at), propertyKey.substring(at + 1), value);
    }

    private static void printGeneFeatureSummary(LongAdder[] variantsCounters, LongAdder[] fullVariantsCounters) {
        StringBuilder info = new StringBuilder();
        info.append("Gene feature summary of SV records:\n");
        double total = 0;
        for (LongAdder variantsCounter : variantsCounters) {
            total += variantsCounter.sum();
        }
        if (fullVariantsCounters != null) {
            for (LongAdder c : fullVariantsCounters) {
                total += c.sum();
            }
        }
        if (total <= 0) {
            return;
        }
        int line = 1;
        if (fullVariantsCounters != null) {
            for (int k = 0; k < fullVariantsCounters.length; k++) {
                if (fullVariantsCounters[k].sum() > 0) {
                    int fid = VarGeneFeatureType.DEL_ALL.index + k;
                    info.append(" ").append(line++).append(".")
                            .append(VarGeneFeatureType.getFeatureName(fid)).append(": ")
                            .append(fullVariantsCounters[k]).append(" (")
                            .append(String.format("%.3f", fullVariantsCounters[k].sum() / total * 100)).append("%)\n");
                }
            }
        }
        for (int j = 0; j < variantsCounters.length; j++) {
            if (variantsCounters[j].sum() > 0) {
                info.append(" ").append(line++).append(".")
                        .append(VarGeneFeatureType.getFeatureName(j)).append(": ")
                        .append(variantsCounters[j]).append(" (")
                        .append(String.format("%.3f", variantsCounters[j].sum() / total * 100)).append("%)\n");
            }
        }
        KggAppRuntime.GlobalLogger.info(info.toString());
    }
}
