package edu.sysu.pmglab.kggsv.task;

import edu.sysu.pmglab.annotation.VarGeneFeatureType;
import edu.sysu.pmglab.annotation.database.gene.IGeneFeature;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.container.list.ShortDList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.meta.ECCOptions;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.field.IFieldSchema;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.ThreadQueue;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.codec.GenotypesBox;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.text.TextRecord;
import edu.sysu.pmglab.io.text.writer.TextRecordWriter;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.SDFHeader;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.kggsv.Utility;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.Optional;
import java.util.Set;

public class OutputTSVTask implements ITask {

    /** 与 {@code GeneFeature@RefGene} 明细列顺序对齐时，按此顺序选用第一个非空的基因库 bytecode 列 */
    private static final String[] PRIMARY_GENE_FEATURE_DB_COLUMNS = {
            "GeneFeature@RefGene", "GeneFeature@GENCODE", "GeneFeature@KnownGene"
    };

    /** {@code HitGenes} / {@code HitGeneFeatures} / {@code HitGeneRegionTypes} TSV 去重后最多展示的条目数；超出则中间 {@code ...} */
    private static final int MAX_HIT_GENES_FEATURES_SHOWN = 10;
    private static final int HIT_LIST_HEAD = 5;
    private static final int HIT_LIST_TAIL = 5;

    private File outputFile;
    private File previousOutputFile;
    private final GeneralIOOptions generalIOOptions;


    public OutputTSVTask(File outputDir, GeneralIOOptions generalIOOptions, boolean makeDir) throws IOException {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }

        this.generalIOOptions = generalIOOptions;
        this.outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName());
        this.outputFile = FileUtils.changeExtension(outputFile, "tsv", "ecc");
        this.outputFile = new File(this.outputFile.getCanonicalPath()+".bgz");
    }


    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        File inputFile = context.cast("AnnotationBaseVariantSet");
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), digest());
        Optional<File> outputPathOpt =  KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> previousOutputFile = file);
        ECCTable eccTable = new ECCTable(LiveFile.of(inputFile.getCanonicalPath()));
        if (outputPathOpt.isPresent() && previousOutputFile.getCanonicalPath().equals(outputFile.getCanonicalPath()) &&
                updatedVariantSet != null && !updatedVariantSet && this.outputFile.exists()) {
            context.put("UpdatedBaseVariantSet", true);
            context.put(OutputTSVTask.class, this.outputFile);
            context.put("AnnotationBaseVariantSet", this.outputFile);
            context.put("FinalVariantNum", eccTable.numOfRecords());
            return;
        }

        //GENOTYPE@genotype
        String[] ignoredFields = new String[]{"GENOTYPE@genotype","GENOTYPE@metrics", "VCF_FIELD@info", "CSV_LOCATION@chr",
                "VCF_FIELD@id","ANNOTATION_INDEX@indexes","SOURCE@FILE_ID","SOURCE@FILE_POINTER","GeneFeature@RefGene","GeneFeature@GENCODE"};
        Set<String> ignoredFieldSet = new HashSet<>(Arrays.asList(ignoredFields));

        try {
            SDFHeader varHeader = SDFHeader.load(eccTable.getOptions());

            final IndexableSet<String> geneSymbolMap = resolveGeneSymbolMaps(eccTable, context);
            final IndexableSet<String> geneIDMap = resolveGeneIdMaps(eccTable, context);
            final IndexableSet<String> transcriptIDMap = resolveTranscriptMaps(eccTable, context);

            DList<ECCReader> readers = new ECCReader(new ECCTable(inputFile.getCanonicalPath())).part(generalIOOptions.runtimeGroup.threads);
            IFieldSchema readFields = eccTable.getFields();
            FieldSchema writeFields = new FieldSchema();
            for (FieldMeta readField : readFields) {
                if (ignoredFieldSet.contains(readField.fullName())) {
                    continue;
                }
                if (readField.fullName().equals("LOCATION@coordinate")) {
                    writeFields.addField(FieldMeta.of("SV@Chromosome", FieldType.string));
                    writeFields.addField(FieldMeta.of("SV@StartPos", FieldType.int32));
                    writeFields.addField(FieldMeta.of("SV@EndPos", FieldType.int32));
                    continue;
                }
                if (readField.fullName().equals("LOCATION@type")) {
                    writeFields.addField(FieldMeta.of("SV@Type", FieldType.string));
                    continue;
                }
                writeFields.addField(readField);
            }

            TextRecordWriter textWriter = TextRecordWriter.setOutput(outputFile)
                    .addFields(writeFields.map(FieldMeta::fullName))
                    .instance(readers.size());

            ThreadQueue threadPool = new ThreadQueue(readers.size());
            ProgressBar progressBar = new ProgressBar.Builder().setInitialMax(eccTable.numOfRecords()).
                    setBarRenderer("SV Output", "SV").start();

            for (int readerIndex = 0; readerIndex < readers.size(); readerIndex++) {
                int finalReaderIndex = readerIndex;
                threadPool.addTask((status1, context1) -> {
                    ECCReader reader = readers.get(finalReaderIndex);
                    IRecord recordRead = reader.getRecord();
                    TextRecord textRecord = textWriter.getRecord();
                    GenotypesBox genotypeDecoder = new GenotypesBox();

                    while (reader.read(recordRead)) {
                        for (FieldMeta field : readFields) {
                            if (ignoredFieldSet.contains(field.fullName())) {
                                continue;
                            }
                            if (field.fullName().equals("LOCATION@coordinate")) {
                                IntDList coordinate = recordRead.get("LOCATION@coordinate");
                                Chromosome chromosome = varHeader.convertLocalChromosomeIndex2ChromosomeName(coordinate.get(0));
                                textRecord.set("SV@Chromosome", chromosome.getName());
                                textRecord.set("SV@StartPos", coordinate.get(1));
                                textRecord.set("SV@EndPos", coordinate.get(2));
                            } else if (field.fullName().equals("LOCATION@type")) {
                                textRecord.set("SV@Type", SVType.getByIndex(recordRead.get("LOCATION@type")).getName());
                            } else {
                                Object obj = recordRead.get(field.fullName());
                                textRecord.set(field.fullName(), formatFieldForTsv(field.fullName(), obj, recordRead,
                                        geneSymbolMap, geneIDMap, transcriptIDMap, genotypeDecoder));
                            }
                        }
                        textWriter.write(finalReaderIndex, textRecord);
                        progressBar.step(1);
                    }
                    reader.close();
                    textWriter.finish(finalReaderIndex);
                });
            }
            threadPool.close();
            progressBar.close();
            textWriter.close();

            completeTaskResult.setOutputPath(this.outputFile);
            KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResult);
            context.put(OutputTSVTask.class, this.outputFile);
            context.put("UpdatedBaseVariantSet", true);
            context.put("AnnotationBaseVariantSet", this.outputFile);
            context.put("FinalVariantNum", eccTable.numOfRecords());

        } catch (RuntimeException e) {
            e.printStackTrace();
            if (outputFile.exists()) outputFile.delete();
            throw new RuntimeException(e);
        }

    }

    /**
     * 与  edu.sysu.pmglab.kggsnv.task.OutputVariants2TSVTask} 一致：GeneFeature 在 ECC 内为 bytecode 列表，
     * 直接 {@code toString()} 会呈乱码；需结合 {@code geneSymbolIDMap} 等与 {@link IGeneFeature} 解码为可读文本。
     */
    @SuppressWarnings("unchecked")
    private static IndexableSet<String> safeContextMap(Context context, String key) {
        try {
            return (IndexableSet<String>) context.cast(key);
        } catch (Throwable ignored) {
            return null;
        }
    }

    /** 优先 pipeline {@code Context}，否则从 ECC 元数据读取（与 {@link edu.sysu.pmglab.kgg.task.GeneFeatureAnnotationTask} 写入项一致）。 */
    private static IndexableSet<String> resolveGeneSymbolMaps(ECCTable eccTable, Context context) {
        IndexableSet<String> fromCtx = safeContextMap(context, "geneSymbolIDMap");
        if (fromCtx != null) {
            return fromCtx;
        }
        return optionStringSet(eccTable.getOptions(), "$GeneSymbolIDMap");
    }

    private static IndexableSet<String> resolveGeneIdMaps(ECCTable eccTable, Context context) {
        IndexableSet<String> fromCtx = safeContextMap(context, "geneIDMap");
        if (fromCtx != null) {
            return fromCtx;
        }
        return optionStringSet(eccTable.getOptions(), "$GeneIDMap");
    }

    private static IndexableSet<String> resolveTranscriptMaps(ECCTable eccTable, Context context) {
        IndexableSet<String> fromCtx = safeContextMap(context, "transcriptIDMap");
        if (fromCtx != null) {
            return fromCtx;
        }
        return optionStringSet(eccTable.getOptions(), "$TranscriptIDMap");
    }

    @SuppressWarnings("unchecked")
    private static IndexableSet<String> optionStringSet(ECCOptions options, String key) {
        if (options == null) {
            return null;
        }
        try {
            return (IndexableSet<String>) options.getValue(key);
        } catch (Throwable ignored) {
            return null;
        }
    }

    private static String formatFieldForTsv(String fullName, Object obj, IRecord record,
                                            IndexableSet<String> geneSymbMap, IndexableSet<String> geneIdMap,
                                            IndexableSet<String> transcriptIdMap, GenotypesBox genotypeDecoder) {
        if (obj == null) {
            return ".";
        }
        if ("GENOTYPE@genotype".equals(fullName)) {
            return formatGenotypeField(obj, genotypeDecoder);
        }
        if (!fullName.startsWith("GeneFeature@")) {
            return String.valueOf(obj);
        }
        if (geneSymbMap == null || geneIdMap == null || transcriptIdMap == null) {
            return ".";
        }
        String sub = fullName.substring("GeneFeature@".length());
        try {
            switch (sub) {
                case "MarkFeatureGene": {
                    int idx = asInt(obj);
                    if (idx < 0) {
                        return ".";
                    }
                    return geneSymbMap.valueOf(idx);
                }
                case "MarkGeneFeature": {
                    if (!(obj instanceof Number)) {
                        return ".";
                    }
                    int idx = ((Number) obj).intValue();
                    return VarGeneFeatureType.getFeatureName(idx);
                }
                case "HitGenes": {
                    String aligned = hitGenesFromPrimaryGeneDbBytecode(record, geneSymbMap);
                    if (!aligned.equals(".")) {
                        return aligned;
                    }
                    if (!(obj instanceof IntDList)) {
                        return ".";
                    }
                    IntDList ids = (IntDList) obj;
                    LinkedHashSet<String> uniq = new LinkedHashSet<>();
                    for (int i = 0; i < ids.size(); i++) {
                        int j = ids.get(i);
                        if (j < 0) {
                            continue;
                        }
                        uniq.add(geneSymbMap.valueOf(j));
                    }
                    return formatDedupCommaMiddleEllipsis(uniq);
                }
                case "HitGeneFeatures": {
                    String aligned = hitGeneFeaturesFromPrimaryGeneDbBytecode(record);
                    if (!aligned.equals(".")) {
                        return aligned;
                    }
                    if (!(obj instanceof ShortDList)) {
                        return ".";
                    }
                    ShortDList ids = (ShortDList) obj;
                    LinkedHashSet<String> uniq = new LinkedHashSet<>();
                    for (int i = 0; i < ids.size(); i++) {
                        int id = ids.get(i);
                        uniq.add(VarGeneFeatureType.getFeatureName(id));
                    }
                    return formatDedupCommaMiddleEllipsis(uniq);
                }
                case "HitGeneRegionTypes": {
                    String aligned = hitGeneRegionTypesFromPrimaryGeneDbBytecode(record);
                    if (!aligned.equals(".")) {
                        return aligned;
                    }
                    if (!(obj instanceof ShortDList)) {
                        return ".";
                    }
                    ShortDList ids = (ShortDList) obj;
                    LinkedHashSet<String> uniq = new LinkedHashSet<>();
                    for (int i = 0; i < ids.size(); i++) {
                        uniq.add(hitGeneRegionTypeCodeToLabel(ids.get(i)));
                    }
                    return formatDedupCommaMiddleEllipsis(uniq);
                }
                default:
                    return formatGeneFeatureDatabaseColumn(obj, geneSymbMap, geneIdMap, transcriptIdMap);
            }
        } catch (Exception e) {
            return ".";
        }
    }

    /**
     * GENOTYPE@genotype 在 ECC 中为压缩编码字节，需先解码再输出为可读字符串。
     */
    private static String formatGenotypeField(Object genotypeObj, GenotypesBox genotypeDecoder) {
        if (!(genotypeObj instanceof Bytes)) {
            return String.valueOf(genotypeObj);
        }
        try {
            IGenotypes genotypes = genotypeDecoder.decodeAndSet((Bytes) genotypeObj).get();
            if (genotypes == null || genotypes.size() == 0) {
                return ".";
            }
            boolean phased = genotypes.isPhased();
            StringBuilder sb = new StringBuilder(genotypes.size() * 4);
            for (int i = 0; i < genotypes.size(); i++) {
                if (i > 0) {
                    sb.append(',');
                }
                Genotype genotype = genotypes.get(i);
                sb.append(genotype == null ? "." : genotype.toString(phased));
            }
            return sb.length() == 0 ? "." : sb.toString();
        } catch (Throwable e) {
            return ".";
        }
    }




    @SuppressWarnings("unchecked")
    private static DList<Bytes> primaryGeneFeatureBytecode(IRecord record) {
        if (record == null) {
            return null;
        }
        for (String col : PRIMARY_GENE_FEATURE_DB_COLUMNS) {
            try {
                Object raw = record.get(col);
                if (!(raw instanceof DList)) {
                    continue;
                }
                DList<?> dl = (DList<?>) raw;
                if (dl.isEmpty() || !(dl.get(0) instanceof Bytes)) {
                    continue;
                }
                if (dl.size() % 8 != 0) {
                    continue;
                }
                return (DList<Bytes>) raw;
            } catch (Throwable ignored) {
                // 列不存在或非预期类型
            }
        }
        return null;
    }

    private static String hitGenesFromPrimaryGeneDbBytecode(IRecord record, IndexableSet<String> geneSymbMap) {
        DList<Bytes> codes = primaryGeneFeatureBytecode(record);
        if (codes == null) {
            return ".";
        }
        LinkedHashSet<String> uniq = new LinkedHashSet<>();
        for (IGeneFeature gf : IGeneFeature.instancesOf(codes)) {
            uniq.add(geneSymbMap.valueOf(gf.getGeneSymbolID()));
        }
        return formatDedupCommaMiddleEllipsis(uniq);
    }

    private static String hitGeneFeaturesFromPrimaryGeneDbBytecode(IRecord record) {
        DList<Bytes> codes = primaryGeneFeatureBytecode(record);
        if (codes == null) {
            return ".";
        }
        LinkedHashSet<String> uniq = new LinkedHashSet<>();
        for (IGeneFeature gf : IGeneFeature.instancesOf(codes)) {
            uniq.add(VarGeneFeatureType.getFeatureName(gf.getTypeID()));
        }
        return formatDedupCommaMiddleEllipsis(uniq);
    }

    /**
     * 按首次出现顺序去重；条数 ≤ {@link #MAX_HIT_GENES_FEATURES_SHOWN} 时原样逗号连接；
     * 超出时输出前 {@link #HIT_LIST_HEAD} 项、{@code ...}、后 {@link #HIT_LIST_TAIL} 项（共 10 项）。
     */
    private static String formatDedupCommaMiddleEllipsis(Collection<String> orderedUnique) {
        if (orderedUnique.isEmpty()) {
            return ".";
        }
        ArrayList<String> list = new ArrayList<>(orderedUnique);
        int n = list.size();
        if (n <= MAX_HIT_GENES_FEATURES_SHOWN) {
            return String.join(",", list);
        }
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < HIT_LIST_HEAD; i++) {
            if (i > 0) {
                sb.append(',');
            }
            sb.append(list.get(i));
        }
        sb.append(",...,");
        for (int i = n - HIT_LIST_TAIL; i < n; i++) {
            sb.append(list.get(i));
            if (i < n - 1) {
                sb.append(',');
            }
        }
        return sb.toString();
    }

    /**
     * 区域类别码经 {@link #convertFeatureTypeToRegionTypeId} 与 ECC 中 {@code convertFeatureType2RegionType} 一致；
     * TSV 输出对标签做首次出现顺序去重，并与 {@code GeneFeature@HitGenes} 等列共用条数上限与中间省略规则。
     */
    private static String hitGeneRegionTypesFromPrimaryGeneDbBytecode(IRecord record) {
        DList<Bytes> codes = primaryGeneFeatureBytecode(record);
        if (codes == null) {
            return ".";
        }
        LinkedHashSet<String> uniq = new LinkedHashSet<>();
        for (IGeneFeature gf : IGeneFeature.instancesOf(codes)) {
            short code = convertFeatureTypeToRegionTypeId(gf.getTypeID(), gf.getSecondTypeID(), gf.getSubRegionID());
            uniq.add(hitGeneRegionTypeCodeToLabel(code));
        }
        return formatDedupCommaMiddleEllipsis(uniq);
    }

    /**
     * {@code HitGeneRegionTypes} 存储的是基因亚区<strong>类别码</strong>（见
     * {@link edu.sysu.pmglab.annotation.database.GeneFeatureDatabases.GeneFeatureReader} 内注释），
     * 与 {@link VarGeneFeatureType} 的 index 不是同一套数字。
     * <p>
     * 例如 {@code 12 == 10 + 2} 表示<b>第 2 个内含子</b>（与明细串中 {@code :intron2:} 一致），
     * 切勿用 {@link VarGeneFeatureType#getFeatureName(int)} 解析该列。
     */
    static String hitGeneRegionTypeCodeToLabel(short code) {
        switch (code) {
            case 0:
                return "coding_exon";
            case 1:
                return "5UTR";
            case 2:
                return "3UTR";
            case 3:
                return "upstream";
            case 4:
                return "downstream";
            case VarGeneFeatureType.HIT_REGION_CODE_DEL_ALL:
                return VarGeneFeatureType.DEL_ALL.getFeatureName();
            case VarGeneFeatureType.HIT_REGION_CODE_INV_ALL:
                return VarGeneFeatureType.INV_ALL.getFeatureName();
            case VarGeneFeatureType.HIT_REGION_CODE_DUP_ALL:
                return VarGeneFeatureType.DUP_ALL.getFeatureName();
            default:
                if (code >= 10) {
                    return "intron" + (code - 10);
                }
                return String.valueOf((int) code);
        }
    }

    private static short convertFeatureTypeToRegionTypeId(byte featureTypeID, byte featureTypeID2, short regionID) {
        if (VarGeneFeatureType.isWholeTranscriptStructuralSv(featureTypeID)) {
            return VarGeneFeatureType.hitRegionTypeCodeForWholeTranscriptFeature(featureTypeID);
        }
        short typeID = 0;
        if (featureTypeID > 8) {
            switch (featureTypeID) {
                case 9:
                    typeID = 1;
                    break;
                case 10:
                    typeID = 2;
                    break;
                case 11:
                    typeID = (short) (10 + regionID);
                    break;
                case 12:
                    typeID = 3;
                    break;
                case 13:
                    typeID = 4;
                    break;
                case 14:
                    if (featureTypeID2 > 8) {
                        switch (featureTypeID2) {
                            case 11:
                                typeID = (short) (10 + regionID);
                                break;
                            case 12:
                                typeID = 3;
                                break;
                            case 13:
                                typeID = 4;
                                break;
                            default:
                                typeID = 0;
                                break;
                        }
                    }
                    break;
                default:
                    break;
            }
        }
        return typeID;
    }

    private static int asInt(Object obj) {
        if (obj instanceof Number) {
            return ((Number) obj).intValue();
        }
        return -1;
    }

    @SuppressWarnings("unchecked")
    private static String formatGeneFeatureDatabaseColumn(Object obj,
                                                          IndexableSet<String> geneSymbMap, IndexableSet<String> geneIdMap, IndexableSet<String> transcriptIdMap) {
        if (!(obj instanceof DList)) {
            return String.valueOf(obj);
        }
        DList<?> dl = (DList<?>) obj;
        if (dl.isEmpty()) {
            return ".";
        }
        if (!(dl.get(0) instanceof Bytes)) {
            return String.valueOf(obj);
        }
        DList<Bytes> codes = (DList<Bytes>) obj;
        if (codes.size() % 8 != 0) {
            return ".";
        }
        StringBuilder sb = new StringBuilder();
        for (IGeneFeature gf : IGeneFeature.instancesOf(codes)) {
            if (sb.length() > 0) {
                sb.append(';');
            }
            appendGeneFeatureReadable(sb, gf, geneSymbMap, geneIdMap, transcriptIdMap);
        }
        return sb.length() == 0 ? "." : sb.toString();
    }

    private static void appendGeneFeatureReadable(StringBuilder sb, IGeneFeature gf,
                                                  IndexableSet<String> geneSymbMap, IndexableSet<String> geneIdMap, IndexableSet<String> transcriptIdMap) {
        sb.append(geneSymbMap.valueOf(gf.getGeneSymbolID()));
        sb.append(':');
        if (gf.getGeneID() >= 0) {
            sb.append(geneIdMap.valueOf(gf.getGeneID()));
            sb.append(':');
        }
        sb.append(transcriptIdMap.valueOf(gf.getTranscriptID()));
        sb.append(gf.getSequencePos());
        sb.append(':');
        sb.append(gf.getExonNum());
        sb.append("Exons:");
        sb.append(VarGeneFeatureType.getFeatureName(gf.getTypeID()));
    }

    /**
     * 性能优化: 重写 processData 和 screenGenotypeForPhenotypes 的组合逻辑
     * 使用“两遍法”避免创建临时列表
     *
     * @return Object[] { double[][] X, double[] y }
     */
    private Object[] processData(double[] geno, double[][] covData, int[] paraList, boolean hasInteraction, boolean addIntercept, double[] phenotypes) {
        // 第一遍：计算有效样本数
        int validSubjects = 0;
        for (double g : geno) {
            if (!Double.isNaN(g)) {
                validSubjects++;
            }
        }

        if (validSubjects == 0) {
            return new Object[]{new double[0][0], new double[0]};
        }

        // 计算 X 矩阵的列数
        int covCols = (covData != null && covData.length > 0 && covData[0] != null) ? covData[0].length : 0;
        int interactionCols = 0;
        if (hasInteraction && covCols > 0) {
            interactionCols = (paraList == null || paraList.length == 0) ? covCols : paraList.length;
        }
        int gtyCol = 1;
        int interceptCol = addIntercept ? 1 : 0;
        int totalCols = interceptCol + gtyCol + covCols + interactionCols;

        double[][] X = new double[validSubjects][totalCols];
        double[] y = new double[validSubjects];
        int currentRow = 0;

        // 第二遍：填充矩阵
        for (int i = 0; i < geno.length; i++) {
            double gty = geno[i];
            if (Double.isNaN(gty)) {
                continue;
            }

            y[currentRow] = phenotypes[i];

            int currentCol = 0;
            if (addIntercept) {
                X[currentRow][currentCol++] = 1.0;
            }
            X[currentRow][currentCol++] = gty;

            if (covCols > 0) {
                double[] COV = covData[i];
                System.arraycopy(COV, 0, X[currentRow], currentCol, covCols);
                currentCol += covCols;

                if (hasInteraction) {
                    if (paraList == null || paraList.length == 0) {
                        for (int j = 0; j < covCols; j++) {
                            X[currentRow][currentCol++] = gty * COV[j];
                        }
                    } else {
                        for (int param : paraList) {
                            int index = param - 1;
                            if (index >= 0 && index < covCols) {
                                X[currentRow][currentCol++] = gty * COV[index];
                            }
                        }
                    }
                }
            }
            currentRow++;
        }
        return new Object[]{X, y};
    }

    //Generate values for threshold regression analysis
    private Object[] processData(double[] geno, double[][] covData, int[] paraList, boolean hasInteraction, double[] phenotypes) {
        // 第一遍：计算有效样本数
        int validSubjects = 0;
        for (double g : geno) {
            if (!Double.isNaN(g)) {
                validSubjects++;
            }
        }

        if (validSubjects == 0) {
            return new Object[]{new double[0][0], new double[0]};
        }

        // 计算 X 矩阵的列数
        int covCols = (covData != null && covData.length > 0 && covData[0] != null) ? covData[0].length : 0;
        int interactionCols = 0;
        if (hasInteraction && covCols > 0) {
            interactionCols = (paraList == null || paraList.length == 0) ? covCols : paraList.length;
        }
        int gtyCol = 1;
        //No need add the intercept explicative
        boolean addIntercept = false;
        int interceptCol = addIntercept ? 1 : 0;
        int totalCols = interceptCol + gtyCol + covCols + interactionCols;

        double[] x = new double[validSubjects];
        double[][] Z = new double[validSubjects][totalCols - 1];
        if (Z[0].length == 0) {
            Z = null;
        }
        double[] y = new double[validSubjects];
        int currentRow = 0;

        // 第二遍：填充矩阵
        for (int i = 0; i < geno.length; i++) {
            double gty = geno[i];
            if (Double.isNaN(gty)) {
                continue;
            }

            y[currentRow] = phenotypes[i];

            int currentCol = 0;
            if (addIntercept) {
                Z[currentRow][currentCol++] = 1.0;
            }
            x[currentRow] = gty;

            if (covCols > 0) {
                double[] COV = covData[i];
                System.arraycopy(COV, 0, Z[currentRow], currentCol, covCols);
                currentCol += covCols;

                if (hasInteraction) {
                    if (paraList == null || paraList.length == 0) {
                        for (int j = 0; j < covCols; j++) {
                            Z[currentRow][currentCol++] = gty * COV[j];
                        }
                    } else {
                        for (int param : paraList) {
                            int index = param - 1;
                            if (index >= 0 && index < covCols) {
                                Z[currentRow][currentCol++] = gty * COV[index];
                            }
                        }
                    }
                }
            }
            currentRow++;
        }
        return new Object[]{x, y, Z};
    }


    private double[][] jointInteractiveGTY(double[] geno, double[][] covData, int[] paraList) {
        if (covData == null || covData.length == 0 || covData[0] == null || covData[0].length == 0) {
            // 没有协变量，无法计算交互项
            return new double[][]{geno};
        }

        int n = geno.length;
        int interactionCount = (paraList != null && paraList.length > 0) ? paraList.length : covData[0].length;
        double[][] newGty = new double[1 + interactionCount][n];
        System.arraycopy(geno, 0, newGty[0], 0, n);

        for (int i = 0; i < n; i++) {
            double gty = geno[i];
            double[] COV = covData[i];
            if (Double.isNaN(gty)) {
                for (int j = 0; j < interactionCount; j++) {
                    newGty[j + 1][i] = Double.NaN;
                }
                continue;
            }

            if (paraList == null || paraList.length == 0) {
                for (int j = 0; j < COV.length; j++) {
                    newGty[j + 1][i] = gty * COV[j];
                }
            } else {
                for (int j = 0; j < paraList.length; j++) {
                    int covIndex = paraList[j] - 1;
                    if (covIndex >= 0 && covIndex < COV.length) {
                        newGty[j + 1][i] = gty * COV[covIndex];
                    } else {
                        newGty[j + 1][i] = Double.NaN; // 或者抛出错误，表示参数无效
                    }
                }
            }
        }
        return newGty;
    }

    // digest() 方法保持不变
    private String digest() {
        StringBuilder sb = new StringBuilder();
        sb.append(GlobalPedIndividuals.getPhenotypeNames()).append("|");
        sb.append(GlobalPedIndividuals.getCovariableNames()).append("|");
        return ITrack.digest(sb.toString());
    }
}