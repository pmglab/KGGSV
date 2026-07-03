package edu.sysu.pmglab.annotation.database;

import edu.sysu.pmglab.annotation.GeneFeature;
import edu.sysu.pmglab.annotation.Transcript;
import edu.sysu.pmglab.annotation.VarGeneFeatureType;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.container.list.ShortDList;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldGroupMeta;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.toolkit.annotator.Database;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import gnu.trove.set.TIntSet;

import java.io.IOException;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.atomic.LongAdder;
import java.util.function.BiConsumer;

public class GeneFeatureDatabases extends Database<GeneFeature, Variant> {
    final FieldGroupMeta FIELDS = new FieldGroupMeta("GeneFeature")
            .addField("MarkFeatureGene", FieldType.varInt32)
            .addField("MarkGeneFeature", FieldType.varInt32)
            .addField("HitGenes", FieldType.int32List)
            .addField("HitGeneRegionTypes", FieldType.int16List)
            .addField("HitGeneFeatures", FieldType.int16List);
    final TIntSet selectedFeatureSet;
    int upstreamDis = 1000;
    int downstreamDis = 1000;
    int splicingDis = 2;
    IndexableSet<String> geneSymbMap;
    IndexableSet<String> geneIDMap;
    IndexableSet<String> transcriptIDMap;
    TIntSet canonicalTranscriptIDSet;
    DList<String> databaseNames;
    DList<Map<Chromosome, IntIntervalTree<Transcript>>> chromTranscriptTreeMaps;
    Set<String> excludedGenes;
    Set<String> geneRetained;
    /**
     * feature id ∈ [0, {@link VarGeneFeatureType#UNKNOWN}]
     */
    LongAdder[] variantsCounters;
    /**
     * feature id &lt; 0（如 {@link VarGeneFeatureType#DEL_ALL}…{@link VarGeneFeatureType#DUP_ALL}）；可为 {@code null} 表示不统计
     */
    LongAdder[] fullVariantsCounters;

    public GeneFeatureDatabases(TIntSet selectedFeatureSet, Set<String> excludedGenes, Set<String> geneRetained, LongAdder[] variantsCounters) {
        this(selectedFeatureSet, excludedGenes, geneRetained, variantsCounters, null);
    }

    public GeneFeatureDatabases(TIntSet selectedFeatureSet, Set<String> excludedGenes, Set<String> geneRetained,
                                LongAdder[] variantsCounters, LongAdder[] fullVariantsCounters) {
        this.selectedFeatureSet = selectedFeatureSet;
        this.excludedGenes = excludedGenes;
        this.geneRetained = geneRetained;
        this.variantsCounters = variantsCounters;
        this.fullVariantsCounters = fullVariantsCounters;

        databaseNames = DList.init(1);
        chromTranscriptTreeMaps = DList.init(1);
    }

    public void setDises(int upstreamDis, int downstreamDis, int splicingDis) {
        this.upstreamDis = upstreamDis;
        this.downstreamDis = downstreamDis;
        this.splicingDis = splicingDis;
    }

    public void setIndexes(IndexableSet<String> geneSymbMap, IndexableSet<String> geneIDMap,
                           IndexableSet<String> transcriptIDMap, TIntSet canonicalTranscriptIDSet) {
        this.geneSymbMap = geneSymbMap;
        this.geneIDMap = geneIDMap;
        this.transcriptIDMap = transcriptIDMap;
        this.canonicalTranscriptIDSet = canonicalTranscriptIDSet;
    }


    public GeneFeatureDatabases add(String databaseName, Map<Chromosome, IntIntervalTree<Transcript>> chromTranscriptTreeMap) {
        FIELDS.addField("GeneFeature", databaseName, FieldType.bytecodeList);
        databaseNames.add(databaseName);
        chromTranscriptTreeMaps.add(chromTranscriptTreeMap);
        return this;
    }

    public void loadDefaultDatabases(DatabaseDescription[] defaultDatabases) throws IOException {
        if (defaultDatabases == null) {
            KggAppRuntime.GlobalLogger.info("No default databases found.");
            return;
        }
        for (DatabaseDescription databaseDescription : defaultDatabases) {
            String standDatabaseName = databaseDescription.name;
            if (standDatabaseName == null || standDatabaseName.trim().isEmpty()) {
                standDatabaseName = "customized";
            }
            LiveFile databaseSourceFile = databaseDescription.getPath();
            Map<Chromosome, IntIntervalTree<Transcript>> transcriptTreeMap = GeneFeatureDBUtility.loadRefGeneSeqs(standDatabaseName, databaseSourceFile,
                    geneSymbMap, geneIDMap, transcriptIDMap, upstreamDis, downstreamDis);
            add(standDatabaseName, transcriptTreeMap);
        }

    }

    @Override
    public GeneFeatureReader instance() throws IOException {
        return new GeneFeatureReader(this);
    }

    @Override
    public boolean annotate(DList<GeneFeature> resources, long pointer, Variant target) {
        return super.annotate(resources, pointer, target);
    }

    @Override
    public FieldCollection getFields() {
        return FIELDS;
    }

    public static class GeneFeatureReader extends Reader<GeneFeature, Variant, GeneFeatureDatabases> {
        // 常量：字段名前缀
        private static final String FIELD_PREFIX = "GeneFeature@";
        final boolean needExcludeGenes;
        final boolean needRetainGenes;
        final IntDList hitGeneIDs = IntDList.init();
        final ShortDList hitGeneRegionIDs = ShortDList.init();
        final ShortDList hitGeneFeatureIDs = ShortDList.init();
        // ThreadLocal 对象池：减少对象创建和GC压力
        private final DList<GeneFeature> featureList = DList.init();
        private final DList<Transcript> transcriptOverlap = DList.init();
        String[] databaseNames;
        // 缓存字段名，避免重复字符串拼接
        String[] fieldNames;
        int geneFeatureDatabasesNum;
        int splicingDis;
        TIntSet selectedFeatureSet;
        Set<String> excludedGenes;
        Set<String> retainedGenes;
        LongAdder[] variantsCounters;
        LongAdder[] fullVariantsCounters;
        Map<Chromosome, IntIntervalTree<Transcript>>[] chromTranscriptTreeMaps;
        boolean containIntergenic;
        boolean includeExonic = false;
        DList<Bytes>[] featureCaches;
        IndexableSet<String> transcriptIDMap;
        IndexableSet<String> geneSymbMap;

        public GeneFeatureReader(GeneFeatureDatabases database) {
            super(database);
            this.geneFeatureDatabasesNum = database.databaseNames.size();
            this.databaseNames = database.databaseNames.toArray(new String[0]);
            // 预计算字段名，避免重复字符串拼接
            this.fieldNames = new String[geneFeatureDatabasesNum];
            for (int i = 0; i < geneFeatureDatabasesNum; i++) {
                this.fieldNames[i] = FIELD_PREFIX + databaseNames[i];
            }
            this.excludedGenes = database.excludedGenes;
            this.retainedGenes = database.geneRetained;
            this.selectedFeatureSet = database.selectedFeatureSet;
            this.splicingDis = database.splicingDis;
            this.variantsCounters = database.variantsCounters;
            this.fullVariantsCounters = database.fullVariantsCounters;
            this.chromTranscriptTreeMaps = database.chromTranscriptTreeMaps.toArray(new Map[0]);
            featureCaches = new DList[geneFeatureDatabasesNum];
            for (int i = 0; i < geneFeatureDatabasesNum; i++) {
                featureCaches[i] = DList.init();
            }
            //when selectedFeatureSet is empty, it means INTERGENIC will be considered
            containIntergenic = selectedFeatureSet.isEmpty();
            if (!selectedFeatureSet.isEmpty()) {
                containIntergenic = selectedFeatureSet.contains(VarGeneFeatureType.INTERGENIC.index);
                byte[] detailedExonFeatures = VarGeneFeatureType.getExonicIDs();
                //this is a special consideration for exonic variants for annotCrudeVarGeneFeature
                for (int detailedExonFeature : detailedExonFeatures) {
                    if (selectedFeatureSet.contains(detailedExonFeature)) {
                        includeExonic = true;
                        break;
                    }
                }
            }
            needExcludeGenes = excludedGenes != null && !excludedGenes.isEmpty();
            needRetainGenes = retainedGenes != null && !retainedGenes.isEmpty();
            this.transcriptIDMap=database.transcriptIDMap;
            this.geneSymbMap=database.geneSymbMap;
        }

        @Override
        public DList<GeneFeature> find(long pointer, Variant variant) {
            // 使用 ThreadLocal 对象池，减少对象创建和GC压力
            featureList.clear();

            int pos = variant.getPosition();
            int extLen = calculateExtensionLength(variant);

            // 遍历每一个数据库
            for (int i = 0; i < geneFeatureDatabasesNum; i++) {
                IntIntervalTree<Transcript> chromosomeIntervalTree = chromTranscriptTreeMaps[i].get(variant.getChromosome());
                if (chromosomeIntervalTree == null) {
                    //sometimes some database has no Mitochondrial
                    continue;
                }

                transcriptOverlap.clear();
                chromosomeIntervalTree.getOverlapsTo(pos, pos + extLen, transcriptOverlap);
                if (transcriptOverlap.isEmpty()) {
                    continue;
                }

                processTranscripts(variant, transcriptOverlap, featureList, i);
            }

            return featureList;
        }

        /**
         * 计算变体的扩展长度（用于区间查询）
         */
        private int calculateExtensionLength(Variant variant) {
            int extLen = 0;
            int refAlleleLen = variant.alleleOfIndex(0).length();
            int sizeA = variant.numOfAlleles();
            for (int i = 1; i < sizeA; i++) {
                int len = Math.abs(variant.alleleOfIndex(i).length() - refAlleleLen);
                if (extLen < len) {
                    extLen = len;
                }
            }
            return extLen;
        }

        /**
         * 处理重叠的转录本，提取基因特征
         */
        private void processTranscripts(Variant variant, DList<Transcript> transcriptOverlap,
                                        DList<GeneFeature> featureListAll, int dbIndex) {
            String chromosomeName = variant.getChromosome().getName();
            for (Transcript transcript : transcriptOverlap) {
                // 基因过滤检查
                if (shouldSkipTranscript(transcript)) {
                    continue;
                }

                DList<GeneFeature> gfs = transcript.findFeatureSV(chromosomeName, variant,
                        true, splicingDis, selectedFeatureSet, includeExonic, null);
                if (gfs == null) {
                    //when all features are excluded
                    continue;
                }
                // 设置数据库ID
                for (GeneFeature gf : gfs) {
                    gf.dbID = (short) dbIndex;
                }
                featureListAll.addAll(gfs);
            }
        }

        /**
         * 检查是否应该跳过该转录本（基于基因过滤规则）
         */
        private boolean shouldSkipTranscript(Transcript transcript) {
            if (needExcludeGenes && excludedGenes.contains(transcript.getGeneSymb())) {
                return true;
            }
            if (needRetainGenes && !retainedGenes.contains(transcript.getGeneSymb())) {
                return true;
            }
            return false;
        }

        /**
         * 将 {@link VarGeneFeatureType} 与亚区信息压成<strong>单列短整型</strong>，用于 {@code HitGeneRegionTypes}。
         * <p><b>注意：这些数值不是 {@link VarGeneFeatureType} 的 index</b>。例如 {@code 12} 表示
         * {@code 10 + 2} 即<b>第 2 个内含子</b>（intron2），而不是 {@code UPSTREAM}（其 feature index 也是 12）。
         * <ul>
         *   <li>0 — 编码外显子 / 广义编码区</li>
         *   <li>1 — 5'UTR</li>
         *   <li>2 — 3'UTR</li>
         *   <li>3 — 基因上游</li>
         *   <li>4 — 基因下游</li>
         *   <li>5 / 6 / 7 — 全转录本结构变异粗类型（{@link VarGeneFeatureType#DEL_ALL} / {@link VarGeneFeatureType#INV_ALL} / {@link VarGeneFeatureType#DUP_ALL}），与 {@code HitGeneFeatures} 中 {@code del_all} 等一致；固定占用 5–7，与内含子个数无关（内含子仍为 {@code 10+k}）</li>
         *   <li>{@code 10 + k}（k≥1）— 第 k 个内含子（intron{@code k}），因内含子可能很长而单独编码</li>
         * </ul>
         */
        private short convertFeatureType2RegionType(byte featureTypeID, byte featureTypeID2, int regionID) {
            //•	codingExon: 0
//            •	utr5: 1
//            •	utr3: 2
//            •	upstream:3
//            •	downstream: 4
//            •	wholeTranscriptSv: 5/6/7 (DEL_ALL/INV_ALL/DUP_ALL)
//            •	intronXRegions:10+X(from 1) because  an intron is usually vary long
            if (VarGeneFeatureType.isWholeTranscriptStructuralSv(featureTypeID)) {
                return VarGeneFeatureType.hitRegionTypeCodeForWholeTranscriptFeature(featureTypeID);
            }
            short typeID = 0;
            if (featureTypeID > 8) {
                switch (featureTypeID) {
                    case 9:
                        // utr5Points: 1
                        typeID = 1;
                        break;
                    case 10:
// utr3Points: 3
                        typeID = 2;
                        break;
                    case 11:
//Intronic
                        typeID = (short) (10 + regionID);
                        break;
                    case 12:
// upstreamPoints:0
                        typeID = 3;
                        break;
                    case 13:
//  downStreamPoints: 4
                        typeID = 4;
                        break;
                    case 14:
//  ncRNA
                        if (featureTypeID2 > 8) {
                            switch (featureTypeID2) {
                                case 11:
//Intronic
                                    typeID = (short) (10 + regionID);
                                    break;
                                case 12:
// upstreamPoints:0
                                    typeID = 3;
                                    break;
                                case 13:
//  downStreamPoints: 4
                                    typeID = 4;
                                    break;
                                default:
                                    throw new IllegalStateException("Unexpected value: " + featureTypeID2);
                            }
                        }
                        break;
                }
            }
            return typeID;
        }


        /**
         * 结构变异：在参考序列 [posStart, posEnd] 上与转录本求交；跨多个外显子/内含子或涉及多个转录本时，
         * {@link Transcript#findCrudeFeatureSV} 会返回多条 {@link GeneFeature}。
         * <p>
         * {@code explicitWholeTranscriptType} 建议由调用方直接传入 {@link edu.sysu.pmglab.annotation.VarGeneFeatureType#DEL_ALL} 等
         * （见 {@link edu.sysu.pmglab.annotation.VarGeneFeatureType#isWholeTranscriptStructuralSv(byte)}），高效标明全转录本 SV 类别；
         * 为 {@code null} 时仍可仅靠 {@code svRef}/{@code svAlt}（如 VCF {@code <DEL>}）由 {@link Transcript#findCrudeFeatureSV} 推断。
         * {@code svRef}/{@code svAlt} 在非全转录本路径下仍用于外显子/内含子等 HGVS 片段拼接。
         * <p>
         * {@code insertionBreakpointStyle} 为 true 时（如 INS）将空区间扩展为 {@code [q1, q1+1]}，仅用于与转录本区间树求交。
         */
        public DList<GeneFeature> collectFeaturesForStructuralVariant(Chromosome chromosome, boolean insertionBreakpointStyle,
                                                                      int posStart, int posEnd, String svRef, String svAlt,
                                                                      Byte explicitWholeTranscriptType) {
            DList<GeneFeature> featureListAll = DList.init();
            String ref = svRef == null || svRef.isEmpty() ? "." : svRef;
            String alt = svAlt == null || svAlt.isEmpty() ? "." : svAlt;
            int q1 = Math.min(posStart, posEnd);
            int q2 = Math.max(posStart, posEnd);
            if (insertionBreakpointStyle && q2 <= q1) {
                q2 = q1 + 1;
            }
            for (int dbIndex = 0; dbIndex < geneFeatureDatabasesNum; dbIndex++) {
                IntIntervalTree<Transcript> tree = chromTranscriptTreeMaps[dbIndex].get(chromosome);
                if (tree == null) {
                    continue;
                }
                transcriptOverlap.clear();
                tree.getOverlapsTo(q1, q2, transcriptOverlap);
                for (Transcript transcript : transcriptOverlap) {
                    if (shouldSkipTranscript(transcript)) {
                        continue;
                    }
                    DList<GeneFeature> gfs = transcript.findCrudeFeatureSV(q1, q2, splicingDis, ref, alt, selectedFeatureSet, includeExonic,
                            explicitWholeTranscriptType);
                    if (gfs == null || gfs.isEmpty()) {
                        continue;
                    }
                    for (GeneFeature gf : gfs) {
                        gf.dbID = (short) dbIndex;
                        featureListAll.add(gf);
                    }
                }
            }
            return featureListAll;
        }

        /**
         * 将已收集的 {@link GeneFeature} 列表写入目标（SNV 的 {@link Variant#setProperty} 或 SV ECC 的 {@code IRecord#set}）。
         *
         * @return false 表示无注释且未包含基因间区保留策略，应对记录做过滤（与 {@link #annotate} 一致）
         */
        public boolean emitAnnotation(DList<GeneFeature> featureListAll, BiConsumer<String, Object> propertySink) {
            int smallestFeatureID;
            if (featureListAll != null && !featureListAll.isEmpty()) {
                featureListAll.sort(GeneFeature::compareTo);
                smallestFeatureID = (featureListAll.get(0).getTypeID());
                incrementVariantsCounter((byte) smallestFeatureID);

                propertySink.accept(FIELD_PREFIX + "MarkFeatureGene", featureListAll.get(0).getGeneSymbolID());
                propertySink.accept(FIELD_PREFIX + "MarkGeneFeature", smallestFeatureID);
                hitGeneIDs.clear();
                hitGeneRegionIDs.clear();
                hitGeneFeatureIDs.clear();
                int size = featureListAll.size();
                for (int i = 0; i < geneFeatureDatabasesNum; i++) {
                    featureCaches[i].clear();
                }
                // 与各库 GeneFeature@* bytecode 条数一一对应：每条命中都写入 Hit*，不按基因符号去重
                // （去重会导致 RefGene 等多条明细仅对应一条 HitGeneFeatures）
                for (int i = 0; i < size; i++) {
                    GeneFeature geneFeature = featureListAll.get(i);
                    hitGeneIDs.add(geneFeature.getGeneSymbolID());
                    hitGeneFeatureIDs.add(geneFeature.getTypeID());
                    hitGeneRegionIDs.add(convertFeatureType2RegionType(geneFeature.getTypeID(), geneFeature.getSecondTypeID(), geneFeature.getSubRegionID()));
                    featureCaches[geneFeature.dbID].addAll(geneFeature.encode());
                }

                for (int i = 0; i < geneFeatureDatabasesNum; i++) {
                    if (featureCaches[i].isEmpty()) {
                        propertySink.accept(fieldNames[i], DList.EMPTY());
                    } else {
                        propertySink.accept(fieldNames[i], featureCaches[i]);
                    }
                }
                propertySink.accept(FIELD_PREFIX + "HitGenes", hitGeneIDs);
                propertySink.accept(FIELD_PREFIX + "HitGeneRegionTypes", hitGeneRegionIDs);
                propertySink.accept(FIELD_PREFIX + "HitGeneFeatures", hitGeneFeatureIDs);
                return true;
            } else {
                if (containIntergenic) {
                    smallestFeatureID = VarGeneFeatureType.INTERGENIC.index;
                    propertySink.accept(FIELD_PREFIX + "MarkFeatureGene", -1);
                    propertySink.accept(FIELD_PREFIX + "MarkGeneFeature", smallestFeatureID);
                    propertySink.accept(FIELD_PREFIX + "HitGenes", IntDList.init());
                    propertySink.accept(FIELD_PREFIX + "HitGeneRegionTypes", ShortDList.init());
                    propertySink.accept(FIELD_PREFIX + "HitGeneFeatures", ShortDList.init());

                    for (int i = 0; i < geneFeatureDatabasesNum; i++) {
                        propertySink.accept(fieldNames[i], DList.EMPTY());
                    }
                    incrementVariantsCounter((byte) smallestFeatureID);
                    return true;
                }
                return false;
            }
        }

        /**
         * id&lt;0 → {@link #fullVariantsCounters}；否则 → {@link #variantsCounters}[id]
         */
        private void incrementVariantsCounter(byte featureId) {
            if (featureId < 0) {
                if (fullVariantsCounters == null || fullVariantsCounters.length == 0) {
                    return;
                }
                int idx = VarGeneFeatureType.fullVariantsCounterIndex(featureId);
                if (idx >= 0 && idx < fullVariantsCounters.length) {
                    fullVariantsCounters[idx].increment();
                }
                return;
            }
            if (featureId >= variantsCounters.length) {
                throw new ArrayIndexOutOfBoundsException(
                        "variantsCounters length " + variantsCounters.length + ", featureId " + featureId);
            }
            variantsCounters[featureId].increment();
        }

        @Override
        public boolean annotate(long pointer, Variant variant) throws IOException {
            DList<GeneFeature> featureListAll = this.find(pointer, variant);
            if (featureListAll == null) {
                featureListAll = DList.init();
            }

            return emitAnnotation(featureListAll, variant::setProperty);
        }

        @Override
        public void close() throws IOException {
            super.close();
        }
    }
}
