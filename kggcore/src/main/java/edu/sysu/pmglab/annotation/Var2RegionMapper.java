package edu.sysu.pmglab.annotation;

import edu.sysu.pmglab.kgg.KggAppRuntime;
import cern.colt.list.DoubleArrayList;
import cern.jet.stat.Descriptive;
import edu.sysu.pmglab.analysis.CalcRegionSet;
import edu.sysu.pmglab.analysis.GenomeRegion;
import edu.sysu.pmglab.annotation.database.gene.IGeneFeature;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;

import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.FloatDList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.LongDList;
import edu.sysu.pmglab.container.rangelist.Int64RangeList;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.ThreadQueue;
import edu.sysu.pmglab.gecc.VariantReader;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.genotype.GenotypeModel;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.text.TextRecord;
import edu.sysu.pmglab.io.text.reader.IHeaderParser;
import edu.sysu.pmglab.io.text.reader.TextRecordReader;
import edu.sysu.pmglab.kgg.io.OrderSeparator;
import edu.sysu.pmglab.kgg.io.SourceGtyInputOption;
import edu.sysu.pmglab.kgg.setting.GeneSetAssocSetting;
import edu.sysu.pmglab.kgg.setting.InteractionSetting;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.stat.DynamicScanWindows;
import gnu.trove.iterator.TLongIterator;
import gnu.trove.map.TIntObjectMap;
import gnu.trove.map.TObjectFloatMap;
import gnu.trove.map.hash.THashMap;
import gnu.trove.set.TIntSet;
import gnu.trove.set.hash.TIntHashSet;
import org.rosuda.REngine.REXPMismatchException;
import org.rosuda.REngine.REngineException;
import org.rosuda.REngine.Rserve.RConnection;

import java.io.*;
import java.net.InetSocketAddress;
import java.util.*;
import java.util.concurrent.BlockingQueue;
import java.util.concurrent.LinkedBlockingQueue;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

public class Var2RegionMapper {

    /**
     * 基因组区间
     */
    static DList<GenomeRegion> baseRegions;
    DList<CalcRegionSet> calcRegionSetList;
    static Map<String, GenomeRegion> labelRegionMap;
    /**
     * 独立与非独立特征
     */
    TIntSet responseGeneFeature;
    Set<Integer> explanatoryGeneFeature;
    //for debugging  only
    IndexableSet<String> geneSymbolMap;


    public void setResponseGeneFeature(TIntSet responseGeneFeature) {
        this.responseGeneFeature = responseGeneFeature;
    }

    public void setGeneSymbolMap(IndexableSet<String> geneSymbolMap) {
        this.geneSymbolMap = geneSymbolMap;
    }

    public void setExplanatoryGeneFeature(Set<Integer> explanatoryGeneFeature) {
        this.explanatoryGeneFeature = explanatoryGeneFeature;
    }

    public void cleanAllGeneRegions() {
        if (baseRegions != null) {
            baseRegions.clear();
            labelRegionMap.clear();
        }
    }

    public DList<GenomeRegion> getBaseRegions() {
        return baseRegions;
    }

    public void setBaseRegions(DList<GenomeRegion> baseRegions) {
        this.baseRegions = baseRegions;
    }

    public Set<Integer> getExplanatoryGeneFeature() {
        return explanatoryGeneFeature;
    }


    private static class VariantScoreStandardizeThread implements ITask {
        GenomeRegion gr;
        DoubleArrayList globalScores;
        double globalScoreSize;

        public VariantScoreStandardizeThread(DoubleArrayList globalScores) {
            this.globalScores = globalScores;
            this.globalScoreSize = globalScores.size();
        }

        public void setGeneRegion(GenomeRegion gr) {
            this.gr = gr;
        }

        public void execute(Status status, Context context) throws Exception, Error {
            float score;
            int index;
            TObjectFloatMap<String> mutCountScoresMap = gr.getCaseIDMutMaxScoreMap();
            if (mutCountScoresMap != null) {
                mutCountScoresMap.forEachEntry((key, value) -> {
                    if (!Float.isNaN(value)) {
                        int index1 = globalScores.binarySearch(value);
                        if (index1 < 0) {
                            index1 = -index1 - 1;
                        }
                        while (globalScores.getQuick(index1) == value) {
                            index1--;
                            if (index1 < 0) {
                                index1 = 0;
                                break;
                            }
                        }
                        float score1 = (float) (index1 / globalScoreSize);
                        mutCountScoresMap.put(key, score1);
                    }
                    return true;
                });
                FloatDList uniqueScores = gr.getMutUniqueScoreCase();
                if (uniqueScores != null) {
                    int size = uniqueScores.size();
                    for (int i = 0; i < size; i++) {
                        score = uniqueScores.get(i);
                        if (!Float.isNaN(score)) {
                            index = globalScores.binarySearch(score);
                            if (index < 0) {
                                index = -index - 1;
                            }
                            while (globalScores.getQuick(index) == score) {
                                index--;
                                if (index < 0) {
                                    index = 0;
                                    break;
                                }
                            }
                            score = (float) (index / globalScoreSize);
                            uniqueScores.set(i, score);
                        }
                    }
//                    standardize the average value
                    gr.calcMidMutScoreCase();
                }
            }


            TObjectFloatMap<String> controlMutCountScoresMap = gr.getControlIDMutMaxScoreMap();
            if (controlMutCountScoresMap != null) {
                controlMutCountScoresMap.forEachEntry((key, value) -> {
                    if (!Float.isNaN(value)) {
                        int index2 = globalScores.binarySearch(value);
                        if (index2 < 0) {
                            index2 = -index2 - 1;
                        }
                        while (globalScores.getQuick(index2) == value) {
                            index2--;
                            if (index2 < 0) {
                                index2 = 0;
                                break;
                            }
                        }
                        float score2 = (float) (index2 / globalScoreSize);
                        controlMutCountScoresMap.put(key, score2);
                    }
                    return true;
                });

                FloatDList uniqueScores = gr.getMutUniqueScoreControl();
                if (uniqueScores != null) {
                    int size = uniqueScores.size();
                    for (int i = 0; i < size; i++) {
                        score = uniqueScores.get(i);
                        if (!Float.isNaN(score)) {
                            index = globalScores.binarySearch(score);
                            if (index < 0) {
                                index = -index - 1;
                            }
                            while (globalScores.getQuick(index) == score) {
                                index--;
                                if (index < 0) {
                                    index = 0;
                                    break;
                                }
                            }
                            score = (float) (index / globalScoreSize);
                            uniqueScores.set(i, score);
                        }
                    }
//                    standardize the average valueOf
                    gr.calcMidMutScoreControl();
                }
            }

            FloatDList mutCountScoreListRef = gr.getMutCountScoreListRef();
            if (mutCountScoreListRef != null) {
                for (int i = 0; i < mutCountScoreListRef.size() / 2; i++) {
                    score = mutCountScoreListRef.get(i + i + 1);
                    if (!Float.isNaN(score)) {
                        index = globalScores.binarySearch(score);
                        if (index < 0) {
                            index = -index - 1;
                        }
                        while (globalScores.getQuick(index) == score) {
                            index--;
                            if (index < 0) {
                                index = 0;
                                break;
                            }
                        }
                        score = (float) (index / globalScoreSize);
                        mutCountScoreListRef.set(i + i + 1, score);
                    }
                }
                gr.calcMidScoreRef();
            }
        }
    }


    public void standardizeVariantScoresWithThread(int threadNum) {
        DoubleArrayList scores = new DoubleArrayList();
        int size;
        float max = Float.MIN_VALUE, min = Float.MAX_VALUE, score;
        for (GenomeRegion gr : baseRegions) {
            float[] mutCountScore = gr.getMutMaxScoreCase();
            size = mutCountScore.length;
            for (int i = 0; i < size; i++) {
                score = mutCountScore[i];
                if (!Float.isNaN(score)) {
                    if (min > score) {
                        min = score;
                    } else if (max < score) {
                        max = score;
                    }
                    scores.add(score);
                }
            }
        }

        scores.quickSort();
        ThreadQueue threadPool = new ThreadQueue(threadNum);
        for (GenomeRegion gr : baseRegions) {
            VariantScoreStandardizeThread variantScoreStandardizeThread = new VariantScoreStandardizeThread(scores);
            variantScoreStandardizeThread.setGeneRegion(gr);
            threadPool.addTask(variantScoreStandardizeThread);
        }
        threadPool.close();
        KggAppRuntime.GlobalLogger.info("Scores of genes are standardized!");
    }

    public void newStandardizeVariantScoresWithThread(int threadNum) {
//        DoubleArrayList scores = new DoubleArrayList();
        int size;
        float score;

        Set<Float> uniqueScoresSet = new HashSet<>();

        for (GenomeRegion gr : baseRegions) {
            FloatDList mutCountScore = gr.getMutUniqueScoreCase();
//            float[] controlCountScore = gr.getMutMaxScoreControl();
            FloatDList controlCountScore = gr.getMutUniqueScoreControl();

            size = mutCountScore.size();
            for (int i = 0; i < size; i++) {
                score = mutCountScore.get(i);
                if (!Float.isNaN(score)) {
//                    scores.add(score);
                    uniqueScoresSet.add(score);
                }
            }

            size = controlCountScore.size();
            for (int i = 0; i < size; i++) {
                score = controlCountScore.get(i);
                if (!Float.isNaN(score)) {
//                    scores.add(score);
                    uniqueScoresSet.add(score);
                }
            }
        }

        DoubleArrayList scores = new DoubleArrayList();
        for (Float aFloat : uniqueScoresSet) {
            scores.add(aFloat);
        }
        scores.quickSort();
        ThreadQueue threadPool = new ThreadQueue(threadNum);
        for (GenomeRegion gr : baseRegions) {
            VariantScoreStandardizeThread variantScoreStandardizeThread = new VariantScoreStandardizeThread(scores);
            variantScoreStandardizeThread.setGeneRegion(gr);
            threadPool.addTask(variantScoreStandardizeThread);
        }
        threadPool.close();
        KggAppRuntime.GlobalLogger.info("Scores of genes are standardized!");
    }


    public void newStandardizeVariantScoresWithThread0(int threadNum) {
        DoubleArrayList scores = new DoubleArrayList();
        int size;
        float max = Float.MIN_VALUE, min = Float.MAX_VALUE, score;
        for (GenomeRegion gr : baseRegions) {
            float[] mutCountScore = gr.getMutMaxScoreCase();
            float[] controlCountScore = gr.getMutMaxScoreControl();

            size = mutCountScore.length;
            for (int i = 0; i < size; i++) {
                score = mutCountScore[i];
                if (!Float.isNaN(score)) {
                    if (min > score) {
                        min = score;
                    } else if (max < score) {
                        max = score;
                    }
                    scores.add(score);
                }
            }

            size = controlCountScore.length;
            for (int i = 0; i < size; i++) {
                score = controlCountScore[i];
                if (!Float.isNaN(score)) {
                    if (min > score) {
                        min = score;
                    } else if (max < score) {
                        max = score;
                    }
                    scores.add(score);
                }
            }
        }

        scores.quickSort();
        ThreadQueue threadPool = new ThreadQueue(threadNum);
        for (GenomeRegion gr : baseRegions) {
            VariantScoreStandardizeThread variantScoreStandardizeThread = new VariantScoreStandardizeThread(scores);
            variantScoreStandardizeThread.setGeneRegion(gr);
            threadPool.addTask(variantScoreStandardizeThread);
        }
        threadPool.close();
        KggAppRuntime.GlobalLogger.info("Scores of genes are standardized!");
    }


    public void standardizeVariantScoresWithThread(int threadNum, String[] fieldNames) throws Exception {
        DoubleArrayList scores = new DoubleArrayList();
        int size;
        float max = Float.MIN_VALUE, min = Float.MAX_VALUE, score;
        for (GenomeRegion gr : baseRegions) {
            for (String field : fieldNames) {
                FloatDList mutCountScore = GenomeRegion.getFloatDListValue(gr, field);
                size = mutCountScore.size() / 2;
                for (int i = 0; i < size; i++) {
                    score = mutCountScore.get(i + i + 1);
                    if (!Float.isNaN(score)) {
                        if (min > score) {
                            min = score;
                        } else if (max < score) {
                            max = score;
                        }
                        scores.add(score);
                    }
                }
            }
        }

        scores.quickSort();
        ThreadQueue threadPool = new ThreadQueue(threadNum);
        for (GenomeRegion gr : baseRegions) {
            for (String field : fieldNames) {
                FloatDList floatList = GenomeRegion.getFloatDListValue(gr, field);
                VariantScoreFloatDListStandardizeThread variantScoreStandardizeThread = new VariantScoreFloatDListStandardizeThread(scores);
                variantScoreStandardizeThread.setGeneRegion(gr, floatList, field);
                threadPool.addTask(variantScoreStandardizeThread);
            }
        }
        threadPool.close();
         KggAppRuntime.GlobalLogger.info("Scores of genes are standardized!");
    }

    /**
     * 将变异分配到基因区间，并附加预测因子 (多表型重构版)
     * @param caseNum         当前表型的病例总数 (新增)
     * @param controlNum      当前表型的对照总数 (新增)
     */
    public void assignVars2GenesWithPredictors(String adjustedACMeta, String caseACMeta, File varAnnotFile,
                                               String mutationSubjectCaseField, String mutationCountCaseField,
                                               String mutationSubjectControlField, String mutationCountControlField,
                                               String mutationScoreCountField, DList<String> addedValueFields,
                                               IndexableSet<String> geneSymbMap, Map<Integer, Map<Integer, int[]>> geneSubRegionLength,
                                               boolean uniqeSubjectInARegion, int threadNum, double freqRatio,
                                               String[] freqFieldNames, int caseNum, int controlNum) throws IOException {

        ECCTable manager = new ECCTable(varAnnotFile);
        File geneAnnotationFile = FileUtils.getSubFile(varAnnotFile.getParentFile().getParentFile(), "/AssignVar2GeneTask/genes.annot.hg38.ecc");

        Map<String, GenomeRegion> geneRegionMap = readAssignedVarPointersOfGenes(geneAnnotationFile);
        DList<GenomeRegion> geneRegions = DList.copyOf(geneRegionMap.values());
        geneRegions.sort(Comparator.comparingLong(GenomeRegion::getStartPointer).thenComparingLong(GenomeRegion::getEndPointer));

        LongDList pointersAnnotFile = LongDList.init();
        int geneNum = geneRegions.size(), size;
        Int64RangeList pb;
        Variant annotVariant;

        // 【核心修改】彻底移除原先硬编码的 "GTY_SUM@RefHomGtyNum_CASE" 等无效字段
        // 现改为直接依赖传入的动态字段
        DList<String> neededFields = DList.init();
        neededFields.add(mutationCountCaseField);
        if (mutationCountControlField != null) {
            neededFields.add(mutationCountControlField);
        }

        boolean hasAdjCase = false;
        // 注意：如果是多表型，GTY_SUM@ADJ_ALT_CASE如果存在可能也带有前缀，这里为了兼容历史保留判断
        if (manager.containsField("GTY_SUM@ADJ_ALT_CASE")) {
            hasAdjCase = true;
            neededFields.add("GTY_SUM@ADJ_ALT_CASE");
            neededFields.add("GTY_SUM@ADJ_FREQ");
        }

        neededFields.add(mutationSubjectCaseField);
        if (mutationSubjectControlField != null) neededFields.add(mutationSubjectControlField);
        if (mutationScoreCountField != null) neededFields.add(mutationScoreCountField);
        if (freqFieldNames != null) neededFields.addAll(freqFieldNames);
        neededFields.addAll(addedValueFields);

        VariantReader annotReader = new VariantReader(new GECCInputOption(manager, false, false).addFields(neededFields));
        DList<Variant> variantsCaseHigh = DList.init();
        DList<Variant> variantsControlHigh = DList.init();

        boolean isIntArray = manager.getField(mutationSubjectCaseField).type() == FieldType.int32List;
        GenomeRegion gr;
        baseRegions = DList.init();
        float scale = 1000f;

        final ThreadQueue threadqueue = new ThreadQueue(threadNum);
        CollectGeneVariantsThread collectGeneVariantsThread;

        int aaCase, aaControl;
        double caseFreq, controlFreq = 0;

        for (int i = 0; i < geneNum; i++) {
            GenomeRegion gene = geneRegions.get(i);
            pb = gene.getOutcomeVarPointers();

            pointersAnnotFile.clear();
            if (pb == null) continue;

            TLongIterator pbIters = pb.iterator();
            while (pbIters.hasNext()) {
                pointersAnnotFile.add(pbIters.next());
            }
            if (pointersAnnotFile.isEmpty()) continue;

            pointersAnnotFile.sort();
            size = pointersAnnotFile.size();
            variantsCaseHigh.clear();
            variantsControlHigh.clear();

            for (int m = 0; m < size; m++) {
                annotReader.seek(pointersAnnotFile.get(m));
                annotVariant = annotReader.read();

                // 【核心修改】通过动态 Count 字段和 Case/Control 样本总数来计算 AF 频率
                Object caseAltObj = annotVariant.getProperty(mutationCountCaseField);
                aaCase = caseAltObj instanceof Number ? ((Number) caseAltObj).intValue() : 0;
                caseFreq = caseNum > 0 ? (double) aaCase / (caseNum * 2.0) : 0.0;

                if (mutationCountControlField != null && controlNum > 0) {
                    Object controlAltObj = annotVariant.getProperty(mutationCountControlField);
                    aaControl = controlAltObj instanceof Number ? ((Number) controlAltObj).intValue() : 0;
                    controlFreq = (double) aaControl / (controlNum * 2.0);
                }

                if (Double.isNaN(freqRatio)) {
                    variantsCaseHigh.add(annotVariant);
                } else {
                    if (caseFreq >= freqRatio * controlFreq) {
                        variantsCaseHigh.add(annotVariant);
                    } else if (controlFreq >= freqRatio * caseFreq) {
                        variantsControlHigh.add(annotVariant);
                    }
                }
            }
            if (variantsCaseHigh.isEmpty()) continue;

            if (!variantsControlHigh.isEmpty()) variantsCaseHigh.addAll(variantsControlHigh);

            collectGeneVariantsThread = new CollectGeneVariantsThread(addedValueFields, mutationSubjectCaseField,
                    uniqeSubjectInARegion, isIntArray, mutationCountCaseField, mutationScoreCountField,
                    mutationSubjectControlField, mutationCountControlField, freqFieldNames, hasAdjCase, adjustedACMeta) {
                @Override
                public void fireTaskComplete() {
                    if (newGeneRegion != null && baseRegions != null) {
                        synchronized (threadqueue) {
                            baseRegions.add(newGeneRegion);
                        }
                    }
                }
            };

            collectGeneVariantsThread.setGene(variantsCaseHigh, gene);
            threadqueue.addTask(collectGeneVariantsThread);
        }
        threadqueue.close();
        geneRegions.clear();
        int geneSize = baseRegions.size();

        addedValueFields.add("RegionLength");
        Map<Integer, int[]> typeLength;
        int[] length;
        labelRegionMap = new THashMap<>(geneSize);
        DList<GenomeRegion> allRegionsTmp = DList.init(geneSize);
        String regionLabel;

        for (int i = 0; i < geneSize; i++) {
            gr = baseRegions.get(i);
            regionLabel = gr.getLabel() + "#" + gr.getType();
            if (labelRegionMap.containsKey(regionLabel)) continue;

            double[] featureScores = gr.getRegionScores();
            double[] featureScores1 = new double[featureScores.length + 1];
            System.arraycopy(featureScores, 0, featureScores1, 0, featureScores.length);
            typeLength = geneSubRegionLength.get(Integer.parseInt(gr.getLabel()));

            if (typeLength == null) {
                featureScores1[featureScores.length] = 0;
            } else {
                length = typeLength.get(gr.getType());
                if (length == null) {
                    featureScores1[featureScores.length] = 0;
                } else {
                    featureScores1[featureScores.length] = length[0] / scale;
                }
            }
            gr.setRegionScores(featureScores1);
            allRegionsTmp.add(gr);
            labelRegionMap.put(regionLabel, gr);
        }
        baseRegions.clear();
        baseRegions.addAll(allRegionsTmp);
        allRegionsTmp.clear();
    }


    /**
     * 将变异分配到基因区间（线程池并发版本，多表型重构版）
     */
    public void assignVars2GenesWithThreadPool(String adjustedACMeta, String caseACMeta, File varAnnotFile,
                                               String mutationSubjectField, String mutationCountField,
                                               String mutationScoreCountField, String mutationSubjectControlField,
                                               String mutationCountControlField, DList<String> addedValueFields,
                                               IndexableSet<String> geneSymbMap, Map<Integer, Map<Integer, int[]>> geneSubRegionLength,
                                               boolean uniqeSubjectInARegion, int threadNum, boolean scanBySizeORLength,
                                               float pValueInRegion, int caseNum, int controlNum) throws IOException, REngineException, REXPMismatchException {

        ECCTable manager = new ECCTable(varAnnotFile);
        File geneAnnotationFile = FileUtils.getSubFile(varAnnotFile.getParentFile().getParentFile(), "/AssignVar2GeneTask/genes.annot.hg38.ecc");

        Map<String, GenomeRegion> geneRegionMap = readAssignedVarPointersOfGenes(geneAnnotationFile);
        DList<GenomeRegion> geneRegions = DList.copyOf(geneRegionMap.values());
        geneRegions.sort(Comparator.comparingLong(GenomeRegion::getStartPointer).thenComparingLong(GenomeRegion::getEndPointer));

        LongDList pointersAnnotFile = LongDList.init();
        int geneNum = geneRegions.size(), size;
        Int64RangeList pb;
        Variant annotVariant;

        // 【核心修改】同样移除硬编码，使用动态传入的按表型区分的 Field 列表
        DList<String> neededFields = DList.init();
        neededFields.add(mutationCountField);
        if (mutationCountControlField != null) neededFields.add(mutationCountControlField);
        neededFields.add(mutationSubjectField);
        if (mutationSubjectControlField != null) neededFields.add(mutationSubjectControlField);
        if (mutationScoreCountField != null) neededFields.add(mutationScoreCountField);
        if (adjustedACMeta != null) neededFields.add(adjustedACMeta);
        neededFields.addAll(addedValueFields);

        VariantReader annotReader = new VariantReader(new GECCInputOption(manager, false, false).addFields(neededFields));
        DList<Variant> variantsTmp = DList.init();
        boolean isIntArray = manager.getField(mutationSubjectField).type() == FieldType.int32List;
        GenomeRegion gr;

        baseRegions = DList.init();
        float scale = 1000f;

        DynamicScanWindows dynamicScanWindows = DynamicScanWindows.getInstance();
        dynamicScanWindows.setMeta(caseACMeta, adjustedACMeta);
        dynamicScanWindows.setFDRCutoff(pValueInRegion);
        boolean needScan;

        final ThreadQueue geneThreadqueue = new ThreadQueue(threadNum);
        BlockingQueue<GenomeRegion> genomeRegionQueue = new LinkedBlockingQueue<>();
        CollectGeneVariantsThread collectGeneVariantsThread;
        DynamicScanWindows.DynamicScanThread dynamicScanThread;

        KggAppRuntime.GlobalLogger.info("Assigning variants to genes (ThreadPool)...");
        for (int i = 0; i < geneNum; i++) {
            GenomeRegion gene = geneRegions.get(i);
            pb = gene.getOutcomeVarPointers();

            pointersAnnotFile.clear();
            if (pb == null) continue;

            TLongIterator pbIters = pb.iterator();
            while (pbIters.hasNext()) {
                pointersAnnotFile.add(pbIters.next());
            }
            if (pointersAnnotFile.isEmpty()) continue;

            pointersAnnotFile.sort();
            size = pointersAnnotFile.size();
            variantsTmp.clear();

            for (int m = 0; m < size; m++) {
                annotReader.seek(pointersAnnotFile.get(m));
                annotVariant = annotReader.read();
                variantsTmp.add(annotVariant);
            }
            if (variantsTmp.isEmpty()) continue;

            // 这里原代码 hardcode needScan = false;
            needScan = false;

            if (!needScan) {
                collectGeneVariantsThread = new CollectGeneVariantsThread(addedValueFields, mutationSubjectField,
                        uniqeSubjectInARegion, isIntArray, mutationCountField, mutationScoreCountField, true, adjustedACMeta) {
                    @Override
                    public void fireTaskComplete() {
                        if (newGeneRegion != null && baseRegions != null) {
                            synchronized (geneThreadqueue) {
                                baseRegions.add(newGeneRegion);
                            }
                        }
                    }
                };
                collectGeneVariantsThread.setGene(variantsTmp, gene);
                collectGeneVariantsThread.setMutationCountControlField(mutationCountControlField);
                collectGeneVariantsThread.setMutationControlSubjectField(mutationSubjectControlField);
                geneThreadqueue.addTask(collectGeneVariantsThread);
            }
        }

        geneThreadqueue.close();
        int geneSize = baseRegions.size();
        String chooseOne = "VariantsDensity";
        addedValueFields.add(chooseOne);

        Map<Integer, int[]> typeLength;
        int[] length;
        labelRegionMap = new THashMap<>(geneSize);
        DList<GenomeRegion> allRegionsTmp = DList.init(geneSize);
        String regionLabel;
        double variantDensity = 0, tmpLength = 0;

        for (int i = 0; i < geneSize; i++) {
            gr = baseRegions.get(i);
            regionLabel = gr.getLabel() + "#" + gr.getType();
            if (labelRegionMap.containsKey(regionLabel)) continue;

            double[] featureScores = gr.getRegionScores();
            double[] featureScores1 = new double[featureScores.length + 1];
            System.arraycopy(featureScores, 0, featureScores1, 0, featureScores.length);
            typeLength = geneSubRegionLength.get(Integer.parseInt(gr.getLabel()));

            if (typeLength == null) {
                featureScores1[featureScores.length] = 0;
            } else {
                length = typeLength.get(gr.getType());
                if (length == null) {
                    featureScores1[featureScores.length] = 0;
                } else {
                    tmpLength = length[0] / scale == 1 ? (gr.getEnd() - gr.getStart() + 1) / scale : length[0] / scale;
                    variantDensity = ((double) gr.getMutCountScoreListRef().size() / 2) / tmpLength;

                    switch (chooseOne) {
                        case "RegionLength":
                            featureScores1[featureScores.length] = tmpLength;
                            break;
                        case "VariantsDensity":
                            featureScores1[featureScores.length] = variantDensity;
                            break;
                        default:
                            throw new IllegalStateException("Unexpected value: " + chooseOne);
                    }
                }
            }
            gr.setRegionScores(featureScores1);
            allRegionsTmp.add(gr);
            labelRegionMap.put(regionLabel, gr);
        }
        baseRegions.clear();
        baseRegions.addAll(allRegionsTmp);
        allRegionsTmp.clear();
    }


    private static class VariantScoreFloatDListStandardizeThread implements ITask {
        GenomeRegion gr;
        DoubleArrayList scores;
        double scoreSize;
        FloatDList mutCountScore;
        int size;
        String field;

        public VariantScoreFloatDListStandardizeThread(DoubleArrayList scores) {
            this.scores = scores;
            this.scoreSize = scores.size();
        }

        public void setGeneRegion(GenomeRegion gr, FloatDList mutCountScore, String field) {
            this.gr = gr;
            this.mutCountScore = mutCountScore;
            this.size = mutCountScore.size() / 2;
            this.field = field;
        }

        @Override
        public void execute(Status status, Context context) throws Exception, Error {
            float score;
            int index;
            for (int i = 0; i < size; i++) {
                score = mutCountScore.get(i + i + 1);
                if (!Float.isNaN(score)) {
                    index = scores.binarySearch(score);
                    if (index < 0) {
                        index = -index - 1;
                    }
                    while (scores.getQuick(index) == score) {
                        index--;
                        if (index < 0) {
                            index = 0;
                            break;
                        }
                    }
                    score = (float) (index / scoreSize);
                    mutCountScore.set(i + i + 1, score);
                }
            }
            GenomeRegion.setFieldValue(gr, field, mutCountScore);
        }
    }


    public void standardizeRegionFeatureScores() {
        DList<double[]> scoreList = DList.init();
        for (GenomeRegion gr : baseRegions) {
            scoreList.add(gr.getRegionScores());
        }
        int colNum = scoreList.get(0).length;
        DoubleArrayList[] cols = new DoubleArrayList[colNum];
        for (int j = 0; j < colNum; j++) {
            cols[j] = new DoubleArrayList();
        }


        for (double[] originalRegion : scoreList) {
            for (int j = 0; j < originalRegion.length; j++) {
                //Warning: setting the MA as 0  will be problematic
                if (Double.isNaN(originalRegion[j])) {
                    originalRegion[j] = 0;
                }
                cols[j].add(originalRegion[j]);
            }
        }
        double[] means = new double[cols.length];
        double[] sds = new double[cols.length];
        for (int j = 0; j < cols.length; j++) {
            means[j] = Descriptive.mean(cols[j]);
            sds[j] = Descriptive.sampleVariance(cols[j], means[j]);
            sds[j] = Math.sqrt(sds[j]);
            cols[j] = null;
        }
        for (GenomeRegion gr : baseRegions) {
            for (int j = 0; j < cols.length; j++) {
                gr.standardizeFeatureScore(j, means[j], sds[j]);
            }
        }
    }

    public void imputeRegionalMissingScores(InetSocketAddress address) throws REngineException, REXPMismatchException, IOException {
        //设置 R 链接
        double[] countsMatrix;
        //构建矩阵，行数
        int rowNum = baseRegions.size();
        int colNum = baseRegions.get(0).getRegionScores().length;

        RConnection rcon = null;
        //本地：RConnection rcon = new RConnection("127.0.0.1",8888);
        try {
            rcon = new RConnection(address.getHostName(), address.getPort());
            countsMatrix = new double[rowNum * colNum];
            for (int j = 0; j < rowNum; j++) {
                double[] v = baseRegions.get(j).getRegionScores();
                System.arraycopy(v, 0, countsMatrix, j * v.length, v.length);
            }


            rcon.eval("library(missForest)");
            rcon.eval("library(doParallel)");
            rcon.eval("library(rngtools)");
            rcon.eval("num_cores <- " + colNum);
            rcon.eval("registerDoParallel(num_cores)");
            rcon.assign("valMat", countsMatrix);
            rcon.eval("valMat<-matrix(valMat, nrow=" + rowNum + ", ncol=" + colNum + ", byrow = TRUE)");
            rcon.eval("tmpD <- missForest(valMat, maxiter = 4,\n" +
                    "                                      ntree = 25,\n" +
                    "                                      parallelize = 'forests',\n" +
                    "                                      nodesize = c(20, 40),\n" +
                    "                                      maxnodes = 50)$ximp");
            countsMatrix = rcon.eval("t(tmpD)").asDoubles();
            for (int j = 0; j < rowNum; j++) {
                double[] newMatrix = new double[colNum];
                System.arraycopy(countsMatrix, j * colNum, newMatrix, 0, colNum);
                baseRegions.get(j).setRegionScores(newMatrix);
            }
        } finally {
            if (rcon != null) {
                rcon.close();
            }
        }

    }

    public void imputeRegionalMissingScores0(InetSocketAddress address) throws REngineException, REXPMismatchException {
        //设置 R 链接
        double[] countsMatrix;
        //构建矩阵，行数
        int rowNum = baseRegions.size();
        int colNum = baseRegions.get(0).getRegionScores().length;


        //RConnection rcon = new RConnection("127.0.0.1",8888);
        RConnection rcon = new RConnection(address.getHostName(), address.getPort());
        double[] v;
        int matrixRow = 100000;
        int lastRow = 0;
        int circleIndex;
        rcon.eval("library(missForest)");
        rcon.eval("library(doParallel)");
        rcon.eval("library(rngtools)");
        countsMatrix = new double[matrixRow * colNum];
        for (int j = 0; j < rowNum; j++) {
            circleIndex = j % matrixRow;
            if ((circleIndex != 0 || j == 0) && j < rowNum - 1) {
                v = baseRegions.get(j).getRegionScores();
                System.arraycopy(v, 0, countsMatrix, circleIndex * v.length, v.length);
            } else if (lastRow == 0) {
                rcon.assign("valMat", countsMatrix);
                rcon.eval("valMat<-matrix(valMat, nrow=" + matrixRow + ", ncol=" + colNum + ", byrow = TRUE)");
                rcon.eval("num_cores <- " + (colNum - 1));
                rcon.eval("registerDoParallel(num_cores)");
                rcon.eval("tmp <- missForest(valMat, maxiter = 4,\n" +
                        "                                          ntree = 25,\n" +
                        "                                          parallelize = 'forests',\n" +
                        "                                          mtry = floor(sqrt(ncol(valMat))),\n" +
                        "                                          nodesize = c(20, 40),\n" +
                        "                                          maxnodes = 50)$ximp");
                //rcon.eval("merged_Matrix <- do.call(cbind,impute_Matrix)");
                double[] countsMatrixAfterImput = rcon.eval("t(tmp)").asDoubles();
                for (int i = (j / matrixRow - 1) * matrixRow; i < j; i++) {
                    double[] newMatrix = new double[colNum];
                    System.arraycopy(countsMatrixAfterImput, i % matrixRow * colNum, newMatrix, 0, colNum);
                    baseRegions.get(i).setRegionScores(newMatrix);
                }
                if (rowNum - j < matrixRow) {
                    lastRow = rowNum - j;
                    countsMatrix = new double[lastRow * colNum];
                } else {
                    countsMatrix = new double[matrixRow * colNum];
                }
                v = baseRegions.get(j).getRegionScores();
                System.arraycopy(v, 0, countsMatrix, j % matrixRow * v.length, v.length);

//                    v = allRegions.get(j).getFeatureScores();
//                    System.arraycopy(v, 0, countsMatrix, j * v.length, v.length);
            } else {
                v = baseRegions.get(j).getRegionScores();
                System.arraycopy(v, 0, countsMatrix, circleIndex * v.length, v.length);
                rcon.assign("valMat", countsMatrix);
                rcon.eval("valMat<-matrix(valMat, nrow=" + lastRow + ", ncol=" + colNum + ", byrow = TRUE)");
                rcon.eval("num_cores <- " + (colNum - 1));
                rcon.eval("registerDoParallel(num_cores)");
                rcon.eval("tmp <- missForest(valMat, maxiter = 4,\n" +
                        "                                          ntree = 25,\n" +
                        "                                          parallelize = 'forests',\n" +
                        "                                          mtry = floor(sqrt(ncol(valMat))),\n" +
                        "                                          nodesize = c(20, 40),\n" +
                        "                                          maxnodes = 50)$ximp");
                //rcon.eval("merged_Matrix <- do.call(cbind,impute_Matrix)");
                double[] countsMatrixAfterImput = rcon.eval("t(tmp)").asDoubles();
                for (int i = 0; i < lastRow; i++) {
                    double[] newMatrix = new double[colNum];
                    System.arraycopy(countsMatrixAfterImput, i * colNum, newMatrix, 0, colNum);
                    baseRegions.get(rowNum - (lastRow - i)).setRegionScores(newMatrix);
                }
            }
        }
    }

    private static class CollectGeneVariantsThread implements ITask {
        DList<Variant> variantList;
        DList<String> addedValueFields;
        String mutationCaseSubjectField;
        GenomeRegion gene;
        boolean uniqueSubjectInARRegion;
        boolean isIntArray;
        String mutationCountCaseField;
        String mutationScoreCountField;
        GenomeRegion newGeneRegion;
        String[] freqFieldNames;


        boolean useAdjustedAC = false;
        String adjustedACMeta;
        String mutationControlSubjectField;
        String mutationCountControlField;

        public void setMutationCountControlField(String mutationCountControlField) {
            this.mutationCountControlField = mutationCountControlField;
        }

        public void setMutationControlSubjectField(String mutationControlSubjectField) {
            this.mutationControlSubjectField = mutationControlSubjectField;
        }

        public CollectGeneVariantsThread(DList<String> addedValueFields,
                                         String mutationCaseSubjectField, boolean uniqueSubjectInARRegion,
                                         boolean isIntArray, String mutationCountCaseField, String mutationScoreCountField,
                                         boolean useAdjustedAC, String adjustedACMeta) {
            this.addedValueFields = addedValueFields;
            this.mutationCaseSubjectField = mutationCaseSubjectField;

            this.uniqueSubjectInARRegion = uniqueSubjectInARRegion;
            this.isIntArray = isIntArray;
            this.mutationCountCaseField = mutationCountCaseField;
            this.mutationScoreCountField = mutationScoreCountField;
            this.useAdjustedAC = useAdjustedAC;
            this.adjustedACMeta = adjustedACMeta;
        }


        public CollectGeneVariantsThread(DList<String> addedValueFields,
                                         String mutationCaseSubjectField, boolean uniqueSubjectInARRegion,
                                         boolean isIntArray, String mutationCountCaseField, String mutationScoreCountField) {
            this.addedValueFields = addedValueFields;
            this.mutationCaseSubjectField = mutationCaseSubjectField;
            this.uniqueSubjectInARRegion = uniqueSubjectInARRegion;
            this.isIntArray = isIntArray;
            this.mutationCountCaseField = mutationCountCaseField;
            this.mutationScoreCountField = mutationScoreCountField;
        }

        public CollectGeneVariantsThread(DList<String> addedValueFields,
                                         String mutationCaseSubjectField, boolean uniqueSubjectInARRegion,
                                         boolean isIntArray, String mutationCountCaseField, String mutationScoreCountField,
                                         String mutationControlSubjectField, String mutationCountControlField, String[] freqFieldNames,
                                         boolean useAdjustedAC, String adjustedACMeta) {
            this.addedValueFields = addedValueFields;
            this.mutationCaseSubjectField = mutationCaseSubjectField;
            this.uniqueSubjectInARRegion = uniqueSubjectInARRegion;
            this.isIntArray = isIntArray;
            this.mutationCountCaseField = mutationCountCaseField;
            this.mutationScoreCountField = mutationScoreCountField;
            this.mutationControlSubjectField = mutationControlSubjectField;
            this.mutationCountControlField = mutationCountControlField;
            this.freqFieldNames = freqFieldNames;
            this.useAdjustedAC = useAdjustedAC;
            this.adjustedACMeta = adjustedACMeta;
        }

        public void setGene(List<Variant> variantCaseHigh, GenomeRegion gene) {
            this.variantList = DList.init();
            this.variantList.addAll(variantCaseHigh);
            this.gene = gene;
        }

        protected void fireTaskComplete() {
        }


        @Override
        public void execute(Status status, Context context) throws Error {
            float adjustedAC;
            int maxPos = Integer.MIN_VALUE;
            int minPos = Integer.MAX_VALUE;
            newGeneRegion = new GenomeRegion(gene.getLabel());
            newGeneRegion.setType(gene.getType());
            newGeneRegion.setChromID(gene.getChromID());
            Integer mutatedCount;
            String[] mutatedSubjectsCase = null, mutatedSubjectsControl = null;
            IntDList mutatedSubjectsInt = null, mutatedSubjectsControlInt = null;
            Float scoreS;
            double scoreVal = Double.NaN;
            boolean noScoreWeight = mutationScoreCountField == null;
            FloatDList refFreqScoreArray = FloatDList.init();
            float freq, avgFreq;

            for (Variant var : variantList) {
                addVar2RegionalPredictorScores(var, newGeneRegion, addedValueFields);
                //In the new algorithm, this may be not need
//                mutatedCount = var.getProperty(mutationCountCaseField);
//                if (mutatedCount == null || mutatedCount == 0) {
//                    continue;
//                }

                if (isIntArray) {
                    if (mutationCaseSubjectField != null) {
                        mutatedSubjectsInt = var.getProperty(mutationCaseSubjectField);
                        mutatedSubjectsCase = new String[mutatedSubjectsInt.size()];
                        for (int k = 0; k < mutatedSubjectsCase.length; k++) {
                            mutatedSubjectsCase[k] = String.valueOf(mutatedSubjectsInt.get(k));
                        }
                    }
                    if (mutationControlSubjectField != null) {
                        mutatedSubjectsControlInt = var.getProperty(mutationControlSubjectField);
                        mutatedSubjectsControl = new String[mutatedSubjectsControlInt.size()];
                        for (int k = 0; k < mutatedSubjectsControl.length; k++) {
                            mutatedSubjectsControl[k] = String.valueOf(mutatedSubjectsControlInt.get(k));
                        }
                    }
                } else {
                    mutatedSubjectsCase = var.getProperty(mutationCaseSubjectField);
                    mutatedSubjectsControl = var.getProperty(mutationControlSubjectField);
                }

                if (noScoreWeight) {
                    scoreVal = 1f;
                } else {
                    scoreS = var.getProperty(mutationScoreCountField);
                    if (scoreS == null) {
                        scoreVal = Float.NaN;
                    } else {
                        scoreVal = scoreS;
                    }
                }

                if (var.getPosition() > maxPos) {
                    maxPos = var.getPosition();
                }
                if (var.getPosition() < minPos) {
                    minPos = var.getPosition();
                }

                if (useAdjustedAC) {
                    adjustedAC = var.getProperty(adjustedACMeta);
                    if (Float.isNaN(adjustedAC)) {
                        adjustedAC = 0;
                    }
                    refFreqScoreArray.add(adjustedAC);
                    refFreqScoreArray.add((float) scoreVal);
                } else {
                    avgFreq = 0;
                    for (String freqFieldName : freqFieldNames) {
                        //it denotes scores of all variants in this region
                        freq = var.getProperty(freqFieldName);
                        if (!Float.isNaN(freq)) {
                            avgFreq += freq;
                        }
                    }

                    avgFreq /= freqFieldNames.length;
                    newGeneRegion.addRefFreqScore(avgFreq, (float) scoreVal);

                }
                if (uniqueSubjectInARRegion) {
                    newGeneRegion.addCaseSubjectIDMutMaxScore(mutatedSubjectsCase, (float) scoreVal);
                    newGeneRegion.addControlSubjectIDMutMaxScore(mutatedSubjectsControl, (float) scoreVal);
                }


                if (useAdjustedAC && !uniqueSubjectInARRegion) {
                    newGeneRegion.addCaseSubjectIDMutSumScore(mutatedSubjectsCase, (float) scoreVal);
                    newGeneRegion.addControlSubjectIDMutSumScore(mutatedSubjectsControl, (float) scoreVal);
                }
            }
            variantList = null;
            if (newGeneRegion.getCaseIDMutMaxScoreMap() == null) {
                newGeneRegion = null;
            } else {
                newGeneRegion.setStart(minPos);
                newGeneRegion.setEnd(maxPos);
                //note: a subject may have many mutations in the same gene. this will remove variants which exist in the same subject.
                newGeneRegion.calcMidMutScoreCase();
                if (useAdjustedAC) {
                    newGeneRegion.setMutCountScoreListRef(refFreqScoreArray);
                    newGeneRegion.calcMidScoreRef();
                } else {
                    newGeneRegion.calcMidScoreRef();
                }

                //availableScores
                double[] featureScores = newGeneRegion.getRegionScores();
                if (featureScores != null) {
                    int[] featureScoreCounts = newGeneRegion.getFeatureScoreCounts();
                    for (int j = 0; j < featureScoreCounts.length; j++) {
                        if (featureScoreCounts[j] == 0) {
                            featureScores[j] = Double.NaN;
                            continue;
                        }
                        //it takes average when multiple scores
                        featureScores[j] = featureScores[j] / featureScoreCounts[j];
                    }
                }
            }
            fireTaskComplete();
        }
    }


    public DList<float[][]> sampleGenotypesGenes(File varAnnotFile, IndexableSet<String> susceptibleGenes, int threadNum, double maxQTLProportionPerGene) throws IOException {
        ECCTable manager = new ECCTable(varAnnotFile);
        File geneAnnotationFile = FileUtils.getSubFile(varAnnotFile.getParentFile().getParentFile(), "/AssignVar2GeneTask/genes.annot.hg38.ecc");

        Map<String, GenomeRegion> geneRegionMap = readAssignedVarPointersOfGenes(geneAnnotationFile);
        DList<GenomeRegion> geneRegions = DList.copyOf(geneRegionMap.values());
        geneRegions.sort(Comparator.comparingLong(GenomeRegion::getStartPointer).thenComparingLong(GenomeRegion::getEndPointer));
        // ProcessBar bar = new ProcessBar().setUnit("variants").start();
        LongDList pointersAnnotFile = LongDList.init();
        int geneNum = geneRegions.size();


        String[] necessaryFields = new String[]{"SOURCE@FILE_ID", "SOURCE@FILE_POINTER"};
        IndexableSet<String> neededFields = new LinkedSet<>(necessaryFields);

        final ThreadQueue threadqueue = new ThreadQueue(threadNum);

        VariantReader annotReader = new VariantReader(new GECCInputOption(manager, false, false).addFields(neededFields));
        final Map<String, VariantReader> gtyReaders = new THashMap<>();
        final Map<String, IntDList> gtyIndividualIDs = new THashMap<>();
        DList<float[][]> genotypeCodes = DList.init();
        String fileId;
        String name;
        IntDList subjectIDs;
        int size;
        int subjectNum = GlobalPedIndividuals.size();
        Random rad = new Random();
        for (int i = 0; i < geneNum; i++) {
            GenomeRegion gene = geneRegions.get(i);
            name = geneSymbolMap.valueOf(Integer.parseInt(gene.getLabel()));
            if (!susceptibleGenes.contains(name)) continue;
            if (name.equals("MIR137HG") || name.equals("SOX2-OT")) {
                int sssss = 0;
            }
            Int64RangeList pb = gene.getOutcomeVarPointers();
            pointersAnnotFile.clear();
            if (pb == null) {
                continue;
            }
            long pointer;
            TLongIterator pbIters = pb.iterator();
            while (pbIters.hasNext()) {
                pointer = pbIters.next();
                pointersAnnotFile.add(pointer);
            }
            if (pointersAnnotFile.isEmpty()) {
                continue;
            }
            pointersAnnotFile.sort();
            size = pointersAnnotFile.size();


            VariantReader gtyReader;
            IntDList indexes = IntDList.init();
            for (int m = 0; m < size; m++) {
                indexes.add(m);
            }
            int maxQTLPerGene = (int) (size * maxQTLProportionPerGene);
            if (maxQTLPerGene == 0) maxQTLPerGene = 1;
            if (size > maxQTLPerGene) {
                rad.setSeed(size);
                indexes.shuffle(rad);
                size = maxQTLPerGene;
            }
            float[][] genotypes = new float[size][subjectNum];
            int m;
            for (int j = 0; j < size; j++) {
                m = indexes.get(j);
                annotReader.seek(pointersAnnotFile.get(m));
                Variant annotVariant = annotReader.read();

                fileId = annotVariant.getProperty("SOURCE@FILE_ID");
                pointer = annotVariant.getProperty("SOURCE@FILE_POINTER");
                gtyReader = gtyReaders.get(fileId);
                if (gtyReader == null) {
                    if (fileId.endsWith(".pack")) {
                        Packer packer = new Packer().unpack(LiveFile.of(fileId), LiveFile.of(fileId + ".pix"));
                        // assume the pack file has only one entry
                        gtyReader = new VariantReader(SourceGtyInputOption.gecc(new ECCTable(packer.get(0))));
                        packer.clear();
                    } else {
                        gtyReader = new VariantReader(SourceGtyInputOption.gecc(new ECCTable(fileId)));
                    }
                    gtyReaders.put(fileId, gtyReader);
                    if (GlobalPedIndividuals.size() > 0) {
                        subjectIDs = GlobalPedIndividuals.getIndividuals().getUIDs().findIndicesIn(gtyReader.getIndividuals());
                    } else {
                        subjectIDs = null;
                    }
                    gtyIndividualIDs.put(fileId, subjectIDs);
                } else {
                    subjectIDs = gtyIndividualIDs.get(fileId);
                }
                gtyReader.seek(pointer);

                // ref -> ref, alt -> alt
                Variant gtyVariant = gtyReader.read();

                IntDList finalSubjectIDs = subjectIDs;
                int finalJ = j;
                threadqueue.addTask((status, context) -> {
                    annotVariant.setGenotypes(gtyVariant.getGenotypes().subGenotypes(finalSubjectIDs)
                            .toBiallelic(gtyVariant.indexOfAllele(annotVariant.alleleOfIndex(0)),
                                    gtyVariant.indexOfAllele(annotVariant.alleleOfIndex(1)), -1));

                    gtyVariant.setGenotypes(null);
                    double missingRate = 0, avg = 0, var = 0;

                    IGenotypes annotGenotypes = annotVariant.getGenotypes();
                    if (annotGenotypes.model() == GenotypeModel.DOSAGE) {
                        for (int t = 0; t < annotGenotypes.size(); t++) {
                            float dosage = annotGenotypes.getDosage(t);
                            if (Float.isNaN(dosage)) {
                                genotypes[finalJ][t] = Float.NaN;
                                missingRate++;
                            } else {
                                genotypes[finalJ][t] = dosage;
                                avg += genotypes[finalJ][t];
                                var += genotypes[finalJ][t] * genotypes[finalJ][t];
                            }
                        }
                    } else {
                        for (int t = 0; t < annotGenotypes.size(); t++) {
                            Genotype genotype = annotGenotypes.get(t);
                            if (genotype.left() < 0) {
                                genotypes[finalJ][t] = Float.NaN;
                                missingRate++;
                            } else {
                                genotypes[finalJ][t] = genotype.getAC();
                                avg += genotypes[finalJ][t];
                                var += genotypes[finalJ][t] * genotypes[finalJ][t];
                            }
                        }
                    }
                    annotVariant.setGenotypes(null);

                    avg /= (annotGenotypes.size() - missingRate);
                    var = (var / (annotGenotypes.size() - missingRate)) - (avg * avg);
                    if (var < 0) var = 0;
                    var = (float) Math.sqrt(var);

                    missingRate /= annotGenotypes.size();
                    if (missingRate > 0.5) {
                        KggAppRuntime.GlobalLogger.warn("The missing rate is {}", missingRate);
                    }


                    //centralization
                    double imputeAvg = 0;
                    int count = 0;
                    for (int t = 0; t < annotGenotypes.size(); t++) {
                        if (!Float.isNaN(genotypes[finalJ][t])) {
                            genotypes[finalJ][t] = (float) ((genotypes[finalJ][t] - avg) / var);
                            imputeAvg += genotypes[finalJ][t];
                            count++;
                        }
                    }
                    imputeAvg /= count;
                    for (int t = 0; t < annotGenotypes.size(); t++) {
                        if (Float.isNaN(genotypes[finalJ][t])) {
                            genotypes[finalJ][t] = (float) (imputeAvg);
                        }
                    }
                });
            }
            threadqueue.await();
            genotypeCodes.add(genotypes);

            //  System.out.println(name);
        }
        threadqueue.close();
        geneRegions.clear();

        return genotypeCodes;
    }

    public DList<byte[][]> sampleGenotypesGenes(File varAnnotFile, IndexableSet<String> susceptibleGenes, int threadNum, double maxQTLProportionPerGene,
                                               IndexableSet<String> collectedEQTLGenes, IndexableSet<String> noneQTLGenes) throws IOException {
        ECCTable manager = new ECCTable(varAnnotFile);
        File geneAnnotationFile = FileUtils.getSubFile(varAnnotFile.getParentFile().getParentFile(), "/AssignVar2GeneTask/genes.annot.hg38.ecc");

        Map<String, GenomeRegion> geneRegionMap = readAssignedVarPointersOfGenes(geneAnnotationFile);
        DList<GenomeRegion> geneRegions = DList.copyOf(geneRegionMap.values());
        geneRegions.sort(Comparator.comparingLong(GenomeRegion::getStartPointer).thenComparingLong(GenomeRegion::getEndPointer));
        // ProcessBar bar = new ProcessBar().setUnit("variants").start();
        LongDList pointersAnnotFile = LongDList.init();
        int geneNum = geneRegions.size();


        String[] necessaryFields = new String[]{"SOURCE@FILE_ID", "SOURCE@FILE_POINTER"};

        final ThreadQueue threadqueue = new ThreadQueue(threadNum);

        VariantReader annotReader = new VariantReader(new GECCInputOption(manager, false, false).addFields(necessaryFields));
        final Map<String, VariantReader> gtyReaders = new THashMap<>();
        final Map<String, IntDList> gtyIndividualIDs = new THashMap<>();
        DList<byte[][]> genotypeCodes = DList.init();
        String fileId;
        String name;
        IntDList subjectIDs;
        int size;
        int subjectNum = GlobalPedIndividuals.size();
        IntDList subjectIndexes = IntDList.init();
        for (int i = 0; i < subjectNum; i++) {
            subjectIndexes.add(i);
        }
        subjectNum = subjectIndexes.size();
        Random rad = new Random();
        for (int i = 0; i < geneNum; i++) {
            GenomeRegion gene = geneRegions.get(i);
            name = geneSymbolMap.valueOf(Integer.parseInt(gene.getLabel()));
            if (!susceptibleGenes.contains(name)) {
                noneQTLGenes.add(name);
                continue;
            }

            if (name.equals("MIR137HG") || name.equals("SOX2-OT")) {
                int sssss = 0;
            }
            Int64RangeList pb = gene.getOutcomeVarPointers();
            pointersAnnotFile.clear();
            if (pb == null) {
                continue;
            }
            long pointer;
            TLongIterator pbIters = pb.iterator();
            while (pbIters.hasNext()) {
                pointer = pbIters.next();
                pointersAnnotFile.add(pointer);
            }
            if (pointersAnnotFile.isEmpty()) {
                continue;
            }
            pointersAnnotFile.sort();
            size = pointersAnnotFile.size();


            VariantReader gtyReader;
            IntDList indexes = IntDList.init();
            for (int m = 0; m < size; m++) {
                indexes.add(m);
            }
            int maxQTLPerGene = (int) (maxQTLProportionPerGene * size);
            if (maxQTLPerGene < 1) maxQTLPerGene = 1;
            if (size > maxQTLPerGene) {
                rad.setSeed(size);
                indexes.shuffle(rad);
                size = maxQTLPerGene;
            }
            byte[][] genotypes = new byte[size][subjectNum];
            int m;
            for (int j = 0; j < size; j++) {
                m = indexes.get(j);
                annotReader.seek(pointersAnnotFile.get(m));
                Variant annotVariant = annotReader.read();

                fileId = annotVariant.getProperty("SOURCE@FILE_ID");
                pointer = annotVariant.getProperty("SOURCE@FILE_POINTER");
                gtyReader = gtyReaders.get(fileId);
                if (gtyReader == null) {
                    if (fileId.endsWith(".pack")) {
                        Packer packer = new Packer().unpack(LiveFile.of(fileId), LiveFile.of(fileId + ".pix"));
                        // assume the pack file has only one entry
                        gtyReader = new VariantReader(SourceGtyInputOption.gecc(new ECCTable(packer.get(0))));
                        packer.clear();
                    } else {
                        gtyReader = new VariantReader(SourceGtyInputOption.gecc(new ECCTable(fileId)));
                    }
                    gtyReaders.put(fileId, gtyReader);
                    if (GlobalPedIndividuals.size() > 0) {
                        subjectIDs = GlobalPedIndividuals.getIndividuals().getUIDs().findIndicesIn(gtyReader.getIndividuals());
                    } else {
                        subjectIDs = null;
                    }
                    gtyIndividualIDs.put(fileId, subjectIDs);
                } else {
                    subjectIDs = gtyIndividualIDs.get(fileId);
                }
                gtyReader.seek(pointer);

                // ref -> ref, alt -> alt
                Variant gtyVariant = gtyReader.read();
                IntDList finalSubjectIDs = subjectIDs;
                int finalSubjectNum = subjectNum;
                int finalJ = j;
                threadqueue.addTask((status, context) -> {
                    annotVariant.setGenotypes(gtyVariant.getGenotypes().subGenotypes(finalSubjectIDs)
                            .toBiallelic(gtyVariant.indexOfAllele(annotVariant.alleleOfIndex(0)),
                                    gtyVariant.indexOfAllele(annotVariant.alleleOfIndex(1)), -1));
                    IGenotypes annotGenotypes = annotVariant.getGenotypes();
                    gtyVariant.setGenotypes(null);
                    for (int t = 0; t < finalSubjectNum; t++) {
                        //dosage genotypes will be converted to hard code automatically
                        Genotype genotype = annotGenotypes.get(subjectIndexes.get(t));
                        genotypes[finalJ][t] = (byte) (genotype.left() + genotype.right());
                    }
                    annotVariant.setGenotypes(null);

                });
            }
            threadqueue.await();
            genotypeCodes.add(genotypes);
            collectedEQTLGenes.add(name);
        }
        threadqueue.close();
        geneRegions.clear();

        return genotypeCodes;
    }


    public void assignVars2GenesWithPredictors(String adjustedACMeta, String caseACMeta, File varAnnotFile, String mutationSubjectCaseField, String mutationCountCaseField,
                                               String mutationSubjectControlField, String mutationCountControlField,
                                               String mutationScoreCountField, DList<String> addedValueFields, IndexableSet<String> geneSymbMap,
                                               Map<Integer, Map<Integer, int[]>> geneSubRegionLength, boolean uniqeSubjectInARegion,
                                               int threadNum, double freqRatio, String[] freqFieldNames) throws IOException {

        ECCTable manager = new ECCTable(varAnnotFile);
        File geneAnnotationFile = FileUtils.getSubFile(varAnnotFile.getParentFile().getParentFile(), "/AssignVar2GeneTask/genes.annot.hg38.ecc");


        Map<String, GenomeRegion> geneRegionMap = readAssignedVarPointersOfGenes(geneAnnotationFile);

        DList<GenomeRegion> geneRegions = DList.copyOf(geneRegionMap.values());
        geneRegions.sort(Comparator.comparingLong(GenomeRegion::getStartPointer).thenComparingLong(GenomeRegion::getEndPointer));
        // ProcessBar bar = new ProcessBar().setUnit("variants").start();
        LongDList pointersAnnotFile = LongDList.init();
        int geneNum = geneRegions.size(), size;


        Int64RangeList pb;
        Variant annotVariant;
        String[] necessaryFields = new String[]{"GTY_SUM@RefHomGtyNum_CASE", "GTY_SUM@HetGtyNum_CASE", "GTY_SUM@AltHomGtyNum_CASE", "GTY_SUM@RefHomGtyNum_CONTROL", "GTY_SUM@HetGtyNum_CONTROL",
                "GTY_SUM@AltHomGtyNum_CONTROL", "GTY_SUM@COUNT_ALT_CASE", "GTY_SUM@COUNT_ALT_CONTROL"};

        DList<String> neededFields = DList.wrap(necessaryFields);
        boolean hasAdjCase = false;
        if (manager.containsField("GTY_SUM@ADJ_ALT_CASE")) {
            hasAdjCase = true;
            neededFields.add("GTY_SUM@ADJ_ALT_CASE");
            neededFields.add("GTY_SUM@ADJ_FREQ");
        }
        boolean hasControlSample = manager.containsField("GTY_SUM@RefHomGtyNum_CONTROL");

        neededFields.add(mutationSubjectCaseField);
        neededFields.add(mutationSubjectControlField);
        neededFields.add(mutationScoreCountField);
        neededFields.addAll(freqFieldNames);
        neededFields.addAll(addedValueFields);

        VariantReader annotReader = new VariantReader(new GECCInputOption(manager, false, false).addFields(neededFields));

        DList<Variant> variantsCaseHigh = DList.init();
        DList<Variant> variantsControlHigh = DList.init();
        boolean isIntArray = manager.getField(mutationSubjectCaseField).type() == FieldType.int32List;
        GenomeRegion gr;

        baseRegions = DList.init();
        float scale = 1000f;


        final ThreadQueue threadqueue = new ThreadQueue(threadNum);
        CollectGeneVariantsThread collectGeneVariantsThread;
        int AACase, AaCase, aaCase, AAControl, AaControl, aaControl;
        double caseFreq, controlFreq = 0;

        for (int i = 0; i < geneNum; i++) {
            GenomeRegion gene = geneRegions.get(i);
            pb = gene.getOutcomeVarPointers();

//         •	coding:0
//            •	utr5: 1
//            •	coding: 2
//            •	utr3: 3
//            •	downstream: 4
//            •	otherRegions:5
//            •	intronXRegions:6+X(from 0)

            pointersAnnotFile.clear();
            if (pb == null) {
                continue;
            }

            TLongIterator pbIters = pb.iterator();
            while (pbIters.hasNext()) {
                long pointer = pbIters.next();
                pointersAnnotFile.add(pointer);
            }
            if (pointersAnnotFile.isEmpty()) {
                continue;
            }
            pointersAnnotFile.sort();
            size = pointersAnnotFile.size();
            variantsCaseHigh.clear();
            variantsControlHigh.clear();
            for (int m = 0; m < size; m++) {
                annotReader.seek(pointersAnnotFile.get(m));
                annotVariant = annotReader.read();

                AACase = annotVariant.getProperty("GTY_SUM@RefHomGtyNum_CASE");
                AaCase = annotVariant.getProperty("GTY_SUM@HetGtyNum_CASE");
                aaCase = annotVariant.getProperty("GTY_SUM@AltHomGtyNum_CASE");
                caseFreq = AACase + AaCase + aaCase;
                aaCase = annotVariant.getProperty("GTY_SUM@COUNT_ALT_CASE");
                caseFreq = aaCase / caseFreq;
                if (hasControlSample) {
                    AAControl = annotVariant.getProperty("GTY_SUM@RefHomGtyNum_CONTROL");
                    AaControl = annotVariant.getProperty("GTY_SUM@HetGtyNum_CONTROL");
                    aaControl = annotVariant.getProperty("GTY_SUM@AltHomGtyNum_CONTROL");

                    controlFreq = AAControl + AaControl + aaControl;
                    aaControl = annotVariant.getProperty("GTY_SUM@COUNT_ALT_CONTROL");
                    controlFreq = aaControl / controlFreq;
                }


                if (Double.isNaN(freqRatio)) {
                    variantsCaseHigh.add(annotVariant);
                } else {
                    if (caseFreq >= freqRatio * controlFreq) {
                        variantsCaseHigh.add(annotVariant);
                    } else if (controlFreq >= freqRatio * caseFreq) {
                        variantsControlHigh.add(annotVariant);
                    }
                }
            }
            if (variantsCaseHigh.isEmpty()) {
                continue;
            }

//            String name = geneSymbolMap.valueOf(Integer.parseInt(gene.getLabel()));
//            if (name.equals("RET")) {
//                int sssss = 0;
//            }


            //mix them and separate them later
            if (!variantsControlHigh.isEmpty()) variantsCaseHigh.addAll(variantsControlHigh);
            collectGeneVariantsThread = new CollectGeneVariantsThread(addedValueFields, mutationSubjectCaseField,
                    uniqeSubjectInARegion, isIntArray, mutationCountCaseField, mutationScoreCountField,
                    mutationSubjectControlField, mutationCountControlField, freqFieldNames, hasAdjCase, adjustedACMeta) {
                @Override
                public void fireTaskComplete() {
                    if (newGeneRegion != null && baseRegions != null) {
                        synchronized (threadqueue) {
                            baseRegions.add(newGeneRegion);
                        }
                    }
                }
            };

            collectGeneVariantsThread.setGene(variantsCaseHigh, gene);

            //Note the thread will automatically be blocked according to the specified number
            threadqueue.addTask(collectGeneVariantsThread);
        }
        threadqueue.close();
        geneRegions.clear();
        int geneSize = baseRegions.size();

//        DoubleArrayList availableScores = new DoubleArrayList();
//        for (int i = 0; i < geneSize; i++) {
//            gr = allRegions.get(i);
//            availableScores.addAllOf(gr.getAllScores());
//        }
//        availableScores.quickSort();
//        //standardize the scores by the rank
        //however, sometimes the standardization will distort the distribution of the scores
//        for (int i = 0; i < geneSize; i++) {
//            gr = allRegions.get(i);
//            gr.standardizeAllScoreWithRanks(availableScores);
//        }
//        availableScores.clear();
        //add the gene length and average the scores

        addedValueFields.add("RegionLength");
        Map<Integer, int[]> typeLength;
        int[] length;
        labelRegionMap = new THashMap<>(geneSize);
        DList<GenomeRegion> allRegionsTmp = DList.init(geneSize);
        String regionLabel;
        for (int i = 0; i < geneSize; i++) {
            gr = baseRegions.get(i);
            regionLabel = gr.getLabel() + "#" + gr.getType();
            if (labelRegionMap.containsKey(regionLabel)) {
                //Note some genes may be on two different chromosomes. eg., RPL21
                continue;
            }

            double[] featureScores = gr.getRegionScores();
            double[] featureScores1 = new double[featureScores.length + 1];
            System.arraycopy(featureScores, 0, featureScores1, 0, featureScores.length);
            typeLength = geneSubRegionLength.get(Integer.parseInt(gr.getLabel()));

            //•	codingExon: 0
//            •	utr5: 1
//            •	utr3: 2
//            •	upstream:3
//            •	downstream: 4
//            •	otherRegions: 5
//            •	intronXRegions:10+X(from 1) because  an intron is usually vary long
            if (typeLength == null) {
                featureScores1[featureScores.length] = 0;
            } else {
                length = typeLength.get(gr.getType());
                if (length == null) {
                    featureScores1[featureScores.length] = 0;
                } else {
                    featureScores1[featureScores.length] = length[0] / scale;
                }
            }
            gr.setRegionScores(featureScores1);
            allRegionsTmp.add(gr);
            labelRegionMap.put(regionLabel, gr);
        }
        baseRegions.clear();
        baseRegions.addAll(allRegionsTmp);
        allRegionsTmp.clear();
    }

    public void generateCalcGeneRegionSet() {
        if (baseRegions == null || baseRegions.isEmpty()) {
            return;
        }
        calcRegionSetList = DList.init();
        for (GenomeRegion gr : baseRegions) {
            CalcRegionSet calcRegionSet = new CalcRegionSet();
            calcRegionSet.addRegion(gr);
            calcRegionSet.preComputeAllMutScores();
            calcRegionSetList.add(calcRegionSet);
        }
    }

    public DList<CalcRegionSet> generateCalcGeneRegionSet(List<GenomeRegion> baseRegions) throws IOException {
        if (baseRegions == null || baseRegions.isEmpty()) {
            return null;
        }
        DList<CalcRegionSet> calcRegionSetList = DList.init();
        for (GenomeRegion gr : baseRegions) {
            CalcRegionSet calcRegionSet = new CalcRegionSet();
            calcRegionSet.addRegion(gr);
            calcRegionSet.preComputeAllMutScores();
            calcRegionSetList.add(calcRegionSet);
        }
        return calcRegionSetList;
    }

    public DList<CalcRegionSet> getCalcRegionSetList() {
        return calcRegionSetList;
    }

    public void generateCalcGeneRegionSet(GeneSetAssocSetting geneSetAssocSetting, IndexableSet<String> geneSymbolMap) throws IOException {//generateCalcGeneRegionSet
        generateCalcGeneRegionSet(geneSetAssocSetting.getPath(), geneSetAssocSetting.getThreshold(),
                geneSymbolMap, geneSetAssocSetting.getIdIndex(), geneSetAssocSetting.getUrlIndex(), geneSetAssocSetting.getGeneStartIndex());
    }


    public void generateCalcGeneRegionSet(InteractionSetting interactionSetting, IndexableSet<String> geneSymbolMap) throws IOException {//generateCalcGeneRegionSet
        generateCalcGeneRegionSet(interactionSetting.getInteractionUnitFile(), interactionSetting.getScoreFilterThreshold(),
                geneSymbolMap, -1, -1, 0);
    }

    private void generateCalcGeneRegionSet(LiveFile diepFile, double scoreFilterThreshold, IndexableSet<String> geneSymbolMap,
                                           int idIndex, int urlIndex, int geneStartIndex) throws IOException {//generateCalcGeneRegionSet
        boolean hasHead = false;
        String sep = "\t", geneName; //"\t", ","
        String[] columns;
        String regex = "^-?\\d*\\.?\\d+$";  // 判断最后一列是否为数字，并且允许负数和小数
        int size;
        String[] colnames;

        baseRegions.sort(Comparator.comparing(t -> geneSymbolMap.valueOf(Integer.parseInt(t.getLabel()))));
        IntDList indexes;
        Map<String, IntDList> nameIndexMap = new HashMap<>();
        GenomeRegion gr;
        DList<CalcRegionSet> calcRegionSets = DList.init();
        boolean geneContainInBaseRegions = true;

        for (int i = 0; i < baseRegions.size(); i++) {
            gr = baseRegions.get(i);
            // assume the gene symbols are unique
            nameIndexMap.computeIfAbsent(geneSymbolMap.valueOf(Integer.parseInt(gr.getLabel())), k -> IntDList.init()).add(i);
        }
        try {
            BufferedReader reader;
            String filePath = diepFile.path();
            if (diepFile.path().endsWith(".gz") || diepFile.path().endsWith(".bgz")) {
                FileInputStream fileInputStream = new FileInputStream(filePath);
                GZIPInputStream gzipInputStream = new GZIPInputStream(fileInputStream);
                reader = new BufferedReader(new InputStreamReader(gzipInputStream));
            } else {
                FileReader fileReader = new FileReader(filePath);
                reader = new BufferedReader(fileReader);
            }
            String line;
            if (hasHead) {
                line = reader.readLine();
                colnames = line.split(sep);
            }

            int geneEndIndex = -1;
            while ((line = reader.readLine()) != null) {
                geneContainInBaseRegions = true;
                columns = line.split(sep);
                size = columns.length;
                //assume the final column is the score.
                if (Pattern.matches(regex, columns[size - 1])) {
                    float score = Float.parseFloat(columns[size - 1]);
                    if (score < scoreFilterThreshold) {
                        continue;
                    }
                    geneEndIndex = size - 1;
                } else {
                    geneEndIndex = size;
                }

                DList<IntDList> allIndexes = DList.init();
                for (int i = geneStartIndex; i < geneEndIndex; i++) {
                    geneName = columns[i];
                    if (!nameIndexMap.containsKey(geneName)) {
                        geneContainInBaseRegions = false;
                        break;
                    } else {
                        indexes = nameIndexMap.get(geneName);
                        if (indexes != null) {
                            allIndexes.add(indexes);
                        }
                    }
                }

                if (allIndexes.size() < 2) {
                    continue;
                }

                DList<int[]> combinations = listAllCombinations(allIndexes);
                for (int[] combination : combinations) {
                    CalcRegionSet set;
                    if (idIndex >= 0 && urlIndex >= 0) {
                        set = new CalcRegionSet(columns[idIndex], columns[urlIndex]);
                    } else {
                        set = new CalcRegionSet();
                    }
                    for (int j : combination) {
                        set.addRegion(baseRegions.get(j));
                    }
                    set.preComputeAllMutScores();
                    calcRegionSets.add(set);
                }


            }
            reader.close();
        } catch (IOException e) {
            e.printStackTrace();
        }
        baseRegions.clear();
        calcRegionSetList = calcRegionSets;
        KggAppRuntime.GlobalLogger.info("{} interaction units are loaded from {} for analysis.", calcRegionSetList.size(), diepFile.path());
    }

    private void generateCombinations(List<List<Integer>> allIndexes, int depth, DList<GenomeRegion> current, DList<List<GenomeRegion>> result) {
        if (depth == allIndexes.size()) {
            // TODO?
            result.add(current);
            return;
        }

        for (int num : allIndexes.get(depth)) {
            current.add(baseRegions.get(num));
            generateCombinations(allIndexes, depth + 1, current, result);
            current.remove(current.size() - 1);
        }
    }

    public static DList<int[]> listAllCombinations(List<IntDList> groups) {
        if (groups == null || groups.isEmpty()) {
            return null;
        }

        // 初始化索引数组，用于记录每组当前选择的元素位置
        int[] indices = new int[groups.size()];
        int totalGroups = groups.size();
        DList<int[]> allCombinations = DList.init();
        // 计算所有组合
        while (true) {
            // 根据当前索引数组生成组合
            int[] combination = new int[totalGroups];
            for (int i = 0; i < totalGroups; i++) {
                combination[i] = (groups.get(i).get(indices[i]));
            }
            allCombinations.add(combination);
            // System.out.println(combination);

            // 更新索引数组
            int groupIndex = totalGroups - 1;
            while (groupIndex >= 0) {
                indices[groupIndex]++;
                if (indices[groupIndex] < groups.get(groupIndex).size()) {
                    break;
                } else {
                    indices[groupIndex] = 0;
                    groupIndex--;
                }
            }

            // 如果所有组合都已生成，退出循环
            if (groupIndex < 0) {
                break;
            }
        }
        return allCombinations;
    }


    private static class Test {
        String name;
        String Type;

        public Test(String name) {
            this.name = name;
        }

        public void setType(String type) {
            Type = type;
        }
    }

    public static void main(String[] args) throws IOException {
        String path = "/Volumes/SSD/Data/resource/diep/TAB_NOHEAD_DiffColumns.txt";
        LiveFile diepFile = LiveFile.of(path);
        boolean hasHead = false;
        String sep = "\t", geneName; //"\t", ","
        String[] columns;
        String regex = "^-?\\d*\\.?\\d+$";  // 判断最后一列是否为数字，并且允许负数和小数
        int size;
        float scoreFilterThreshold = 0.1f;
        IndexableSet<String> geneSymbolMap = new LinkedSet<>();
        String[] colnames;

        DList<Test> testList = DList.init();
        testList.add(new Test("A1BG"));
        testList.add(new Test("A2M"));
        testList.add(new Test("RET"));
        testList.add(new Test("ACTA2"));
        testList.add(new Test("ACTN1"));
        testList.add(new Test("AKT1"));
        testList.add(new Test("AKT1"));
        testList.get(0).setType("Type1");
        testList.get(1).setType("Type1");
        testList.get(2).setType("Type2");
        testList.get(3).setType("Type1");
        testList.get(4).setType("Type2");
        testList.get(5).setType("Type1");
        testList.get(6).setType("Type2");

        testList.sort(Comparator.comparing(t -> t.name));
        DList<Integer> indexes;
        Map<String, DList<Integer>> nameIndexMap = new HashMap<>();
        for (int i = 0; i < testList.size(); i++) {
            Test test = testList.get(i);
            nameIndexMap.computeIfAbsent(test.name, k -> DList.init()).add(i);
        }


        try (BufferedReader reader = new BufferedReader(new FileReader(path))) {
            String line;
            if (hasHead) {
                line = reader.readLine();
                colnames = line.split(sep);
            }


            while ((line = reader.readLine()) != null) {
                columns = line.split(sep);
                size = columns.length;
                if (Pattern.matches(regex, columns[size - 1])) {
                    float score = Float.parseFloat(columns[size - 1]);
                    if (score < scoreFilterThreshold) {
                        continue;
                    }

                    for (int i = 0; i < size - 1; i++) {
                        geneName = columns[i];
                        if (nameIndexMap.containsKey(geneName)) {
                            indexes = nameIndexMap.get(geneName);
                            for (int index : indexes) {
                                System.out.println(testList.get(index).name + "__" + testList.get(index).Type);
                            }
                        }
                    }
                }
            }
        } catch (IOException e) {
            e.printStackTrace();
        }

    }

//    TextRecordReader.Builder builder = new TextRecordReader.Builder(diepFile).
//            setSeparator(new CustomSeparator(new BiConsumer<Bytes, DList<Bytes>>() {
//                byte separator = -1;
//
//                @Override
//                public void accept(Bytes byteCode, DList<Bytes> byteCodes) {
//                    if (separator == (byte) -1) {
//                        if (byteCode.indexOf(Constant.TAB) != -1) {
//                            separator = Constant.TAB;
//                        } else if (byteCode.indexOf(Constant.BLANK) != -1) {
//                            separator = Constant.BLANK;
//                        } else if (byteCode.indexOf(',') != -1) {
//                            separator = ',';
//                        }
//                    }
//                    byteCode.splitTo(separator, byteCodes);
//                }
//            }));
//
//        if(hasHead){
//        builder.setHeaderParser((values, separator, header) -> {
//            DList<Bytes> firstLine = separator.accept(values);
//            IHeaderParser.FIRST_LINE.parse(values, separator, header);
//            return true;
//        });
//    }else {
//        builder.setHeaderParser(IHeaderParser.NO_HEADER_LINE);
//    }
//
//    TextRecordReader reader = builder.build();
//    TextRecord record;
//    float scoreFilterThreshold = 0.1f;
//    int size;
//        while((record = reader.read()) != null){
//        size = record.size();
//        Bytes iBytes = record.get(size - 1);
//        // 正则表达式匹配整数或浮点数
//        String regex = "^-?\\d*\\.?\\d+$";  // 允许负数和小数
//        if(Pattern.matches(regex, iBytes.toString())){
//            float score = Float.parseFloat(iBytes.toString());
//            if (score < scoreFilterThreshold) {
//                continue;
//            }
//            for (int i = 0; i < size; i++) {
//                System.out.println(record.get(i));
//            }
//
//        }
//    }

    public IndexableSet<String> generateCalcGeneRegionSet0(InteractionSetting interactionSetting, IndexableSet<String> geneSymbolMap) throws IOException {
        IndexableSet<String> newGeneSymbolMap = new LinkedSet<>();
        LiveFile diepFile = interactionSetting.getInteractionUnitFile();
        TextRecordReader reader = TextRecordReader.setInput(diepFile).
                setHeaderParser((values, separator, header) -> {
                    IHeaderParser.FIRST_LINE.parse(values, separator, header);
                    return true;
                })
                .setSeparator(new OrderSeparator())
                .instance();

        DList<GenomeRegion> tmpRegions = DList.init();
        DList<CalcRegionSet> calcRegionSets = DList.init();
        baseRegions.sort((region1, region2) -> {
            int label1 = Integer.parseInt(region1.getLabel());
            int label2 = Integer.parseInt(region2.getLabel());
            String gene1 = geneSymbolMap.valueOf(label1);
            String gene2 = geneSymbolMap.valueOf(label2);
            return gene1.compareTo(gene2);
        });
        int geneIndex = 0;
        GenomeRegion currentGene = baseRegions.get(geneIndex);
        String currentGeneName = geneSymbolMap.valueOf(Integer.parseInt(currentGene.getLabel()));
        TextRecord record;
        double scoreFilterThreshold = interactionSetting.getScoreFilterThreshold();
        while ((record = reader.read()) != null) {

            float score = Float.parseFloat(record.get("Digene_Score").toString());
            if (score < scoreFilterThreshold) {
                continue;
            }

            String aGeneName = record.get("GeneA").toString();
            String bGeneName = record.get("GeneB").toString();

            if (currentGeneName == null) {
                continue;
            }

            while (geneIndex < baseRegions.size() && aGeneName.compareTo(currentGeneName) > 0) {
                // 当前基因名字已经比geneA小，继续检查下一个基因
                geneIndex++;
                if (geneIndex < baseRegions.size()) {
                    currentGene = baseRegions.get(geneIndex);
                    currentGeneName = geneSymbolMap.valueOf(Integer.parseInt(currentGene.getLabel()));
                }
            }

            if (aGeneName.compareTo(currentGeneName) > 0) {
                continue;
            }


            if (aGeneName.equals(currentGeneName)) {
                // 如果找到了对应的基因，查找第二个基因
                GenomeRegion gene1 = baseRegions.get(geneIndex);  // 根据索引获取gene1
                // 如果第二个基因名字在genes中找到
                String bGeneLabel = String.valueOf(geneSymbolMap.indexOf(bGeneName));
                if (!bGeneLabel.equals("-1")) {
                    GenomeRegion gene2 = findGeneByLabel(baseRegions, bGeneLabel, geneSymbolMap);
                    // 如果两个基因都存在，添加到结果列表
                    if (gene2 != null) {
                        CalcRegionSet calcRegionSet = new CalcRegionSet();
                        calcRegionSet.addRegion(gene1);
                        calcRegionSet.addRegion(gene2);
                        calcRegionSets.add(calcRegionSet);

                        String geneName = calcRegionSet.getAllRegionNameFull(geneSymbolMap);
                        newGeneSymbolMap.add(geneName);
                    }
                }
            }
        }
        newGeneSymbolMap.addAll(geneSymbolMap);
        baseRegions.clear();
        baseRegions.addAll(tmpRegions);
        calcRegionSetList = calcRegionSets;
        tmpRegions.clear();
        return newGeneSymbolMap;
    }

    private GenomeRegion findGeneByLabel(List<GenomeRegion> genes, String geneLabel, IndexableSet<String> geneSymbolMap) {
        int left = 0;
        int right = genes.size() - 1;

        while (left <= right) {
            int mid = left + (right - left) / 2;
            int compare = 0;
            try {
                compare = geneSymbolMap.valueOf(Integer.parseInt(genes.get(mid).getLabel())).
                        compareTo(geneSymbolMap.valueOf(Integer.parseInt(geneLabel)));
            } catch (Exception e) {
                System.out.println(mid + "__" + geneLabel);

            }

            if (compare == 0) {
                return genes.get(mid);
            } else if (compare < 0) {
                left = mid + 1;
            } else {
                right = mid - 1;
            }
        }

        return null;
    }

//
//    public void assignVars2GenesWithThreadPool(String adjustedACMeta, String caseACMeta, File varAnnotFile, String mutationSubjectField, String mutationCountField,
//                                               String mutationScoreCountField, String mutationSubjectControlField, String mutationCountControlField,
//                                               DList<String> addedValueFields, IndexableSet<String> geneSymbMap,
//                                               Map<Integer, Map<Integer, int[]>> geneSubRegionLength, boolean uniqeSubjectInARegion, int threadNum,
//                                               boolean scanBySizeORLength, float pValueInRegion) throws IOException, REngineException, REXPMismatchException {
//
//        ECCTable manager = new ECCTable(varAnnotFile);
//        File geneAnnotationFile = FileUtils.getSubFile(varAnnotFile.getParentFile().getParentFile(), "/AssignVar2GeneTask/genes.annot.hg38.ecc");
//
//        Map<String, GenomeRegion> geneRegionMap = readAssignedVarPointersOfGenes(geneAnnotationFile);
//
//        DList<GenomeRegion> geneRegions = DList.copyOf(geneRegionMap.values());
//        geneRegions.sort(Comparator.comparingLong(GenomeRegion::getStartPointer).thenComparingLong(GenomeRegion::getEndPointer));
//        // ProcessBar bar = new ProcessBar().setUnit("variants").start();
//        LongDList pointersAnnotFile = LongDList.init();
//        int geneNum = geneRegions.size(), size;
//
//
//        Int64RangeList pb;
//        Variant annotVariant;
//        String[] necessaryFields = new String[]{"GTY_SUM@RefHomGtyNum_CASE", "GTY_SUM@HetGtyNum_CASE", "GTY_SUM@AltHomGtyNum_CASE", "GTY_SUM@RefHomGtyNum_CONTROL", "GTY_SUM@HetGtyNum_CONTROL",
//                "GTY_SUM@AltHomGtyNum_CONTROL", "GTY_SUM@COUNT_ALT_CASE", "GTY_SUM@COUNT_ALT_CONTROL"};
//        DList<String> neededFields = DList.wrap(necessaryFields);
//        neededFields.add(mutationSubjectField);
//        neededFields.add(mutationSubjectControlField);
//        neededFields.add(mutationScoreCountField);
//        neededFields.add(adjustedACMeta);
//        neededFields.addAll(addedValueFields);
//
//        VariantReader annotReader = new VariantReader(new GECCInputOption(manager, false, false).addFields(neededFields));
//        DList<Variant> variantsTmp = DList.init();
//        boolean isIntArray = manager.getField(mutationSubjectField).type() == FieldType.int32List;
//        GenomeRegion gr;
//
//        baseRegions = DList.init();
//        float scale = 1000f;
//
//        DynamicScanWindows dynamicScanWindows = DynamicScanWindows.getInstance();
//        dynamicScanWindows.setMeta(caseACMeta, adjustedACMeta);
//        dynamicScanWindows.setFDRCutoff(pValueInRegion);
//        boolean needScan;
//
//        // int nThreads, int bufferSize, int pipelinePoolSize
//        final ThreadQueue geneThreadqueue = new ThreadQueue(threadNum);
//
//        BlockingQueue<GenomeRegion> genomeRegionQueue = new LinkedBlockingQueue<>();
//        CollectGeneVariantsThread collectGeneVariantsThread;
//        DynamicScanWindows.DynamicScanThread dynamicScanThread;
//         KggAppRuntime.GlobalLogger.info("Assigning variants to genes...");
//        for (int i = 0; i < geneNum; i++) {
//            GenomeRegion gene = geneRegions.get(i);
//            pb = gene.getOutcomeVarPointers();
////            if (gene.getType() != 0) continue;
////            String name = geneSymbolMap.valueOf(Integer.parseInt(gene.getLabel()));
////            if (!name.equals("RET")) {
////                continue;
//////                int sss = 0;
////            }
//            //•	codingExon: 0
//            // the other we only consider canonical transcripts
////            •	utr5: 1
////            •	utr3: 2
////            •	upstream:3
////            •	downstream: 4
////            •	otherRegions: 5
////            •	intronXRegions:6+X(from 0) because  an intron is usually vary long
//            pointersAnnotFile.clear();
//            if (pb == null) {
//                continue;
//            }
//
//            TLongIterator pbIters = pb.iterator();
//            while (pbIters.hasNext()) {
//                long pointer = pbIters.next();
//                pointersAnnotFile.add(pointer);
//            }
//            if (pointersAnnotFile.isEmpty()) {
//                continue;
//            }
//            pointersAnnotFile.sort();
//            size = pointersAnnotFile.size();
//            variantsTmp.clear();
//            for (int m = 0; m < size; m++) {
//                annotReader.seek(pointersAnnotFile.get(m));
//                annotVariant = annotReader.read();
//                variantsTmp.add(annotVariant);
//            }
//            if (variantsTmp.isEmpty()) {
//                continue;
//            }
//
//            if (scanBySizeORLength) {
//                needScan = dynamicScanWindows.judgeBySize(variantsTmp);
//            } else {
//                needScan = dynamicScanWindows.judgeByLength(variantsTmp);
//            }
//
//
//            needScan = false;
//
//
//            if (needScan) {
//                dynamicScanThread = new DynamicScanWindows.DynamicScanThread() {
//                    @Override
//                    public void fireTaskComplete() {
//                        if (scanSignificant()) {
//                            genomeRegionQueue.addAll(getResultRegions());
//
//                            changeGeneSubRegionLength(geneSubRegionLength, geneSymbMap);
//                        }
//                    }
//
//                };
//
//                dynamicScanThread.setTask(variantsTmp, gene, scanBySizeORLength);
//                geneThreadqueue.addTask(dynamicScanThread);
//            }
//        }
//
//        geneThreadqueue.await();
//        while (!genomeRegionQueue.isEmpty()) {
//            GenomeRegion genomeRegion = genomeRegionQueue.poll();
//            collectGeneVariantsThread = new CollectGeneVariantsThread(addedValueFields, mutationSubjectField,
//                    uniqeSubjectInARegion, isIntArray, mutationCountField, mutationScoreCountField, true, adjustedACMeta) {
//                @Override
//                public void fireTaskComplete() {
//                    if (newGeneRegion != null && baseRegions != null) {
//                        synchronized (geneThreadqueue) {
//                            baseRegions.add(newGeneRegion);
//                        }
//                    }
//                }
//            };
//            collectGeneVariantsThread.setGene(genomeRegion.getVariants(), genomeRegion);
//            collectGeneVariantsThread.setMutationCountControlField(mutationCountControlField);
//            collectGeneVariantsThread.setMutationControlSubjectField(mutationSubjectControlField);
//            //Note the thread will automatically be blocked according to the specified number
//            geneThreadqueue.addTask(collectGeneVariantsThread);
//        }
//        geneThreadqueue.await();
//
//        for (int i = 0; i < geneNum; i++) {
//            GenomeRegion gene = geneRegions.get(i);
//            pb = gene.getOutcomeVarPointers();
//
//            //•	codingExon: 0
//            // the other we only consider canonical transcripts
////            •	utr5: 1
////            •	utr3: 2
////            •	upstream:3
////            •	downstream: 4
////            •	otherRegions: 5
////            •	intronXRegions:6+X(from 0) because  an intron is usually vary long
//            pointersAnnotFile.clear();
//            if (pb == null) {
//                continue;
//            }
//
//            TLongIterator pbIters = pb.iterator();
//            while (pbIters.hasNext()) {
//                long pointer = pbIters.next();
//                pointersAnnotFile.add(pointer);
//            }
//            if (pointersAnnotFile.isEmpty()) {
//                continue;
//            }
//            pointersAnnotFile.sort();
//            size = pointersAnnotFile.size();
//            variantsTmp.clear();
//            for (int m = 0; m < size; m++) {
//                annotReader.seek(pointersAnnotFile.get(m));
//                annotVariant = annotReader.read();
//                variantsTmp.add(annotVariant);
//            }
//            if (variantsTmp.isEmpty()) {
//                continue;
//            }
//
//            if (scanBySizeORLength) {
//                needScan = dynamicScanWindows.judgeBySize(variantsTmp);
//            } else {
//                needScan = dynamicScanWindows.judgeByLength(variantsTmp);
//            }
//
//            needScan = false;
//
//            if (!needScan) {
//                collectGeneVariantsThread = new CollectGeneVariantsThread(addedValueFields, mutationSubjectField,
//                        uniqeSubjectInARegion, isIntArray, mutationCountField, mutationScoreCountField, true, adjustedACMeta) {
//                    @Override
//                    public void fireTaskComplete() {
//                        if (newGeneRegion != null && baseRegions != null) {
//                            synchronized (geneThreadqueue) {
//                                baseRegions.add(newGeneRegion);
//                            }
//                        }
//                    }
//                };
//                collectGeneVariantsThread.setGene(variantsTmp, gene);
//                //Note the thread will automatically be blocked according to the specified number
//                geneThreadqueue.addTask(collectGeneVariantsThread);
//            }
//        }
//
//        geneThreadqueue.close();
//        int geneSize = baseRegions.size();
//        String chooseOne = "VariantsDensity";//"RegionLength", "VariantsDensity"
//        addedValueFields.add(chooseOne);
//
//        Map<Integer, int[]> typeLength;
//        int[] length;
//        labelRegionMap = new THashMap<>(geneSize);
//        DList<GenomeRegion> allRegionsTmp = DList.init(geneSize);
//        String regionLabel;
//        double variantDensity = 0, tmpLength = 0;
//
//        for (int i = 0; i < geneSize; i++) {
//            gr = baseRegions.get(i);
//            regionLabel = gr.getLabel() + "#" + gr.getType();
//            if (labelRegionMap.containsKey(regionLabel)) {
//                //Note some genes may be on two different chromosomes. eg., RPL21
//                continue;
//            }
//            double[] featureScores = gr.getRegionScores();
//            double[] featureScores1 = new double[featureScores.length + 1];
//            System.arraycopy(featureScores, 0, featureScores1, 0, featureScores.length);
//            typeLength = geneSubRegionLength.get(Integer.parseInt(gr.getLabel()));
//            int typeLengthSize = typeLength == null ? 0 : typeLength.size();
////            •	codingExon: 0
////            •	utr5: 1
////            •	utr3: 2
////            •	upstream:3
////            •	downstream: 4
////            •	otherRegions: 5
////            •	intronXRegions:10+X(from 1) because  an intron is usually vary long
//            if (typeLength == null) {
//                featureScores1[featureScores.length] = 0;
//            } else {
//                length = typeLength.get(gr.getType());
//                if (length == null) {
//                    featureScores1[featureScores.length] = 0;
//                } else {
//                    // UpStream、DownStream的长度一般为1
//                    tmpLength = length[0] / scale == 1 ? (gr.getEnd() - gr.getStart() + 1) / scale : length[0] / scale;
//                    variantDensity = ((double) gr.getMutCountScoreListRef().size() / 2) / tmpLength;
//
//                    switch (chooseOne) {
//                        case "RegionLength":
//                            featureScores1[featureScores.length] = tmpLength;
//                            break;
//                        case "VariantsDensity":
//                            featureScores1[featureScores.length] = variantDensity;
//                            break;
//                        default:
//                            throw new IllegalStateException("Unexpected value: " + chooseOne);
//                    }
//                }
//            }
//            gr.setRegionScores(featureScores1);
//            allRegionsTmp.add(gr);
//            labelRegionMap.put(regionLabel, gr);
//        }
//        baseRegions.clear();
//        baseRegions.addAll(allRegionsTmp);
//        allRegionsTmp.clear();
//    }

    HashMap<String, DList<GenomeRegion>> separateRegionMap = new HashMap<>();
    HashMap<String, DList<CalcRegionSet>> separateRegionSetMap = new HashMap<>();

    public HashMap<String, DList<GenomeRegion>> getSeparateRegionMap() {
        return this.separateRegionMap;
    }

    public HashMap<String, DList<CalcRegionSet>> getSeparateRegionSetMap() {
        return this.separateRegionSetMap;
    }

    public void separateRegionSets() {
//            •	codingExon: 0
//            •	utr5: 1
//            •	utr3: 2
//            •	upstream:3
//            •	downstream: 4
//            •	otherRegions: 5
//            •	intronXRegions:6+X(from 0)
         KggAppRuntime.GlobalLogger.info("Separating Regions...");
        String[] typeArray = new String[]{"CodingExon", "UTR5", "UTR3", "UpStream", "DownStream", "OtherRegions", "Intron"};
        int typeIndex, regionType;
        String key;
        DynamicScanWindows dynamicScanWindows = DynamicScanWindows.getInstance();
        boolean needScan = dynamicScanWindows.isUseScan();

        for (GenomeRegion gr : baseRegions) {
            regionType = gr.getType();
            typeIndex = needScan ? regionType % dynamicScanWindows.getScale() : regionType;
            if (typeIndex >= 6) {
                typeIndex = 6;
            }
            key = typeArray[typeIndex];

            if (!separateRegionSetMap.containsKey(key)) {
                separateRegionSetMap.put(key, DList.init());
            }

            separateRegionSetMap.put(key, DList.init());
            CalcRegionSet calcRegionSet = new CalcRegionSet();
            calcRegionSet.addRegion(gr);
            separateRegionSetMap.get(key).add(calcRegionSet);
        }
        baseRegions.clear();
    }


    public void separateRegions() {
//            •	codingExon: 0
//            •	utr5: 1
//            •	utr3: 2
//            •	upstream:3
//            •	downstream: 4
//            •	otherRegions: 5
//            •	intronXRegions:6+X(from 0)
         KggAppRuntime.GlobalLogger.info("Separating Regions...");
        String[] typeArray = new String[]{"CodingExon", "UTR5", "UTR3", "UpStream", "DownStream", "OtherRegions", "Intron"};
        int typeIndex, regionType;
        String key;
        DynamicScanWindows dynamicScanWindows = DynamicScanWindows.getInstance();
        boolean needScan = dynamicScanWindows.isUseScan();

        for (GenomeRegion gr : baseRegions) {
            regionType = gr.getType();
            typeIndex = needScan ? regionType % dynamicScanWindows.getScale() : regionType;
            if (typeIndex >= 6) {
                typeIndex = 6;
            }
            key = typeArray[typeIndex];
            if (!separateRegionMap.containsKey(key)) {
                separateRegionMap.put(key, DList.init());
            }
            separateRegionMap.get(key).add(gr);
        }
        baseRegions.clear();
    }

    private static BufferedReader openTextFileReader(File file) throws IOException {
        String filePath = file.getCanonicalPath();
        if (filePath.endsWith(".gz") || filePath.endsWith(".bgz")) {
            return new BufferedReader(new InputStreamReader(new GZIPInputStream(new FileInputStream(file))));
        }
        return new BufferedReader(new FileReader(file));
    }

    public void appendPredictor(File predictorFile, DList<String> varFeatureNames) throws IOException {
        if (predictorFile == null || !predictorFile.isFile()) {
            KggAppRuntime.GlobalLogger.warn("Gene predictor file is missing: {}", predictorFile);
            return;
        }
        if (labelRegionMap == null || labelRegionMap.isEmpty()) {
            KggAppRuntime.GlobalLogger.warn("No gene regions loaded; skip appendPredictor for {}", predictorFile);
            return;
        }
        if (geneSymbolMap == null) {
            throw new IOException("geneSymbolMap must be set before appendPredictor");
        }

        BufferedReader reader = openTextFileReader(predictorFile);
        String headerLine = reader.readLine();
        if (headerLine == null) {
            reader.close();
            return;
        }
        String[] headers = headerLine.trim().split("\t");
        if (headers.length < 2) {
            reader.close();
            throw new IOException("Gene predictor file must contain a header with gene column and at least one predictor column: " + predictorFile);
        }

        int predictorCount = headers.length - 1;
        for (int i = 1; i < headers.length; i++) {
            varFeatureNames.add(headers[i].trim());
        }

        Set<String> genesInFile = new HashSet<>();
        Set<String> genesWithMissingPredictor = new HashSet<>();
        Map<String, double[]> completePredictors = new THashMap<>();

        String line;
        while ((line = reader.readLine()) != null) {
            line = line.trim();
            if (line.isEmpty()) {
                continue;
            }
            String[] columns = line.split("\t", -1);
            if (columns.length < headers.length) {
                continue;
            }
            String geneName = columns[0].trim();
            if (geneName.isEmpty()) {
                continue;
            }
            genesInFile.add(geneName);

            double[] predictorValues = new double[predictorCount];
            boolean hasMissing = false;
            for (int c = 0; c < predictorCount; c++) {
                String cell = columns[c + 1].trim();
                if (cell.isEmpty()) {
                    hasMissing = true;
                    break;
                }
                try {
                    predictorValues[c] = Double.parseDouble(cell);
                    if (Double.isNaN(predictorValues[c]) || Double.isInfinite(predictorValues[c])) {
                        hasMissing = true;
                        break;
                    }
                } catch (NumberFormatException e) {
                    hasMissing = true;
                    break;
                }
            }
            if (hasMissing) {
                genesWithMissingPredictor.add(geneName);
                completePredictors.remove(geneName);
            } else if (!genesWithMissingPredictor.contains(geneName)) {
                completePredictors.put(geneName, predictorValues);
            }
        }
        reader.close();

        Set<GenomeRegion> regionsToRemove = new HashSet<>();
        Set<String> warnedAbsentGenes = new HashSet<>();
        Set<String> warnedMissingGenes = new HashSet<>();
        int assignedGenes = 0;

        for (GenomeRegion gr : labelRegionMap.values()) {
            String geneName = geneSymbolMap.valueOf(Integer.parseInt(gr.getLabel()));
            if (!genesInFile.contains(geneName)) {
                regionsToRemove.add(gr);
                if (warnedAbsentGenes.add(geneName)) {
                    KggAppRuntime.GlobalLogger.warn("Removing region(s) for gene {}: not found in predictor file {}", geneName, predictorFile);
                }
                continue;
            }
            if (genesWithMissingPredictor.contains(geneName)) {
                regionsToRemove.add(gr);
                if (warnedMissingGenes.add(geneName)) {
                    KggAppRuntime.GlobalLogger.warn("Removing region(s) for gene {}: missing predictor value(s) in {}", geneName, predictorFile);
                }
                continue;
            }

            double[] predictorValues = completePredictors.get(geneName);
            if (predictorValues == null) {
                regionsToRemove.add(gr);
                if (warnedMissingGenes.add(geneName)) {
                    KggAppRuntime.GlobalLogger.warn("Removing region(s) for gene {}: missing predictor value(s) in {}", geneName, predictorFile);
                }
                continue;
            }

            double[] featureScores = gr.getRegionScores();
            if (featureScores == null) {
                regionsToRemove.add(gr);
                if (warnedMissingGenes.add(geneName)) {
                    KggAppRuntime.GlobalLogger.warn("Removing region {}#{} for gene {}: region scores are unavailable", gr.getLabel(), gr.getType(), geneName);
                }
                continue;
            }

            double[] extendedScores = new double[featureScores.length + predictorCount];
            System.arraycopy(featureScores, 0, extendedScores, 0, featureScores.length);
            System.arraycopy(predictorValues, 0, extendedScores, featureScores.length, predictorCount);
            gr.setRegionScores(extendedScores);
            assignedGenes++;
        }

        for (GenomeRegion gr : regionsToRemove) {
            labelRegionMap.remove(gr.getLabel() + "#" + gr.getType());
            if (baseRegions != null) {
                baseRegions.remove(gr);
            }
        }

        KggAppRuntime.GlobalLogger.info("{} gene region(s) assigned {} predictor column(s) from {}; {} region(s) removed due to absent or incomplete predictor data",
                assignedGenes, predictorCount, predictorFile, regionsToRemove.size());
    }

    public void appendInteraction(List<String> varFeatureNames, String interAct1, String interAct2) throws
            Exception {
        int index1 = -1, index2 = -1;
        int size = varFeatureNames.size();
        for (int i = 0; i < size; i++) {
            if (varFeatureNames.get(i).equals(interAct1)) {
                index1 = i;
            } else if (varFeatureNames.get(i).equals(interAct2)) {
                index2 = i;
            }
            if (index1 >= 0 && index2 >= 0) {
                break;
            }
        }
        if (index1 < 0 || index2 < 0) {
            if (index1 < 0) {
                throw new Exception("Unknown name " + interAct1 + " for the interaction!");
            } else {
                throw new Exception("Unknown name " + interAct2 + " for the interaction!");
            }
        }
        varFeatureNames.add(interAct1 + "_" + interAct2);

        for (Map.Entry<String, GenomeRegion> entry : labelRegionMap.entrySet()) {
            GenomeRegion gr = entry.getValue();
            if (gr == null) {
                continue;
            }
            double[] featureScores = gr.getRegionScores();
            if (featureScores == null) {
                continue;
            }

            if (featureScores.length < size) {
                continue;
            }

            double[] featureScores1 = new double[featureScores.length + 1];
            Arrays.fill(featureScores1, 0);
            System.arraycopy(featureScores, 0, featureScores1, 0, featureScores.length);
            featureScores1[featureScores.length] = featureScores[index1] * featureScores[index2];
            gr.setRegionScores(featureScores1);
        }


        //  KggAppRuntime.GlobalLogger.info("{} genes are assigned frequency scores", inc);
    }

    public static Map<String, GenomeRegion> readAssignedVarPointersOfGenes(File geneVarAnnotFile) throws IOException {
        ECCReader reader = new ECCReader(new ECCTable(geneVarAnnotFile));

        Map<String, GenomeRegion> chromGeneRegions = new THashMap<>();

        IRecord record;
        try {
            int regionTypeID, symbolID, startPos, endPos;
            String label;
            Chromosome chomID;
            Int64RangeList pointers;
            Int64RangeList pb;
            long startP, endP, pointer;
            TLongIterator pbIters;
            while ((record = reader.read()) != null) {
                symbolID = record.get("Basic@SymbolID");
                regionTypeID = record.get("Basic@GeneSubRegionTypeID");
                chomID = record.get("Basic@Chromosome");
                startPos = record.get("Basic@Start");
                endPos = record.get("Basic@End");
                GenomeRegion gr = new GenomeRegion(String.valueOf(symbolID));
                gr.setType(regionTypeID);
                gr.setCoordinate(chomID, startPos, endPos);
                pointers = record.get("Basic@OutcomeVarPointers");
                gr.setOutcomeVarPointers(pointers);
                pb = gr.getOutcomeVarPointers();
                startP = Long.MAX_VALUE;
                endP = Long.MIN_VALUE;
                pbIters = pb.iterator();
                while (pbIters.hasNext()) {
                    pointer = pbIters.next();
                    if (startP > pointer) {
                        startP = pointer;
                    }
                    if (endP < pointer) {
                        endP = pointer;
                    }
                }

                pointers = record.get("Basic@ExplainVarPointers");
                gr.setExplainVarPointers(pointers);
                pb = gr.getExplainVarPointers();
                if (pb != null) {
                    pbIters = pb.iterator();
                    while (pbIters.hasNext()) {
                        pointer = pbIters.next();
                        if (startP > pointer) {
                            startP = pointer;
                        }
                        if (endP < pointer) {
                            endP = pointer;
                        }
                    }
                }


                gr.setStartPointer(startP);
                gr.setEndPointer(endP);
                label = symbolID + "#" + regionTypeID;
                chromGeneRegions.put(label, gr);
            }

            reader.close();
        } catch (Exception e) {
            e.printStackTrace();
            String info = (e.getMessage() + " when loading gene feature file.");
             KggAppRuntime.GlobalLogger.error(info);
            //System.err.printf("INFO    %s%n", info);
        }
        //  KggAppRuntime.GlobalLogger.info("{} genes with variants are loaded", chromGeneRegions.size());
        return chromGeneRegions;

    }


    public boolean appendRefFreqScore2GeneRegions(File geneFreqScoreFile, String[] scoreFieldNames, String[]
            freqFieldNames, int caseNum) throws IOException {
        ECCReader reader = new ECCReader(new ECCTable(geneFreqScoreFile));

        IRecord record;
        FloatDList refFreqScoreArray;
        int count = 0;
        int nonMissing = 0;
        try {
            int geneID, regionID;
            GenomeRegion gr;

            int[] valNum = null;
            float[] avgScores = null, avgFreqs = null;
            float[] scoreArray, freqArray;
            String label;
            while ((record = reader.read()) != null) {
                // 没有进行count的计算
                geneID = record.get("Basic@SymbolID");
                regionID = record.get("Basic@GeneSubRegionTypeID");
                label = geneID + "#" + regionID;

                gr = labelRegionMap.get(label);
                if (gr == null) {
                    continue;
                }
                // System.out.println(label);
                avgScores = null;
                avgFreqs = null;
                for (String scoreFieldName : scoreFieldNames) {
                    if (scoreFieldName == null) {
                        avgScores = new float[1];
                        Arrays.fill(avgScores, 1);
                        valNum = new int[1];
                        Arrays.fill(valNum, 1);
                        //it means no weight for all variants
                        continue;
                    }
                    //it denotes scores of all variants in this region
                    scoreArray = record.get(scoreFieldName);
                    if (avgScores == null) {
                        avgScores = new float[scoreArray.length];
                        Arrays.fill(avgScores, 0);
                        valNum = new int[scoreArray.length];
                        Arrays.fill(valNum, 0);
                    }
                    for (int j = 0; j < scoreArray.length; j++) {
                        if (!Float.isNaN(scoreArray[j])) {
                            valNum[j]++;
                            avgScores[j] += scoreArray[j];
                            nonMissing++;
                        }
                    }
                }
                for (int j = 0; j < avgScores.length; j++) {
                    assert valNum != null;
                    if (valNum[j] > 0) {
                        avgScores[j] /= valNum[j];
                    } else {
                        avgScores[j] = Float.NaN;
                    }
                }

                for (String freqFieldName : freqFieldNames) {
                    //it denotes scores of all variants in this region
                    freqArray = record.get(freqFieldName);
                    if (avgFreqs == null) {
                        avgFreqs = new float[freqArray.length];
                        Arrays.fill(avgFreqs, 0);
                        valNum = new int[freqArray.length];
                        Arrays.fill(valNum, 0);
                    }
                    for (int j = 0; j < freqArray.length; j++) {
                        //Usaully NA freq means zeor freq
                        if (!Float.isNaN(freqArray[j])) {
                            avgFreqs[j] += freqArray[j];
                        }
                        valNum[j]++;
                    }
                }
                for (int j = 0; j < Objects.requireNonNull(avgFreqs).length; j++) {
                    if (valNum[j] >= 0) {
                        avgFreqs[j] /= valNum[j];
                    } else {
                        avgFreqs[j] = Float.NaN;
                    }
                }

                refFreqScoreArray = FloatDList.init();
                for (int i = 0; i < avgFreqs.length; i++) {
                    refFreqScoreArray.add(avgFreqs[i] * caseNum * 2);
                    //not when no scores are assigned, there is only one  avgScore with 1 value
                    refFreqScoreArray.add(avgScores[i % avgScores.length]);
                }
                gr.setMutCountScoreListRef(refFreqScoreArray);
                gr.calcMidMutScoreControl();
                count++;
            }

            reader.close();
        } catch (Exception e) {
            e.printStackTrace();
            String info = (e.getMessage() + " when loading gene feature file.");
             KggAppRuntime.GlobalLogger.error(info);
            //System.err.printf("INFO    %s%n", info);
        }
         KggAppRuntime.GlobalLogger.info("{} gene regions are assigned frequency scores", count);
        return nonMissing != 0;
    }

    public void appendRefFreqScore2GeneRegions(File geneFreqScoreFile, String scoreFieldName, String[]
            freqFieldNames, int caseNum) throws IOException {
        ECCReader reader = new ECCReader(new ECCTable(geneFreqScoreFile));

        IRecord record;
        FloatDList refFreqScoreArray;
        int count = 0;
        int nonMissing = 0;

        try {
            int geneID, regionID;
            GenomeRegion gr;
            float[] avgFreqs = null;
            FloatDList scoreArray = null, freqArray;
            int[] valNum = null;
            String label;
            while ((record = reader.read()) != null) {
                // 没有进行count的计算
                geneID = record.get("Basic@SymbolID");
                regionID = record.get("Basic@GeneSubRegionTypeID");
                label = geneID + "#" + regionID;

                gr = labelRegionMap.get(label);
                if (gr == null) {
                    continue;
                }
                // System.out.println(label);

                avgFreqs = null;

                if (scoreFieldName != null) {
                    //it denotes scores of all variants in this region
                    scoreArray = record.get(scoreFieldName);
                }

                for (String freqFieldName : freqFieldNames) {
                    //it denotes scores of all variants in this region
                    freqArray = record.get(freqFieldName);
                    if (avgFreqs == null) {
                        avgFreqs = new float[freqArray.size()];
                        Arrays.fill(avgFreqs, 0);
                        valNum = new int[freqArray.size()];
                        Arrays.fill(valNum, 0);
                    }
                    for (int j = 0; j < avgFreqs.length; j++) {
                        //Usually NA freq means zero freq
                        if (!Float.isNaN(freqArray.get(j))) {
                            avgFreqs[j] += freqArray.get(j);
                        }
                        valNum[j]++;
                    }

                }
                for (int j = 0; j < Objects.requireNonNull(avgFreqs).length; j++) {
                    if (valNum[j] >= 0) {
                        avgFreqs[j] /= valNum[j];
                    } else {
                        avgFreqs[j] = Float.NaN;
                    }
                }

                refFreqScoreArray = FloatDList.init();
                if (scoreFieldName != null) {
                    for (int i = 0; i < avgFreqs.length; i++) {
                        // refFreqScoreArray.add(avgFreqs[i]);
                        refFreqScoreArray.add(avgFreqs[i] * caseNum * 2);
                        refFreqScoreArray.add(scoreArray.get(i));
                    }
                } else {
                    for (float avgFreq : avgFreqs) {
                        refFreqScoreArray.add(avgFreq * caseNum * 2);
                        //not when no scores are assigned, there is only one  avgScore with 1 value
                        refFreqScoreArray.add(1f);
                    }
                }
                gr.setMutCountScoreListRef(refFreqScoreArray);
                // gr.calcMidMutScoreControl();
                count++;
            }

            reader.close();
        } catch (Exception e) {
            e.printStackTrace();
            String info = (e.getMessage() + " when loading gene feature file.");
             KggAppRuntime.GlobalLogger.error(info);
            //System.err.printf("INFO    %s%n", info);
        }
         KggAppRuntime.GlobalLogger.info("{} gene regions are assigned frequency scores", count);
    }


    private void addVar2RegionalPredictorScores(List<Variant> regionVariants, GenomeRegion
            gr, DList<String> addedValueFields) {
        double[] accumulatedFeatureScores = new double[addedValueFields.size()];
        Arrays.fill(accumulatedFeatureScores, Double.NaN);
        int[] accumulatedFeatureScoreCounts = new int[addedValueFields.size()];
        Arrays.fill(accumulatedFeatureScoreCounts, 0);
        float scoreVal;
        Bytes scoreS;
        int size = addedValueFields.size();
        for (int i = 0; i < size; i++) {
            for (Variant var : regionVariants) {
                if (var.getProperty(addedValueFields.get(i)) instanceof Number) {
                    scoreVal = ((Number) var.getProperty(addedValueFields.get(i))).floatValue();
                } else if (var.getProperty(addedValueFields.get(i)) instanceof Bytes) {
                    scoreS = var.getProperty(addedValueFields.get(i));
                    scoreVal = scoreS.parseTextToFloat();
                } else {
                    continue;
                }
                if (!Float.isNaN(scoreVal)) {
                    if (Double.isNaN(accumulatedFeatureScores[i])) {
                        accumulatedFeatureScores[i] = scoreVal;
                    } else {
                        accumulatedFeatureScores[i] += scoreVal;
                    }
                    accumulatedFeatureScoreCounts[i]++;
                }
            }
        }
        gr.setRegionScores(accumulatedFeatureScores);
        gr.setFeatureScoreCounts(accumulatedFeatureScoreCounts);
    }

    private static void addVar2RegionalPredictorScores(Variant var, GenomeRegion gr, DList<String> addedValueFields) {
        Bytes scoreS;
        float scoreVal;
        double[] featureScores = gr.getRegionScores();
        int[] featureScoreCounts;
        if (featureScores == null) {
            featureScores = new double[addedValueFields.size()];
            featureScoreCounts = new int[addedValueFields.size()];
            Arrays.fill(featureScores, Double.NaN);
            Arrays.fill(featureScoreCounts, 0);
            gr.setRegionScores(featureScores);
            gr.setFeatureScoreCounts(featureScoreCounts);
        } else {
            featureScoreCounts = gr.getFeatureScoreCounts();
        }
        int size = addedValueFields.size();
        for (int i = 0; i < size; i++) {
            if (var.getProperty(addedValueFields.get(i)) instanceof Number) {
                scoreVal = ((Number) var.getProperty(addedValueFields.get(i))).floatValue();
            } else if (var.getProperty(addedValueFields.get(i)) instanceof Bytes) {
                scoreS = var.getProperty(addedValueFields.get(i));
                scoreVal = scoreS.parseTextToFloat();
            } else {
                continue;
            }

            if (!Float.isNaN(scoreVal)) {
                if (Double.isNaN(featureScores[i])) {
                    featureScores[i] = scoreVal;
                } else {
                    featureScores[i] += scoreVal;
                }
                featureScoreCounts[i]++;
            }

        }

    }


    private void extractAllGeneFeatures(Variant var, TIntObjectMap<TIntSet> geneVarIDMap, boolean needSubIntron,
                                        int dependentSubIntron) {
        int index, intronID, geneSymbIndex;
        Bytes geneSymb, idString;
        String feature = null;
        byte featureID;
        TIntSet varType;
        DList<IGeneFeature> geneFeatureAnnots = DList.init();
        geneFeatureAnnots.addAll(IGeneFeature.instancesOf(var.getProperty("GeneFeature@RefGene")));
        geneFeatureAnnots.addAll(IGeneFeature.instancesOf(var.getProperty("GeneFeature@GENCODE")));
        geneFeatureAnnots.addAll(IGeneFeature.instancesOf(var.getProperty("GeneFeature@KnownGene")));


        for (IGeneFeature item : geneFeatureAnnots) {
            geneSymbIndex = item.getGeneSymbolID();
            featureID = item.getTypeID();

            if (featureID == VarGeneFeatureType.INTRONIC.getFeatureID()) {
                if (needSubIntron) {
                    if (item.getSubRegionID() > dependentSubIntron) {
                        continue;
                    }
                }
            }

            //记录突变类型
            varType = geneVarIDMap.putIfAbsent(geneSymbIndex, new TIntHashSet());
            //0. dependentVarNum 1. IndependentVarNum
            varType.add(featureID);
        }//all transcripts
    }


    public void removeDuplicateRegionSet() {
        // The correlation between regions will lead to the deviation of model fitting effect
         KggAppRuntime.GlobalLogger.info("Sorting regions.");
        GenomeRegionComparator comparator = new GenomeRegionComparator();
        // 按照染色体和起始位置和区域的regionID进行排序
        baseRegions.sort(comparator);
        GenomeRegion r1, r2;
        CalcRegionSet calcRegionSet1, calcRegionSet2;
        DList<String> symbolArray, tmpArray = DList.init();
         KggAppRuntime.GlobalLogger.info("Removing duplicate regions.");
        for (int i = 0; i < baseRegions.size(); i++) {
            r1 = baseRegions.get(i);
            for (int j = i + 1; j < baseRegions.size(); j++) {
                r2 = baseRegions.get(j);
                // 判断是否有重复
                if (comparator.compare(r1, r2) == 0) {
                    if (Arrays.equals(r1.getRegionScores(), r2.getRegionScores())) {
                        tmpArray.add(r2.getLabel());
                        baseRegions.remove(r2);
                    }
                } else {
                    // 不需要交换指针，重复的区域已经删除
                    break;
                }
            }
            if (tmpArray.size() > 0) {
                symbolArray = DList.init();
                symbolArray.addAll(tmpArray);
                r1.setSameRegionsLabel(symbolArray);
                tmpArray.clear();
            }
        }
    }

    private static class GenomeRegionComparator implements Comparator<GenomeRegion> {
        boolean useScan = DynamicScanWindows.getInstance().isUseScan();
        int scale = DynamicScanWindows.getInstance().getScale();

        @Override
        public int compare(GenomeRegion g1, GenomeRegion g2) {
            // 比较染色体
            int chromosomeComparison = Integer.compare(g1.getChromID().getIndex(), g2.getChromID().getIndex());
            if (chromosomeComparison != 0) {
                return chromosomeComparison;
            }
            // 比较起始位置
            int startComparison = Integer.compare(g1.getStart(), g2.getStart());
            if (startComparison != 0) {
                return startComparison;
            }
            // 比较类型
            if (useScan) {
                return Integer.compare(g1.getType() % scale, g2.getType() % scale);
            } else {
                return Integer.compare(g1.getType(), g2.getType());
            }

        }
    }
}
