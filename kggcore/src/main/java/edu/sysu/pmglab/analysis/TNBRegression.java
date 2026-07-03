package edu.sysu.pmglab.analysis;

import cern.colt.list.DoubleArrayList;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.io.text.TextRecord;
import edu.sysu.pmglab.io.text.writer.TextRecordWriter;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.plot.PValuePainter;
import edu.sysu.pmglab.stat.DynamicScanWindows;
import edu.sysu.pmglab.stat.Summary;
import gnu.trove.map.TIntObjectMap;
import gnu.trove.map.hash.TIntObjectHashMap;

import java.io.IOException;
import java.net.InetSocketAddress;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;

public class TNBRegression {

    /**
     * 基因组区间
     */
    DList<CalcRegionSet> regions;

    /**
     * rServer ip:port
     */
    InetSocketAddress rServer;

    /**
     * 模型训练的特征列表
     */
    DList<String> addedValueFields;

    /**
     * 计算方法
     */
    String residualType = "pearson";
    boolean runStepwise = true;
    int minSampleSize = 100;
    DriverType driverType = DriverType.REGION;
    int minMutCount = 2;
    int nThreads = 1;
    boolean adjustAF;
    boolean containRef;
    boolean iRunner;

    public DList<CalcRegionSet> getRegions() {
        return regions;
    }

    public void setRegions(DList<CalcRegionSet> regions) {
        this.regions = regions;
    }

    public void setFieldLabels(DList<String> accuValueFields) {
        this.addedValueFields = accuValueFields;
    }

    public TNBRegression setMinSampleSize(int minSampleSize) {
        this.minSampleSize = minSampleSize;
        return this;
    }

    public int getMinMutCount() {
        return minMutCount;
    }

    public TNBRegression setMinMutCount(int minMutCount) {
        this.minMutCount = minMutCount;
        return this;
    }

    /**
     * 残差计算方法, 参见 R 的设计
     *
     * @param residualType 残差计算方法
     * @return 本类
     */
    public TNBRegression setResidualType(String residualType) {
        this.residualType = residualType;
        return this;
    }





/*
    public void assignVars2Regions1(int windowLen) throws IOException {
        IndexableSet<Byte> dependentGeneFeature = new LinkedSet<>();
        IndexableSet<Byte> independentGeneFeature = new LinkedSet<>();
        // 合并位点 并进行标准化 (合并位点)
        ECCTable manager = ECCTable.load(inputFilePath);
        // 构建染色体树表
        GTBIndexer chromosomeTree = manager.getIndexer();
        // 设置染色体任务
        DList<List<GenomeRegion>> chromRegions = DList.init();
        // 开启 6 个读取器和写入器
        AtomicInteger threadId = new AtomicInteger(0);
        DList<VariantReader> readers = new VariantReader(new GECCInputOption(manager, false, false)).part(getThreads());
        ThreadPool pool = new ThreadPool(readers.size());
        allRegions = DList.init();

        pool.submit(() -> {
            int localThreadId = threadId.getAndIncrement();
            VariantReader reader = readers.get(localThreadId);
            Map<Chromosome, DList<GenomeRegion>> allChromRegionsInAThread = new LinkedTHashMap<>();
            String chromName = null;
            int index1, index2;
            int regionStart = -1;
            Bytes regionLabel = null;
            FloatDList alleleNumsScoreDep = null, alleleNumsScoreIndep = null;

            boolean needSelectType = (!dependentGeneFeature.isEmpty() || !independentGeneFeature.isEmpty());
            boolean dependentGeneFeatureValid = false, independentGeneFeatureValid = false;
            Float scoreS;
            Integer evenInfor;
            int somatEvents;
            double scoreVal;
            IndexableMap<String, byte[]> geneVarIDMap = new IndexableMap<>();
            DList<Variant> regionVariants = DList.init();
            boolean needSubIntron = false;
            //to be used in the future
            int maxSubIntronID = -1;
            DList<GenomeRegion> currentChromRegions = null;
            try {
                for (Variant var : reader) {
                    Chromosome curChromosome = var.getChromosome();
                    currentChromRegions = allChromRegionsInAThread.get(curChromosome);
                    if (currentChromRegions == null) {
                        // get a new chromosome
                        currentChromRegions = DList.init();
                        allChromRegionsInAThread.put(curChromosome, currentChromRegions);
                        chromName = curChromosome.getSimpleName();
                    }
                    if (needSelectType) {
                        geneVarIDMap.clear();
                        extractAllGeneFeatures(var, geneVarIDMap, needSubIntron, maxSubIntronID);
                        if (geneVarIDMap.isEmpty()) {

                        } else {
                            dependentGeneFeatureValid = false;
                            independentGeneFeatureValid = false;
                            for (byte[] varIDs : geneVarIDMap.values()) {
                                if (!dependentGeneFeature.contains(varIDs[0]) && !independentGeneFeature.contains(varIDs[0])) {
                                    continue;
                                }

                                if (dependentGeneFeature.contains(varIDs[0])) {
                                    dependentGeneFeatureValid = true;
                                } else if (independentGeneFeature.contains(varIDs[0])) {
                                    independentGeneFeatureValid = true;
                                }
                                break;
                            }
                        }
                        if (!dependentGeneFeatureValid && !independentGeneFeatureValid) {
                            break;
                        }
                    }

                    evenInfor = (Integer) var.getProperty(mutationCountField);
                    if (evenInfor == null) {
                        somatEvents = 0;
                    } else {
                        somatEvents = evenInfor;
                    }

                    scoreS = (Float) var.getProperty(mutationScoreCountField);
                    if (scoreS == null) {
                        scoreVal = 0;
                    } else {
                        scoreVal = scoreS;
                    }


                    if (regionStart < 0 || var.getPosition() - regionStart > windowLen) {
                        if (!regionVariants.isEmpty()) {
                            GenomeRegion gr = new GenomeRegion(regionLabel);
                            gr.setDepMutCountScore(alleleNumsScoreDep);
                            gr.setIndepMutCountScore(alleleNumsScoreIndep);
                            generateRegionMarkerScores(regionVariants, addedValueFields, gr);
                            collectRegionGeneInfor(regionVariants, gr);
                            regionVariants.clear();
                            currentChromRegions.add(gr);

                            index1 = regionLabel.indexOf("-");
                            gr.setEnd(regionLabel.subBytes(index1 + 1).toInt());
                            index2 = regionLabel.indexOf(":");
                            gr.setStart(regionLabel.subBytes(index2 + 1, index1).toInt());
                            gr.preScreenIndepVarScore();
                            gr.preScreenDepVarScore();
                        }


                        regionStart = var.getPosition();
                        regionLabel = new Bytes(chromName + ":" + regionStart + "-" + (regionStart + windowLen));
                        alleleNumsScoreDep = FloatDList.init();
                        if (independentGeneFeatureValid) {
                            alleleNumsScoreIndep = FloatDList.init();
                        }

                    }

                    if (needSelectType) {
                        if (dependentGeneFeatureValid) {
                            alleleNumsScoreDep.add((float) somatEvents);
                            alleleNumsScoreDep.add((float) scoreVal);
                            regionVariants.add(var);
                        }
                        if (independentGeneFeatureValid) {
                            alleleNumsScoreIndep.add((float) somatEvents);
                            alleleNumsScoreIndep.add((float) scoreVal);
                        }

                    } else {
                        alleleNumsScoreDep.add((float) somatEvents);
                        alleleNumsScoreDep.add((float) scoreVal);
                        regionVariants.add(var);
                    }
                }
                //the last regions
                if (!regionVariants.isEmpty()) {
                    GenomeRegion gr = new GenomeRegion(regionLabel);
                    gr.setDepMutCountScore(alleleNumsScoreDep);
                    gr.setIndepMutCountScore(alleleNumsScoreIndep);
                    generateRegionMarkerScores(regionVariants, addedValueFields, gr);
                    collectRegionGeneInfor(regionVariants, gr);
                    regionVariants.clear();
                    currentChromRegions.add(gr);

                    index1 = regionLabel.indexOf("-");
                    gr.setEnd(regionLabel.subBytes(index1 + 1).toInt());
                    index2 = regionLabel.indexOf(":");
                    gr.setStart(regionLabel.subBytes(index2 + 1, index1).toInt());
                    gr.preScreenIndepVarScore();
                    gr.preScreenDepVarScore();
                }

                reader.close();
            } catch (Exception | Error e) {
                throw new ThreadPoolRuntimeException(e);
            }

            synchronized (chromRegions) {
                // updates globals

                int chromSize = allChromRegionsInAThread.size();
                // updates globals
                for (int i = 0; i < chromSize; i++) {
                    allRegions.addAll(allChromRegionsInAThread.get(i));
                }
            }
        }, readers.size());
        pool.close();

    }
*/

    /**
     * 逐步回归
     *
     * @param runSetwise 逐步回归
     * @return 本类
     */
    public TNBRegression setRunStepwise(boolean runSetwise) {
        this.runStepwise = runSetwise;
        return this;
    }

    /**
     * 设置 R 计算服务程序的 ip 和端口
     *
     * @param address ip 和端口
     * @return 本类
     */
    public TNBRegression setRServer(InetSocketAddress address) {
        this.rServer = address;
        return this;
    }

    /**
     * 设置驱动类型
     *
     * @param driverType 设置驱动类型
     * @return 本类
     */
    public TNBRegression setDriverType(DriverType driverType) {
        this.driverType = driverType == null ? DriverType.REGION : driverType;
        return this;
    }

    public void produceRegionPValues(IndexableSet<String> geneSymbolMap, boolean considerFunVar, String outPathPrefix,
                                     int weightCountAdjustModel, double caseControlRatio) throws Exception {
        if (regions.size() < minSampleSize) {
            String info = "The number of genes or regions with variants is only " + regions.size() + " (<" + minSampleSize
                    + "), insufficient for the regression analysis. The process aborted!";
            KggAppRuntime.GlobalLogger.error(info);
            return;
        }

        double adjGenePValueCutoff, scoreBinCut;
        double looseFDR = 0.1;

        int scoreBinNum;
        double scoreBinLen;

        DList<TNBRegressionParamSet> taskParamSetList = DList.init();
        //设置截断位置
        int truncatedNum = 5;
        TNBRegressionParamSet paraSet;

        if (adjustAF) {
            looseFDR = 0.8;
//            scoreBinNum = 21;
//            scoreBinLen = 0.025;

            scoreBinNum = 10;
            scoreBinLen = 0.05;

            if (!considerFunVar) {
                scoreBinLen = 0;
                scoreBinNum = 1;
                truncatedNum = 10;
            }

            for (int s = 1; s < scoreBinNum; s++) {
                scoreBinCut = scoreBinLen * (s);
                for (int tn = 0; tn < truncatedNum; tn++) {
                    paraSet = new TNBRegressionParamSet(scoreBinCut, tn);
                    paraSet.weightCountAdjustModel = weightCountAdjustModel;
                    paraSet.adjustAF = true;
                    taskParamSetList.add(paraSet);
                }
            }
        } else {
            scoreBinNum = 30;
            scoreBinLen = 0.025;

            if (!considerFunVar) {
                scoreBinLen = 0;
                scoreBinNum = 1;
                truncatedNum = 10;
            }
            taskParamSetList = DList.init();
            for (int s = 0; s < scoreBinNum; s++) {
                scoreBinCut = scoreBinLen * (s);
                for (int tn = 0; tn < truncatedNum; tn++) {
                    paraSet = new TNBRegressionParamSet(scoreBinCut, tn);
                    paraSet.weightCountAdjustModel = weightCountAdjustModel;
                    paraSet.iRunner = isIRunner();
                    paraSet.useControlMutPredictor = isContainRef();
                    taskParamSetList.add(paraSet);
                }
            }
        }

        //寻找TNB回归参数
        TNBRegressionParamExplorer tnbExplorer = new TNBRegressionParamExplorer(rServer, caseControlRatio);
        tnbExplorer.setGeneSymbolMap(geneSymbolMap);
        //设置步长、设置宽松的FDR检验、设置残差类型、设置线程
        tnbExplorer.setRunStepwise(runStepwise).setLooseFDR(looseFDR).setResidualType(residualType).setThreads(nThreads);
        tnbExplorer.setDataSet(regions, addedValueFields).setMinSampleSize(minSampleSize);
        tnbExplorer.setMinMutCount(minMutCount);
        //设置参数列表
        tnbExplorer.setParamSetList(taskParamSetList);
        //寻找最佳参数
        tnbExplorer.exploreOptimalParameters();

        if (taskParamSetList.isEmpty()) {
            KggAppRuntime.GlobalLogger.error("Failed to fit the truncated negative binomial regression model");
            return;
        }
        KggAppRuntime.GlobalLogger.info("Best standardized score bin: {}; Optimal truncation point: {};  MLFC:{}",
                taskParamSetList.get(0).scoreBinCut, taskParamSetList.get(0).truncationPoint, taskParamSetList.get(0).MLFC);

        DoubleArrayList pValues = tnbExplorer.calculateFinalPValues(taskParamSetList.get(0));
        drawQQPlot(pValues, outPathPrefix);
        savePValuesInTSVFile(taskParamSetList.get(0), geneSymbolMap, outPathPrefix);
        pValues.clear();
    }

//    public void removeDuplicateRegions() {
//        // The correlation between regions will lead to the deviation of model fitting effect
//        logger.info("Sorting regions.");
//        RegionComparator comparator = new RegionComparator();
//        // 按照染色体和起始位置和区域的regionID进行排序
//        regions.sort(comparator);
//        GenomeRegion r1, r2;
//        DList<String> symbolArray, tmpArray = DList.init();
//        logger.info("Removing duplicate regions.");
//        for (int i = 0; i < regions.size(); i++) {
//            r1 = regions.get(i);
//            for (int j = i + 1; j < regions.size(); j++) {
//                r2 = regions.get(j);
//                // 判断是否有重复
//                if (comparator.compare(r1, r2) == 0) {
//                    if (Arrays.equals(r1.getRegionScores(), r2.getRegionScores())) {
//                        tmpArray.add(r2.getLabel());
//                        regions.remove(r2);
//                    }
//                } else {
//                    // 不需要交换指针，重复的区域已经删除
//                    break;
//                }
//            }
//            if (tmpArray.size() > 0) {
//                symbolArray = DList.init();
//                symbolArray.addAll(tmpArray);
//                r1.setSameRegionsLabel(symbolArray);
//                tmpArray.clear();
//            }
//        }
//    }

    private void drawQQPlot(DoubleArrayList pVlaues, String outPathPrefix) throws Exception {
        //设置图像的长宽
        PValuePainter painter = new PValuePainter(300, 270);
        DList<String> names = DList.init();
        names.add("");
        DList<DoubleArrayList> pValueList = DList.init();
        pValueList.add(pVlaues);
        //作图
        String outputPath = outPathPrefix + ".qq.pdf";
        painter.drawMultipleQQPlotPDF(pValueList, names, null, outputPath, 1E-10);
        KggAppRuntime.GlobalLogger.info("The QQ plot of p-values is generated at " + outputPath);
    }

    /**
     * 用TSV形式保存得到的p值
     *
     * @param paramSet      参数集
     * @param geneSymbolMap 基因符号映射
     * @param outPathPrefix 输出路径前缀
     * @throws IOException
     */
    private void savePValuesInTSVFile(TNBRegressionParamSet paramSet,
                                      IndexableSet<String> geneSymbolMap, String outPathPrefix) throws IOException {
        // 1. 根据p值对 regions 进行排序
        regions.sort(Comparator.comparingDouble(o -> o.p));

        // 2. [Bug修复] 重新提取排序后的 P 值，确保 q-value 与 region 一一对应
        DoubleArrayList sortedPValues = new DoubleArrayList(regions.size());
        for (CalcRegionSet region : regions) {
            if (Double.isNaN(region.p)) continue;
            sortedPValues.add(region.p);
        }

        // 3. 利用 Benjamini-Hochberg 方法进行 FDR 检验
        DoubleArrayList qValues = new DoubleArrayList();
        // 注意：这里使用 sortedPValues 而不是入参 pValues
        double adjGenePValueCutoff = Summary.benjaminiHochbergFDR(0.05, sortedPValues, qValues);

        int sigNum = 0;
        boolean adjustAF = paramSet.adjustAF;
        boolean controlCountAdjust = paramSet.useControlMutPredictor;
        boolean cutoffModel = true;

        String outpath = outPathPrefix + ".txt";

        // 4. 配置 Writer 和 Header
        // 使用 try-with-resources 确保流关闭
        try (TextRecordWriter fs = TextRecordWriter.setOutput(outpath)
                .disableCompression()
                .addMeta("MLFC", String.valueOf(paramSet.MLFC))
                .addMeta("scoreBinCut", String.valueOf(paramSet.scoreBinCut))
                .addMeta("truncationPoint", String.valueOf(paramSet.truncationPoint))
                .addFields("ID", "Region", "Chromosome", "StartPosition", "EndPosition", "CaseUnweightedMutationCounts")
                .addFields(addedValueFields) // 动态添加的评分列
                .addFields(new ArrayList<String>() {
                    {
                        if (controlCountAdjust) {
                            add("ControlUnweightedMutationCounts");
                        }
                        if (adjustAF) {
                            add("UnweightedMutationCountsDiff");
                        }
                    }
                })
                .addFields("z", "p", "FDRq")
                .instance()) {

            // 预先准备常量和辅助对象
            TIntObjectMap<String> geneBroadRegionCodeMap = new TIntObjectHashMap<>();
            geneBroadRegionCodeMap.put(0, "Exons");
            geneBroadRegionCodeMap.put(1, "UTR5");
            geneBroadRegionCodeMap.put(2, "UTR3");
            geneBroadRegionCodeMap.put(3, "Upstream");
            geneBroadRegionCodeMap.put(4, "Downstream");

            DynamicScanWindows scan = DynamicScanWindows.getInstance();
            ByteStream idBuffer = new ByteStream();
            ByteStream regionStrBuffer = new ByteStream();
            TextRecord buffer = fs.getRecord();

            int size = regions.size();

            // 5. 循环写入数据
            for (int i = 0; i < size; i++) {
                CalcRegionSet gr = regions.get(i);
                double[] featureScores = gr.getFinalFeatureScore();

                // 数据完整性检查
                if (featureScores == null) {
                    continue;
                }

                // --- 写入 ID ---
                String label = gr.getAllRegionIDs();
                idBuffer.clear();
                if (label.contains(";")) {
                    String[] ids = label.split(";");
                    for (int k = 0; k < ids.length; k++) {
                        if (k > 0) idBuffer.write(';');
                        // 假设 geneSymbolMap.valueOf 返回 String
                        idBuffer.write(geneSymbolMap.valueOf(Integer.parseInt(ids[k])).getBytes());
                    }
                } else {
                    idBuffer.write(geneSymbolMap.valueOf(Integer.parseInt(label)).getBytes());
                }
                buffer.set("ID", idBuffer.asBytes());

                // --- 写入 Region 描述 ---
                regionStrBuffer.clear();
                int[] regionTypes = gr.getTypes();
                for (int k = 0; k < regionTypes.length; k++) {
                    if (k > 0) regionStrBuffer.write(';');
                    String regionDesc = getRegionDescription(regionTypes[k], scan, geneBroadRegionCodeMap);
                    regionStrBuffer.write(regionDesc.getBytes());
                }
                buffer.set("Region", regionStrBuffer.asBytes());

                // --- 写入基础位置信息 ---
                buffer.set("Chromosome", gr.getChromID());
                buffer.set("StartPosition", gr.getStart()); // 假设set支持long/int，否则加String.valueOf
                buffer.set("EndPosition", gr.getEnd());
                buffer.set("CaseUnweightedMutationCounts", gr.getInteractedMutNumCase(-1, cutoffModel));

                // --- 写入动态 Feature Scores ---
                // 原始逻辑是从 j=1 开始，对应 featureScores[1] 映射到 addedValueFields[0]
                // 假设 featureScores[0] 是 intercept 或忽略项
                for (int j = 0; j < addedValueFields.size(); j++) {
                    // key是列名，value是分数
                    // 注意：数组越界保护
                    if (j + 1 < featureScores.length) {
                        buffer.set(addedValueFields.get(j), featureScores[j + 1]);
                    } else {
                        buffer.set(addedValueFields.get(j), "NaN"); // 或其他默认值
                    }
                }

                // --- 写入可选列 ---
                if (controlCountAdjust) {
                    buffer.set("ControlUnweightedMutationCounts", gr.getInteractedMutNumControl(-1, cutoffModel));
                }

                if (adjustAF) {
                    buffer.set("UnweightedMutationCountsDiff", gr.getDiff(-1, cutoffModel));
                }

                // --- 写入统计值 ---
                buffer.set("z", gr.z);
                buffer.set("p", gr.p);

                double qVal = qValues.getQuick(i);
                buffer.set("FDRq", qVal);

                if (qVal <= adjGenePValueCutoff) {
                    sigNum++;
                }

                // 提交本行记录
                fs.write(buffer);
            }

            // Log 放在 try 块外或最后
            KggAppRuntime.GlobalLogger.info("The p-values of genomic regions are generated at {}. Significant count: {}", outpath, sigNum);
        } // try-with-resources 自动调用 fs.close()
    }

    /**
     * 辅助方法：解析 Region 类型描述
     * 将复杂的 if-else 逻辑提取出来，提高主代码可读性
     */
    private String getRegionDescription(int regionType, DynamicScanWindows scan, TIntObjectMap<String> codeMap) {
        int intronStartID = 10;

        // 基础区域 (0-4)
        if (regionType < 5) {
            String val = codeMap.get(regionType);
            return val != null ? val : String.valueOf(regionType);
        }

        // 动态扫描逻辑
        if (scan.isUseScan()) {
            int scale = scan.getScale();
            // 防止除以0异常，虽然 scale 通常 > 0
            if (scale == 0) return "ScaleError";

            int windowIndex = regionType / scale;
            int typeIndex = regionType % scale;

            if (windowIndex == 0) {
                // 纯 Intron: > 10 且除以 scale 为 0 (意味着 scale 很大或者 logic 特殊，保留原逻辑)
                if (regionType > intronStartID) {
                    return "Intron" + (regionType - intronStartID);
                }
            } else {
                // Window 模式
                if (typeIndex < 5) {
                    String base = codeMap.get(typeIndex);
                    return (base != null ? base : typeIndex) + ":Window" + windowIndex;
                } else if (typeIndex >= intronStartID) {
                    return "Intron" + (typeIndex - intronStartID) + ":Window" + windowIndex;
                }
            }
        } else {
            // 非扫描模式
            if (regionType > intronStartID) {
                return "Intron" + (regionType - intronStartID);
            }
        }

        return "Unknown";
    }

    public void removeDuplicateRegionSet() {
        // The correlation between regions will lead to the deviation of model fitting effect
        KggAppRuntime.GlobalLogger.info("Sorting regions.");
        RegionComparator comparator = new RegionComparator();
        // 按照染色体和起始位置和区域的regionID进行排序
        regions.sort(comparator);
        GenomeRegion r1, r2;
        CalcRegionSet calcRegionSet1, calcRegionSet2;
        DList<String> symbolArray, tmpArray = DList.init();
        KggAppRuntime.GlobalLogger.info("Removing duplicate regions.");
        for (int i = 0; i < regions.size(); i++) {
            calcRegionSet1 = regions.get(i);
            r1 = calcRegionSet1.regions.get(0);
            for (int j = i + 1; j < regions.size(); j++) {
                calcRegionSet2 = regions.get(j);
                r2 = calcRegionSet2.regions.get(0);
                // 判断是否有重复
                if (comparator.compare(calcRegionSet1, calcRegionSet2) == 0) {
                    if (Arrays.equals(r1.getRegionScores(), r2.getRegionScores())) {
                        tmpArray.add(r2.getLabel());
                        regions.remove(calcRegionSet2);
                    }
                } else {
                    // 不需要交换指针，重复的区域已经删除
                    break;
                }
            }
            if (!tmpArray.isEmpty()) {
                symbolArray = DList.init();
                symbolArray.addAll(tmpArray);
                r1.setSameRegionsLabel(symbolArray);
                tmpArray.clear();
            }
        }
    }

    public void setAdjustAF(boolean adjustAF) {
        this.adjustAF = adjustAF;
    }

    public boolean getAdjust() {
        return adjustAF;
    }

    public void setUseControlMutPredictor(boolean containRef) {
        this.containRef = containRef;
    }

    public boolean isContainRef() {
        return containRef;
    }

    public void setIsIRunner(boolean iRunner) {
        this.iRunner = iRunner;
    }

    public boolean isIRunner() {
        return iRunner;
    }

    public TNBRegression setThreads(int threads) {
        nThreads = threads;
        return this;
    }

    private static class RegionComparator implements Comparator<CalcRegionSet> {
        boolean useScan = DynamicScanWindows.getInstance().isUseScan();
        int scale = DynamicScanWindows.getInstance().getScale();

        @Override
        public int compare(CalcRegionSet g1List, CalcRegionSet g2List) {

            GenomeRegion g1 = g1List.regions.get(0);
            GenomeRegion g2 = g1List.regions.get(0);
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
