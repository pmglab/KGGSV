package edu.sysu.pmglab.stat;

import edu.sysu.pmglab.analysis.GenomeRegion;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import org.rosuda.REngine.REXPMismatchException;
import org.rosuda.REngine.REngineException;
import org.rosuda.REngine.Rserve.RConnection;
import org.rosuda.REngine.Rserve.RserveException;

import java.net.InetSocketAddress;
import java.util.Arrays;
import java.util.Comparator;
import java.util.Map;

public class DynamicScanWindows {
    int[] windowLength = new int[]{1500, 2000, 2500, 3000};
    int[] varInRegion = new int[]{10, 20, 30, 40, 50}; // 区域内最多包含20个位点，最少包含5个位点
    DList<Variant> variantsTmp;
    private static final DynamicScanWindows instance = new DynamicScanWindows();
    String chromName;
    RConnection rcon;
    DList<GenomeRegion> resultRegions;
    DList<Region> result;
    InetSocketAddress rServer;
    String rHost;
    int rPort;
    int lengthThreshold;
    int variantSizeThreshold;
    String caseMeta;
    String controlMeta;
    GenomeRegion originalRegion;
    boolean useScan = false;
    int scale = 10000;
    String TestType;
    float ratio = 0.6f;
    float cutoff = 0.9f; //fdr
    float nonZeroRatio = 0.2f;

    public void setVariantSizeThreshold(int variantSizeThreshold) {
        this.variantSizeThreshold = variantSizeThreshold;
    }

    public void setVarInRegion(int[] varInRegion) {
        Arrays.sort(varInRegion);
        this.varInRegion = varInRegion;
    }

    public void setFDRCutoff(float cutoff) {
        this.cutoff = cutoff;
    }

    public void setRatio(float ratio) {
        this.ratio = ratio;
    }

    private DynamicScanWindows() {
    }

    public static DynamicScanWindows getInstance() {
        return instance;
    }

    public boolean isUseScan() {
        return useScan;
    }

    public int getScale() {
        return scale;
    }

    public void setWindowLength(int[] windowLength) {
        this.windowLength = windowLength;
    }

    public void setLengthThreshold(int lengthThreshold) {
        this.lengthThreshold = lengthThreshold;
        this.useScan = true;
    }

    public void setRServer(InetSocketAddress address) throws RserveException {
        this.rServer = address;
        this.rHost = rServer.getHostName();
        this.rPort = rServer.getPort();
        this.rcon = new RConnection(rHost, rPort);
    }

    public void setTestType(String testType) {
        this.TestType = testType;
    }

    public void setTask(DList<Variant> variantsTmp, GenomeRegion originalRegion) {
        this.variantsTmp = variantsTmp;
        this.originalRegion = originalRegion;
        this.chromName = variantsTmp.get(0).getChromosome().getName();
        if (resultRegions == null) {
            this.resultRegions = DList.init();
        } else {
            this.resultRegions.clear();
            this.resultRegions = DList.init();
        }
    }

    public void setMeta(String caseMeta, String controlMeta) {
        this.caseMeta = caseMeta;
        this.controlMeta = controlMeta;
    }

    public DList<GenomeRegion> getResultRegions() {
        return resultRegions;
    }


    public void executeWithVarSize() throws REngineException, REXPMismatchException {
        if (result != null) {
            result.clear();
        }
        DList<Region> regions = DList.init();
        int regionStart, regionEnd, regionSize;
        int index1, index2;
        int startPos, endPos;
        StringBuilder regionLabel = null;
        DList<Variant> regionVariants = DList.init();

        boolean flag = false;

        // FIXME：这个应该有错误, 需要测试一下
        for (int varSize : varInRegion) {
            regionStart = -1;
            // 开始循环
            for (Variant var : variantsTmp) {
                if (regionStart < 0 || regionVariants.size() == varSize || var.getPosition() - regionStart > lengthThreshold) {
                    if (!regionVariants.isEmpty()) {
                        Region region = new Region(originalRegion.getLabel(), originalRegion.getType());
                        switch (TestType) {
                            case "RankSum":
                                flag = region.rankSum(rcon, regionVariants, caseMeta, controlMeta, nonZeroRatio);
                                break;
                            case "ChiTest":
                                region.chiTest(regionVariants);
                                break;
                        }

                        if (!flag) {
                            regionVariants.clear();
                            continue;
                        }

                        regionSize = regionVariants.size();
                        regionEnd = regionVariants.get(regionSize - 1).getPosition();
                        regionLabel.append(regionEnd);
                        region.setLength(regionEnd - regionStart + 1);
                        region.setType(originalRegion.getType());
                        regions.add(region);
                        index1 = regionLabel.indexOf("-");
                        index2 = regionLabel.indexOf(":");
                        regionVariants.clear();
                        endPos = Integer.parseInt(regionLabel.substring(index1 + 1));
                        startPos = Integer.parseInt(regionLabel.substring(index2 + 1, index1));
                        region.setCoordinate(Chromosome.get(chromName), startPos, endPos);
                    }

                    regionStart = var.getPosition();
                    regionLabel = new StringBuilder(chromName + ":" + regionStart + "-");
                }
                regionVariants.add(var);
            }

            if (!regionVariants.isEmpty()) {
                if (regionVariants.size() == 1) {
                    continue;
                }
                Region region = new Region(originalRegion.getLabel(), originalRegion.getType()); // 与原先的region保持一致
                switch (TestType) {
                    case "RankSum":
                        flag = region.rankSum(rcon, regionVariants, caseMeta, controlMeta, nonZeroRatio);
                        break;
                    case "ChiTest":
                        region.chiTest(regionVariants);
                        break;
                }

                if (!flag) {
                    regionVariants.clear();
                    continue;
                }
                regionSize = regionVariants.size();
                regionEnd = regionVariants.get(regionSize - 1).getPosition();
                regionLabel.append(regionEnd);
                region.setLength(regionEnd - regionStart + 1);
                region.setType(originalRegion.getType());
                regions.add(region);
                index1 = regionLabel.indexOf("-");
                index2 = regionLabel.indexOf(":");
                regionVariants.clear();
                endPos = Integer.parseInt(regionLabel.substring(index1 + 1));
                startPos = Integer.parseInt(regionLabel.substring(index2 + 1, index1));
                region.setCoordinate(Chromosome.get(chromName), startPos, endPos);
            }
        }
        getNewResults(regions);
    }


    public void executeWithRegionLength() throws REngineException, REXPMismatchException {
        // todo：存在的问题：1.定长的效果可能不是特别好，可能用固定位点个数会好一点；2.可能存在遍历不完整，最后一个没有遍历到
        if (result != null) {
            result.clear();
        }
        DList<Region> regions = DList.init();
        int regionStart, regionEnd, regionSize;
        int index1, index2;
        int startPos, endPos;
        StringBuilder regionLabel = null;
        DList<Variant> regionVariants = DList.init();

        boolean flag = false;
        for (int windowLen : windowLength) {
            regionStart = -1;
            // 开始循环
            for (Variant var : variantsTmp) {
                if (regionStart < 0 || var.getPosition() - regionStart > windowLen) {
                    if (!regionVariants.isEmpty()) {
                        Region region = new Region(originalRegion.getLabel(), originalRegion.getType());
                        switch (TestType) {
                            case "RankSum":
                                flag = region.rankSum(rcon, regionVariants, caseMeta, controlMeta, nonZeroRatio);
                                break;
                            case "ChiTest":
                                region.chiTest(regionVariants);
                                break;
                        }

                        if (!flag) {
                            regionVariants.clear();
                            continue;
                        }
                        regionSize = regionVariants.size();
                        regionEnd = regionVariants.get(regionSize - 1).getPosition();
                        regionLabel.append(regionEnd);
                        region.setLength(regionEnd - regionStart + 1);
                        region.setType(originalRegion.getType());
                        regions.add(region);
                        index1 = regionLabel.indexOf("-");
                        index2 = regionLabel.indexOf(":");
                        regionVariants.clear();
                        endPos = Integer.parseInt(regionLabel.substring(index1 + 1));
                        startPos = Integer.parseInt(regionLabel.substring(index2 + 1, index1));
                        region.setCoordinate(Chromosome.get(chromName), startPos, endPos);
                    }

                    regionStart = var.getPosition();
                    regionLabel = new StringBuilder(chromName + ":" + regionStart + "-");
                }
                regionVariants.add(var);
            }

            if (!regionVariants.isEmpty()) {
                // FIXME:这里可能也会有问题
                if (regionVariants.size() == 1) {
                    continue;
                }
                Region region = new Region(originalRegion.getLabel(), originalRegion.getType()); // 与原先的region保持一致
                switch (TestType) {
                    case "RankSum":
                        flag = region.rankSum(rcon, regionVariants, caseMeta, controlMeta, nonZeroRatio);
                        break;
                    case "ChiTest":
                        region.chiTest(regionVariants);
                        break;
                }

                if (!flag) {
                    regionVariants.clear();
                    continue;
                }
                regionSize = regionVariants.size();
                regionEnd = regionVariants.get(regionSize - 1).getPosition();
                regionLabel.append(regionEnd);
                region.setLength(regionEnd - regionStart + 1);
                region.setType(originalRegion.getType());
                regions.add(region);
                index1 = regionLabel.indexOf("-");
                index2 = regionLabel.indexOf(":");
                regionVariants.clear();
                endPos = Integer.parseInt(regionLabel.substring(index1 + 1));
                startPos = Integer.parseInt(regionLabel.substring(index2 + 1, index1));
                region.setCoordinate(Chromosome.get(chromName), startPos, endPos);
            }
        }
        getNewResults(regions);

    }

    public void getNewResults(DList<Region> regions) {
        Region tmp;
        DList<Variant> tmpVariants;

        // FIXME:这里只做测试，不能注释
        result = excludeRegions(regions, ratio, cutoff);

        result.sort(new Comparator<GenomeRegion>() {
            @Override
            public int compare(GenomeRegion o1, GenomeRegion o2) {
                return Integer.compare(o1.start, o2.start);
            }
        });

        retype(result);

        for (int i = 0; i < result.size(); i++) {
            tmp = result.get(i);
            tmpVariants = tmp.getVariants();
            GenomeRegion gr = new GenomeRegion(tmp.getLabel(), tmp.getType());
            gr.setCoordinate(tmp.getChromID(), tmp.getStart(), tmp.getEnd());
            gr.setStartPointer(tmp.getStartPointer());
            gr.setEndPointer(tmp.getEndPointer());
            gr.setOutcomeVarPointers(tmp.getOutcomeVarPointers());

            switch (TestType) {
                case "CHiTest":
                    gr.setP(tmp.pvalue);
                    break;
                default:
                    break;
            }

            for (Variant var : tmpVariants) {
                gr.addVariant(var);
            }
            resultRegions.add(gr);
        }
        result.clear();
        variantsTmp.clear();
    }

    public void retype(DList<Region> regions) {
        int windowIndex = 1;
        for (Region region : regions) {
            region.windowIndex = windowIndex;
            region.setType(windowIndex * scale + region.getType());
            windowIndex += 1;
        }
    }

    public void changeGeneSubRegionLength(Map<Integer, Map<Integer, int[]>> geneSubRegionLength, IndexableSet<String> geneSymbMap) {
        Map<Integer, int[]> typeLength;
        typeLength = geneSubRegionLength.get(Integer.parseInt(originalRegion.getLabel()));
        if (typeLength == null) {
            return;
        }
        for (GenomeRegion gr : resultRegions) {
            typeLength.put(gr.getType(), new int[]{gr.getEnd() - gr.getStart() + 1, gr.getStart(), gr.getEnd()});
        }
    }

    public static DList<Region> excludeRegions(DList<Region> regions, float ratio, float cutoff) {
        DList<Region> result = DList.init();
        Region target;

        // 排除过于稀疏的区域
//        excludeSparseRegions(regions, getInstance().nonZeroRatio);
        if (regions.isEmpty()) {
            return result;
        }

        //只需要一次排序，不需要多次排序
        regions.sort(new Comparator<Region>() {
            @Override
            public int compare(Region o1, Region o2) {
                int pValueComparison = Double.compare(o1.pvalue, o2.pvalue);
                if (pValueComparison != 0) {
                    return pValueComparison;
                } else {
                    // 如果 pvalue 相同，较少variants放前面，较少的会更加精确
                    return Integer.compare(o1.getVariants().size(), o2.getVariants().size());
                }
            }
        });

        double[] pV;
        double fdr;
        while (!regions.isEmpty()) {
            pV = getPValues(regions);
            fdr = getInstance().correction ? Summary.benjaminiHochbergFDR(cutoff, pV) : cutoff;
            target = regions.get(0);
            if (target.pvalue > fdr) {
                break;
            }
            regions.remove(target);
            result.add(target);
            removeRepeatRegion(regions, target, ratio);
        }
        regions.clear();
        return result;
    }

    public static boolean needRemove(Region region, Region target, float ratio) {
        int start = target.start;
        int end = target.end;

        int tmpStart = region.start;
        int tmpEnd = region.end;

        int len = end - start;
        int tmpLen = tmpEnd - tmpStart;
        boolean flag = region.equals(target);

        // 计算重叠部分长度
        int overlapStart = Math.max(start, tmpStart);
        int overlapEnd = Math.min(end, tmpEnd);
        int overlapLen = Math.max(0, overlapEnd - overlapStart);

        // 判断是否完全覆盖或重叠部分比例满足条件
        if (tmpStart >= start && tmpEnd <= end) {
            return true;
        } else if (tmpStart < start && tmpEnd > end) {
            return ((float) overlapLen / tmpLen >= ratio || flag);
        } else if (tmpStart <= start && start < tmpEnd) {
            return ((float) overlapLen / tmpLen >= ratio || flag || (float) overlapLen / len >= ratio);
        } else if (tmpStart <= end && end < tmpEnd) {
            return ((float) overlapLen / tmpLen >= ratio || flag || (float) overlapLen / len >= ratio);
        } else if (tmpEnd < start || tmpStart > end) {
            return false;
        } else {
            return flag;
        }
    }

    public static void removeRepeatRegion(DList<Region> regionList, Region target, float ratio) {
        for (Region region : regionList) {
            if (needRemove(region, target, ratio)) {
                regionList.remove(region);
            }
        }
    }

    public static void main(String[] args) {
        DList<Region> regions = DList.init();
        Region a = new Region("a", 1);
        a.setCoordinate(Chromosome.get(1), 50, 100);
        regions.add(a);

        Region aa = new Region("a", 1);
        aa.setCoordinate(Chromosome.get(1), 50, 100);
        regions.add(aa);

        Region b = new Region("b", 1);
        b.setCoordinate(Chromosome.get(1), 70, 90);
        regions.add(b);

        Region c = new Region("c", 1);
        c.setCoordinate(Chromosome.get(1), 51, 101);
        regions.add(c);

        Region d = new Region("d", 1);
        d.setCoordinate(Chromosome.get(1), 45, 89);
        regions.add(d);

        Region e = new Region("e", 1);
        e.setCoordinate(Chromosome.get(1), 101, 200);
        regions.add(e);

        Region f = new Region("f", 1);
        f.setCoordinate(Chromosome.get(1), 70, 110);
        regions.add(f);
        removeRepeatRegion(regions, a, 0.8f);
    }

    public static double[] getPValues(DList<Region> regions) {
        int size = regions.size();
        double[] pV = new double[size];
        for (int i = 0; i < size; i++) {
            pV[i] = regions.get(i).pvalue;
        }
        return pV;
    }

    public static boolean endCondition(DList<Region> regions, double cutoff) {
        if (regions.isEmpty()) {
            return true;
        }
        boolean flag = true;
        double[] pV = getPValues(regions);
        double fdr = Summary.benjaminiHochbergFDR(cutoff, pV);
        for (Region region : regions) {
            if (region.pvalue < fdr) {
                return false;
            }
        }
        return flag;
    }

    public boolean judgeByLength(DList<Variant> variants) {
        int start = variants.get(0).getPosition();
        int end = variants.get(variants.size() - 1).getPosition();
        return end - start + 1 > lengthThreshold;
    }

    public boolean judgeBySize(DList<Variant> variantsTmp) {
        return variantsTmp.size() > variantSizeThreshold;
    }

    public boolean judge(Map<Integer, Map<Integer, int[]>> geneSubRegionLength, GenomeRegion gene) {
        Map<Integer, int[]> typeLength = geneSubRegionLength.get(Integer.parseInt(gene.getLabel()));
        if (typeLength == null) {
            return false;
        }
        int[] length;
        if (typeLength.size() == 1) {
            return false;
        } else {
            length = typeLength.get(gene.getType());
        }

        if (length == null) {
            return false;
        } else {
            return length[0] > lengthThreshold;
        }
    }

    public boolean scanSignificant() {
        return !resultRegions.isEmpty();
    }

    boolean correction = true;

    public void useFDRCorrection(boolean useFDRCorrection) {
        this.correction = useFDRCorrection;
    }


    public static class Region extends GenomeRegion {

        public Region(String regionLabel, int type) {
            super(regionLabel, type);
        }

        double pvalue;
        int hashCode;
        int windowIndex;
        int length;

        public void setLength(int length) {
            this.length = length;
        }

        public int getLength() {
            return length;
        }

        int[] table;

        public void setTable(int[] table) {
            this.table = table;
        }

        public boolean rankSum(RConnection rcon, DList<Variant> variants, String caseMeta, String controlMeta, float nonZeroRatio) throws REngineException {
            this.hashCode = variants.hashCode();
            this.getVariants().addAll(variants);
            int size = variants.size();
            Variant variant;
            double[] caseAC = new double[size];
            double[] controlAC = new double[size];
            float nonZeroCount = 0;
            for (int i = 0; i < size; i++) {
                variant = variants.get(i);
                caseAC[i] = ((Number) variant.getProperty(caseMeta)).doubleValue();
                controlAC[i] = ((Number) variant.getProperty(controlMeta)).doubleValue();
                if (caseAC[i] + controlAC[i] > 0) nonZeroCount += 1;
            }
            this.caseAC = caseAC;
            this.popAC = controlAC;

            if (nonZeroCount / size < nonZeroRatio) {
                this.pvalue = 1;
                return false;
            }

            rcon.assign("x1", caseAC);
            rcon.assign("x2", controlAC);
            try {
                this.pvalue = rcon.eval("wilcox.test(x1, x2 , alternative = \"greater\", paired  = T, exact = F)$p.value").asDouble();
            } catch (Exception e) {
                this.pvalue = 1.0;
            }
            return true;
        }

        double[] caseAC;
        double[] popAC;


        public void chiTest(DList<Variant> regionVariants) throws REngineException, REXPMismatchException {
            this.pvalue = getPValueByACAT(regionVariants);
        }

        public int[] calculateContingencyTables(DList<Variant> variants) {
            int refHot_case, het_case, altHot_case, missing_case;
            int refHot_control, het_control, altHot_control, missing_control;
            double adj_freq;
            int case_alt = 0, case_ref = 0, control_alt = 0, control_ref = 0;
            int case_Num, control_Num;
            double adj_alt = 0, adj_ref = 0;
            for (Variant var : variants) {
                refHot_case = var.getProperty("GTY_SUM@RefHomGtyNum_CASE");
                het_case = var.getProperty("GTY_SUM@HetGtyNum_CASE");
                altHot_case = var.getProperty("GTY_SUM@AltHomGtyNum_CASE");
                missing_case = var.getProperty("GTY_SUM@MissingGtyNum_CASE");

                refHot_control = var.getProperty("GTY_SUM@RefHomGtyNum_CONTROL");
                het_control = var.getProperty("GTY_SUM@HetGtyNum_CONTROL");
                altHot_control = var.getProperty("GTY_SUM@AltHomGtyNum_CONTROL");
                missing_control = var.getProperty("GTY_SUM@MissingGtyNum_CONTROL");

                case_Num = refHot_case + het_case + altHot_case - missing_case;
                control_Num = refHot_control + het_control + altHot_control - missing_control;

                adj_freq = ((Number) var.getProperty("GTY_SUM@ADJ_FREQ")).doubleValue();

                case_ref += refHot_case * 2 + het_case;
                case_alt += altHot_case * 2 + het_case;
                control_ref += refHot_control * 2 + het_control;
                control_alt += altHot_control * 2 + het_control;
            }
            return new int[]{case_alt, case_ref, control_alt, control_ref};
        }

        public double getPValueByACATInR(RConnection rcon, DList<Variant> variants) throws REngineException, REXPMismatchException {
            int[] table;
            double p, T = 0;
            DoubleDList pList = DoubleDList.init();
            for (Variant variant : variants) {
                table = getTableInVar(variant);
                p = getPValue(rcon, table);
                pList.add(p);
            }
            for (int i = 0; i < pList.size(); i++) {
                double pV = pList.get(i);
                T += Math.tan((0.5 - pV) * Math.PI) / pList.size();
            }
            return 0.5 - Math.atan(T) / Math.PI;
        }

        public double getPValueByACAT(DList<Variant> variants) throws REngineException, REXPMismatchException {
            int[] table, resultTable = new int[4];
            double p, T = 0;
            DoubleDList pList = DoubleDList.init();
            FisherExact fe = new FisherExact(50000);
            for (Variant variant : variants) {
                table = getTableInVar(variant);
                for (int i = 0; i < table.length; i++) {
                    resultTable[i] += table[i];
                }
                p = fe.getRightTailedP(table[0], table[1], table[2], table[3]);
                pList.add(p);
            }
            this.setTable(resultTable);
            for (int i = 0; i < pList.size(); i++) {
                double pV = pList.get(i);
                T += Math.tan((0.5 - pV) * Math.PI) / pList.size();
            }
            return 0.5 - Math.atan(T) / Math.PI;
        }

        public double getPValue(RConnection rcon, int[] table) throws REngineException, REXPMismatchException {
            rcon.assign("table", table);
            rcon.eval("observed <- matrix(table, nrow = 2, byrow = FALSE)");
            rcon.eval("colnames(observed) <- c(\"CASE\", \"CONTROL\")");
            rcon.eval("rownames(observed) <- c(\"ALT\", \"REF\")");
            rcon.eval("p <- fisher.test(observed,alternative=\"greater\")$p.value");
            return rcon.eval("p").asDouble();
        }

        public int[] getTableInVar(Variant var) {
            int refHot_case, het_case, altHot_case, missing_case;
            int refHot_control, het_control, altHot_control, missing_control;
            double adj_freq;
            int case_alt = 0, case_ref = 0, control_alt = 0, control_ref = 0;

            refHot_case = var.getProperty("GTY_SUM@RefHomGtyNum_CASE");
            het_case = var.getProperty("GTY_SUM@HetGtyNum_CASE");
            altHot_case = var.getProperty("GTY_SUM@AltHomGtyNum_CASE");
            missing_case = var.getProperty("GTY_SUM@MissingGtyNum_CASE");

            refHot_control = var.getProperty("GTY_SUM@RefHomGtyNum_CONTROL");
            het_control = var.getProperty("GTY_SUM@HetGtyNum_CONTROL");
            altHot_control = var.getProperty("GTY_SUM@AltHomGtyNum_CONTROL");
            missing_control = var.getProperty("GTY_SUM@MissingGtyNum_CONTROL");

            case_ref += refHot_case * 2 + het_case;
            case_alt += altHot_case * 2 + het_case;
            control_ref += refHot_control * 2 + het_control;
            control_alt += altHot_control * 2 + het_control;
            return new int[]{case_alt, case_ref, control_alt, control_ref};
        }
    }


    public static class DynamicScanThread implements ITask {
        int[] windowLength;
        int[] varInRegion; // 区域内最多包含20个位点，最少包含5个位点
        DList<Variant> variantsTmp;
        String chromName;
        RConnection rcon;
        DList<GenomeRegion> resultRegions;
        DList<Region> result;
        InetSocketAddress rServer;
        String rHost;
        int rPort;
        int lengthThreshold;
        int variantSizeThreshold;
        String caseMeta;
        String controlMeta;
        GenomeRegion originalRegion;
        boolean useScan;
        int scale;
        String TestType;
        float ratio;
        float cutoff; //fdr
        float nonZeroRatio;
        boolean scanBySizeORLength;

        public DynamicScanThread() {
            this.windowLength = DynamicScanWindows.instance.windowLength;
            this.varInRegion = DynamicScanWindows.instance.varInRegion;
            this.rServer = DynamicScanWindows.instance.rServer;
            this.rPort = DynamicScanWindows.instance.rPort;
            this.rcon = DynamicScanWindows.instance.rcon;
            this.rHost = DynamicScanWindows.instance.rHost;
            this.lengthThreshold = DynamicScanWindows.instance.lengthThreshold;
            this.variantSizeThreshold = DynamicScanWindows.instance.variantSizeThreshold;
            this.caseMeta = DynamicScanWindows.instance.caseMeta;
            this.controlMeta = DynamicScanWindows.instance.controlMeta;
            this.useScan = DynamicScanWindows.instance.useScan;
            this.scale = DynamicScanWindows.instance.scale;
            this.TestType = DynamicScanWindows.instance.TestType;
            this.ratio = DynamicScanWindows.instance.ratio;
            this.cutoff = DynamicScanWindows.instance.cutoff;
            this.nonZeroRatio = DynamicScanWindows.instance.nonZeroRatio;
        }

        public void setTask(DList<Variant> variantsTmp, GenomeRegion originalRegion, boolean scanBySizeORLength) {
            this.variantsTmp = variantsTmp.subList(0, variantsTmp.size());
            this.originalRegion = originalRegion;
            this.chromName = this.variantsTmp.get(0).getChromosome().getName();
            this.resultRegions = DList.init();
            this.scanBySizeORLength = scanBySizeORLength;
        }

        @Override
        public void execute(Status status, Context context) throws Exception, Error {
            rcon = new RConnection(rHost, rPort);
            if (scanBySizeORLength) {
                executeWithVarSize();
            } else {
                executeWithRegionLength();
            }
            fireTaskComplete();
        }

        protected void fireTaskComplete() {
        }

        public DList<GenomeRegion> getResultRegions() {
            return resultRegions;
        }


        public void executeWithVarSize() throws REngineException, REXPMismatchException {
            if (result != null) {
                result.clear();
            }
            DList<Region> regions = DList.init();
            int regionStart, regionEnd, regionSize;
            int index1, index2;
            int startPos, endPos;
            StringBuilder regionLabel = null;
            DList<Variant> regionVariants = DList.init();
            int minSize = varInRegion[0];
            int minLength = windowLength[0];
            int maxPos = variantsTmp.get(variantsTmp.size() - 1).getPosition();

            boolean flag = false;

            // FIXME：这个应该有错误, 需要测试一下
            for (int varSize : varInRegion) {
                regionStart = -1;
                // 开始循环
                for (int i = 0; i < variantsTmp.size(); i++) {
                    Variant var = variantsTmp.get(i);
//                }
//                for (Variant var : variantsTmp) {
                    if (regionStart < 0
                            || (regionVariants.size() == varSize && variantsTmp.size() - i >= minSize)){
//                            || (var.getPosition() - regionStart > lengthThreshold && maxPos - var.getPosition() >= minLength)) {
                        if (!regionVariants.isEmpty()) {
                            Region region = new Region(originalRegion.getLabel(), originalRegion.getType());
                            switch (TestType) {
                                case "RankSum":
                                    flag = region.rankSum(rcon, regionVariants, caseMeta, controlMeta, nonZeroRatio);
                                    break;
                                case "ChiTest":
                                    region.chiTest(regionVariants);
                                    break;
                            }

                            if (!flag) {
                                regionVariants.clear();
                                continue;
                            }

                            regionSize = regionVariants.size();
                            regionEnd = regionVariants.get(regionSize - 1).getPosition();
                            regionLabel.append(regionEnd);
                            region.setLength(regionEnd - regionStart + 1);
                            region.setType(originalRegion.getType());
                            regions.add(region);
                            index1 = regionLabel.indexOf("-");
                            index2 = regionLabel.indexOf(":");
                            regionVariants.clear();
                            endPos = Integer.parseInt(regionLabel.substring(index1 + 1));
                            startPos = Integer.parseInt(regionLabel.substring(index2 + 1, index1));
                            region.setCoordinate(Chromosome.get(chromName), startPos, endPos);
                        }

                        regionStart = var.getPosition();
                        regionLabel = new StringBuilder(chromName + ":" + regionStart + "-");
                    }
                    regionVariants.add(var);
                }

                if (!regionVariants.isEmpty()) {
                    if (regionVariants.size() == 1) {
                        continue;
                    }
                    Region region = new Region(originalRegion.getLabel(), originalRegion.getType()); // 与原先的region保持一致
                    switch (TestType) {
                        case "RankSum":
                            flag = region.rankSum(rcon, regionVariants, caseMeta, controlMeta, nonZeroRatio);
                            break;
                        case "ChiTest":
                            region.chiTest(regionVariants);
                            break;
                    }

                    if (!flag) {
                        regionVariants.clear();
                        continue;
                    }
                    regionSize = regionVariants.size();
                    regionEnd = regionVariants.get(regionSize - 1).getPosition();
                    regionLabel.append(regionEnd);
                    region.setLength(regionEnd - regionStart + 1);
                    region.setType(originalRegion.getType());
                    regions.add(region);
                    index1 = regionLabel.indexOf("-");
                    index2 = regionLabel.indexOf(":");
                    regionVariants.clear();
                    endPos = Integer.parseInt(regionLabel.substring(index1 + 1));
                    startPos = Integer.parseInt(regionLabel.substring(index2 + 1, index1));
                    region.setCoordinate(Chromosome.get(chromName), startPos, endPos);
                }
            }
            getNewResults(regions);
            rcon.close();
        }


        public void executeWithRegionLength() throws REngineException, REXPMismatchException {
            // todo：存在的问题：1.定长的效果可能不是特别好，可能用固定位点个数会好一点；2.可能存在遍历不完整，最后一个没有遍历到
            if (result != null) {
                result.clear();
            }
            DList<Region> regions = DList.init();
            int regionStart, regionEnd, regionSize;
            int index1, index2;
            int startPos, endPos;
            StringBuilder regionLabel = null;
            DList<Variant> regionVariants = DList.init();

            boolean flag = false;
            for (int windowLen : windowLength) {
                regionStart = -1;
                // 开始循环
                for (Variant var : variantsTmp) {
                    if (regionStart < 0 || var.getPosition() - regionStart > windowLen) {
                        if (!regionVariants.isEmpty()) {
                            Region region = new Region(originalRegion.getLabel(), originalRegion.getType());
                            switch (TestType) {
                                case "RankSum":
                                    flag = region.rankSum(rcon, regionVariants, caseMeta, controlMeta, nonZeroRatio);
                                    break;
                                case "ChiTest":
                                    region.chiTest(regionVariants);
                                    break;
                            }

                            if (!flag) {
                                regionVariants.clear();
                                continue;
                            }
                            regionSize = regionVariants.size();
                            regionEnd = regionVariants.get(regionSize - 1).getPosition();
                            regionLabel.append(regionEnd);
                            region.setLength(regionEnd - regionStart + 1);
                            region.setType(originalRegion.getType());
                            regions.add(region);
                            index1 = regionLabel.indexOf("-");
                            index2 = regionLabel.indexOf(":");
                            regionVariants.clear();
                            endPos = Integer.parseInt(regionLabel.substring(index1 + 1));
                            startPos = Integer.parseInt(regionLabel.substring(index2 + 1, index1));
                            region.setCoordinate(Chromosome.get(chromName), startPos, endPos);
                        }

                        regionStart = var.getPosition();
                        regionLabel = new StringBuilder(chromName + ":" + regionStart + "-");
                    }
                    regionVariants.add(var);
                }

                if (!regionVariants.isEmpty()) {
                    // FIXME:这里可能也会有问题
                    if (regionVariants.size() == 1) {
                        continue;
                    }
                    Region region = new Region(originalRegion.getLabel(), originalRegion.getType()); // 与原先的region保持一致
                    switch (TestType) {
                        case "RankSum":
                            flag = region.rankSum(rcon, regionVariants, caseMeta, controlMeta, nonZeroRatio);
                            break;
                        case "ChiTest":
                            region.chiTest(regionVariants);
                            break;
                    }

                    if (!flag) {
                        regionVariants.clear();
                        continue;
                    }
                    regionSize = regionVariants.size();
                    regionEnd = regionVariants.get(regionSize - 1).getPosition();
                    regionLabel.append(regionEnd);
                    region.setLength(regionEnd - regionStart + 1);
                    region.setType(originalRegion.getType());
                    regions.add(region);
                    index1 = regionLabel.indexOf("-");
                    index2 = regionLabel.indexOf(":");
                    regionVariants.clear();
                    endPos = Integer.parseInt(regionLabel.substring(index1 + 1));
                    startPos = Integer.parseInt(regionLabel.substring(index2 + 1, index1));
                    region.setCoordinate(Chromosome.get(chromName), startPos, endPos);
                }
            }
            getNewResults(regions);

        }

        public void getNewResults(DList<Region> regions) {
            Region tmp;
            DList<Variant> tmpVariants;

            // FIXME:这里只做测试，不能注释
            result = excludeRegions(regions, ratio, cutoff);

            result.sort(new Comparator<GenomeRegion>() {
                @Override
                public int compare(GenomeRegion o1, GenomeRegion o2) {
                    return Integer.compare(o1.start, o2.start);
                }
            });

            retype(result);

            for (int i = 0; i < result.size(); i++) {
                tmp = result.get(i);
                tmpVariants = tmp.getVariants();
                GenomeRegion gr = new GenomeRegion(tmp.getLabel(), tmp.getType());
                gr.setCoordinate(tmp.getChromID(), tmp.getStart(), tmp.getEnd());
                gr.setStartPointer(tmp.getStartPointer());
                gr.setEndPointer(tmp.getEndPointer());
                gr.setOutcomeVarPointers(tmp.getOutcomeVarPointers());

                switch (TestType) {
                    case "CHiTest":
                        gr.setP(tmp.pvalue);
                        break;
                    default:
                        break;
                }

                for (Variant var : tmpVariants) {
                    gr.addVariant(var);
                }
                resultRegions.add(gr);
            }
            result.clear();
            variantsTmp.clear();
        }

        public void retype(DList<Region> regions) {
            int windowIndex = 1;
            for (Region region : regions) {
                region.windowIndex = windowIndex;
                region.setType(windowIndex * scale + region.getType());
                windowIndex += 1;
            }
        }

        public void changeGeneSubRegionLength(Map<Integer, Map<Integer, int[]>> geneSubRegionLength, IndexableSet<String> geneSymbMap) {
            Map<Integer, int[]> typeLength;
            typeLength = geneSubRegionLength.get(Integer.parseInt(originalRegion.getLabel()));
            if (typeLength == null) {
                return;
            }
            synchronized (geneSubRegionLength) {
                for (GenomeRegion gr : resultRegions) {
                    typeLength.put(gr.getType(), new int[]{gr.getEnd() - gr.getStart() + 1, gr.getStart(), gr.getEnd()});
                }
            }
        }

        public static DList<Region> excludeRegions(DList<Region> regions, float ratio, float cutoff) {
            DList<Region> result = DList.init();
            Region target;

            // 排除过于稀疏的区域
//        excludeSparseRegions(regions, getInstance().nonZeroRatio);
            if (regions.isEmpty()) {
                return result;
            }

            //只需要一次排序，不需要多次排序
            regions.sort(new Comparator<Region>() {
                @Override
                public int compare(Region o1, Region o2) {
                    int pValueComparison = Double.compare(o1.pvalue, o2.pvalue);
                    if (pValueComparison != 0) {
                        return pValueComparison;
                    } else {
                        // 如果 pvalue 相同，较少variants放前面，较少的会更加精确
                        return Integer.compare(o1.getVariants().size(), o2.getVariants().size());
                    }
                }
            });

            double[] pV;
            double fdr;
            while (!regions.isEmpty()) {
                pV = getPValues(regions);
                fdr = getInstance().correction ? Summary.benjaminiHochbergFDR(cutoff, pV) : cutoff;
                target = regions.get(0);
                if (target.pvalue > fdr) {
                    break;
                }
                regions.remove(target);
                result.add(target);
                removeRepeatRegion(regions, target, ratio);
            }
            regions.clear();
            return result;
        }

        public static boolean needRemove(Region region, Region target, float ratio) {
            int start = target.start;
            int end = target.end;

            int tmpStart = region.start;
            int tmpEnd = region.end;

            int len = end - start;
            int tmpLen = tmpEnd - tmpStart;
            boolean flag = region.equals(target);

            // 计算重叠部分长度
            int overlapStart = Math.max(start, tmpStart);
            int overlapEnd = Math.min(end, tmpEnd);
            int overlapLen = Math.max(0, overlapEnd - overlapStart);

            // 判断是否完全覆盖或重叠部分比例满足条件
            if (tmpStart >= start && tmpEnd <= end) {
                return true;
            } else if (tmpStart < start && tmpEnd > end) {
                return ((float) overlapLen / tmpLen >= ratio || flag);
            } else if (tmpStart <= start && start < tmpEnd) {
                return ((float) overlapLen / tmpLen >= ratio || flag || (float) overlapLen / len >= ratio);
            } else if (tmpStart <= end && end < tmpEnd) {
                return ((float) overlapLen / tmpLen >= ratio || flag || (float) overlapLen / len >= ratio);
            } else if (tmpEnd < start || tmpStart > end) {
                return false;
            } else {
                return flag;
            }
        }

        public static void removeRepeatRegion(DList<Region> regionList, Region target, float ratio) {
            for (Region region : regionList) {
                if (needRemove(region, target, ratio)) {
                    regionList.remove(region);
                }
            }
        }

        public static double[] getPValues(DList<Region> regions) {
            int size = regions.size();
            double[] pV = new double[size];
            for (int i = 0; i < size; i++) {
                pV[i] = regions.get(i).pvalue;
            }
            return pV;
        }

        public static boolean endCondition(DList<Region> regions, double cutoff) {
            if (regions.isEmpty()) {
                return true;
            }
            boolean flag = true;
            double[] pV = getPValues(regions);
            double fdr = Summary.benjaminiHochbergFDR(cutoff, pV);
            for (Region region : regions) {
                if (region.pvalue < fdr) {
                    return false;
                }
            }
            return flag;
        }

        public boolean judgeByLength(DList<Variant> variants) {
            int start = variants.get(0).getPosition();
            int end = variants.get(variants.size() - 1).getPosition();
            return end - start + 1 > lengthThreshold;
        }

        public boolean judgeBySize(DList<Variant> variantsTmp) {
            return variantsTmp.size() > variantSizeThreshold;
        }

        public boolean judge(Map<Integer, Map<Integer, int[]>> geneSubRegionLength, GenomeRegion gene) {
            Map<Integer, int[]> typeLength = geneSubRegionLength.get(Integer.parseInt(gene.getLabel()));
            if (typeLength == null) {
                return false;
            }
            int[] length;
            if (typeLength.size() == 1) {
                return false;
            } else {
                length = typeLength.get(gene.getType());
            }

            if (length == null) {
                return false;
            } else {
                return length[0] > lengthThreshold;
            }
        }

        public boolean scanSignificant() {
            return !resultRegions.isEmpty();
        }

        boolean correction = true;

        public void useFDRCorrection(boolean useFDRCorrection) {
            this.correction = useFDRCorrection;
        }
    }

}
