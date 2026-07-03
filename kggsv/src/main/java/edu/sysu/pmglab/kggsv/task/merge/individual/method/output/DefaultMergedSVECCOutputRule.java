package edu.sysu.pmglab.kggsv.task.merge.individual.method.output;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.constant.GenotypeConstant;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.FixedIndexableMap;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.type.basic.Float16Box;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.codec.GenotypesBox;
import edu.sysu.pmglab.gecc.genome.genotype.container.Genotypes;
import edu.sysu.pmglab.kggsv.task.merge.individual.base.IndividualManager;
import edu.sysu.pmglab.sdfa.genome.SVCoordinate;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import gnu.trove.map.hash.TIntObjectHashMap;

import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2025-11-20 11:11
 * @description
 */
public class DefaultMergedSVECCOutputRule implements MergedSVOutputRule {
    DList<StandardDecompositionSV> svs;

    // 记录基因型信息
    GenotypesBox encoder = new GenotypesBox();
    TIntObjectHashMap<Genotype> fileIndexGTMap = new TIntObjectHashMap<>();
    // 记录INFO信息
    // 1. INFO中的必填和可选填字段Map
    public FixedIndexableMap<String, Object> requiredInfoMap;
    public FixedIndexableMap<String, Object> optionalInfoMap;
    // 3. 记录CI_POS(2个int),CI_END(2个int),CI_LEN(2个int)信息
    IntDList mergedSVCoordinateCIINFO = IntDList.wrap(new int[6]);

    //"mode", "median", "avg"
    public static String COORDINATE_CALCULATE_METHOD = "mode";

    // record cache
    Bytes ALT;
    Bytes byteType;
    String type;
    int length;
    IGenotypes genotypes;
    int indexOfSVType = -1;
    int[] cacheForCoordinate;
    int countForID = 0;
    DList<Bytes> cacheForINFO;
    IntDList EMPTY_CSV = IntDList.EMPTY();
    Float16Box float16Box = new Float16Box();

    private static final Bytes MISS_FIELD = Bytes.byteToBytes(Constant.PERIOD);
    private static final DList<Bytes> EMPTY_LIST_FIELD = DList.wrap(new Bytes[0]);

    public DefaultMergedSVECCOutputRule() {
        // 构造必填和选填字段
        cacheForCoordinate = new int[3];
        int size1 = REQUIRED_INFO_KEYS.size();
        requiredInfoMap = new FixedIndexableMap<>(REQUIRED_INFO_KEYS);
        int size2 = OPTIONAL_INFO_KEYS.size();
        optionalInfoMap = new FixedIndexableMap<>(OPTIONAL_INFO_KEYS);
        cacheForINFO = DList.init(size1 + size2);
    }

    @Override
    public String output() {
        return null;
    }

    @Override
    public void init(DList<StandardDecompositionSV> svs) {
        this.svs = svs;
    }

    private void buildCoordinateAndCI0() {
        int size = svs.size();
        SVCoordinate hookedCoordinate = svs.get(0).getCoordinate();
        if (indexOfSVType == -1) {
            SVType type = svs.get(0).getType();
            indexOfSVType = type.getIndex();
            this.type = type.getName();
            ALT = new Bytes("<" + type.getName() + ">");
            byteType = new Bytes(type.getName()).detach();
        }

        cacheForCoordinate[0] = Chromosome.get(hookedCoordinate.getChromosomeName()).getIndex();
        int hookPos = hookedCoordinate.getPos(), hookEnd = hookedCoordinate.getEnd();
        int hookLen = svs.get(0).length();
        int sumOfBiasPos = 0, sumOfBiasEnd = 0, sumOfBiasLen = 0;
        int minPos = hookPos, minEnd = hookEnd, minLen = hookLen;
        int maxPos = hookPos, maxEnd = hookEnd, maxLen = hookLen;
        int[] posList = null, endList = null, lengthList = null;
        boolean avg = COORDINATE_CALCULATE_METHOD.equals("avg");
        if (!avg) {
            posList = new int[size];
            posList[0] = hookPos;
            endList = new int[size];
            endList[0] = hookEnd;
            lengthList = new int[size];
            lengthList[0] = hookLen;
        }
        for (int i = 1; i < size; i++) {
            StandardDecompositionSV sv = svs.get(i);
            SVCoordinate coordinate = sv.getCoordinate();
            int pos = coordinate.getPos();
            int end = coordinate.getEnd();
            int len = sv.length();
            if (avg) {
                sumOfBiasPos += (pos - hookPos);
                sumOfBiasEnd += (end - hookEnd);
                sumOfBiasLen += (len - hookLen);
            } else {
                posList[i] = pos;
                endList[i] = end;
                lengthList[i] = len;
            }
            minPos = Math.min(pos, minPos);
            minEnd = Math.min(end, minEnd);
            minLen = Math.min(len, minLen);

            maxPos = Math.max(pos, maxPos);
            maxEnd = Math.max(end, maxEnd);
            maxLen = Math.max(len, maxLen);
        }
        if (avg) {
            cacheForCoordinate[1] = hookPos + sumOfBiasPos / size;
            cacheForCoordinate[2] = hookEnd + sumOfBiasEnd / size;
            length = hookLen + sumOfBiasLen / size;
        } else {
            // 这里将使用中位数
            Arrays.sort(posList);
            cacheForCoordinate[1] = posList[size / 2];
            Arrays.sort(endList);
            cacheForCoordinate[2] = endList[size / 2];
            Arrays.sort(lengthList);
            length = lengthList[size / 2];
        }
        mergedSVCoordinateCIINFO.set(0, minPos - cacheForCoordinate[1]);
        mergedSVCoordinateCIINFO.set(1, maxPos - cacheForCoordinate[1]);
        mergedSVCoordinateCIINFO.set(2, minEnd - cacheForCoordinate[2]);
        mergedSVCoordinateCIINFO.set(3, maxEnd - cacheForCoordinate[2]);
        mergedSVCoordinateCIINFO.set(4, minLen - length);
        mergedSVCoordinateCIINFO.set(5, maxLen - length);
    }

    /**
     * 构建合并后的坐标和置信区间信息
     * 改进版：支持 Mode (众数) 策略，并在确定坐标时保持 Pos/End/Len 的逻辑一致性。
     */
    private void buildCoordinateAndCI() {
        int size = svs.size();
        if (size == 0) return;

        StandardDecompositionSV firstSV = svs.get(0);
        SVCoordinate hookedCoordinate = firstSV.getCoordinate();

        // 初始化类型信息 (保持原逻辑)
        if (indexOfSVType == -1) {
            SVType typeObj = firstSV.getType();
            indexOfSVType = typeObj.getIndex();
            this.type = typeObj.getName();
            ALT = new Bytes("<" + typeObj.getName() + ">");
            byteType = new Bytes(typeObj.getName()).detach();
        }

        cacheForCoordinate[0] = Chromosome.get(hookedCoordinate.getChromosomeName()).getIndex();

        // 收集所有数据用于极值统计 (CI 计算)
        int minPos = Integer.MAX_VALUE, maxPos = Integer.MIN_VALUE;
        int minEnd = Integer.MAX_VALUE, maxEnd = Integer.MIN_VALUE;
        int minLen = Integer.MAX_VALUE, maxLen = Integer.MIN_VALUE;

        // 数据收集容器
        int[] posArray = new int[size];
        int[] endArray = new int[size]; // 仅用于统计 CI，不用于决定最终 End
        int[] lenArray = new int[size];

        for (int i = 0; i < size; i++) {
            StandardDecompositionSV sv = svs.get(i);
            int p = sv.getCoordinate().getPos();
            int e = sv.getCoordinate().getEnd();
            int l = sv.length();

            posArray[i] = p;
            endArray[i] = e;
            lenArray[i] = l;

            if (p < minPos) minPos = p;
            if (p > maxPos) maxPos = p;

            if (e < minEnd) minEnd = e;
            if (e > maxEnd) maxEnd = e;

            if (l < minLen) minLen = l;
            if (l > maxLen) maxLen = l;
        }

        // --- 核心计算逻辑改进 ---

        int finalPos, finalLen, finalEnd;
        String method = COORDINATE_CALCULATE_METHOD; // "mode", "median", "avg"

        if ("avg".equalsIgnoreCase(method)) {
            // 平均值法 (容易受极端值影响，生成非整数需取整)
            long sumPos = 0, sumLen = 0;
            for (int v : posArray) sumPos += v;
            for (int v : lenArray) sumLen += v;
            finalPos = (int) (sumPos / size);
            finalLen = (int) (sumLen / size);

        } else if ("mode".equalsIgnoreCase(method)) {
            // 【新增】众数法 (Mode-First, Median-Fallback)
            // 基因组大数据的最佳实践：取出现频率最高的断点
            finalPos = getModeOrMedian(posArray);
            finalLen = getModeOrMedian(lenArray);

        } else {
            // 默认：中位数法 (Robust)
            Arrays.sort(posArray);
            Arrays.sort(lenArray);
            finalPos = posArray[size / 2];
            finalLen = lenArray[size / 2];
        }

        // 推导 End：保持几何一致性
        // 对于 INS，End 通常等于 Pos (或 Pos+1)；对于 DEL/INV，End = Pos + Len
        // 我们利用第一条 SV 的类型来判断各坐标关系，或者简单地利用 End = Pos + Len (对于 DEL)
        // 这里的逻辑需要根据 SVType 微调。通常 SVCoordinate 的 End 是物理坐标。
        // 如果是 INS，Length 是序列长度，End 物理坐标通常不变或 +1。
        // 如果是 DEL，Length = End - Pos。

        SVType svType = firstSV.getType();
        if (svType == SVType.INS) {
            // INS: Pos 是插入点，Length 是插入序列长度，End 通常等于 Pos
            // 但为了兼容某些 VCF 格式 (End=Pos+1)，我们最好参考输入数据的习惯
            // 这里我们采用最稳妥的策略：End 也取众数/中位数，因为 INS 的 End 物理意义相对固定
//            if ("mode".equalsIgnoreCase(method)) {
//                finalEnd = getModeOrMedian(endArray);
//            } else if ("avg".equalsIgnoreCase(method)) {
//                long sumEnd = 0;
//                for(int v : endArray) sumEnd += v;
//                finalEnd = (int)(sumEnd / size);
//            } else {
//                Arrays.sort(endArray);
//                finalEnd = endArray[size / 2];
//            }
            finalEnd = finalPos + 1;
        } else {
            // DEL, INV, DUP 等: End 由 Pos 和 Len 决定
            finalEnd = finalPos + finalLen;
        }

        // 赋值
        cacheForCoordinate[1] = finalPos;
        cacheForCoordinate[2] = finalEnd;
        this.length = finalLen;

        // 设置置信区间 (CI) 信息
        mergedSVCoordinateCIINFO.set(0, minPos - finalPos);
        mergedSVCoordinateCIINFO.set(1, maxPos - finalPos);
        mergedSVCoordinateCIINFO.set(2, minEnd - finalEnd);
        mergedSVCoordinateCIINFO.set(3, maxEnd - finalEnd);
        mergedSVCoordinateCIINFO.set(4, minLen - finalLen);
        mergedSVCoordinateCIINFO.set(5, maxLen - finalLen);
    }

    /**
     * 辅助方法：计算众数，如果没有显著众数(频率<2或所有值唯一)，退化为中位数
     */
    private int getModeOrMedian(int[] array) {
        if (array.length == 0) return 0;
        if (array.length == 1) return array[0];

        // 1. 统计频率
        // 使用 HashMap 统计，对于 SV 坐标这种离散整数非常快
        Map<Integer, Integer> counts = new HashMap<>();
        int maxCount = 0;
        int mode = array[0];

        for (int val : array) {
            int c = counts.merge(val, 1, Integer::sum);
            if (c > maxCount) {
                maxCount = c;
                mode = val;
            }
        }

        // 2. 决策：是否使用众数？
        // 策略：如果众数出现次数超过 1 次，就认为它是有效的 "Consensus"
        // 如果所有数都只出现 1 次 (maxCount == 1)，说明非常散乱，退化为中位数
        if (maxCount > 1) {
            return mode;
        } else {
            // 退化为中位数
            int[] sorted = Arrays.copyOf(array, array.length);
            Arrays.sort(sorted);
            return sorted[array.length / 2];
        }
    }


    public IRecord buildRecord(IRecord record) {
        cacheForINFO.clear();
        buildCoordinateAndCI();
        buildINFO();
        record.set(0, IntDList.wrap(cacheForCoordinate));
        record.set(1, length);
        record.set(2, indexOfSVType);
        // genotype
        record.set(3, updateEncodedGT());
        // gt metric
        record.set(4, EMPTY_LIST_FIELD);
        // id
        record.set(5, new Bytes(type + "_" + countForID++));
        // ref
        record.set(6, MISS_FIELD);
        // alt
        record.set(7, ALT);
        // qual、filter:默认设置为.
        record.set(8, MISS_FIELD);
        record.set(9, MISS_FIELD);
        // info
        for (int i = 0; i < requiredInfoMap.size(); i++) {
            Object value = requiredInfoMap.getByIndex(i);
            if (value == null) {
                cacheForINFO.add(null);
            } else if (value instanceof Bytes var1) {
                cacheForINFO.add(var1);
            } else {
                cacheForINFO.add(new Bytes(String.valueOf(value)));
            }
        }
        for (int i = 0; i < optionalInfoMap.size(); i++) {
            Object value = optionalInfoMap.getByIndex(i);
            if (value == null) {
                cacheForINFO.add(null);
            } else if (value instanceof Bytes v1) {
                cacheForINFO.add(v1);
            } else {
                cacheForINFO.add(new Bytes(value.toString()));
            }
        }
        record.set(10, cacheForINFO);
        // csv_location
        record.set(11, EMPTY_CSV);
        // annotation
        record.set(12, EMPTY_CSV);
        return record;
    }

    public Bytes updateEncodedGT() {
        fileIndexGTMap.clear();
        int sizeOfIndividual = IndividualManager.getInstance().sizeOfIndividual();

        for (int i = 0; i < svs.size(); i++) {
            StandardDecompositionSV sv = svs.get(i);
            int fileIndex = sv.getFileIndex();
            IGenotypes genotypes = sv.getGenotypes();
            // Genotype gty = genotypes.size() == 0 ? Genotype.of(-1, 1) : genotypes.get(0);
            Genotype gty = genotypes.size() == 0 ? Genotype.of(-1, -1) : genotypes.get(0);
            Genotype before = fileIndexGTMap.get(fileIndex);
            if (before == null) {
                fileIndexGTMap.put(fileIndex, gty);
                continue;
            }
            fileIndexGTMap.put(fileIndex, before.intcode() > gty.intcode() ? before : gty);
        }
        if (genotypes == null) {
            genotypes = new Genotypes(sizeOfIndividual);
        }
        int invalidGT = 0;
        float numOfIndividualWithSV = 0;
        for (int i = 0; i < sizeOfIndividual; i++) {
            if (fileIndexGTMap.containsKey(i)) {
                Genotype genotype = fileIndexGTMap.get(i);
                if (genotype.equals(GenotypeConstant.MISSING_GTY)) {
                    invalidGT++;
                } else if (!genotype.equals(GenotypeConstant.Wild_TYPE_Homozygous)) {
                    numOfIndividualWithSV++;
                }
                genotypes.set(i, genotype);
            } else {
                genotypes.set(i, GenotypeConstant.Wild_TYPE_Homozygous);
            }
        }

        float16Box.set(numOfIndividualWithSV / (sizeOfIndividual - invalidGT));
        requiredInfoMap.putByIndex(3, float16Box.toBytes());
        return encoder.set(genotypes).getAndEncode();
    }

    public void buildINFO() {
        requiredInfoMap.putByIndex(0, new Bytes(type));
        int end = cacheForCoordinate[2];
        requiredInfoMap.putByIndex(1, new Bytes(String.valueOf(end <= 0 ? -1 : end)));
        requiredInfoMap.putByIndex(2, new Bytes(String.valueOf(length)));

        optionalInfoMap.putByIndex(0, new Bytes(mergedSVCoordinateCIINFO.get(0) + "," + mergedSVCoordinateCIINFO.get(1)));
        optionalInfoMap.putByIndex(1, new Bytes(mergedSVCoordinateCIINFO.get(2) + "," + mergedSVCoordinateCIINFO.get(3)));
        optionalInfoMap.putByIndex(2, new Bytes(mergedSVCoordinateCIINFO.get(4) + "," + mergedSVCoordinateCIINFO.get(5)));
    }
}
