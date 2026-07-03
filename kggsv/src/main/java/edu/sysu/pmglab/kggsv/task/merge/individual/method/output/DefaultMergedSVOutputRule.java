package edu.sysu.pmglab.kggsv.task.merge.individual.method.output;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.constant.GenotypeConstant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.FixedIndexableMap;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.kggsv.task.merge.individual.base.IndividualManager;
import edu.sysu.pmglab.sdfa.genome.SVCoordinate;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import gnu.trove.map.hash.TIntObjectHashMap;

/**
 * @author Wenjie Peng
 * @create 2025-11-17 14:38
 * @description
 */
public class DefaultMergedSVOutputRule implements MergedSVOutputRule {
    DList<StandardDecompositionSV> svs;
    ByteStream cache = new ByteStream();
    // 必填字段Map
    protected FixedIndexableMap<String, Object> requiredInfoMap;
    // 可选字段Map
    protected FixedIndexableMap<String, Object> optionalInfoMap;
    TIntObjectHashMap<Genotype> fileIndexGTMap = new TIntObjectHashMap<>();
    // 记录POS、END和LEN信息
    IntDList mergedSVCoordinateINFO = IntDList.wrap(new int[3]);
    // 记录CI_POS(2个int),CI_END(2个int),CI_LEN(2个int)信息
    IntDList mergedSVCoordinateCIINFO = IntDList.wrap(new int[6]);

    public DefaultMergedSVOutputRule() {
        requiredInfoMap = new FixedIndexableMap<>(REQUIRED_INFO_KEYS);
        optionalInfoMap = new FixedIndexableMap<>(OPTIONAL_INFO_KEYS);
    }

    public TIntObjectHashMap<Genotype> getFileIndexGTMap() {
        fileIndexGTMap.clear();
        for (int i = 0; i < svs.size(); i++) {
            StandardDecompositionSV sv = svs.get(i);
            int fileIndex = sv.getFileIndex();
            IGenotypes genotypes = sv.getGenotypes();
            Genotype gty = genotypes.size() == 0 ? Genotype.of(-1, 1) : genotypes.get(0);
            Genotype before = fileIndexGTMap.get(fileIndex);
            if (before == null) {
                fileIndexGTMap.put(fileIndex, gty);
                continue;
            }
            fileIndexGTMap.put(fileIndex, before.intcode() > gty.intcode() ? before : gty);
        }
        return fileIndexGTMap;
    }

    /**
     * 默认使用平均数作为SV发生位置
     */
    private void calculateCoordinateRelatedINFO() {
        int size = svs.size();
        SVCoordinate hookedCoordinate = svs.get(0).getCoordinate();
        int hookPos = hookedCoordinate.getPos(), hookEnd = hookedCoordinate.getEnd();
        int hookLen = svs.get(0).length();
        int sumOfBiasPos = 0, sumOfBiasEnd = 0, sumOfBiasLen = 0;
        int minPos = Integer.MAX_VALUE, minEnd = Integer.MAX_VALUE, minLen = Integer.MAX_VALUE;
        int maxPos = Integer.MIN_VALUE, maxEnd = Integer.MIN_VALUE, maxLen = Integer.MIN_VALUE;
        for (int i = 0; i < size; i++) {
            StandardDecompositionSV sv = svs.get(i);
            SVCoordinate coordinate = sv.getCoordinate();
            int pos = coordinate.getPos();
            int end = coordinate.getEnd();
            int len = sv.length();

            sumOfBiasPos += (pos - hookPos);
            sumOfBiasEnd += (end - hookEnd);
            sumOfBiasLen += (len - hookLen);

            minPos = Math.min(pos, minPos);
            minEnd = Math.min(end, minEnd);
            minLen = Math.min(len, minLen);

            maxPos = Math.max(pos, maxPos);
            maxEnd = Math.max(end, maxEnd);
            maxLen = Math.max(len, maxLen);
        }
        mergedSVCoordinateINFO.set(0, hookPos + sumOfBiasPos / size);
        mergedSVCoordinateINFO.set(1, hookEnd + sumOfBiasEnd / size);
        mergedSVCoordinateINFO.set(2, hookLen + sumOfBiasLen / size);
        mergedSVCoordinateCIINFO.set(0, minPos - mergedSVCoordinateINFO.get(0));
        mergedSVCoordinateCIINFO.set(1, maxPos - mergedSVCoordinateINFO.get(0));
        mergedSVCoordinateCIINFO.set(2, minEnd - mergedSVCoordinateINFO.get(1));
        mergedSVCoordinateCIINFO.set(3, maxEnd - mergedSVCoordinateINFO.get(1));
        mergedSVCoordinateCIINFO.set(4, minLen - mergedSVCoordinateINFO.get(2));
        mergedSVCoordinateCIINFO.set(5, maxLen - mergedSVCoordinateINFO.get(2));
    }

    public void init(DList<StandardDecompositionSV> svs) {
        if (svs == null || svs.isEmpty()) {
            throw new UnsupportedOperationException("Can't init null OR empty Standardized Decomposition SVs.");
        }
        this.svs = svs;
    }

    private void buildRequiredInfo() {
        requiredInfoMap.put("SVTYPE", svs.get(0).getType().getName());
        int end = mergedSVCoordinateINFO.get(1);
        requiredInfoMap.put("END", end <= 0 ? -1 : end);
        requiredInfoMap.put("SVLEN", mergedSVCoordinateINFO.get(2));
    }

    private void buildOptionInfo() {
        optionalInfoMap.put("CI_POS", mergedSVCoordinateCIINFO.get(0) + "," + mergedSVCoordinateCIINFO.get(1));
        optionalInfoMap.put("CI_END", mergedSVCoordinateCIINFO.get(2) + "," + mergedSVCoordinateCIINFO.get(3));
        optionalInfoMap.put("CI_LEN", mergedSVCoordinateCIINFO.get(4) + "," + mergedSVCoordinateCIINFO.get(5));
    }


    @Override
    public String output() {
        return null;
    }

    public Bytes getOutputBytes() {
        calculateCoordinateRelatedINFO();
        buildRequiredInfo();
        buildOptionInfo();
        cache.clear();
        // "#CHR\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
        StandardDecompositionSV firstSDSV = svs.get(0);
        // CHR
        cache.write(ASCIIUtility.toASCII(firstSDSV.getCoordinate().getChromosomeName(), Constant.CHAR_SET));
        cache.write(Constant.TAB);
        // POS
        cache.write(ASCIIUtility.toASCII(mergedSVCoordinateINFO.get(0)));
        cache.write(Constant.TAB);
        // ID
        cache.write(Constant.PERIOD);
        cache.write(Constant.TAB);
        // REF
        cache.write(Constant.PERIOD);
        cache.write(Constant.TAB);
        // ALT
        cache.write(ASCIIUtility.toASCII(firstSDSV.getType().getName(), Constant.CHAR_SET));
        cache.write(Constant.TAB);
        // QUAL
        cache.write(Constant.PERIOD);
        cache.write(Constant.TAB);
        // FILTER
        cache.write(Constant.PERIOD);
        cache.write(Constant.TAB);
        // INFO
        // 1. 必要字段
        for (int i = 0; i < REQUIRED_INFO_KEYS.size(); i++) {
            Object value = requiredInfoMap.getByIndex(i);
            if (i != 0) {
                cache.write(Constant.SEMICOLON);
            }
            cache.write(REQUIRED_INFO_KEYS_BYTES.valueOf(i));
            cache.write(Constant.EQUAL);
            cache.write(ASCIIUtility.toASCII(value.toString(), Constant.CHAR_SET));
        }
        // 2. 输出可选字段（仅非null）
        for (int i = 0; i < OPTIONAL_INFO_KEYS.size(); i++) {
            Object value = optionalInfoMap.getByIndex(i);
            if (value != null) {
                cache.write(Constant.SEMICOLON);
                cache.write(OPTIONAL_INFO_KEYS_BYTES.valueOf(i));
                cache.write(Constant.EQUAL);
                cache.write(ASCIIUtility.toASCII(value.toString(), Constant.CHAR_SET));
            }
        }
        cache.write(Constant.SEMICOLON);
        requiredInfoMap.clear();
        optionalInfoMap.clear();
        cache.write(Constant.TAB);
        // FORMAT
        cache.write(GenotypeConstant.GT);
        cache.write(Constant.TAB);
        // GT
        int sizeOfIndividual = IndividualManager.getInstance().sizeOfIndividual();
        int endLoop = sizeOfIndividual - 1;
        TIntObjectHashMap<Genotype> fileIndexGTMap = getFileIndexGTMap();
        for (int i = 0; i < sizeOfIndividual; i++) {
            Genotype genotype = fileIndexGTMap.get(i);
            cache.write(genotype == null?GenotypeConstant.Wild_TYPE_Homozygous.toASCII(false):genotype.toASCII(false));
            cache.write(endLoop != i ? Constant.TAB : Constant.NEWLINE);
        }
        return cache.asBytes(false);
    }
}
