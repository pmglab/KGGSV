package edu.sysu.pmglab.annotation;

import edu.sysu.pmglab.utils.Assert;
import gnu.trove.map.hash.THashMap;

import java.util.Map;

/**
 * @author mxli
 */
public enum VarGeneFeatureType {
    /** 结构变异区间完全覆盖转录本基因组 span：缺失 */
    DEL_ALL((byte) -3, "del_all", "DEL_ALL"),
    /** 结构变异区间完全覆盖转录本基因组 span：倒位 */
    INV_ALL((byte) -2, "inv_all", "INV_ALL"),
    /** 结构变异区间完全覆盖转录本基因组 span：重复 */
    DUP_ALL((byte) -1, "dup_all", "DUP_ALL"),
    FRAME_SHIFT((byte) 0, "frameshift"),
    NON_FRAME_SHIFT((byte) 1, "nonframeshift"),
    START_LOSS((byte) 2, "startloss"),
    STOP_LOSS((byte) 3, "stoploss"),
    STOP_GAINED((byte) 4, "stopgain"),
    SPLICING((byte) 5, "splicing"),
    MISSENSE((byte) 6, "missense"),
    SYNONYMOUS((byte) 7, "synonymous"),
    EXONIC((byte) 8, "exonic"),
    FIVE_PRIME_UTR((byte) 9, "5UTR", "5'UTR", "5_UTR"),
    THREE_PRIME_UTR((byte) 10, "3UTR","3'UTR", "3_UTR"),
    INTRONIC((byte) 11, "intronic"),
    UPSTREAM((byte) 12, "upstream"),
    DOWNSTREAM((byte) 13, "downstream"),
    NC_RNA((byte) 14, "ncRNA"),
    INTERGENIC((byte) 15, "intergenic"),
    MONOMORPHIC((byte) 16, "monomorphic"),
    UNKNOWN((byte) 17, "unknown", "un_known");

    public final byte index;
    private final String msg;


    VarGeneFeatureType(byte code, String... names) {
        Assert.that(names != null && names.length >= 1);
        this.index = code;
        this.msg = names[0];

        TypeDict.putName(toString(), this);
        for (String name : names) {
            TypeDict.putName(name, this);
        }
        TypeDict.putIndex(this.index, this);
    }


    public String getFeatureName() {
        return this.msg;
    }

    public byte getFeatureID() {
        return this.index;
    }

    public static String getFeatureName(int id) {
        VarGeneFeatureType t = TypeDict.getByIndex(id);
        return t == null ? "." : t.getFeatureName();
    }

    /**
     * {@code HitGeneRegionTypes} 列用的亚区类别码（非 {@link #index}）。5–7 表示全转录本 SV 粗类型
     * （避开 {@code 10+k} 内含子编码，与内含子数目无关），与 {@link #DEL_ALL}/{@link #INV_ALL}/{@link #DUP_ALL}
     * 及 {@link #getFeatureName(int)} 标签一致。
     */
    public static final short HIT_REGION_CODE_DEL_ALL = 5;
    public static final short HIT_REGION_CODE_INV_ALL = 6;
    public static final short HIT_REGION_CODE_DUP_ALL = 7;

    /** 仅当 {@link #isWholeTranscriptStructuralSv(byte)} 为真时调用 */
    public static short hitRegionTypeCodeForWholeTranscriptFeature(byte featureTypeId) {
        switch (featureTypeId) {
            case -3:
                return HIT_REGION_CODE_DEL_ALL;
            case -2:
                return HIT_REGION_CODE_INV_ALL;
            case -1:
                return HIT_REGION_CODE_DUP_ALL;
            default:
                throw new IllegalArgumentException("not whole-transcript SV feature id: " + featureTypeId);
        }
    }

    public static byte getFeatureID(String name) {
        return TypeDict.get(name).getFeatureID();
    }



    public static byte[] getExonicIDs() {
        return new byte[]{FRAME_SHIFT.index, MISSENSE.index, NON_FRAME_SHIFT.index,
                START_LOSS.index, STOP_GAINED.index, STOP_LOSS.index, SYNONYMOUS.index};
    }
    /** 原 {@code variantsCounters} 长度：feature id {@code 0}…{@link #UNKNOWN}{@code (17)}，共 18 格 */
    public static int variantsCounterArrayLength() {
        return UNKNOWN.index + 1;
    }

    public static int getTotalFeatureNum() {
        return variantsCounterArrayLength();
    }

    /**
     * {@code fullVariantsCounters} 长度：仅承载 id&lt;0 的全转录本 SV 粗类型（{@link #DEL_ALL}…{@link #DUP_ALL}），共 3 格。
     * 下标 {@code = featureId - DEL_ALL.index}（即 -3→0，-2→1，-1→2）。
     */
    public static final int FULL_VARIANT_FEATURE_COUNTER_LENGTH =
            (int) DUP_ALL.index - (int) DEL_ALL.index + 1;

    public static int fullVariantsCounterArrayLength() {
        return FULL_VARIANT_FEATURE_COUNTER_LENGTH;
    }

    /** @param negativeFeatureId 须 &lt; 0 */
    public static int fullVariantsCounterIndex(byte negativeFeatureId) {
        if (negativeFeatureId >= 0) {
            throw new IllegalArgumentException("fullVariantsCounterIndex expects negative id, got " + negativeFeatureId);
        }
        return (int) negativeFeatureId - (int) DEL_ALL.index;
    }

    /** 是否为「SV 区间完全覆盖转录本」的三种 coarse 类型之一 */
    public static boolean isWholeTranscriptStructuralSv(byte typeId) {
        return typeId == DEL_ALL.index || typeId == INV_ALL.index || typeId == DUP_ALL.index;
    }
    public String getName() {
        return msg;
    }

    static class TypeDict {
        static final Map<String, VarGeneFeatureType> dicts = new THashMap<>();
        static final Map<Integer, VarGeneFeatureType> indexDicts = new THashMap<>();

        public static VarGeneFeatureType get(String name) {
            return dicts.get(name);
        }

        public static VarGeneFeatureType getByIndex(int index) {
            return indexDicts.get(index);
        }

        public static void putName(String name, VarGeneFeatureType type) {
            dicts.put(name, type);
        }

        public static void putIndex(int index, VarGeneFeatureType type) {
            indexDicts.put(index, type);
        }
    }
}