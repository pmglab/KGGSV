package edu.sysu.pmglab.kggsv.task.merge.gene.collection;

/**
 * 将「某样本在某转录本上的 SV 缓存下标区间」编码为单个 int，供稀疏表存储。
 *
 * <p>
 * 位设计：
 * - 第 31 位 (符号位)：标量有效标志位 (1 为有效，0 为空)。
 * - 第 15-29 位：存储该段区间范围的最大索引 (Max)。
 * - 第 0-14 位：存储该段区间范围的最小索引 (Min)。
 * <p>
 * 注意：Min/Max 各用 15 位，合法 SV 缓存下标范围为 {@code [0, 32767]}。
 * 超出时 {@link #processEncodedValue} 会抛出异常，避免静默截断导致错误比例。
 */
final class SVIndexRangeEncoding {

    /** 可打包进单个 int 的最大 SV 缓存下标（含）。 */
    static final int MAX_PACKABLE_SV_INDEX = 0x7FFF;

    private static final int MASK_15_BITS = 0x7FFF;
    private static final int MASK_HIGH_2 = 0xC0000000;
    private static final int BIT_31 = 0x80000000;
    private static final int SHIFT_15 = 15;

    private SVIndexRangeEncoding() {
        // 防止实例化
    }

    static void checkSVIndexPackable(int relativeIndexOfSV) {
        if (relativeIndexOfSV < 0 || relativeIndexOfSV > MAX_PACKABLE_SV_INDEX) {
            throw new IllegalStateException(
                    "SV cache index out of packable range [0, " + MAX_PACKABLE_SV_INDEX + "]: " + relativeIndexOfSV
                            + " (15-bit encoding would truncate and corrupt annotation). "
                            + "Reduce per-individual SV cache size or widen encoding.");
        }
    }

    /**
     * 将新的 SV 相对索引整合到现有的编码值中 (扩大区间)
     */
    static int processEncodedValue(int encodedValue, int relativeIndexOfSV) {
        checkSVIndexPackable(relativeIndexOfSV);
        if ((encodedValue & BIT_31) != 0) {
            int currentMin = encodedValue & MASK_15_BITS;
            int currentMax = (encodedValue >>> SHIFT_15) & MASK_15_BITS;
            int newMin = Math.min(relativeIndexOfSV, currentMin);
            int newMax = Math.max(relativeIndexOfSV, currentMax);
            checkSVIndexPackable(newMin);
            checkSVIndexPackable(newMax);
            return (encodedValue & MASK_HIGH_2) | (newMax << SHIFT_15) | newMin;
        }
        // 初次分配，最大值和最小值都是它自己
        return BIT_31 | (relativeIndexOfSV << SHIFT_15) | relativeIndexOfSV;
    }

    /**
     * 解码区间到传入的数组中
     * @return 成功解析返回数组，若无效标志位则返回 null
     */
    static int[] getRangeTo(int encodedValue, int[] range) {
        if ((encodedValue & BIT_31) == 0) {
            return null;
        }
        range[0] = encodedValue & MASK_15_BITS;
        range[1] = (encodedValue >>> SHIFT_15) & MASK_15_BITS;
        return range;
    }
}