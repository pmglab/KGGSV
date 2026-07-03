package edu.sysu.pmglab.kggsv.setting.command.merge.sv;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.kgg.option.KggBooleanOption;

/**
 * @author Wenjie Peng
 * @create 2026-01-23 14:01
 * @description
 */
public class PicoMerge extends MergeMethodParam {
    static final PicoMerge INSTANCE = new PicoMerge();
    static boolean enableMergeSameSample = false;
    /**
     * true：INS 在 start 与 end 相同时合并（忽略 length 差异，提升同基因位点统计功效）；
     * false：当前默认行为，length/end 均参与折叠与 OPTICS 距离。
     */
    static boolean forceSameStartEndMerge = false;
    int minNeighbor = 2;
    double radius = 1000;
    int collapsedDist = 3;
    int densityCap = 10000;
    /**
     * 单叶 OPTICS 展开后的 rep 数上限（极高密度区缩小物理 buffer，避免 expandIdx 爆炸）
     */
    int opticsExpandRepCap = 16000;
    /**
     * ForkJoin 叶子任务 rep 数阈值：&gt;0 为固定值；0 表示按 rep 总数与线程数自动估算。
     * 越小 → chunk 越多、边界 stitching 越细、越慢；越大 → chunk 越少、越快，极密区可能略有偏差。
     */
    int forkJoinLeafThreshold = 0;
    /** 自动模式下 leaf 阈值下限 */
    int forkJoinLeafThresholdMin = 2000;
    /** 自动模式：threshold = max(min, repCount / (threadNum * divisor)) */
    int forkJoinLeafAutoDivisor = 4;
    /**
     * 自动模式 leaf 阈值硬上限。过大时整染色体仅拆成极少数 leaf，单叶 OPTICS 可占满 1 核数小时。
     */
    int forkJoinLeafThresholdMax = 3500;
    /** 至少拆成 threadNum × 该值的 leaf 数，保证并行度 */
    int forkJoinMinLeavesPerThread = 4;
    double baseTolerance = 50;
    double lengthToleranceRatio = 0.05;

    private PicoMerge() {

    }

    public static int getMinNeighbor() {
        return INSTANCE.minNeighbor;
    }

    public static double getRadius() {
        return INSTANCE.radius;
    }

    public static int getDensityCap() {
        return INSTANCE.densityCap;
    }

    public static int getOpticsExpandRepCap() {
        return INSTANCE.opticsExpandRepCap;
    }

    public static int getForkJoinLeafThreshold() {
        return INSTANCE.forkJoinLeafThreshold;
    }

    public static int getForkJoinLeafThresholdMin() {
        return INSTANCE.forkJoinLeafThresholdMin;
    }

    public static int getForkJoinLeafAutoDivisor() {
        return INSTANCE.forkJoinLeafAutoDivisor;
    }

    public static int getForkJoinLeafThresholdMax() {
        return INSTANCE.forkJoinLeafThresholdMax;
    }

    public static int getForkJoinMinLeavesPerThread() {
        return INSTANCE.forkJoinMinLeavesPerThread;
    }

    public static double getBaseTolerance() {
        return INSTANCE.baseTolerance;
    }

    public static double getLengthToleranceRatio() {
        return INSTANCE.lengthToleranceRatio;
    }

    public static int getCollapsedDist() {
        return INSTANCE.collapsedDist;
    }

    public static boolean isEnableMergeSameSample() {
        return enableMergeSameSample;
    }

    public static boolean isForceSameStartEndMerge() {
        return forceSameStartEndMerge;
    }

    @Override
    public void parse(ArgumentBinding params) {
        if (params.contains("minNeighbor")) {
            minNeighbor = Integer.parseInt(params.get("minNeighbor"));
        }
        if (params.contains("radius")) {
            radius = Integer.parseInt(params.get("radius"));
        }
        if (params.contains("baseTolerance")) {
            baseTolerance = Double.parseDouble(params.get("baseTolerance"));
        }
        if (params.contains("lengthToleranceRatio")) {
            lengthToleranceRatio = Double.parseDouble(params.get("lengthToleranceRatio"));
        }
        if (params.contains("densityCap")) {
            densityCap = Integer.parseInt(params.get("densityCap"));
        }
        if (params.contains("opticsExpandRepCap")) {
            opticsExpandRepCap = Integer.parseInt(params.get("opticsExpandRepCap"));
        }
        if (params.contains("forkJoinLeafThreshold")) {
            forkJoinLeafThreshold = Integer.parseInt(params.get("forkJoinLeafThreshold"));
        }
        if (params.contains("forkJoinLeafThresholdMin")) {
            forkJoinLeafThresholdMin = Integer.parseInt(params.get("forkJoinLeafThresholdMin"));
        }
        if (params.contains("forkJoinLeafAutoDivisor")) {
            forkJoinLeafAutoDivisor = Math.max(1, Integer.parseInt(params.get("forkJoinLeafAutoDivisor")));
        }
        if (params.contains("forkJoinLeafThresholdMax")) {
            forkJoinLeafThresholdMax = Math.max(512, Integer.parseInt(params.get("forkJoinLeafThresholdMax")));
        }
        if (params.contains("forkJoinMinLeavesPerThread")) {
            forkJoinMinLeavesPerThread = Math.max(1, Integer.parseInt(params.get("forkJoinMinLeavesPerThread")));
        }
        if (params.contains("collapsedDist")) {
            collapsedDist = Integer.parseInt(params.get("collapsedDist"));
        }
        if (params.contains("mergeSameSample")) {
            enableMergeSameSample = KggBooleanOption.parseParameter(params.get("mergeSameSample"), "mergeSameSample");
        }
        if (params.contains("forceSameStartEndMerge")) {
            forceSameStartEndMerge = KggBooleanOption.parseParameter(params.get("forceSameStartEndMerge"), "forceSameStartEndMerge");
        }

    }

    @Override
    public String digest() {
        return "pico" + "," + minNeighbor + "," + radius + "," +
                collapsedDist + "," + densityCap + "," + opticsExpandRepCap + "," +
                forkJoinLeafThreshold + "," + forkJoinLeafThresholdMin + "," + forkJoinLeafAutoDivisor + "," +
                forkJoinLeafThresholdMax + "," + forkJoinMinLeavesPerThread + "," +
                baseTolerance + "," + lengthToleranceRatio + "," + enableMergeSameSample + "," + forceSameStartEndMerge
                + "," + numOfLoadedSV+ "," + maxSVLen+ "," + minSVLen+ "," + consensusPositionCalculationMethod;

    }


}
