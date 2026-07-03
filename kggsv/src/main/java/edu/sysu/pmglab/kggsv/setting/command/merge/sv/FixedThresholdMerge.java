package edu.sysu.pmglab.kggsv.setting.command.merge.sv;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.kgg.option.KggBooleanOption;

/**
 * @author Wenjie Peng
 * @create 2026-01-23 14:00
 * @description
 */
public class FixedThresholdMerge extends MergeMethodParam {

    static final FixedThresholdMerge INSTANCE = new FixedThresholdMerge();
    private int distance = 1000;
    private boolean enableMergeSameSample = false;

    private FixedThresholdMerge() {

    }

    public static int getMergedDistance() {
        return INSTANCE.distance;
    }

    public static boolean enableMergeSameSample() {
        return INSTANCE.enableMergeSameSample;
    }

    @Override
    public void parse(ArgumentBinding params) {
        if (params.contains("distance")) {
            this.distance = Integer.parseInt(params.get("distance"));
        }
        if (params.contains("mergeSameSample")) {
            this.enableMergeSameSample = KggBooleanOption.parseParameter(params.get("mergeSameSample"), "mergeSameSample");
        }
    }

    @Override
    public String digest() {
        return "fixed_threshold" + "," + distance + "," + enableMergeSameSample
                + "," + numOfLoadedSV+ "," + maxSVLen+ "," + minSVLen+
                "," + consensusPositionCalculationMethod;
    }
}
