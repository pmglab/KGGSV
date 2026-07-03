package edu.sysu.pmglab.kggsv.setting.command.merge.sv;

import java.util.HashMap;

/**
 * @author Wenjie Peng
 * @create 2026-01-24 16:55
 * @description
 */
public enum MergeMethod {
    OPTICS("pico", PicoMerge.INSTANCE),

    FIXED_THRESHOLD("fixed_threshold", FixedThresholdMerge.INSTANCE);

    final String methodName;
    final MergeMethodParam param;

    MergeMethod(String methodName, MergeMethodParam param) {
        this.param = param;
        this.methodName = methodName;
    }

    static final HashMap<String, MergeMethodParam> mergeMethodParamHashMap = new HashMap<>();

    static {
        for (MergeMethod value : MergeMethod.values()) {
            mergeMethodParamHashMap.put(value.methodName, value.param);
        }
    }

    public static MergeMethodParam get(String methodName) {
        return mergeMethodParamHashMap.get(methodName);
    }
}
