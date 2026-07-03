package edu.sysu.pmglab.kggsv.setting.command.merge.sv;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.kgg.option.KggBooleanOption;

/**
 * @author Wenjie Peng
 * @create 2026-01-23 14:01
 * @description
 */
public abstract class MergeMethodParam {
    // shared params
    public static int minSVLen = 0;
    public static int maxSVLen = 1_000_000;
    public static int numOfLoadedSV = 100_000_000;
    public static String mergeMethod = "pico";
    public static boolean outputBGZFormat = true;
    public static boolean retainMergeTrace = false;
    public static String consensusPositionCalculationMethod = "mode";

    protected MergeMethodParam() {
    }

    public static synchronized MergeMethodParam init(String method, ArgumentBinding params) {
        if (!MergeMethod.mergeMethodParamHashMap.containsKey(method)) {
            throw new IllegalArgumentException(
                    "Invalid method name: " + method + " (Existed: + "
                            + new LinkedSet<>(MergeMethod.mergeMethodParamHashMap.keySet())
                            + ")."
            );
        }
        MergeMethodParam mergeMethodParam = MergeMethod.mergeMethodParamHashMap.get(method);
        mergeMethodParam.parseRoot(params);
        return mergeMethodParam;
    }

    private void parseRoot(ArgumentBinding params) {
        if (params.contains("method")) {
            MergeMethodParam.mergeMethod = params.get("method");
        }
        if (params.contains("numOfLoadedSV")) {
            MergeMethodParam.numOfLoadedSV = Integer.parseInt(params.get("numOfLoadedSV"));
        }
        if (params.contains("minSVLen")) {
            MergeMethodParam.minSVLen = Integer.parseInt(params.get("minSVLen"));
        }
        if (params.contains("maxSVLen")) {
            MergeMethodParam.maxSVLen = Integer.parseInt(params.get("maxSVLen"));
        }
        if (params.contains("outputBGZFormat")) {
            MergeMethodParam.outputBGZFormat = KggBooleanOption.parseParameter(params.get("outputBGZFormat"), "outputBGZFormat");
        }
        if (params.contains("retainMergeTrace")) {
            MergeMethodParam.retainMergeTrace = KggBooleanOption.parseParameter(params.get("retainMergeTrace"), "retainMergeTrace");
        }
        if (params.contains("consensusPositionCalculationMethod")) {
            MergeMethodParam.consensusPositionCalculationMethod = params.get("consensusPositionCalculationMethod");
        }
        parse(params);
    }

    public abstract void parse(ArgumentBinding params);

    public abstract String digest();
}
