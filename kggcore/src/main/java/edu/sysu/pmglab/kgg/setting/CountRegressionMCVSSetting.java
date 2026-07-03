package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.kgg.option.KggBooleanOption;

import java.util.Arrays;

public class CountRegressionMCVSSetting {
    String[] predictorFields = null;
    String[] weightFields = null;
    boolean countOnce = true;
    boolean combine = true;

    public String[] getPredictorFields() {
        return predictorFields;
    }

    public String[] getWeightFields() {
        return weightFields;
    }

    public boolean isCountOnce() {
        return countOnce;
    }

    public int unitLenThreshold;
    public int[] lengthInRegion;
    public float overlappedProportion;
    public float pValueInRegion;
    public int unitSizeThreshold;
    public int[] variantInRegion;
    public boolean scanBySize;
    String adjustMethod;

    public CountRegressionMCVSSetting(String[] predictorFields, String[] weightFields,
                                      boolean combine, boolean countOnce, int unitLenThreshold, int[] lengthInRegion,
                                      float overlappedProportion, float pValueInRegion, int unitSizeThreshold, int[] variantInRegion,
                                      boolean scanBySize, String adjustMethod) {
        this.predictorFields = predictorFields;
        this.weightFields = weightFields;
        this.countOnce = countOnce;
        this.combine = combine;
        this.unitLenThreshold = unitLenThreshold;
        this.lengthInRegion = lengthInRegion;
        this.overlappedProportion = overlappedProportion;
        this.pValueInRegion = pValueInRegion;
        this.unitSizeThreshold = unitSizeThreshold;
        this.variantInRegion = variantInRegion;
        this.scanBySize = scanBySize;
        this.adjustMethod = adjustMethod;
    }

    public String getAdjustMethod() {
        return adjustMethod;
    }

    @Override
    public String toString() {
        return "Value{" +
                "predictor=" + Arrays.toString(predictorFields) +
                ", weight=" + Arrays.toString(weightFields) +
                ", combine=" + (combine ? "y" : "n") +
                ", countOnce=" + (countOnce ? "y" : "n") +
                ", lengthThreshold=" + unitLenThreshold +
                ", scanRegionLength=" + Arrays.toString(lengthInRegion) +
                ", variantSizeThreshold=" + unitSizeThreshold +
                ", scanRegionSize=" + Arrays.toString(variantInRegion) +
                ", pValueInRegion=" + pValueInRegion +
                ", overlappedProportion=" + overlappedProportion +
                ", adjustMethod=" + adjustMethod +
                '}';
    }

    public static class Converter implements IDynamicConverter<CountRegressionMCVSSetting> {
        @Override
        public CountRegressionMCVSSetting convert(String name, ArgumentBinding options) {
            // --runner <fieldGroup::field>,<fieldGroup::field>,... [c=<int>,<int>,<int>] [combine=y/n]
            String correctFormat = "Positional argument of --mcvs follows keyword argument: <field1>,<field2> [weight=<field3>,<field4>]" +
                    "[adjustMethod=predict/subtract] [combine=y/n][countOnce=y/n]";
            String[] predictorFieldNames = null;
            String[] weightFieldNames = null;
            boolean removeDupSub = true;
            boolean composite = true;
            String adjustMethodName="cut";
            String predictorFieldOption = options.get("predictor");
            String weightFieldOption = options.get("weight");
            String countOnceOption = options.get("countOnce");
            String compositeOption = options.get("combine");
            String adjustMethodOption = options.get("adjustMethod");

            int unitLenThreshold = 10000;
            int[] lengthInRegion = new int[]{1500, 2000, 2500, 3000};
            float overlappedProportion = 0.6f;
            float pValueInRegion = 0.25f;
            int unitSizeThreshold = 50;
            int[] variantInRegion = new int[]{10, 20, 30, 40, 50};
            boolean scanBySize = true;

            String[] tmp = null;
            String unitLenThresholdOption = options.get("lengthThreshold");
            String lengthInRegionOption = options.get("scanRegionLength");
            String overlappedProportionOption = options.get("overlappedProportion");
            String pValueInRegionOption = options.get("pValueInRegion");
            String unitSizeThresholdOption = options.get("sizeThreshold");
            String variantInRegionOption = options.get("scanRegionSize");
            String scanBySizeOption = options.get("scanBySize");


            if (predictorFieldOption != null) {
                if (predictorFieldOption.trim().length() == 0) {
                    predictorFieldNames = new String[0];
                } else {
                    predictorFieldNames = predictorFieldOption.split(",");
                }
            }
            if (weightFieldOption != null) {
                if (weightFieldOption.trim().length() == 0) {
                    weightFieldNames = new String[0];
                } else {
                    weightFieldNames = weightFieldOption.split(",");
                }
            }
            if (adjustMethodOption != null) {
                adjustMethodName = adjustMethodOption;
            }
            if (unitLenThresholdOption != null) {
                unitLenThreshold = Integer.parseInt(unitLenThresholdOption);
            }

            if (lengthInRegionOption != null) {
                if (lengthInRegionOption.trim().length() != 0) {
                    tmp = lengthInRegionOption.split(",");
                }
                if (tmp != null) {
                    lengthInRegion = new int[tmp.length];
                    for (int i = 0; i < tmp.length; i++) {
                        lengthInRegion[i] = Integer.parseInt(tmp[i]);
                    }
                }
            }

            if (variantInRegionOption != null) {
                if (variantInRegionOption.trim().length() != 0) {
                    tmp = variantInRegionOption.split(",");
                }
                if (tmp != null) {
                    variantInRegion = new int[tmp.length];
                    for (int i = 0; i < tmp.length; i++) {
                        variantInRegion[i] = Integer.parseInt(tmp[i]);
                    }
                }
            }

            if (pValueInRegionOption != null) {
                pValueInRegion = Float.parseFloat(pValueInRegionOption);
            }

            if (overlappedProportionOption != null) {
                overlappedProportion = Float.parseFloat(overlappedProportionOption);
            }
            if (unitSizeThresholdOption != null) {
                unitSizeThreshold = Integer.parseInt(unitSizeThresholdOption);
            }

            removeDupSub = KggBooleanOption.parseOptional(countOnceOption, true, "countOnce");
            composite = KggBooleanOption.parseOptional(compositeOption, true, "combine");
            scanBySize = KggBooleanOption.parseOptional(scanBySizeOption, true, "scanBySize");
            if (predictorFieldNames == null) {
                throw new ParameterException(correctFormat);
            } else if (weightFieldNames == null) {
                throw new ParameterException(correctFormat);
            }

            //FIXME: check the predictorFieldNames exist
            return new CountRegressionMCVSSetting(predictorFieldNames, weightFieldNames, composite, removeDupSub,
                    unitLenThreshold, lengthInRegion, overlappedProportion, pValueInRegion, unitSizeThreshold, variantInRegion, scanBySize,adjustMethodName);


        }
    }
}