package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.kgg.option.KggBooleanOption;

import java.io.File;
import java.util.Arrays;

public class CountRegressionRunnerSetting {
    String[] predictorFields = null;
    String[] weightFields = null;
    String adjustMethod;
    boolean countOnce = true;
    boolean combine = true;
    boolean controlPredictor = true;
    double freqRatio;
    File genePredictorFile;

    public String[] getPredictorFields() {
        return predictorFields;
    }

    public boolean isCombine() {
        return combine;
    }

    public String[] getWeightFields() {
        return weightFields;
    }

    public String getAdjustMethod() {
        return adjustMethod;
    }

    public boolean isControlPredictor() {
        return controlPredictor;
    }

    public double getFreqRatio() {
        return freqRatio;
    }

    public File getGenePredictorFile() {
        return genePredictorFile;
    }

    public boolean isCountOnce() {
        return countOnce;
    }

    public CountRegressionRunnerSetting(String[] predictorFields, String[] weightFields, String adjustMethod, boolean combine,
                                        boolean countOnce, boolean controlPredictor, double freqRatio, File genePredictorFile) {
        this.predictorFields = predictorFields;
        this.weightFields = weightFields;
        this.adjustMethod = adjustMethod;
        this.countOnce = countOnce;
        this.combine = combine;
        this.controlPredictor = controlPredictor;
        this.freqRatio = freqRatio;
        this.genePredictorFile = genePredictorFile;
    }

    @Override
    public String toString() {
        return "Value{" +
                "predictor=" + Arrays.toString(predictorFields) +
                ", weight=" + Arrays.toString(weightFields) +
                ", adjustMethod=" + adjustMethod +
                ", freqRatio=" + freqRatio +
                ", combineWeight='" + (combine ? "y" : "n") +
                ", countOnce='" + (countOnce ? "y" : "n") + '\'' +
                ", controlPredictor='" + (controlPredictor ? "y" : "n") + '\'' +
                '}';
    }

    public static class Converter implements IDynamicConverter<CountRegressionRunnerSetting> {
        @Override
        public CountRegressionRunnerSetting convert(String name, ArgumentBinding options) {
            // --runner <fieldGroup::field>,<fieldGroup::field>,... [c=<int>,<int>,<int>] [combine=y/n]
            String correctFormat = "Positional argument of --runner follows keyword argument: <field1>,<field2> [weight=<field3>,<field4>]" +
                    "[referenceAdjust=full/cut][controlPredictor=T/F|true/false] [combineWeight=T/F|true/false][countOnce=T/F|true/false]";
            String[] predictorFieldNames = null;
            String[] weightFieldNames = null;
            String adjustMethodName = "full";
            boolean removeDupSub = true;
            boolean composite = true;
            boolean controlPredictor = true;
            double freqRatio = 3;
            String predictorFieldOption = options.get("predictor");
            String weightFieldOption = options.get("weight");
            String adjustMethodOption = options.get("adjustMethod");
            String countOnceOption = options.get("countOnce");
            String combineWeightOption = options.get("combineWeight");
            String includeControlPredictorOption = options.get("controlPredictor");
            String freqRatioOption = options.get("freqRatio");
            String genePredictorFileOption = options.get("genePredictorFile");


            if (predictorFieldOption != null) {
                if (predictorFieldOption.trim().isEmpty()) {
                    predictorFieldNames = new String[0];
                } else {
                    predictorFieldNames = predictorFieldOption.split(",");
                }
            }
            if (weightFieldOption != null) {
                if (weightFieldOption.trim().isEmpty()) {
                    weightFieldNames = new String[0];
                } else {
                    weightFieldNames = weightFieldOption.split(",");
                }
            }
            if (adjustMethodOption != null) {
                adjustMethodName = adjustMethodOption;
            }
            if (freqRatioOption != null) {
                freqRatio = Double.parseDouble(freqRatioOption);
            }

            removeDupSub = KggBooleanOption.parseOptional(countOnceOption, true, "countOnce");
            composite = KggBooleanOption.parseOptional(combineWeightOption, true, "combineWeight");
            controlPredictor = KggBooleanOption.parseOptional(includeControlPredictorOption, true, "controlPredictor");

            File genePredictorFile = null;
            if (genePredictorFileOption != null && !genePredictorFileOption.trim().isEmpty()) {
                genePredictorFile = new File(genePredictorFileOption.trim());
            }

            if (predictorFieldNames == null) {
                throw new ParameterException(correctFormat);
            } else if (weightFieldNames == null) {
                throw new ParameterException(correctFormat);
            } else if (!adjustMethodOption.toLowerCase().startsWith("full") && !adjustMethodOption.toLowerCase().startsWith("cut")) {
                throw new ParameterException("Invalid value of " + adjustMethodOption + " for adjustMethod of --runner");
            }


            //FIXME: check the predictorFieldNames exist
            return new CountRegressionRunnerSetting(predictorFieldNames, weightFieldNames, adjustMethodName, composite, removeDupSub, controlPredictor, freqRatio, genePredictorFile);
        }
    }
}
