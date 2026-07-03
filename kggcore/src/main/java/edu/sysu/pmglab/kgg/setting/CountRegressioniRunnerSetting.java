package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.option.KggBooleanOption;

import java.util.Arrays;

public class CountRegressioniRunnerSetting {
    String[] predictorFields = null;
    String[] weightFields = null;
    String adjustMethod;
    boolean countOnce = true;
    boolean combine = true;
    LiveFile interactionUnitFile = null;
    double scoreFilterThreshold = 0.0;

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

    public boolean iscountOnce() {
        return countOnce;
    }

    public CountRegressioniRunnerSetting(String[] predictorFields, String[] weightFields, String adjustMethod, boolean combine, boolean countOnce) {
        this.predictorFields = predictorFields;
        this.weightFields = weightFields;
        this.adjustMethod = adjustMethod;
        this.countOnce = countOnce;
        this.combine = combine;
    }

    @Override
    public String toString() {
        return "Value{" +
                "predictor=" + Arrays.toString(predictorFields) +
                ", weight=" + Arrays.toString(weightFields) +
                ", adjustMethod=" + adjustMethod +
                ", combine='" + (combine ? "y" : "n") +
                ", countOnce='" + (countOnce ? "y" : "n") + '\'' +
                '}';
    }

    public static class Converter implements IDynamicConverter<CountRegressioniRunnerSetting> {
        @Override
        public CountRegressioniRunnerSetting convert(String name, ArgumentBinding options) {
            // --runner <fieldGroup::field>,<fieldGroup::field>,... [c=<int>,<int>,<int>] [combine=y/n]
            String correctFormat = "Positional argument of --runner follows keyword argument: <field1>,<field2> [weight=<field3>,<field4>]" +
                    "[adjustMethod=predict/subtract] [combine=y/n][countOnce=y/n]";
            String[] predictorFieldNames = null;
            String[] weightFieldNames = null;
            String adjustMethodName = "predictor";
            boolean removeDupSub = true;
            boolean composite = true;
            String predictorFieldOption = options.get("predictor");
            String weightFieldOption = options.get("weight");
            String adjustMethodOption = options.get("adjustMethod");
            String countOnceOption = options.get("countOnce");
            String compositeOption = options.get("combine");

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
            removeDupSub = KggBooleanOption.parseOptional(countOnceOption, true, "countOnce");
            composite = KggBooleanOption.parseOptional(compositeOption, true, "combine");
            if (predictorFieldNames == null) {
                throw new ParameterException(correctFormat);
            } else if (weightFieldNames == null) {
                throw new ParameterException(correctFormat);
            }

            //FIXME: check the predictorFieldNames exist
            return new CountRegressioniRunnerSetting(predictorFieldNames, weightFieldNames, adjustMethodName, composite, removeDupSub);
        }
    }
}
