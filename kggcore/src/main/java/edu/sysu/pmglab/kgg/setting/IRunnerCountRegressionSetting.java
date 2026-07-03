package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.option.KggBooleanOption;

import java.io.IOException;
import java.util.Arrays;

public class IRunnerCountRegressionSetting {
    String[] predictorFields = null;
    String[] weightFields = null;
    LiveFile interactionUnitFile = null;
    double scoreFilterThreshold = 0.0;
    boolean countOnce = true;
    boolean combine = true;
    public String[] getPredictorFields() {return predictorFields;}
    public String[] getWeightFields() {return weightFields;}
    public LiveFile getInteractionUnitFile() {return interactionUnitFile;}
    public double getScoreFilterThreshold() {return scoreFilterThreshold;}

    public boolean isCountOnce() {return countOnce;}
    public boolean isCombine() {return combine;}

    public IRunnerCountRegressionSetting(String interactionUnitFile, double scoreFilterThreshold,
                                         String[] predictorFieldNames,String[] weightFieldNames,
                                         boolean countOnce, boolean combine) throws IOException {
        this.interactionUnitFile = LiveFile.of(interactionUnitFile);
        this.scoreFilterThreshold = scoreFilterThreshold;
        this.predictorFields = predictorFieldNames;
        this.weightFields = weightFieldNames;
        this.countOnce = countOnce;
        this.combine = combine;
    }

    @Override
    public String toString() {
        return "Value{" +
                "" +
                "predictor=" + Arrays.toString(predictorFields) +
                ", weight=" + Arrays.toString(weightFields) +
                ", combine='" + (combine ? "y" : "n") + '\''+
                ", countOnce='" + (countOnce ? "y" : "n") + '\''+
                ", interaction Unit File=" + interactionUnitFile.path() +
                ", score Filter Threshold=" + scoreFilterThreshold +
                '}';
    }

    public static class Converter implements IDynamicConverter<IRunnerCountRegressionSetting> {
        @Override
        public IRunnerCountRegressionSetting convert(String name, ArgumentBinding options) {
            // --runner <fieldGroup@field>,<fieldGroup::field>,... [c=<int>,<int>,<int>] [combine=y/n]
            String correctFormat = "Positional argument of --irunner follows keyword argument: predictor=<field1>,<field2> [weight=<field3>,<field4>] [file=path] [threshold=float] [combine=y/n] [countOnce=y/n]";
            String path = null;
            float threshold = 0.5F;
            String[] predictorFieldNames = null;
            String[] weightFieldNames = null;
            boolean countOnce = true;
            boolean combine = true;

            String fileOption = options.get("interactionUnitFile");
            String thresholdOption = options.get("threshold");
            String predictorFieldOption = options.get("predictor");
            String weightFieldOption = options.get("weight");
            String countOnceOption = options.get("countOnce");
            String combineOption = options.get("combine");

            if(thresholdOption == null){
                throw new ParameterException("Threshold should not be null in IRunner.");
            }else {
                if(Float.parseFloat(thresholdOption) >= 1 || Float.parseFloat(thresholdOption) <= 0){
                    throw new ParameterException("The threshold should be between 0 and 1.");
                }else {
                    threshold = Float.parseFloat(thresholdOption);
                }
            }

            if(fileOption == null){
                throw new ParameterException("File should not be null in IRunner");
            }else {
                path = fileOption;
            }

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
            countOnce = KggBooleanOption.parseParameter(countOnceOption, "countOnce");
            combine = KggBooleanOption.parseParameter(combineOption, "combine");
            if (predictorFieldNames == null) {
                throw new ParameterException(correctFormat);
            } else if (weightFieldNames == null) {
                throw new ParameterException(correctFormat);
            }

            //FIXME: check the predictorFieldNames exist
            try {
                return new IRunnerCountRegressionSetting(path, threshold, predictorFieldNames, weightFieldNames, countOnce, combine);
            } catch (IOException e) {
                throw new RuntimeException(e);
            }
        }
    }
}
