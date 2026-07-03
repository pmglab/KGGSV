package edu.sysu.pmglab.kgg.option;

import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.DynamicOption;
import edu.sysu.pmglab.kgg.setting.LeadSetting;
import edu.sysu.pmglab.kgg.setting.PhenoFilesSetting;


public class PhenoPredictionOptions {


    final String groupName = "Predict Options";

    @DynamicOption(names = {"--assign-sample"}, args = {"trainingSample=", "testingSample=", "predictingSample=", "predictingGtyFile=", "pheno=", "covar=", "composite=F", "missing=-9"}, converter = PhenoFilesSetting.Converter.class,
            description = "Specify the training, testing, and predicting sample files for disease risk prediction.",
            documents = @DocItem(key = "Format", value = "--assign-sample trainingSample=<path> testingSample=<path> predictingSample=<path> [predictingGtyFile=<path>] [pheno=columnName] [covar=columnName1,columnName2,...] [composite=T/F|true/false] [missing=label]"), group = groupName)
    public PhenoFilesSetting phenoPredictionOptions;

    @DynamicOption(names = {"--elag"}, args = {"maxEpoch=", "crossFold=", "baggingNumber=", "variantSampleSize=", "functionScore=", "impute=F", "downSample=F", "ignoreGty=F", "permutNumber=", "seed="}, converter = LeadSetting.Converter.class,
            description = "Configure ELAG (Ensemble Learning for Association and Genetics) parameters for disease risk prediction modeling.",
            documents = @DocItem(key = "Format", value = "--elag [maxEpoch=int] [crossFold=int] [baggingNumber=int] [variantSampleSize=int] [functionScore=string] [impute=T/F|true/false] [downSample=T/F|true/false] [ignoreGty=T/F|true/false] [permutNumber=int] [seed=int]"), group = groupName)
    public LeadSetting leadSetting;

}