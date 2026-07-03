package edu.sysu.pmglab.kggsv.setting;


import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.DynamicOption;
import edu.sysu.pmglab.commandparser.annotation.Option;

public class AssociationOptions {

    @DynamicOption(names = {"--assoc"}, args = {"method", "interaction=", "standardBeta=F", "bootstrapNum=1000000", "bootstrapPCut=0.001"},
            converter = AssociationOptionSetting.Converter.class,
            group = "Association Analysis Options",
            description = "Define the association analysis method and the covariates to be used.",
            documents = {@DocItem(key = "Format", value = "--assoc method=<linear,logistic> [interaction=1,...] [standardBeta=T/F|true/false] [missingValue=-9]"),
                    // @DocItem(key = "Default", value = "sex=n standardBeta=n bootstrapNum=1000000 bootstrapPCut=0.001")
            }
    )
    public AssociationOptionSetting associationOptionSetting;


    @Option(names = "--p-cut", group = "Association Analysis Options",
            description = {"Exclude SV with p value over the cut-off.", "'1' means to disable this filter."},
            documents = @DocItem(key = "Format", value = "--p-cut <float>"))
    public double pCut = 1;
}
