package edu.sysu.pmglab.kgg.option;

import edu.sysu.pmglab.commandparser.OptionValues;
import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.DynamicOption;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.commandparser.formatter.ParseFormatter;
import edu.sysu.pmglab.kgg.converter.CommaArrayConverter;
import edu.sysu.pmglab.kgg.setting.AssociationOptionSetting;


public class LDPruneOptions {



    final String pruningOptionsGroupName = "Pruning Options";
    final String variantAssocGroupName = "Variant-based association analysis Options";

    @DynamicOption(names = {"--assoc"}, args = {"method",  "interaction=", "standardBeta=", "minCell="},
            converter = AssociationOptionSetting.Converter.class, description = "Define the association analysis method and the covariates to be used.",
            documents = @DocItem(key = "Format", value = "--assoc method=<allelic,model-gen,model-trend,model-dom,model-rec,model-all,anova,linear,logistic-add,logistic-rec,logistic-dom>  [interaction=1,...] [standardBeta=T/F|true/false] [minCell=5]"))
    public AssociationOptionSetting associationOptionSet = new AssociationOptionSetting(new String[]{"allelic", "model-all"});

    @Option(names = {"--r2-cut"}, description = "Set LD threshold for LD-pruning.",
            documents = @DocItem(key = "Format", value = "--r2-cut <float>"), group = pruningOptionsGroupName)
    public float pruneR2 = Float.NaN;

    @Option(names = {"--window-kb"}, description = "Set physical distance threshold for LD pruning.",
            documents = @DocItem(key = "Format", value = "--window-kb <int>"), group = pruningOptionsGroupName)
    public int pruneWindow = 10000;

    @Option(names = {"--p-cut"}, description = "Set p-value significance threshold for SNPs in pruning.",
            documents = @DocItem(key = "Format", value = "--p-cut <double>"), group = pruningOptionsGroupName)
    public double pruneP = Double.NaN;


    @Option(names = {"--clump"}, description = "Set fields to keep variants of interest when doing LD pruning.",
            converter = CommaArrayConverter.class,
            documents = @DocItem(key = "Format", value = "--clump <field1,field2>"), group = pruningOptionsGroupName)
    public String[] pruneScoreField = null;


    @Option(names = {"--clump-r2"}, description = "Set LD threshold for clumping.",
            documents = @DocItem(key = "Format", value = "--clump-r2 <float>"), group = pruningOptionsGroupName)
    public float clumpR2 = 1;

    @Option(names = {"--clump-p"}, description = "Set p-value significance threshold for index SNPs (e.g. 1E-2).",
            documents = @DocItem(key = "Format", value = "--clump-p <double>"), group = pruningOptionsGroupName)
    public double clumpP2 = 0.01;



    public static void main(String[] args) {
        ParseFormatter formatter = new ParseFormatter();
        OptionValues values=null;
        if (!values.passed("--model")) {
            formatter.addOption("--gty-dp", "20");
        }
        if (!values.passed("--model")) {
            formatter.add("");
        }
        System.out.println(formatter);
    }
}
