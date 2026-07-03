package edu.sysu.pmglab.kggsv.setting;

import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.commandparser.annotation.OptionBundle;
import edu.sysu.pmglab.io.genomic.GenomicInput;
import edu.sysu.pmglab.kgg.option.GenomicQCOptions;
import edu.sysu.pmglab.kgg.option.PopupQCOptions;
import edu.sysu.pmglab.kgg.option.RuntimeOptions;
import edu.sysu.pmglab.kgg.setting.GlobalAnnotationGenomeVersion;
import edu.sysu.pmglab.kggsv.setting.command.*;

public class GeneralIOOptions {

    final String mergeMethodGroupName = "Individual Merge Method Options";

    @OptionBundle
    public RuntimeOptions runtimeGroup = new RuntimeOptions();
    @OptionBundle
    public GenomicQCOptions genomicQCOptions= new GenomicQCOptions();
    @OptionBundle
    public PopupQCOptions popupQCOptions= new PopupQCOptions();

    @OptionBundle
    SVFileSetInputGroup SVFileSetInputGroup = new SVFileSetInputGroup();

    @OptionBundle
    AnnotationGroup annotationGroup = new AnnotationGroup();

    @OptionBundle
    AlternativeToolGroup alternativeToolGroup = new AlternativeToolGroup();

    @OptionBundle
    PhenotypeInputGroup phenotypeInputGroup = new PhenotypeInputGroup();

    @OptionBundle
    IndividualMergeGroup individualMergeGroup = new IndividualMergeGroup();

    @OptionBundle
    GeneMergeGroup geneMergeGroup = new GeneMergeGroup();

    @OptionBundle
    ResultOutputGroup resultOutputGroup = new ResultOutputGroup();



    @OptionBundle
    VCFQCOptions vcfqcOptions = new VCFQCOptions();

    @Option(names = {"--hide-variant-load-info", "-hvli"}, arity = -1, group = "SV QC",
            description = "Specify whether to show the SV number of each input file.",
            documents = @DocItem(key = "Format", value = "--hide-variant-load-info")
    )
    public boolean showFileLoadInfo = true;
    public GeneralIOOptions() {
        GlobalAnnotationGenomeVersion.setRefGenomeVersion(SVFileSetInputGroup.globalAnnotationGenomeVersion);
    }

    public boolean inputOnePack() {
        return SVFileSetInputGroup.inputOnePack();
    }

    public SVFileOption getInputSVFiles() {
        return SVFileSetInputGroup.getInputFromSVFiles();
    }
    public GenomicInput<?>[] getInputGtyFiles() {
        return SVFileSetInputGroup.inputGTYFiles;
    }
    public SVFileSetInputGroup getSVInputTypeGroup() {
        return SVFileSetInputGroup;
    }

    public String getMergeMethodGroupName() {
        return mergeMethodGroupName;
    }



    public SVFileSetInputGroup getSVInputFileGroup() {
        return SVFileSetInputGroup;
    }

    public AnnotationGroup getAnnotationGroup() {
        return annotationGroup;
    }

    public AlternativeToolGroup getAlternativeToolGroup() {
        return alternativeToolGroup;
    }

    public PhenotypeInputGroup getPhenotypeInputGroup() {
        return phenotypeInputGroup;
    }



    public IndividualMergeGroup getIndividualMergeGroup() {
        return individualMergeGroup;
    }

    public GeneMergeGroup getGeneMergeGroup() {
        return geneMergeGroup;
    }

    public ResultOutputGroup getOutputResultGroup() {
        return resultOutputGroup;
    }



    public VCFQCOptions getVcfqcOptions() {
        return vcfqcOptions;
    }

    public boolean geneLevelMerge() {
        return getGeneMergeGroup().geneLevelMerge;
    }

    public Object getRuntimeGroup() {
        return runtimeGroup;
    }
}
