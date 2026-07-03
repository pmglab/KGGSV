package edu.sysu.pmglab.kgg.option;


import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.DynamicOption;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.setting.*;



public class SimulationOptions {

    final String groupName = "Simulation Options";

    @DynamicOption(names = {"--phenotype-variants"}, repeated = true,
            args = {"qtlPattern=", "heritability=", "prevalence=", "confounding="},
            converter = PhenotypeVariantSetting.Converter.class,
            description = "Configure phenotype-variant associations for simulation, including QTL patterns, heritability, prevalence and confounding effects.",
            documents = @DocItem(key = "Format", value = "--phenotype-variants qtlPattern=<pattern> heritability=<float> [prevalence=<float>] [confounding=<float>]"), group = groupName)
    public PhenotypeVariantSetting[] phenotypeVariantSetting;

    @DynamicOption(names = {"--sampling"}, repeated = true,
            args = {"sampleSize=", "caseProportion="},
            converter = SamplingSetting.Converter.class,
            description = "Specify sample sizes and case proportions for simulated cohorts.",
            documents = @DocItem(key = "Format", value = "--sampling sampleSize=<int> [caseProportion=<float>]"), group = groupName)
    public SamplingSetting[] samplingSetting;

    @DynamicOption(names = {"--sampling-group"}, args = {"groupNum=", "overlapping=0"},
            converter = SamplingGroupSetting.Converter.class,
            description = "Configure sample grouping and overlapping proportions for simulation.",
            documents = @DocItem(key = "Format", value = "--sampling-group groupNum=<int> [overlapping=<float>]"), group = groupName)
    public SamplingGroupSetting samplingGroupSetting;

    @DynamicOption(names = {"--phenotype-causal"},
            args = {"causalEffect=", "causalHeritability=", "correlatedPleiotropyIVProportion=", "uncorrelatedPleiotropyIVProportion=",
                    "correlatedPleiotropyHeritability=", "uncorrelatedPleiotropyHeritability="},
            converter = PhenotypeCausalSetting.Converter.class,
            description = "Configure causal relationships and pleiotropic effects between phenotypes in simulation.",
            documents = @DocItem(key = "Format", value = "--phenotype-causal causalEffect=<float> [causalHeritability=<float>] [correlatedPleiotropyIVProportion=<float>] [uncorrelatedPleiotropyIVProportion=<float>] [correlatedPleiotropyHeritability=<float>] [uncorrelatedPleiotropyHeritability=<float>]"), group = groupName)
    public PhenotypeCausalSetting phenotypeCausalSetting;

    @Option(names = {"--xqtl-gene-file"}, description = "Set file path of genes with xQTLs (expression quantitative trait loci).",
            documents = @DocItem(key = "Format", value = "--xqtl-gene-file <path>"), group = groupName)
    public LiveFile xqtlGeneFile;

    @DynamicOption(names = {"--xqtl-gene"},
            args = {"maxQTLProportion=", "effectScale=", "heritability="},
            converter = XqtlGeneSetting.Converter.class,
            description = "Configure xQTL parameters for gene expression simulation.",
            documents = @DocItem(key = "Format", value = "--xqtl-gene [maxQTLProportion=<float>] [effectScale=<float>] [heritability=<float>]"), group = groupName)
    public XqtlGeneSetting xqtlGeneSetting = new XqtlGeneSetting();

    @DynamicOption(names = {"--phenotype-gene"},
            args = {"maxDriverNum=", "heritability=", "prevalence="},
            converter = PhenotypeGeneSetting.Converter.class,
            description = "Configure driver gene parameters for phenotype simulation.",
            documents = @DocItem(key = "Format", value = "--phenotype-gene [maxDriverNum=<int>] [heritability=<float>] [prevalence=<float>]"), group = groupName)
    public PhenotypeGeneSetting phenotypeGeneSetting;

    @DynamicOption(names = {"--timing-gene-model"},
            args = {"peakTime=", "scaleWidth=", "amplitude="},
            converter = TimingGeneModelSetting.Converter.class,
            description = "Configure time-specific gene expression model parameters.",
            documents = @DocItem(key = "Format", value = "--timing-gene-model [peakTime=<float>] [scaleWidth=<float>] [amplitude=<float>]"), group = groupName)
    public TimingGeneModelSetting timingGeneModelSetting;

    @DynamicOption(names = {"--timing-gene"},
            args = {"startAge=", "endAge=", "ageInterval=", "sampleSizePerAge=", "maxTimingGenes=", "sampleNum="},
            converter = TimingGeneSetting.Converter.class,
            description = "Configure time-specific gene expression sampling parameters.",
            documents = @DocItem(key = "Format", value = "--timing-gene [startAge=<int>] [endAge=<int>] [ageInterval=<float>] [sampleSizePerAge=<int>] [maxTimingGenes=<int>] [sampleNum=<int>]"), group = groupName)
    public TimingGeneSetting timingGeneSetting;

    @DynamicOption(names = {"--spatial-gene"},
            args = {"chipSize=", "hotLocations=", "maxHotExpressionGeneNum=", "dropoutRate=", "baselineExpression=1", "chipNum="},
            converter = SpatialGeneSetting.Converter.class,
            description = "Configure spatial gene expression parameters for spatial transcriptomics simulation.",
            documents = @DocItem(key = "Format", value = "--spatial-gene [chipSize=<int>] [hotLocations=<point1:point2>] [maxHotExpressionGeneNum=<int>] [dropoutRate=<float>] [baselineExpression=<float>] [chipNum=<int>]"), group = groupName)
    public SpatialGeneSetting spatialGeneSetting;


}
