package edu.sysu.pmglab.kgg.option;


import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.DynamicOption;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.commandparser.converter.RServeAddressConverter;
import edu.sysu.pmglab.kgg.setting.*;


import java.net.InetSocketAddress;

public class MutationCountAnalysisOptions {

    final String freqPrioritizationGroupName = "Frequency-based prioritization of variants and genes";
    final String envSettingGroupName = "Environment Setting Options";

    @DynamicOption(names = {"--gene-set-assoc"}, args = {"file=", "weight=", "combineWeight=T", "threshold=", "hasHead=T", "sep=TAB",
            "idIndex=0", "urlIndex=1", "geneStartIndex=2"}, converter = GeneSetAssocSetting.Converter.class,
            description = "Set regression for mutation count analysis in predefined gene sets using negative-binomial regression.",
            documents = @DocItem(key = "Format", value = "--gene-set-assoc file=<path> [weight=field1,field2] [combineWeight=T/F|true/false] [threshold=float] [hasHead=T/F|true/false] [sep=TAB/COMMA/SEMICOLON/BLANK] [idIndex=int] [urlIndex=int] [geneStartIndex=int]"))
    public GeneSetAssocSetting geneSetAssocSetting;

    @DynamicOption(names = {"--runner"}, args = {"predictor=", "weight=", "adjustMethod=cut", "combineWeight=T", "countOnce=T", "controlPredictor=T", "freqRatio=3", "genePredictorFile="}, converter = CountRegressionRunnerSetting.Converter.class,
            description = "Set negative-binomial regression for mutation count analysis in predefined regions with configurable predictors, weights, and adjustment methods.",
            documents = @DocItem(key = "Format", value = "--runner predictor=field1,field2 [weight=field3,field4] [adjustMethod=full/cut] [combineWeight=T/F|true/false] [countOnce=T/F|true/false] [controlPredictor=T/F|true/false] [freqRatio=float] [genePredictorFile=<path>]"))
    public CountRegressionRunnerSetting countRegressionRunnerSetting;

    @DynamicOption(names = {"--interaction"}, args = {"file=", "threshold=", "hasHead=T", "sep=TAB"}, converter = InteractionSetting.Converter.class,
            description = "Configure gene interaction analysis to integrate gene regions based on interaction scores.",
            documents = @DocItem(key = "Format", value = "--interaction file=<path> [threshold=float] [hasHead=T/F|true/false] [sep=TAB/COMMA/SEMICOLON/BLANK]"))
    public InteractionSetting interactionSetting;

    @Option(names = {"--min-count"}, description = "Set the minimal mutation count in a region for regression analysis.",
            documents = @DocItem(key = "Format", value = "--min-count <int>"), group = freqPrioritizationGroupName)
    public int minCount = 2;

    @DynamicOption(names = {"--afgre"}, args = {"field", "scale=10,100,1000", "combine=T"}, converter = AFGRESetting.Converter.class,
            description = "Recalibrate variant deleterious prediction scores using AFGRE (Allele Frequency-Guided Recalibration of Effect sizes).",
            documents = @DocItem(key = "Format", value = "--afgre <fieldGroup1@field1>,<fieldGroup2@field2>... [scale=int,int,int] [combine=T/F|true/false]"))
    public AFGRESetting afgre;

    @DynamicOption(names = {"--pubmed-mining"}, args = {"keywords", "field=Title/Abstract"}, converter = PubMedFieldsSetting.Converter.class,
            description = "Link prioritized genes with phenotypes by mining PubMed database for relevant publications.",
            documents = @DocItem(key = "Format", value = "--pubmed-mining <keyword1,keyword2> [field=Title/Abstract/Text+Word]"))
    public PubMedFieldsSetting pubmedMining;

    @DynamicOption(names = {"--mcvs"}, args = {"predictor=", "weight=", "adjustMethod=cut", "combine=T", "countOnce=T",
            "lengthThreshold=10000", "scanRegionLength=1500,2000,2500,3000", "scanRegionSize=10,20,30,40,50", "pValueInRegion=0.25", "sizeThreshold=50",
            "overlappedProportion=0.6", "scanBySize=T"}, converter = CountRegressionMCVSSetting.Converter.class,
            description = "Perform mutation count regression in variable-size sliding windows to identify genomic regions with significant mutation burden.",
            documents = @DocItem(key = "Format", value = "--mcvs predictor=field1,field2 [weight=field3,field4] [adjustMethod=full/cut] [combine=T/F|true/false] [countOnce=T/F|true/false] [lengthThreshold=int] [scanRegionLength=int,int,int] [scanRegionSize=int,int,int] [pValueInRegion=float] [sizeThreshold=int] [overlappedProportion=float] [scanBySize=T/F|true/false]"))
    public CountRegressionMCVSSetting countRegressionVSRSetting;

    @Option(names = "--r-server", description = "Set the address and port number of the R server for statistical computing.",
            converter = RServeAddressConverter.class,
            documents = @DocItem(key = "Format", value = "--r-server <host:port>"), group = envSettingGroupName)
    public InetSocketAddress rServer = new InetSocketAddress("localhost", 6300);


}
