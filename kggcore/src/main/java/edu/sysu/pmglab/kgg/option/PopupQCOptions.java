package edu.sysu.pmglab.kgg.option;

import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.commandparser.annotation.OptionBundle;
import edu.sysu.pmglab.commandparser.rule.CountRule;
import edu.sysu.pmglab.commandparser.rule.IRule;
import edu.sysu.pmglab.container.interval.FloatInterval;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;

/**
 * VCF/基因型质控、位点过滤与 QC 报表相关命令行选项。
 */
public class PopupQCOptions {

    public static DList<IRule> LOCAL_AF_MAF_RULES = DList.init();

    static {
        LOCAL_AF_MAF_RULES.add(CountRule.exclusive("--local-af", "--local-maf"));
        LOCAL_AF_MAF_RULES.add(CountRule.exclusive("--local-af-case", "--local-maf-case"));
        LOCAL_AF_MAF_RULES.add(CountRule.exclusive("--local-af-control", "--local-maf-control"));
    }



    @Option(names = {"--local-af"}, description = "Exclude variants in all subjects with alternative allele frequency (AF) outside the range [min, max].",
            documents = @DocItem(key = "Format", value = "--local-af <min>~<max>"), group = "Allele Frequency Filtration Options")
    public FloatInterval localAf = null;

    @Option(names = {"--local-ac"}, description = "Exclude variants in all subjects with alternative allele count (AC) less than the specified value.",
            documents = @DocItem(key = "Format", value = "--local-ac <min>"), group = "Allele Frequency Filtration Options")
    public Integer localAltCount = 1;

    @Option(names = {"--local-af-case"}, description = "Exclude variants in cases with alternative allele frequency (AF) outside the range [min, max].",
            documents = @DocItem(key = "Format", value = "--local-af-case <min>~<max>"), group = "Allele Frequency Filtration Options")
    public FloatInterval localAfCase = null;

    @Option(names = {"--local-af-control"}, description = "Exclude variants in controls with alternative allele frequency (AF) outside the range [min, max].",
            documents = @DocItem(key = "Format", value = "--local-af-control <min>~<max>"), group = "Allele Frequency Filtration Options")
    public FloatInterval localAfControl = null;

    @Option(names = {"--min-case-control-af-ratio"}, description = "Exclude variants at which the alternative allele frequency (AF) in cases is less than that of in controls multiplied by a specified ratio.",
            documents = @DocItem(key = "Format", value = "--min-case-control-af-ratio <float>"), group = "Allele Frequency Filtration Options")
    public float minCaseControlAfRatio = Float.NaN;

    @Option(names = {"--local-maf"}, description = "Exclude variants in all subjects with minor allele frequency (MAF) outside the range [min, max].",
            documents = @DocItem(key = "Format", value = "--local-maf <min>~<max>"), group = "Allele Frequency Filtration Options")
    public FloatInterval localMaf = null;

    @Option(names = {"--local-maf-case"}, description = "Exclude variants in cases with minor allele frequency (MAF) outside the range [min, max].",
            documents = @DocItem(key = "Format", value = "--local-maf-case <min>~<max>"), group = "Allele Frequency Filtration Options")
    public FloatInterval localMafCase = null;

    @Option(names = {"--local-maf-control"}, description = "Exclude variants in controls with minor allele frequency (MAF) outside the range [min, max].",
            documents = @DocItem(key = "Format", value = "--local-maf-control <min>~<max>"), group = "Allele Frequency Filtration Options")
    public FloatInterval localMafControl = null;

    @Option(names = {"--min-case-control-maf-ratio"}, description = "Exclude variants at which the minor allele frequency (MAF) in cases is less than that of in controls multiplied by a specified ratio.",
            documents = @DocItem(key = "Format", value = "--min-case-control-maf-ratio <float>"), group = "Allele Frequency Filtration Options")
    public Float minCaseControlMafRatio = null;

    @Option(names = {"--min-obs-rate"}, description = "Exclude variants in all subjects with the observed rate of non-missing genotypes < minObsRate (e.g. 0.8).",
            documents = @DocItem(key = "Format", value = "--min-obs-rate <float>"), group = "Missing Genotypes Filtration Options")
    public float minObsRate = Float.NaN;

    @Option(names = {"--min-obs-rate-case"}, description = "Exclude variants in cases with the observed rate of non-missing genotypes < minObsRate (e.g. 0.8).",
            documents = @DocItem(key = "Format", value = "--min-obs-rate-case <float>"), group = "Missing Genotypes Filtration Options")
    public float minObsRateCase = Float.NaN;

    @Option(names = {"--min-obs-rate-control"}, description = "Exclude variants in controls with the observed rate of non-missing genotypes < minObsRate (e.g. 0.8).",
            documents = @DocItem(key = "Format", value = "--min-obs-rate-control <float>"), group = "Missing Genotypes Filtration Options")
    public float minObsRateControl = Float.NaN;

    @Option(names = {"--hwe"}, description = "Exclude variants in all subjects with the Hardy-Weinberg test p value <= pThreshold (e.g. 1E-5).",
            documents = @DocItem(key = "Format", value = "--hwe <double>"), group = "Hardy-Weinberg Equilibrium Filtration Options")
    public double hwe = Double.NaN;

    @Option(names = {"--hwe-case"}, description = "Exclude variants in cases with the Hardy-Weinberg test p value <= pThreshold (e.g. 1E-5).",
            documents = @DocItem(key = "Format", value = "--hwe-case <double>"), group = "Hardy-Weinberg Equilibrium Filtration Options")
    public double hweCase = Double.NaN;

    @Option(names = {"--hwe-control"}, description = "Exclude variants in controls with the Hardy-Weinberg test p value <= pThreshold (e.g. 1E-5).",
            documents = @DocItem(key = "Format", value = "--hwe-control <double>"), group = "Hardy-Weinberg Equilibrium Filtration Options")
    public double hweControl = Double.NaN;
}
