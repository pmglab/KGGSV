package edu.sysu.pmglab.kgg.option;

import edu.sysu.pmglab.bytecode.StringSplitter;
import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.commandparser.converter.IConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.commandparser.rule.CountRule;
import edu.sysu.pmglab.commandparser.rule.IRule;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.kgg.converter.CommaArrayConverter;

import java.util.HashMap;
import java.util.Map;

/**
 * VCF/基因型质控、位点过滤与 QC 报表相关命令行选项。
 */
public class GenomicQCOptions {

    public static DList<IRule> LOCAL_AF_MAF_RULES = DList.init();

    static {
        LOCAL_AF_MAF_RULES.add(CountRule.exclusive("--only-snv", "--only-indel"));
        LOCAL_AF_MAF_RULES.add(CountRule.exclusive("--exclude-regions", "--include-regions"));
    }

    @Option(names = "--allele-num", description = "Exclude variants with the alternative allele number per variant outside the range [min, max].",
            documents = @DocItem(key = "Format", value = "--allele-num <min>~<max>"), group = "Variant Filtering Options")
    public IntInterval rangeOfAlleleNum = null;

    @Option(names = "--sv-type", description = "Retain only variants whose structural variant type is among the listed types (e.g. DEL, INS, INV, DUP). Use comma to separate multiple types.",
            converter = CommaArrayConverter.class,
            documents = @DocItem(key = "Format", value = "--sv-type DEL,INS,INV,DUP"), group = "Mutation Type Filtration Options")
    public String[] svTypes = null;

    @Option(names = {"--only-snv"}, arity = 0, description = "Only single nucleotide variants are retained.",
            documents = @DocItem(key = "Format", value = "--only-snv"), group = "Mutation Type Filtration Options")
    public boolean onlySnp = false;

    @Option(names = {"--only-indel"}, arity = 0, description = "Only small insertion or deletion (InDel, <=50 bp) variants are retained.",
            documents = @DocItem(key = "Format", value = "--only-indel"), group = "Mutation Type Filtration Options")
    public boolean onlyIndel = false;

    @Option(names = {"--exclude-complementary-allele", "-eca"}, arity = 0, description = "Exclude variants with reverse-complementary alleles.",
            documents = @DocItem(key = "Format", value = "--exclude-complementary-allele"), group = "Variant Filtering Options")
    public boolean excludeComplementaryAllele = false;

    @Option(names = "--exclude-regions", converter = GenomicRegionConverter.class,
            description = "Specify the excluded region to filter variants.",
            group = "Quality Control Options",
            documents = @DocItem(key = "Format", value = "--exclude-regions chrX,chrY,chr6:2345~232234"))
    public Map<Chromosome, IntIntervalTree<Void>> excludedRegions = new HashMap<>();
    @Option(names = "--include-regions", converter = GenomicRegionConverter.class,
            description = "Specify the excluded region to filter variants.",
            group = "Quality Control Options",
            documents = @DocItem(key = "Format", value = "--include-regions chrX,chrY,chr6:2345~232234"))
    public Map<Chromosome, IntIntervalTree<Void>> includedRegions = new HashMap<>();
    private static class GenomicRegionConverter implements IConverter<HashMap<Chromosome, IntInterval>> {

        @Override
        public HashMap<Chromosome, IntInterval> convert(String name, String... values) {
            try {
                if (values.length == 0) {
                    return null;
                } else if (values.length == 1) {
                    String value = values[0];
                    StringSplitter commonSplitter = new StringSplitter(',');
                    commonSplitter.init(value.trim());
                    HashMap<Chromosome, IntInterval> map = new HashMap<>();
                    while (commonSplitter.hasNext()) {
                        String excludedRegion = commonSplitter.next();
                        String[] split = excludedRegion.split(":");
                        if (split.length == 1) {
                            map.put(Chromosome.get(split[0].trim()), null);
                        } else {
                            String[] interval = split[1].trim().split("[-|~]");
                            map.put(
                                    Chromosome.get(split[0].trim()),
                                    new IntInterval(Integer.parseInt(interval[0].trim()), Integer.parseInt(interval[1].trim()))
                            );
                        }
                    }
                    return map;
                }
                return new HashMap<>();
            } catch (Exception e) {
                throw new ParameterException("Invalid parameter \"" + name + "\": couldn't convert \"" + DList.wrap(values).joinToString(" ") + "\" to multiple excluded regions");
            }
        }
    }
}
