package edu.sysu.pmglab.sdfa.input.vcf.quantitycontrol.genotype;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.IHardCallJointFilter;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.scanner.individual.Individual;
import edu.sysu.pmglab.utils.Assert;

public class DPJointFilter implements IHardCallJointFilter {
    public static final int DEFAULT = 8;
    public static final int MIN = 0;
    public static final int MAX = 2147483645;
    final int minDP;

    public DPJointFilter() {
        this(8);
    }

    public DPJointFilter(int method) {
        Assert.valueRange(method, 0, 2147483645);
        this.minDP = method;
    }

    public String toString() {
        return "DR + DV >= " + this.minDP;
    }

    @Override
    public boolean filter(Individual individual, Genotype genotype) {
        if (!individual.isEmpty()) {
            int DR = individual.get("DR").asBytes().parseTextToInt();
            int DV = individual.get("DV").asBytes().parseTextToInt();
            return DR + DV >= this.minDP;
        } else {
            return true;
        }
    }

    @Override
    public boolean isApplicable(IndexableSet<String> metrics) {
        return !metrics.contains("DP") && (metrics.contains("DR") && metrics.contains("DV"));
    }
}
