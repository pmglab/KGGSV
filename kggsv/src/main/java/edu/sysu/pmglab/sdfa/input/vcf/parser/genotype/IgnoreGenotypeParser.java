package edu.sysu.pmglab.sdfa.input.vcf.parser.genotype;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.container.ConstantGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.container.EmptyGenotypes;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.FormatParser;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.IHardCallFilter;
import edu.sysu.pmglab.sdfa.genome.SV;

/**
 * @author Wenjie Peng
 * @create 2025-07-11 08:31
 * @description
 */
public class IgnoreGenotypeParser implements ISVGenotypeParser {
    final IGenotypes EMPTY;
    boolean disableGTMetrics = true;

    public IgnoreGenotypeParser() {
        this.EMPTY = EmptyGenotypes.INSTANCE;
    }

    public IgnoreGenotypeParser(int size, boolean phased) {
        this.EMPTY = size == 0 && !phased ? EmptyGenotypes.INSTANCE : new ConstantGenotypes(size, phased, (Genotype)null);
    }

    public void parse(SV variant, Bytes sequence) {

    }

    @Override
    public boolean disableGTMetrics() {
        return disableGTMetrics;
    }

    @Override
    public IgnoreGenotypeParser isDisableGTMetrics(boolean disableGTMetrics) {
        this.disableGTMetrics = disableGTMetrics;
        return this;
    }

    @Override
    public IGenotypes parse(IndexableSet<String> indexableSet, Bytes bytes) {
        return this.EMPTY;
    }
}
