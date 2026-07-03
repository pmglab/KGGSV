package edu.sysu.pmglab.sdfa.input.vcf.parser.genotype;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.IGenotypeParser;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.IHardCallFilter;
import edu.sysu.pmglab.sdfa.genome.SV;

/**
 * @author Wenjie Peng
 * @create 2025-07-11 08:31
 * @description
 */
public interface ISVGenotypeParser extends IGenotypeParser {
    boolean disableGTMetrics();
    ISVGenotypeParser isDisableGTMetrics(boolean disableGTMetrics);
}
