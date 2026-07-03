package edu.sysu.pmglab.sdfa.input.vcf.quantitycontrol.genotype;


import edu.sysu.pmglab.function.filter.Filter;
import edu.sysu.pmglab.sdfa.genome.SV;

/**
 * @author Wenjie Peng
 * @create 2025-07-15 09:32
 * @description
 */
public interface IVariantController extends Filter<SV> {
    String getKeyWord();
}
