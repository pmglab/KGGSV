package edu.sysu.pmglab.sdfa.input.vcf.quantitycontrol.variant;

import edu.sysu.pmglab.function.filter.Filter;
import edu.sysu.pmglab.sdfa.genome.SV;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

/**
 * @author Wenjie Peng
 * @create 2025-07-14 09:07
 * @description
 */
public interface ISVControl extends Filter<SV> {
    String getKeyWord();

    @Override
    default boolean filter(SV sv) {
        return filter(sv.get(0));
    }

    boolean filter(StandardDecompositionSV sdsv);
}
