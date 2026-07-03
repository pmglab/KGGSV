package edu.sysu.pmglab.sdfa.sdf.conversion.type.metrics;

/**
 * @author Wenjie Peng
 * @create 2024-12-18 00:14
 * @description this class means "PHRED-scaled genotype likelihoods" in UKBB
 */
public class PLBox extends ThreeIntValueBox {
    @Override
    public String getBriefName() {
        return "PL";
    }

    @Override
    public String getDescription() {
        return "PHRED-scaled genotype likelihoods";
    }

    @Override
    public PLBox newInstance() {
        return new PLBox();
    }
}
