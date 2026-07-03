package edu.sysu.pmglab.sdfa.sdf.conversion.type.metrics;

/**
 * @author Wenjie Peng
 * @create 2024-12-18 00:14
 * @description
 */
public class GQBox extends SingleIntValueBox{
    @Override
    public String getBriefName() {
        return "GQ";
    }

    @Override
    public String getDescription() {
        return "Genotype Quality";
    }

    @Override
    public GQBox newInstance() {
        return new GQBox();
    }
}
