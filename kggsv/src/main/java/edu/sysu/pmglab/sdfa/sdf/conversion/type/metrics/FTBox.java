package edu.sysu.pmglab.sdfa.sdf.conversion.type.metrics;

import edu.sysu.pmglab.bytecode.Bytes;

/**
 * @author Wenjie Peng
 * @create 2024-12-18 00:32
 * @description
 */
public class FTBox extends SingleStringValue.SingleStringValueBoxInstance {
    private static final String EXIST = ".";
    private static final Bytes PASS = new Bytes("PASS");

    @Override
    public String getBriefName() {
        return "FT";
    }

    @Override
    public String getDescription() {
        return "Filter. PASS or FAILN where N is a number";
    }

    @Override
    public SingleStringValue newInstance() {
        return new FTBox();
    }

}
