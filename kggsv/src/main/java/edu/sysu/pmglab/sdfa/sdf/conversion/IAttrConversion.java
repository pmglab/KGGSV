package edu.sysu.pmglab.sdfa.sdf.conversion;

import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;

/**
 * @author Wenjie Peng
 * @create 2025-07-15 07:14
 * @description
 */
public interface IAttrConversion {
    void encodeTo(ByteStream cache);

    Bytes encode();

    Bytes decode(Bytes value);

    IAttrConversion newInstance();

    IAttrConversion setValue(Bytes value);
}
