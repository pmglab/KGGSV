package edu.sysu.pmglab.sdfa.sdf.conversion.type;

import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.sdfa.sdf.conversion.IAttrConversion;

/**
 * @author Wenjie Peng
 * @create 2025-07-14 14:32
 * @description
 */
public interface IFILTERConversion extends IAttrConversion {

    IFILTERConversion newInstance();

    class DefaultFilterConversion implements IFILTERConversion {
        Bytes value;

        @Override
        public void encodeTo(ByteStream cache) {
            cache.write(value);
        }

        @Override
        public Bytes encode() {
            return this.value != null && value.length() != 0 ? value : Bytes.EMPTY;
        }

        @Override
        public Bytes decode(Bytes value) {
            return value.detach();

        }

        @Override
        public DefaultFilterConversion newInstance() {
            return new DefaultFilterConversion();
        }

        @Override
        public DefaultFilterConversion setValue(Bytes value) {
            this.value = value;
            return this;
        }
    }
}
