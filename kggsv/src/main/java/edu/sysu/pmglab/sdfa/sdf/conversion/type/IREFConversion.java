package edu.sysu.pmglab.sdfa.sdf.conversion.type;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.sequence.ACGTNSeqHandler;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.sdfa.sdf.conversion.IAttrConversion;

/**
 * @author Wenjie Peng
 * @create 2025-07-14 14:32
 * @description
 */
public interface IREFConversion extends IAttrConversion {

    IREFConversion newInstance();

    class DefaultREFConversion implements IREFConversion {
        Bytes value;
        ByteStream byteStream = new ByteStream();
        private static final byte RAW = (byte) 0;
        private static final byte SEQUENCE = (byte) 1;
        private final ACGTNSeqHandler seqHandler = new ACGTNSeqHandler();

        public void encodeTo(ByteStream container) {
            byteStream.clear();
            if (value.length() <= 12) {
                container.write(RAW);
                container.write(value);
            } else {
                try {
                    container.write(SEQUENCE);
                    seqHandler.encodeTo(container);
                } catch (UnsupportedOperationException e) {
                    container.clear();
                    container.write(RAW);
                    container.write(value);
                }
            }
        }

        public Bytes encode() {
            if (value == null){
                return byteStream.asBytes(false);
            }
            byteStream.clear();
            if (value.length() <= 12) {
                byteStream.write(RAW);
                byteStream.write(value);
            } else {
                try {
                    byteStream.write(SEQUENCE);
                    byteStream.write(seqHandler.setSequences(value).encode());
                } catch (UnsupportedOperationException e) {
                    byteStream.clear();
                    byteStream.write(RAW);
                    byteStream.write(value);
                }
            }
            return byteStream.asBytes(false);
        }

        public Bytes decode(Bytes container) {
            if (container == Bytes.EMPTY || container.byteAt(0) == Constant.PERIOD) {
                return Bytes.EMPTY;
            }
            if (container.byteAt(0) == RAW) {
                value = container.subBytes(1).detach();
            } else {
                value = seqHandler.decode(container.subBytes(1));
            }
            return value;
        }

        public DefaultREFConversion newInstance() {
            return new DefaultREFConversion();
        }

        @Override
        public DefaultREFConversion setValue(Bytes value) {
            this.value = value;
            return this;
        }
    }
}
