package edu.sysu.pmglab.sdfa.sdf.conversion.type;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.sequence.ACGTNSeqHandler;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.ecc.type.basic.ByteCodeBox;
import edu.sysu.pmglab.ecc.type.decoder.DynamicLengthDecoder;
import edu.sysu.pmglab.ecc.type.encoder.DynamicLengthEncoder;
import edu.sysu.pmglab.objectpool.LazyObjectArray;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.bnd.DetailedBND;
import edu.sysu.pmglab.sdfa.genome.bnd.UnknownBNDType;
import edu.sysu.pmglab.sdfa.sdf.conversion.IAttrConversion;

/**
 * @author Wenjie Peng
 * @create 2025-07-15 07:52
 * @description
 */
public interface IALTConversion extends IAttrConversion {
    class DefaultALTConversion implements IALTConversion {
        Bytes value;
        private final ByteStream cache = new ByteStream();
        private final ByteCodeBox box = new ByteCodeBox();
        private static final Bytes RAW_ENCODE = new Bytes(new byte[]{0, 0});
        private static final Bytes TYPE_ENCODE = new Bytes(new byte[]{0, 1});
        private static final Bytes SEQUENCE_ENCODE = new Bytes(new byte[]{1, 0});
        private static final Bytes BND_ENCODE = new Bytes(new byte[]{1, 1});
        private final ACGTNSeqHandler seqHandler = new ACGTNSeqHandler();
        private final LazyObjectArray<ByteCodeBox> list = new LazyObjectArray<>(ByteCodeBox::new);
        DynamicLengthEncoder<ByteCodeBox> encode = new DynamicLengthEncoder<>();

        public DefaultALTConversion() {

        }

        @Override
        public Bytes encode() {
            encode.flush();
            cache.clear();
            if (value == null){
                encode.encode(box.set(RAW_ENCODE));
                encode.encode(box.set(Bytes.EMPTY));
                return encode.flush();
            }
            int length = value.length();
            if (length < 5) {
                encode.encode(box.set(RAW_ENCODE));
                encode.encode(box.set(value));
            } else if (length == 5 && value.startsWith((byte) 60)) {
                encode.encode(box.set(TYPE_ENCODE));
                SVType type = SVType.getByName(value.subBytes(1, 4));
                if (type != null) {
                    int typeIndex = type.getIndex();
                    encode.encode(box.set(new Bytes(ASCIIUtility.toASCII(typeIndex))));
                } else {
                    encode.flush();
                    encode.encode(box.set(RAW_ENCODE));
                    encode.encode(box.set(value));
                }
            } else {
                try {
                    encode.encode(box.set(SEQUENCE_ENCODE));
                    encode.encode(box.set(seqHandler.setSequences(value).encode()));
                } catch (UnsupportedOperationException e) {
                    encode.flush();
                    DetailedBND bndFormat = DetailedBND.parse(value);
                    if (bndFormat.getClass() != UnknownBNDType.class) {
                        encode.encode(box.set(BND_ENCODE));
                        if (cache.length() == 0) {
                            bndFormat.encodeTo(cache);
                            encode.encode(box.set(cache.asBytes(true)));
                            cache.clear();
                        } else {
                            ByteStream tmp = new ByteStream();
                            bndFormat.encodeTo(tmp);
                            encode.encode(box.set(tmp.asBytes(false)));
                        }
                    } else {
                        encode.encode(box.set(RAW_ENCODE));
                        encode.encode(box.set(value));
                    }
                }
            }
            return encode.flush();
        }

        @Override
        public Bytes decode(Bytes iByteCode) {
            if (iByteCode.byteAt(0) == Constant.LESS_THAN_SIGN){
                return iByteCode;
            }
            list.clear();
            // TODO: check
            new DynamicLengthDecoder(null).decodeTo(iByteCode, list);
            Bytes type = ((ByteCodeBox) list.get(0)).get();
            Bytes encodeValue = ((ByteCodeBox) list.get(1)).get();
            if (type.startsWith(RAW_ENCODE)){
                this.value = encodeValue;
            }else if (type.startsWith(TYPE_ENCODE)) {
                SVType typeOfSV = SVType.getByIndex(ASCIIUtility.toInt(encodeValue.bytes()));
                this.value = new Bytes("<" + typeOfSV.getName() + ">");
            } else if (type.startsWith(SEQUENCE_ENCODE)) {
                this.value = seqHandler.decode(encodeValue);
            } else if (type.startsWith(BND_ENCODE)) {
                this.value = DetailedBND.getInstance(encodeValue).decode(encodeValue).build();
            } else {
                this.value = iByteCode;
            }
            return value;
        }

        @Override
        public void encodeTo(ByteStream container) {
            Bytes res = encode();
            container.write(res);
        }

        @Override
        public DefaultALTConversion newInstance() {
            return new DefaultALTConversion();
        }

        @Override
        public DefaultALTConversion setValue(Bytes value) {
            this.value = value;
            return this;
        }
    }
}
