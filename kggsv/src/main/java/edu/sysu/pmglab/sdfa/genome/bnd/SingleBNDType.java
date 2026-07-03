package edu.sysu.pmglab.sdfa.genome.bnd;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.ecc.type.basic.ByteCodeBox;
import edu.sysu.pmglab.ecc.type.decoder.DynamicLengthDecoder;
import edu.sysu.pmglab.ecc.type.encoder.DynamicLengthEncoder;
import edu.sysu.pmglab.objectpool.LazyObjectArray;

/**
 * @author Wenjie Peng
 * @create 2024-08-29 06:21
 * @description
 */
public class SingleBNDType extends DetailedBND {
    Bytes value;
    private static final BNDFormat type = BNDFormat.SINGLE_BREAKENDS;

    public SingleBNDType(){

    }

    public SingleBNDType(Bytes value) {
        this.value = value;
    }

    public BNDFormat getType() {
        return type;
    }
    public byte getTypeIndex(){
        return type.getIndex();
    }
    @Override
    public Bytes build() {
        return value;
    }

    @Override
    public void encodeTo(ByteStream cache) {
        ByteCodeBox box = new ByteCodeBox();
        DynamicLengthEncoder<ByteCodeBox> encoder = new DynamicLengthEncoder<>();
        // type index
        encoder.encode(box.set(Constant.ASCII.get(getTypeIndex() & 255)));
        // value
        encoder.encode(box.set(value));
        cache.write(encoder.flush());
    }

    @Override
    public SingleBNDType decode(Bytes src) {
        LazyObjectArray<ByteCodeBox> boxes = new LazyObjectArray<>(ByteCodeBox::new);
        new DynamicLengthDecoder(FieldType.bytecode.newBox()).decodeTo(src, boxes);
        this.value = (boxes.get(1)).get();
        return this;
    }

}
