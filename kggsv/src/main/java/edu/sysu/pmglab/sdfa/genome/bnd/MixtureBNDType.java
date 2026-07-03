package edu.sysu.pmglab.sdfa.genome.bnd;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.type.basic.ByteCodeBox;
import edu.sysu.pmglab.ecc.type.decoder.DynamicLengthDecoder;
import edu.sysu.pmglab.ecc.type.encoder.DynamicLengthEncoder;

/**
 * @author Wenjie Peng
 * @create 2024-08-29 20:10
 * @description
 */
public class MixtureBNDType extends DetailedBND {
    DList<DetailedBND> types = DList.init();

    @Override
    public Bytes build() {
        ByteStream cache = new ByteStream();
        int size = types.size();
        for (int i = 0; i < size; i++) {
            cache.write(types.get(i).build());
            if (i != size - 1) {
                cache.write(Constant.COMMA);
            }
        }
        return cache.asBytes();
    }

    @Override
    public void encodeTo(ByteStream cache) {
        DynamicLengthEncoder<ByteCodeBox> encoder = new DynamicLengthEncoder<>();
        ByteCodeBox box = new ByteCodeBox();
        for (DetailedBND type : types) {
            type.encodeTo(cache);
            encoder.encode(box.set(cache.asBytes()));
            cache.clear();
        }
        cache.write(encoder.flush());
    }

    @Override
    public MixtureBNDType decode(Bytes src) {
        // TODO: check
        Object[] bytes = new DynamicLengthDecoder<>(new ByteCodeBox()).decode(src);
        for (int i = 0; i < bytes.length; i++) {
            types.add(getInstance((Bytes) bytes[i]).decode((Bytes) bytes[i]));
        }
        return this;
    }

    public MixtureBNDType add(DetailedBND bndType) {
        this.types.add(bndType);
        return this;
    }

    public void clear(){
        types.clear();
    }
}
