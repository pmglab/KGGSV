package edu.sysu.pmglab.sdfa.genome.bnd;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.ecc.type.basic.ByteCodeBox;
import edu.sysu.pmglab.ecc.type.decoder.DynamicLengthDecoder;
import edu.sysu.pmglab.ecc.type.encoder.DynamicLengthEncoder;
import edu.sysu.pmglab.objectpool.LazyObjectArray;

/**
 * @author Wenjie Peng
 * @create 2024-08-29 06:21
 * @description one of four joint bnd types: t[p[, t]p], ]p]t, [p[t
 */
public class JointBNDType extends DetailedBND {
    Bytes t;
    int position;
    String contig;
    BNDFormat jointType;

    @Override
    public Bytes build() {
        ByteStream cache = new ByteStream();
        switch (jointType) {
            case RIGHT_JOIN_AFTER:
                cache.write(t);
                // [
                cache.write(91);
                cache.write(ASCIIUtility.toASCII(contig, Constant.CHAR_SET));
                // :
                cache.write(58);
                cache.write(ASCIIUtility.toASCII(position));
                // [
                cache.write(ASCIIUtility.toASCII(91));
                return cache.asBytes(false);
            case LEFT_JOIN_BEFORE:
                // ]
                cache.write(93);
                cache.write(ASCIIUtility.toASCII(contig,Constant.CHAR_SET));
                // :
                cache.write(58);
                cache.write(ASCIIUtility.toASCII(position));
                // ]
                cache.write(93);
                return cache.asBytes(false);
            case REVERSE_LEFT_JOIN_AFTER:
                cache.write(t);
                // ]
                cache.write(93);
                cache.write(ASCIIUtility.toASCII(contig,Constant.CHAR_SET));
                // :
                cache.write(58);
                cache.write(ASCIIUtility.toASCII(position));
                // ]
                cache.write(93);
                return cache.asBytes(false);
            default:
                // REVERSE_RIGHT_JOIN_BEFORE
                // [
                cache.write(91);
                cache.write(ASCIIUtility.toASCII(contig,Constant.CHAR_SET));
                // :
                cache.write(58);
                cache.write(ASCIIUtility.toASCII(position));
                cache.write(91);
                cache.write(t);
                return cache.asBytes(false);
        }
    }

    @Override
    public boolean recordOtherBND() {
        return true;
    }

    @Override
    public String getOtherBNDContig() {
        return contig;
    }

    @Override
    public Bytes getT() {
        return t;
    }

    @Override
    public int getOtherBNDPosition() {
        return position;
    }

    @Override
    public void encodeTo(ByteStream cache) {
        DynamicLengthEncoder<ByteCodeBox> encoder = new DynamicLengthEncoder<>();
        ByteCodeBox box = new ByteCodeBox();
        // bnd format
        box.set(Constant.ASCII.get(jointType.getIndex() & 255));
        encoder.encode(box);
        // bnd contig
        box.set(new Bytes(contig));
        encoder.encode(box);
        // bnd position
        box.set(new Bytes(ASCIIUtility.toASCII(position)));
        encoder.encode(box);
        // bnd t
        encoder.encode(box.set(t));
        cache.write(encoder.flush());
    }

    public JointBNDType setT(Bytes t) {
        this.t = t;
        return this;
    }

    public JointBNDType setPosition(int position) {
        this.position = position;
        return this;
    }

    public JointBNDType setContig(String contig) {
        this.contig = contig;
        return this;
    }

    public JointBNDType setJointType(BNDFormat jointType) {
        this.jointType = jointType;
        return this;
    }

    @Override
    public JointBNDType decode(Bytes src) {
        LazyObjectArray<ByteCodeBox> boxes = new LazyObjectArray(ByteCodeBox::new);
        // TODO: check
        new DynamicLengthDecoder(null).decodeTo(src, boxes);
        ByteCodeBox format =  boxes.get(0);
        ByteCodeBox contig =  boxes.get(1);
        ByteCodeBox position = boxes.get(2);
        ByteCodeBox t = boxes.get(3);

        return new JointBNDType()
                .setJointType(BNDFormat.getInstanceByIndex(format.get().byteAt(0)))
                .setContig(contig.get().toString())
                .setPosition(ASCIIUtility.toInt(position.get().bytes()))
                .setT(t.get());
    }


}
