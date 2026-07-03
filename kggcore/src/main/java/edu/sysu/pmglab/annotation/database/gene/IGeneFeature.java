package edu.sysu.pmglab.annotation.database.gene;

import edu.sysu.pmglab.annotation.VarGeneFeatureType;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.utils.Assert;

/**
 * @author mxli
 */
public interface IGeneFeature {


    int getGeneSymbolID();

    int getGeneID();

    int getTranscriptID();

    String getSequencePos();

    short getExonNum();

    short getSubRegionID();

    byte getTypeID();

    byte getSecondTypeID();

    Bytes toDetail(IndexableSet<String> geneSymbMap, IndexableSet<String> geneIDMap, IndexableSet<String> transcriptIDMap);

    DList<Bytes> encode();

    static IGeneFeature instanceOf(DList<Bytes> codes) {
        Assert.that(codes.size() % 8 == 0);
        //        ASMTL:.:NM_004192:c.898-591C>T:13Exons:intron7:intronic
//        ASMTL:.:NM_004192:(c.688C>T:p.P230S):13Exons:exon7:missense
//        Bytes[] encodedSequence = new Bytes[7];
//        encodedSequence[0] = new Bytes(ValueUtils.ValueEncoder.encodeInt(geneSymbolID));
//        encodedSequence[1] = new Bytes(ValueUtils.ValueEncoder.encodeInt(geneID));
//        encodedSequence[2] = new Bytes(ValueUtils.ValueEncoder.encodeInt(transcriptID));
//        encodedSequence[3] = new Bytes(sequencePos);
//        encodedSequence[4] = new Bytes(ValueUtils.ValueEncoder.encodeShort(exonNum));
//        encodedSequence[5] = new Bytes(ValueUtils.ValueEncoder.encodeShort(subRegionID));
//        encodedSequence[6] = new Bytes(ValueUtils.ValueEncoder.encodeByte(typeID));
        return new IGeneFeature() {
            int geneSymbolID = -1;
            int geneID = -1;
            int transcriptID = -1;
            String sequencePos = null;
            short exonNum = -1;
            short subRegionID = -1;
            byte typeID = -1;

            byte secondTypeID = -1;


            @Override
            public int getGeneSymbolID() {
                if (geneSymbolID == -1) {
                    geneSymbolID = codes.get(0).decodeVarInt32();
                }
                return geneSymbolID;
            }

            @Override
            public int getGeneID() {
                if (geneID == -1) {
                    geneID = codes.get(1).decodeVarInt32();
                }
                return geneID;
            }

            @Override
            public int getTranscriptID() {
                if (transcriptID == -1) {
                    transcriptID = codes.get(2).decodeVarInt32();
                }
                return transcriptID;
            }

            @Override
            public String getSequencePos() {
                if (sequencePos == null) {
                    sequencePos = codes.get(3).toString();
                }
                return sequencePos;
            }

            @Override
            public short getExonNum() {
                if (exonNum == -1) {
                    exonNum = codes.get(4).decodeInt16();
                }
                return exonNum;
            }

            @Override
            public short getSubRegionID() {
                if (subRegionID == -1) {
                    subRegionID = codes.get(5).decodeInt16();
                }
                return subRegionID;
            }

            @Override
            public byte getTypeID() {
                if (typeID == -1) {
                    typeID = codes.get(6).decodeInt8();
                }
                return typeID;
            }

            @Override
            public byte getSecondTypeID() {
                if (secondTypeID == -1) {
                    secondTypeID = codes.get(7).decodeInt8();
                }
                return secondTypeID;
            }

            @Override
            public DList<Bytes> encode() {
                return codes;
            }


            public Bytes toDetail(IndexableSet<String> geneSymbMap, IndexableSet<String> geneIDMap, IndexableSet<String> transcriptIDMap) {
                try (ByteStream sb = new ByteStream()) {
                    sb.putText(geneSymbMap.valueOf(getGeneSymbolID()));
                    sb.write(':');
                    if (getGeneID() >= 0) {
                        sb.putText(geneIDMap.valueOf(getGeneID()));
                        sb.write(':');
                    }
                    sb.putText(transcriptIDMap.valueOf(getTranscriptID()));
                    //sb.append(':');
                    sb.putText(getSequencePos());
                    sb.write(':');
                    sb.putText(getExonNum());
                    sb.putText("Exons:");

                    sb.putText(VarGeneFeatureType.getFeatureName(getTypeID()));
                    return sb.asBytes();
                }
            }

        };
    }

    static DList<IGeneFeature> instancesOf(DList<Bytes> codes) {
        if (codes == null || codes.isEmpty()) {
            return DList.init(0);
        }
        int size=codes.size();
        Assert.that(size % 8 == 0);

        DList<IGeneFeature> returns = DList.init(size / 8);
        for (int i = 0; i < size / 8; i++) {
            returns.add(instanceOf(codes.subList(8 * i, 8 * i + 8)));
           // returns.add(instanceOf(Arrays.copyOfRange(codes, 8 * i, 8 * i + 8)));
        }
        return returns;
    }


}
