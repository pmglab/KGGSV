package edu.sysu.pmglab.annotation;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.ecc.type.FieldType;

public class GeneFeature implements Comparable<GeneFeature> {
    public short dbID;
    //geneSymbolID is a must
    byte typeID = 17;
    //this is to use denote LNCRNA
    byte secondTypeID = -1;
    int geneSymbolID = -1;
    int geneID = -1;
    int transcriptID = -1;
    String sequencePos;
    short exonNum;
    short subRegionID;



    public int getGeneSymbolID() {
        return geneSymbolID;
    }

    public int getGeneID() {
        return geneID;
    }

    public int getTranscriptID() {
        return transcriptID;
    }

    public String getSequencePos() {
        return sequencePos;
    }

    public short getExonNum() {
        return exonNum;
    }

    public short getSubRegionID() {
        return subRegionID;
    }

    public byte getTypeID() {
        return typeID;
    }

    //to confirm whether a stoploss annoation is right
    public int pos2CondingEnd = -1;
    //for detailed annoation

    public int relativeCodingStartPos = -1;
    public int relativeExonStartPos = -1;
    public int cutCodingLen = 0;

    int offset5P;
    int offset3P;

    public GeneFeature() {
    }


    public GeneFeature(byte typeID, byte secondTypeID, int offset5P, int offset3P, short exonNum, int geneSymbolID,
                       int geneID, int transcriptID, String sequencePos, short subRegionID) {
        this.typeID = typeID;
        this.secondTypeID = secondTypeID;
        this.offset5P = offset5P;
        this.offset3P = offset3P;

        this.exonNum = exonNum;

        this.geneSymbolID = geneSymbolID;
        this.geneID = geneID;
        this.transcriptID = transcriptID;
        this.sequencePos = sequencePos;
        this.subRegionID = subRegionID;

    }

    public GeneFeature(byte typeID, byte secondTypeID, int offset5P, int offset3P, short exonNum, int geneSymbolID,
                       int geneID, int transcriptID, String sequencePos, short subRegionID, int relativeCodingStartPos) {
        this.typeID = typeID;
        this.secondTypeID = secondTypeID;
        this.offset5P = offset5P;
        this.offset3P = offset3P;

        this.exonNum = exonNum;

        this.geneSymbolID = geneSymbolID;
        this.geneID = geneID;
        this.transcriptID = transcriptID;
        this.sequencePos = sequencePos;
        this.subRegionID = subRegionID;
        this.relativeCodingStartPos = relativeCodingStartPos;
    }


    public Bytes[] encode() {
        if (geneSymbolID < 0) {
            return new Bytes[0];
        }
//        ASMTL:.:NM_004192:c.898-591C>T:13Exons:intron7:intronic
//        ASMTL:.:NM_004192:(c.688C>T:p.P230S):13Exons:exon7:missense
        Bytes[] encodedSequence = new Bytes[8];
        encodedSequence[0] = FieldType.varInt32.encode(geneSymbolID);
        encodedSequence[1] = FieldType.varInt32.encode(geneID);
        encodedSequence[2] = FieldType.varInt32.encode(transcriptID);
        encodedSequence[3] = new Bytes(sequencePos);
        encodedSequence[4] = FieldType.int16.encode(exonNum);
        encodedSequence[5] = FieldType.int16.encode(subRegionID);
        encodedSequence[6] = new Bytes(new byte[]{typeID});
        encodedSequence[7] = new Bytes(new byte[]{secondTypeID});
        return encodedSequence;
    }

    public GeneFeature(byte id, short exonID, int relativeExonStartPos, int relativeCodingStartPos, int dis) {
        this.typeID = id;
        pos2CondingEnd = dis;
        this.relativeExonStartPos = relativeExonStartPos;
        this.relativeCodingStartPos = relativeCodingStartPos;
        this.subRegionID = exonID;
    }

    public byte getSecondTypeID() {
        return secondTypeID;
    }

    @Override
    public String toString() {
        if (geneSymbolID < 0) {
            return ".";
        }

       return "TBD";
    }

    @Override
    public int compareTo(GeneFeature o) {
        return this.typeID - o.typeID;
    }
}
