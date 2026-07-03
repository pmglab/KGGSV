package edu.sysu.pmglab.annotation;


public class GeneSubRegion {
    //0: upstream; 1: exon; 2; intron; 3: downstream
    public byte type;
    public short index;
    public int start;
    public int end;
    public int relativeCodingStartPos;
    public int relativeExonStartPos;

    public GeneSubRegion(byte type, short index, int start, int end) {
        this.type = type;
        this.index = index;
        this.start = start;
        this.end = end;
    }

    public void setRelativeCodingStartPos(int relativeCodingStartPos) {
        this.relativeCodingStartPos = relativeCodingStartPos;
    }

    public void setRelativeExonStartPos(int relativeExonStartPos) {
        this.relativeExonStartPos = relativeExonStartPos;
    }

    public int start() {
        return this.start;
    }

    public int end() {
        return this.end;
    }

    @Override
    public String toString() {
        return "[" + this.type + ":" + this.index + ":" + this.start + ", " + this.end + "]";
    }
}
