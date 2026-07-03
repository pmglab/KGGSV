package edu.sysu.pmglab.annotation;

import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;

/**
 * @author jianglin
 */
public class SeqSegment {
    protected Chromosome chromID = null;
    public int start = -1;
    public int end = -1;
    protected String description = null;

    public SeqSegment(int start, int end) {
        this.start = start;
        this.end = end;
    }

//    public SeqSegment(String chromID, int start, int end) {
//        this.chromID = chromID;
//        this.start = start;
//        this.end = end;
//    }

    public Chromosome getChromID() {
        return chromID;
    }

    public void setChromID(Chromosome chromID) {
        this.chromID = chromID;
    }

    public SeqSegment() {

    }

    public SeqSegment(String des, int start, int end) {
        this.description = des;
        this.start = start;
        this.end = end;
    }

    public int getEnd() {
        return end;
    }

    public int getStart() {
        return start;
    }

    public void setEnd(int end) {
        this.end = end;
    }

    public String getDescription() {
        return description;
    }

    public void setDescription(String feature) {
        this.description = feature;
    }


    public void setStart(int start) {
        this.start = start;
    }
}
