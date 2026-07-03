package edu.sysu.pmglab.kggsv.task.merge.individual.index.bin;

/**
 * @author Wenjie Peng
 * @create 2025-11-02 17:17
 * @description
 */
public class MergeBin {
    int numOfSV;
    int coordinateStart;
    int idealCoordinateEnd;
    int trueCoordinateEnd;

    public MergeBin(int start, int idealEnd, int trueEnd, int svCount) {
        this.coordinateStart = start;
        this.idealCoordinateEnd = idealEnd;
        this.trueCoordinateEnd = trueEnd;
        this.numOfSV = svCount;
    }

    public MergeBin(CoordinateBin bin) {
        this.coordinateStart = bin.coordinateStart;
        this.idealCoordinateEnd = bin.coordinateEnd;
        this.trueCoordinateEnd = bin.coordinateEnd;
        this.numOfSV = bin.numOfSV;
    }

    public int getNumOfSV() {
        return numOfSV;
    }

    @Override
    public String toString() {
        return String.format("[%d-%d (ideal:%d)]: %d SVs",
                coordinateStart, trueCoordinateEnd, idealCoordinateEnd, numOfSV);
    }

    public int getCoordinateStart() {
        return coordinateStart;
    }

    public int getIdealCoordinateEnd() {
        return idealCoordinateEnd;
    }

    public int getTrueCoordinateEnd() {
        return trueCoordinateEnd;
    }

    public MergeBin copy(){
        return new MergeBin(coordinateStart, idealCoordinateEnd, trueCoordinateEnd, numOfSV);
    }

    @Override
    public boolean equals(Object obj) {
        if (obj instanceof MergeBin){
            boolean equal = ((MergeBin) obj).numOfSV == numOfSV;
            equal = equal && ((MergeBin) obj).coordinateStart == coordinateStart;
            equal = equal && ((MergeBin) obj).trueCoordinateEnd == trueCoordinateEnd;
            equal = equal && ((MergeBin) obj).idealCoordinateEnd == idealCoordinateEnd;
            return equal;
        }
        return false;
    }
}
