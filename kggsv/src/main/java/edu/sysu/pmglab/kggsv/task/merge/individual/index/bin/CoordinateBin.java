package edu.sysu.pmglab.kggsv.task.merge.individual.index.bin;

import edu.sysu.pmglab.ecc.record.IRecord;

/**
 * @author Wenjie Peng
 * @create 2025-10-30 23:16
 * @description
 */
public class CoordinateBin {
    int numOfSV;
    int coordinateStart, coordinateEnd;
    int trueMinPos, trueMaxEnd;
    // 文件中该CoordinateBin的指针范围(可以使用seek)：左闭右开
    int pointerStart, pointerEnd;

    private CoordinateBin() {

    }

    private CoordinateBin(int numOfSV, int coordinateStart, int coordinateEnd, int trueMinPos, int trueMaxEnd, int pointerStart, int pointerEnd) {
        this.numOfSV = numOfSV;
        this.coordinateStart = coordinateStart;
        this.coordinateEnd = coordinateEnd;
        this.trueMinPos = trueMinPos;
        this.trueMaxEnd = trueMaxEnd;
        this.pointerStart = pointerStart;
        this.pointerEnd = pointerEnd;
    }

    public static CoordinateBin createFrom(int pos, int end, int pointer, CreateBinConfig createBinConfig) {
        int startIndex = pos / createBinConfig.MIN_BIN_SIZE;
        int endIndex = end / createBinConfig.MIN_BIN_SIZE;
        CoordinateBin coordinateBin = new CoordinateBin();
        coordinateBin.pointerStart = pointer;
        coordinateBin.pointerEnd = pointer + 1;
        coordinateBin.coordinateStart = (pos % createBinConfig.MIN_BIN_SIZE == 0 ? startIndex : startIndex + 1) * createBinConfig.MIN_BIN_SIZE;
        coordinateBin.coordinateEnd = (end % createBinConfig.MIN_BIN_SIZE == 0 ? endIndex : endIndex + 1) * createBinConfig.MIN_BIN_SIZE;
        if (coordinateBin.coordinateStart == coordinateBin.coordinateEnd) {
            coordinateBin.coordinateEnd += 1;
        }
        coordinateBin.trueMinPos = pos;
        coordinateBin.trueMaxEnd = end;
        coordinateBin.numOfSV = 1;
        return coordinateBin;
    }

    public CoordinateBin merge(CoordinateBin o) {
        CoordinateBin var = new CoordinateBin();
        var.numOfSV = numOfSV + o.numOfSV;
        var.coordinateStart = Math.min(coordinateStart, o.coordinateStart);
        var.coordinateEnd = Math.max(coordinateEnd, o.coordinateEnd);
        var.trueMinPos = Math.min(trueMinPos, o.trueMinPos);
        var.trueMaxEnd = Math.max(trueMaxEnd, o.trueMaxEnd);
        var.pointerStart = Math.min(pointerStart, o.pointerStart);
        var.pointerEnd = Math.max(pointerEnd, o.pointerEnd);
        return var;
    }

    public static CoordinateBin loadFrom(IRecord record) {
        return new CoordinateBin(
                record.get(5),
                record.get(1),
                record.get(2),
                record.get(3),
                record.get(4),
                record.get(6),
                record.get(7)
        );
    }

    public boolean accept(int pos, int end, int pointer, CreateBinConfig createBinConfig) {
        if (numOfSV >= createBinConfig.MAX_BIN_SV_NUM) {
            return false;
        } else {
            numOfSV++;
            trueMinPos = Math.min(trueMinPos, pos);
            trueMaxEnd = Math.max(trueMaxEnd, end);
            pointerEnd = pointer + 1;
            int endIndex = end / createBinConfig.MIN_BIN_SIZE;
            coordinateEnd = (end % createBinConfig.MIN_BIN_SIZE == 0 ? endIndex : endIndex + 1) * createBinConfig.MIN_BIN_SIZE;
            return true;
        }
    }

    public int getPointerStart() {
        return pointerStart;
    }

    public int getPointerEnd() {
        return pointerEnd;
    }

    public int getNumOfSV() {
        return numOfSV;
    }

    public int getCoordinateStart() {
        return coordinateStart;
    }

    public int getCoordinateEnd() {
        return coordinateEnd;
    }

    public int getTrueMinPos() {
        return trueMinPos;
    }

    public int getTrueMaxEnd() {
        return trueMaxEnd;
    }

}
