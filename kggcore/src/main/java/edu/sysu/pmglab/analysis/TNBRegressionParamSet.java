package edu.sysu.pmglab.analysis;

public class TNBRegressionParamSet {
    public int cycTime = 0;
    public double scoreBinCut;
    public double freqCut = Double.NaN;
    public int truncationPoint;
    public int weightCountAdjustModel = 0;
    public boolean iRunner = false;
    public boolean useControlMutPredictor = false;
    public double mean = Double.NaN;
    public double sd = Double.NaN;
    public boolean adjustAF = false;
    public double MLFC;
    public int order = -1;
    public int sigGeneNum;
    public int rankMLFC=-1;
    public int rankSigGene=-1;
    public TNBRegressionParamSet(double scoreBinCut, int truncationPoint) {
        this.scoreBinCut = scoreBinCut;
        this.truncationPoint = truncationPoint;
    }

    public TNBRegressionParamSet(double binCut, int sigGeneNum, double MLFC) {
        this.sigGeneNum = sigGeneNum;
        this.scoreBinCut = binCut;
        this.MLFC = MLFC;
    }

    public TNBRegressionParamSet(double binCut, int sigGeneNum, double MLFC, int truncationPoint) {
        this.sigGeneNum = sigGeneNum;
        this.scoreBinCut = binCut;
        this.MLFC = MLFC;
        this.truncationPoint = truncationPoint;
    }

    public TNBRegressionParamSet(double binCut, int sigGeneNum, double MLFC, double freqCut, int truncationPoint) {
        this.sigGeneNum = sigGeneNum;
        this.scoreBinCut = binCut;
        this.MLFC = MLFC;
        this.freqCut = freqCut;
        this.truncationPoint = truncationPoint;
    }
}
