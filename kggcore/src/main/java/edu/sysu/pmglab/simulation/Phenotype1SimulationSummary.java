package edu.sysu.pmglab.simulation;


import org.apache.commons.math3.stat.descriptive.moment.Variance;

public class Phenotype1SimulationSummary {
    private final int numIndividuals;
    private final double[] liabilitiesP1;
    private final double varianceP1;
    private final double[] scoresG1;
    private final double[] scoresG1pCorr;
    private final double varianceG1pCorr;
    private final float[][] genotypesP1UncorrelatedPleiotropy;
    private final double[] confounderVector;
    private final double coefficientC1;
    private final double varianceE1;

    public Phenotype1SimulationSummary(int numIndividuals, double[] liabilitiesP1, double[] scoresG1,
                                       double[] scoresG1pCorr, float[][] genotypesP1UncorrelatedPleiotropy,
                                       double[] confounderVector, double coefficientC1, double varianceE1) {
        this.numIndividuals = numIndividuals;
        this.liabilitiesP1 = liabilitiesP1;
        this.scoresG1 = scoresG1;
        this.scoresG1pCorr = scoresG1pCorr;
        this.genotypesP1UncorrelatedPleiotropy = genotypesP1UncorrelatedPleiotropy;
        this.confounderVector = confounderVector;
        this.coefficientC1 = coefficientC1;
        this.varianceE1 = varianceE1;
        this.varianceP1 = new Variance().evaluate(liabilitiesP1);
        this.varianceG1pCorr = (scoresG1pCorr != null && scoresG1pCorr.length > 1) ? new Variance().evaluate(scoresG1pCorr) : 0.0;
    }

    public int getNumIndividuals() {
        return numIndividuals;
    }

    public double[] getLiabilitiesP1() {
        return liabilitiesP1;
    }

    public double getVarianceP1() {
        return varianceP1;
    }

    public double[] getScoresG1() {
        return scoresG1;
    }

    public double[] getScoresG1pCorr() {
        return scoresG1pCorr;
    }

    public double getVarianceG1pCorr() {
        return varianceG1pCorr;
    }

    public float[][] getGenotypesP1UncorrelatedPleiotropy() {
        return genotypesP1UncorrelatedPleiotropy;
    }

    public double[] getConfounderVector() {
        return confounderVector;
    }

    public double getCoefficientC1() {
        return coefficientC1;
    }

    public double getVarianceE1() {
        return varianceE1;
    }
}
