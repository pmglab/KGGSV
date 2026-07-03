package edu.sysu.pmglab.simulation;


import edu.sysu.pmglab.kgg.setting.PhenotypeCausalSetting;
import edu.sysu.pmglab.kgg.setting.PhenotypeVariantSetting;
import org.apache.commons.math3.stat.descriptive.moment.Variance;

import java.util.Random;
import java.util.stream.IntStream;

/**
 * A comprehensive simulator for generating two phenotypes (P1, P2) with complex,
 * data-driven genetic architectures including causality and mechanistic pleiotropy.
 * <p>
 * USAGE:
 * 1. Ensure you have the Apache Commons Math library in your classpath.
 * (e.g., Maven dependency: commons-math3)
 * 2. Compile and run this file. The main() method provides a full demonstration.
 */
public class CausalPhenotypesSimulator {

    final Random random;

    public CausalPhenotypesSimulator(Random random) {
        this.random = random;
    }

    // ===================================================================================
    // PUBLIC SIMULATION METHODS
    // ===================================================================================

    /**
     * Simulates the liabilities for Phenotype 1 according to the specified genetic architecture.
     * This version supports an additive genetic model and generates a comprehensive summary
     * object required for simulating Phenotype 2.
     *
     * @param p1Settings                       Settings for P1's heritability and confounding.
     * @param genotypesP1                      Standardized genotypes for all m1 causal SNPs for P1.
     * @param correlatedPleiotropySnpIndices   Indices within genotypesP1 that are for correlated pleiotropy.
     * @param uncorrelatedPleiotropySnpIndices Indices within genotypesP1 that are for uncorrelated pleiotropy.
     * @return A Phenotype1SimulationSummary object containing all necessary simulation results.
     */
    public Phenotype1SimulationSummary simulatePhenotype1(
            PhenotypeVariantSetting p1Settings,
            float[][] genotypesP1,
            int[] correlatedPleiotropySnpIndices,
            int[] uncorrelatedPleiotropySnpIndices) {

        if (genotypesP1 == null || genotypesP1.length == 0 || genotypesP1[0].length == 0) {
            throw new IllegalArgumentException("Genotype data for P1 cannot be null or empty.");
        }
        int numSnps = genotypesP1.length;
        int numIndividuals = genotypesP1[0].length;

        // --- Step 1.1: Generate a shared confounder vector ---
        double[] sharedConfounderVector = new double[numIndividuals];
        for (int i = 0; i < numIndividuals; i++) {
            sharedConfounderVector[i] = random.nextGaussian(); // Draw from N(0,1)
        }

        // --- Step 1.2: Handle non-genetic case first for clarity ---
        double heritabilityP1 = p1Settings.getHeritability();
        double confoundingVarProportionP1 = p1Settings.getConfounding();
        if (heritabilityP1 == 0) {
            double[] liabilitiesP1 = new double[numIndividuals];
            double c1 = Math.sqrt(confoundingVarProportionP1);
            double varE1 = 1 - confoundingVarProportionP1;
            if (varE1 < 0) throw new IllegalStateException("1 - v2c cannot be negative.");
            double sdE1 = Math.sqrt(varE1);

            for (int i = 0; i < numIndividuals; i++) {
                liabilitiesP1[i] = c1 * sharedConfounderVector[i] + random.nextGaussian() * sdE1;
            }
            return new Phenotype1SimulationSummary(numIndividuals, liabilitiesP1, new double[numIndividuals],
                    null, null, sharedConfounderVector, c1, varE1);
        }

        // --- Step 1.3: Determine effect size variance and draw effects ---
        double beta1EffectSd = Math.sqrt(heritabilityP1 / numSnps);
        double[] beta1EffectSizes = new double[numSnps];
        for (int j = 0; j < numSnps; j++) {
            beta1EffectSizes[j] = random.nextGaussian() * beta1EffectSd;
        }

        // --- Step 1.4: Calculate the full genetic score (G1) ---
        double[] scoresG1 = calculateGeneticScore(genotypesP1, beta1EffectSizes);
        double empiricalVarG1 = calculateVariance(scoresG1);

        // --- Step 1.5: Determine total phenotypic variance and non-genetic parameters ---
        double varianceP1 = empiricalVarG1 / heritabilityP1;
        double coefficientC1 = Math.sqrt(confoundingVarProportionP1 * varianceP1);

        double varE1 = varianceP1 * (1 - heritabilityP1 - confoundingVarProportionP1);
        if (varE1 < 0) {
            throw new IllegalStateException("Required residual variance for P1 is negative. Check parameters. Var(E1) = " + varE1);
        }
        double sdE1 = Math.sqrt(varE1);

        // --- Step 1.6: Calculate partial genetic scores and extract genotypes needed by P2 ---
        double[] scoresG1pCorr = null;
        if (correlatedPleiotropySnpIndices.length > 0)
            scoresG1pCorr = calculatePartialGeneticScore(genotypesP1, beta1EffectSizes, correlatedPleiotropySnpIndices);
        float[][] genotypesP1UncorrelatedPleiotropy = null;
        if (uncorrelatedPleiotropySnpIndices.length > 0) {
            genotypesP1UncorrelatedPleiotropy = extractGenotypes(genotypesP1, uncorrelatedPleiotropySnpIndices);
        }
        // --- Step 1.7: Construct the final P1 liabilities ---
        double[] liabilitiesP1 = new double[numIndividuals];
        for (int i = 0; i < numIndividuals; i++) {
            double confounderEffect = coefficientC1 * sharedConfounderVector[i];
            double residualEffect = random.nextGaussian() * sdE1;
            liabilitiesP1[i] = scoresG1[i] + confounderEffect + residualEffect;
        }

        // --- Step 1.8: Package everything into the summary object ---
        return new Phenotype1SimulationSummary(
                numIndividuals, liabilitiesP1, scoresG1, scoresG1pCorr,
                genotypesP1UncorrelatedPleiotropy, sharedConfounderVector, coefficientC1, varE1);
    }

    /**
     * Simulates the liabilities for Phenotype 2 based on the comprehensive hierarchical model.
     *
     * @param causalSetting Settings for the causal relationship and pleiotropy.
     * @param p2Settings    Settings specific to Phenotype 2's genetic architecture.
     * @param p2Genotypes   Genotypes for SNPs uniquely affecting P2 (G2).
     * @param p1SimSummary  A summary object containing all simulated components of Phenotype 1.
     * @return An array of simulated liabilities for Phenotype 2.
     */
    public double[] simulatePhenotype2(PhenotypeCausalSetting causalSetting,
                                       PhenotypeVariantSetting p2Settings,
                                       float[][] p2Genotypes,
                                       Phenotype1SimulationSummary p1SimSummary) {

        int numIndividuals = p1SimSummary.getNumIndividuals();
        if (numIndividuals == 0) {
            return new double[0];
        }

        // --- Step 0: Unpack inputs and initialize parameters ---
        double alpha = causalSetting.getCausalEffect();
        double h2p2 = p2Settings.getHeritability();
        double v2cp2 = p2Settings.getConfounding();
        double h2PleioCorr = causalSetting.getCorrelatedPleiotropyHeritability();
        double h2PleioUncorr = causalSetting.getUncorrelatedPleiotropyHeritability();

        int numG2Snps = (p2Genotypes == null || p2Genotypes.length == 0) ? 0 : p2Genotypes.length;
        int numUncorrPleioSnps = 0;
        if (p1SimSummary.getGenotypesP1UncorrelatedPleiotropy() != null)
            numUncorrPleioSnps = p1SimSummary.getGenotypesP1UncorrelatedPleiotropy().length;

        double varP2;
        double tau;
        double sigmaGamma;
        double sigmaBeta2;
        boolean hasGPleioCorrScores = p1SimSummary.getScoresG1pCorr() != null;
        boolean hasGPleioUncorrScores = numUncorrPleioSnps > 0;
        // --- Step 2.1: Parameter Calculation Phase ---
        if (alpha != 0) {
            // Case 1: Causal path exists.
            varP2 = (alpha * alpha * p1SimSummary.getVarianceP1()) / causalSetting.getCausalHeritability();

            tau = Math.sqrt((h2PleioCorr * varP2) / p1SimSummary.getVarianceG1pCorr());
            sigmaGamma = (numUncorrPleioSnps > 0) ? Math.sqrt((h2PleioUncorr * varP2) / numUncorrPleioSnps) : 0;


            double[] gPleioCorrScores = null;
            if (hasGPleioCorrScores) {
                gPleioCorrScores = p1SimSummary.getScoresG1pCorr().clone();
                for (int i = 0; i < gPleioCorrScores.length; i++) gPleioCorrScores[i] *= tau;
            }

            double[] gPleioUncorrScores = new double[numIndividuals];

            if (hasGPleioUncorrScores) {
                double[] uncorrEffectSizes = new double[numUncorrPleioSnps];
                for (int j = 0; j < numUncorrPleioSnps; j++) uncorrEffectSizes[j] = random.nextGaussian() * sigmaGamma;
                gPleioUncorrScores = calculateGeneticScore(p1SimSummary.getGenotypesP1UncorrelatedPleiotropy(), uncorrEffectSizes);
            }

            double[] alphaG1PlusGpleioScores = new double[numIndividuals];
            double[] scoresG1 = p1SimSummary.getScoresG1();
            for (int i = 0; i < numIndividuals; i++) {
                alphaG1PlusGpleioScores[i] = alpha * scoresG1[i];
                if (hasGPleioCorrScores) {
                    alphaG1PlusGpleioScores[i] += gPleioCorrScores[i];
                }
                if (hasGPleioUncorrScores) {
                    alphaG1PlusGpleioScores[i] += gPleioUncorrScores[i];
                }

            }
            double varAlphaG1PlusGpleio = calculateVariance(alphaG1PlusGpleioScores);

            double varG2Needed = h2p2 * varP2 - varAlphaG1PlusGpleio;
            if (varG2Needed < 0) {
                throw new IllegalStateException("Required variance for G2 is negative (" + varG2Needed + "). Check heritability parameters.");
            }
            sigmaBeta2 = (numG2Snps > 0) ? Math.sqrt(varG2Needed / numG2Snps) : 0;
        } else {
            // Case 2: No causal path.
            double h2G2 = h2p2 - h2PleioCorr - h2PleioUncorr;
            if (h2G2 < 0) throw new IllegalStateException("P2 heritability is smaller than pleiotropic contributions.");

            sigmaBeta2 = (numG2Snps > 0) ? Math.sqrt(h2G2 / numG2Snps) : 0;
            double[] beta2EffectSizes = new double[numG2Snps];
            for (int j = 0; j < numG2Snps; j++) beta2EffectSizes[j] = random.nextGaussian() * sigmaBeta2;
            double[] g2Scores = calculateGeneticScore(p2Genotypes, beta2EffectSizes);
            double varG2 = calculateVariance(g2Scores);

            varP2 = (h2G2 > 0) ? varG2 / h2G2 : 0;
            if (h2G2 == 0 && varG2 > 1e-9)
                throw new IllegalStateException("Inconsistency: G2 variance should be 0 if its heritability is 0");


            tau = (p1SimSummary.getVarianceG1pCorr() > 0) ? Math.sqrt((h2PleioCorr * varP2) / p1SimSummary.getVarianceG1pCorr()) : 0;
            sigmaGamma = (numUncorrPleioSnps > 0) ? Math.sqrt((h2PleioUncorr * varP2) / numUncorrPleioSnps) : 0;
        }

        // --- Step 2.2: Calculate non-genetic parameters ---
        double coefficientC2 = Math.sqrt(v2cp2 * varP2) - alpha * p1SimSummary.getCoefficientC1();
        double varE2 = varP2 * (1 - h2p2 - v2cp2) - (alpha * alpha * p1SimSummary.getVarianceE1());
        if (varE2 < 0) {
            throw new IllegalStateException("Required residual variance for P2 is negative (" + varE2 + "). Check parameters.");
        }
        double sdE2 = Math.sqrt(varE2);

        // --- Step 2.3: Component Generation Phase ---
        double[] beta2EffectSizes = new double[numG2Snps];
        for (int j = 0; j < numG2Snps; j++) beta2EffectSizes[j] = random.nextGaussian() * sigmaBeta2;
        double[] g2Scores = calculateGeneticScore(p2Genotypes, beta2EffectSizes);
        double[] gPleioCorrScores=null;
        if (hasGPleioCorrScores) {
            gPleioCorrScores = p1SimSummary.getScoresG1pCorr().clone();
            for (int i = 0; i < numIndividuals; i++) gPleioCorrScores[i] *= tau;
        }
        double[] gPleioUncorrScores=null;
        if (hasGPleioUncorrScores) {
            double[] uncorrEffectSizes = new double[numUncorrPleioSnps];
            for (int j = 0; j < numUncorrPleioSnps; j++) uncorrEffectSizes[j] = random.nextGaussian() * sigmaGamma;
            gPleioUncorrScores = calculateGeneticScore(p1SimSummary.getGenotypesP1UncorrelatedPleiotropy(), uncorrEffectSizes);
        }


        double[] causalComponent = new double[numIndividuals];
        double[] p1Liabilities = p1SimSummary.getLiabilitiesP1();
        for (int i = 0; i < numIndividuals; i++) causalComponent[i] = alpha * p1Liabilities[i];

        double[] confounderComponent = new double[numIndividuals];
        double[] sharedConfounderVector = p1SimSummary.getConfounderVector();
        for (int i = 0; i < numIndividuals; i++) confounderComponent[i] = coefficientC2 * sharedConfounderVector[i];

        double[] residualComponent = new double[numIndividuals];
        for (int i = 0; i < numIndividuals; i++) residualComponent[i] = random.nextGaussian() * sdE2;

        // --- Step 2.4: Final Combination ---
        double[] p2Liabilities = new double[numIndividuals];
        for (int i = 0; i < numIndividuals; i++) {
            p2Liabilities[i] = causalComponent[i] + g2Scores[i] + confounderComponent[i] + residualComponent[i];
            if (hasGPleioCorrScores) {
                p2Liabilities[i] += gPleioCorrScores[i];
            }
            if (hasGPleioUncorrScores) {
                p2Liabilities[i] += gPleioUncorrScores[i];
            }

        }

//        System.out.println("\n--- P2 Simulation Summary ---");
//        System.out.printf("Target Var(P2): %.4f\n", varP2);
//        System.out.printf("Simulated Var(P2): %.4f\n", calculateVariance(p2Liabilities));

        return p2Liabilities;
    }

    // ===================================================================================
    // PRIVATE HELPER METHODS
    // ===================================================================================

    private double[] calculateGeneticScore(float[][] genotypes, double[] effectSizes) {
        if (genotypes == null || genotypes.length == 0) {
            return new double[0];
        }
        int numIndividuals = genotypes[0].length;
        int numSnps = genotypes.length;
        double[] geneticScores = new double[numIndividuals];
        IntStream.range(0, numIndividuals).parallel().forEach(i -> {
            double score = 0.0;
            for (int j = 0; j < numSnps; j++) {
                float genotype = genotypes[j][i];
                if (!Float.isNaN(genotype)) {
                    score += genotype * effectSizes[j];
                }
            }
            geneticScores[i] = score;
        });
        return geneticScores;
    }

    private double[] calculatePartialGeneticScore(float[][] allGenotypes, double[] allEffectSizes, int[] indices) {
        if (indices == null || indices.length == 0) {
            return new double[allGenotypes[0].length];
        }
        int numIndividuals = allGenotypes[0].length;
        double[] partialScores = new double[numIndividuals];
        IntStream.range(0, numIndividuals).parallel().forEach(i -> {
            double score = 0.0;
            for (int snpIndex : indices) {
                float genotype = allGenotypes[snpIndex][i];
                if (!Float.isNaN(genotype)) {
                    score += genotype * allEffectSizes[snpIndex];
                }
            }
            partialScores[i] = score;
        });
        return partialScores;
    }

    private float[][] extractGenotypes(float[][] allGenotypes, int[] indices) {
        if (indices == null || indices.length == 0) {
            return new float[0][0];
        }
        int numIndividuals = allGenotypes[0].length;
        float[][] subGenotypes = new float[indices.length][numIndividuals];
        for (int i = 0; i < indices.length; i++) {
            subGenotypes[i] = allGenotypes[indices[i]];
        }
        return subGenotypes;
    }

    private double calculateVariance(double[] data) {
        if (data == null || data.length < 2) return 0.0;
        return new Variance().evaluate(data);
    }


    // ===================================================================================
    // MAIN METHOD FOR DEMONSTRATION
    // ===================================================================================


    private float[][] generateMockGenotypes(int numSnps, int numIndividuals) {
        float[][] genotypes = new float[numSnps][numIndividuals];
        for (int i = 0; i < numSnps; i++) {
            for (int j = 0; j < numIndividuals; j++) {
                // Simulate standardized genotypes N(0,1)
                genotypes[i][j] = (float) random.nextGaussian();
            }
        }
        return genotypes;
    }
}