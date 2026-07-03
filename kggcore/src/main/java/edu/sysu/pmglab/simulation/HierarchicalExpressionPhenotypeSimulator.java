package edu.sysu.pmglab.simulation;

import edu.sysu.pmglab.container.list.DList;
import org.apache.commons.math3.random.RandomGenerator;
import org.apache.commons.math3.random.Well44497b;
import org.apache.commons.math3.stat.descriptive.moment.Variance;

import java.util.Arrays;
import java.util.List;
import java.util.Random;
import java.util.stream.IntStream;

/**
 * Implements the "Hierarchical Model for Simulating a Quantitative Phenotype Mediated by Gene Expression".
 * This class follows the "Practical Simulation Algorithm" detailed in the provided document,
 * assuming all provided eQTLs are causal and using standardized float genotypes.
 * <p>
 * USAGE:
 * 1. Ensure Apache Commons Math library is in your classpath.
 * 2. Compile and run. The main() method provides a full demonstration.
 */
public class HierarchicalExpressionPhenotypeSimulator {
    public HierarchicalExpressionPhenotypeSimulator(RandomGenerator random) {
        this.random = random;
    }

    private final RandomGenerator random;

    // ===================================================================================
    // PUBLIC SIMULATION METHOD
    // ===================================================================================

    /**
     * Simulates a quantitative phenotype based on a hierarchical model mediated by gene expression.
     *
     * @param geneGenotypeCodes          A list where each element represents a gene. Each gene contains a 2D float array
     *                                   of its causal eQTL genotypes, formatted as [numEqtls][numIndividuals].
     *                                   Genotypes are assumed to be standardized.
     * @param geneExpressionHeritability The target heritability (h²_GE) for each gene's expression level.
     *                                   Assumed to be constant across genes.
     * @param phenotypeHeritability      The target heritability (h²_P,eQTL) of the final phenotype explained by the
     *                                   genetic component of gene expression.
     * @return A SimulationResult object containing the final phenotype and intermediate results.
     */
    public SimulationResult simulatePhenotype(List<float[][]> geneGenotypeCodes,
                                              double geneExpressionHeritability,
                                              double phenotypeHeritability) {

        // --- Pre-simulation validation ---
        if (phenotypeHeritability > geneExpressionHeritability) {
            throw new IllegalArgumentException(String.format(
                    "Phenotype heritability (%.3f) cannot exceed gene expression heritability (%.3f).",
                    phenotypeHeritability, geneExpressionHeritability));
        }

        int numGenes = geneGenotypeCodes.size();
        if (numGenes == 0) {
            return new SimulationResult(new double[0], DList.init());
        }
        int numIndividuals = geneGenotypeCodes.get(0)[0].length;

        // --- Stage 1: Simulating Gene Expression Levels ---
        DList<GeneExpressionResult> geneExpressionResults = DList.init(numGenes);
        for (float[][] eqtlGenotypesForGene : geneGenotypeCodes) {
            geneExpressionResults.add(simulateGeneExpressionStage(eqtlGenotypesForGene, geneExpressionHeritability)
            );
        }

        // --- Stage 2: Simulating the Final Phenotype ---
        double[] finalPhenotype = simulateFinalPhenotypeStage(
                geneExpressionResults, phenotypeHeritability, numIndividuals
        );

        return new SimulationResult(finalPhenotype, geneExpressionResults);
    }

    // ===================================================================================
    // CORE ALGORITHM STAGES (PRIVATE HELPERS)
    // ===================================================================================

    /**
     * Implements Stage 1 of the algorithm for a single gene.
     */
    private GeneExpressionResult simulateGeneExpressionStage(float[][] eqtlGenotypesForGene,
                                                             double h2_GE) {
        int numEqtls = eqtlGenotypesForGene.length;
        int numIndividuals = (numEqtls > 0) ? eqtlGenotypesForGene[0].length : 0;

        if (numEqtls == 0) { // Gene with no eQTLs
            return new GeneExpressionResult(new double[numIndividuals], new double[numIndividuals]);
        }

        // 1. Generate eQTL effects (alpha_ji) from a normal distribution
        // All provided eQTLs are assumed causal. The variance of their effects is h²_GE / numEqtls.
        double varianceAlpha = h2_GE / numEqtls;
        double sdAlpha = Math.sqrt(varianceAlpha);

        double[] alphaEffects = new double[numEqtls];
        for (int i = 0; i < numEqtls; i++) {
            alphaEffects[i] = random.nextGaussian() * sdAlpha;
        }

        // 2. Calculate Genetic Value (G_GE,j)
        double[] g_GE_j = calculateGeneticValue(eqtlGenotypesForGene, alphaEffects);

        // 3. Calculate Empirical Genetic Variance
        double empiricalVar_G_GE = calculateVariance(g_GE_j);

        // 4. Calculate Environmental Variance
        if (h2_GE < 1e-9) { // No genetic contribution
            return new GeneExpressionResult(new double[numIndividuals], g_GE_j); // In this case, g_GE_j is just noise
        }
        if (h2_GE > 1.0 - 1e-9) { // Fully genetic
            return new GeneExpressionResult(g_GE_j, new double[numIndividuals]);
        }
        double var_E_GE = empiricalVar_G_GE * (1.0 - h2_GE) / h2_GE;
        if (var_E_GE < 0) { // Should not happen with valid h2_GE, but a good safeguard
            var_E_GE = 0;
        }
        double sd_E_GE = Math.sqrt(var_E_GE);

        // 5. Generate Environmental Component (E_GE,j)
        double[] e_GE_j = new double[numIndividuals];
        for (int i = 0; i < numIndividuals; i++) {
            e_GE_j[i] = random.nextGaussian() * sd_E_GE;
        }

        return new GeneExpressionResult(g_GE_j, e_GE_j);
    }

    /**
     * Implements Stage 2 of the algorithm.
     */
    private double[] simulateFinalPhenotypeStage(List<GeneExpressionResult> geneExpressionResults,
                                                 double h2_P_eQTL,
                                                 int numIndividuals) {

        int numGenes = geneExpressionResults.size();
        double avgEmpiricalVar_G_GE = geneExpressionResults.stream()
                .mapToDouble(res -> calculateVariance(res.getGeneticComponent()))
                .average()
                .orElse(0.0);

// 1. Generate Gene-level Effects (b_j) with scaling
// 修正 b_j 的方差，以抵消 G_GE,j 的实际方差
// 目标是让 Var(G_P,eQTL) 的期望值等于 h²_P,eQTL
        double variance_b;
        if (avgEmpiricalVar_G_GE > 1e-9) {
            variance_b = h2_P_eQTL / (numGenes * avgEmpiricalVar_G_GE);
        } else {
            variance_b = 0;
        }

        // 1. Generate Gene-level Effects (b_j)
        //double variance_b = h2_P_eQTL / numGenes;
        double sd_b = Math.sqrt(variance_b);
        double[] bEffects = new double[numGenes];
        for (int j = 0; j < numGenes; j++) {
            bEffects[j] = random.nextGaussian() * sd_b;
        }

        // 2. Calculate Phenotypic Components (G_P,eQTL and C_GE,env)
        double[] g_P_eQTL = new double[numIndividuals];
        double[] c_GE_env = new double[numIndividuals];

        for (int j = 0; j < numGenes; j++) {
            double b_j = bEffects[j];
            double[] g_GE_j = geneExpressionResults.get(j).getGeneticComponent();
            double[] e_GE_j = geneExpressionResults.get(j).getEnvironmentalComponent();
            // Parallelize the inner loop for performance
            IntStream.range(0, numIndividuals).parallel().forEach(i -> {
                g_P_eQTL[i] += b_j * g_GE_j[i];
                c_GE_env[i] += b_j * e_GE_j[i];
            });
        }

        // 3. Calculate Empirical Variances of Components
        double empiricalVar_G_P = calculateVariance(g_P_eQTL);
        double empiricalVar_C_GE = calculateVariance(c_GE_env);

        // 4. Calculate Final Residual Variance (sigma²_p,resid)
        double var_P_total = (h2_P_eQTL > 1e-9) ? empiricalVar_G_P / h2_P_eQTL : 0;
        double var_Ep_resid = var_P_total - empiricalVar_G_P - empiricalVar_C_GE;

        if (var_Ep_resid < 0) {
            System.err.printf("Warning: Final residual variance is negative (%.4f). Setting to 0. " +
                    "This can happen with low sample sizes or few genes due to sampling fluctuations.\n", var_Ep_resid);
            var_Ep_resid = 0;
        }
        double sd_Ep_resid = Math.sqrt(var_Ep_resid);

        // 5. Generate Final Residuals and Phenotype (P)
        double[] finalPhenotype = new double[numIndividuals];
        IntStream.range(0, numIndividuals).parallel().forEach(i -> {
            double e_p_resid = (sd_Ep_resid > 0) ? random.nextGaussian() * sd_Ep_resid : 0.0;
            finalPhenotype[i] = g_P_eQTL[i] + c_GE_env[i] + e_p_resid;
        });

        return finalPhenotype;
    }

    // ===================================================================================
    // UTILITY METHODS
    // ===================================================================================

    private double[] calculateGeneticValue(float[][] genotypes, double[] effectSizes) {
        int numSnps = genotypes.length;
        if (numSnps == 0) return new double[0];
        int numIndividuals = genotypes[0].length;

        double[] geneticValues = new double[numIndividuals];
        IntStream.range(0, numIndividuals).parallel().forEach(i -> {
            double score = 0.0;
            for (int j = 0; j < numSnps; j++) {
                score += (double) genotypes[j][i] * effectSizes[j];
            }
            geneticValues[i] = score;
        });
        return geneticValues;
    }

    private double calculateVariance(double[] data) {
        if (data == null || data.length < 2) {
            return 0.0;
        }
        return new Variance().evaluate(data);
    }

    // ===================================================================================
    // NESTED RESULT CLASSES
    // ===================================================================================

    public static class SimulationResult {
        private final double[] finalPhenotype;
        private final DList<GeneExpressionResult> geneExpressionResults;

        public SimulationResult(double[] fp, DList<GeneExpressionResult> ger) {
            this.finalPhenotype = fp;
            this.geneExpressionResults = ger;
        }

        public double[] getFinalPhenotype() {
            return finalPhenotype;
        }

        public DList<GeneExpressionResult> getGeneExpressionResults() {
            return geneExpressionResults;
        }
    }

    public static class GeneExpressionResult {
        private final double[] geneticComponent; // G_GE,j
        private final double[] environmentalComponent; // E_GE,j

        public GeneExpressionResult(double[] gc, double[] ec) {
            this.geneticComponent = gc;
            this.environmentalComponent = ec;
        }

        public double[] getGeneticComponent() {
            return geneticComponent;
        }

        public double[] getEnvironmentalComponent() {
            return environmentalComponent;
        }
    }

    // ===================================================================================
    // MAIN METHOD FOR DEMONSTRATION
    // ===================================================================================
    public static void main(String[] args) {
        System.out.println("--- Starting Hierarchical Phenotype Simulation Demo (Polygenic eQTLs) ---");

        // 1. Define Simulation Parameters
        int numIndividuals = 100000;
        int numGenes = 200;
        int numEqtlsPerGene = 5;

        double h2_GE = 0.20; // Gene expression heritability is 20%
        double h2_P_eQTL = 0.15; // Phenotype heritability is 15% (must be <= h2_GE)

        // 2. Generate Mock Genotype Data
        System.out.printf("Generating mock data for %d individuals, %d genes, %d eQTLs/gene...\n",
                numIndividuals, numGenes, numEqtlsPerGene);
        DList<float[][]> geneGenotypeCodes = generateMockGenotypes(numGenes, numEqtlsPerGene, numIndividuals);

        // 3. Run Simulation
        System.out.println("Running simulation...");
        RandomGenerator random = new Well44497b();
        HierarchicalExpressionPhenotypeSimulator simulator = new HierarchicalExpressionPhenotypeSimulator(random);
        SimulationResult result = simulator.simulatePhenotype(
                geneGenotypeCodes, h2_GE, h2_P_eQTL);

        // 4. Analyze and Print Results
        System.out.println("\n--- Simulation Analysis ---");

        // Analyze Stage 1: Gene Expression
        double avgEmpiricalH2_GE = result.getGeneExpressionResults().stream()
                .mapToDouble(geResult -> {
                    double varG = new Variance().evaluate(geResult.getGeneticComponent());
                    double varE = new Variance().evaluate(geResult.getEnvironmentalComponent());
                    if (varG + varE == 0) return Double.NaN;
                    return varG / (varG + varE);
                })
                .filter(h2 -> !Double.isNaN(h2))
                .average()
                .orElse(Double.NaN);

        System.out.printf("Target Gene Expression Heritability (h²_GE): %.5f\n", h2_GE);
        System.out.printf("Average Simulated Gene Expression Heritability: %.5f\n", avgEmpiricalH2_GE);

        // Analyze Stage 2: Final Phenotype
        // To verify h²_P,eQTL, we need the intermediate components, which are not returned by the main method.
        // We can, however, print the variance of the final phenotype.
        double[] phenotype = result.getFinalPhenotype();
        double finalPhenotypeVariance = new Variance().evaluate(phenotype);

        System.out.printf("\nTarget Final Phenotype Heritability (h²_P,eQTL): %.3f\n", h2_P_eQTL);
        System.out.println("The final phenotype's total variance is scaled to match this target heritability.");
        System.out.printf("Simulated Final Phenotype Variance: %.4f\n", finalPhenotypeVariance);
        System.out.println("First 5 phenotype values: " + Arrays.toString(Arrays.copyOf(phenotype, 5)));
    }

    private static DList<float[][]> generateMockGenotypes(int numGenes, int numEqtlsPerGene, int numIndividuals) {
        Random rand = new Random();
        DList<float[][]> allGeneGenotypes = DList.init(numGenes);
        for (int g = 0; g < numGenes; g++) {
            float[][] eqtlGenotypes = new float[numEqtlsPerGene][numIndividuals];
            for (int i = 0; i < numEqtlsPerGene; i++) {
                for (int j = 0; j < numIndividuals; j++) {
                    // Simulating standardized genotypes N(0,1)
                    eqtlGenotypes[i][j] = (float) rand.nextGaussian();
                }
            }
            allGeneGenotypes.add(eqtlGenotypes);
        }
        return allGeneGenotypes;
    }
}