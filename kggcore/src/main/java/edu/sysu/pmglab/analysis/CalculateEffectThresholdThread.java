package edu.sysu.pmglab.analysis;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.stat.Logistic2ThresholdEstimator1;
import org.rosuda.REngine.REXPMismatchException;
import org.rosuda.REngine.REngineException;
import org.rosuda.REngine.Rserve.RConnection;
import org.rosuda.REngine.Rserve.RserveException;

import java.io.BufferedWriter;
import java.io.FileWriter;
import java.io.IOException;
import java.util.concurrent.ConcurrentLinkedQueue;

public class CalculateEffectThresholdThread implements ITask {
    RConnection rcon;
    double[] phenotypes;
    double[][] covariables;
    CalcRegionSet geneSet;
    final ConcurrentLinkedQueue<Bytes[]> geneSetAssocResults;
    ProgressBar bar;
    IndexableSet<String> geneSymbolMap;
    int subjectNum;
    boolean isBinary;

    public CalculateEffectThresholdThread(String rHost, int rPort, double[] phenotypes, double[][] covariables,
                                          ConcurrentLinkedQueue<Bytes[]> geneSetAssocResults, int subjectNum,
                                          boolean isBinary, IndexableSet<String> geneSymbolMap, ProgressBar bar) throws REngineException {
        this.geneSetAssocResults = geneSetAssocResults;
        this.bar = bar;
        this.phenotypes = phenotypes;
        this.covariables = covariables;
        this.subjectNum = subjectNum;
        this.isBinary = isBinary;
        this.geneSymbolMap = geneSymbolMap;
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        try {
            String cutoffType = "step";
            //cutoffType = "segmented";

            double[] statRes = calculateEffectThreshold(cutoffType);
            // double[] statRes = calculateInterEffect(phenotypes, covariables);
            if (statRes != null) {
                Bytes[] res = new Bytes[statRes.length + 3];
                //System.out.println(geneSet.getName());
                res[0] = new Bytes(geneSet.getName());
                res[1] = new Bytes(geneSet.getDescription());
                for (int i = 0; i < statRes.length; i++) {
                    res[i + 2] = new Bytes(String.valueOf(statRes[i]));
                }
                res[statRes.length + 2] = new Bytes(geneSet.getAllRegionNameFull(geneSymbolMap));
                synchronized (geneSetAssocResults) {
                    geneSetAssocResults.add(res);
                }


            }

        } catch (RserveException e) {
            e.printStackTrace();
            if (rcon != null) rcon.close();
        } finally {
            bar.step(1);
        }
    }

    public void updateGeneSet(CalcRegionSet geneSet) {
        this.geneSet = geneSet;
    }

    private double[] calculateEffectThreshold(String cutoffType) throws Exception {
        double[] results = null;
        int m = covariables[0].length;
        if (m == 0) {
            throw new IllegalArgumentException("Invalid input dimensions");
        }
        DList<String> availableGenes = DList.init();
        double[][] geneScores = geneSet.getMutScores4CaseControl(subjectNum, availableGenes);
        if (geneScores == null || geneScores.length == 0 || geneScores[0].length == 0) {
            return null;

        }
        Logistic2ThresholdEstimator1 estimator = new Logistic2ThresholdEstimator1(phenotypes, geneScores, covariables);
        estimator.setTauMinProportion(0.05);
        estimator.setNumQuantilesForC(30);
        estimator.setMinPermutations(200);
        estimator.setMaxPermutations(10000);
        estimator.setStopAfterNHits(20);
        Logistic2ThresholdEstimator1.ThresholdModelResult result = estimator.fit(1000, 1);
        results = new double[]{result.k_hat, result.k_stdErr, result.k_zValue, result.k_pValue, result.pValuePermutation, result.c_hat, result.d_hat};


        // The Logistic2ThresholdEstimator2 is much faster than Logistic2ThresholdEstimator1
//        long startTime = System.currentTimeMillis();
//        Logistic2ThresholdEstimator1.ThresholdModelResult result1 = estimator.screenDataFastNoBootstrap();
//        if (result1.pValueK < 0.005) {
//            System.out.println("\n--- Logistic Estimation Results ---");
//            System.out.println(result1);
//            Logistic2ThresholdEstimator1.ThresholdModelResult result = estimator.estimateParametersAndTestLogistic(1000);
//            long endTime = System.currentTimeMillis();
//            System.out.println("Logistic Estimation finished in " + (endTime - startTime) + " ms.");
//
//            System.out.println(result);
//            results = new double[]{result.k_hat, result.k_stdErr, result.pValueK, result.c_hat, result.d_hat};
//        }


        // results = runRCutoffRegression(rcon, geneScores);

        return results;
    }


    private double[] runRCutoffRegression(RConnection conn, double[][] geneScores)
            throws REngineException, REXPMismatchException, IOException {

        int n = geneScores.length;
        int m = geneScores[0].length;

        // 添加阈值变量x
        double[] flatArray = new double[n * m];
        int idx = 0;
        for (double[] row : geneScores) {
            for (double val : row) {
                flatArray[idx++] = val;
            }
        }

        // 传输到R环境
        conn.assign("X_sample", flatArray);

        // 构建矩阵并设置维度
        String rCmd = String.format(
                "%s <- matrix(%s, nrow=%d, ncol=%d, byrow=TRUE)",
                "X_sample", "X_sample", n, m
        );
        conn.eval(rCmd);

        conn.assign("m_dim_X", String.valueOf(m));
        rCmd = "# Candidates for c and d\n" +
                "# Assuming X_sample values are within [0,1] as runif was used.\n" +
                "c_cand_davies_logit <- quantile(as.vector(X_sample), probs = seq(0.05, 0.95, length.out = 30), na.rm=TRUE) # Reduced for speed\n" +
                "c_cand_davies_logit <- unique(pmax(0, pmin(1, c_cand_davies_logit[!is.na(c_cand_davies_logit)])))\n" +
                "if(length(c_cand_davies_logit)==0) c_cand_davies_logit <- seq(0,1,length.out=10)\n" +
                "d_cand_davies_logit <- 1:m_dim_X # m_dim_X is 10 in your example data\n" +
                "\n";

        conn.eval(rCmd);

        rCmd = "cat(\"\\n--- Running Davies-like Test Approximation for Logit Model ---\\n\")\n" +
                "davies_logit_results <- estimate_logit_davies_like_test(\n" +
                "  Y_sample, X_sample, Z_sample,\n" +
                "  c_candidates = c_cand_davies_logit,\n" +
                "  d_candidates = d_cand_davies_logit,\n" +
                "  n_obs = length(Y_sample)\n" +
                ")";
        conn.eval(rCmd);


              /*
            test results by R
            path<-"/home/lmx/MyJava/idea/kggsnv/debug.txt";

            df<-read.table(path,sep = "\t", header=T);
            y<-df$y

            test_result <- chngpt.test(formula.null = y ~ 1, formula.chngpt = ~x, data = df, family = 'binomial', type = 'step', p.val.method = 'MC', verbose = FALSE);
            final_model <- chngptm(formula.1 = y ~ 1, formula.2 = ~x, family = 'binomial', data = df, type = 'step');
            final_model <- chngptm(formula.1 = y ~ z1 + z2 + z3, formula.2 = ~x, family = 'binomial', data = df, type = 'step');

      */
        boolean debug = true;
        if (debug) {
            BufferedWriter debugOut = new BufferedWriter(new FileWriter("debug.txt"));
            debugOut.write("y");
            for (int j = 0; j < geneScores[0].length; j++) {
                debugOut.write("\tx" + j);
            }
            for (int j = 0; j < covariables[0].length; j++) {
                debugOut.write("\tz" + j);
            }
            debugOut.write('\n');
            for (int i = 0; i < phenotypes.length; i++) {
                debugOut.write(String.valueOf(phenotypes[i]));
                for (int j = 0; j < geneScores[i].length; j++) {
                    debugOut.write("\t" + geneScores[i][j]);
                }
                for (int j = 0; j < covariables[i].length; j++) {
                    debugOut.write("\t" + covariables[i][j]);
                }
                debugOut.write('\n');
            }
            debugOut.close();
        }




/*
cat("Sup LRT Statistic:", davies_logit_results$sup_LRT_statistic, "\n")
        cat("Best c (at Sup LRT):", davies_logit_results$best_c, "\n")
        cat("Best d (at Sup LRT):", davies_logit_results$best_d, "\n")
        cat("Nominal p-value at Sup LRT (chi^2_1):", davies_logit_results$nominal_p_value_at_sup_LRT, "\n")
        cat("Approximated V (total variation on sqrt(LRT) scale):", davies_logit_results$V_approx, "\n")
        cat("Davies' Test approximated p-value (upper bound):", davies_logit_results$davies_p_upper_bound, "\n")
 */
        double sup_LRT_statistic = conn.eval("davies_logit_results$sup_LRT_statistic").asDouble();
        double best_c = conn.eval("davies_logit_results$best_c").asDouble();
        double best_d = conn.eval("davies_logit_results$best_d").asDouble();
        double nominal_p_value_at_sup_LRT = conn.eval("davies_logit_results$nominal_p_value_at_sup_LRT").asDouble();
        double V_approx = conn.eval("davies_logit_results$V_approx").asDouble();
        double davies_p_upper_bound = conn.eval("davies_logit_results$davies_p_upper_bound").asDouble();
        // 5. 提取结果
        return new double[]{
                sup_LRT_statistic,
                best_c,
                best_d,
                nominal_p_value_at_sup_LRT,
                V_approx,
                davies_p_upper_bound
        };

    }

    // 构建零模型公式（y ~ z1 + z2 + ...）
    private String buildFormula(int covarCount) {
        if (covarCount == 0) return "y ~ 1";
        StringBuilder sb = new StringBuilder("y ~ ");
        for (int i = 1; i <= covarCount; i++) {
            sb.append("z").append(i);
            if (i < covarCount) sb.append(" + ");
        }
        return sb.toString();
    }

}
