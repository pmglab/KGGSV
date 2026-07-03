package edu.sysu.pmglab.analysis;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.ThreadQueue;
import edu.sysu.pmglab.io.writer.ChannelWriterStream;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.stat.LogisticRegression;
import org.rosuda.REngine.REXPMismatchException;
import org.rosuda.REngine.REngineException;
import org.rosuda.REngine.Rserve.RConnection;
import org.rosuda.REngine.Rserve.RserveException;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import java.io.BufferedWriter;
import java.io.File;
import java.io.FileWriter;
import java.net.InetSocketAddress;
import java.util.Arrays;
import java.util.Comparator;
import java.util.concurrent.ConcurrentLinkedQueue;

public class GeneNetworkExplorer {
    private final Logger logger = LoggerFactory.getLogger("Gene Network Explorer");
    String rHost;
    int rPort;
    /**
     * 突变计数字段
     */
    String mutationCountField;

    /**
     * 突变评分计数字段
     */
    String mutationScoreCountField;

    public GeneNetworkExplorer(InetSocketAddress address) {
        this.rHost = address.getHostName();
        this.rPort = address.getPort();
    }

    public static void main(String[] args) {
        GeneNetworkExplorer explorer = new GeneNetworkExplorer(null);
        String inputFilePath = "/media/mxli/data2/java/kggsnv/resources/module.txt.gz";
        String outputFilePath = "/media/mxli/data2/java/kggsnv/resources/module.mat";
        //explorer.convertNetworkModuleFile(inputFilePath, outputFilePath);
        // explorer.loadNetworkModules(outputFilePath);
    }


    public void compareMutationFreq(DList<CalcRegionSet> regions, File outputFile, int threadNum, IndexableSet<String> geneSymbolMap) throws Exception {
        final IntDList caseIDsInGTB = IntDList.init();
        final IntDList controlIDsInGTB = IntDList.init();
        int subjectNum = GlobalPedIndividuals.size();
        double[] phenotypes = new double[subjectNum];
        boolean addIntercept = false;
        double[][] covariables = new double[phenotypes.length][];
        double[] vars;
        boolean isBinaryPhenotype = GlobalPedIndividuals.isBinaryPhenotypes(0);
        IndexableSet<Double> labels = new LinkedSet<>();
        if (isBinaryPhenotype) {
            for (int i = 0; i < subjectNum; i++) {
                double phenotype = GlobalPedIndividuals.get(i, "phenotypes");
                labels.add(phenotype);
            }
            DList<Double> labelsSorted = DList.init();
            for (int i = 0; i < labels.size(); i++) {
                labelsSorted.add(labels.valueOf(i));
            }
            labelsSorted.sort(Comparator.comparingDouble(aDouble -> aDouble));
            labels.clear();
            //to keep the case control order; usually the smaller one is control
            for (int i = 0; i < labelsSorted.size(); i++) {
                labels.add(labelsSorted.get(i));
            }
            labelsSorted.clear();
        }
        IndexableSet<String> subjectIDs = new LinkedSet<>();
        for (int i = 0; i < subjectNum; i++) {
            double phenotype = GlobalPedIndividuals.get(i, "phenotypes");

            if (isBinaryPhenotype) {
                phenotypes[i] = labels.indexOf(phenotype);
                switch ((int) phenotypes[i]) {
                    case 0:
                        controlIDsInGTB.add(i);
                        break;
                    case 1:
                        caseIDsInGTB.add(i);
                        break;
                    default:
                        break;
                }
            } else {
                phenotypes[i] = phenotype;
            }

            vars = GlobalPedIndividuals.get(i, "covarTraits");
            covariables[i] = Arrays.copyOf(vars, vars.length);

        }
        IntDList caseControlSubjectIDSet = IntDList.init(caseIDsInGTB.size() + controlIDsInGTB.size());
        caseControlSubjectIDSet.addAll(caseIDsInGTB);
        caseControlSubjectIDSet.addAll(controlIDsInGTB);
        logger.info("Compare mutations in gene sets ...");


        ConcurrentLinkedQueue<Bytes[]> geneSetAssocResults = new ConcurrentLinkedQueue<>();
        geneSetAssocResults.add(new Bytes[]{new Bytes("SetName"), new Bytes("URL"),
                new Bytes("Estimate"), new Bytes("SE"), new Bytes("Z"), new Bytes("P"), new Bytes("P_permutation"), new Bytes("CutoffScore"), new Bytes("CutoffGeneNum"), new Bytes("Genes")});

        ProgressBar bar = new ProgressBar.Builder()
                .setTextRenderer("Gene-set based association analyses", "sets")
                .setInitialMax(regions.size())
                .start();

        ThreadQueue threadPool = new ThreadQueue(threadNum);

        int count = 0;
        for (CalcRegionSet geneSet : regions) {
            if (geneSet.regions.size() > 200) {
                bar.step(1);
                continue;
                // break;
            }

            CalculateEffectThresholdThread task = new CalculateEffectThresholdThread(rHost, rPort, phenotypes, covariables,
                    geneSetAssocResults, subjectNum, isBinaryPhenotype, geneSymbolMap, bar);
            task.updateGeneSet(geneSet);
            threadPool.addTask(task);
            count++;
        }
        threadPool.close();

        bar.close();

        ChannelWriterStream writer = new ChannelWriterStream(outputFile);
        // fs.write(new BytesArray(geneSetAssocResults.toArray()).join("\t"));
        for (Bytes[] graphResult : geneSetAssocResults) {
            if (graphResult == null) {
                continue;
            }
            for (Bytes byteCode : graphResult) {
                writer.write(byteCode);
                writer.write('\t');
            }
            writer.write('\n');
        }
        writer.close();
        logger.info("The gene set association p values are saved in {}", outputFile.getCanonicalPath());
    }


    private double[] calculateEffectLogistic(double[] phenotypes, double[][] covariables) throws Exception {
        LogisticRegression lr = new LogisticRegression();
        lr.setX(covariables);
        lr.setY(phenotypes);
        try {
            lr.fitLM();
        } catch (IllegalArgumentException ex) {
            return null;
        }
        double p = lr.getCoefPValue(1);
        double[] res = new double[]{p, lr.getCoef(1), lr.getSE()[1]};
        return res;

    }


    public static double[] calculateEffectThreshold(RConnection conn, double[] phenotypes, double[][] covariables, String cutoffType) throws Exception {
        try {
            int m = covariables[0].length;
            if (m == 0) {
                throw new IllegalArgumentException("Invalid input dimensions");
            }


            buildCovariablesDataFrame(conn, covariables); // 构建协变量数据框
              /*
            test results by R
            path<-"/home/lmx/MyJava/idea/kggsnv/debug.txt";

            df<-read.table(path,sep = "\t", header=T);
            y<-df$y

            test_result <- chngpt.test(formula.null = y ~ 1, formula.chngpt = ~x, data = df, family = 'binomial', type = 'step', p.val.method = 'MC', verbose = FALSE);
            final_model <- chngptm(formula.1 = y ~ 1, formula.2 = ~x, family = 'binomial', data = df, type = 'step');
             final_model <- chngptm(formula.1 = y ~ z1 + z2 + z3, formula.2 = ~x, family = 'binomial', data = df, type = 'step');

      */
            boolean debug = false;
            if (debug) {
                BufferedWriter debugOut = new BufferedWriter(new FileWriter("debug.txt"));
                debugOut.write("y\tx");
                for (int j = 1; j < covariables[0].length; j++) {
                    debugOut.write("\tz" + j);
                }
                debugOut.write('\n');
                for (int i = 0; i < phenotypes.length; i++) {
                    debugOut.write(String.valueOf(phenotypes[i]));
                    for (int j = 0; j < covariables[i].length; j++) {
                        debugOut.write("\t" + covariables[i][j]);
                    }
                    debugOut.write('\n');
                }
                debugOut.close();
            }
            // 4. 执行阈值回归分析
            String formulaNull = buildFormula(m - 1); // 零模型公式
            String cmd = String.format(
                    "test_result <- chngpt.test(formula.null = %s, formula.chngpt = ~x, data = df, family = 'binomial', type = '" + cutoffType + "', p.val.method = 'MC', verbose = FALSE); " +
                            "final_model <- chngptm(formula.1 = %s, formula.2 = ~x, family = 'binomial', data = df, type = '" + cutoffType + "'); " +
                            "summ <- summary(final_model); " +
                            "threshold <- test_result$chngpt; " +
                            "threshold_p <- test_result$p.value; " +
                            "m <- dim(summ$coefficients)[1]; " +
                            "if(dim(summ$coefficients)[2]>1) { " +
                            "effect_size <- summ$coefficients[m,1]; " +
                            "effect_se <- summ$coefficients[m,2]; " +
                            "effect_p <- summ$coefficients[m,3]; " +
                            "} else { " +
                            "effect_size <- summ$coefficients[m]; " +
                            "effect_se <- NA; " +
                            "effect_p <- NA; " +
                            "}",
                    formulaNull, formulaNull
            );
            conn.eval(cmd);

            // 5. 提取结果
            return new double[]{
                    conn.eval("threshold").asDouble(),
                    conn.eval("threshold_p").asDouble(),
                    conn.eval("effect_size").asDouble(),
                    conn.eval("effect_se").asDouble(),
                    conn.eval("effect_p").asDouble()
            };

        } catch (RserveException | REXPMismatchException e) {
            e.printStackTrace();
            return null;
        } catch (REngineException e) {
            e.printStackTrace();
            throw new RuntimeException(e);
        }
    }

    // 构建协变量数据框（第一列为x，其他为z1,z2...）
    private static void buildCovariablesDataFrame(RConnection conn, double[][] covariables)
            throws REngineException {

        int n = covariables.length;
        int m = covariables[0].length;

        // 添加阈值变量x
        double[] x = new double[n];
        for (int i = 0; i < n; i++) x[i] = covariables[i][0];
        conn.assign("x", x);

        // 添加其他协变量
        StringBuilder dfBuilder = new StringBuilder("df <- data.frame(x = x");
        for (int j = 1; j < m; j++) {
            double[] z = new double[n];
            for (int i = 0; i < n; i++) z[i] = covariables[i][j];
            String varName = "z" + j;
            conn.assign(varName, z);
            dfBuilder.append(", ").append(varName).append(" = ").append(varName);
        }
        dfBuilder.append(")");
        conn.eval(dfBuilder.toString());
    }

    // 构建零模型公式（y ~ z1 + z2 + ...）
    private static String buildFormula(int covarCount) {
        if (covarCount == 0) return "y ~ 1";
        StringBuilder sb = new StringBuilder("y ~ ");
        for (int i = 1; i <= covarCount; i++) {
            sb.append("z").append(i);
            if (i < covarCount) sb.append(" + ");
        }
        return sb.toString();
    }

}
