package edu.sysu.pmglab.analysis;

import cern.colt.list.DoubleArrayList;
import cern.jet.stat.Probability;
import edu.sysu.pmglab.RuntimeProperty;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.executor.ThreadQueue;
import edu.sysu.pmglab.io.text.TextRecord;
import edu.sysu.pmglab.io.text.writer.TextRecordWriter;
import edu.sysu.pmglab.io.writer.ChannelWriterStream;
import edu.sysu.pmglab.io.writer.GZIPWriterStream;
import edu.sysu.pmglab.io.writer.WriterStream;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.stat.RobustRegression;
import edu.sysu.pmglab.stat.Summary;
import gnu.trove.map.hash.THashMap;
import org.rosuda.REngine.REXPMismatchException;
import org.rosuda.REngine.REngineException;
import org.rosuda.REngine.Rserve.RConnection;
import org.rosuda.REngine.Rserve.RserveException;

import java.io.IOException;
import java.net.InetSocketAddress;
import java.util.Arrays;
import java.util.Comparator;
import java.util.Map;


/**
 * @author jianglin
 */
public class TNBRegressionParamExplorer {


    DList<CalcRegionSet> allRegions;
    DList<String> predictorNames;

    boolean logarithmExplanatoryVar;

    DList<TNBRegressionParamSet> paramSetList;


    double looseFDR = 0.7;
    String rHost;
    int rPort;

    int minSampleSize = 100;
    boolean runStepwise = false;
    int minMutCount = 2;
    //deviance pearson response
    String residualType = "deviance";
    int nThreads;
    //for checking
    IndexableSet<String> geneSymbolMap;
    double caseControlRatio;

    public TNBRegressionParamExplorer(InetSocketAddress rServer, double caseControlRatio) {
        this.rHost = rServer.getHostName();
        this.rPort = rServer.getPort();
        this.caseControlRatio = caseControlRatio;
    }

    public void setGeneSymbolMap(IndexableSet<String> geneSymbolMap) {
        this.geneSymbolMap = geneSymbolMap;
    }

    public int getMinMutCount() {
        return minMutCount;
    }

    public void setMinMutCount(int minMutCount) {
        this.minMutCount = minMutCount;
    }

    public TNBRegressionParamExplorer setLooseFDR(double looseFDR) {
        this.looseFDR = looseFDR;
        return this;
    }

    public TNBRegressionParamExplorer setResidualType(String residualType) {
        this.residualType = residualType;
        return this;
    }

    public TNBRegressionParamExplorer setMinSampleSize(int minSampleSize) {
        this.minSampleSize = minSampleSize;
        return this;
    }

    public TNBRegressionParamExplorer setRunStepwise(boolean runStepwise) {
        this.runStepwise = runStepwise;
        return this;
    }

    public TNBRegressionParamExplorer setDataSet(DList<CalcRegionSet> allRegions, DList<String> scoreHeads) {
        this.allRegions = allRegions;
        this.predictorNames = DList.init();
        String standName;
        for (String item : scoreHeads) {
            standName = item.replaceAll("@", "_");
            standName = standName.replaceAll("-", "_");
            //some names violate the R names definition
            this.predictorNames.add(standName);
        }
        return this;
    }

    public void setParamSetList(DList<TNBRegressionParamSet> paramSetList) {
        this.paramSetList = paramSetList;
    }


    public TNBRegressionParamExplorer setThreads(int nThreads) {
        this.nThreads = RuntimeProperty.verifyThreads(nThreads);
        return this;
    }

    /*
    Obtain the MFLC of regression analysis, the results will be stored in curTNBParam
     */
    public boolean calculatePValuesAndObtainMFLC(RConnection rcon, DList<String> regionLabelTrunc, DList<double[]> scoreListTrunc,
                                                 TNBRegressionParamSet curTNBParam, int threadIdC, boolean subtractCtrlFromCaseCount) throws IOException {

        double scoreBinCut = curTNBParam.scoreBinCut;
        int truncPoint = curTNBParam.truncationPoint;
        int geneSize = allRegions.size();

        boolean cutoffModel = curTNBParam.weightCountAdjustModel == 1; // true: full 0 /cutoff 1
        boolean adjustAF = curTNBParam.adjustAF;
        boolean useControlPredictor = curTNBParam.useControlMutPredictor;
        //I add it later on for testing; usually,use the subtractCtrlFromCaseCount will lead to large variance and insignificant p-values
       // subtractCtrlFromCaseCount=!curTNBParam.useControlMutPredictor;
        double[] scores1, scores2;
        int weightedCaseCount, controlCount;
        double weightedRef;
        double weightedControlCount;
        //some values (e.g., frequency and gene coding length) are missing
        int requiredScoreNum = predictorNames.size();

        boolean hasNA;
        CalcRegionSet gr;
        //Note: It seems takeLog leads to more sensible genes
        boolean takeLog = !adjustAF;
        final double minLogarithm = 1E-8;
        final double scale = 1;
        double regionLen;
        //note according to real data analysis, the predictors are more significant  to NOT take log
        // takeLog = true; will lead to false positive
        takeLog = false;
        for (int i = 0; i < geneSize; i++) {
            gr = allRegions.get(i);
            String name = geneSymbolMap.valueOf(Integer.parseInt(gr.getRegions().get(0).getLabel()));
            if (name.equals("EDNRB")) {
                //RET EDNRB
                int ssssss = 0;
//    if(gr.getRegions().get(0).getType()==4){
//        int sssssss=0;
//
////        geneBroadRegionCodeMap.put(0, "Exons");
////        geneBroadRegionCodeMap.put(1, "UTR5");
////        geneBroadRegionCodeMap.put(2, "UTR3");
////        geneBroadRegionCodeMap.put(3, "Upstream");
////        geneBroadRegionCodeMap.put(4, "Downstream");
////        int intronStartID = 10;
//
//    }
            }

            if (adjustAF) {
                weightedCaseCount = gr.getDiff(-1, cutoffModel);
                if (weightedCaseCount <= minMutCount) continue;
                //This will not work for interaction analyses.
                weightedCaseCount = gr.getDiff(scoreBinCut, cutoffModel);
            } else {
                if (subtractCtrlFromCaseCount) {
                    //for testing
                    boolean prioritizeCase = true;
                    if (prioritizeCase) {
                        weightedCaseCount = gr.getInteractedMutNumCase(-1, cutoffModel);
                        if (weightedCaseCount <= minMutCount) continue;
                        weightedCaseCount = gr.getInteractedMutNumCase(scoreBinCut, cutoffModel);

                        if (!Double.isNaN(caseControlRatio)) {
                            controlCount = gr.getInteractedMutNumControl(scoreBinCut, cutoffModel);
                            weightedCaseCount -= (int) (controlCount * caseControlRatio);
                        }
                    } else {
                        weightedCaseCount = gr.getInteractedMutNumControl(-1, cutoffModel);
                        if (weightedCaseCount <= minMutCount) continue;
                        weightedCaseCount = gr.getInteractedMutNumControl(scoreBinCut, cutoffModel);

                        if (!Double.isNaN(caseControlRatio)) {
                            controlCount = gr.getInteractedMutNumCase(scoreBinCut, cutoffModel);
                            weightedCaseCount -= (int) (controlCount * caseControlRatio);
                        }
                    }
                } else {
                    weightedCaseCount = gr.getInteractedMutNumCase(-1, cutoffModel);
                    if (weightedCaseCount <= minMutCount) continue;
                    //controlCount = gr.getInteractedMutNumControl(scoreBinCut, cutoffModel);
                }
            }

            if (weightedCaseCount <= truncPoint) {
                continue;
            }
            scores1 = gr.getRegionScores();
            if (scores1 == null) {
                continue;
            }
            hasNA = false;
            for (double v : scores1) {
                if (Double.isNaN(v)) {
                    hasNA = true;
                    break;
                }
            }
            if (hasNA) {
                continue;
            }

            if (!adjustAF) {
                if (useControlPredictor) {
                    scores2 = new double[scores1.length + 4];
                } else {
                    //3 additional cells include outcome variable, weightedRef, weightedRef * regionLen
                    scores2 = new double[scores1.length + 3];
                }
                System.arraycopy(scores1, 0, scores2, 1, scores1.length);
                scores2[0] = weightedCaseCount;

                if (takeLog) {
                    //note according to the RUNNER principle it may be more reasonable to NOT take log
                    weightedRef = gr.getMutNumRef(scoreBinCut, cutoffModel);
                    if (weightedRef == 0) {
                        // continue;
                    }
                    weightedRef += minLogarithm;
                    regionLen = scores1[scores1.length - 1] + minLogarithm;
                    weightedRef = Math.log(weightedRef);
                    regionLen = Math.log(regionLen);
                } else {
                    //note according to real data analysis, the predictors are more significant  to NOT take log
                    weightedRef = gr.getMutNumRef(scoreBinCut, cutoffModel) * scale;
                    regionLen = scores1[scores1.length - 1];
                }
                scores2[scores1.length] = regionLen;
                scores2[scores1.length + 1] = weightedRef;
                if (takeLog) {
                    //Strange! The additive (+) will lead to R exception at Error in optim(fn = llfun, gr = grad, par = start, method = method, hessian = hessian,  :
                    //  non-finite value supplied by optim
                    scores2[scores1.length + 2] = weightedRef * regionLen;
                } else {
                    scores2[scores1.length + 2] = weightedRef * regionLen;
                }
                if (useControlPredictor) {
                    //note according to the RUNNER principle it may be more reasonable to NOT take log
                    if (takeLog) {
                        weightedControlCount = gr.getInteractedMutNumControl(scoreBinCut, cutoffModel) + minLogarithm;
                        weightedControlCount = Math.log(weightedControlCount);
                    } else {
                        weightedControlCount = gr.getInteractedMutNumControl(scoreBinCut, cutoffModel) * scale;
                    }
                    scores2[scores2.length - 1] = weightedControlCount;
                }
            } else {
                scores2 = new double[scores1.length + 1];
                System.arraycopy(scores1, 0, scores2, 1, scores1.length);
                scores2[0] = weightedCaseCount;
            }


            if (scores2.length < requiredScoreNum + 1) {
                KggAppRuntime.GlobalLogger.warn("Gene/Region {} has missed scores!", gr.getAllRegionIDsFull());
                continue;
            }

            scoreListTrunc.add(scores2);
            regionLabelTrunc.add(gr.getAllRegionIDsFull());
        }

        if (!adjustAF && !scoreListTrunc.isEmpty()) {
            RobustRegression.INSTANCE.removeOutlierRow(regionLabelTrunc, scoreListTrunc, 1, 1);
        }
        int colNum, sigGeneNum = 0;
        double[] countsMatrix, countsMatrixOrg = null, residueCounter, v;


        if (regionLabelTrunc.size() < minSampleSize) {
            String info = "The number of genes with non-zero mutation counts is  " + regionLabelTrunc.size() + " at truncation point " + truncPoint + ". The analysis of RUNNER is stopped.";
            KggAppRuntime.GlobalLogger.info(info);
            return false;
        }


        double mflc = 1, adjGenePValueCutoff;
        double[] meanSD = new double[2];
        DoubleDList pValues = DoubleDList.init();

        IndexableSet<String> sigGeneSet0 = new LinkedSet<>();
        IndexableSet<String> sigGeneSet1 = new LinkedSet<>();

        DList<double[]> geneScoreListInsig = DList.init();
        geneScoreListInsig.addAll(scoreListTrunc);
        boolean testOutput = false;
        WriterStream fs = null;

        if (testOutput) {
            fs = new WriterStream(new ChannelWriterStream("./test.txt"));
            fs.write("ID\tDepVarScore".getBytes());
            for (String s : predictorNames) {
                fs.write(("\t" + s).getBytes());
            }
            fs.write('\n');
            /*
               dat<-read.table("/Users/jianglin/Downloads/test97.txt", header = TRUE, sep ="\t")
 m1 <- zerotrunc(DepVarScore ~ conservation_priPhCons+conservation_mamPhCons+conservation_verPhCons+conservation_priPhyloP+conservation_mamPhyloP+conservation_verPhyloP+conservation_GerpN+conservation_GerpS+conservation_fitCons_all+ln_RegionLength+ln_RefCount, data = dat, dist="negbin-extended", truncPoint=2)
 rs<-residuals.zerotrunc(m1,truncPoint = 2, type="rqr")
 rs1<-residuals.zerotrunc(m1,truncPoint = 2, type="deviance")
                           */
        }

        try {
            int calculateTime = 0;
            do {
                calculateTime += 1;


//                geneSize = geneScoreListInsig.size();
//                colNum = geneScoreListInsig.get(0).length;
//
//                countsMatrix = new double[geneSize * colNum];
//                for (int j = 0; j < geneSize; j++) {
//                    v = geneScoreListInsig.get(j);
//                    System.arraycopy(v, 0, countsMatrix, j * v.length, v.length);
//                    if (testOutput) {
//                        fs.write(regionLabelTrunc.get(j).getBytes());
//                        fs.write('\t');
//                        fs.write(String.valueOf(v[0]).getBytes());
//                        for (int i = 1; i < v.length; i++) {
//                            fs.write(("\t" + v[i]).getBytes());
//                        }
//                        fs.write('\n');
//                    }
//                }
//                if (testOutput) {
//                    fs.close();
//                }
//                pValues.clear();
//                if (countsMatrixOrg == null) {
//                    countsMatrixOrg = Arrays.copyOf(countsMatrix, countsMatrix.length);
//                }
//                residueCounter = calculateResidueByR(rcon, predictorNames, countsMatrix,
//                        colNum, truncPoint, countsMatrixOrg, threadIdC, meanSD, adjustAF);


                // 内部开关：是否在模型中包含 RegionLength_RefCount 交互项
                // ==========================================================
                boolean useInteractionTerm = false;

                DList<String> activePredictorNames = DList.init();
                int interactionIndex = -1;
                for (int i = 0; i < predictorNames.size(); i++) {
                    String pName = predictorNames.get(i);
                    if (!useInteractionTerm && pName.contains("RegionLength_RefCount")) {
                        interactionIndex = i; // 标记需要拦截的列
                    } else {
                        activePredictorNames.add(pName);
                    }
                }

                geneSize = geneScoreListInsig.size();
                int originalColNum = geneScoreListInsig.get(0).length;

                // 如果开关关闭，特征矩阵列数减 1
                colNum = (interactionIndex != -1) ? originalColNum - 1 : originalColNum;
                countsMatrix = new double[geneSize * colNum];

                for (int j = 0; j < geneSize; j++) {
                    v = geneScoreListInsig.get(j);
                    int destIdx = 0;
                    for (int k = 0; k < originalColNum; k++) {
                        // v[0] 是因变量，v[1] 对应 predictorNames[0]，因此特征实际列索引为 interactionIndex + 1
                        if (interactionIndex != -1 && k == interactionIndex + 1) {
                            continue; // 拦截跳过
                        }
                        countsMatrix[j * colNum + destIdx] = v[k];
                        destIdx++;
                    }
                }

                if (countsMatrixOrg == null) {
                    countsMatrixOrg = Arrays.copyOf(countsMatrix, countsMatrix.length);
                }

                // 注意这里传入的是过滤后的 activePredictorNames
                residueCounter = calculateResidueByR(rcon, activePredictorNames, countsMatrix,
                        colNum, truncPoint, countsMatrixOrg, threadIdC, meanSD, adjustAF);



                if (residueCounter == null) {
                    break;
                }


                int geneNum = residueCounter.length;
                double zSc;
                boolean testOutput1 = false;
                if (testOutput1) {
                    fs = new WriterStream(new GZIPWriterStream("./testp.txt"));
                    fs.write("p\n".getBytes());
            /*
              p<-read.table("/home/lmx/MyJava/idea/kggsnv/test.txt", header = TRUE, sep ="\t")
              library(lattice);
qqmath(~-log10(p$p),
        distribution=function(x){-log10(qunif(1-x))}
);
                                        */
                }
//                if ("rdr".equals(residualType)) {
//                    meanSD[0] = 0;
//                    meanSD[1] = 1;
//                }

                for (double value : residueCounter) {
                    zSc = (value - meanSD[0]) / meanSD[1];
                    //one tailed test
                    if (zSc < 0) {
                        zSc = 1 - Probability.normal(zSc);
                    } else {
                        zSc = Probability.normal(-zSc);
                    }
                    pValues.add(zSc);
                    if (testOutput1) {
                        fs.write((zSc + "\n").getBytes());
                    }
                }
                if (testOutput1) {
                    fs.close();
                }
                pValues.sort();
                adjGenePValueCutoff = Summary.benjaminiHochbergFDR(looseFDR, pValues);
                //adjGenePValueCutoff = looseFDR / pValues.size();
                //adjGenePValueCutoff = adjustAF ? Summary.benjaminiHochbergFDR(looseFDR, pValues) : looseFDR / pValues.size();
                geneScoreListInsig.clear();
                sigGeneSet1.clear();

                for (int i = 0; i < geneNum; i++) {
                    //meanSD[0] can be negative
                    zSc = (residueCounter[i] - meanSD[0]) / meanSD[1];
                    //one tailed test
                    if (zSc < 0) {
                        zSc = 1 - Probability.normal(zSc);
                    } else {
                        zSc = Probability.normal(-zSc);
                    }
                    if (zSc <= adjGenePValueCutoff) {
                        sigGeneSet1.add(regionLabelTrunc.get(i));
                        continue;
                    }
                    geneScoreListInsig.add(scoreListTrunc.get(i));
                }
                // if (sigGeneSet0.equals(sigGeneSet1) || sigGeneSet0.size() >= sigGeneSet1.size())
                if (sigGeneSet0.equals(sigGeneSet1) || calculateTime > 15) {
                    mflc = Summary.MLFC(adjGenePValueCutoff, pValues);
                    //mflc = Summary.caculateInflationFactorDiff(adjGenePValueCutoff, pValues);
                    sigGeneNum = sigGeneSet1.size();
                    break;
                }
                sigGeneSet0.clear();
                sigGeneSet0.addAll(sigGeneSet1);
                // FIXME: NEW: Early stop prevents over fitting
//                if (geneScoreListInsig.size() < minSampleSize || (calculateTime > 10 && adjustAF)) {
//                    //String info = "The non-zero mutation counts of genes is  " + geneScoreListInsig.size() + " at truncation point " + truncPoint + ". The analysis of RUNNER is stopped.";
//                    //LOG.info(info);
//                    break;
//                }

            } while (true);
            // if (mflc < 0.2)
            {
                curTNBParam.MLFC = mflc;
                curTNBParam.sigGeneNum = sigGeneNum;
                curTNBParam.mean = meanSD[0];
                curTNBParam.sd = meanSD[1];
                curTNBParam.cycTime += 1;
            }

//            if (curTNBParam.MLFC >= 1.0 && curTNBParam.cycTime < 3) {// FIXME:LJH_1128
//                regionLabelTrunc = DList.init();
//                scoreListTrunc = DList.init();
//                return calculatePValuesAndObtainMFLC(rcon, regionLabelTrunc, scoreListTrunc, curTNBParam, threadIdC);
//            }

        } catch (Exception e1) {
            KggAppRuntime.GlobalLogger.error("Errors at scoreBinCut {}, truncation point {}!", scoreBinCut, truncPoint);
            e1.printStackTrace();
        }

        geneScoreListInsig.clear();
        return true;
    }

    public DoubleArrayList calculateFinalPValues(TNBRegressionParamSet curTNBParam) throws REngineException, REXPMismatchException {
        DList<String> regionLabelTrunc = DList.init();
        DList<double[]> countScoreListTrunc = DList.init();
        RConnection rcon = null;
        try {
            rcon = new RConnection(rHost, rPort);
            rcon.eval("library(MASS)");
            rcon.eval("set.seed(123456)");
            rcon.eval(TNBRegressionRSource.INSTANCE.sourceCodeR);
            rcon.eval("set.seed(1978)");

            if (curTNBParam.weightCountAdjustModel == 1) {
                curTNBParam.cycTime = 0;
            }

            calculatePValuesAndObtainMFLC(rcon, regionLabelTrunc, countScoreListTrunc, curTNBParam, 1, false);

            String logTxt = rcon.eval("summarySimple.zerotrunc(m1)").asString(); //
            // String logTxt = "AIC: " + rcon.eval("AIC(m1)").asString(); //

            KggAppRuntime.GlobalLogger.info("The zero-truncated negative-binomial regression model fitted for region-based mutation counts regression:\n{}", logTxt);

            StringBuilder sb = new StringBuilder();


//            int geneSize = countScoreListTrunc.size();
//            int colNum = countScoreListTrunc.get(0).length;
//            double[] countsMatrix = new double[geneSize * colNum];
//            for (int j = 0; j < geneSize; j++) {
//                double[] v = countScoreListTrunc.get(j);
//                System.arraycopy(v, 0, countsMatrix, j * v.length, v.length);
//            }
//
//            sb.delete(0, sb.length());
//
//            String strPrefix = "genemutetestF" + (int) (Math.random() * 10000);
//            rcon.assign("valMat", countsMatrix);
//            rcon.voidEval("valMat<-matrix(valMat, nrow=" + geneSize + ", ncol=" + colNum + ", byrow = TRUE)");
//            rcon.voidEval(strPrefix + "<-data.frame(valMat);");
//            // rcon.voidEval("m1 <- zerotrunc(valMat[,1] ~ valMat[,2] + valMat[,3] + valMat[,4] +valMat[,5] +valMat[,6], dist=\"negbin\")");
//            sb.delete(0, sb.length());
//            sb.append("colnames(").append(strPrefix).append(") <- c(\"DepVarScore\"");
//            for (String name : predictorNames) {
//                sb.append(",\"").append(name).append("\"");
//            }
//            sb.append(")");
//            rcon.voidEval(sb.toString());

            // ==========================================================
            // 内部开关：是否在最终模型中包含 RegionLength_RefCount
            // ==========================================================
            boolean useInteractionTerm = false;

            DList<String> activePredictorNames = DList.init();
            int interactionIndex = -1;
            for (int i = 0; i < predictorNames.size(); i++) {
                String pName = predictorNames.get(i);
                if (!useInteractionTerm && pName.contains("RegionLength_RefCount")) {
                    interactionIndex = i;
                } else {
                    activePredictorNames.add(pName);
                }
            }

            int geneSize = countScoreListTrunc.size();
            int originalColNum = countScoreListTrunc.get(0).length;
            int activeColNum = (interactionIndex != -1) ? originalColNum - 1 : originalColNum;

            double[] countsMatrix = new double[geneSize * activeColNum];
            for (int j = 0; j < geneSize; j++) {
                double[] v = countScoreListTrunc.get(j);
                int destIdx = 0;
                for (int k = 0; k < originalColNum; k++) {
                    if (interactionIndex != -1 && k == interactionIndex + 1) {
                        continue; // 拦截交互项
                    }
                    countsMatrix[j * activeColNum + destIdx] = v[k];
                    destIdx++;
                }
            }

            sb.delete(0, sb.length());
            String strPrefix = "genemutetestF" + (int) (Math.random() * 10000);
            rcon.assign("valMat", countsMatrix);
            rcon.voidEval("valMat<-matrix(valMat, nrow=" + geneSize + ", ncol=" + activeColNum + ", byrow = TRUE)");
            rcon.voidEval(strPrefix + "<-data.frame(valMat);");

            sb.delete(0, sb.length());
            sb.append("colnames(").append(strPrefix).append(") <- c(\"DepVarScore\"");
            for (String name : activePredictorNames) { // 使用过滤后的 activePredictorNames
                sb.append(",\"").append(name).append("\"");
            }
            sb.append(")");
            rcon.voidEval(sb.toString());



            sb.delete(0, sb.length());

            //deviance pearson response
            double[] residueCounter = rcon.eval("residuals.zrnbFull(m1, " + strPrefix + ", truncPoint=" + curTNBParam.truncationPoint + ",type = \"" + residualType + "\")").asDoubles();


            int geneNum = residueCounter.length;


            Map<String, Double> regionPValues = new THashMap<>();
            Map<String, double[]> regionScoreMap = new THashMap<>();
            DoubleArrayList pValues = new DoubleArrayList();

            for (int t = 0; t < geneNum; t++) {
                residueCounter[t] = (residueCounter[t] - curTNBParam.mean) / curTNBParam.sd;
                regionPValues.put(regionLabelTrunc.get(t), residueCounter[t]);
                regionScoreMap.put(regionLabelTrunc.get(t), countScoreListTrunc.get(t));
            }
            geneNum = allRegions.size();
            Double zSc;
            Bytes comibinedID;
            for (int t = 0; t < geneNum; t++) {
                CalcRegionSet gr = allRegions.get(t);
                if (!regionScoreMap.containsKey(gr.getAllRegionIDsFull())) {
                    continue;
                }
                gr.setFinalFeatureScore(regionScoreMap.get(gr.getAllRegionIDsFull()));
                comibinedID = new Bytes(gr.getAllRegionIDsFull());
                zSc = regionPValues.get(comibinedID.toString());
                if (zSc == null) {
                    continue;
                }
                gr.z = zSc;
                //one tailed test
                if (zSc < 0) {
                    zSc = 1 - Probability.normal(zSc);
                } else {
                    zSc = Probability.normal(-zSc);
                }
                gr.p = zSc;
                if (Double.isNaN(zSc)) {
                    continue;
                }
                pValues.add(zSc);

            }
            return pValues;
        } catch (IOException e) {
            throw new RuntimeException(e);
        } finally {
            if (rcon != null) {
                rcon.close();
            }
        }

    }

    public void exploreOptimalParameters() {
        DList<TNBRegressionParamSet> taskParamSetList = DList.init();
        taskParamSetList.addAll(paramSetList);
        paramSetList.clear();

        try (ProgressBar bar = new ProgressBar.Builder()
                .setTextRenderer("Truncated negative binomial regression", "sets")
                .setInitialMax(taskParamSetList.size())
                .start()) {
            // 开启 duo 个读取器和写入器
            ThreadQueue threadPool = new ThreadQueue(this.nThreads);

            for (int j = 0; j < taskParamSetList.size(); j++) {
                TNBRegressionParamSet curTNBParam = taskParamSetList.get(j);
                int finalJ = j;
                threadPool.addTask((status, context) -> {
                    DList<String> regionLabelTrunc = DList.init();
                    DList<double[]> scoreListTrunc = DList.init();
                    RConnection rcon = new RConnection(rHost, rPort);
                    try {
                        rcon.eval("library(MASS)");
                        rcon.eval("set.seed(123456)");
                        rcon.eval(TNBRegressionRSource.INSTANCE.sourceCodeR);
                        // System.out.println(TNBRegressionRSource.INSTANCE.sourceCodeR);

                        boolean isComplete = calculatePValuesAndObtainMFLC(rcon, regionLabelTrunc, scoreListTrunc, curTNBParam, finalJ, false);
                        if (isComplete) {
                            synchronized (threadPool) {
                                paramSetList.add(curTNBParam);
                            }
                        }
                        bar.step(1);
                        scoreListTrunc.clear();
                        regionLabelTrunc.clear();
                    } finally {
                        rcon.close();
                    }

                });
            }
            threadPool.close();
           // bar.close();
            // 在 exploreOptimalParameters() 结尾处替换原来的 sort
            // paramSetList.sort(Comparator.comparingDouble(o -> o.MLFC));
// 1. 根据 MLFC 升序排名
            paramSetList.sort(Comparator.comparingDouble(o -> o.MLFC));
            for (int i = 0; i < paramSetList.size(); i++) paramSetList.get(i).rankMLFC = i;

// 2. 根据显著基因数量 (sigGeneNum) 降序排名
            paramSetList.sort((o1, o2) -> Integer.compare(o2.sigGeneNum, o1.sigGeneNum));
            for (int i = 0; i < paramSetList.size(); i++) paramSetList.get(i).rankSigGene = i;
//
//// 3. 根据排名之和 (Rank Sum) 最终排序
            paramSetList.sort((o1, o2) -> {
                // 设定容忍的上限红线，论文中说 0.3 是 high discrepancy
                // 我们设定 0.25 或 0.3 为红线
                boolean o1Valid = Math.abs(o1.MLFC) <= 0.30;
                boolean o2Valid = Math.abs(o2.MLFC) <= 0.30;

                // 1. 如果一个符合红线，一个不符合，优先选符合的
                if (o1Valid && !o2Valid) return -1;
                if (!o1Valid && o2Valid) return 1;

                // 2. 如果两者都符合（或都超标），则使用 Rank Sum 逻辑
                // 计算各自的 Rank Sum (你需要在此之前对它们赋予 rankMLFC 和 rankSigGene)
                int rankSum1 = o1.rankMLFC + o1.rankSigGene;
                int rankSum2 = o2.rankMLFC + o2.rankSigGene;

                if (rankSum1 != rankSum2) {
                    return Integer.compare(rankSum1, rankSum2);
                } else {
                    // 如果 Rank Sum 一样，优先取 MLFC 更小的，保 QQ 图
                    return Double.compare(Math.abs(o1.MLFC), Math.abs(o2.MLFC));
                }
            });
////
////// 日志打印确认
//            KggAppRuntime.GlobalLogger.info("Selected optimal parameter -> MLFC: {}, SigGenes: {}",
//                    paramSetList.get(0).MLFC, paramSetList.get(0).sigGeneNum);
        }
    }


    public double[] calculateResidueByR(RConnection rcon, DList<String> scoreNames, double[] countsMatrix,
                                        int colNum, int trunc, double[] orgCountsMatrix, int threadID, double[] meanSD, boolean adjustAF) throws Exception {
        // FIXME:LJH_1128
        StringBuilder sb = new StringBuilder();
        int geneSize = countsMatrix.length / colNum;
        String strPrefix = "genemutetest" + threadID;
        rcon.assign("valMat", countsMatrix);
        rcon.voidEval("valMat<-matrix(valMat, nrow=" + geneSize + ", ncol=" + colNum + ", byrow = TRUE)");

        rcon.voidEval(strPrefix + "<-data.frame(valMat);");
        // rcon.voidEval("m1 <- zerotrunc(valMat[,1] ~ valMat[,2] + valMat[,3] + valMat[,4] +valMat[,5] +valMat[,6], dist=\"negbin\")");
        sb.delete(0, sb.length());
        DList<String> headers = DList.init();
        sb.append("colnames(").append(strPrefix).append(") <- c(\"DepVarScore\"");
        headers.add("DepVarScore");
        int orgScoreNum = scoreNames.size();
        for (int i = 0; i < orgScoreNum; i++) {
            sb.append(",\"").append(scoreNames.get(i)).append("\"");
            headers.add(scoreNames.get(i));
        }

        sb.append(")");

        // System.out.println(sb);
        rcon.voidEval(sb.toString());
        String dataFrameNames = sb.toString();
        if (logarithmExplanatoryVar) {
            rcon.voidEval(strPrefix + "[" + strPrefix + " <=0] <- 1E-6");
            rcon.voidEval("len<-dim(" + strPrefix + ")[2]");
            rcon.voidEval(strPrefix + "[,seq(2,len)] <- log(" + strPrefix + "[,seq(2,len)])");
            // rcon.voidEval(strPrefix + "[,seq(len,len)] <- log(" + strPrefix + "[,seq(len,len)])");
        }
        sb.delete(0, sb.length());


        //dist = c("poisson", "negbin", "geometric")
        //zerotrunc  dist
        sb.append("m1 <- zerotrunc(DepVarScore ~ ");
        sb.append(scoreNames.get(0));
        for (int i = 1; i < orgScoreNum; i++) {
            sb.append("+").append(scoreNames.get(i));
        }

        //sb.append("m1 <- glm(DepVarScore ~ IndepVar + AvgRegionLen");
        // sb.append(", data = ").append(strPrefix).append(",family=\"poisson\")");
        // sb.append(", data = ").append(strPrefix).append(", dist=\"negbin\")");
        sb.append(", data = ").append(strPrefix).append(", dist=\"negbin-extended\", truncPoint=").append(trunc).append(")");
        double[] residueCounter = null;
        try {
//             System.out.println(sb);
            rcon.voidEval(sb.toString());
            //System.out.println(sb);
            if (runStepwise) {
                if (adjustAF) {
                    rcon.voidEval(" m1 <- stepAIC(m1,direction = \"both\",trace = 0)");
                } else {
                    rcon.voidEval(" m1 <- stepAIC(m1,direction = \"backward\",trace = 0)");
                }
            }
//            String logTxt = rcon.eval("summarySimple.zerotrunc(m1)").asString(); //
//            System.out.println(logTxt);
            // double[] residueCounter = rcon.eval("resid(m1,\"pearson\")").asDoubles();
            // double[] residueCounter = rcon.eval("residuals(m1,type = \"deviance\")").asDoubles();
            if (orgCountsMatrix != null) {
                geneSize = orgCountsMatrix.length / colNum;
                strPrefix = "genemutetest" + threadID;
                rcon.assign("valMat", orgCountsMatrix);
                rcon.voidEval("valMat<-matrix(valMat, nrow=" + geneSize + ", ncol=" + colNum + ", byrow = TRUE)");

                rcon.voidEval(strPrefix + "<-data.frame(valMat);");
                rcon.voidEval(dataFrameNames);

                residueCounter = rcon.eval("residuals.zrnbFull(m1, " + strPrefix + ", truncPoint=" + trunc + ",type = \"" + residualType + "\")").asDoubles();

            }
            // double[] residueCounterTMP = rcon.eval("residuals.zerotrunc(m1,type = \"" + residualType + "\", truncPoint=" + trunc + ")").asDoubles();
//            meanSD[0] = Summary.mean(residueCounterTMP);
//            meanSD[1] = Summary.stddev(residueCounterTMP, meanSD[0]);
//System.out.print(meanSD[0]+"\t"+meanSD[1]);

            // FIXME:LJH_1128
            if ("rqr".equals(residualType)) {
                // 精确概率法不需要，也不能被经验均值和方差标准化
                meanSD[0] = 0.0;
                meanSD[1] = 1.0;
            } else if (adjustAF) {
//                // FIXME: LJH_0115
                double mean = Summary.mean(residueCounter);
                double sd = Summary.sd(residueCounter);
                meanSD[0] = mean;
                meanSD[1] = sd;
            } else {
                double[] residueCounterTMP = rcon.eval("residuals.zerotrunc(m1,type = \"" + residualType + "\", truncPoint=" + trunc + ")").asDoubles();
                double[] weights = new double[residueCounterTMP.length];
                Arrays.fill(weights, Double.NaN);
                boolean success = RobustRegression.INSTANCE.iterativeWeighter(residueCounterTMP, weights, 100);
                if (success) {
                    meanSD[0] = Summary.mean(residueCounterTMP, weights, true);
                    meanSD[1] = Summary.stddev(residueCounterTMP, weights);
                } else {
                    meanSD[0] = Summary.mean(residueCounterTMP);
                    meanSD[1] = Summary.sd(residueCounterTMP);
                }

            }
            // FIXME:LJH_1128
        } catch (RserveException ex) {
            KggAppRuntime.GlobalLogger.error(sb.toString());
            /*
              source('/home/lmx/MyJava/netbeans/kggseq1/plugin/R/negtrunc.R')
              genemutetest2<-read.table("/home/mxli/mxli/MyJava/idea/kggsnv/test.txt", header = TRUE, sep ="\t")
              m1 <- zerotrunc(DepVarScore ~ conservation_priPhCons+conservation_mamPhCons+conservation_verPhCons+conservation_priPhyloP+conservation_mamPhyloP+conservation_verPhyloP+conservation_GerpN+conservation_GerpS+conservation_bStatistic+conservation_fitCons_all+conservation_SiPhy+RegionLength+freq, data = genemutetest2, dist="negbin-extended", truncPoint=2)
                           */
            geneSize = countsMatrix.length / colNum;
            writeTestMatrix(threadID, headers, countsMatrix, geneSize, colNum);
            ex.printStackTrace();
        }
        return residueCounter;
    }

    /**
     * 将矩阵数据写入测试文件
     *
     * @param threadID     线程ID (用于文件名)
     * @param headers      列头列表 (List<String>)
     * @param countsMatrix 数据矩阵 (一维数组模拟二维)
     * @param geneSize     行数 (基因数量)
     * @param colNum       列数 (样本数量)
     * @throws IOException
     */
    private void writeTestMatrix(int threadID, DList<String> headers, double[] countsMatrix,
                                 int geneSize, int colNum) throws IOException {

        String outputPath = "./test" + threadID + ".txt";

        // 1. 维度校验 (防御性编程)
        // 原始代码没有检查 headers 数量和 colNum 是否一致，这容易导致后续逻辑错位
        if (headers.size() != colNum) {
            throw new IllegalArgumentException("Header size (" + headers.size() +
                    ") does not match column number (" + colNum + ")");
        }

        // 2. 初始化 Writer
        // addFields(headers) 会自动处理列头的写入，以 Tab 分割
        try (TextRecordWriter fs = TextRecordWriter.setOutput(outputPath)
                .addFields(headers)
                .instance()) {

            TextRecord buffer = fs.getRecord();

            // 3. 遍历矩阵写入数据
            for (int i = 0; i < geneSize; i++) {
                for (int j = 0; j < colNum; j++) {
                    // 核心逻辑：
                    // 通过 j 获取列名 (headers.get(j))
                    // 通过 i * colNum + j 获取矩阵中的值
                    String colName = headers.get(j);
                    double value = countsMatrix[i * colNum + j];

                    buffer.set(colName, value);
                }
                // 完成一行数据的填充，写入文件
                fs.write(buffer);
            }
        }
        // try-with-resources 自动关闭 fs
    }

}