package edu.sysu.pmglab.analysis;

import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.stat.LogisticRegression;

import java.io.BufferedWriter;
import java.io.FileWriter;

/**
 * 基因水平的关联检验
 */
public class GeneAssocThread implements ITask {
    /**
     * 基因组区间
     */
    GenomeRegion gene;
    int caseEnd;
    int subSize;
    String[] scoreNames;

    public GeneAssocThread(GenomeRegion gene, int caseEnd, int subSize, String[] scoreNames) {
        this.gene = gene;
        this.caseEnd = caseEnd;
        this.subSize = subSize;
        this.scoreNames = scoreNames;
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        int varSize, mutCountGty;

        Variant var;
        IGenotypes genotypes;
        DList<Variant> variants;
        DoubleDList muts = DoubleDList.init();

        double[][] x = new double[subSize][2];
        double[] y = new double[subSize];
        float tmpScore;
        double avgScore;
        int effectNum;


        int countCase = 0, countControl = 0;
        for (int i = 0; i < caseEnd; i++) {
            y[i] = 1;
            x[i][0] = 1;

            variants = gene.getVariants();
            varSize = variants.size();
            muts.clear();
            for (int j = 0; j < varSize; j++) {
                var = variants.get(j);
                genotypes = var.getGenotypes();
                mutCountGty = genotypes.get(i).getAC();
                if (mutCountGty > 0) {
                    avgScore = 0;
                    effectNum = 0;
                    for (String name : scoreNames) {
                        tmpScore = var.getProperty(name);

                        if (!Double.isNaN(tmpScore)) {
                            effectNum++;
                            avgScore += tmpScore;
                        }
                    }

                    if (effectNum > 0) {
                        avgScore /= effectNum;
                        muts.add(avgScore);
                    }
                }
            }
            if (muts.isEmpty()) {
                x[i][1] = 0;
                continue;
            }
            muts.sort();

            countCase++;
            x[i][1] = muts.get(muts.size() - 1);
        }
        if (countCase < 20) {
            return;
        }

        for (int i = caseEnd; i < subSize; i++) {
            y[i] = 0;
            x[i][0] = 1;
            variants = gene.getVariants();
            varSize = variants.size();
            muts.clear();
            for (int j = 0; j < varSize; j++) {
                var = variants.get(j);
                genotypes = var.getGenotypes();
                mutCountGty = genotypes.get(i).getAC();
                if (mutCountGty > 0) {
                    avgScore = 0;
                    effectNum = 0;
                    for (String name : scoreNames) {
                        tmpScore = var.getProperty(name);

                        if (!Double.isNaN(tmpScore)) {
                            effectNum++;
                            avgScore += tmpScore;
                        }
                    }

                    if (effectNum > 0) {
                        avgScore /= effectNum;
                        muts.add(avgScore);
                    }
                }
            }
            if (muts.isEmpty()) {
                x[i][1] = 0;
                continue;
            }
            muts.sort();
            countControl++;

            x[i][1] = muts.get(muts.size() - 1);
        }
        if (countControl < 20) {
            return;
        }
        if (gene.getLabel().equals("HMCN1") && scoreNames[0].equals("dbNSFP@MutationTaster")) {
            BufferedWriter bw = new BufferedWriter(new FileWriter("./test.txt"));
            for (int i = 0; i < subSize; i++) {
                bw.write(String.valueOf(y[i]));
                for (int j = 0; j < x[i].length; j++) {
                    bw.write("\t" + x[i][j]);
                }
                bw.newLine();
            }
            bw.close();
        }
        LogisticRegression lr = new LogisticRegression();
        lr.setX(x);
        lr.setY(y);

        try {
            lr.standardiseIndependent();
            lr.fitLM();
        } catch (IllegalArgumentException ex) {
            return;
        }
        double p = lr.getCoefPValue(1);

        String[] results = new String[8];
        results[0] = gene.getLabel();
        results[1] = String.valueOf(gene.getChromID());
        results[2] = String.valueOf(gene.getStart());
        results[3] = String.valueOf(gene.getEnd());
        results[4] = String.valueOf(gene.getVariants().size());
        results[5] = String.valueOf(lr.getCoef(1));
        results[6] = String.valueOf(lr.getSE()[1]);
        results[7] = String.valueOf(lr.getCoefPValue(1));

        DList<String[]> returns = context.cast(GeneAssocThread.class);
        synchronized (returns) {
            returns.add(results);
        }

        if (p < 1E-2) {
            KggAppRuntime.GlobalLogger.info("Gene: {}\t{}\t{}\t{}\t{}", results[0], p, lr.getCoef(1), lr.getSE()[1], scoreNames[0]);
        } else {
            return;
        }


        return;

    }

//    @Override
//    public ErrorPolicy getErrorPolicy() {
//        return ErrorPolicy.SKIP_TASK;
//    }
}
