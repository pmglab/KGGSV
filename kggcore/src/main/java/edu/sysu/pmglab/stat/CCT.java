package edu.sysu.pmglab.stat;

import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.gecc.VariantReader;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;

import java.io.BufferedWriter;
import java.io.FileWriter;
import java.io.IOException;
import java.util.Arrays;

public class CCT {
    public CCT() throws IOException {
    }

    public static double calculate(DoubleDList pvals, double[] weights) throws IllegalArgumentException {
        pvals.removeIf(pv -> pv >= 1 || pv <= 0 || Double.isNaN(pv));
        if (pvals.isEmpty()) {
            return Double.NaN;
        }
        double[] array = pvals.toArray();
        return calculate(array, weights);
    }

    public static double calculate(double[] pvals, double[] weights) throws IllegalArgumentException {
        // 检查p值中是否有缺失值
        for (double pval : pvals) {
            if (Double.isNaN(pval)) {
                throw new IllegalArgumentException("Cannot have NAs in the p-values!");
            }
        }

        // 检查p值是否在 [0, 1] 范围内
        for (double pval : pvals) {
            if (pval < 0 || pval > 1) {
                throw new IllegalArgumentException("All p-values must be between 0 and 1!");
            }
        }

        // 检查是否有0或者1的p值
        boolean isZero = false;
        boolean isOne = false;
        for (double pval : pvals) {
            if (pval == 0) {
                isZero = true;
            }
            if (pval == 1) {
                isOne = true;
            }
        }

        if (isZero && isOne) {
            throw new IllegalArgumentException("Cannot have both 0 and 1 p-values!");
        }

        if (isZero) {
            return 0;
        }

        if (isOne) {
           // System.out.println("Warning: There are p-values that are exactly 1!");
            return 1;
        }

        // 如果weights为空，则将其设置为等权重
        if (weights == null) {
            weights = new double[pvals.length];
            Arrays.fill(weights, 1.0 / pvals.length);
        } else if (weights.length != pvals.length) {
            throw new IllegalArgumentException("The length of weights should be the same as that of the p-values!");
        } else {
            for (double weight : weights) {
                if (weight < 0) {
                    throw new IllegalArgumentException("All the weights must be positive!");
                }
            }
            // 正规化权重
            double sumWeights = 0;
            for (double weight : weights) {
                sumWeights += weight;
            }
            for (int i = 0; i < weights.length; i++) {
                weights[i] = weights[i] / sumWeights;
            }
        }

        // 小于1e-16的p值
        boolean[] isSmall = new boolean[pvals.length];
        for (int i = 0; i < pvals.length; i++) {
            isSmall[i] = pvals[i] < 1e-16;
        }

        double cctStat = 0;
        // 处理小p值（小于1e-16）
        for (int i = 0; i < pvals.length; i++) {
            if (isSmall[i]) {
                cctStat += (weights[i] / pvals[i]) / Math.PI;
            } else {
                cctStat += weights[i] * Math.tan((0.5 - pvals[i]) * Math.PI);
            }
        }

        // 如果cctStat很大，进行特殊处理
        if (cctStat > 1e+15) {
            return (1 / cctStat) / Math.PI;
        } else {
            // 使用Cauchy分布的反函数计算p值
            return 1 - CauchyDistribution.cdf(cctStat);
        }
    }

    public static void main(String[] args) throws IOException {
        double[] pvals = {0.05, 0.01, 0.2};
        double[] weights = {0.3, 0.4, 0.3};
        try {
            double result = calculate(pvals, weights);
            System.out.println("Calculated p-value: " + result);
        } catch (IllegalArgumentException e) {
            System.out.println(e.getMessage());
        }
        FisherExact fe = new FisherExact(10000);
        System.out.println(fe.getTwoTailedP(1, 442, 0, 493));
        String path = "/Volumes/SSD/kggsnvTest/association_0219_maf/VariantAssocTask0/variants.annot.hg38.gtb";
        String outputPath = "/Volumes/SSD/kggsnvTest/association_0219_maf/VariantAssocTask0/cct.txt";
        VariantReader reader = new VariantReader(new ECCTable(path));
        BufferedWriter writer = new BufferedWriter(new FileWriter(outputPath));
        Variant var;
        int pos;
        Chromosome chr;
        writer.write("CHR\tBP\tPOS\n");
        while ((var = reader.read())!= null){
            double cct;
            if(Double.isNaN(var.getProperty("Assoc@CCT_P"))){
                continue;
            }else {
                cct = var.getProperty("Assoc@CCT_P");
            }
            chr = var.getChromosome();
            pos = var.getPosition();
//            double cct = var.getProperty("Assoc@CCT_P");
            writer.write((chr.getIndex() + 1) + "\t" + pos + "\t" + String.valueOf(cct)+ "\n");
        }
        writer.close();
    }


}

