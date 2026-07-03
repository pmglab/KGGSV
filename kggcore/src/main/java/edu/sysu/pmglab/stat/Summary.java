package edu.sysu.pmglab.stat;

import cern.colt.list.DoubleArrayList;
import cern.jet.stat.Descriptive;
import cern.jet.stat.Gamma;
import cern.jet.stat.Probability;
import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.toolkit.vcf.VCFReader;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.MetricGenotypeParser;

import java.io.IOException;
import java.util.Arrays;

public class Summary {
    public static double[] benjaminiHochbergFDRqValues(double[] sortedP) {
        int m = sortedP.length;
        double[] qValues = new double[m];
        qValues[m - 1] = sortedP[m - 1];
        for (int i = m - 2; i >= 0; i--) {
            double rank = i + 1.0;
            double bhValue = sortedP[i] * m / rank;
            qValues[i] = Math.min(bhValue, qValues[i + 1]);
        }
        for (int i = 0; i < m; i++) {
            if (qValues[i] > 1.0) {
                qValues[i] = 1.0;
            }
        }
        return qValues;
    }

    public static double pValue2ChiSquare(double pValue) {
        pValue = pValue / 2;
        double z = 0;
        if (Double.isNaN(pValue)) {
            return z;
        }
        z = pValue;
        if (z > 0.5) {
            z = 1 - z;
        }
        if (z < 1E-323) {
            z = 1E-323;
        }
        z = Probability.normalInverse(z);
        return z * z;
    }

    public static double adjustPValueByGC(double pValue, double gcValue) {
        pValue = pValue / 2;
        double z = 0;
        if (Double.isNaN(pValue)) {
            return z;
        }
        z = pValue;
        if (z > 0.5) {
            z = 1 - z;
            if (z < 1E-323) {
                z = 1E-323;
            }
            z = Probability.normalInverse(z);
        } else {
            if (z < 1E-323) {
                z = 1E-323;
            }
            z = Probability.normalInverse(z);
        }
        double chi = z * z / gcValue;
        return Probability.chiSquareComplemented(1, chi);
    }

    double mean(DoubleDList vars) {
        double vale = 0;
        int size = vars.size();
        for (int i = 0; i < size; i++) {
            vale += vars.get(i);
        }
        return vale / size;
    }

    double var(DoubleDList vars) {
        double var = 0;
        double mean = mean(vars);
        int size = vars.size();
        for (int i = 0; i < size; i++) {
            double val = vars.get(i) - mean;
            val *= val;
            var += val;
        }
        return var / (size - 1);
    }

    double sd(DoubleDList vars) {
        double var = 0;
        double mean = mean(vars);
        int size = vars.size();
        for (int i = 0; i < size; i++) {
            double val = vars.get(i) - mean;
            val *= val;
            var += val;
        }
        return Math.sqrt(var / (size - 1));
    }

    private static double sum(double[] a) {
        double sum = 0.0;
        for (double v : a) {
            if (!Double.isNaN(v)) {
                sum += v;
            }
        }
        return sum;
    }

    public static void standWeight(double[] weight) {
        double sumW = sum(weight);
        for (int i = 0; i < weight.length; i++) {
            weight[i] = weight[i] / sumW;
        }
    }

    public static double stddev(double[] a, double[] weight) {
        if (a.length == 0) {
            return Double.NaN;
        }

        double avg = mean(a, weight, false);
        double v2 = 0;
        double sum = 0.0;
        for (int i = 0; i < a.length; i++) {
            if (!Double.isNaN(a[i])) {
                v2 += weight[i] * weight[i];
                sum += ((a[i] - avg) * (a[i] - avg) * weight[i]);
            }
        }
        return Math.sqrt(sum / (1 - v2));
    }

    public static double mean(double[] a, double[] weight, boolean standizeWeight) {
        if (a.length == 0) {
            return Double.NaN;
        }
        if (standizeWeight) {
            standWeight(weight);
        }
        double mean = 0;
        for (int i = 0; i < weight.length; i++) {
            if (!Double.isNaN(a[i])) {
                mean += weight[i] * a[i];
            }
        }
        return mean;
    }

    public static double stddevNadw(double[] a, double[] weight) {
        if (a.length == 0) {
            return Double.NaN;
        }
        double[] newW = new double[weight.length];
        System.arraycopy(weight, 0, newW, 0, weight.length);

        double avg = mean(a, newW, true);
        double v2 = 0;
        double sum = 0.0;
        for (int i = 0; i < a.length; i++) {
            v2 += newW[i] * newW[i];
            sum += ((a[i] - avg) * (a[i] - avg) * newW[i]);
        }
        return Math.sqrt(sum / (1 - v2));
    }

    public static double mean(double[] vars) {
        double vale = 0;
        int num = 0;
        for (double var : vars) {
            if (Double.isNaN(var)) {
                continue;
            }
            vale += var;
            num++;
        }
        return vale / num;
    }

    public static double median(double[] data) {
        if (data == null || data.length == 0) {
            throw new IllegalArgumentException("数组不能为空");
        }
        Arrays.sort(data);
        int n = data.length;
        if (n % 2 == 1) {
            return data[n / 2];
        } else {
            return (data[n / 2 - 1] + data[n / 2]) / 2.0;
        }
    }

    public static double mean(float[] vars) {
        double vale = 0;
        int num = 0;
        for (float var : vars) {
            if (Double.isNaN(var)) {
                continue;
            }
            vale += var;
            num++;
        }
        return vale / num;
    }

    public static double var(double[] vars) {
        double var = 0;
        double mean = mean(vars);
        int num = 0;
        for (double v : vars) {
            if (Double.isNaN(v)) {
                continue;
            }
            double delta = v - mean;
            var += delta * delta;
            num++;
        }
        return var / (num - 1);
    }

    public static double sd(double[] vars) {
        double var = 0;
        double mean = mean(vars);
        int size = vars.length;
        for (double v : vars) {
            double delta = v - mean;
            var += delta * delta;
        }
        return Math.sqrt(var / (size - 1));
    }

    public static double stddev(double[] vars, double mean) {
        double var = 0;
        int num = 0;
        for (double v : vars) {
            if (Double.isNaN(v)) {
                continue;
            }
            double delta = v - mean;
            var += delta * delta;
            num++;
        }
        return Math.sqrt(var / (num - 1));
    }

    public static double stddev(float[] vars, double mean) {
        double var = 0;
        int num = 0;
        for (float v : vars) {
            if (Double.isNaN(v)) {
                continue;
            }
            double delta = v - mean;
            var += delta * delta;
            num++;
        }
        return Math.sqrt(var / (num - 1));
    }

    public static double benjaminiHochbergFDR(double fdrThreshold, double[] sp) {
        int ti = sp.length;
        if (ti == 0) {
            return fdrThreshold;
        }
        double[] pv_BH = new double[ti];
        pv_BH[ti - 1] = sp[ti - 1];
        double x;
        for (int i = ti - 2; i >= 0; i--) {
            x = ((double) ti / (double) (i + 1)) * sp[i] < 1 ? ((double) ti / (double) (i + 1)) * sp[i] : 1;
            pv_BH[i] = Math.min(pv_BH[i + 1], x);
        }
        if (pv_BH[0] <= fdrThreshold) {
            for (int i = 1; i < ti; i++) {
                if (pv_BH[i] >= fdrThreshold) {
                    return sp[i - 1];
                }
            }
        }
        return fdrThreshold / ti;
    }

    public static double MLFC(double fdrThreshold, double[] sp) {
        int total = sp.length;
        if (total == 0) {
            return fdrThreshold;
        }
        int start = 0;
        double sum = 0;
        while (!Double.isNaN(sp[start]) && sp[start] <= fdrThreshold) {
            start++;
        }
        double effTotal = total - start;
        int effecNum = 0;
        int stopIndex = (int) (effTotal / 4);
        for (; start < total; start++) {
            if (Double.isNaN(sp[start])) {
                continue;
            }
            double ratio = sp[start] / ((effecNum + 1) / (effTotal + 1));
            sum += Math.abs(Math.log(ratio) / Math.log(2.0));
            effecNum++;
            if (effecNum > stopIndex) {
                break;
            }
        }
        return sum / (effecNum);
    }

//    public static double zScore(final double pValue) {
//        double q = 0;
//        if (Double.isNaN(pValue)) {
//            return q;
//        }
//        q = pValue;
//        if (q > 0.5) {
//            q = 1 - q;
//            if (q < 1E-323) {
//                q = 1E-323;
//            }
//            q = Probability.normalInverse(q);
//            return -q;
//        } else {
//            if (q < 1E-323) {
//                q = 1E-323;
//            }
//            q = Probability.normalInverse(q);
//            return q;
//        }
//    }

    public static double zScore(double pValue) {
        //make the reverse is consistent
        pValue = pValue / 2;
        double z = 0;
        // assume they are two-tailed I2-values
        if (Double.isNaN(pValue)) {
            return z;
        }
        z = pValue;
        //the Probability.normalInverse could handle 1E-323 but cannot handle 1-(1E-323)
        if (z > 0.5) {
            z = 1 - z;
            if (z < 1E-323) {
                z = 1E-323;
            }
            z = Probability.normalInverse(z);
            return -z;

        } else {
            if (z < 1E-323) {
                z = 1E-323;
            }
            z = Probability.normalInverse(z);
            return z;
        }
    }


    public static double caculateInflationFactorDiff(double fdrThreshold, DoubleDList pvalues) {
        int start = 0;
        while (!Double.isNaN(pvalues.get(start)) && pvalues.get(start) <= fdrThreshold) {
            start++;
        }
        DoubleArrayList tmp = new DoubleArrayList(pvalues.size() - start);
        int size = pvalues.size();
        for (int i = start; i < size; i++) {
            double chiSquare = Summary.zScore(pvalues.get(i) / 2);
            chiSquare = chiSquare * chiSquare;
            tmp.add(chiSquare);
        }
        tmp.quickSort();
        double quant = 0.75;
        double median = Descriptive.quantile(tmp, quant);
        tmp.clear();
        return Math.abs(median - 1);
    }

    public static double MLFC(double fdrThreshold, DoubleDList sp) {
        int total = sp.size();
        if (total == 0) {
            return fdrThreshold;
        }
        int start = 0;
        double sum = 0;
        while (!Double.isNaN(sp.get(start)) && sp.get(start) <= fdrThreshold) {
            start++;
        }

        double effTotal = total - start;
        int effecNum = 0;
        int stopIndex = (int) (effTotal / 4);
        for (; start < total; start++) {
            if (Double.isNaN(sp.get(start))) {
                continue;
            }
            double ratio = sp.get(start) / ((effecNum + 1) / (effTotal + 1));
            sum += Math.abs(Math.log(ratio) / Math.log(2.0));
            effecNum++;
            if (effecNum > stopIndex) {
                break;
            }
        }
        return sum / (effecNum);
    }

    public static double benjaminiHochbergFDR(double fdrThreshold, DoubleDList sp) {
        int ti = sp.size();
        if (ti == 0) {
            return fdrThreshold;
        }
        double[] pv_BH = new double[ti];
        pv_BH[ti - 1] = sp.get(ti - 1);
        double x;
        for (int i = ti - 2; i >= 0; i--) {
            x = ((double) ti / (double) (i + 1)) * sp.get(i) < 1 ? ((double) ti / (double) (i + 1)) * sp.get(i) : 1;
            pv_BH[i] = Math.min(pv_BH[i + 1], x);
        }
        if (pv_BH[0] <= fdrThreshold) {
            for (int i = 1; i < ti; i++) {
                if (pv_BH[i] >= fdrThreshold) {
                    return sp.get(i - 1);
                }
            }
        }
        return fdrThreshold / ti;
    }

    public static double benjaminiHochbergFDR(double fdrThreshold, DoubleArrayList sp, DoubleArrayList adjustedP) {
        int ti = sp.size();
        if (ti == 0) {
            return fdrThreshold;
        }
        adjustedP.setSize(ti);
        double[] pv_BH = new double[ti];
        double t = ti;
        pv_BH[ti - 1] = sp.getQuick(ti - 1);
        adjustedP.setQuick(ti - 1, pv_BH[ti - 1]);
        double x;
        for (int i = ti - 2; i >= 0; i--) {
            x = (t / (double) (i + 1)) * sp.getQuick(i) < 1 ? (t / (double) (i + 1)) * sp.getQuick(i) : 1;
            pv_BH[i] = Math.min(pv_BH[i + 1], x);
            adjustedP.setQuick(i, pv_BH[i]);
        }
        if (pv_BH[0] <= fdrThreshold) {
            for (int i = 1; i < ti; i++) {
                if (pv_BH[i] >= fdrThreshold) {
                    return sp.getQuick(i - 1);
                }
            }
        }
        return fdrThreshold / ti;
    }

    public static double benjaminiHochbergFDR(double fdrThreshold, DoubleDList sp, DoubleDList adjustedP) {
        int ti = sp.size();
        if (ti == 0) {
            return fdrThreshold;
        }
        double[] pv_BH = new double[ti];
        double t = (double) ti;
        pv_BH[ti - 1] = sp.get(ti - 1);
        adjustedP.set(ti - 1, pv_BH[ti - 1]);
        double x;
        for (int i = ti - 2; i >= 0; i--) {
            x = (t / (double) (i + 1)) * sp.get(i) < 1 ? (t / (double) (i + 1)) * sp.get(i) : 1;
            pv_BH[i] = Math.min(pv_BH[i + 1], x);
            adjustedP.set(i, pv_BH[i]);
        }
        if (pv_BH[0] <= fdrThreshold) {
            for (int i = 1; i < ti; i++) {
                if (pv_BH[i] >= fdrThreshold) {
                    return sp.get(i - 1);
                }
            }
        }
        return fdrThreshold / ti;
    }

    public static double calculateFPValue(double F, int d1, int d2) {
        double v = (d1 * F) / (d1 * F + d2);
        double a = d1 / 2.0;
        double b = d2 / 2.0;
        double cumulativeProbability = Gamma.incompleteBeta(a, b, v);
        return 1.0 - cumulativeProbability;
    }

    /** PLINK-style BH threshold; alias kept for parity with legacy {@code benjaminiHochbergFDRqValues}. */
    public static double benjaminiHochbergFDRqValues(double fdrThreshold, DoubleDList sp) {
        return benjaminiHochbergFDR(fdrThreshold, sp);
    }

    /** PLINK-style BH threshold on a sorted p-value array. */
    public static double benjaminiHochbergFDRqValues(double fdrThreshold, double[] sp) {
        int ti = sp.length;
        if (ti == 0) {
            return fdrThreshold;
        }
        double[] pv_BH = new double[ti];
        pv_BH[ti - 1] = sp[ti - 1];
        double x;
        for (int i = ti - 2; i >= 0; i--) {
            x = ((double) ti / (double) (i + 1)) * sp[i] < 1 ? ((double) ti / (double) (i + 1)) * sp[i] : 1;
            pv_BH[i] = Math.min(pv_BH[i + 1], x);
        }
        if (pv_BH[0] <= fdrThreshold) {
            for (int i = 1; i < ti; i++) {
                if (pv_BH[i] >= fdrThreshold) {
                    return sp[i - 1];
                }
            }
        }
        return fdrThreshold / ti;
    }

    /**
     * Benjamini–Yekutieli FDR threshold on sorted p-values (legacy kggsum behaviour).
     *
     * @param alpha   desired FDR level (e.g. 0.05)
     * @param sortedP ascending sorted raw p-values
     */
    public static double benjaminiYekutieliFDR(double alpha, double[] sortedP) {
        int m = sortedP.length;
        if (m == 0) {
            return 1;
        }
        double c_m = 0.0;
        for (int i = 1; i <= m; i++) {
            c_m += 1.0 / i;
        }
        int k = 0;
        int i = 1;
        for (; i <= m; i++) {
            double threshold = (i * alpha) / (m * c_m);
            if (sortedP[i - 1] <= threshold) {
                k = i;
            } else {
                break;
            }
        }
        if (k == 0) {
            return alpha / (m * c_m);
        }
        return sortedP[i - 1];
    }

}
