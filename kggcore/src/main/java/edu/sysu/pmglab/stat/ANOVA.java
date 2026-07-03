package edu.sysu.pmglab.stat;

import java.util.ArrayList;

public class ANOVA {
    double[] factor;
    double[] phenotypes;
    double[][] data;
    double ssb;//组间平方和 (SSB)
    double ssw;//组内平方和 (SSW)

    int dfb; // 组间自由度 = 组数 - 1
    int dfw; // 组内自由度 = 总样本数 - 组数
    double msb; // 组间均方
    double msw; // 组内均方
    double fStatistic;
    double pVal;
    public double getPVal(){
        return pVal;
    }
    int minCell;
    public ANOVA(int minCell) {
        this.minCell = minCell;
    }
    public double getFStatistic() {
        return fStatistic;
    }
    public int getDfb() {
        return dfb;
    }

    public int getDfw() {
        return dfw;
    }
    public void setConfig(double[] factor, double[] phenotypes) {
        this.factor = factor;
        this.phenotypes = phenotypes;
    }

    public void calculate() {
        // 直接使用 DList 来管理 AA, Aa, aa 表型的集合
        ArrayList<ArrayList<Double>> phes = new ArrayList<>(3);
        for (int i = 0; i < 3; i++) {
            phes.add(new ArrayList<>());  // 初始化 AA, Aa, aa 对应的表型
        }

        // 将表型数据分配到不同的 DList 中
        for (int i = 0; i < factor.length; i++) {
            if (factor[i] >= 0 && factor[i] <= 2) {  // 确保 factor 中的值是合法的
                phes.get((int) factor[i]).add(phenotypes[i]);
            }
        }

        // 创建一个 flags 数组标记每个类别是否有数据
        boolean[] flags = new boolean[3];
        for (int i = 0; i < 3; i++) {
            flags[i] = !phes.get(i).isEmpty();
        }

        // 计算有数据的组数
        int size = (flags[0] ? 1 : 0) + (flags[1] ? 1 : 0) + (flags[2] ? 1 : 0);

        if (size < 2) {
            pVal = Double.NaN;
            dfw = 0;
            dfb = 0;
            fStatistic = Double.NaN;
        } else {
            // 只保存有效的组数据
            data = new double[size][];
            int index = 0;
            for (int i = 0; i < 3; i++) {
                if (flags[i]) {
                    data[index] = phes.get(i).stream().mapToDouble(Double::doubleValue).toArray();
                    index++;
                }
            }
            performAnova(data);  // 执行 ANOVA 检验
        }
    }


    private double mean(double[] data) {
        double sum = 0;
        for (double num : data) {
            sum += num;
        }
        return sum / data.length;
    }

    // 计算方差
    private double variance(double[] data, double mean) {
        double sum = 0;
        for (double num : data) {
            sum += Math.pow(num - mean, 2);
        }
        return sum / (data.length - 1);
    }

    // 执行 ANOVA
    public void performAnova(double[][] groups) {
        int totalSampleSize = 0;
        double grandMean = 0;
         ssb = 0; // 组间平方和
         ssw = 0; // 组内平方和

        // 计算总样本数
        for (double[] group : groups) {
            totalSampleSize += group.length;
            grandMean += mean(group) * group.length;
        }

        grandMean /= totalSampleSize;

        // 计算组间平方和 (SSB) 和组内平方和 (SSW)
        for (double[] group : groups) {
            double groupMean = mean(group);
            ssb += group.length * Math.pow(groupMean - grandMean, 2);
            if(group.length != 1){
                ssw += variance(group, groupMean) * (group.length - 1);
            }
        }

        // 计算自由度
         dfb = groups.length - 1; // 组间自由度
         dfw = totalSampleSize - groups.length; // 组内自由度

        // 计算均方
         msb = ssb / dfb;
         msw = ssw / dfw;

        // 计算 F 值
        fStatistic = msb / msw;
        pVal = Summary.calculateFPValue(fStatistic, dfb, dfw);

    }

    public static void main(String[] args) {
        double[] factor = new double[]{0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0};
        double[] data = new double[]{2.0, 2.0, 2.0, 2.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0};
        ANOVA anova = new ANOVA(0);
        anova.setConfig(factor,data);
        anova.calculate();
        System.out.println(anova.getPVal());
        System.out.println(anova.getFStatistic());
        System.out.println(anova.getDfb());
        System.out.println(anova.getDfw());
        System.out.println(anova.msb);
        System.out.println(anova.msw);
        System.out.println(anova.ssb);
        System.out.println(anova.ssw);
    }

}
