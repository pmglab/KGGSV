package edu.sysu.pmglab.stat;

public class CauchyDistribution {

    // 计算 Cauchy 分布的 CDF (累积分布函数)
    public static double cdf(double x) {
        return (1 / Math.PI) * Math.atan(x) + 0.5;
    }

    // 计算 Cauchy 分布的逆CDF
    public static double inverseCDF(double p) {
        return Math.tan(Math.PI * (p - 0.5));
    }

    public static void main(String[] args) {
        double x = 1.0; // 测试点
        double p = 0.95; // 需要找到与此概率对应的x值

        // 计算 Cauchy CDF
        double result = cdf(x);
        System.out.println("CDF(" + x + "): " + result);

        // 计算 Cauchy 的逆 CDF (给定 p 值)
        double invResult = inverseCDF(p);
        System.out.println("Inverse CDF for p = " + p + ": " + invResult);
    }
}
