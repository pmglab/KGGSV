package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;

import java.util.Objects;

/**
 * 用于封装时间相关基因模拟参数的配置类
 * (startAge, endAge, ageInterval, sampleSizePerAge, maxTimeGenes)
 */
public class TimingGeneSetting {

    // 1. 定义字段
    int startAge;
    int endAge;
    double ageInterval;
    int sampleSizePerAge;
    int maxTimeGenes;
    int sampleNum;
    /**
     * 默认构造函数，用于初始化默认值
     */
    public TimingGeneSetting() {
        // 根据 @OptionUsage 的 defaultTo = "0,60,1,10,500" 设置默认值
        this.startAge = 0;
        this.endAge = 60;
        this.ageInterval = 1.0;
        this.sampleSizePerAge = 10;
        this.maxTimeGenes = 500;
        this.sampleNum=1;
    }

    /**
     * 全参数构造函数，供 Converter 使用
     */
    public TimingGeneSetting(int startAge, int endAge, double ageInterval, int sampleSizePerAge, int maxTimeGenes, int sampleNum) {
        this.startAge = startAge;
        this.endAge = endAge;
        this.ageInterval = ageInterval;
        this.sampleSizePerAge = sampleSizePerAge;
        this.maxTimeGenes = maxTimeGenes;
        this.sampleNum=sampleNum;
    }

    // 2. 提供 Getter 方法
    public int getStartAge() { return startAge; }
    public int getEndAge() { return endAge; }
    public double getAgeInterval() { return ageInterval; }
    public int getSampleSizePerAge() { return sampleSizePerAge; }
    public int getMaxTimeGenes() { return maxTimeGenes; }

    public int getSampleNum() {
        return sampleNum;
    }

    @Override
    public String toString() {
        return "TimingGeneSetting{" +
                "startAge=" + startAge +
                ", endAge=" + endAge +
                ", ageInterval=" + ageInterval +
                ", sampleSizePerAge=" + sampleSizePerAge +
                ", maxTimeGenes=" + maxTimeGenes +
                ", sampleNum=" + sampleNum +
                '}';
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        TimingGeneSetting that = (TimingGeneSetting) o;
        return startAge == that.startAge && endAge == that.endAge && Double.compare(that.ageInterval, ageInterval) == 0
                && sampleSizePerAge == that.sampleSizePerAge && maxTimeGenes == that.maxTimeGenes&& sampleNum == that.sampleNum;
    }

    @Override
    public int hashCode() {
        return Objects.hash(startAge, endAge, ageInterval, sampleSizePerAge, maxTimeGenes,sampleNum);
    }

    // 3. 实现静态内部类 Converter
    public static class Converter implements IDynamicConverter<TimingGeneSetting> {
        @Override
        public TimingGeneSetting convert(String name, ArgumentBinding options) {
            String correctFormat = "Argument of " + name + " follows keyword-value format: " +
                    "startAge=<int> endAge=<int> ageInterval=<value> sampleSizePerAge=<int> maxTimeGenes=<int>,sampleNum=<int>";

            // 初始化变量为默认值
            int startAge = 0;
            int endAge = 60;
            double ageInterval = 1.0;
            int sampleSizePerAge = 10;
            int maxTimeGenes = 500;
            int sampleNum=1;

            if (options.contains("startAge")) {
                try {
                    startAge = Integer.parseInt(options.get("startAge"));
                } catch (NumberFormatException e) {
                    throw new ParameterException("The value for 'startAge' is not a valid integer. " + correctFormat);
                }
            }
            if (options.contains("endAge")) {
                try {
                    endAge = Integer.parseInt(options.get("endAge"));
                } catch (NumberFormatException e) {
                    throw new ParameterException("The value for 'endAge' is not a valid integer. " + correctFormat);
                }
            }
            if (options.contains("ageInterval")) {
                try {
                    ageInterval = Double.parseDouble(options.get("ageInterval"));
                } catch (NumberFormatException e) {
                    throw new ParameterException("The value for 'ageInterval' is not a valid number. " + correctFormat);
                }
            }
            if (options.contains("sampleSizePerAge")) {
                try {
                    sampleSizePerAge = Integer.parseInt(options.get("sampleSizePerAge"));
                } catch (NumberFormatException e) {
                    throw new ParameterException("The value for 'sampleSizePerAge' is not a valid integer. " + correctFormat);
                }
            }
            if (options.contains("maxTimingGenes")) {
                try {
                    maxTimeGenes = Integer.parseInt(options.get("maxTimingGenes"));
                } catch (NumberFormatException e) {
                    throw new ParameterException("The value for 'maxTimingGenes' is not a valid integer. " + correctFormat);
                }
            }
            if (options.contains("sampleNum")) {
                try {
                    sampleNum = Integer.parseInt(options.get("sampleNum"));
                } catch (NumberFormatException e) {
                    throw new ParameterException("The value for 'sampleNum' is not a valid integer. " + correctFormat);
                }
            }

            return new TimingGeneSetting(startAge, endAge, ageInterval, sampleSizePerAge, maxTimeGenes,sampleNum);
        }
    }
}