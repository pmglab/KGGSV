package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;

import java.util.Objects;

/**
 * 用于封装基因对表型变异贡献的配置类
 * (maxDriverNum, heritability, prevalence)
 */
public class PhenotypeGeneSetting {

    // 1. 定义字段
    int maxDrivers;
    double heritability;
    double prevalence;

    /**
     * 默认构造函数，用于初始化默认值
     */
    public PhenotypeGeneSetting() {
        // 根据 @OptionUsage 的 defaultTo = "200,0.15,0.01" 设置默认值
        this.maxDrivers = 200;
        this.heritability = 0.15;
        this.prevalence = Double.NaN;
    }

    /**
     * 全参数构造函数，供 Converter 使用
     */
    public PhenotypeGeneSetting(int maxDrivers, double heritability, double prevalence) {
        this.maxDrivers = maxDrivers;
        this.heritability = heritability;
        this.prevalence = prevalence;
    }

    // 2. 提供 Getter 方法
    public int getMaxDrivers() {
        return maxDrivers;
    }

    public double getHeritability() {
        return heritability;
    }

    public double getPrevalence() {
        return prevalence;
    }

    @Override
    public String toString() {
        return "PhenotypeGeneSetting{" +
                "maxDriverNum=" + maxDrivers +
                ", heritability=" + heritability +
                ", prevalence=" + prevalence +
                '}';
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        PhenotypeGeneSetting that = (PhenotypeGeneSetting) o;
        return maxDrivers == that.maxDrivers &&
                Double.compare(that.heritability, heritability) == 0 &&
                Double.compare(that.prevalence, prevalence) == 0;
    }

    @Override
    public int hashCode() {
        return Objects.hash(maxDrivers, heritability, prevalence);
    }

    // 3. 实现静态内部类 Converter
    public static class Converter implements IDynamicConverter<PhenotypeGeneSetting> {
        @Override
        public PhenotypeGeneSetting convert(String name, ArgumentBinding options) {
            // 定义正确的用法格式，用于错误提示
            String correctFormat = "Argument of " + name + " follows keyword-value format: " +
                    "maxDriverNum=<integer> heritability=<value> prevalence=<value>";

            // 初始化变量为默认值
            int maxDrivers = 200;
            double heritability = 0.15;
            double prevalence = 0.01;

            // 从 map 中获取用户提供的参数值并覆盖默认值
            if (options.contains("maxDriverNum")) {
                try {
                    maxDrivers = Integer.parseInt(options.get("maxDriverNum"));
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'maxDriverNum' is not a valid integer. " + correctFormat);
                }
            }

            if (options.contains("heritability")) {
                try {
                    heritability = Double.parseDouble(options.get("heritability"));
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'heritability' is not a valid number. " + correctFormat);
                }
            }

            if (options.contains("prevalence")) {
                try {
                    String valS = options.get("prevalence").trim();
                    if (valS.equals("NaN") || valS.isEmpty()) {
                        prevalence = Double.NaN;
                    } else prevalence = Double.parseDouble(valS);
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'prevalence' is not a valid number. " + correctFormat);
                }
            }

            // 使用解析后的值创建并返回新的实例
            return new PhenotypeGeneSetting(maxDrivers, heritability, prevalence);
        }
    }
}