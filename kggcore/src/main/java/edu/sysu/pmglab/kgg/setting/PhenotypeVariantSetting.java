package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;

import java.util.Objects;

/**
 * 用于封装表型模拟相关参数的配置类
 * (qtlPattern, heritability, prevalence, confounding)
 */
public class PhenotypeVariantSetting {

    // 1. 定义字段，并设置默认值
    String qtlPattern;
    double heritability;
    double prevalence;
    double confounding;

    /**
     * 默认构造函数，用于初始化默认值
     */
    public PhenotypeVariantSetting() {
        this.qtlPattern = "50:1&50:2&50:3";
        this.heritability = 0.25;
        this.prevalence = Double.NaN;
        this.confounding = 0.0;
    }

    /**
     * 全参数构造函数，供 Converter 使用
     */
    public PhenotypeVariantSetting(String qtlPattern, double heritability, double prevalence, double confounding) {
        this.qtlPattern = qtlPattern;
        this.heritability = heritability;
        this.prevalence = prevalence;
        this.confounding = confounding;
    }

    // 2. 提供 Getter 方法
    public String getQtlPattern() {
        return qtlPattern;
    }

    public double getHeritability() {
        return heritability;
    }

    public double getPrevalence() {
        return prevalence;
    }

    public double getConfounding() {
        return confounding;
    }

    @Override
    public String toString() {
        return "PhenotypeVariantSetting{" +
                "qtlPattern='" + qtlPattern + '\'' +
                ", heritability=" + heritability +
                ", prevalence=" + prevalence +
                ", confounding=" + confounding +
                '}';
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        PhenotypeVariantSetting that = (PhenotypeVariantSetting) o;
        return Double.compare(that.heritability, heritability) == 0 &&
                Double.compare(that.prevalence, prevalence) == 0 &&
                Double.compare(that.confounding, confounding) == 0 &&
                Objects.equals(qtlPattern, that.qtlPattern);
    }

    @Override
    public int hashCode() {
        return Objects.hash(qtlPattern, heritability, prevalence, confounding);
    }

    // 3. 实现静态内部类 Converter
    public static class Converter implements IDynamicConverter<PhenotypeVariantSetting> {
        @Override
        public PhenotypeVariantSetting convert(String name, ArgumentBinding options) {
            // 定义正确的用法格式，用于错误提示
            String correctFormat = "Argument of " + name + " follows keyword-value format: " +
                    "qtlPattern=<pattern> heritability=<value> prevalence=<value> confounding=<value>";

            // 初始化变量为默认值
            String qtlPattern = "50:1&50:2&50:3";
            double heritability = 0.25;
            double prevalence = 0.01;
            double confounding = 0.0;

            // 从 map 中获取用户提供的参数值并覆盖默认值
            if (options.contains("qtlPattern")) {
                qtlPattern = options.get("qtlPattern");
                if (qtlPattern == null || qtlPattern.trim().isEmpty()) {
                    throw new ParameterException("The value for 'qtlPattern' cannot be empty.");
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
                    String val = options.get("prevalence").trim();
                    if (val.isEmpty()) prevalence = Double.NaN;
                    else prevalence = Double.parseDouble(val);
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'prevalence' is not a valid number. " + correctFormat);
                }
            }

            if (options.contains("confounding")) {
                try {
                    String val = options.get("confounding").trim();
                    if (val.isEmpty()) prevalence = Double.NaN;
                    else confounding = Double.parseDouble(val);
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'confounding' is not a valid number. " + correctFormat);
                }
            }

            // 使用解析后的值创建并返回新的实例
            return new PhenotypeVariantSetting(qtlPattern, heritability, prevalence, confounding);
        }
    }
}