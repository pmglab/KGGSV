package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;

import java.util.Objects;

/**
 * 用于封装每个基因的 xQTL 设置的配置类
 * (maxNum, effectScale, heritability)
 */
public class XqtlGeneSetting {

    // 1. 定义字段
    double maxQTLProp;
    double effectScale;
    double heritability;

    /**
     * 默认构造函数，用于初始化默认值
     */
    public XqtlGeneSetting() {
        // 根据 @OptionUsage 的 defaultTo = "5.0,0.5,0.25" 设置默认值
        this.maxQTLProp = 0.1;
        this.effectScale = 0.5;
        this.heritability = 0.25;
    }

    /**
     * 全参数构造函数，供 Converter 使用
     */
    public XqtlGeneSetting(double maxQTLProp, double effectScale, double heritability) {
        this.maxQTLProp = maxQTLProp;
        this.effectScale = effectScale;
        this.heritability = heritability;
    }

    // 2. 提供 Getter 方法
    public double getMaxQTLProportion() {
        return maxQTLProp;
    }

    public double getEffectScale() {
        return effectScale;
    }

    public double getHeritability() {
        return heritability;
    }

    @Override
    public String toString() {
        return "XqtlGeneSetting{" +
                "maxQTLProportion=" + maxQTLProp +
                ", effectScale=" + effectScale +
                ", heritability=" + heritability +
                '}';
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        XqtlGeneSetting that = (XqtlGeneSetting) o;
        return maxQTLProp == that.maxQTLProp &&
                Double.compare(that.effectScale, effectScale) == 0 &&
                Double.compare(that.heritability, heritability) == 0;
    }

    @Override
    public int hashCode() {
        return Objects.hash(maxQTLProp, effectScale, heritability);
    }


    // 3. 实现静态内部类 Converter
    public static class Converter implements IDynamicConverter<XqtlGeneSetting> {
        @Override
        public XqtlGeneSetting convert(String name, ArgumentBinding options) {
            // 定义正确的用法格式，用于错误提示
            String correctFormat = "Argument of " + name + " follows keyword-value format: " +
                    "maxQTLProportion=<percentage> effectScale=<value> heritability=<value>";

            // 初始化变量为默认值
            double maxQTLProportion = 5;
            double effectScale = 0.5;
            double heritability = 0.25;

            // 从 map 中获取用户提供的参数值并覆盖默认值
            if (options.contains("maxQTLProportion")) {
                try {
                    maxQTLProportion = Double.parseDouble(options.get("maxQTLProportion"));
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'maxQTLProportion' is not a valid integer. " + correctFormat);
                }
            }

            if (options.contains("effectScale")) {
                try {
                    if (!options.get("effectScale").trim().isEmpty())
                        effectScale = Double.parseDouble(options.get("effectScale"));
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'effectScale' is not a valid number. " + correctFormat);
                }
            }

            if (options.contains("heritability")) {
                try {
                    heritability = Double.parseDouble(options.get("heritability"));
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'heritability' is not a valid number. " + correctFormat);
                }
            }

            // 使用解析后的值创建并返回新的实例
            return new XqtlGeneSetting(maxQTLProportion, effectScale, heritability);
        }
    }
}