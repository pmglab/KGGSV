package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;

import java.util.Objects;

/**
 * 用于封装表型模拟中因果效应和多效性相关参数的配置类
 * (causalEffect, causalHeritability, pleiotropyIVProportion, pleiotropyHeritability)
 */
public class PhenotypeCausalSetting {

    // 1. 定义字段
    final double causalEffect;
    final double causalHeritability;

    /**
     * (新增) G1 中具有直接多效性效应的方差比例 (对应模型中的 q)
     */
    final double uncorrelatedPleiotropyIVProportion;
    final double correlatedPleiotropyIVProportion;

    /**
     * (新增) 由直接多效性路径解释的 P2 的方差比例 (对应模型中的 h_pleio->2^2)
     */
    final double correlatedPleiotropyHeritability;
    final double uncorrelatedPleiotropyHeritability;

    /**
     * 默认构造函数，用于初始化默认值
     */
    public PhenotypeCausalSetting() {
        // 默认因果效应值
        this.causalEffect = 0.5;
        this.causalHeritability = 0.05;
        // 默认无多效性效应
        this.uncorrelatedPleiotropyIVProportion = 0.0;
        this.correlatedPleiotropyIVProportion = 0;
        this.correlatedPleiotropyHeritability = 0.0;
        this.uncorrelatedPleiotropyHeritability = 0;
    }

    /**
     * 全参数构造函数，供 Converter 使用
     */
    public PhenotypeCausalSetting(double causalEffect, double causalHeritability, double uncorrelatedPleiotropyIVProportion,
                                  double correlatedPleiotropyIVProportion, double correlatedPleiotropyHeritability, double uncorrelatedPleiotropyHeritability) {
        this.causalEffect = causalEffect;
        this.causalHeritability = causalHeritability;
        this.uncorrelatedPleiotropyIVProportion = uncorrelatedPleiotropyIVProportion;
        this.correlatedPleiotropyIVProportion = correlatedPleiotropyIVProportion;
        this.correlatedPleiotropyHeritability = correlatedPleiotropyHeritability;
        this.uncorrelatedPleiotropyHeritability = uncorrelatedPleiotropyHeritability;
    }

    // 2. 提供 Getter 方法
    public double getCausalEffect() {
        return causalEffect;
    }

    public double getCausalHeritability() {
        return causalHeritability;
    }

    public double getUncorrelatedPleiotropyIVProportion() {
        return uncorrelatedPleiotropyIVProportion;
    }

    public double getCorrelatedPleiotropyIVProportion() {
        return correlatedPleiotropyIVProportion;
    }

    public double getCorrelatedPleiotropyHeritability() {
        return correlatedPleiotropyHeritability;
    }

    public double getUncorrelatedPleiotropyHeritability() {
        return uncorrelatedPleiotropyHeritability;
    }

    @Override
    public String toString() {
        return "PhenotypeCausalSetting{" +
                "causalEffect=" + causalEffect +
                ", causalHeritability=" + causalHeritability +
                ", pleiotropyIVProportion=" + uncorrelatedPleiotropyIVProportion +
                ", correlatedPleiotropyIVProportion=" + correlatedPleiotropyIVProportion +
                ", pleiotropyHeritability=" + correlatedPleiotropyHeritability +
                '}';
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        PhenotypeCausalSetting that = (PhenotypeCausalSetting) o;
        return Double.compare(that.causalEffect, causalEffect) == 0 &&
                Double.compare(that.causalHeritability, causalHeritability) == 0 &&
                Double.compare(that.uncorrelatedPleiotropyIVProportion, uncorrelatedPleiotropyIVProportion) == 0 &&
                Double.compare(that.correlatedPleiotropyIVProportion, correlatedPleiotropyIVProportion) == 0 &&
                Double.compare(that.correlatedPleiotropyHeritability, correlatedPleiotropyHeritability) == 0 &&
                Double.compare(that.uncorrelatedPleiotropyHeritability, uncorrelatedPleiotropyHeritability) == 0;
    }

    @Override
    public int hashCode() {
        return Objects.hash(causalEffect, causalHeritability, uncorrelatedPleiotropyIVProportion, correlatedPleiotropyIVProportion, correlatedPleiotropyHeritability);
    }

    // 3. 实现静态内部类 Converter
    public static class Converter implements IDynamicConverter<PhenotypeCausalSetting> {
        @Override
        public PhenotypeCausalSetting convert(String name, ArgumentBinding options) {
            // 定义正确的用法格式，加入新参数
            String correctFormat = "Argument of " + name + " follows keyword-value format: \n" +
                    "    causalEffect=<value>\n" +
                    "    causalHeritability=<value>\n" +
                    "    uncorrelatedPleiotropyIVProportion=<value>\n" +
                    "    correlatedPleiotropyIVProportion=<value>\n" +
                    "    correlatedPleiotropyHeritability=<value>";

            // 初始化变量为默认值
            double causalEffect = 0.5;
            double causalHeritability = 0.05;
            double uncorrelatedPleiotropyIVProportion = 0.0;
            double correlatedPleiotropyIVProportion = 0.0;
            double correlatedPleiotropyHeritability = 0.0;
            double uncorrelatedPleiotropyHeritability = 0.0;

            // --- 解析因果效应参数 ---
            if (options.contains("causalEffect")) {
                try {
                    causalEffect = Double.parseDouble(options.get("causalEffect"));
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'causalEffect' is not a valid number. " + correctFormat);
                }
            }
            if (options.contains("causalHeritability")) {
                try {
                    causalHeritability = Double.parseDouble(options.get("causalHeritability"));
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'causalHeritability' is not a valid number. " + correctFormat);
                }
            }

            // --- 解析多效性参数 ---
            if (options.contains("uncorrelatedPleiotropyIVProportion")) {
                try {
                    uncorrelatedPleiotropyIVProportion = Double.parseDouble(options.get("uncorrelatedPleiotropyIVProportion"));
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'uncorrelatedPleiotropyIVProportion' is not a valid number. " + correctFormat);
                }
            }
            if (options.contains("correlatedPleiotropyIVProportion")) {
                try {

                    correlatedPleiotropyIVProportion = Double.parseDouble(options.get("correlatedPleiotropyIVProportion"));
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'correlatedPleiotropyIVProportion' is not a valid number. " + correctFormat);
                }
            }
            if (options.contains("correlatedPleiotropyHeritability")) {
                try {
                    correlatedPleiotropyHeritability = Double.parseDouble(options.get("correlatedPleiotropyHeritability"));
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'correlatedPleiotropyHeritability' is not a valid number. " + correctFormat);
                }
            }
            if (options.contains("uncorrelatedPleiotropyHeritability")) {
                try {
                    uncorrelatedPleiotropyHeritability = Double.parseDouble(options.get("uncorrelatedPleiotropyHeritability"));
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'uncorrelatedPleiotropyHeritability' is not a valid number. " + correctFormat);
                }
            }


            // --- 参数验证 ---
            // 验证1: 因果效应参数必须成对出现（同为零或同不为零）
            if ((causalEffect == 0 && causalHeritability != 0) || (causalEffect != 0 && causalHeritability == 0)) {
                throw new ParameterException("The values for 'causalEffect' and 'causalHeritability' " +
                        "must be specified together and be either both zero or both non-zero.");
            }
            // 验证2: 多效性参数必须成对出现（同为零或同不为零）
            if ((uncorrelatedPleiotropyIVProportion == 0 && (correlatedPleiotropyHeritability != 0 || uncorrelatedPleiotropyHeritability != 0)) ||
                    (uncorrelatedPleiotropyIVProportion != 0 && (correlatedPleiotropyHeritability == 0 && uncorrelatedPleiotropyHeritability == 0))) {
                throw new ParameterException("The values for 'uncorrelatedPleiotropyIVProportion' and 'correlatedPleiotropyHeritability' or 'uncorrelatedPleiotropyHeritability' " +
                        "must be specified together and be either both zero or both non-zero.");
            }
            // 验证3: 范围检查
            if (uncorrelatedPleiotropyIVProportion < 0 || uncorrelatedPleiotropyIVProportion > 1) {
                throw new ParameterException("The value for 'uncorrelatedPleiotropyIVProportion' must be between 0 and 1.");
            }
            if (correlatedPleiotropyHeritability < 0 || correlatedPleiotropyHeritability > 1) {
                throw new ParameterException("The value for 'correlatedPleiotropyHeritability' must be between 0 and 1.");
            }


            // 使用解析后的值创建并返回新的实例
            return new PhenotypeCausalSetting(causalEffect, causalHeritability, uncorrelatedPleiotropyIVProportion, correlatedPleiotropyIVProportion, correlatedPleiotropyHeritability, uncorrelatedPleiotropyHeritability);
        }
    }
}