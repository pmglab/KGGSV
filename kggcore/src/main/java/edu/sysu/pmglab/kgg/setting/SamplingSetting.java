package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;

import java.util.Objects;

public class SamplingSetting {

    int sampleSize;
    Float caseProportion; // 使用 Float 包装类，允许为 null

    /**
     * 默认构造函数，用于初始化默认值
     */
    public SamplingSetting() {
        this.sampleSize = 6000;  // 默认总样本量
        this.caseProportion = null; // 默认情况下为数量性状
    }

    /**
     * 全参数构造函数，供 Converter 使用
     */
    public SamplingSetting(int sampleSize, Float caseProportion) {
        this.sampleSize = sampleSize;
        this.caseProportion = caseProportion;
    }

    // Getter 方法
    public int getSampleSize() {
        return sampleSize;
    }

    public Float getCaseProportion() {
        return caseProportion;
    }

    /**
     * 判断是否为二分类性状（病例对照研究）
     */
    public boolean isBinaryTrait() {
        return caseProportion != null;
    }

    /**
     * 判断是否为数量性状
     */
    public boolean isQuantitativeTrait() {
        return caseProportion == null;
    }

    /**
     * 计算病例组样本量（仅适用于二分类性状）
     */
    public Integer getCaseSampleSize() {
        if (caseProportion == null) {
            return 0; // 数量性状没有病例组
        }
        return Math.round(sampleSize * caseProportion);
    }

    /**
     * 计算对照组样本量（仅适用于二分类性状）
     */
    public Integer getControlSampleSize() {
        if (caseProportion == null) {
            return 0; // 数量性状没有对照组
        }
        return sampleSize - getCaseSampleSize();
    }

    @Override
    public String toString() {
        StringBuilder sb = new StringBuilder();
        sb.append("SamplingSetting{")
                .append("sampleSize=").append(sampleSize)
                .append(", caseProportion=").append(caseProportion);

        if (isBinaryTrait()) {
            sb.append(", caseSampleSize=").append(getCaseSampleSize())
                    .append(", controlSampleSize=").append(getControlSampleSize());
        } else {
            sb.append(", traitType=quantitative");
        }
        sb.append('}');
        return sb.toString();
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        SamplingSetting that = (SamplingSetting) o;
        return sampleSize == that.sampleSize &&
                Objects.equals(caseProportion, that.caseProportion);
    }

    @Override
    public int hashCode() {
        return Objects.hash(sampleSize, caseProportion);
    }

    // 更新 Converter 类
    public static class Converter implements IDynamicConverter<SamplingSetting> {
        @Override
        public SamplingSetting convert(String name, ArgumentBinding options) {
            String correctFormat = "Argument of " + name + " follows keyword-value format: " +
                    "sampleSize=<int> [caseProportion=<float>]";

            // 初始化变量为默认值
            int sampleSize = 6000;
            Float caseProportion = null; // 默认为 null，表示数量性状

            // 解析 sampleSize
            if (options.contains("sampleSize")) {
                try {
                    sampleSize = Integer.parseInt(options.get("sampleSize"));
                    if (sampleSize <= 0) {
                        throw new ParameterException("The value for 'sampleSize' must be positive. " + correctFormat);
                    }
                } catch (NumberFormatException e) {
                    throw new ParameterException("The value for 'sampleSize' is not a valid integer. " + correctFormat);
                }
            }

            // 解析 caseProportion（可选参数）
            if (options.contains("caseProportion")) {
                String casePropStr = options.get("caseProportion");
                if (casePropStr != null && !casePropStr.trim().isEmpty()) {
                    try {
                        caseProportion = Float.parseFloat(casePropStr);
                        if (caseProportion <= 0 || caseProportion >= 1) {
                            throw new ParameterException("The value for 'caseProportion' must be between 0 and 1 (exclusive). " + correctFormat);
                        }
                    } catch (NumberFormatException e) {
                        throw new ParameterException("The value for 'caseProportion' is not a valid float. " + correctFormat);
                    }
                }
                // 如果 caseProportion 为空字符串，保持为 null（数量性状）
            }

            return new SamplingSetting(sampleSize, caseProportion);
        }
    }
}