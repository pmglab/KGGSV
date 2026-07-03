package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;

import java.util.Objects;

/**
 * 用于封装时间特异性表达模型参数的配置类
 * (peakTime, scaleWidth, amplitude)
 */
public class TimingGeneModelSetting {

    // 1. 定义字段
    double peakTime;
    double scaleWidth;
    double amplitude;

    /**
     * 默认构造函数，用于初始化默认值
     */
    public TimingGeneModelSetting() {
        // 根据 @OptionUsage 的 defaultTo = "20,20,10" 设置默认值
        this.peakTime = 20.0;
        this.scaleWidth = 20.0;
        this.amplitude = 10.0;
    }

    /**
     * 全参数构造函数，供 Converter 使用
     */
    public TimingGeneModelSetting(double peakTime, double scaleWidth, double amplitude) {
        this.peakTime = peakTime;
        this.scaleWidth = scaleWidth;
        this.amplitude = amplitude;
    }

    // 2. 提供 Getter 方法
    public double getPeakTime() {
        return peakTime;
    }

    public double getScaleWidth() {
        return scaleWidth;
    }

    public double getAmplitude() {
        return amplitude;
    }

    @Override
    public String toString() {
        return "TimingGeneModelSetting{" +
                "peakTime=" + peakTime +
                ", scaleWidth=" + scaleWidth +
                ", amplitude=" + amplitude +
                '}';
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        TimingGeneModelSetting that = (TimingGeneModelSetting) o;
        return Double.compare(that.peakTime, peakTime) == 0 &&
                Double.compare(that.scaleWidth, scaleWidth) == 0 &&
                Double.compare(that.amplitude, amplitude) == 0;
    }

    @Override
    public int hashCode() {
        return Objects.hash(peakTime, scaleWidth, amplitude);
    }

    // 3. 实现静态内部类 Converter
    public static class Converter implements IDynamicConverter<TimingGeneModelSetting> {
        @Override
        public TimingGeneModelSetting convert(String name, ArgumentBinding options) {
            // 定义正确的用法格式，用于错误提示
            String correctFormat = "Argument of " + name + " follows keyword-value format: " +
                    "peakTime=<value> scaleWidth=<value> amplitude=<value>";

            // 初始化变量为默认值
            double peakTime = 20.0;
            double scaleWidth = 20.0;
            double amplitude = 10.0;

            // 从 map 中获取用户提供的参数值并覆盖默认值
            if (options.contains("peakTime")) {
                try {
                    peakTime = Double.parseDouble(options.get("peakTime"));
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'peakTime' is not a valid number. " + correctFormat);
                }
            }

            if (options.contains("scaleWidth")) {
                try {
                    scaleWidth = Double.parseDouble(options.get("scaleWidth"));
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'scaleWidth' is not a valid number. " + correctFormat);
                }
            }

            if (options.contains("amplitude")) {
                try {
                    amplitude = Double.parseDouble(options.get("amplitude"));
                } catch (NumberFormatException | NullPointerException e) {
                    throw new ParameterException("The value for 'amplitude' is not a valid number. " + correctFormat);
                }
            }

            // 使用解析后的值创建并返回新的实例
            return new TimingGeneModelSetting(peakTime, scaleWidth, amplitude);
        }
    }
}