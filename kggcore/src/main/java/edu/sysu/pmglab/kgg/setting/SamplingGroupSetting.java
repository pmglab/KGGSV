package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;

import java.util.Objects;

public class SamplingGroupSetting {

    int groupNum;
    float overlapping;

    /**
     * 默认构造函数，用于初始化默认值
     */
    public SamplingGroupSetting() {
        this.groupNum = 1;  // 默认1个组
        this.overlapping = 0.0f;  // 默认不重叠
    }

    /**
     * 全参数构造函数，供 Converter 使用
     */
    public SamplingGroupSetting(int groupNum, float overlapping) {
        this.groupNum = groupNum;
        this.overlapping = overlapping;
    }

    // Getter 方法
    public int getGroupNum() {
        return groupNum;
    }

    public float getOverlapping() {
        return overlapping;
    }

    /**
     * 验证组数是否有效
     */
    public boolean isValidGroupNum() {
        return groupNum > 0;
    }

    /**
     * 验证重叠比例是否在有效范围内
     */
    public boolean isValidOverlapping() {
        return overlapping >= 0.0f && overlapping <= 1.0f;
    }

    @Override
    public String toString() {
        return "SamplingGroupSetting{" +
                "groupNum=" + groupNum +
                ", overlapping=" + overlapping +
                '}';
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        SamplingGroupSetting that = (SamplingGroupSetting) o;
        return groupNum == that.groupNum &&
                Float.compare(that.overlapping, overlapping) == 0;
    }

    @Override
    public int hashCode() {
        return Objects.hash(groupNum, overlapping);
    }

    // Converter 类
    public static class Converter implements IDynamicConverter<SamplingGroupSetting> {
        @Override
        public SamplingGroupSetting convert(String name, ArgumentBinding options) {
            String correctFormat = "Argument of " + name + " follows keyword-value format: " +
                    "groupNum=<int> overlapping=<float>";

            // 初始化变量为默认值
            int groupNum = 1;
            float overlapping = 0.0f;

            // 解析 groupNum
            if (options.contains("groupNum")) {
                try {
                    groupNum = Integer.parseInt(options.get("groupNum"));
                    if (groupNum <= 0) {
                        throw new ParameterException("The value for 'groupNum' must be positive. " + correctFormat);
                    }
                } catch (NumberFormatException e) {
                    throw new ParameterException("The value for 'groupNum' is not a valid integer. " + correctFormat);
                }
            } else {
                throw new ParameterException("Missing required parameter 'groupNum'. " + correctFormat);
            }

            // 解析 overlapping
            if (options.contains("overlapping")) {
                try {
                    overlapping = Float.parseFloat(options.get("overlapping"));
                    if (overlapping < 0.0f || overlapping > 1.0f) {
                        throw new ParameterException("The value for 'overlapping' must be between 0 and 1 (inclusive). " + correctFormat);
                    }
                } catch (NumberFormatException e) {
                    throw new ParameterException("The value for 'overlapping' is not a valid float. " + correctFormat);
                }
            } else {
                throw new ParameterException("Missing required parameter 'overlapping'. " + correctFormat);
            }

            return new SamplingGroupSetting(groupNum, overlapping);
        }
    }
}