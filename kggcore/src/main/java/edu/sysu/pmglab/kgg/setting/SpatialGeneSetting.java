package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;

import java.util.Objects;

/**
 * 用于封装空间基因表达模拟参数的配置类
 * (chipSize, hotLocations, maxHotExpressionGeneNum, dropoutRate, numChips)
 */
public class SpatialGeneSetting {

    // 1. 定义字段
    int chipSize;
    String hotLocations;
    int maxHotExpressionGenes;
    double dropoutRate;
    int numChips;
    double baselineExpression;

    /**
     * 默认构造函数，用于初始化默认值
     */
    public SpatialGeneSetting() {
        // 根据 @OptionUsage 的 defaultTo = "100,50:50,10:50,500,0.5,10" 设置默认值
        this.chipSize = 100;
        this.hotLocations = "50:50,10:50";
        this.maxHotExpressionGenes = 500;
        this.dropoutRate = 0.5;
        this.numChips = 10;
        this.baselineExpression = 1.0;
    }

    public double getBaselineExpression() {
        return baselineExpression;
    }

    /**
     * 全参数构造函数，供 Converter 使用
     */
    public SpatialGeneSetting(int chipSize, String hotLocations, int maxHotExpressionGenes, double dropoutRate, double baselineExpression, int numChips) {
        this.chipSize = chipSize;
        this.hotLocations = hotLocations;
        this.maxHotExpressionGenes = maxHotExpressionGenes;
        this.dropoutRate = dropoutRate;
        this.numChips = numChips;
        this.baselineExpression = baselineExpression;
    }

    // 2. 提供 Getter 方法
    public int getChipSize() {
        return chipSize;
    }

    public String getHotLocations() {
        return hotLocations;
    }

    public int getMaxHotExpressionGenes() {
        return maxHotExpressionGenes;
    }

    public double getDropoutRate() {
        return dropoutRate;
    }

    public int getNumChips() {
        return numChips;
    }

    @Override
    public String toString() {
        return "SpatialGeneSetting{" +
                "chipSize=" + chipSize +
                ", hotLocations='" + hotLocations + '\'' +
                ", maxHotExpressionGeneNum=" + maxHotExpressionGenes +
                ", dropoutRate=" + dropoutRate +
                ", meanExpression=" + baselineExpression +
                ", chipNum=" + numChips +
                '}';
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        SpatialGeneSetting that = (SpatialGeneSetting) o;
        return chipSize == that.chipSize && maxHotExpressionGenes == that.maxHotExpressionGenes
                && Double.compare(that.dropoutRate, dropoutRate) == 0 && Double.compare(that.baselineExpression, baselineExpression) == 0 && numChips == that.numChips
                && Objects.equals(hotLocations, that.hotLocations);
    }

    @Override
    public int hashCode() {
        return Objects.hash(chipSize, hotLocations, maxHotExpressionGenes, dropoutRate, numChips, baselineExpression);
    }

    // 3. 实现静态内部类 Converter
    public static class Converter implements IDynamicConverter<SpatialGeneSetting> {
        @Override
        public SpatialGeneSetting convert(String name, ArgumentBinding options) {
            String correctFormat = "Argument of " + name + " follows keyword-value format: " +
                    "chipSize=<int> hotLocations=<point1:point2,point11:point21> maxHotExpressionGeneNum=<int> dropoutRate=<value> chipNum=<int>";

            // 初始化变量为默认值
            int chipSize = 100;
            String hotLocations = "50:50,10:50";
            int maxHotExpressionGenes = 500;
            double dropoutRate = 0.5;
            int numChips = 10;
            double meanExpression = 1;
            if (options.contains("chipSize")) {
                try {
                    chipSize = Integer.parseInt(options.get("chipSize"));
                } catch (NumberFormatException e) {
                    throw new ParameterException("The value for 'chipSize' is not a valid integer. " + correctFormat);
                }
            }
            if (options.contains("hotLocations")) {
                hotLocations = options.get("hotLocations");
                if (hotLocations == null || hotLocations.trim().isEmpty()) {
                    //throw new ParameterException("The value for 'hotLocations' cannot be empty.");
                }
            }
            if (options.contains("maxHotExpressionGeneNum")) {
                try {
                    maxHotExpressionGenes = Integer.parseInt(options.get("maxHotExpressionGeneNum"));
                } catch (NumberFormatException e) {
                    throw new ParameterException("The value for 'maxHotExpressionGeneNum' is not a valid integer. " + correctFormat);
                }
            }
            boolean isHotLocationsBlank = hotLocations.trim().isEmpty();
            boolean isMaxGenesZero = (maxHotExpressionGenes == 0);
            if (isHotLocationsBlank != isMaxGenesZero) {
                throw new ParameterException("The parameters 'hotLocations' and 'maxHotExpressionGenes' must be provided or omitted together.");
            }

            if (options.contains("dropoutRate")) {
                try {
                    dropoutRate = Double.parseDouble(options.get("dropoutRate"));
                } catch (NumberFormatException e) {
                    throw new ParameterException("The value for 'dropoutRate' is not a valid number. " + correctFormat);
                }
            }
            if (options.contains("meanExpression")) {
                try {
                    meanExpression = Double.parseDouble(options.get("meanExpression"));
                } catch (NumberFormatException e) {
                    throw new ParameterException("The value for 'meanExpression' is not a valid number. " + correctFormat);
                }
            }
            if (options.contains("chipNum")) {
                try {
                    numChips = Integer.parseInt(options.get("chipNum"));
                } catch (NumberFormatException e) {
                    throw new ParameterException("The value for 'chipNum' is not a valid integer. " + correctFormat);
                }
            }

            return new SpatialGeneSetting(chipSize, hotLocations, maxHotExpressionGenes, dropoutRate, meanExpression, numChips);
        }
    }
}