package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.kgg.option.KggBooleanOption;

import java.util.Objects;
import java.util.Random;

public class LeadSetting {


    int epoch;
    int crossFold;
    int variantSampleTimes;
    IntDList variantSampleSize;
    String functionScore;
    boolean infer;
    boolean downSample;
    boolean ignoreGty;
    int permutNum;
    long seed;

    public LeadSetting(int epoch, int crossFold, int variantSampleTimes, IntDList variantSampleSize, String functionScore, boolean infer, boolean downSample, boolean ignoreGty, int permutNum, long seed) {
        this.epoch = epoch;
        this.crossFold = crossFold;
        this.variantSampleTimes = variantSampleTimes;
        this.variantSampleSize = variantSampleSize;
        this.functionScore = functionScore;
        this.infer = infer;
        this.downSample = downSample;
        this.ignoreGty = ignoreGty;
        this.permutNum = permutNum;
        this.seed = seed;
    }


    @Override
    public boolean equals(Object o) {
        if (o == null || getClass() != o.getClass()) return false;
        LeadSetting that = (LeadSetting) o;
        return epoch == that.epoch && crossFold == that.crossFold && variantSampleTimes == that.variantSampleTimes && infer == that.infer && downSample == that.downSample && ignoreGty == that.ignoreGty && permutNum == that.permutNum && seed == that.seed && Objects.equals(variantSampleSize, that.variantSampleSize) && Objects.equals(functionScore, that.functionScore);
    }

    @Override
    public int hashCode() {
        return Objects.hash(epoch, crossFold, variantSampleTimes, variantSampleSize, functionScore, infer, downSample, ignoreGty, permutNum, seed);
    }

    public static class Converter implements IDynamicConverter<LeadSetting> {
        @Override
        public LeadSetting convert(String name, ArgumentBinding options) {
            int epoch = getPositiveIntParam(options.get("maxEpoch"));
            int crossFold = getPositiveIntParam(options.get("crossFold"));
            int variantSampleTimes = getPositiveIntParam(options.get("baggingNumber"));
            String functionScore = options.get("functionScore");
            String inferString = options.get("impute");
            String downSampleString = options.get("downSample");
            String ignoreGtyString = options.get("ignoreGty");
            boolean infer = KggBooleanOption.parseParameter(inferString, "impute");
            boolean downSample = KggBooleanOption.parseParameter(downSampleString, "downSample");
            boolean ignoreGty = KggBooleanOption.parseParameter(ignoreGtyString, "ignoreGty");
            String permutNumString = options.get("permutNumber");
            String seedString = options.get("seed");

            long seed = new Random().nextInt(Integer.MAX_VALUE);
            if (seedString != null && !seedString.isEmpty()) {
                try {
                    seed = Long.parseLong(seedString);
                } catch (NumberFormatException e) {
                    throw new RuntimeException("Invalid seed: " + options.get("seed"));
                }
            }
            int permutNum = 0;     // 0默认不启用置换检验
            if (permutNumString != null && !permutNumString.isEmpty()) {
                try {
                    permutNum = Integer.parseInt(permutNumString);
                    if (permutNum <= 0) throw new NumberFormatException("permutNum must be positive!");
                } catch (NumberFormatException e) {
                    throw new RuntimeException("Invalid permutNum: " + options.get("permutNum"));
                }
            }

            // 解析采样位点数量
            IntDList variantSampleSize = IntDList.init();
            String size = options.get("variantSampleSize");
            if (!ignoreGty) {
                if (size.contains(",")) {    // 格式：500,1000,2000,5000
                    for (String once : size.split(",")) {
                        variantSampleSize.add(getPositiveIntParam(once));
                    }
                } else if (size.contains(":")) {
                    String[] split = size.split(":");
                    // 格式：500:600，一般很少用
                    if (split.length == 2) {
                        int start = getPositiveIntParam(split[0]);
                        int end = getPositiveIntParam(split[1]);
                        for (int i = start; i < end; i++) {
                            variantSampleSize.add(i);
                        }
                    } else if (split.length == 3) {      // 格式：500:5000:100
                        int start = getPositiveIntParam(split[0]);
                        int end = getPositiveIntParam(split[1]);
                        int step = getPositiveIntParam(split[2]);
                        for (int i = start; i < end; i += step) {
                            variantSampleSize.add(i);
                        }
                    }
                } else {    // 格式：500
                    variantSampleSize.add(getPositiveIntParam(size));
                }
            }

            return new LeadSetting(epoch, crossFold, variantSampleTimes, variantSampleSize, functionScore, infer, downSample, ignoreGty, permutNum, seed);
        }
    }

    public int getEpoch() {
        return epoch;
    }

    public int getCrossFold() {
        return crossFold;
    }

    public int getVariantSampleTimes() {
        return variantSampleTimes;
    }

    public IntDList getVariantSampleSize() {
        return variantSampleSize;
    }

    public String getFunctionScore() {
        return functionScore;
    }

    public boolean isInfer() {
        return infer;
    }

    public boolean isDownSample() {
        return downSample;
    }

    public boolean isIgnoreGty() {
        return ignoreGty;
    }

    public int getPermutNum() {
        return permutNum;
    }

    public long getSeed() {
        return seed;
    }

    private static int getPositiveIntParam(String paramName) {
        try {
            int value = Integer.parseInt(paramName);
            if (value <= 0) {
                throw new IllegalArgumentException(paramName + " must be positive, got: " + value);
            }
            return value;
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException(paramName + " must be a valid integer");
        }
    }

}
