package edu.sysu.pmglab.format;

public enum NumberFormatter {
    INSTANCE;
    /**
     * 将浮点数转换为字符串并去除尾部零
     * @param number 待转换的浮点数
     * @return 优化后的字符串表示
     */
    public static String convertFloatToStringWithoutTrailingZeros(float number) {
        // 将float转换为标准字符串表示
        String str = Float.toString(number);

        // 仅处理包含小数点的数字
        if (str.contains(".")) {
            // 使用正则表达式移除尾部连续的零
            str = str.replaceAll("0+$", "");

            // 处理小数点后全零的特殊情况
            if (str.endsWith(".")) {
                str = str.substring(0, str.length() - 1);
            }
        }
        return str;
    }
    public static String convertDoubleToStringWithoutTrailingZeros(double number) {
        // 将float转换为标准字符串表示
        String str = Double.toString(number);

        // 仅处理包含小数点的数字
        if (str.contains(".")) {
            // 使用正则表达式移除尾部连续的零
            str = str.replaceAll("0+$", "");

            // 处理小数点后全零的特殊情况
            if (str.endsWith(".")) {
                str = str.substring(0, str.length() - 1);
            }
        }
        return str;
    }

}
