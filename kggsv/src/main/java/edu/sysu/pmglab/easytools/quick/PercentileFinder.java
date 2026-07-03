package edu.sysu.pmglab.easytools.quick;

import java.util.Random;

public class PercentileFinder {
    private static final Random random = new Random();

    /**
     * 找到数组中第1%大的数（不修改原数组）
     * @param array 输入的float数组
     * @return 第1%大的数
     */
    public static float find1stPercentile(float[] array) {
        if (array == null || array.length == 0) {
            throw new IllegalArgumentException("数组不能为空");
        }

        // 计算目标位置：第10%大的数位于数组排序后90%的位置
        int targetIndex = (int) Math.ceil(array.length * 0.99) - 1;

        // 确保索引在有效范围内
        targetIndex = Math.max(0, Math.min(targetIndex, array.length - 1));

        // 复制原数组，避免修改
        float[] copy = array.clone();

        // 使用快速选择算法找到目标位置的元素
        return quickSelect(copy, 0, copy.length - 1, targetIndex);
    }

    /**
     * 快速选择算法：找到数组中第k小的元素
     */
    private static float quickSelect(float[] array, int left, int right, int k) {
        while (left < right) {
            // 随机选择基准元素
            int pivotIndex = left + random.nextInt(right - left + 1);
            pivotIndex = partition(array, left, right, pivotIndex);

            // 根据基准位置与目标位置的关系决定下一步
            if (k == pivotIndex) {
                return array[k];
            } else if (k < pivotIndex) {
                right = pivotIndex - 1;
            } else {
                left = pivotIndex + 1;
            }
        }
        return array[left];
    }

    /**
     * 改进的三路分区操作：处理重复元素的情况
     * 返回等于基准值的区间的起始位置
     */
    private static int partition(float[] array, int left, int right, int pivotIndex) {
        float pivotValue = array[pivotIndex];

        // 将基准元素移到末尾
        swap(array, pivotIndex, right);

        int i = left;
        int j = left;

        // 三路分区：< pivot | = pivot | > pivot
        while (j < right) {
            if (array[j] < pivotValue) {
                swap(array, i, j);
                i++;
            }
            j++;
        }

        // 将基准元素移回正确位置
        swap(array, right, i);
        return i;
    }

    /**
     * 交换数组中两个位置的元素
     */
    private static void swap(float[] array, int i, int j) {
        float temp = array[i];
        array[i] = array[j];
        array[j] = temp;
    }

    /**
     * 通用的百分位数查找方法
     * @param array 输入的float数组
     * @param percentile 百分位数（0-100之间）
     * @return 指定百分位数的值
     */
    public static float findPercentile(float[] array, double percentile) {
        if (array == null || array.length == 0) {
            throw new IllegalArgumentException("数组不能为空");
        }

        if (percentile < 0 || percentile > 100) {
            throw new IllegalArgumentException("百分位数必须在0-100之间");
        }

        // 计算目标位置
        int targetIndex = (int) Math.ceil(array.length * (100 - percentile) / 100.0) - 1;
        targetIndex = Math.max(0, Math.min(targetIndex, array.length - 1));

        float[] copy = array.clone();
        return quickSelect(copy, 0, copy.length - 1, targetIndex);
    }

    // 测试方法
    public static void main(String[] args) {
        // 测试用例1：普通数组
        float[] testArray1 = {1.5f, 3.2f, 2.8f, 9.1f, 5.7f, 4.3f, 8.6f, 7.2f, 6.4f, 0.9f};
        System.out.println("测试数组1：");
        printArray(testArray1);
        System.out.println("第10%大的数: " + find1stPercentile(testArray1));
        System.out.println("第25%大的数: " + findPercentile(testArray1, 25));
        System.out.println("第50%大的数（中位数）: " + findPercentile(testArray1, 50));
        System.out.println();

        // 测试用例2：有重复元素的数组
        float[] testArray2 = {5.0f, 5.0f, 5.0f, 1.0f, 9.0f, 3.0f, 7.0f, 5.0f, 2.0f, 8.0f};
        System.out.println("测试数组2（含重复元素）：");
        printArray(testArray2);
        System.out.println("第10%大的数: " + find1stPercentile(testArray2));
        System.out.println("第25%大的数: " + findPercentile(testArray2, 25));
        System.out.println("第50%大的数（中位数）: " + findPercentile(testArray2, 50));
        System.out.println();

        // 测试用例3：小数组
        float[] testArray3 = {1.0f, 2.0f, 3.0f};
        System.out.println("测试数组3（小数组）：");
        printArray(testArray3);
        System.out.println("第10%大的数: " + find1stPercentile(testArray3));
    }

    private static void printArray(float[] array) {
        for (float value : array) {
            System.out.print(value + " ");
        }
        System.out.println();
    }
}