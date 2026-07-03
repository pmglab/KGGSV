package edu.sysu.pmglab.easytools.quick;

import edu.sysu.pmglab.container.list.IntDList;

import java.util.*;

public class PhenotypeSampler {

    /**
     * 从phenotype数组中不放回地抽取n个0和n个1
     *
     * @param phenotype 只包含0和1的int数组
     * @param n         要抽取的0和1的个数
     * @return Entry<IntDList, IntDList>，key为n个1的索引，value为n个0的索引；如果不可以抽取则返回null
     */
    public static Map.Entry<IntDList, IntDList> samplePhenotype(int[] phenotype, int n, Random random) {
        if (phenotype == null || n <= 0) {
            return null;
        }

        // 收集所有0和1的索引
        List<Integer> zeroIndices = new ArrayList<>();
        List<Integer> oneIndices = new ArrayList<>();

        for (int i = 0; i < phenotype.length; i++) {
            if (phenotype[i] == 0) {
                zeroIndices.add(i);
            } else if (phenotype[i] == 1) {
                oneIndices.add(i);
            }
            // 如果不是0也不是1，可以选择抛出异常或忽略
        }

        // 检查是否有足够的0和1可以抽取
        if (zeroIndices.size() < n || oneIndices.size() < n) {
            return null;
        }

        // 随机抽取n个0的索引
        Collections.shuffle(zeroIndices, random);
        int[] selectedZeroIndices = zeroIndices.subList(0, n).stream()
                .mapToInt(Integer::intValue)
                .toArray();

        // 随机抽取n个1的索引
        Collections.shuffle(oneIndices, random);
        int[] selectedOneIndices = oneIndices.subList(0, n).stream()
                .mapToInt(Integer::intValue)
                .toArray();

        // 返回Entry，key为1的索引，value为0的索引
        return new AbstractMap.SimpleEntry<>(IntDList.wrap(selectedOneIndices), IntDList.wrap(selectedZeroIndices));
    }

    /**
     * 使用Fisher-Yates洗牌算法的优化版本（更高效）
     *
     * @param phenotype 只包含0和1的int数组
     * @param n         要抽取的0和1的个数
     * @return Entry<IntDList, IntDList>，key为n个1的索引，value为n个0的索引；如果不可以抽取则返回null
     */
    public static Map.Entry<IntDList, IntDList> samplePhenotypeOptimized(int[] phenotype, int n, Random random) {
        if (phenotype == null || n <= 0) {
            return null;
        }

        // 收集所有0和1的索引
        List<Integer> zeroIndices = new ArrayList<>(n);
        List<Integer> oneIndices = new ArrayList<>(n);

        for (int i = 0; i < phenotype.length; i++) {
            if (phenotype[i] == 0) {
                zeroIndices.add(i);
            } else if (phenotype[i] == 1) {
                oneIndices.add(i);
            }
        }

        // 检查是否有足够的0和1可以抽取
        if (zeroIndices.size() < n || oneIndices.size() < n) {
            return null;
        }

        // 使用Fisher-Yates算法抽取n个0的索引
        int[] selectedZeroIndices = fisherYatesSample(zeroIndices, n, random);

        // 使用Fisher-Yates算法抽取n个1的索引
        int[] selectedOneIndices = fisherYatesSample(oneIndices, n, random);

        // 返回Entry，key为1的索引，value为0的索引
        return new AbstractMap.SimpleEntry<>(IntDList.wrap(selectedOneIndices), IntDList.wrap(selectedZeroIndices));
    }

    /**
     * Fisher-Yates洗牌算法抽取前n个元素
     */
    private static int[] fisherYatesSample(List<Integer> list, int n, Random random) {
        int[] result = new int[n];
        int size = list.size();

        for (int i = 0; i < n; i++) {
            int randomIndex = i + random.nextInt(size - i);
            result[i] = list.get(randomIndex);
            // 交换当前位置和随机选中的位置
            Collections.swap(list, i, randomIndex);
        }

        return result;
    }

    // 测试方法
}