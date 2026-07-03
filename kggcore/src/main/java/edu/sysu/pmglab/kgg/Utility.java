package edu.sysu.pmglab.kgg;

import cern.colt.matrix.DoubleMatrix2D;
import ch.qos.logback.classic.Level;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.executor.Executor;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.VariantReader;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.GenomicFileType;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.option.OutputOptions;
import edu.sysu.pmglab.kgg.option.RuntimeOptions;
import edu.sysu.pmglab.kgg.task.OutputGenotypes2OtherTask;
import edu.sysu.pmglab.kgg.task.RunOtherToolTask;
import edu.sysu.pmglab.stat.EffectiveNumberEstimator;

import java.io.File;
import java.io.IOException;
import java.nio.file.FileSystemException;
import java.util.*;
import java.util.stream.IntStream;

public enum Utility {
    INSTANCE;

    public static void setCacheLog(File workspace) throws IOException {
        if (!workspace.exists()) {
            if (workspace.mkdirs()) {
                if (!workspace.exists()) {
                    throw new FileSystemException("Readonly file system: " + workspace);
                }
            }
        }

        if (System.getProperty("ccf.cache") == null) {
            // TODO
            // RuntimeProperty.DEFAULT_CACHE.set(new File(workspace, ".cache"));
        }

        // 添加日志监听, 如果 /log 文件夹没有写权限, 则不可用
        LogBackOptions.addFileAppender(FileUtils.getSubFile(workspace.getCanonicalPath(), "/log/info.log"), level -> level.equals(Level.INFO), "%-5level %date{yyyy-MM-dd HH:mm:ss} %msg%n");
        LogBackOptions.addFileAppender(FileUtils.getSubFile(workspace.getCanonicalPath(), "/log/error.log"), level -> level.equals(Level.ERROR), "%-5level %date{yyyy-MM-dd HH:mm:ss} %logger{50} %msg%n");
    }

//    public static void addTrack(IExecutor<?> workflow, File workspace) {
//        // 设置基本环境变量
//        workflow.addTask(
//                // 设置监听器
//                (status, context) -> context.setTracker(new FileTracker(FileUtils.getSubFile(workspace.getCanonicalPath(), ".track")))
//                // 设置参数信息
//                // (status, context) -> context.put(OptionValues.class, options)
//        );
//    }

    public static String MD5File(File file) throws IOException {
        String msg = file.getName() + "|" +
                file.length() + "|" +
                file.lastModified() + "|";

        return ITrack.digest(msg);
    }

    public static String MD5File(LiveFile file) throws IOException {
        String msg = file.path() + "|" +
                file.size() + "|" +
                file.lastModified() + "|";
        return ITrack.digest(msg);
    }

    public static void checkWhetherOutputGenotypes(OutputOptions outputOptions) {
        if (outputOptions.plinkOptionsSet != null) {
            //force to output plink format
            outputOptions.outputGtyFormat = outputOptions.plinkOptionsSet.getInputGTYType();
        } else if (outputOptions.gctaOptionsSet != null) {
            //force to output plink format
            outputOptions.outputGtyFormat = outputOptions.gctaOptionsSet.getInputGTYType();
        } else if (outputOptions.plink2OptionsSet != null) {
            //force to output plink format
            outputOptions.outputGtyFormat = outputOptions.plink2OptionsSet.getInputGTYType();
        }
    }

    public static void genotypOuputAndRunning(OutputOptions outputOptions, RuntimeOptions runtimeOptions, File workspace, Executor workflow) throws IOException {
        if (outputOptions.outputGtyFormat != null) {
            workflow.addTask(new OutputGenotypes2OtherTask(outputOptions, runtimeOptions, workspace));
            workflow.execute();
            workflow.clearTasks();
        }
        if (outputOptions.plink2OptionsSet != null) {
            GenomicFileType type = outputOptions.plink2OptionsSet.getInputGTYType();
            if (type != outputOptions.outputGtyFormat) {
                type = outputOptions.outputGtyFormat;
                outputOptions.outputGtyFormat = outputOptions.plink2OptionsSet.getInputGTYType();
                workflow.addTask(new OutputGenotypes2OtherTask(outputOptions, runtimeOptions, workspace));
            }
            if (type == GenomicFileType.PLINK_BED) {
                //PLINKUtils.saveFam(GlobalPedIndividuals.getIndividuals(), FileUtils.getSubFile(workspace, OutputFileNameSet.getAnnotationFileNameNoExtension() + ".fam"));
                // GlobalPedIndividuals.getIndividuals().export2PlinkFamFile(FileUtils.getSubFile(workspace, OutputFileNameSet.getAnnotationFileNameNoExtension() + ".fam"));
            } else if (type == GenomicFileType.PLINK_PGEN) {
                // GlobalPedIndividuals.getIndividuals().export2PlinkSamFile(FileUtils.getSubFile(workspace, OutputFileNameSet.getAnnotationFileNameNoExtension() + ".psam"));
            }
            workflow.addTask(new RunOtherToolTask(outputOptions, workspace));
            workflow.execute();
            workflow.clearTasks();
            outputOptions.outputGtyFormat = type;
        }
        if (outputOptions.plinkOptionsSet != null) {
            GenomicFileType type = outputOptions.plinkOptionsSet.getInputGTYType();
            if (type != outputOptions.outputGtyFormat) {
                type = outputOptions.outputGtyFormat;
                outputOptions.outputGtyFormat = outputOptions.plinkOptionsSet.getInputGTYType();
                workflow.addTask(new OutputGenotypes2OtherTask(outputOptions, runtimeOptions, workspace));
            }
            if (type == GenomicFileType.PLINK_BED) {
                //  GlobalPedIndividuals.getIndividuals().export2PlinkFamFile(FileUtils.getSubFile(workspace, OutputFileNameSet.getAnnotationFileNameNoExtension() + ".fam"));
            } else if (type == GenomicFileType.PLINK_PGEN) {
                // GlobalPedIndividuals.getIndividuals().export2PlinkSamFile(FileUtils.getSubFile(workspace, OutputFileNameSet.getAnnotationFileNameNoExtension() + ".psam"));
            }
            workflow.addTask(new RunOtherToolTask(outputOptions, workspace));
            workflow.execute();
            workflow.clearTasks();
            outputOptions.outputGtyFormat = type;
        }

        if (outputOptions.gctaOptionsSet != null) {
            GenomicFileType type = outputOptions.gctaOptionsSet.getInputGTYType();
            if (type != outputOptions.outputGtyFormat) {
                type = outputOptions.outputGtyFormat;
                outputOptions.outputGtyFormat = outputOptions.gctaOptionsSet.getInputGTYType();
                workflow.addTask(new OutputGenotypes2OtherTask(outputOptions, runtimeOptions, workspace));
            }
            if (type == GenomicFileType.PLINK_BED) {
                // GlobalPedIndividuals.getIndividuals().export2PlinkFamFile(FileUtils.getSubFile(workspace, OutputFileNameSet.getAnnotationFileNameNoExtension() + ".fam"));
            } else if (type == GenomicFileType.PLINK_PGEN) {
                // GlobalPedIndividuals.getIndividuals().export2PlinkSamFile(FileUtils.getSubFile(workspace, OutputFileNameSet.getAnnotationFileNameNoExtension() + ".psam"));
            }
            workflow.addTask(new RunOtherToolTask(outputOptions, workspace));
            workflow.execute();
            workflow.clearTasks();
            outputOptions.outputGtyFormat = type;
        }
    }

    public static float[][] normalizeSNP2DParallelOptimized(byte[][] geneGenoData) {
        if (geneGenoData == null || geneGenoData.length == 0) {
            return new float[0][0];
        }

        int numSNPs = geneGenoData.length;
        float[][] normalizedData = new float[numSNPs][];

        // 使用并行流处理每个SNP位点
        IntStream.range(0, numSNPs)
                .parallel()
                .forEach(snp -> {
                    normalizedData[snp] = normalizeSNPRowOptimizedWithNaN(geneGenoData[snp]);
                });

        return normalizedData;
    }

    /**
     * 优化的单行标准化方法，缺失值用Float.NaN表示
     */
    private static float[] normalizeSNPRowOptimizedWithNaN(byte[] snpRow) {
        if (snpRow == null || snpRow.length == 0) {
            return new float[0];
        }

        int n = snpRow.length;
        float[] normalizedRow = new float[n];

        // 第一步：计算有效计数和总和
        int validCount = 0;
        double sum = 0.0;

        for (byte genotype : snpRow) {
            if (genotype >= 0) {
                validCount++;
                sum += genotype;
            }
        }

        if (validCount == 0) {
            // 所有值都是缺失值，设为NaN
            Arrays.fill(normalizedRow, Float.NaN);
            return normalizedRow;
        }

        double mean = sum / validCount;

        // 第二步：计算方差
        double variance = 0.0;
        for (byte genotype : snpRow) {
            if (genotype >= 0) {
                double diff = genotype - mean;
                variance += diff * diff;
            }
        }

        variance /= validCount;
        double stdDev = Math.sqrt(variance);

        // 第三步：标准化
        if (stdDev < 1e-10) {
            // 标准差接近0
            for (int i = 0; i < n; i++) {
                normalizedRow[i] = (snpRow[i] >= 0) ? 0.0f : Float.NaN;
            }
        } else {
            for (int i = 0; i < n; i++) {
                if (snpRow[i] >= 0) {
                    normalizedRow[i] = (float) ((snpRow[i] - mean) / stdDev);
                } else {
                    normalizedRow[i] = Float.NaN;
                }
            }
        }

        return normalizedRow;
    }

    public static int[] randomSample(Random rand, int n, double x) {
        if (n < 0) {
            throw new IllegalArgumentException("n must be non-negative");
        }
        if (x < 0 || x > 1) {
            throw new IllegalArgumentException("x must be between 0 and 1");
        }

        // 计算抽取的数量
        int sampleSize = (int) Math.floor(n * x);

        // 创建包含 0 到 n-1 的列表
        DList<Integer> numbers = DList.init();
        for (int i = 0; i < n; i++) {
            numbers.add(i);
        }

        // 随机打乱列表
        Collections.shuffle(numbers, rand);

        // 取前 sampleSize 个元素
        DList<Integer> sample = numbers.subList(0, sampleSize);

        // 转换为 int[]
        int[] result = new int[sampleSize];
        for (int i = 0; i < sampleSize; i++) {
            result[i] = sample.get(i);
        }

        return result;
    }

    public static float standardizeEffectivelyIndependentAverageScores(float[] tmpValues, DoubleDList[] allSortedScores, DoubleMatrix2D corMatrix, boolean toStandardize) {

        DList<float[]> scoreIndexes = DList.init();
        for (int i = 0; i < tmpValues.length; i++) {
            if (!Float.isNaN(tmpValues[i])) {
                scoreIndexes.add(new float[]{i, tmpValues[i]});
            }
        }
        if (scoreIndexes.isEmpty()) {
            return Float.NaN;
        }
        // simply sort according to score values; please ensure the allSortedScores are comparable
        scoreIndexes.sort((o1, o2) -> Float.compare(o2[1], o1[1]));
        IntDList effectiveIndexes = IntDList.init();
        for (float[] item : scoreIndexes) {
            //add sorted indexes
            effectiveIndexes.add((int) item[0]);
        }
        double[] effectiveCounts = EffectiveNumberEstimator.calculateEffectiveIndexesDiff(corMatrix, effectiveIndexes.toArray());
        double effectiveTotal = 0;

        for (double effectiveCount : effectiveCounts) {
            effectiveTotal += effectiveCount;
        }

        int index1, effectiveScoreNum = effectiveIndexes.size(), nonNANum = 0;
        double sumScores = 0;
        float varScore, avgScore = Float.NaN;
        double varScore1;
        //the weight order must be consistent with the preset one
        for (int j = 0; j < effectiveScoreNum; j++) {
            varScore = tmpValues[effectiveIndexes.get(j)];
            //To be standardized into a range of [0,1]

            if (!Float.isNaN(varScore)) {
                varScore1 = varScore;
                if (toStandardize) {
                    ///standardize the allSortedScores by ranking
                    if (allSortedScores[effectiveIndexes.get(j)].get(0) == varScore1) {
                        index1 = 0;
                    } else {
                        index1 = allSortedScores[effectiveIndexes.get(j)].binarySearch(varScore1);
                        if (index1 < 0) {
                            index1 = -index1 - 1;
                        }
                    }

                    if (index1 < allSortedScores[effectiveIndexes.get(j)].size()) {
                        while (allSortedScores[effectiveIndexes.get(j)].get(index1) == varScore1) {
                            index1--;
                            if (index1 <= 0) {
                                break;
                            }
                        }
                        if (index1 < 0) {
                            index1 = 0;
                        }
                    }
                    varScore1 = index1;
                    varScore1 = varScore1 / allSortedScores[effectiveIndexes.get(j)].size();
                }
                sumScores += (varScore1 * effectiveCounts[j]);
                nonNANum++;
            }
        }
        if (nonNANum > 0) {
            avgScore = (float) (sumScores / effectiveTotal);
        }
        return avgScore;
    }

    /**
     * 辅助方法，用于解析单个坐标部分（例如 "30" 或 "25~35"）
     *
     * @param part 坐标字符串
     * @return 返回一个包含 [start, end] 的数组
     */
    private static int[] parseRange(String part) {
        if (part.contains("~")) {
            String[] range = part.split("~");
            if (range.length != 2) {
                throw new IllegalArgumentException("范围格式错误，'~'符号使用不当");
            }
            int start = Integer.parseInt(range[0].trim());
            int end = Integer.parseInt(range[1].trim());
            if (start > end) {
                // 如果需要，可以交换它们，或者抛出异常
                throw new IllegalArgumentException("范围起始值不能大于结束值");
            }
            return new int[]{start, end};
        } else {
            int value = Integer.parseInt(part);
            // 对于单个点，起始和结束值相同
            return new int[]{value, value};
        }
    }

    public static int[] parseHotSpots(String hotLocationsStr, int gridSize) {
        int[] hotSpots = null;
        // 使用动态列表，因为我们无法预知最终点的数量
        DList<Integer> hotSpotList = DList.init();


        // 确保输入不为 null 或空
        if (hotLocationsStr != null && !hotLocationsStr.trim().isEmpty()) {
            // 1. 按逗号分割，得到每个点或区域的定义
            String[] hotSpotDefinitions = hotLocationsStr.split(",");

            for (String definition : hotSpotDefinitions) {
                try {
                    definition = definition.trim(); // 去除前后空格
                    if (definition.isEmpty()) continue;

                    // 2. 按冒号分割 x 和 y 部分
                    String[] locations = definition.split(":");
                    if (locations.length != 2) {
                        System.err.println("格式错误，跳过此条目: " + definition);
                        // 在你的实际代码中:
                        // KggAppRuntime.GlobalLogger.warn("Skipping malformed hot location entry: {}", definition);
                        continue;
                    }

                    String xPart = locations[0].trim(); // x坐标部分，例如 "30" 或 "25~35"
                    String yPart = locations[1].trim(); // y坐标部分，例如 "30" 或 "25~35"

                    // 3. 解析 x 和 y 的起始和结束值
                    int[] xRange = parseRange(xPart);
                    int[] yRange = parseRange(yPart);

                    int xStart = xRange[0], xEnd = xRange[1];
                    int yStart = yRange[0], yEnd = yRange[1];

                    // 4. 使用嵌套循环生成区域内所有点
                    for (int x = xStart; x <= xEnd; x++) {
                        for (int y = yStart; y <= yEnd; y++) {
                            // 检查坐标是否越界
                            if (x > gridSize || y > gridSize) {
                                System.err.printf("热点区域 (%d,%d) 超出芯片大小 %d! (来自: %s)\n", x, y, gridSize, definition);
                                // 在你的实际代码中:
                                // KggAppRuntime.GlobalLogger.error("The hot expression point ({},{}) generated from '{}' is out of the chip size {}!", x, y, definition, gridSize);
                            }

                            // 添加到列表中
                            hotSpotList.add(x);
                            hotSpotList.add(y);
                        }
                    }
                } catch (NumberFormatException e) {
                    System.err.println("数字格式错误，跳过此条目: " + definition);
                    // 在你的实际代码中:
                    // KggAppRuntime.GlobalLogger.error("Error parsing number in hot location entry: {}. Skipping.", definition, e);
                } catch (IllegalArgumentException e) {
                    System.err.println("范围格式错误，跳过此条目: " + definition + " - " + e.getMessage());
                    // 在你的实际代码中:
                    // KggAppRuntime.GlobalLogger.error("Error parsing range in hot location entry: {}. Skipping.", definition, e);
                }
            }
        }

        // 5. 将列表转换为 int[] 数组
        if (!hotSpotList.isEmpty()) {
            // 使用 Java 8 Stream API，代码更简洁
            hotSpots = hotSpotList.stream().mapToInt(Integer::intValue).toArray();
        } else {
            // 如果没有解析到任何点，可以返回一个空数组或 null，取决于你的业务需求
            hotSpots = new int[0];
        }

        return hotSpots;
    }

    public Map<String, DList<Variant>> loadVariantByChromosome(File variantFile) throws IOException {
        Map<String, DList<Variant>> chromVariants = new HashMap<>();
        VariantReader readerRoot = new VariantReader(new GECCInputOption(new ECCTable(variantFile), false, true));
        Variant var;
        String chromIndex;
        DList<Variant> variantList;
        while ((var = readerRoot.read()) != null) {
            chromIndex = var.getChromosome().getName();
            if (chromIndex != null && !chromIndex.isEmpty()) {
                variantList = chromVariants.computeIfAbsent(chromIndex, k -> DList.init());
                variantList.add(var);
            }
        }
        readerRoot.close();
        return chromVariants;
    }
}
