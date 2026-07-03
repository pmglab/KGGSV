package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.GZIPReaderStream;
import edu.sysu.pmglab.io.reader.ReaderStream;
import edu.sysu.pmglab.io.text.reader.CustomSeparator;
import edu.sysu.pmglab.kgg.io.OrderSeparator;
import edu.sysu.pmglab.kgg.option.KggBooleanOption;

import java.io.IOException;
import java.util.Arrays;
import java.util.List;
import java.util.Objects;

public class PhenoFilesSetting {
    public LiveFile predictingGtyFile;
    public boolean needPredict;
    public String phenotypeName;
    public int phenotypeNameIndex = -1;
    public String[] covariableNames;
    public int[] covariableNameIndexes;
    public boolean compositeSubjectID;
    public String missingLabel;
    public IndexableSet<String> trainUIDs = new LinkedSet<>();
    public DoubleDList trainPhenotypes = DoubleDList.init();
    public double[][] trainCovariables;
    public IndexableSet<String> testUIDs = new LinkedSet<>();
    public DoubleDList testPhenotypes = DoubleDList.init();
    public double[][] testCovariables;
    public IndexableSet<String> predictUIDs = new LinkedSet<>();
    public double[][] predictCovariables;

    public PhenoFilesSetting(String phenotypeName, String[] covariableNames, boolean composite, String missingLabel){
        this.phenotypeName = phenotypeName;
        this.covariableNames = covariableNames;
        this.compositeSubjectID = composite;
        this.missingLabel = missingLabel;
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        PhenoFilesSetting that = (PhenoFilesSetting) o;
        return phenotypeNameIndex == that.phenotypeNameIndex && compositeSubjectID == that.compositeSubjectID && Objects.equals(predictingGtyFile, that.predictingGtyFile) && Objects.equals(phenotypeName, that.phenotypeName) && Objects.deepEquals(covariableNames, that.covariableNames) && Objects.deepEquals(covariableNameIndexes, that.covariableNameIndexes) && Objects.equals(missingLabel, that.missingLabel) && Objects.equals(trainUIDs, that.trainUIDs) && Objects.equals(trainPhenotypes, that.trainPhenotypes) && Objects.equals(testUIDs, that.testUIDs) && Objects.equals(testPhenotypes, that.testPhenotypes) && Objects.equals(predictUIDs, that.predictUIDs);
    }

    @Override
    public int hashCode() {
        return Objects.hash(predictingGtyFile, phenotypeName, phenotypeNameIndex, Arrays.hashCode(covariableNames), Arrays.hashCode(covariableNameIndexes), compositeSubjectID, missingLabel, trainUIDs, trainPhenotypes, testUIDs, testPhenotypes, predictUIDs);
    }

    public static class Converter implements IDynamicConverter<PhenoFilesSetting> {
        private static final int IID_COLUMN_INDEX = 1; // Default IID column index
        @Override
        public PhenoFilesSetting convert(String name, ArgumentBinding options) {
            // 解析选项参数
            String trainingSampleFile = options.get("trainingSample");
            String testingSampleFile = options.get("testingSample");
            String predictingSampleFile = options.get("predictingSample");
            String predictingGtyFile = options.get("predictingGtyFile");

            // 初始化文件对象
            LiveFile trainingSample;
            LiveFile testingSample;
            LiveFile predictingSample;
            LiveFile predictingGty;

            // 解析表型相关参数
            String phenotypeNameOption = options.get("pheno");
            String covariableNamesOption = options.get("covar");
            String compositeOption = options.get("composite");
            String missingLabel = options.get("missing");

            // 设置表型文件集参数
            String[] covariableNames = null;
            if (covariableNamesOption != null && !covariableNamesOption.trim().isEmpty()) {
                covariableNames = covariableNamesOption.split(",");
            }

            boolean composite = KggBooleanOption.parseOptional(compositeOption, false, "composite");

            // 创建表型文件集对象
            PhenoFilesSetting phenoFilesSetting = new PhenoFilesSetting(phenotypeNameOption, covariableNames, composite, missingLabel);
            phenoFilesSetting.needPredict = !predictingSampleFile.isEmpty();
            DoubleDList[] trainCovariables = null;
            DoubleDList[] testCovariables = null;
            DoubleDList[] predictCovariables = null;

            if (covariableNames != null){
                trainCovariables = new DoubleDList[covariableNames.length];
                testCovariables = new DoubleDList[covariableNames.length];
                if (phenoFilesSetting.needPredict){
                    predictCovariables = new DoubleDList[covariableNames.length];
                }
            }


            // 加载训练样本文件
            try {
                trainingSample = LiveFile.of(trainingSampleFile);
                processSampleFile(trainingSample, phenoFilesSetting, "train", trainCovariables);
            } catch (IOException e) {
                throw new RuntimeException("Training-Sample-File is not found: " + trainingSampleFile);
            }

            // 加载测试样本文件
            try {
                testingSample = LiveFile.of(testingSampleFile);
                processSampleFile(testingSample, phenoFilesSetting, "test", testCovariables);
            } catch (IOException e) {
                throw new RuntimeException("Testing-Sample-File is not found: " + testingSampleFile);
            }

            // 如果需要应用集，加载应用样本文件
            if (phenoFilesSetting.needPredict) {
                try {
                    predictingSample = LiveFile.of(predictingSampleFile);
                    processSampleFile(predictingSample, phenoFilesSetting, "predict", predictCovariables);
                } catch (IOException e) {
                    throw new RuntimeException("Predicting-Sample-File is not found: " + predictingSampleFile);
                }
            }
            if (phenoFilesSetting.needPredict) {
                try {
                    predictingGty = LiveFile.of(predictingGtyFile);
                    phenoFilesSetting.predictingGtyFile = predictingGty;
                } catch (IOException e) {
                    throw new RuntimeException("Predicting-Gty-File is not found: " + predictingGtyFile);
                }
            }


            // 将表型1/2转为0/1
            if (Arrays.stream(phenoFilesSetting.trainPhenotypes.toArray()).anyMatch(i -> (int) i == 2)){
                for (int i = 0; i < phenoFilesSetting.trainPhenotypes.size(); i++) {
                    phenoFilesSetting.trainPhenotypes.set(i, phenoFilesSetting.trainPhenotypes.get(i) - 1);
                }
            }
            if (Arrays.stream(phenoFilesSetting.testPhenotypes.toArray()).anyMatch(i -> (int) i == 2)){
                for (int i = 0; i < phenoFilesSetting.testPhenotypes.size(); i++) {
                    phenoFilesSetting.testPhenotypes.set(i, phenoFilesSetting.testPhenotypes.get(i) - 1);
                }
            }

            if (phenoFilesSetting.covariableNames != null && trainCovariables != null){
                phenoFilesSetting.trainCovariables = Arrays.stream(trainCovariables)
                        .map(DoubleDList::toArray)
                        .toArray(double[][]::new);
                phenoFilesSetting.testCovariables = Arrays.stream(testCovariables)
                        .map(DoubleDList::toArray)
                        .toArray(double[][]::new);
                if (phenoFilesSetting.needPredict && predictCovariables != null){
                    phenoFilesSetting.predictCovariables = Arrays.stream(predictCovariables)
                            .map(DoubleDList::toArray)
                            .toArray(double[][]::new);
                }
            }

            return phenoFilesSetting;
        }

        private void processSampleFile(LiveFile sampleFile, PhenoFilesSetting phenoFilesSetting, String flag, DoubleDList[] covariables) {
            try (ReaderStream fs = new ReaderStream(FileUtils.isGZCompressed(sampleFile) ? new GZIPReaderStream(sampleFile) : sampleFile.openReaderStream())) {
                Bytes header = fs.readline();
                CustomSeparator separator = new CustomSeparator(new OrderSeparator());
                DList<Bytes> cells = separator.split(header);

                // 查找表型列索引
                if (phenoFilesSetting.phenotypeName != null && !phenoFilesSetting.phenotypeName.trim().isEmpty()) {
                    phenoFilesSetting.phenotypeNameIndex = findColumnIndex(cells, phenoFilesSetting.phenotypeName, sampleFile);
                } else {
                    phenoFilesSetting.phenotypeNameIndex = 5;
                }

                // 查找协变量列索引
                if (phenoFilesSetting.covariableNames != null) {
                    phenoFilesSetting.covariableNameIndexes = new int[phenoFilesSetting.covariableNames.length];
                    for (int i = 0; i < phenoFilesSetting.covariableNames.length; i++) {
                        phenoFilesSetting.covariableNameIndexes[i] = findColumnIndex(cells, phenoFilesSetting.covariableNames[i], sampleFile);
                    }
                }

                if (phenoFilesSetting.covariableNames != null){
                    for (int i = 0; i < phenoFilesSetting.covariableNameIndexes.length; i++) {
                        covariables[i] = DoubleDList.init();
                    }
                }

                // 处理标题行（如果不是标准FID）
                if (!cells.get(0).toString().equalsIgnoreCase("FID")) {
                    addSampleData(cells, phenoFilesSetting, flag, covariables);
                }
                // 读取所有行数据
                DList<Bytes> row;
                while (true) {
                    Bytes line = fs.readline();
                    if (line == null || line.trim().length() == 0) break;
                    row = separator.split(line);
                    addSampleData(row, phenoFilesSetting, flag, covariables);
                }
            } catch (IOException e) {
                throw new RuntimeException(e);
            }
        }

        private void addSampleData(List<Bytes> row, PhenoFilesSetting phenoFilesSetting, String flag, DoubleDList[] covariables) {
            switch (flag) {
                case "train":
                    phenoFilesSetting.trainUIDs.add(row.get(IID_COLUMN_INDEX).toString());
                    phenoFilesSetting.trainPhenotypes.add(row.get(phenoFilesSetting.phenotypeNameIndex).parseTextToDouble());
                    if (phenoFilesSetting.covariableNames != null) {
                        for (int i = 0; i < phenoFilesSetting.covariableNameIndexes.length; i++) {
                            covariables[i].add(row.get(phenoFilesSetting.covariableNameIndexes[i]).parseTextToDouble());
                        }
                    }
                    break;
                case "test":
                    phenoFilesSetting.testUIDs.add(row.get(IID_COLUMN_INDEX).toString());
                    phenoFilesSetting.testPhenotypes.add(row.get(phenoFilesSetting.phenotypeNameIndex).parseTextToDouble());
                    if (phenoFilesSetting.covariableNames != null) {
                        for (int i = 0; i < phenoFilesSetting.covariableNameIndexes.length; i++) {
                            covariables[i].add(row.get(phenoFilesSetting.covariableNameIndexes[i]).parseTextToDouble());
                        }
                    }
                    break;
                case "predict":
                    phenoFilesSetting.predictUIDs.add(row.get(IID_COLUMN_INDEX).toString());
                    if (phenoFilesSetting.covariableNames != null) {
                        for (int i = 0; i < phenoFilesSetting.covariableNameIndexes.length; i++) {
                            covariables[i].add(row.get(phenoFilesSetting.covariableNameIndexes[i]).parseTextToDouble());
                        }
                    }
                    break;
                default:
                    throw new IllegalArgumentException("Unknown flag: " + flag);
            }
        }

    }

    private static int findColumnIndex(List<Bytes> cells, String columnName, LiveFile file) {
        for (int i = 0; i < cells.size(); i++) {
            if (cells.get(i).toString().equals(columnName)) {
                return i;
            }
        }
        throw new ParameterException("Column \"" + columnName + "\" does not exist in " + file + "!");
    }

}
