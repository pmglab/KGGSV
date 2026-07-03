package edu.sysu.pmglab.io;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.GZIPReaderStream;
import edu.sysu.pmglab.io.reader.ReaderStream;
import edu.sysu.pmglab.io.text.reader.CustomSeparator;
import edu.sysu.pmglab.io.text.reader.ISeparator;
import edu.sysu.pmglab.kgg.io.OrderSeparator;
import edu.sysu.pmglab.kgg.option.KggBooleanOption;

import java.io.IOException;
import java.util.Objects;

/**
 * 通用 phenotype 输入文件定义，用于 SNV/SV 共享字段与列索引解析逻辑。
 */
public class InputPhenotypeFileSet {
    public String[] phenotypeNames = null;
    public String[] covariableNames = null;
    public LiveFile file;
    public String missingLabel;
    public int[] phenotypeNameIndex = null;
    public int[] covariableNameIndexes;
    public boolean compositeSubjectID;

    /**
     * 构造输入定义对象。
     *
     * @param file phenotype 文件
     * @param phenotypeName 目标 phenotype 名称数组
     * @param covariableNames 协变量名称数组
     * @param compositeSubjectID 是否使用 FID+IID 作为复合 ID
     * @param missingLabel 缺失值标签
     */
    public InputPhenotypeFileSet(LiveFile file, String[] phenotypeName, String[] covariableNames, boolean compositeSubjectID, String missingLabel) {
        this.file = file;
        this.phenotypeNames = phenotypeName;
        this.covariableNames = covariableNames;
        this.compositeSubjectID = compositeSubjectID;
        this.missingLabel = missingLabel;
    }

    /**
     * 通过路径构造输入定义对象。
     *
     * @param filePath 文件路径
     * @throws IOException 路径无效时抛出
     */
    public InputPhenotypeFileSet(String filePath) throws IOException {
        this.file = LiveFile.of(filePath);
        this.compositeSubjectID = false;
    }

    /**
     * 获取文件句柄。
     *
     * @return LiveFile
     */
    public LiveFile getFile() {
        return file;
    }



    public int hashCodeSetting() {
        //Sometimes, we only change the phenotypes not the subject IDs, so it is not necessarily to redo
        return Objects.hash(compositeSubjectID);
        //return Objects.hash(file.hashCode(), compositeSubjectID);
    }

    public int hashCodeBinaryPhenotype() {
        return hashCodeBinaryPhenotype(GlobalPedIndividuals::isBinaryPhenotypes);
    }


    /**
     * 计算“二分类 phenotype 子集”相关哈希。
     *
     * @param checker 二分类检查器
     * @return hash
     */
    public int hashCodeBinaryPhenotype(BinaryPhenotypeChecker checker) {
        StringBuilder sb = new StringBuilder(256);
        if (phenotypeNames != null && phenotypeNames.length > 0) {
            for (int i = 0; i < phenotypeNames.length; i++) {
                if (checker != null && checker.isBinaryPhenotype(i)) {
                    sb.append(phenotypeNames[i]);
                }
            }
        }
        return Objects.hash(sb);
    }

    /**
     * 解析表头并填充 phenotype / covariate 索引。
     *
     * @param file 输入文件
     * @param fileSet 待填充对象
     * @param separator 分隔符策略
     * @param supportGzip 是否支持 gzip 输入
     * @throws IOException 读取失败时抛出
     */
    public static void processHeader(LiveFile file, InputPhenotypeFileSet fileSet, ISeparator separator, boolean supportGzip) throws IOException {
        try (ReaderStream fs = new ReaderStream(supportGzip && FileUtils.isGZCompressed(file) ? new GZIPReaderStream(file) : file.openReaderStream())) {
            Bytes line = fs.readline();
            DList<Bytes> cells = new CustomSeparator(separator).split(line);

            if (fileSet.phenotypeNames != null) {
                fileSet.phenotypeNameIndex = new int[fileSet.phenotypeNames.length];
                for (int i = 0; i < fileSet.phenotypeNameIndex.length; i++) {
                    fileSet.phenotypeNameIndex[i] = findColumnIndex(cells, fileSet.phenotypeNames[i].trim(), file);
                }
            }
            if (fileSet.covariableNames != null) {
                fileSet.covariableNameIndexes = new int[fileSet.covariableNames.length];
                for (int i = 0; i < fileSet.covariableNames.length; i++) {
                    fileSet.covariableNameIndexes[i] = findColumnIndex(cells, fileSet.covariableNames[i], file);
                }
            }
        }
    }

    private static int findColumnIndex(DList<Bytes> cells, String columnName, LiveFile file) {
        for (int i = 0; i < cells.size(); i++) {
            if (cells.get(i).toString().equals(columnName)) {
                return i;
            }
        }
        throw new ParameterException("Column \"" + columnName + "\" does not exist in " + file + "!");
    }

    /**
     * 二分类 phenotype 判定接口。
     */
    public interface BinaryPhenotypeChecker {
        boolean isBinaryPhenotype(int index);
    }


    public static class Converter implements IDynamicConverter<InputPhenotypeFileSet> {

        @Override
        public InputPhenotypeFileSet convert(String name, ArgumentBinding options) {
            try {
                // Parse options
                String[] phenotypeNames = null;
                String[] covariableNames = null;
                boolean composite = false;
                String fileName = options.get("file");
                String phenotypeNameOption = options.get("pheno");
                String covariableNamesOption = options.get("covar");
                String compositeOption = options.get("composite");
                String missingLabel = options.get("missing");


                if (phenotypeNameOption != null && !phenotypeNameOption.trim().isEmpty()) {
                    phenotypeNames = phenotypeNameOption.split(",");
                }
                if (covariableNamesOption != null && !covariableNamesOption.trim().isEmpty()) {
                    covariableNames = covariableNamesOption.split(",");
                }

                composite = KggBooleanOption.parseOptional(compositeOption, false, "composite");

                // Create file set
                LiveFile file = LiveFile.of(fileName);
                InputPhenotypeFileSet fileSet = new InputPhenotypeFileSet(
                        file, phenotypeNames, covariableNames, composite, missingLabel);

                // Process header to find column indexes
                processHeader(file, fileSet, new OrderSeparator(), true);

                return fileSet;
            } catch (IOException e) {
                throw new ParameterException("Invalid parameter \"" + name +
                        "\": cannot get file object from " + options.get("file"));
            }
        }

    }
}
