package edu.sysu.pmglab.io;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.kgg.io.InputOutputCollector;
import edu.sysu.pmglab.io.livefile.LiveFile;

import java.util.HashSet;
import java.util.Set;

/**
 * 输入与输出文件管理
 */
public enum OutputFileNameSet {
    INSTANCE;

    public static final Set<String> availableFileNameSet = new HashSet<>();
    /**
     * 注释文件 (关联到同一个中间结果)
     */
    private static String annotationFileName = "variants.annot.hg38.gecc";
    private static String annotationGtyFileName = "variants.annot.gty.hg38.gecc";
    private static String annotationFileNameNoExtension = "variants.annot.hg38";
    /**
     * 输出文件
     */
    private static String outputFileName = "variants.hg38.tsv.bgz";

    public static Bytes collectFiles(String filePath, DList<LiveFile> inputFiles) {
        return InputOutputCollector.collectFiles(filePath, inputFiles, availableFileNameSet, true, true);
    }

    public static void setAnnotationFileName(String annotationFileName) {
        OutputFileNameSet.annotationFileName = annotationFileName;
    }

    public static void setAnnotationGtyFileName(String annotationGtyFileName) {
        OutputFileNameSet.annotationGtyFileName = annotationGtyFileName;
    }

    public static void setAnnotationFileNameNoExtension(String annotationFileNameNoExtension) {
        OutputFileNameSet.annotationFileNameNoExtension = annotationFileNameNoExtension;
    }

    public static void setOutputFileName(String outputFileName) {
        OutputFileNameSet.outputFileName = outputFileName;
    }

    /**
     * 获取注释中间文件
     *
     * @return 注释中间文件
     */
    public static String getAnnotationFileName() {
        return annotationFileName;
    }

    public static String getAnnotationFileNameNoExtension() {
        return annotationFileNameNoExtension;
    }

    public static String getAnnotationGtyFileName() {
        return annotationGtyFileName;
    }

    /**
     * 获取输出文件
     *
     * @return 输出文件
     */
    public static String getOutputFileName() {
        return outputFileName;
    }


}
