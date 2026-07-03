package edu.sysu.pmglab.kggsv.task.merge.individual.method;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.Workflow;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.kggsv.task.merge.individual.base.IndividualManager;
import edu.sysu.pmglab.kggsv.task.merge.individual.method.collection.ChromosomeSVCollection;
import edu.sysu.pmglab.kggsv.task.merge.individual.method.collection.MultiBinSSVCollector;
import edu.sysu.pmglab.kggsv.task.merge.individual.method.rule.SVTypeMergeRule;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.toolkit.SDFConcat;

import java.io.File;
import java.io.IOException;
import java.util.Collection;
import java.util.Enumeration;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.atomic.LongAdder;

/**
 * @author Wenjie Peng
 * @create 2025-11-05 11:11
 * @description
 */
public class MergeManager {
    String outputDir;
    String mergeMethod;
    private final ConcurrentHashMap<String, MergeAndOutputManagerForOneType> typeECCWriterMap = new ConcurrentHashMap<>();

    public static boolean retainMergeTrace = false;
    private static final MergeManager instance = new MergeManager();

    private static final ConcurrentHashMap<String, SVTypeMergeRule> SV_TYPE_MERGE_RULE_MAP = new ConcurrentHashMap<>();

    public static MergeManager getInstance() {
        return instance;
    }

    /**
     * 并行化不同的SV类型，然后合并SV并写出合并后的SV记录：
     * 1. 从收集器中提取所有EndPos小于mergeBin idealEnd的所有SV(会按照END排序)
     * 2. 收集后的SV先按照StartPos排序, 再按照合并规则依次弹出可合并的SV List
     * 3. 对可合并的SV List按照合并规则进行输出
     *
     * @param chromosomeSVCollectionInstance 当前染色体的收集器
     */
    public void mergeAndWriteParallel(ChromosomeSVCollection chromosomeSVCollectionInstance, int threadNum) throws IOException {
        MultiBinSSVCollector simpleSVCollector = chromosomeSVCollectionInstance.getSVCollector();
        ConcurrentHashMap<SVType, DList<StandardDecompositionSV>> simpleStandardDecompositionMap = simpleSVCollector.getSimpleStandardDecompositionMap();
        Enumeration<SVType> keys = simpleStandardDecompositionMap.keys();
        while (keys.hasMoreElements()) {
            SVType typeOfSV = keys.nextElement();
            String nameOfType = typeOfSV.getName();
            MergeAndOutputManagerForOneType manager = typeECCWriterMap.get(nameOfType);
            if (manager == null) {
                manager = new MergeAndOutputManagerForOneType(nameOfType, outputDir, threadNum, mergeMethod);
                typeECCWriterMap.put(nameOfType, manager);
            }
            DList<StandardDecompositionSV> svs = simpleSVCollector.getSimpleStandardizedSVWithinBinCoordinate(typeOfSV);
            if (svs == null || svs.isEmpty()) {
                continue;
            }
            SVTypeMergeRule mergeRule = SV_TYPE_MERGE_RULE_MAP.getOrDefault(nameOfType, manager.getMergeRule());
            mergeRule.init(svs);
            while (mergeRule.hasNext()) {
                DList<StandardDecompositionSV> mergedSVs = mergeRule.next();
                manager.init(mergedSVs);
                manager.writeOneMergedSV();
            }
        }
    }

    public MergeManager initOutputDir(String outputDir) {
        this.outputDir = outputDir;
        return this;
    }

    public MergeManager initMergeMethod(String mergeMethod) {
        this.mergeMethod = mergeMethod;
        return this;
    }

    public void finish() throws IOException {
        Collection<MergeAndOutputManagerForOneType> values = typeECCWriterMap.values();
        IndexableSet<String> individuals = IndividualManager.getInstance().getIndividuals();
        for (MergeAndOutputManagerForOneType value : values) {
            value.setIndividuals(individuals);
            // 写入chromosome range和info的keys
            value.writeOptions();
            value.close();
        }
    }

    /**
     * 将不同类型的合并结果文件进行有序拼接, 使用SDFConcat去合并即可
     */
    public File concatMergedRes(Workflow workflow) throws IOException {
        DList<File> files = DList.init();
        File file;
        for (MergeAndOutputManagerForOneType value : typeECCWriterMap.values()) {
            file=new File(value.getOutputFile());
            files.add(file);
        }
        SDFConcat sdfConcat = new SDFConcat(files, outputDir, OutputFileNameSet.getAnnotationFileName()).ignoreOutputLog();
        sdfConcat.submitTo(workflow);
        workflow.execute();
        workflow.clearTasks();
        for (MergeAndOutputManagerForOneType value : typeECCWriterMap.values()) {
            file=new File(value.getOutputFile());
            FileUtils.delete(file);
        }
        return sdfConcat.getOutputPath();
    }

    public static void retainMergeTrace() {
        retainMergeTrace = true;
    }

    public static synchronized void addMergeRule(String svType, SVTypeMergeRule mergeRule) {
        SV_TYPE_MERGE_RULE_MAP.put(svType, mergeRule);
    }
}
