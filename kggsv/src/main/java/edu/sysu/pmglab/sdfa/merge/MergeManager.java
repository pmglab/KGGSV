package edu.sysu.pmglab.sdfa.merge;

import edu.sysu.pmglab.easytools.container.sv.SDFManager;
import edu.sysu.pmglab.easytools.container.sv.SingleSDFManager;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.sdfa.merge.manner.ContigMerger;
import edu.sysu.pmglab.sdfa.merge.method.MultiCSVMerger;
import edu.sysu.pmglab.sdfa.merge.output.GlobalMergeResultWriter;
import edu.sysu.pmglab.sdfa.merge.output.MultiCSVOutputter;
import edu.sysu.pmglab.sdfa.merge.output.MultiSSVOutputter;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;
import gnu.trove.map.hash.TIntObjectHashMap;
import edu.sysu.pmglab.sdfa.genome.SV;

import java.io.File;
import java.io.IOException;
import java.util.Collection;
import java.util.Iterator;


/**
 * @author Wenjie Peng
 * @create 2024-10-04 02:01
 * @description
 */
public class MergeManager {
    int fileSize;
    File outputDir;
    SDFReaderMode readerMode;
    DList<ContigMerger> contigMergerList;
    GlobalMergeResultWriter globalMergeResultWriter;
    LinkedSet<String> globalContigNameList = new LinkedSet<>();

    private static MergeManager instance;

    private MergeManager(int threads, File outputDir) throws IOException {
        setOutputDir(outputDir);
        this.contigMergerList = DList.init(threads);
        SDFManager sdsvManager = SDFManager.getInstance();
        int fileSize = sdsvManager.numOfFileSize();
        this.fileSize = fileSize;
        for (int i = 0; i < threads; i++) {
            contigMergerList.add(new ContigMerger(globalMergeResultWriter));
        }
        MultiSSVOutputter.initSupportRecords(fileSize);
        MultiSSVOutputter.DEFAULT_SSV_MERGED_OUTPUT.initCacheGenotypes(fileSize);
        Collection<MultiSSVOutputter> values = MultiSSVOutputter.outputter.values();
        for (MultiSSVOutputter value : values) {
            value.initCacheGenotypes(fileSize);
        }

        MultiCSVOutputter.initSupportRecords(fileSize);
//        MultiCSVOutputter.DEFAULT_CSV_MERGED_OUTPUT.initCacheGenotypes(fileSize);
//        Collection<MultiCSVOutputter> values1 = MultiCSVOutputter.outputter.values();
//        Iterator<MultiCSVOutputter> iterator1 = values1.iterator();
//        while (iterator.hasNext()){
//            iterator1.next().initCacheGenotypes(fileSize);
//        }
        collectValidContigList();
    }

    public static MergeManager getInstance() {
        return instance;
    }

    public static MergeManager init(int threads, File outputDir) throws IOException {
        if (instance == null) {
            instance = new MergeManager(threads, outputDir);
        }
        return instance;
    }

    public DList<ITask> mergeSSVTasks(int startContigIndex, int endContigIndex) {
        DList<ITask> tasks = DList.init();
        for (int i = startContigIndex; i < endContigIndex; i++) {
            String contigName = globalContigNameList.valueOf(i);
            int finalI = i;
            tasks.add(((status, context) -> {
                ContigMerger contigMerger = contigMergerList.get(finalI - startContigIndex)
                        .init(contigName, readerMode);
                contigMerger.merge();
            }));
        }
        return tasks;
    }

    public ITask mergeCSVTask() {
        return ((status, context) -> {
            TIntObjectHashMap<DList<SV>> collectedCSVOfDiffType = new TIntObjectHashMap<>();
            // collect all csvs into container -> collectedCSVOfDiffType
            LinkedSet<SingleSDFManager> singleSDFManagerSet = SDFManager.getInstance().getFileManagers();
            for (int i = 0; i < fileSize; i++) {
                TIntObjectHashMap<SV> csvMarkerMap = singleSDFManagerSet.valueOf(i).getReader().getCSVMarkerMap();
                if (csvMarkerMap.isEmpty()) {
                    continue;
                }
                Collection<SV> svs = csvMarkerMap.valueCollection();
                Iterator<SV> iterator = svs.iterator();
                DList<SV> svsOfSameType;
                while (iterator.hasNext()) {
                    SV sv = iterator.next();
                    if (!sv.completeCollection()) {
                        continue;
                    }
                    int typeIndex = sv.getType().getIndex();
                    if (!collectedCSVOfDiffType.containsKey(typeIndex)) {
                        svsOfSameType = DList.init();
                        collectedCSVOfDiffType.put(typeIndex, svsOfSameType);
                    } else {
                        svsOfSameType = collectedCSVOfDiffType.get(typeIndex);
                    }
                    svsOfSameType.add(sv);
                }
            }
            if (!collectedCSVOfDiffType.isEmpty()) {
                ByteStream cache = new ByteStream();
                Iterator<DList<SV>> iterator = collectedCSVOfDiffType.valueCollection().iterator();
                while (iterator.hasNext()) {
                    DList<SV> value = iterator.next();
                    value.sort(SV::compareTo);
                    DList<SV> complexSVS = DList.init();
                    // init
                    SV firstComplexSV = value.popFirst();
                    String nameOfType = firstComplexSV.getType().getName();
                    MultiCSVMerger csvMerger = MultiCSVMerger.getByDefault(nameOfType);
                    MultiCSVOutputter csvOutputter = MultiCSVOutputter.getByDefault(nameOfType);
                    complexSVS.add(firstComplexSV);
                    while (!value.isEmpty()) {
                        SV complexSV = value.popFirst();
                        boolean merge = csvMerger.merge(complexSV, complexSVS);
                        if (!merge) {
                            csvOutputter.outputTo(complexSVS, cache);
                            globalMergeResultWriter.unsafeWrite(cache.asBytes(false));
                            cache.clear();
                            complexSVS.clear();
                        }
                        complexSVS.add(complexSV);
                    }
                    // check the remaining csv in container
                    if (!complexSVS.isEmpty()) {
                        csvOutputter.outputTo(complexSVS, cache);
                        globalMergeResultWriter.unsafeWrite(cache.asBytes(false));
                        cache.clear();
                        complexSVS.clear();
                    }
                }
            }
        });
    }

    public IntInterval check(int startContigIndex, int endContigIndex) {
        if (startContigIndex >= globalContigNameList.size()) {
            return null;
        }
        endContigIndex = Math.min(endContigIndex, globalContigNameList.size());
        return new IntInterval(startContigIndex, endContigIndex);
    }

    public MergeManager setOutputDir(File outputDir) throws IOException {
        this.outputDir = outputDir;
        this.globalMergeResultWriter = GlobalMergeResultWriter.init(outputDir);
        return this;
    }

    public void collectValidContigList() {
        SDFManager instance = SDFManager.getInstance();
        LinkedSet<SingleSDFManager> fileManagers = instance.getFileManagers();
        for (SingleSDFManager fileManager : fileManagers) {
            DList<String> validContigNames = fileManager.getReader().getValidContigNames();
            this.globalContigNameList.addAll(validContigNames);
        }
    }

    public MergeManager setReaderMode(SDFReaderMode readerMode) {
        this.readerMode = readerMode;
        return this;
    }

}
