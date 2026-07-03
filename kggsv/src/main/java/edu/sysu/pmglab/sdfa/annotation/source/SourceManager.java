package edu.sysu.pmglab.sdfa.annotation.source;

import edu.sysu.pmglab.easytools.container.sv.SDFManager;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.annotation.output.SourceOutputManager;

import java.io.IOException;
import java.util.HashMap;
import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2024-09-08 20:21
 * @description
 */
public class SourceManager {
    LinkedSet<Source> sources = new LinkedSet<>();
    Map<String, Source> fileNameMap = new HashMap<>();
    private static final SourceManager instance = new SourceManager();

    private SourceManager() {

    }

    public static void switchToWrite() throws IOException {
        for (Source source : instance.sources) {
            SourceOutputManager.addSourceOutput(source);
        }
    }

    public DList<ITask> loadSource() {
        int size = sources.size();
        DList<ITask> tasks = DList.init(size);
        for (int i = 0; i < size; i++) {
            int finalI = i;
            tasks.add(((status, context) -> sources.valueOf(finalI).buildIntervalTree()));
        }
        return tasks;
    }

    public DList<ITask> annotateTask(int startFileIndex, int endFileIndex) {
        SDFManager sdfManager = SDFManager.getInstance();
        int size = sdfManager.numOfFileSize();
        DList<ITask> tasks = DList.init();
        for (int i = 0; i < sources.size(); i++) {
            Source source = sources.valueOf(i);
            for (int j = startFileIndex; j < Math.min(size, endFileIndex); j++) {
                DList<ITask> annotateTasks = source.annotate(sdfManager.getByIndex(j));
                if (annotateTasks != null && !annotateTasks.isEmpty()) {
                    tasks.addAll(annotateTasks);
                }
            }
        }
        return tasks;
    }

    public Source getSourceByIndex(int index) {
        return sources.valueOf(index);
    }

    public Source getSourceByFile(String fileName) {
        return fileNameMap.get(fileName);
    }

    public static SourceManager getManager() {
        return instance;
    }

    /**
     * add source into output manager
     *
     * @param source
     */
    public synchronized static void addSource(LiveFile configPth, Source source) {
        instance.fileNameMap.put(source.getFile().name(), source);
        instance.sources.add(source.setSourceID(instance.sources.size()));
    }

    public static int numOfSource() {
        return instance.sources.size();
    }

    public void clearAllSources() {
        sources = new LinkedSet<>();
        fileNameMap.clear();
    }

    public void addExtraSource(Source source) {
        sources.add(source);
    }

    public void clearSourceContent() {
        for (Source source : sources) {
            source.clearSourceContent();
        }
    }
}
