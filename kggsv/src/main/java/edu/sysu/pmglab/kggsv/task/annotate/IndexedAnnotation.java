package edu.sysu.pmglab.kggsv.task.annotate;

import edu.sysu.pmglab.easytools.container.sv.SDFManager;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Pipeline;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.annotation.source.SourceManager;

import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-10-01 09:50
 * @description 为
 */
public class IndexedAnnotation extends Pipeline {
    int threads;
    IntInterval range;
    boolean finish = false;
    private static final IndexedAnnotation instance = new IndexedAnnotation();

    public DList<ITask> loadTasks(int index) {
        if (finish) {
            return null;
        }
        DList<ITask> tasks = DList.init();
        if (index == 0) {
            tasks.add(((status, context) -> {
                context.put(
                        ProgressBar.class,
                        new ProgressBar.Builder()
                                .setTextRenderer("Indexed Annotation Speed", "file")
                                .start()
                );
            }));
        }
        SDFManager sdsvManager = SDFManager.getInstance();
        int startFileIndex = threads * index;
        int endFileIndex = threads * (index + 1);
        range = sdsvManager.checkFileBoundary(startFileIndex, endFileIndex);
        if (range == null) {
            tasks.add((status, context) -> {
                ProgressBar bar = (ProgressBar) context.get(ProgressBar.class);
                if (bar != null) {
                    bar.close();
                }
                sdsvManager.finishAnnotatedPacker();
            });
            finish = true;
            return tasks;
        }
        // load svs from sdf
        tasks.addAll(sdsvManager.loadSVTask(range.start(), range.end()));
        return tasks;
    }

    public DList<ITask> annotateTasks() {
        DList<ITask> tasks = DList.init();
        SourceManager sourceManager = SourceManager.getManager();
        DList<ITask> annotateTasks = sourceManager.annotateTask(range.start(), range.end());
        if (annotateTasks != null && !annotateTasks.isEmpty()) {
            tasks.addAll(annotateTasks.toArray(new ITask[0]));
        }
        return tasks;
    }

    public DList<ITask> writeTasks() {
        DList<ITask> tasks = DList.init();
        SDFManager sdsvManager = SDFManager.getInstance();
        tasks.addAll(sdsvManager.writeTask(range.start(), range.end()));
        tasks.add(((status, context) -> {
            ProgressBar bar = (ProgressBar) context.get(ProgressBar.class);
            if (bar != null) {
                bar.step(range.end() - range.start());
            }
        }));
        return tasks;
    }

    public boolean isFinish() {
        return finish;
    }

    public IndexedAnnotation setThreads(int threads) {
        this.threads = threads;
        return this;
    }

    public IndexedAnnotation setAnnotatedPackerFile(String packerFile) throws IOException {
        SDFManager.getInstance().setAnnotatedPackerFile(packerFile);
        return this;
    }

    public static synchronized IndexedAnnotation getInstance() {
        return instance;
    }
}
