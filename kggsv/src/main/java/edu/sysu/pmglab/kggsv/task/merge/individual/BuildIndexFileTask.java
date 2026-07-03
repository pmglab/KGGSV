package edu.sysu.pmglab.kggsv.task.merge.individual;

import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.Workflow;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kggsv.Utility;
import edu.sysu.pmglab.kggsv.setting.command.merge.sv.MergeMethod;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.IndexFile;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.IndexFileBuilder;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.bin.BinManager;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.bin.CreateBinConfig;
import edu.sysu.pmglab.kggsv.task.merge.individual.method.output.DefaultMergedSVECCOutputRule;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.packer.TaggedFile;
import edu.sysu.pmglab.progressbar.ProgressBar;

import java.io.File;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.atomic.LongAdder;

/**
 * @author Wenjie Peng
 * @create 2025-11-09 22:51
 * @description
 */
public class BuildIndexFileTask implements ITask {
    public static final String SUFFIX = "sv.base.hg38.index.pack";
    public static LongAdder excludeSVNum = new LongAdder();
    int threads;
    File outputFile;
    File outputDirPath;
    File inputSDFPackerFile;
    LiveFile inputSDFPackerIndex;
    boolean silent = false;
    Map<Chromosome, IntIntervalTree<Void>> excludedRegions;
    String mergeMethod;
    Workflow workflow;
    int numOfMaxLoadedSV;


    public BuildIndexFileTask(int threads, File outputFile, File outputDirPath, File inputSDFPackerFile,
                              LiveFile inputSDFPackerIndex, int numOfMaxLoadedSV, String mergeMethod, Map<Chromosome, IntIntervalTree<Void>> excludedRegions) {
        this.threads = threads;
        this.outputFile = FileUtils.getSubFile(outputFile, SUFFIX);
        this.outputDirPath = outputDirPath;
        this.inputSDFPackerFile = inputSDFPackerFile;
        this.inputSDFPackerIndex = inputSDFPackerIndex;
        this.numOfMaxLoadedSV = numOfMaxLoadedSV;
        this.mergeMethod = mergeMethod;
        this.excludedRegions = excludedRegions;
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        int count = 0, index = 0;
        Workflow workflow = this.workflow == null ? new Workflow(threads) : this.workflow;

        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        if (updatedVariantSet == null) {
            updatedVariantSet = false;
        }
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(
                this.getClass().getName(),
                Utility.MD5File(inputSDFPackerFile, inputSDFPackerIndex), digest());
        Optional<File> outputPathOpt = KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);

        if (!updatedVariantSet && outputPathOpt.isPresent() && outputFile.exists()) {
            Packer packer = new Packer();
            String path = outputFile.getCanonicalPath();
            packer.unpack(LiveFile.of(path), LiveFile.exists(outputFile + ".pix") ? LiveFile.of(outputFile + ".pix") : null);
            BinManager binManager = BinManager.init(packer.size(), numOfMaxLoadedSV);
            for (int i = 0; i < packer.size(); i++) {
                binManager.set(i, IndexFile.initFromIndexFile(i, packer.get(i)));
            }
            return;
        }
        Packer inputSDFPacker = new Packer().unpack(LiveFile.of(inputSDFPackerFile.getCanonicalPath()), inputSDFPackerIndex);
        int numOfEntries = inputSDFPacker.size();
        if (updatedVariantSet || outputPathOpt.isEmpty() || !outputFile.exists()) {
            ProgressBar bar =
                    silent ? null :
                            new ProgressBar.Builder()
                                    .setBarRenderer("Build Index Speed", "file")
                                    .setInitialMax(numOfEntries)
                                    .start();
            IndexFileBuilder indexFileBuilder = new IndexFileBuilder(outputDirPath.getPath(), new CreateBinConfig());
            DList<File> allIndexFile = DList.wrap(new File[inputSDFPacker.size()]);
            while (index < numOfEntries) {
                if (count != threads) {
                    int finalI = index;
                    workflow.addTask(((statusVar, contextVar) -> {
                        allIndexFile.set(finalI, indexFileBuilder.buildIndexFile(inputSDFPacker.get(finalI)));
                        if (bar != null) {
                            bar.step(1);
                        }
                    }));
                    count++;
                    index++;
                    continue;
                }
                workflow.execute();
                workflow.clearTasks();
                count = 0;
            }
            workflow.execute();
            workflow.clearTasks();
            if (bar != null) {
                bar.close();
            }
            if (outputFile.exists()) {
                outputFile.delete();
                new File(outputFile.getCanonicalPath() + ".pix").delete();
            }
            Packer outputIndexFilePacker = new Packer();
            for (int i = 0; i < allIndexFile.size(); i++) {
                LiveFile liveFile = LiveFile.of(allIndexFile.get(i).getAbsolutePath());
                outputIndexFilePacker.add(TaggedFile.wrap(inputSDFPacker.get(i).name(), liveFile));
//                FileUtils.delete(liveFile.path());
            }
            outputIndexFilePacker.pack(outputFile.getCanonicalPath());
            for (int i = 0; i < allIndexFile.size(); i++) {
                allIndexFile.get(i).delete();
            }

            completeTaskResult.setOutputPath(this.outputFile);
            KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResult);
            context.put("UpdatedBaseVariantSet", true);
            context.put("AnnotationBaseVariantIndexSet", this.outputFile);
        } else {
            context.put("UpdatedBaseVariantSet", false);
            context.put("AnnotationBaseVariantIndexSet", this.outputFile);
        }


        Packer inputIndexFilePacker = new Packer().unpack(LiveFile.of(outputFile.getCanonicalPath()),
                LiveFile.exists(outputFile + ".pix") ? LiveFile.of(outputFile + ".pix") : null);
        BinManager binManager = BinManager.init(inputIndexFilePacker.size(), numOfMaxLoadedSV);
        ProgressBar start = new ProgressBar.Builder().setBarRenderer("Load Index Speed", "file")
                .setInitialMax(numOfEntries)
                .start();
        index = 0;
        count = 0;
        while (index < numOfEntries) {
            if (count != threads) {
                int finalI = index;
                workflow.addTask(((statusVar2, contextVar2) -> {
                    binManager.set(finalI, IndexFile.initFromIndexFile(finalI, inputIndexFilePacker.get(finalI)));
                    start.step(1);
                }));
                count++;
                index++;
                continue;
            }
            workflow.execute();
            workflow.clearTasks();
            count = 0;
        }
        workflow.execute();
        workflow.clearTasks();
        start.close();
    }

    public BuildIndexFileTask setWorkflow(Workflow workflow) {
        this.workflow = workflow;
        return this;
    }

    String digest() {
        String sb = MergeMethod.get(mergeMethod).digest() +
                "," +
                DefaultMergedSVECCOutputRule.COORDINATE_CALCULATE_METHOD +
                "," +
                (excludedRegions == null ? "." : excludedRegions.toString());
        return ITrack.digest(sb);
    }
}
