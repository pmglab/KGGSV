package edu.sysu.pmglab.sdfa.command;

import ch.qos.logback.classic.Logger;
import edu.sysu.pmglab.easytools.container.sv.SDFManager;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.commandparser.CommandProgram;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Pipeline;
import edu.sysu.pmglab.executor.Workflow;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.merge.MergeManager;
import edu.sysu.pmglab.sdfa.merge.output.GlobalMergeResultWriter;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;

import java.io.File;
import java.io.IOException;
import java.util.Objects;

/**
 * @author Wenjie Peng
 * @create 2024-09-14 22:16
 * @description
 */
public class MergeProgram extends CommandProgram {
    @Option(names = "merge", arity = 0)
    String merge;

    @Option(names = {"-t", "--threads"})
    int threads = 4;

    @Option(names = {"-dir", "-d"}, required = true)
    File inputDir;

    @Option(names = {"-o", "--output"}, required = true)
    File outputDir;

    public static void main(String[] args) throws IOException {
        MergeProgram options = new MergeProgram().parse(args);
        Logger logger = LogBackOptions.getRootLogger();
        if (options.isHelp()) {
            logger.info("\n{}", options.usage());
            return;
        } else {
            logger.info("\n{}", options);
        }
        // init parameters
        int threads = options.threads;
        File inputDir = options.inputDir;
        File outputDir = options.outputDir;

        // prepare sdf files
        Workflow workflow = new Workflow(threads);
        SDFManager sdsvManager = Objects.requireNonNull(SDFManager.of(inputDir))
                .setOutputDir(outputDir)
                .setReadOption(SDFReaderMode.MERGE);
        DList<Pipeline> pipelines = sdsvManager.parseToSDFFileTask();
        for (Pipeline pipeline : pipelines) {
            workflow.addTask(pipeline);
        }
        workflow.execute();
        workflow.clearTasks();
        // integrate multiple contig
        logger.info("Start to merge SVs among chromosomes");
        ProgressBar bar = new ProgressBar.Builder()
                .setTextRenderer("SV Merge Speed", "Chromosomes")
                .setInitialMax(Integer.MIN_VALUE)
                .start();

        // region add new merge methods
//        TwoSSVMerger.addSSVMerge(SVTypeSign.getStandardizedName("INS"), (var1, var2) -> false);
        // endregion

        MergeManager mergeManager = MergeManager.init(threads, outputDir).setReaderMode(SDFReaderMode.MERGE);
        mergeManager.collectValidContigList();

        // indexed merge
        int contigIndex = 0;
        while (true) {
            int startContigIndex = contigIndex * threads;
            int endContigIndex = (contigIndex + 1) * threads;
            IntInterval checkedRange = mergeManager.check(startContigIndex, endContigIndex);
            if (checkedRange == null) {
                // merging process of simple svs from all contig names are complete
                workflow.addTask(mergeManager.mergeCSVTask());
                workflow.execute();
                workflow.clearTasks();
                break;
            }
            endContigIndex = checkedRange.end();
            DList<ITask> tasks = mergeManager.mergeSSVTasks(startContigIndex, endContigIndex);
            for (ITask task : tasks) {
                workflow.addTask(task);
            }
            workflow.execute();
            workflow.clearTasks();
            workflow.addTask(mergeManager.mergeCSVTask());
            workflow.execute();
            workflow.clearTasks();
            contigIndex++;
            bar.step(endContigIndex - startContigIndex);
        }
        bar.close();
        GlobalMergeResultWriter globalMergeResultWriter = GlobalMergeResultWriter.getInstance();
        boolean success = globalMergeResultWriter.closeAndRename();
        File outputFilePath = globalMergeResultWriter.getOutputFilePath();
        if (success) {
            LogBackOptions.getRootLogger().info("Merge result is stored at " + outputFilePath);
        } else {
            LogBackOptions.getRootLogger().warn("Merge result is stored at " + outputFilePath);
        }
    }


}
