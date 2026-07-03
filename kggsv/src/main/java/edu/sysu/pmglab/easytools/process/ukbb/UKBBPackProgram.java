package edu.sysu.pmglab.easytools.process.ukbb;

import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.commandparser.CommandProgram;
import edu.sysu.pmglab.commandparser.annotation.OptionBundle;
import edu.sysu.pmglab.executor.Workflow;
import edu.sysu.pmglab.kgg.option.RuntimeOptions;
import edu.sysu.pmglab.kggsv.setting.command.ResultOutputGroup;
import edu.sysu.pmglab.kggsv.setting.command.SVFileSetInputGroup;
import edu.sysu.pmglab.kggsv.setting.command.VCFQCOptions;
import edu.sysu.pmglab.kggsv.task.ConvertConcatVCF2SDFTask;

import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-12-10 14:31
 * @description
 */
public class UKBBPackProgram extends CommandProgram {
    @OptionBundle
    RuntimeOptions runtimeGroupOption = new RuntimeOptions();
    @OptionBundle
    SVFileSetInputGroup vcfInputOption = new SVFileSetInputGroup();
    @OptionBundle
    ResultOutputGroup resultOutputOption = new ResultOutputGroup();
    @OptionBundle
    VCFQCOptions vcfqcOptions = new VCFQCOptions();

    public static void main(String[] args) throws IOException {
        // PL QG FT
        UKBBPackProgram ukbbPackProgram = new UKBBPackProgram().parse(args);
        Workflow workflow = new Workflow(ukbbPackProgram.runtimeGroupOption.threads);
        workflow.addTask(new ConvertConcatVCF2SDFTask(
                ukbbPackProgram.runtimeGroupOption.threads,
                ukbbPackProgram.vcfInputOption,
                ukbbPackProgram.vcfqcOptions,
                ukbbPackProgram.resultOutputOption.output,
                true
        ));
        workflow.execute();
        workflow.clearTasks();
        LogBackOptions.getRootLogger().info("Finish UKBB Packer.");
    }
}
