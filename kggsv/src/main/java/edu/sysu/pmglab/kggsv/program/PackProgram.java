package edu.sysu.pmglab.kggsv.program;

import edu.sysu.pmglab.RuntimeProperty;
import edu.sysu.pmglab.commandparser.CommandOption;
import edu.sysu.pmglab.commandparser.CommandParser;
import edu.sysu.pmglab.commandparser.annotation.OptionBundle;
import edu.sysu.pmglab.executor.Executor;
import edu.sysu.pmglab.io.Channel;
import edu.sysu.pmglab.kggsv.task.CollectSDFTask;
import edu.sysu.pmglab.kggsv.task.ConvertConcatVCF2SDFTask;
import edu.sysu.pmglab.kggsv.KGGSubProgram;
import edu.sysu.pmglab.kggsv.SetupApplication;
import edu.sysu.pmglab.kggsv.Utility;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import java.io.File;
import java.io.IOException;


/**
 * @author Wenjie Peng
 * @create 2026-01-29 15:23
 * @description
 */
public class PackProgram extends KGGSubProgram {

    private static final Logger logger = LoggerFactory.getLogger(PackProgram.class);

    @OptionBundle
    private final GeneralIOOptions generalIOOptions = new GeneralIOOptions();

    @Override
    protected void onPrepare(CommandParser parser) {
        parser.addOption(CommandOption.flag("pop-pack").hidden(true).build());
    }

    public static void main(String[] args) throws IOException {
        Channel.addChannel(RuntimeProperty.WORKSPACE_PATH.getCanonicalPath());
        System.out.println((new File(SetupApplication.class.getProtectionDomain().getCodeSource().getLocation().getFile())).getParentFile());
    }

    public static void execute(String... args) throws Exception, Error {
        PackProgram program = new PackProgram().parse(args);
        if (program.isHelp()) {
            logger.info("\n{}", program.usage());
            return;
        }
        // Recognize output as a workspace
        File workspace = program.value("--output");
        Utility.setCacheLog(workspace);
        logger.info("\n{}", program.summary());
        // Initializing Executor Objects
        Executor workflow = new Executor();

        workflow.execute();
        workflow.clearTasks();
        // conversion for all VCF files
        if (!program.generalIOOptions.getSVInputFileGroup().inputOnePack()) {
            workflow.addTask(new ConvertConcatVCF2SDFTask(program.generalIOOptions, program.generalIOOptions.getVcfqcOptions(), workspace, true));
        }
        workflow.execute();
        workflow.clearTasks();
        // compress all SDF files into one packer file
//        workflow.addTask(new CollectSDFTask(program.generalIOOptions, workspace, true, program.generalIOOptions.runtimeGroup.threads));
//        workflow.execute();
//        workflow.clearTasks();

        File inputFile = workflow.getParam("AnnotationBaseVariantSet");
        logger.info("The final results of packed SVs are saved in {}.", inputFile.getCanonicalPath());
    }
}
