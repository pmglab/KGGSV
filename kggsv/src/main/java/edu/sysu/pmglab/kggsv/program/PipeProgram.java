package edu.sysu.pmglab.kggsv.program;


import edu.sysu.pmglab.RuntimeProperty;
import edu.sysu.pmglab.commandparser.CommandOption;
import edu.sysu.pmglab.commandparser.CommandParser;
import edu.sysu.pmglab.commandparser.OptionValues;
import edu.sysu.pmglab.commandparser.annotation.OptionBundle;
import edu.sysu.pmglab.commandparser.formatter.ParseFormatter;
import edu.sysu.pmglab.executor.Executor;
import edu.sysu.pmglab.io.Channel;
import edu.sysu.pmglab.io.genomic.GenomicInput;
import edu.sysu.pmglab.kgg.option.AnnotationOptions;
import edu.sysu.pmglab.kggsv.KGGSubProgram;
import edu.sysu.pmglab.kggsv.SetupApplication;
import edu.sysu.pmglab.kggsv.Utility;
import edu.sysu.pmglab.kggsv.setting.AssociationOptions;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;
import edu.sysu.pmglab.kggsv.task.*;
import edu.sysu.pmglab.kggsv.task.annotate.PackerIndexedAnnotateTask;
import edu.sysu.pmglab.kggsv.task.merge.gene.IndividualForGeneCenteredMerge;
import edu.sysu.pmglab.kggsv.task.merge.gene.PanAnnotationCalculateTask;
import edu.sysu.pmglab.kggsv.task.merge.individual.BatchBinMergeTask;
import edu.sysu.pmglab.kggsv.task.stat.GeneAssocTask;
import edu.sysu.pmglab.kggsv.task.stat.SVAssocTask;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import java.io.File;
import java.io.IOException;

import static edu.sysu.pmglab.kgg.KggAppRuntime.GlobalLogger;

public class PipeProgram extends KGGSubProgram {

    private static final Logger logger = LoggerFactory.getLogger(PipeProgram.class);

    @OptionBundle
    private final GeneralIOOptions generalIOOptions = new GeneralIOOptions();

    @OptionBundle()
    private final AnnotationOptions annotationOptions = new AnnotationOptions();
    @OptionBundle
    private final AssociationOptions associationOptions = new AssociationOptions();

    public static void main(String[] args) throws IOException {
        Channel.addChannel(RuntimeProperty.WORKSPACE_PATH.getCanonicalPath());
        System.out.println((new File(SetupApplication.class.getProtectionDomain().getCodeSource().getLocation().getFile())).getParentFile());
    }

    public static void processFromSDF(PipeProgram program, Executor workflow, File workspace) throws IOException {
        // conversion for all VCF files
        if (!program.generalIOOptions.getSVInputFileGroup().inputOnePack()) {
            workflow.addTask(new ConvertConcatVCF2SDFTask(program.generalIOOptions, program.generalIOOptions.getVcfqcOptions(), workspace, true));
        }
        workflow.execute();
        workflow.clearTasks();
        // compress all SDF files into one packer file
        workflow.addTask(new CollectSDFTask(program.generalIOOptions, workspace, true, program.generalIOOptions.runtimeGroup.threads));
        workflow.execute();
        workflow.clearTasks();
        // merge SVs at one level
        if (program.generalIOOptions.geneLevelMerge()) {
            // annotate packer
            workflow.addTask(new PackerIndexedAnnotateTask(workspace, program.generalIOOptions, true));
            workflow.execute();
            workflow.clearTasks();
            // calculate pan-annotation file
            workflow.addTask(new PanAnnotationCalculateTask(workspace, program.generalIOOptions, true));
            workflow.execute();
            workflow.clearTasks();
            workflow.addTask(new GeneAssocTask(workspace, program.generalIOOptions, program.associationOptions.associationOptionSetting, true));
            workflow.execute();
            workflow.clearTasks();
        } else {
            workflow.addTask(new BatchBinMergeTask(workspace, program.generalIOOptions, true));
            workflow.execute();
            workflow.clearTasks();
            workflow.addTask(new RegenotypeTask(workspace, program.generalIOOptions, true));
            workflow.execute();
            workflow.clearTasks();
            processFromECC(program, workflow, workspace);
        }
    }

    public static void processFromECC(PipeProgram program, Executor workflow, File workspace) throws IOException {
        boolean needGty = program.generalIOOptions.getOutputResultGroup().outputGtyFormat != null;
        needGty = needGty || program.generalIOOptions.getPhenotypeInputGroup().phenotypeFileSet != null;
        workflow.addTask(new GenerateAnnotationBaseECCTask(workspace, program.generalIOOptions, needGty));
        workflow.execute();
        workflow.clearTasks();
        workflow.addTask(new CaseControlSummaryQCTask(workspace, program.generalIOOptions, true));
        workflow.execute();
        workflow.clearTasks();
        if (program.associationOptions.associationOptionSetting != null) {
            workflow.addTask(new SVAssocTask(workspace, program.generalIOOptions, program.associationOptions.associationOptionSetting, program.associationOptions.pCut, true));
            workflow.execute();
            workflow.clearTasks();
        }
        if (!program.annotationOptions.noGeneFeature && program.annotationOptions.geneDatabase != null) {
            workflow.addTask(new GeneFeatureAnnotationECCTask(program.annotationOptions, program.generalIOOptions.runtimeGroup.threads,
                    workspace, true));
            workflow.execute();
            workflow.clearTasks();
        }
        workflow.addTask(new OutputTSVTask(workspace, program.generalIOOptions, false));
        workflow.execute();
        workflow.clearTasks();
    }

    public static void execute(String... args) throws Exception, Error {
        PipeProgram program = new PipeProgram().parse(args);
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
        GenomicInput<?>[] eccFiles = program.generalIOOptions.getInputGtyFiles();
        BatchBinMergeTask.setExcludedRegions(program.generalIOOptions.genomicQCOptions.excludedRegions);
        IndividualForGeneCenteredMerge.setExcludedRegions(program.generalIOOptions.genomicQCOptions.excludedRegions);
        if (eccFiles == null || eccFiles.length == 0) {
            processFromSDF(program, workflow, workspace);
        } else {
            processFromECC(program, workflow, workspace);
        }
        File inputFile = workflow.getParam("AnnotationBaseVariantSet");
        Long finalVariantNum = workflow.getParam("FinalVariantNum");
        GlobalLogger.info("The final results of {} SVs are saved in {}.", finalVariantNum, inputFile.getCanonicalPath());
    }

    @Override
    protected void onPrepare(CommandParser parser) {
        parser.addDocument("Usage", "pop-pipe <input> <input> ... -o <output> [options]");
        parser.addDocument("About", "Run multiple sequential analysis including QC, packing merging, association and annotation for a cohort or population sample.");
        parser.addOption(CommandOption.flag("pop-pipe").hidden(true).build());
    }

    @Override
    protected ParseFormatter onSummary(CommandParser parser, OptionValues values, String[] args) {
        ParseFormatter parent = super.onSummary(parser, values, args);

        return parent;
    }
}