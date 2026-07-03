package edu.sysu.pmglab.sdfa.nagf;

import ch.qos.logback.classic.Logger;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.commandparser.CommandProgram;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Pipeline;
import edu.sysu.pmglab.executor.Workflow;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.nagf.annotate.IndexedGeneAnnotation;
import edu.sysu.pmglab.sdfa.nagf.numeric.PSTROutputManager;
import edu.sysu.pmglab.sdfa.nagf.numeric.output.AbstractOutputNumericFeature;
import edu.sysu.pmglab.sdfa.nagf.numeric.process.AffectedNumericConvertor;
import edu.sysu.pmglab.sdfa.nagf.numeric.process.conversion.AffectedStringConvertor;
import edu.sysu.pmglab.sdfa.nagf.reference.RefGenomicElementManager;
import edu.sysu.pmglab.sdfa.nagf.sv.NAGFGenomeSourceOutput;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;
import edu.sysu.pmglab.sdfa.annotation.source.SourceManager;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2024-11-12 20:57
 * @description
 */
public class NAGFProgram extends CommandProgram {
    @Option(names = "nagf", arity = -1)
    String nagf;
    @Option(names = "--population-vcf")
    boolean populationVCFMode = false;
    @Option(names = "--multiple-vcf", arity = -1)
    boolean multipleVCFMode = false;
    @Option(names = "--sv-mode", arity = -1)
    boolean svMode = false;
    @Option(names = "--gene-level")
    boolean geneLevel = true;
    @Option(names = "--rna-level")
    boolean rnaLevel;
    @Option(names = "--rna-batch")
    int numOfLoadRefRNA = 500;
    @Option(names = {"-t", "--threads"})
    int threads = 4;
    @Option(names = {"-dir", "-d"})
    File inputDir;
    @Option(names = {"--case-dir", "-csd"})
    File caseDir;
    @Option(names = {"--control-dir", "-ctd"})
    File control;
    @Option(names = {"--annotated-cache-dir", "-acd"})
    File annotatedCache;
    @Option(names = {"-o", "--output"})
    File outputDir;
    @Option(names = {"--genome-file"})
    File genomeFile;
    @Option(names = "--model")
    String model;
    @Option(names = "--case-tag")
    String caseTag;
    @Option(names = {"--output-model", "-om"})
    String outputModel = "full";
    @Option(names = {"--calc-sv-types", "-cst"})
    String calcSVTypes;
    @Option(names={"--rserve-num"})
    int numOfRServer = 4;
    @Option(names={"--ped-file"})
    File pedFile;
    @Option(names = "--rna-level")
    boolean outputTextPATR;


    public static void main(String[] args) throws IOException {
        //region init
        NAGFProgram options = new NAGFProgram().parse(args);
        Logger logger = LogBackOptions.getRootLogger();
        if (options.isHelp()) {
            logger.info("\n{}", options.usage());
            return;
        } else {
            logger.info("\n{}", options);
        }
        // init
        int threads = options.threads;
        File outputDir = options.outputDir;
        File genomeFile = options.genomeFile;
        int numOfLoadRefRNA = options.value("--rna-batch");
        NAGFMode mode = options.passed("--sv-mode") ? NAGFMode.SV_Level :
                options.passed("--population-vcf") ? NAGFMode.One_Population_VCF : NAGFMode.Multi_VCF;
        boolean populationVCFMode = options.passed("--population-vcf");
        boolean geneLevel = !options.passed("--rna-level");
        NAGFGenomeSourceOutput.geneLevel(geneLevel);
        outputDir.mkdirs();
        Workflow workflow = new Workflow(threads);
        //endregion
        //region pre-annotate SVs
        IndexedGeneAnnotation indexedGeneAnnotation = new IndexedGeneAnnotation()
                .setMode(mode)
                .setThreads(threads)
                .setOutputDir(outputDir)
                .setGenomeFile(genomeFile);
        if (options.passed("-d")) {
            File inputDir = options.inputDir;
            indexedGeneAnnotation.setInputDir(inputDir);
        } else {
            indexedGeneAnnotation.setCaseDir(options.value("-csd"))
                    .setControlDir(options.value("-ctd"));
        }
        if (options.passed("-acd")) {
            indexedGeneAnnotation.setAnnotatedFilesCache(options.value("-acd"));
        }
        indexedGeneAnnotation.annotate();
        if (mode == NAGFMode.SV_Level) {
            return;
        }
        if (options.passed("-cst")) {
            AnnotatedSDFManager.setLoadedSVTypes(options.value("-cst"));
        }
        //endregion

        //region define your own numeric feature
        String name = options.value("-om");
        AbstractOutputNumericFeature.setAffectedNumericConvertorName(name);
        AffectedNumericConvertor.add(name, new AffectedStringConvertor());
        //endregion
        DList<Pipeline> pipelines = AnnotatedSDFManager.initTasks(
                FileUtils.getSubFile(outputDir, "annotation"),
                options.value("-acd"),
                SDFReaderMode.ANNOTATION_GT
        );
        for (Pipeline pipeline : pipelines) {
            workflow.addTask(pipeline);
        }
        workflow.execute();
        workflow.clearTasks();
        AnnotatedSDFManager sdsvGenomicIndexManager = AnnotatedSDFManager.getInstance();
        // load reference and map
        genomeFile = new File(SourceManager.getManager().getSourceByIndex(0).getFile().toString());
        RefGenomicElementManager refGenomicElementManager = RefGenomicElementManager.init(
                genomeFile, outputDir, geneLevel,
                populationVCFMode ? NAGFMode.One_Population_VCF : NAGFMode.Multi_VCF
        ).setNumOfLoadRefRNA(numOfLoadRefRNA);
        // start
        logger.info("Start process numeric annotation calculator.");

        ProgressBar bar = new ProgressBar.Builder()
                .setTextRenderer("Numeric annotation speed", "transcripts")
                .start();
        int minRefIndex, maxRefIndex = 0;
        while (true) {
            workflow.clearTasks();
            // load reference
            minRefIndex = maxRefIndex;
            maxRefIndex += numOfLoadRefRNA;
            IntInterval loadPointer = refGenomicElementManager.loadRefRNA(minRefIndex, maxRefIndex, geneLevel);
            if (loadPointer == null) {
                // all reference transcripts have been scanned
                break;
            }
            maxRefIndex = loadPointer.end();
            // load SVs
            DList<ITask> loadSVTasks = sdsvGenomicIndexManager.buildNet(minRefIndex, maxRefIndex);
            if (loadSVTasks != null) {
                ITask[] tasks = loadSVTasks.toArray(new ITask[0]);
                for (ITask task : tasks) {
                    workflow.addTask(task);
                }
                workflow.execute();
                workflow.clearTasks();
                // handle to output different
                refGenomicElementManager.calcNumericValues();
            }
            bar.step(maxRefIndex - minRefIndex);
        }
        bar.close();
        PSTROutputManager.getInstance().finishNAGFProcess();

        if (options.model != null) {
            if (options.caseTag == null) {
                logger.warn("The case tag isn't assigned for specifying the case samples.");
            }
            switch (options.model.toLowerCase()) {
                case "multiRegression":
//                    LogisticRegressionAnalyzer var1 = new LogisticRegressionAnalyzer();
//                    var1.multipleRegression(true)
//                            .setOutputDir(outputDir)
//                            .setCaseTag(nagfProgram.caseTag)
//                            .setFileForNAGF(refGenomicElementManager.getOutputFilePath());
//                    try {
//                        var1.submit();
//                    } catch (Exception e) {
//                        logger.error("The analyzer for the NAGF file encounters errors.");
//                    }
                    break;
                case "regression":
//                    LogisticRegressionAnalyzer var2 = new LogisticRegressionAnalyzer();
//                    var2.multipleRegression(false)
//                            .setOutputDir(outputDir)
//                            .setCaseTag(nagfProgram.caseTag)
//                            .setFileForNAGF(refGenomicElementManager.getOutputFilePath());
//                    try {
//                        var2.submit();
//                    } catch (Exception e) {
//                        logger.error("The analyzer for the NAGF file encounters errors.");
//                    }
                    break;
                default:
                    logger.warn("No analysis model called " + options.model + ".");
                    break;
            }
        }
    }
}
