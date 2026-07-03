package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.container.Individuals;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.toolkit.option.bridge.IBridge;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.GECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.OutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.PLINKOutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.VCFOutputOption;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.function.configurator.BiConfigurator;
import edu.sysu.pmglab.gecc.VariantReader;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.toolkit.plink.PLINKType;
import edu.sysu.pmglab.io.*;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.io.SourceGtyInputOption;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.Utility;
import edu.sysu.pmglab.kgg.option.OutputOptions;
import edu.sysu.pmglab.kgg.option.RuntimeOptions;

import java.io.File;
import java.io.IOException;
import java.util.*;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;

/**
 * 输出数据到 TSV 文件
 */
public class OutputGenotypes2OtherTask implements ITask {
    /**
     * 输出文件
     */
    File outputFile;
    GenomicFileType format;

    /**
     * 筛选的字段
     */
    String[] otherOutputFields;
    RuntimeOptions runtimeOptions;


    public OutputGenotypes2OtherTask(OutputOptions outputOptions, RuntimeOptions runtimeOptions, File workSpace) {
        this.outputFile = FileUtils.getSubFile(workSpace, OutputFileNameSet.getAnnotationFileName());
        this.format = outputOptions.outputGtyFormat;
        this.runtimeOptions = runtimeOptions;
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        File inputFile = context.cast("AnnotationBaseVariantFile");
        ECCTable inputManager = new ECCTable(inputFile);
        String outputPath = FileUtils.changeExtension(outputFile.getCanonicalPath(), "", ".gecc");
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), digest());
        Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);

        if (!this.outputFile.exists() || !outputPathOpt.isPresent()) {
            if (inputManager.numOfRecords() == 0) {
                KggAppRuntime.GlobalLogger.info("No variants are retained for output finally!");
                return;
            }

            Individuals allIndividuals = GlobalPedIndividuals.getIndividuals();
            switch (format) {
                case GECC:
                    Processor.addInput(new GECCInputOption(inputManager, false, true)
                                    .addFields("SOURCE@FILE_ID").addFields("SOURCE@FILE_POINTER").addFields("ID"))
                            .setOutput(new GECCOutputOption(outputPath + ".gecc"))
                            .configureWithFirstInput((BiConfigurator<GECCInputOption, GECCOutputOption>) (input, output) -> {
                                        output.addFields(input.getFields());
                                        output.addMetas(input.getMetas());
                                        output.addIndividuals(input.getIndividuals());
                                    }
                            ).bridge(() -> new Bridge<GECCOutputOption>() {
                                @Override
                                public Variant bridge(long p, Variant variant) throws IOException {
                                    final String filePath = variant.getProperty("SOURCE@FILE_ID");
                                    final long pointer = variant.getProperty("SOURCE@FILE_POINTER");

                                    VariantReader gtyReader = active(filePath, pointer);
                                    if (gtyReader == null) {
                                        return null;
                                    }
                                    return variant.setGenotypes(gtyReader.read().getGenotypes());
                                }
                            })
                            .submit(runtimeOptions.threads);
                    GECCSorter.sort(this.outputFile, runtimeOptions.threads);
                    completeTaskResult.setOutputPath(outputPath + ".gecc");
                    break;
                case VCF:
                    Processor.addInput(new GECCInputOption(inputManager, true, false).
                                    addFields("SOURCE@FILE_ID").addFields("SOURCE@FILE_POINTER").addFields("ID"))
                            .setOutput(new VCFOutputOption(outputPath + ".vcf.gz").addIndividuals(allIndividuals.getUIDs()))
                            .bridge(() -> new Bridge<VCFOutputOption>() {
                                @Override
                                public Variant bridge(long p, Variant variant) throws IOException {
                                    final String filePath = variant.getProperty("SOURCE@FILE_ID");
                                    final long pointer = variant.getProperty("SOURCE@FILE_POINTER");

                                    VariantReader gtyReader = active(filePath, pointer);
                                    if (gtyReader == null) {
                                        return null;
                                    }
                                    return variant.setGenotypes(gtyReader.read().getGenotypes());
                                }
                            }).submit(runtimeOptions.threads);
                    completeTaskResult.setOutputPath(outputPath + ".vcf.gz");
                    break;
                case VCF_DOSAGE:
                    Processor.addInput(new GECCInputOption(inputManager, true, false).
                                    addFields("SOURCE@FILE_ID").addFields("SOURCE@FILE_POINTER").addFields("ID"))
                            .setOutput(new VCFOutputOption(outputPath + ".vcf.gz")
                                    .setModel(null)
                                    .addIndividuals(allIndividuals.getUIDs()))
                            .bridge(() -> new Bridge<VCFOutputOption>() {
                                @Override
                                public Variant bridge(long p, Variant variant) throws IOException {
                                    final String filePath = variant.getProperty("SOURCE@FILE_ID");
                                    final long pointer = variant.getProperty("SOURCE@FILE_POINTER");

                                    VariantReader gtyReader = active(filePath, pointer);
                                    if (gtyReader == null) {
                                        return null;
                                    }
                                    return variant.setGenotypes(gtyReader.read().getGenotypes());
                                }
                            }).submit(runtimeOptions.threads);
                    completeTaskResult.setOutputPath(outputPath + ".vcf.gz");
                    break;
                case PLINK_BED:
                    Processor.addInput(new GECCInputOption(inputManager, true, false).
                                    addFields("SOURCE@FILE_ID").addFields("SOURCE@FILE_POINTER").addFields("ID"))
                            .setOutput(new PLINKOutputOption(outputPath, PLINKType.BED).addIndividuals(allIndividuals.getUIDs()))
                            .bridge(() -> new Bridge<PLINKOutputOption>() {
                                @Override
                                public Variant bridge(long p, Variant variant) throws IOException {
                                    final String filePath = variant.getProperty("SOURCE@FILE_ID");
                                    final long pointer = variant.getProperty("SOURCE@FILE_POINTER");

                                    VariantReader gtyReader = active(filePath, pointer);
                                    if (gtyReader == null) {
                                        return null;
                                    }
                                    return variant.setGenotypes(gtyReader.read().getGenotypes());
                                }
                            })
                            .submit(runtimeOptions.threads);
                    completeTaskResult.setOutputPath(outputPath);
                    break;
                case PLINK_PGEN:
                    //      SharedInterpreter.setJepLibraryPath("/Users/suranyi/tool/anaconda3/lib/python3.9/site-packages/jep/libjep.jnilib");
//                    VariantProcessor.addInput(new GECCInputOption((VariantReaderOption) inputManager, true, false).addFields("SOURCE@FILE_POINTER")))
//                            .setOutput(new PLINKOutputOption("/Users/suranyi/ptest", PLINKType.PGEN), PLINKOutputOption.Preset.ADD_ALL_INDIVIDUALS)
//                            .submit(false, 8);

                    Processor.addInput(new GECCInputOption(inputManager, true, false)
                                    .addFields("SOURCE@FILE_ID").addFields("SOURCE@FILE_POINTER").addFields("ID"))
                            .setOutput(new PLINKOutputOption(outputPath, PLINKType.PGEN).addIndividuals(allIndividuals.getUIDs()))
                            .bridge(() -> new Bridge<PLINKOutputOption>() {
                                @Override
                                public Variant bridge(long p, Variant variant) throws IOException {
                                    final String filePath = variant.getProperty("SOURCE@FILE_ID");
                                    final long pointer = variant.getProperty("SOURCE@FILE_POINTER");

                                    VariantReader gtyReader = active(filePath, pointer);
                                    if (gtyReader == null) {
                                        return null;
                                    }
                                    return variant.setGenotypes(gtyReader.read().getGenotypes());
                                }
                            }).submit(runtimeOptions.threads);
                    completeTaskResult.setOutputPath(outputPath);
                    break;
            }

            globalTaskTracker().recordTaskCompletion(completeTaskResult);
            KggAppRuntime.GlobalLogger.info("{} retained variants' genotypes of {} subjects are saved in {} with {} format.", inputManager.numOfRecords(), allIndividuals.getUIDs().size(), outputPath, format);
        }


    }

    private String digest() {
        StringBuilder stringBuilder = new StringBuilder();

        stringBuilder.append("Output2OtherFormat").append("|");

        return stringBuilder.toString();
    }

    /**
     * thread-safe
     */
    static class Bridge<T extends OutputOption<Variant>> implements IBridge<Variant, Variant, T> {
        final Map<String, VariantReader> readers = new HashMap<>();
        final Set<String> fails = new HashSet<>();

        public VariantReader active(String path, long pointer) {
            VariantReader reader;
            if (readers.containsKey(path)) {
                reader = readers.get(path);
            } else if (fails.contains(path)) {
                return null;
            } else {
                try {
                    if (path.endsWith(".pack")) {
                        Packer packer = new Packer().unpack(LiveFile.of(path), LiveFile.of(path + ".pix"));
                        // assume the pack file has only one entry
                        reader = new VariantReader(SourceGtyInputOption.gecc(new ECCTable(packer.get(0)), true, false));
                        packer.clear();
                    } else {
                        reader = new VariantReader(SourceGtyInputOption.gecc(new ECCTable(path), true, false));
                    }
                    readers.put(path, reader);
                } catch (IOException e) {
                    fails.add(path);
                    return null;
                }
            }

            reader.seek(pointer);
            return reader;
        }

        @Override
        public void release() throws IOException {
            for (String path : this.readers.keySet()) {
                VariantReader reader = this.readers.get(path);
                if (reader != null) {
                    reader.close();
                }
            }
            this.readers.clear();
            this.fails.clear();
        }
    }
}
