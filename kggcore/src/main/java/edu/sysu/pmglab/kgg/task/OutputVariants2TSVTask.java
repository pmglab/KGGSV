package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.annotation.HitGenesUtils;
import edu.sysu.pmglab.annotation.VarGeneFeatureType;
import edu.sysu.pmglab.annotation.database.gene.IGeneFeature;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.container.list.ShortDList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.IFieldGroupMeta;
import edu.sysu.pmglab.ecc.toolkit.option.bridge.IBridge;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.InputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.TextRecordOutputOption;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.toolkit.vcf.VCFWriter;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.io.text.TextRecord;
import edu.sysu.pmglab.io.text.writer.IHeaderFormatter;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.progressbar.ProgressBar;

import java.io.File;
import java.io.IOException;
import java.util.Optional;
import java.util.function.BiConsumer;

/**
 * 输出数据到 TSV 文件
 */
public class OutputVariants2TSVTask implements ITask {
    /**
     * 输出文件
     */
    File outputFile;

    /**
     * 筛选的字段
     */
    String[] otherOutputFields;
    boolean toOutputGeneFeature = false;
    boolean standardOutput = true;
    boolean addGeneFeatureDetails = true;
    boolean hasGeneFeature = true;
    String[] customizedGroups;
    int threadNum = 4;


    public OutputVariants2TSVTask(File outputDir, int threadNum) {
        this.outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getOutputFileName());
        this.threadNum = threadNum;
    }

    public OutputVariants2TSVTask(File outputDir, boolean hasGeneFeature, int threadNum) {
        this.outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getOutputFileName());
        this.threadNum = threadNum;
        this.hasGeneFeature = hasGeneFeature;
    }

    public OutputVariants2TSVTask(File outputDir, String[] customizedGroups, String[] otherOutputFields) {
        this.outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getOutputFileName());
        this.otherOutputFields = otherOutputFields;
        this.customizedGroups = customizedGroups;
        standardOutput = true;
    }

    private IndexableSet<String> defineCustomizedOutputFields(ECCTable inputManager, IndexableSet<String> customizedOutputFieldsNoGroup) {
        final IndexableSet<String> customizedOutputFields = new LinkedSet<>();
        // DList<String> fieldMetas = (List<String>) inputManager.getAllFieldGroupNames();
        if (customizedGroups != null) {
            for (String groupName : customizedGroups) {
                IFieldGroupMeta fields = inputManager.getFieldGroup(groupName);
                for (FieldMeta field : fields) {
                    customizedOutputFields.add(field.simpleName());
                }
            }
        }
        if (otherOutputFields != null) {
            customizedOutputFields.addAll(otherOutputFields);
        }

        int index;
        for (String field : customizedOutputFields) {
            index = field.lastIndexOf(":");
            if (index >= 0) {
                customizedOutputFieldsNoGroup.add(field.substring(index + 1));
            } else {
//                if(field.equals("MarkGeneFeature")){
//                    field="Classification";
//                }
                customizedOutputFieldsNoGroup.add(field);
            }
        }

        return customizedOutputFields;
    }

    private String variantClassification(IndexableSet<String> alleles, int id) {
        if (id == 0) {
            if (alleles.valueOf(0).length() > alleles.valueOf(1).length()) {
                return "Frame_Shift_Del";
            } else return "Frame_Shift_Ins";

        } else if (id == 1) {
            if (alleles.valueOf(0).length() > alleles.valueOf(1).length()) {
                return "In_Frame_Del";
            } else return "In_Frame_Ins";
        } else if (id == 2) {
            return "Translation_Start_Site";
        } else if (id == 3) {
            return "Nonstop_Mutation";
        } else if (id == 4) {
            return "Nonsense_Mutation";
        } else if (id == 5) {
            return "Splice_Site";
        } else if (id == 6) {
            return "Missense_Mutation";
        } else if (id == 7) {
            return "Silent";
        } else if (id == 8) {
            return "Exon";
        } else if (id == 9) {
            return "5'UTR";
        } else if (id == 10) {
            return "3'UTR";
        } else if (id == 11) {
            return "Intron";
        } else if (id == 12) {
            return "5'Flank";
        } else if (id == 13) {
            return "3'Flank";
        } else if (id == 14) {
            return "ncRNA";
        } else if (id == 15) {
            return "Intergenic";
        } else {
            return "Unknown";
        }
    }

    private TextRecordOutputOption defineCustomizedOutputOptions(ECCTable inputManager, IndexableSet<String> customizedOutputFields,
                                                                 IndexableSet<String> customizedOutputFieldsNoGroup, Context context) {
        IndexableSet<String> geneSymbolMap = context.cast("geneSymbolIDMap");
        IndexableSet<String> geneIDMap = context.cast("geneIDMap");
        IndexableSet<String> transcriptIDMap = context.cast("transcriptIDMap");
        boolean hasRefGene = inputManager.containsField("GeneFeature@RefGene");
        boolean hasGEncode = inputManager.containsField("GeneFeature@GENCODE");
        boolean hasKnownGene = inputManager.containsField("GeneFeature@KnownGene");


        // Variants -> TextRecord
        TextRecordOutputOption outputOption = new TextRecordOutputOption(outputFile)
                //                .addMetas(inputManager.getMetas())
//                .dropDuplicateMeta()
                .setHeaderFormatter(IHeaderFormatter.DIRECTLY);

        for (String field : customizedOutputFields) {
            if (field.equals("MarkFeatureGene")) {

            } else {
                outputOption.addField(field);
            }
        }
        return outputOption;

//
//                .setConverter(new OutputConverter<Variants, DList<TextRecord>>() {
//                    @Override
//                    public DList<TextRecord> convert(Variants variants) {
//                        int index;
//                        int inc = 0;
//                        int[] indexes;
//                        StringBuilder sb = new StringBuilder();
//                        for (int i = 0; i < variants.size(); i++) {
//                            Variant variant = variants.get(i);
//                            TextRecord record = this.container.get(i);
//                            inc = 0;
//                            for (String fieldName : customizedOutputFields) {
//                                switch (fieldName) {
//                                    case "MarkFeatureGene":
//                                        if (variant.getProperty(fieldName) == null) {
//                                            record.set(customizedOutputFieldsNoGroup.valueOf(inc), Constant.ASCII.get(46));
//                                        } else {
//                                            index = variant.getProperty(fieldName);
//                                            if (index < 0) {
//                                                record.set(customizedOutputFieldsNoGroup.valueOf(inc), Constant.ASCII.get(46));
//                                            } else {
//                                                record.set(customizedOutputFieldsNoGroup.valueOf(inc), geneSymbolMap.valueOf(index));
//                                            }
//                                        }
//                                        break;
//                                    case "MarkGeneFeature":
//                                        if (variant.getProperty(fieldName) == null) {
//                                            record.set(customizedOutputFieldsNoGroup.valueOf(inc), Constant.ASCII.get(46));
//                                        } else {
//                                            index = variant.getProperty(fieldName);
//                                            if (index < 0) {
//                                                record.set(customizedOutputFieldsNoGroup.valueOf(inc), Constant.ASCII.get(46));
//                                            } else {
//                                                record.set(customizedOutputFieldsNoGroup.valueOf(inc), variantClassification(variant.getAlleles(), index));
//                                            }
//                                        }
//                                        break;
//                                    case "HitGenes":
//                                        if (variant.getProperty(fieldName) == null) {
//                                            record.set(customizedOutputFieldsNoGroup.valueOf(inc), Constant.ASCII.get(46));
//                                        } else {
//                                            indexes = variant.getProperty(fieldName);
//                                            sb.delete(0, sb.length());
//                                            for (int j : indexes) {
//                                                if (j < 0) {
//                                                    continue;
//                                                }
//                                                sb.append(",");
//                                                sb.append(geneSymbolMap.valueOf(j));
//                                            }
//                                            if (sb.length() > 0) {
//                                                record.set(customizedOutputFieldsNoGroup.valueOf(inc), sb.substring(1));
//                                            } else {
//                                                record.set(customizedOutputFieldsNoGroup.valueOf(inc), Constant.ASCII.get(46));
//                                            }
//                                        }
//                                        break;
//                                    case "HitGeneFeatures":
//                                        if (variant.getProperty(fieldName) == null) {
//                                            record.set(customizedOutputFieldsNoGroup.valueOf(inc), Constant.ASCII.get(46));
//                                        } else {
//                                            indexes = variant.getProperty(fieldName);
//                                            sb.delete(0, sb.length());
//                                            for (int j : indexes) {
//                                                if (j < 0) {
//                                                    continue;
//                                                }
//                                                sb.append(",");
//                                                sb.append(variantClassification(variant.getAlleles(), j));
//                                            }
//                                            if (sb.length() > 0) {
//                                                record.set(customizedOutputFieldsNoGroup.valueOf(inc), sb.substring(1));
//                                            } else {
//                                                record.set(customizedOutputFieldsNoGroup.valueOf(inc), Constant.ASCII.get(46));
//                                            }
//                                        }
//                                        break;
//                                    default:
//                                        record.set(customizedOutputFieldsNoGroup.valueOf(inc), variant.getProperty(fieldName).toString());
//                                        break;
//                                }
//                                inc++;
//                            }
//                            container.add(record);
//                        }
//                        return container;
//                    }
//                });
//        return outputOption;
    }


    private IndexableSet<String> defineStandardInputFields(ECCTable inputManager) {
        IndexableSet<String> standardGtbInputFields;
        if (hasGeneFeature) {
            standardGtbInputFields = new LinkedSet<>(new String[]{"CHROM", "POS", "REF", "ALT", "ID", "MarkFeatureGene",
                    "MarkGeneFeature", "HitGenes", "HitGeneFeatures"});
        } else {
            standardGtbInputFields = new LinkedSet<>(new String[]{"CHROM", "POS", "REF", "ALT", "ID"});
        }

        if (addGeneFeatureDetails) {
            if (inputManager.containsField("GeneFeature@RefGene")) {
                standardGtbInputFields.add("GeneFeature@RefGene");
            }
            if (inputManager.containsField("GeneFeature@GENCODE")) {
                standardGtbInputFields.add("GeneFeature@GENCODE");
            }
            if (inputManager.containsField("GeneFeature@KnownGene")) {
                standardGtbInputFields.add("GeneFeature@KnownGene");
            }
        }
        if (otherOutputFields == null) {
            Iterable<? extends IFieldGroupMeta> allFieldGroups = inputManager.getFieldGroups();
            String fieldName;
            for (IFieldGroupMeta fieldGroup : allFieldGroups) {
                for (FieldMeta field : fieldGroup) {
                    fieldName = field.fullName();
                    if (fieldName.startsWith("GeneFeature@")) {
                        //gene feature has already been specified.
                        continue;
                    } else if (fieldName.startsWith("ALLELE")) {
                        continue;
                    } else if (fieldName.startsWith("ORIGINAL_GENOME_VERSION")) {
                        continue;
                    } else if (fieldName.startsWith("SOURCE@")) {
                        if (!field.fullName().endsWith("_CHROM") && !field.fullName().endsWith("_POS")) {
                            continue;
                        }

                    }
                    standardGtbInputFields.add(field.fullName());
                }
            }

        } else {
            standardGtbInputFields.addAll(otherOutputFields);
        }
        return standardGtbInputFields;
    }

    private void standardOutput(ECCTable inputManager, IndexableSet<String> gtbInputFields, Context context) throws IOException {
        IndexableSet<String> geneSymbolMap = context.cast("geneSymbolIDMap");
        IndexableSet<String> geneIDMap = context.cast("geneIDMap");
        IndexableSet<String> transcriptIDMap = context.cast("transcriptIDMap");
        boolean hasRefGene = inputManager.containsField("GeneFeature@RefGene");
        boolean hasGEncode = inputManager.containsField("GeneFeature@GENCODE");
        boolean hasKnownGene = inputManager.containsField("GeneFeature@KnownGene");
        final IndexableSet<String> compulsoryOutputFields = DList.wrap("CHROM", "POS", "REF", "ALT", "MarkFeatureGene",
                "MarkGeneFeature", "HitGenes", "HitGeneFeatures", "GeneFeatureDetails").toIndexableSet();

        final DList<String> diffOutputFields = DList.init();
        for (String name : gtbInputFields) {
            if (name.startsWith("GeneFeature@")) {
                continue;
            }
            if (compulsoryOutputFields.contains(name)) {
                continue;
            }
            diffOutputFields.add(name);
        }


        // Variants -> TextRecord
        TextRecordOutputOption outputOption = new TextRecordOutputOption(outputFile)
                .addField("CHROM")
                .addField("POS")
                .addField("REF")
                .addField("ALT")
                //.addMeta(inputManager.getMetas())
                .dropDuplicateMeta();


        DList<BiConsumer<Variant, TextRecord>> valueGetters = DList.init();
        valueGetters.add((variant, output) -> output.set("CHROM", VCFWriter.CHROM_TO_ASCII(variant)));
        valueGetters.add((variant, output) -> output.set("POS", VCFWriter.POS_TO_ASCII(variant)));
        valueGetters.add((variant, output) -> output.set("REF", VCFWriter.REF_TO_ASCII(variant)));
        valueGetters.add((variant, output) -> output.set("ALT", VCFWriter.ALT_TO_ASCII(variant)));


        if (hasGeneFeature) {
            outputOption.addField("GeneFeature@MarkFeatureGene");
            outputOption.addField("GeneFeature@MarkGeneFeature");
            valueGetters.add((variant, output) -> {
                if (variant.getProperty("GeneFeature@MarkFeatureGene") == null) {
                    output.set("GeneFeature@MarkFeatureGene", ".");
                } else {
                    int geneIndex = variant.getProperty("GeneFeature@MarkFeatureGene");
                    if (geneIndex < 0) {
                        output.set("GeneFeature@MarkFeatureGene", ".");
                    } else {
                        output.set("GeneFeature@MarkFeatureGene", geneSymbolMap.valueOf(geneIndex));
                    }
                }
            });

            valueGetters.add((variant, output) -> {
                if (variant.getProperty("GeneFeature@MarkGeneFeature") == null) {
                    output.set("GeneFeature@MarkGeneFeature", ".");
                } else {
                    int geneIndex = variant.getProperty("GeneFeature@MarkGeneFeature");
                    if (geneIndex < 0) {
                        output.set("GeneFeature@MarkGeneFeature", ".");
                    } else {
                        output.set("GeneFeature@MarkGeneFeature", VarGeneFeatureType.getFeatureName(variant.getProperty("GeneFeature@MarkGeneFeature")));
                    }
                }
            });

            if (addGeneFeatureDetails) {
                outputOption.addField("GeneFeature@GeneFeatureDetails");
                valueGetters.add((variant, output) -> {
                    ByteStream cache = new ByteStream();
                    if (hasRefGene) {
                        for (IGeneFeature geneFeature : IGeneFeature.instancesOf(variant.getProperty("GeneFeature@RefGene"))) {
                            cache.write(geneFeature.toDetail(geneSymbolMap, geneIDMap, transcriptIDMap));
                            cache.write(';');
                        }
                    }

                    if (hasGEncode) {
                        for (IGeneFeature geneFeature : IGeneFeature.instancesOf(variant.getProperty("GeneFeature@GENCODE"))) {
                            cache.write(geneFeature.toDetail(geneSymbolMap, geneIDMap, transcriptIDMap));
                            cache.write(';');
                        }
                    }

                    if (hasKnownGene) {
                        for (IGeneFeature geneFeature : IGeneFeature.instancesOf(variant.getProperty("GeneFeature@KnownGene"))) {
                            cache.write(geneFeature.toDetail(geneSymbolMap, geneIDMap, transcriptIDMap));
                            cache.write(';');
                        }
                    }

                    if (cache.length() == 0) {
                        output.set("GeneFeature@GeneFeatureDetails", ".");
                    } else {
                        cache.wSeek(cache.wTell() - 1);
                        output.set("GeneFeature@GeneFeatureDetails", cache.asBytes());
                    }
                });
            }

            outputOption.addField("GeneFeature@HitGenes");
            valueGetters.add((variant, output) -> {
                if (variant.getProperty("GeneFeature@HitGenes") == null) {
                    output.set("GeneFeature@HitGenes", ".");
                } else {
                    ByteStream cache = new ByteStream();
                    IntDList indexes = variant.getProperty("GeneFeature@HitGenes");
                    for (int index : HitGenesUtils.uniqueGeneIds(indexes)) {
                        cache.write(geneSymbolMap.valueOf(index).getBytes());
                        cache.write(',');
                    }

                    if (cache.length() == 0) {
                        output.set("GeneFeature@HitGenes", ".");

                    } else {
                        cache.wSeek(cache.wTell() - 1);
                        output.set("GeneFeature@HitGenes", cache.asBytes());
                    }
                }

            });

            outputOption.addField("GeneFeature@HitGeneFeatures");
            valueGetters.add((variant, output) -> {
                if (variant.getProperty("GeneFeature@HitGeneFeatures") == null) {
                    output.set("GeneFeature@HitGeneFeatures", ".");
                } else {
                    ByteStream cache = new ByteStream();
                    ShortDList indexes = variant.getProperty("GeneFeature@HitGeneFeatures");
                    for (int index : HitGenesUtils.uniqueFeatureTypeIds(indexes)) {
                        cache.write(variantClassification(variant.getAlleles(), index).getBytes());
                        cache.write(',');
                    }

                    if (cache.length() == 0) {
                        output.set("GeneFeature@HitGeneFeatures", ".");
                    } else {
                        cache.wSeek(cache.wTell() - 1);
                        output.set("GeneFeature@HitGeneFeatures", cache.asBytes());
                    }
                }
            });
        }

        outputOption.addFields(diffOutputFields);

        ProgressBar bar = new ProgressBar.Builder()
                .setBarRenderer("Output TSV Records", "records")
                .start();
        Processor.addInput(new GECCInputOption(inputManager, false, true))
                .setOutput(outputOption)
                .bridge(() -> new IBridge<Variant, TextRecord, TextRecordOutputOption>() {
                    TextRecord output = null;

                    @Override
                    public void initialize(InputOption<Variant> i, TextRecordOutputOption o) throws IOException {
                        output = new TextRecord(o.getFields());
                    }

                    @Override
                    public TextRecord bridge(long pointer, Variant variant) {
                        for (String field : output.getFields()) {
                            Object val = variant.getProperty(field);
                            if (val == null || val.toString().isEmpty()) {
                                val = ".";
                            }
                            output.set(field, val.toString());
                        }

                        for (BiConsumer<Variant, TextRecord> valueGetter : valueGetters) {
                            valueGetter.accept(variant, output);
                        }

                        bar.step(1);
                        return output;
                    }
                })
                .submit(threadNum);
        bar.close();
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        File inputFile = context.cast("AnnotationBaseVariantFile");
        ECCTable inputManager = new ECCTable(inputFile);
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        if (updatedVariantSet == null) {
            updatedVariantSet = false;
        }

        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), digest(inputFile), digest());
        Optional<File> outputPathOpt = KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);

        if (updatedVariantSet || !this.outputFile.exists() || outputPathOpt.isEmpty()) {
            // if (true) {
            if (inputManager.numOfRecords() == 0) {
                KggAppRuntime.GlobalLogger.info("No variants are retained for output finally!");
                return;
            }

            IndexableSet<String> gtbInputFields;
            String[] inputFieldNames = null;
            TextRecordOutputOption outputOption;
            IndexableSet<String> customizedOutputFieldsNoHead = new LinkedSet<>();
            if (standardOutput) {
                gtbInputFields = defineStandardInputFields(inputManager);
                standardOutput(inputManager, gtbInputFields, context);
            } else {
                gtbInputFields = defineCustomizedOutputFields(inputManager, customizedOutputFieldsNoHead);
                outputOption = defineCustomizedOutputOptions(inputManager, gtbInputFields, customizedOutputFieldsNoHead, context);
            }
            inputFieldNames = gtbInputFields.toArray(new String[0]);





            //KggAppRuntime.GlobalLogger.info("\n{}", exporter);

            completeTaskResult.setOutputPath(this.outputFile.getCanonicalPath());
            KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResult);
        }
        KggAppRuntime.GlobalLogger.info("{} retained variants and annotations are saved in {}.", inputManager.numOfRecords(), outputFile);
    }

    private String digest() {
        StringBuilder sb = new StringBuilder(256);
        sb.append("OutputTSV");
        return ITrack.digest(sb.toString());
    }

    /**
     * 重载的摘要函数，加入 phenoName 以区分不同表型的缓存
     */
    public String digest(File inputFile) throws IOException {
        StringBuilder sb = new StringBuilder();
        sb.append(inputFile.getCanonicalPath()).append("|");
        sb.append(inputFile.length()).append("|");
        sb.append(inputFile.lastModified()).append("|");
        return ITrack.digest(sb.toString());
    }
}
