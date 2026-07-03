package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.chunk.codec.ECCOptionChunkCodec;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.meta.ECCOptionUtils;
import edu.sysu.pmglab.ecc.meta.ECCOptions;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.GECCOutputOption;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.gecc.VariantReader;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.io.SourceGtyInputOption;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.toolkit.annotator.Annotator;
import edu.sysu.pmglab.gecc.toolkit.annotator.PointerDatabase;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.io.writer.ChannelWriterStream;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.option.RuntimeOptions;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.stat.GenotypeCounter;
import gnu.trove.map.hash.THashMap;

import java.io.File;
import java.io.IOException;
import java.util.Map;
import java.util.Optional;
import java.util.Set;
import java.util.concurrent.atomic.DoubleAdder;
import java.util.concurrent.atomic.LongAdder;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;

public class AppendMutationSubjectIDTask implements ITask {

    File outputFile;
    RuntimeOptions runtimeOptions;
    boolean adjustAF;
    DList<String> selectedFreqFields;
    boolean accurate = false;
    DList<String> selectedACFields = DList.init();
    DList<String> selectedANFields = DList.init();
    boolean useMAFAllele = true;

    // 独立计算 Beta 的类，替换存在严重并发问题的 ThreadLocal，并使用并发安全的数据结构
    private static class BetaCalculator {
        public final DoubleAdder thetaSum = new DoubleAdder();
        public final DoubleAdder thetaSquareSum = new DoubleAdder();
        public final LongAdder count = new LongAdder();
        public final LongAdder skipped = new LongAdder();

        public void setTheta(double theta) {
            count.increment();
            thetaSum.add(theta);
            thetaSquareSum.add(theta * theta);
        }

        public double getVariance() {
            long n = count.sum();
            if (n == 0) return 0.0;
            double sum = thetaSum.sum();
            double sqSum = thetaSquareSum.sum();
            return (sqSum / n) - Math.pow(sum / n, 2);
        }

        public long getCount() {
            return count.sum();
        }

        public double getThetaSquareSum() {
            return thetaSquareSum.sum();
        }

        public double getThetaSum() {
            return thetaSum.sum();
        }
    }

    public static void calculateTheta(float caseAF, float controlAF, float popAF, BetaCalculator calc) {
        if (controlAF * popAF == 0 || Float.isNaN(popAF * controlAF) || caseAF == 0 || caseAF == 1 || controlAF == 1) {
            calc.skipped.increment();
            return;
        }
        double mixedAF = (controlAF + popAF) / 2;
        double betaInter = Math.log(caseAF * (1 - controlAF) / (controlAF * (1 - caseAF)));
        double betaMix = Math.log(caseAF * (1 - mixedAF) / (mixedAF * (1 - caseAF)));
        if (Double.isInfinite(betaInter) || Double.isInfinite(betaMix)) {
            calc.skipped.increment();
            return;
        }
        calc.setTheta(betaMix - betaInter);
    }

    public static void calculateTheta(float caseAF, int acDatabase, int anDatabase, int acControl, int anControl, BetaCalculator calc) {
        if (acDatabase == 0 || anDatabase == 0 || acControl == 0 || anControl == 0) {
            return;
        }

        float controlAF = (float) acControl / anControl;
        float popAF = (float) acDatabase / anDatabase;
        double mixedAF = 2.0 * anControl / ((anControl + anDatabase) * controlAF) + 2.0 * anDatabase / ((anControl + anDatabase) * popAF);

        double betaInter = Math.log(caseAF * (1 - controlAF) / (controlAF * (1 - caseAF)));
        double betaMix = Math.log(caseAF * (1 - mixedAF) / (mixedAF * (1 - caseAF)));

        calc.setTheta(betaMix - betaInter);
    }


    public AppendMutationSubjectIDTask(RuntimeOptions runtimeOptions, File outputDir, boolean makeDir) {
        this.runtimeOptions = runtimeOptions;
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName());
    }

    public AppendMutationSubjectIDTask(RuntimeOptions runtimeOptions, File outputDir, boolean makeDir, boolean adjustAF, DList<String> selectedFreqFields) {
        this(runtimeOptions, outputDir, makeDir);
        this.adjustAF = adjustAF;
        this.selectedFreqFields = selectedFreqFields;
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {

        File inputFile = context.cast("AnnotationBaseVariantFile");
        ECCTable inputManager = new ECCTable(inputFile );
        DList<String> phenotypeNames = GlobalPedIndividuals.getPhenotypeNames();
        int phenotypeCount = phenotypeNames.size();

        boolean[] isBinary = new boolean[phenotypeCount];
        int[] caseNum = new int[phenotypeCount];
        int[] controlNum = new int[phenotypeCount];
        BetaCalculator[] betaCalculators = new BetaCalculator[phenotypeCount];

        // 解析多个表型的个体统计
        for (int p = 0; p < phenotypeCount; p++) {
            isBinary[p] = GlobalPedIndividuals.isBinaryPhenotypes(p);
            if (!isBinary[p]) continue;

            betaCalculators[p] = new BetaCalculator();
            int subjectNum = GlobalPedIndividuals.size();
            for (int i = 0; i < subjectNum; i++) {
                double[] phenotypes = GlobalPedIndividuals.get(i, "phenotypes");
                int affectedStatus = (int) phenotypes[p];
                // 使用与 CaseControlSummaryQCTask 统一的标准
                if (affectedStatus == 0) {
                    controlNum[p]++;
                } else if (affectedStatus == 1) {
                    caseNum[p]++;
                }
            }
            String phenoName = phenotypeNames.get(p);
            context.put("ControlSubjectNum_" + phenoName, controlNum[p]);
            context.put("CaseMutationCount_" + phenoName, phenoName + "_GTY_SUM@COUNT_ALT_CASE");
            context.put("CaseMutationCountSubID_" + phenoName, phenoName + "_GTY_SUM@COUNT_ALT_CASE_SubID");
            context.put("ControlMutationCount_" + phenoName, phenoName + "_GTY_SUM@COUNT_ALT_CONTROL");
            context.put("ControlMutationCountSubID_" + phenoName, phenoName + "_GTY_SUM@COUNT_ALT_CONTROL_SubID");
        }

        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        if (updatedVariantSet == null) {
            updatedVariantSet = false;
        }

        //Note you cannot use  inputManager.hashCode() for the input because it is changable
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), digest(inputFile), digest());
        Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);

        if (updatedVariantSet || !this.outputFile.exists() || !outputPathOpt.isPresent()) {
            Set<String> filePathIDs = inputManager.getOption("SOURCE@FILE_ID", DList.init()).map(meta -> (String) meta).toSet();

            Annotator annotator = Annotator.setInput(new GECCInputOption(inputManager, false, true))
                    .setOutput(new GECCOutputOption(this.outputFile).addFields(inputManager.getFields()).
                            addMetas(inputManager.getMetas()).addOptions(ECCOptionUtils.exclude(inputManager.getOptions(),
                                    VariantPlugin.INDEXER.getName()))
                    )
                    .addDatabase(new PointerDatabase<Variant>() {

                        @Override
                        public Object getSource(Variant variant) {
                            return variant.getProperty("SOURCE@FILE_ID");
                        }

                        @Override
                        public long getPointer(Variant variant) {
                            return variant.getProperty("SOURCE@FILE_POINTER");
                        }

                        // 动态生成字段以支持多表型
                        final FieldSchema fieldsAll = new FieldSchema();

                        // 预建索引: FilePath -> Array of IntDLists (per phenotype)
                        final Map<String, IntDList[]> caseMapper = new THashMap<>();
                        final Map<String, IntDList[]> controlMapper = new THashMap<>();

                        {
                            for (int p = 0; p < phenotypeCount; p++) {
                                if (isBinary[p]) {
                                    String groupName = phenotypeNames.get(p) + "_GTY_SUM";
                                    fieldsAll.addField(groupName, "COUNT_ALT_CASE_SubID", FieldType.int32List);
                                    fieldsAll.addField(groupName, "COUNT_ALT_CASE", FieldType.varInt32);
                                    fieldsAll.addField(groupName, "COUNT_ALT_CONTROL_SubID", FieldType.int32List);
                                    fieldsAll.addField(groupName, "COUNT_ALT_CONTROL", FieldType.varInt32);
                                    fieldsAll.addField(groupName, "SWITCH_FLAG", FieldType.bool);
                                }
                            }

                            for (String filePath : filePathIDs) {
                                IntDList[] casesForFile = new IntDList[phenotypeCount];
                                IntDList[] controlsForFile = new IntDList[phenotypeCount];

                                for (int p = 0; p < phenotypeCount; p++) {
                                    casesForFile[p] = IntDList.init();
                                    controlsForFile[p] = IntDList.init();
                                }

                                // Must match variant SOURCE@FILE_ID: after GenerateAnnotationBaseTask (needGTY),
                                // per-variant FILE_ID is the unpacked inner path, not the .pack path in ECC options.
                                String sourceKey;
                                ECCTable gtbManager;
                                if (filePath.endsWith(".pack")) {
                                    Packer packer = new Packer();
                                    packer.unpack(LiveFile.of(filePath), LiveFile.of(filePath + ".pix"));
                                    LiveFile innerFile = packer.get(0);
                                    sourceKey = innerFile.path();
                                    gtbManager = new ECCTable(innerFile);
                                    packer.clear();
                                } else {
                                    sourceKey = filePath;
                                    gtbManager = new ECCTable(filePath);
                                }

                                IndexableSet<String> individuals = gtbManager.attach(VariantPlugin.class).getIndividuals();
                                for (String subject : GlobalPedIndividuals.uniqueIDs()) {
                                    double[] phenotypes = GlobalPedIndividuals.get(subject, "phenotypes");
                                    int index = individuals.indexOf(subject);
                                    if (index != -1) {
                                        for (int p = 0; p < phenotypeCount; p++) {
                                            if (isBinary[p]) {
                                                int affectedStatus = (int) phenotypes[p];
                                                if (affectedStatus == 1) {
                                                    casesForFile[p].add(index);
                                                } else if (affectedStatus == 0) {
                                                    controlsForFile[p].add(index);
                                                }
                                            }
                                        }
                                    }
                                }
                                caseMapper.put(sourceKey, casesForFile);
                                controlMapper.put(sourceKey, controlsForFile);
                                addSource(sourceKey, SourceGtyInputOption.ecc(gtbManager, false));
                            }

                        }

                        @Override
                        public FieldCollection getFields() {
                            return fieldsAll.asUnmodifiable();
                        }

                        public float getPopAF(Variant variant, DList<String> selectedFreqField) {
                            if (selectedFreqField == null || selectedFreqField.isEmpty()) return 0;
                            float tmpAF, af = 0;
                            int count = 0;
                            for (String meta : selectedFreqField) {
                                tmpAF = variant.getProperty(meta);
                                if (!Double.isNaN(tmpAF)) {
                                    af += tmpAF;
                                    count++;
                                }
                            }
                            return count > 0 ? af / count : 0;
                        }

                        public int getACorANInDatabase(Variant variant, DList<String> selectedFields) {
                            // 修复 Integer.parseInt(null) 导致的崩溃
                            if (variant == null || selectedFields == null || selectedFields.isEmpty()) {
                                return 0;
                            }
                            int ac_an = 0;
                            for (String meta : selectedFields) {
                                Object value = variant.getProperty(meta);
                                if (value instanceof Number) {
                                    ac_an += ((Number) value).intValue();
                                } else if (value instanceof String) {
                                    try {
                                        ac_an += Integer.parseInt((String) value);
                                    } catch (NumberFormatException ignored) {}
                                }
                            }
                            return ac_an;
                        }

                        @Override
                        public boolean annotate(DList<BoxRecord> databaseRecords, long pointer, Variant variant) {
                            if (databaseRecords == null || databaseRecords.isEmpty()) {
                                return false;
                            } else {
                                BoxRecord databaseRecord = databaseRecords.get(0);
                                int currentAltIndex = 1;
                                IndexableSet<String> originAlleles = databaseRecord.get("ALLELE");

                                if (variant.numOfAlleles() == 2 && originAlleles.size() > 2) {
                                    if (originAlleles.valueOf(0).length() == variant.alleleOfIndex(0).length()) {
                                        currentAltIndex = originAlleles.indexOf(variant.alleleOfIndex(1));
                                    } else {
                                        ByteStream container = new ByteStream();
                                        container.putText(variant.alleleOfIndex(1));
                                        container.putText(originAlleles.valueOf(0).substring(variant.alleleOfIndex(0).length()));
                                        currentAltIndex = originAlleles.indexOf(container.asBytes().toString());
                                    }
                                }

                                IGenotypes genotypes = databaseRecord.get(null, "GT");
                                String fileID = variant.getProperty("SOURCE@FILE_ID");

                                IntDList[] casesForFile = caseMapper.get(fileID);
                                IntDList[] controlsForFile = controlMapper.get(fileID);

                                // 多表型循环计算
                                for (int p = 0; p < phenotypeCount; p++) {
                                    if (!isBinary[p]) continue;

                                    String phenoName = phenotypeNames.get(p);
                                    boolean[] switchFlag = new boolean[]{false};

                                    IntDList caseSubIDs = IntDList.init();
                                    int[] caseAllCounts;
                                    if (useMAFAllele) {
                                        caseAllCounts = GenotypeCounter.countByAltIndexByMAF(genotypes, currentAltIndex, casesForFile[p], caseSubIDs, switchFlag);
                                    } else {
                                        caseAllCounts = GenotypeCounter.countByAltIndex(genotypes, currentAltIndex, casesForFile[p], caseSubIDs);
                                    }

                                    variant.setProperty(phenoName + "_GTY_SUM@COUNT_ALT_CASE", caseAllCounts[1]);
                                    variant.setProperty(phenoName + "_GTY_SUM@COUNT_ALT_CASE_SubID", caseSubIDs);
                                    variant.setProperty(phenoName + "_GTY_SUM@SWITCH_FLAG", switchFlag[0]);

                                    IntDList controlSubIDs = IntDList.init();
                                    int[] controlAllCounts;
                                    if (useMAFAllele) {
                                        controlAllCounts = GenotypeCounter.countByAltIndexByMAF(genotypes, currentAltIndex, controlsForFile[p], controlSubIDs, switchFlag);
                                    } else {
                                        controlAllCounts = GenotypeCounter.countByAltIndex(genotypes, currentAltIndex, controlsForFile[p], controlSubIDs);
                                    }

                                    variant.setProperty(phenoName + "_GTY_SUM@COUNT_ALT_CONTROL", controlAllCounts[1]);
                                    variant.setProperty(phenoName + "_GTY_SUM@COUNT_ALT_CONTROL_SubID", controlSubIDs);

                                    if (adjustAF) {
                                        int caseAlt = caseAllCounts[1];
                                        int controlAlt = controlAllCounts[1];
                                        float controlAF = controlNum[p] == 0 ? 0 : (float) controlAlt / (controlNum[p] * 2);
                                        float caseAF = caseNum[p] == 0 ? 0 : (float) caseAlt / (caseNum[p] * 2);
                                        float popAF = getPopAF(variant, selectedFreqFields);

                                        if (!accurate) {
                                            calculateTheta(caseAF, controlAF, popAF, betaCalculators[p]);
                                        } else {
                                            int AC_database = getACorANInDatabase(variant, selectedACFields);
                                            int AN_database = getACorANInDatabase(variant, selectedANFields);
                                            int AN_control = controlNum[p] * 2;
                                            calculateTheta(caseAF, AC_database, AN_database, controlAlt, AN_control, betaCalculators[p]);
                                        }
                                    }
                                }
                            }
                            return true;
                        }
                    });
            annotator.submit(runtimeOptions.threads);

            if (adjustAF) {
                ECCOptions options = new ECCOptions();
                for (int p = 0; p < phenotypeCount; p++) {
                    if (isBinary[p]) {
                        String prefix = phenotypeNames.get(p) + "_";
                        options.add(ECCOptionItem.of(prefix + "ThetaVariance", String.valueOf(betaCalculators[p].getVariance())));
                        options.add(ECCOptionItem.of(prefix + "BetaCalculatorCount", String.valueOf(betaCalculators[p].getCount())));
                        options.add(ECCOptionItem.of(prefix + "BetaCalculatorThetaSquareSum", String.valueOf(betaCalculators[p].getThetaSquareSum())));
                        options.add(ECCOptionItem.of(prefix + "BetaCalculatorThetaSum", String.valueOf(betaCalculators[p].getThetaSum())));
                    }
                }
                ChannelWriterStream appender = new ChannelWriterStream(this.outputFile, ChannelWriterStream.Mode.APPEND);
                ECCOptionChunkCodec.encodeAsChunkTo(options, appender);
                appender.close();
            }

            KggAppRuntime.GlobalLogger.info("{} variants are obtained mutation counts.", inputManager.numOfRecords());
            completeTaskResult.setOutputPath(this.outputFile.getCanonicalPath());
            globalTaskTracker().recordTaskCompletion(completeTaskResult);
            context.put("UpdatedBaseVariantSet", true);
        } else {
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
        }

        if (adjustAF) {
            ECCOptions option = new ECCTable(this.outputFile).getOptions();
            for (int p = 0; p < phenotypeCount; p++) {
                if (!isBinary[p]) continue;
                String prefix = phenotypeNames.get(p) + "_";

                String str = option.getValue(prefix + "ThetaVariance");
                if (str != null) {
                    context.put(prefix + "ThetaVariance", Double.parseDouble(str));
                    KggAppRuntime.GlobalLogger.info("Theta variance for phenotype {} is {}", phenotypeNames.get(p), str);
                }
                str = option.getValue(prefix + "BetaCalculatorCount");
                if (str != null) {
                    context.put(prefix + "BetaCalculatorCount", Long.parseLong(str));
                }
                str = option.getValue(prefix + "BetaCalculatorThetaSquareSum");
                if (str != null) {
                    context.put(prefix + "BetaCalculatorThetaSquareSum", Double.parseDouble(str));
                }
                str = option.getValue(prefix + "BetaCalculatorThetaSum");
                if (str != null) {
                    context.put(prefix + "BetaCalculatorThetaSum", Double.parseDouble(str));
                }
            }
        }
        context.put("AnnotationBaseVariantFile", this.outputFile);
    }

    public String digest(File inputFile) throws IOException {
        StringBuilder sb = new StringBuilder();
        sb.append(inputFile.getCanonicalPath()).append("|");
        sb.append(inputFile.length()).append("|");
        sb.append(inputFile.lastModified()).append("|");
        return ITrack.digest(sb.toString());
    }

    private String digest() {
        return  ITrack.digest("AppendSubjectID|" + adjustAF + "|" + (selectedFreqFields != null ? selectedFreqFields.joinToString(",") : ""));
    }
}