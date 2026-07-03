package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.container.interval.FloatInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.meta.ECCOptionUtils;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.GECCOutputOption;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.gecc.VariantReader;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.counter.ICounter;
import edu.sysu.pmglab.gecc.qualitycontrol.HardyWeinbergCalculator;
import edu.sysu.pmglab.gecc.toolkit.annotator.Annotator;
import edu.sysu.pmglab.gecc.toolkit.annotator.Database;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.io.SourceGtyInputOption;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.kgg.option.KggIoOptionBundles;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import edu.sysu.pmglab.progressbar.MultiProgressBar;
import edu.sysu.pmglab.progressbar.TextProgressRenderers;

import java.io.File;
import java.io.IOException;
import java.util.HashMap;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.atomic.LongAdder;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;

/**
 * 第二步：进行 Case/Control 特定的QC和汇总。
 * 接收第一步的输出，执行 case/control 分组QC，并添加相应的统计字段。
 */
public class CaseControlSummaryQCTask implements ITask {
    final FieldMeta RefHomGtyNum_CASE = FieldMeta.of("GTY_SUM@RefHomGtyNum_CASE", FieldType.varInt32);
    final FieldMeta HetGtyNum_CASE = FieldMeta.of("GTY_SUM@HetGtyNum_CASE", FieldType.varInt32);
    final FieldMeta AltHomGtyNum_CASE = FieldMeta.of("GTY_SUM@AltHomGtyNum_CASE", FieldType.varInt32);
    final FieldMeta MissingGtyNum_CASE = FieldMeta.of("GTY_SUM@MissingGtyNum_CASE", FieldType.varInt32);
    final FieldMeta NonMissingGtyNum_CASE = FieldMeta.of("GTY_SUM@NonMissingGtyNum_CASE", FieldType.varInt32);
    final FieldMeta RefHomGtyNum_CONTROL = FieldMeta.of("GTY_SUM@RefHomGtyNum_CONTROL", FieldType.varInt32);
    final FieldMeta HetGtyNum_CONTROL = FieldMeta.of("GTY_SUM@HetGtyNum_CONTROL", FieldType.varInt32);
    final FieldMeta AltHomGtyNum_CONTROL = FieldMeta.of("GTY_SUM@AltHomGtyNum_CONTROL", FieldType.varInt32);
    final FieldMeta MissingGtyNum_CONTROL = FieldMeta.of("GTY_SUM@MissingGtyNum_CONTROL", FieldType.varInt32);
    final FieldMeta NonMissingGtyNum_CONTROL = FieldMeta.of("GTY_SUM@NonMissingGtyNum_CONTROL", FieldType.varInt32);
    File outputFile;
    KggIoOptionBundles io;

    public CaseControlSummaryQCTask(KggIoOptionBundles io, File outputDir, boolean makeDir) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }

        // This task produces the final output file
        this.outputFile = new File(FileUtils.getSubFile(outputDir.getPath(), OutputFileNameSet.getAnnotationFileName()));
        this.io = io;

    }


    @Override
    public void execute(Status status, Context context) throws Exception {
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        if (updatedVariantSet == null) {
            updatedVariantSet = true;
        }
        File inputFile = context.cast("AnnotationBaseVariantFile");
        ECCTable inputManager = new ECCTable(inputFile);

        DList<String> phenotypeNames = GlobalPedIndividuals.getPhenotypeNames();

        boolean needRedo = !this.outputFile.exists();
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), digestFile(inputFile), digest(phenotypeNames));
        Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);
        needRedo = needRedo || outputPathOpt.isEmpty();

        LongAdder countHweCaseFail = new LongAdder(), countObsCaseFail = new LongAdder(), countMafCase = new LongAdder(), countAltCase = new LongAdder();
        LongAdder countHweControlFail = new LongAdder(), countObsControlFail = new LongAdder(), countMafControl = new LongAdder(), countAltControl = new LongAdder();
        LongAdder countMafRatio = new LongAdder(), countAltRatio = new LongAdder();

        if (needRedo || updatedVariantSet) {
            IntDList gtbIDofPedSubs = context.cast("gtbIDofPedSubs");
            int threadNum = io.runtimeOptions.threads;
            final IntDList[] caseIDsInPed = new IntDList[phenotypeNames.size()];
            final IntDList[] controlIDsInPed = new IntDList[phenotypeNames.size()];
            final IntDList[] otherSubIDsInPed = new IntDList[phenotypeNames.size()];
            boolean[] haveCases = new boolean[phenotypeNames.size()];
            boolean[] haveControls = new boolean[phenotypeNames.size()];
            final FieldSchema fieldsAll = new FieldSchema();


            for (int phenotypeIndex = 0; phenotypeIndex < phenotypeNames.size(); phenotypeIndex++) {
                boolean isBinaryPhenotype = GlobalPedIndividuals.isBinaryPhenotypes(phenotypeIndex);
                caseIDsInPed[phenotypeIndex] = IntDList.init();
                controlIDsInPed[phenotypeIndex] = IntDList.init();
                otherSubIDsInPed[phenotypeIndex] = IntDList.init();
                int subjectNum = gtbIDofPedSubs.size();
                for (int i = 0; i < subjectNum; i++) {
                    if (gtbIDofPedSubs.get(i) != -1) {
                        double[] phenotypes = GlobalPedIndividuals.get(i, "phenotypes");
                        double phenotype = phenotypes[phenotypeIndex];
                        if (isBinaryPhenotype) {
                            switch ((int) phenotype) {
                                case 0:
                                    controlIDsInPed[phenotypeIndex].add(i);
                                    break;
                                case 1:
                                    caseIDsInPed[phenotypeIndex].add(i);
                                    break;
                                default:
                                    otherSubIDsInPed[phenotypeIndex].add(i);
                                    break;
                            }
                        }
                    }
                }
                int allSubjectsSize = caseIDsInPed[phenotypeIndex].size() + controlIDsInPed[phenotypeIndex].size() + otherSubIDsInPed[phenotypeIndex].size();
                KggAppRuntime.GlobalLogger.info("{} subjects ({} cases, {} controls and {} others) have genotypes for analysis.", allSubjectsSize, caseIDsInPed[phenotypeIndex].size(), controlIDsInPed[phenotypeIndex].size(), otherSubIDsInPed[phenotypeIndex].size());


                if (caseIDsInPed[phenotypeIndex].isEmpty() && controlIDsInPed[phenotypeIndex].isEmpty()) {
                    KggAppRuntime.GlobalLogger.info("No case/control subjects found. Skipping case/control specific QC.");
                    context.put("AnnotationBaseVariantFile", inputFile);
                    continue;
                }
                final int caseSubjectsSize = caseIDsInPed[phenotypeIndex].size();
                final int controlSubjectsSize = controlIDsInPed[phenotypeIndex].size();
                haveCases[phenotypeIndex] = caseSubjectsSize > 0;
                haveControls[phenotypeIndex] = controlSubjectsSize > 0;
                String groupName = phenotypeNames.get(phenotypeIndex) + "_GTY_SUM";

                if (haveCases[phenotypeIndex]) {
                    fieldsAll.addField(groupName, RefHomGtyNum_CASE.simpleName(), FieldType.varInt32);
                    fieldsAll.addField(groupName, HetGtyNum_CASE.simpleName(), FieldType.varInt32);
                    fieldsAll.addField(groupName, AltHomGtyNum_CASE.simpleName(), FieldType.varInt32);
                    fieldsAll.addField(groupName, MissingGtyNum_CASE.simpleName(), FieldType.varInt32);
                    fieldsAll.addField(groupName, NonMissingGtyNum_CASE.simpleName(), FieldType.varInt32);
                }
                if (haveControls[phenotypeIndex]) {
                    fieldsAll.addField(groupName, RefHomGtyNum_CONTROL.simpleName(), FieldType.varInt32);
                    fieldsAll.addField(groupName, HetGtyNum_CONTROL.simpleName(), FieldType.varInt32);
                    fieldsAll.addField(groupName, AltHomGtyNum_CONTROL.simpleName(), FieldType.varInt32);
                    fieldsAll.addField(groupName, MissingGtyNum_CONTROL.simpleName(), FieldType.varInt32);
                    fieldsAll.addField(groupName, NonMissingGtyNum_CONTROL.simpleName(), FieldType.varInt32);
                }
            }

            // 设置 case/control QC 参数
            boolean needHweCaseFilter = !Double.isNaN(io.popupQCOptions.hweCase);
            double hweCaseThreshold = needHweCaseFilter ? io.popupQCOptions.hweCase : 0;
            boolean needNonMissingRateCaseFilter = !Double.isNaN(io.popupQCOptions.minObsRateCase);
            float nonMissingRateCase = needNonMissingRateCaseFilter ? io.popupQCOptions.minObsRateCase : 0;
            boolean needLocalMafCaseFilter = io.popupQCOptions.localMafCase != null;
            FloatInterval localMafCutCase = needLocalMafCaseFilter ? io.popupQCOptions.localMafCase : null;
            boolean needLocalAltCaseFilter = io.popupQCOptions.localAfCase != null;
            FloatInterval localAltCutCase = needLocalAltCaseFilter ? io.popupQCOptions.localAfCase : null;

            boolean needHweControlFilter = !Double.isNaN(io.popupQCOptions.hweControl);
            double hweControlThreshold = needHweControlFilter ? io.popupQCOptions.hweControl : 0;
            boolean needNonMissingRateControlFilter = !Double.isNaN(io.popupQCOptions.minObsRateControl);
            float nonMissingRateControl = needNonMissingRateControlFilter ? io.popupQCOptions.minObsRateControl : 0;
            boolean needLocalMafControlFilter = io.popupQCOptions.localMafControl != null;
            FloatInterval localMafCutControl = needLocalMafControlFilter ? io.popupQCOptions.localMafControl : null;
            boolean needLocalAltControlFilter = io.popupQCOptions.localAfControl != null;
            FloatInterval localAltCutControl = needLocalAltControlFilter ? io.popupQCOptions.localAfControl : null;

            boolean needMafRatioFilter = io.popupQCOptions.minCaseControlMafRatio != null;
            float minMafRatio = needMafRatioFilter ? io.popupQCOptions.minCaseControlMafRatio : 0.0f;
            boolean needAltRatioFilter = !Double.isNaN(io.popupQCOptions.minCaseControlAfRatio);
            float minAltRatio = needAltRatioFilter ? io.popupQCOptions.minCaseControlAfRatio : 0.0f;

            MultiProgressBar bar = new MultiProgressBar.Builder().setRenderers(new TextProgressRenderers().add("Input", "variants").add("Output", "variants")).start();
//            DList<String> fileIDs = inputManager.getMetas().getValues("SOURCE@FILE_ID");
//            Set<String> filePathIDSet = new HashSet<>(fileIDs);
            // Set<String> filePathIDSet = inputManager.getMetas().get("SOURCE@FILE_ID").map(meta -> (String) meta.value()).toSet();

            Annotator.setInput(new GECCInputOption(inputManager, false, true)).
                    setOutput(new GECCOutputOption(this.outputFile).addFields(inputManager.getFields()).
                            addMetas(inputManager.getMetas()).addOptions(ECCOptionUtils.exclude(inputManager.getOptions(),
                                    VariantPlugin.INDEXER.getName()))).addDatabase(new Database<Variant, Variant>() {
                @Override
                public FieldCollection getFields() {
                    return fieldsAll.asUnmodifiable();
                }

                @Override
                public boolean annotate(DList<Variant> databaseRecords, long pointer, Variant target) {
                    bar.step(1, 0);
                    if (databaseRecords == null || databaseRecords.isEmpty()) {
                        return false;
                    } else {
                        Variant databaseRecord = databaseRecords.get(0);
                        IGenotypes genotypes = databaseRecord.getGenotypes();
                        //Note: Due to the task of GenerateAnnotationBaseTask, the order of genotypes (in gty.gtb) and phenotypes (in GlobalIndividuals) has been made one-to-one correspondence


                        for (int phenotypeIndex = 0; phenotypeIndex < phenotypeNames.size(); phenotypeIndex++) {
                            int CASE_COUNT_AA = 0, CASE_COUNT_AB = 0, CASE_COUNT_BB = 0, CASE_COUNT_AC = 0, CASE_COUNT_AN = 0;
                            float CASE_COUNT_AF = 0;
                            int CONTROL_COUNT_AA = 0, CONTROL_COUNT_AB = 0, CONTROL_COUNT_BB = 0, CONTROL_COUNT_AC = 0, CONTROL_COUNT_AN = 0;
                            float CONTROL_COUNT_AF = 0;
                            int caseSize=0, controlSize=0;

                            if (haveCases[phenotypeIndex]) {
                                ICounter caseGenotypeCounter = genotypes.subGenotypes(caseIDsInPed[phenotypeIndex]).counter();
                                CASE_COUNT_AA = caseGenotypeCounter.count(Genotype.of(0, 0));
                                CASE_COUNT_AB = caseGenotypeCounter.count(Genotype.of(0, 1)) + caseGenotypeCounter.count(Genotype.of(1, 0));
                                CASE_COUNT_BB = caseGenotypeCounter.count(Genotype.of(1, 1));
                                CASE_COUNT_AC = caseGenotypeCounter.getAC(1);
                                CASE_COUNT_AN = caseGenotypeCounter.getAN();
                                CASE_COUNT_AF = CASE_COUNT_AN == 0 ? 0 : (float) CASE_COUNT_AC / CASE_COUNT_AN;
                                caseSize = caseIDsInPed[phenotypeIndex].size();
                                if (needNonMissingRateCaseFilter && (CASE_COUNT_AN / 2.0 / caseSize) < nonMissingRateCase) {
                                    countObsCaseFail.increment();
                                    return false;
                                }
                                if (needLocalAltCaseFilter && !localAltCutCase.contains(CASE_COUNT_AF)) {
                                    return false;
                                } else if (needLocalAltCaseFilter) {
                                    countAltCase.increment();
                                }
                                if (needLocalMafCaseFilter) {
                                    float maf = CASE_COUNT_AF > 0.5f ? 1 - CASE_COUNT_AF : CASE_COUNT_AF;
                                    if (!localMafCutCase.contains(maf)) {
                                        return false;
                                    } else {
                                        countMafCase.increment();
                                    }
                                }
                                if (needHweCaseFilter && CASE_COUNT_AN > 0 && CASE_COUNT_AC > 0 && HardyWeinbergCalculator.calculate(CASE_COUNT_AA, CASE_COUNT_AB, CASE_COUNT_BB, true) < hweCaseThreshold) {
                                    countHweCaseFail.increment();
                                    return false;
                                }
                            }

                            if (haveControls[phenotypeIndex]) {
                                ICounter controlGenotypeCounter = genotypes.subGenotypes(controlIDsInPed[phenotypeIndex]).counter();
                                CONTROL_COUNT_AA = controlGenotypeCounter.count(Genotype.of(0, 0));
                                CONTROL_COUNT_AB = controlGenotypeCounter.count(Genotype.of(0, 1)) + controlGenotypeCounter.count(Genotype.of(1, 0));
                                CONTROL_COUNT_BB = controlGenotypeCounter.count(Genotype.of(1, 1));
                                CONTROL_COUNT_AC = controlGenotypeCounter.getAC(1);
                                CONTROL_COUNT_AN = controlGenotypeCounter.getAN();
                                CONTROL_COUNT_AF = CONTROL_COUNT_AN == 0 ? 0 : (float) CONTROL_COUNT_AC / CONTROL_COUNT_AN;
                                controlSize = controlIDsInPed[phenotypeIndex].size();

                                if (needNonMissingRateControlFilter && (CONTROL_COUNT_AN / 2.0 / controlSize < nonMissingRateControl)) {
                                    countObsControlFail.increment();
                                    return false;
                                }
                                if (needLocalAltControlFilter && !localAltCutControl.contains(CONTROL_COUNT_AF)) {
                                    return false;
                                } else if (needLocalAltControlFilter) {
                                    countAltControl.increment();
                                }
                                if (needLocalMafControlFilter) {
                                    float maf = CONTROL_COUNT_AF > 0.5f ? 1 - CONTROL_COUNT_AF : CONTROL_COUNT_AF;
                                    if (!localMafCutControl.contains(maf)) {
                                        return false;
                                    } else {
                                        countMafControl.increment();
                                    }
                                }
                                if (needHweControlFilter && CONTROL_COUNT_AN > 0 && CONTROL_COUNT_AC > 0 && HardyWeinbergCalculator.calculate(CONTROL_COUNT_AA, CONTROL_COUNT_AB, CONTROL_COUNT_BB, true) < hweControlThreshold) {
                                    countHweControlFail.increment();
                                    return false;
                                }
                            }

                            if (haveCases[phenotypeIndex] && haveControls[phenotypeIndex]) {
                                if (needAltRatioFilter && !(CASE_COUNT_AF >= CONTROL_COUNT_AF * minAltRatio)) {
                                    return false;
                                } else if (needAltRatioFilter) {
                                    countAltRatio.increment();
                                }
                                if (needMafRatioFilter) {
                                    float caseMaf = CASE_COUNT_AF > 0.5f ? 1 - CASE_COUNT_AF : CASE_COUNT_AF;
                                    float controlMaf = CONTROL_COUNT_AF > 0.5f ? 1 - CONTROL_COUNT_AF : CONTROL_COUNT_AF;
                                    if (!(caseMaf >= controlMaf * minMafRatio)) {
                                        return false;
                                    } else {
                                        countMafRatio.increment();
                                    }
                                }
                            }

                            if (haveCases[phenotypeIndex]) {
                                target.setProperty(phenotypeNames.get(phenotypeIndex) + "_" + RefHomGtyNum_CASE.fullName(), CASE_COUNT_AA);
                                target.setProperty(phenotypeNames.get(phenotypeIndex) + "_" + HetGtyNum_CASE.fullName(), CASE_COUNT_AB);
                                target.setProperty(phenotypeNames.get(phenotypeIndex) + "_" + AltHomGtyNum_CASE.fullName(), CASE_COUNT_BB);
                                target.setProperty(phenotypeNames.get(phenotypeIndex) + "_" + MissingGtyNum_CASE.fullName(), caseSize - CASE_COUNT_AA - CASE_COUNT_AB - CASE_COUNT_BB);
                                target.setProperty(phenotypeNames.get(phenotypeIndex) + "_" + NonMissingGtyNum_CASE.fullName(), CASE_COUNT_AA + CASE_COUNT_AB + CASE_COUNT_BB);
                            }
                            if (haveControls[phenotypeIndex]) {
                                target.setProperty(phenotypeNames.get(phenotypeIndex) + "_" + RefHomGtyNum_CONTROL.fullName(), CONTROL_COUNT_AA);
                                target.setProperty(phenotypeNames.get(phenotypeIndex) + "_" + HetGtyNum_CONTROL.fullName(), CONTROL_COUNT_AB);
                                target.setProperty(phenotypeNames.get(phenotypeIndex) + "_" + AltHomGtyNum_CONTROL.fullName(), CONTROL_COUNT_BB);
                                target.setProperty(phenotypeNames.get(phenotypeIndex) + "_" + MissingGtyNum_CONTROL.fullName(), controlSize - CONTROL_COUNT_AA - CONTROL_COUNT_AB - CONTROL_COUNT_BB);
                                target.setProperty(phenotypeNames.get(phenotypeIndex) + "_" + NonMissingGtyNum_CONTROL.fullName(), CONTROL_COUNT_AA + CONTROL_COUNT_AB + CONTROL_COUNT_BB);
                            }
                        }


                        bar.step(0, 1);
                    }

                    return true;
                }

                @Override
                @SuppressWarnings("ALL")
                public Reader<Variant, Variant, Database<Variant, Variant>> instance() throws IOException {
                    return new Reader<Variant, Variant, Database<Variant, Variant>>(this) {
                        final Map<String, VariantReader> innerReaders = new HashMap<>();

                        @Override
                        public DList<Variant> find(long pointer, Variant target) throws IOException {
                            String s = target.getProperty("SOURCE@FILE_ID");
                            long p = target.getProperty("SOURCE@FILE_POINTER");
                            if (innerReaders.containsKey(s)) {
                                VariantReader reader = innerReaders.get(s);
                                if (reader == null) {
                                    return DList.EMPTY();
                                }
                                Variant variant = reader.seek(p).read();
                                if (variant == null) {
                                    reader.close();
                                    innerReaders.put(s, null);
                                    return DList.EMPTY();
                                }
                                return DList.singleton(variant);
                            } else {
                                try {
                                    VariantReader reader;
                                    if (s.endsWith(".pack")) {
                                        Packer packer = new Packer().unpack(LiveFile.of(s), LiveFile.of(s + ".pix"));
                                        // assume the pack file has only one entry
                                        reader = new VariantReader(SourceGtyInputOption.gecc(new ECCTable(packer.get(0)), true, false));
                                        packer.clear();
                                    } else {
                                        reader = new VariantReader(SourceGtyInputOption.gecc(new ECCTable(s), true, false));
                                    }
                                    Variant variant = reader.seek(p).read();
                                    if (variant == null) {
                                        reader.close();
                                        innerReaders.put(s, null);
                                        return DList.EMPTY();
                                    }

                                    innerReaders.put(s, reader);
                                    return DList.singleton(variant);
                                } catch (IOException e) {
                                    innerReaders.put(s, null);
                                    return DList.EMPTY();
                                }
                            }
                        }

                        @Override
                        public void close() throws IOException {
                            super.close();
                            for (VariantReader reader : innerReaders.values()) {
                                if (reader != null) {
                                    reader.close();
                                }
                            }
                            innerReaders.clear();
                        }
                    };
                }
            }).submit(threadNum);


            bar.close();
            completeTaskResult.setOutputPath(outputFile.getCanonicalPath());
            globalTaskTracker().recordTaskCompletion(completeTaskResult);
            context.put("UpdatedBaseVariantSet", true);
        } else {
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
        }


        ECCTable manager = new ECCTable(this.outputFile);
        StringBuilder outVFInfoBuilder = new StringBuilder();
        if (countObsCaseFail.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countObsCaseFail.sum()).append(" variants in cases with call rate < ").append(io.popupQCOptions.minObsRateCase * 100).append("% are excluded.");
        if (countObsControlFail.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countObsControlFail.sum()).append(" variants in controls with call rate < ").append(io.popupQCOptions.minObsRateControl * 100).append("% are excluded.");
        if (countHweCaseFail.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countHweCaseFail.sum()).append(" variants in cases with Hardy-Weinberg test P < ").append(io.popupQCOptions.hweCase).append(" are excluded.");
        if (countHweControlFail.sum() > 0)
            outVFInfoBuilder.append("\n  ").append(countHweControlFail.sum()).append(" variants in controls with Hardy-Weinberg test P < ").append(io.popupQCOptions.hweControl).append(" are excluded.");
        // Add other case/control related logs...
        String outVFInfo = outVFInfoBuilder.toString();
        if (!outVFInfo.isEmpty()) {
            KggAppRuntime.GlobalLogger.info("Case/Control specific filtration summaries for {}: {}", inputFile.getName(), outVFInfo);
        }

        KggAppRuntime.GlobalLogger.info("{} variants passed all filters and are stored in {}.", manager.numOfRecords(), inputFile.getPath());
        context.put("AnnotationBaseVariantFile", this.outputFile);
    }

    private String digest(DList<String> phenotypeName) {
        StringBuilder sb = new StringBuilder(256);
        sb.append(phenotypeName.joinToString(","));
        // FIXME: ITrack.digestField(io, "hweCase", "hweControl");
        sb.append('|').append(io.popupQCOptions.hweCase).append('|').append(io.popupQCOptions.hweControl).append('|').append(io.popupQCOptions.minObsRateCase).append('|').append(io.popupQCOptions.minObsRateControl).append('|').append(io.popupQCOptions.localMafCase).append('|').append(io.popupQCOptions.localMafControl).append('|').append(io.popupQCOptions.localAfCase).append('|').append(io.popupQCOptions.localAfControl).append('|').append(io.popupQCOptions.minCaseControlMafRatio).append('|').append(io.popupQCOptions.minCaseControlAfRatio);
        return ITrack.digest(sb.toString());
    }

    private String digestFile(File file) {
        StringBuilder sb = new StringBuilder(256);
        sb.append('|').append(file.getName()).append('|').append(file.length()).append("|").append(file.lastModified());
        return ITrack.digest(sb.toString());
    }
}