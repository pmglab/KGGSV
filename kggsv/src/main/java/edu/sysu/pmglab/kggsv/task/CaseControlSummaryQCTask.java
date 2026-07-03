package edu.sysu.pmglab.kggsv.task;

import edu.sysu.pmglab.container.interval.FloatInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldGroupMeta;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.ThreadQueue;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.qualitycontrol.HardyWeinbergCalculator;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.option.PopupQCOptions;
import edu.sysu.pmglab.kggsv.Utility;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.progressbar.ProgressBar;

import java.io.File;
import java.io.IOException;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;
import java.util.Optional;
import java.util.concurrent.atomic.LongAdder;


/**
 * Case/Control Summary Quality Control Task
 * Refactored for better readability and maintainability.
 */
public class CaseControlSummaryQCTask implements ITask {
    // Field Name Constants
    private static final String FN_REF_HOM = "RefHomGtyNum";
    private static final String FN_HET = "HetGtyNum";
    private static final String FN_ALT_HOM = "AltHomGtyNum";
    private static final String FN_MISSING = "MissingGtyNum";
    private static final String FN_NON_MISSING = "NonMissingGtyNum";
    private static final String SUFFIX_CASE = "_CASE";
    private static final String SUFFIX_CONTROL = "_CONTROL";
    private static final Genotype GT_00 = Genotype.of(0, 0);
    private static final Genotype GT_01 = Genotype.of(0, 1);
    private static final Genotype GT_10 = Genotype.of(1, 0);
    private static final Genotype GT_11 = Genotype.of(1, 1);
    private static final Genotype GT_MISSING = Genotype.of(-1, -1);
    private final GeneralIOOptions inputsOptions;
    private File outputFile;

    public CaseControlSummaryQCTask(File outputDir, GeneralIOOptions inputsOptions, boolean makeDir) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }

        this.outputFile = new File(FileUtils.getSubFile(outputDir.getPath(), OutputFileNameSet.getAnnotationFileName()));
        this.inputsOptions = inputsOptions;
    }


    @Override
    public void execute(Status status, Context context) throws Exception {
        // 1. Context Setup & Check
        File inputFile = context.cast("AnnotationBaseVariantSet");
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        String[] phenotypeNames = GlobalPedIndividuals.getPhenotypeNames().toArray(new String[0]);
        if (phenotypeNames.length==0) return;
        PopupQCOptions cohortQCMertix = inputsOptions.popupQCOptions;
        File currentOutputFile = outputFile;
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), digest(phenotypeNames, cohortQCMertix));
        Optional<File> outputPathOpt = KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);

        if (updatedVariantSet != null && !updatedVariantSet && outputPathOpt.isPresent() && this.outputFile.exists()) {
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
            context.put("AnnotationBaseVariantSet", this.outputFile);
            return;
        }

        try {
            ECCTable eccTable = new ECCTable(inputFile);
            // 2. Parse Subject Groups (Phenotypes -> Case/Control IDs)
            IntDList packIndivIndexesInPed = context.cast("packIndivIndexesInPed");
            outputFile = currentOutputFile;
            //ensure phenotypes of all subjects are re-arranged according to the genotype order
            SubjectGroupMap subjectMap = parseSubjectGroups(phenotypeNames, packIndivIndexesInPed);
            PhenotypeRuntime[] activePhenotypes = buildActivePhenotypes(phenotypeNames, subjectMap);

            // 3. Initialize Statistics Counters
            QCStatistics stats = new QCStatistics();


            // 4. Prepare Reader/Writer
            int nThreads = inputsOptions.runtimeGroup.threads;
            DList<ECCReader> readers;
            try (ECCReader splitReader = new ECCReader(eccTable)) {
                readers = splitReader.part(nThreads);
            }
            FieldCollection sourceSchema = eccTable.getFields();
            // --- Refactored: Create Writer using helper method ---
            ECCWriter writer = createECCWriter(sourceSchema, readers.size(), activePhenotypes);
            writer.addOptions(eccTable.getOptions());
            writer.addMetas(eccTable.getMetas());

            // 5. Parallel Execution
            ThreadQueue threadPool = new ThreadQueue(readers.size());
            ProgressBar progressBar = new ProgressBar.Builder().setInitialMax(eccTable.numOfRecords()).setBarRenderer("SV Summary", "SV").start();

            for (int i = 0; i < readers.size(); i++) {
                final int readerIndex = i;
                threadPool.addTask((s, c) -> processPart(readers.get(readerIndex), writer, readerIndex, sourceSchema, activePhenotypes, cohortQCMertix, stats, progressBar));
            }

            threadPool.close();
            writer.close();
            // Don't forget to close the text writer if used
            progressBar.close();

            // 6. Logging & Output Update
            logQCResults(inputFile, stats, cohortQCMertix);

            ECCTable resultTable = new ECCTable(this.outputFile);
            KggAppRuntime.GlobalLogger.info("{} variants passed all filters and are stored in {}.", resultTable.numOfRecords(), inputFile.getPath());


            completeTaskResult.setOutputPath(this.outputFile);
            KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResult);
            context.put("UpdatedBaseVariantSet", true);
            context.put("AnnotationBaseVariantSet", this.outputFile);
        } catch (Exception e) {
            outputFile.delete();
            throw new RuntimeException(e);
        }
    }

    /**
     * Core processing loop for a single thread.
     */
    private void processPart(ECCReader reader, ECCWriter writer, int writerIndex, FieldCollection sourceSchema, PhenotypeRuntime[] activePhenotypes, PopupQCOptions filter, QCStatistics stats, ProgressBar progressBar) throws IOException {
        IRecord recordRead = reader.getRecord();
        IRecord recordWrite = writer.getRecord();
        boolean failedAQC;
        Map<String, ECCReader> gtyReaders = new HashMap<>(16);

        while (reader.read(recordRead)) {
            // Copy basic info
            for (FieldMeta fieldMeta : sourceSchema) {
                recordWrite.set(fieldMeta, recordRead.get(fieldMeta));
            }

            String gtySourcePath = recordRead.get("SOURCE@FILE_ID");
            long pointer = recordRead.get("SOURCE@FILE_POINTER");

            ECCReader gtyReader = gtyReaders.get(gtySourcePath);
            if (gtyReader == null) {
                if (gtySourcePath.endsWith(".pack")) {
                    Packer packer = new Packer().unpack(LiveFile.of(gtySourcePath), LiveFile.of(gtySourcePath + ".pix"));
                    gtyReader = new ECCReader(new ECCTable(packer.get(0)));
                    packer.clear();
                } else {
                    gtyReader = new ECCReader(new ECCTable(gtySourcePath));
                }
                gtyReaders.put(gtySourcePath, gtyReader);
            }
            gtyReader.seek(pointer);

            IGenotypes genotypes = FieldType.genotypes.decode(gtyReader.read().get("GENOTYPE", "genotype"));
            failedAQC = false;
            // Iterate only active phenotypes
            for (PhenotypeRuntime phenotype : activePhenotypes) {
                GenotypeStats caseStats = null;
                GenotypeStats controlStats = null;

                // --- Case QC ---
                if (phenotype.haveCase) {
                    caseStats = calculateGenotypeStats(genotypes, phenotype.caseIDs);
                    if (!checkGroupFilters(caseStats, filter.minObsRateCase, filter.localAfCase, filter.localMafCase, filter.hweCase, stats.obsCaseFail, stats.altCase, stats.mafCase, stats.hweCaseFail)) {
                        failedAQC = true;
                        break; // Fail fast for this variant
                    }
                }

                // --- Control QC ---
                if (phenotype.haveControl) {
                    controlStats = calculateGenotypeStats(genotypes, phenotype.controlIDs);
                    if (!checkGroupFilters(controlStats, filter.minObsRateControl, filter.localAfControl, filter.localMafControl, filter.hweControl, stats.obsControlFail, stats.altControl, stats.mafControl, stats.hweControlFail)) {
                        failedAQC = true;
                        break;
                    }
                }

                // --- Case-Control Comparative QC ---
                if (phenotype.haveCase && phenotype.haveControl) {
                    if (!checkComparativeFilters(caseStats, controlStats, filter.minCaseControlAfRatio, filter.minCaseControlMafRatio, stats.altRatio, stats.mafRatio)) {
                        failedAQC = true;
                        break;
                    }
                }

                // --- Write Fields for this Phenotype ---
                writePhenotypeFields(recordWrite, phenotype, caseStats, controlStats);
            }

            if (!failedAQC) {
                writer.write(writerIndex, recordWrite);
            }
            progressBar.step(1);
        }
        reader.close();
        for (ECCReader gtyReader : gtyReaders.values()) {
            gtyReader.close();
        }
    }

    /**
     * Refactored: Create ECCWriter with specific field definitions.
     */
    private ECCWriter createECCWriter(FieldCollection sourceSchema, int nThreads, PhenotypeRuntime[] activePhenotypes) throws IOException {
        // 1. Initialize Writer with Source Schema (Basic Variant Info)
        ECCOutputOption eccOutputOption = new ECCOutputOption(outputFile).addFields(sourceSchema);

        // 2. Iterate Phenotypes and add specific columns
        for (PhenotypeRuntime phenotype : activePhenotypes) {
            String groupName = phenotype.name + "_GTY_SUM";
            final FieldGroupMeta fields = new FieldGroupMeta(groupName);

            if (phenotype.haveCase) {
                addGenotypeFields(fields, SUFFIX_CASE);
            }
            if (phenotype.haveControl) {
                addGenotypeFields(fields, SUFFIX_CONTROL);
            }

            eccOutputOption.addFields(fields);
        }
        return eccOutputOption.instance(nThreads);
    }

    /**
     * Helper to add the 5 standard genotype count fields.
     */
    private void addGenotypeFields(FieldGroupMeta fields, String suffix) {
        fields.addField(FN_REF_HOM + suffix, FieldType.varInt32);
        fields.addField(FN_HET + suffix, FieldType.varInt32);
        fields.addField(FN_ALT_HOM + suffix, FieldType.varInt32);
        fields.addField(FN_MISSING + suffix, FieldType.varInt32);
        fields.addField(FN_NON_MISSING + suffix, FieldType.varInt32);
    }

    /**
     * Calculates genotype counts for a subset of IDs.
     */
    private GenotypeStats calculateGenotypeStats(IGenotypes genotypes, IntDList subIds) {
        int aa = 0, ab = 0, bb = 0, missing = 0;
        int ac = 0, an = 0;
        for (int i = 0; i < subIds.size(); i++) {
            Genotype g = genotypes.get(subIds.get(i));
            if (g == null || g.equals(GT_MISSING) || g.getAN() == 0) {
                missing++;
                continue;
            }
            if (g.equals(GT_00)) {
                aa++;
            } else if (g.equals(GT_11)) {
                bb++;
            } else if (g.equals(GT_01) || g.equals(GT_10)) {
                ab++;
            } else {
                // Multi-allelic or unexpected coding: conservatively map to missing for QC counting
                missing++;
                continue;
            }
            ac += g.getAC();
            an += g.getAN();
        }
        return new GenotypeStats(aa, ab, bb, missing, ac, an);
    }

    /**
     * Checks filters for a single group (Case or Control).
     * Returns true if passed, false if failed.
     */
    private boolean checkGroupFilters(GenotypeStats s, Float minObsRate, FloatInterval localAf, FloatInterval localMaf, Double hweThreshold, LongAdder obsFail, LongAdder altCounter, LongAdder mafCounter, LongAdder hweFail) {
        // 1. Observation Rate (Call Rate)
        if (minObsRate != null) {
            int total = s.aa + s.ab + s.bb + s.missing; // Total subjects
            float obsRate = total == 0 ? 0 : (1.0f - (float) s.missing / total);
            if (obsRate < minObsRate) {
                obsFail.increment();
                return false;
            }
        }

        // 2. Local Allele Frequency (AF)
        if (localAf != null) {
            if (!localAf.contains(s.af)) return false;
            if (altCounter != null)
                altCounter.increment(); // Count passed variants? Original logic implies counting usage
        }

        // 3. Local Minor Allele Frequency (MAF)
        if (localMaf != null) {
            float maf = s.af > 0.5f ? 1 - s.af : s.af;
            if (!localMaf.contains(maf)) return false;
            if (mafCounter != null) mafCounter.increment();
        }

        // 4. HWE
        if (hweThreshold != null && s.an > 0 && s.ac > 0) {
            double pValue = HardyWeinbergCalculator.calculate(s.aa, s.ab, s.bb, true);
            if (pValue < hweThreshold) {
                hweFail.increment();
                return false;
            }
        }

        return true;
    }

    private boolean checkComparativeFilters(GenotypeStats caseS, GenotypeStats ctrlS, Float minAfRatio, Float minMafRatio, LongAdder altRatioCounter, LongAdder mafRatioCounter) {
        if (minAfRatio != null) {
            if (caseS.af < ctrlS.af * minAfRatio) return false;
            altRatioCounter.increment();
        }

        if (minMafRatio != null) {
            float caseMaf = caseS.af > 0.5f ? 1 - caseS.af : caseS.af;
            float ctrlMaf = ctrlS.af > 0.5f ? 1 - ctrlS.af : ctrlS.af;
            if (caseMaf < ctrlMaf * minMafRatio) return false;
            mafRatioCounter.increment();
        }
        return true;
    }

    private void writePhenotypeFields(IRecord record, PhenotypeRuntime phenotype, GenotypeStats caseS, GenotypeStats ctrlS) {
        if (caseS != null) {
            record.set(phenotype.caseRefHomField, caseS.aa);
            record.set(phenotype.caseHetField, caseS.ab);
            record.set(phenotype.caseAltHomField, caseS.bb);
            record.set(phenotype.caseMissingField, caseS.missing);
            record.set(phenotype.caseNonMissingField, caseS.aa + caseS.ab + caseS.bb);
        }
        if (ctrlS != null) {
            record.set(phenotype.controlRefHomField, ctrlS.aa);
            record.set(phenotype.controlHetField, ctrlS.ab);
            record.set(phenotype.controlAltHomField, ctrlS.bb);
            record.set(phenotype.controlMissingField, ctrlS.missing);
            record.set(phenotype.controlNonMissingField, ctrlS.aa + ctrlS.ab + ctrlS.bb);
        }
    }

    /**
     * Parses global pedigree data to classify subjects into Case/Control/Other lists.
     */
    private SubjectGroupMap parseSubjectGroups(String[] phenotypeNames, IntDList eccSubjInPedIndexes) {
        SubjectGroupMap map = new SubjectGroupMap(phenotypeNames.length);
        int subjectNum = eccSubjInPedIndexes.size();
        boolean[] binaryPhenotypes = new boolean[phenotypeNames.length];
        for (int pIdx = 0; pIdx < phenotypeNames.length; pIdx++) {
            binaryPhenotypes[pIdx] = GlobalPedIndividuals.isBinaryPhenotypes(pIdx);
        }

        // ensure phenotypes of all subjects are re-arranged according to the genotype order
        for (int i = 0; i < subjectNum; i++) {
            int index = eccSubjInPedIndexes.get(i);
            if (index == -1) {
                continue;
            }
            double[] phenotypes = GlobalPedIndividuals.get(index, "phenotypes");
            for (int pIdx = 0; pIdx < phenotypeNames.length; pIdx++) {
                if (!binaryPhenotypes[pIdx]) {
                    continue;
                }
                double val = phenotypes[pIdx];
                if(Double.isNaN(val)) continue;
                if ((int) val == 1) {
                    map.caseIDs[pIdx].add(i);
                } else if ((int) val == 0) {
                    map.controlIDs[pIdx].add(i);
                }
            }
        }

        for (int pIdx = 0; pIdx < phenotypeNames.length; pIdx++) {
            if (!binaryPhenotypes[pIdx]) {
                continue;
            }
            map.haveCases[pIdx] = !map.caseIDs[pIdx].isEmpty();
            map.haveControls[pIdx] = !map.controlIDs[pIdx].isEmpty();
            KggAppRuntime.GlobalLogger.info("{} subjects ({} cases, {} controls) for phenotype {}.", map.caseIDs[pIdx].size() + map.controlIDs[pIdx].size(), map.caseIDs[pIdx].size(), map.controlIDs[pIdx].size(), phenotypeNames[pIdx]);
        }

        return map;
    }

    private PhenotypeRuntime[] buildActivePhenotypes(String[] phenotypeNames, SubjectGroupMap map) {
        DList<PhenotypeRuntime> active = DList.init();
        for (int i = 0; i < map.haveCases.length; i++) {
            if (map.haveCases[i] || map.haveControls[i]) {
                active.add(new PhenotypeRuntime(phenotypeNames[i], map.caseIDs[i], map.controlIDs[i], map.haveCases[i], map.haveControls[i]));
            }
        }
        return active.toArray(new PhenotypeRuntime[0]);
    }

    // --- Helper Classes ---

    private void logQCResults(File inputFile, QCStatistics stats, PopupQCOptions filter) {
        StringBuilder sb = new StringBuilder();
        appendLog(sb, stats.obsCaseFail.sum(), "variants in cases with call rate < " + (Float.isNaN(filter.minObsRateCase) ? 0 : filter.minObsRateCase * 100) + "%");
        appendLog(sb, stats.obsControlFail.sum(), "variants in controls with call rate < " + (Float.isNaN(filter.minObsRateControl) ? 0 : filter.minObsRateControl * 100) + "%");
        appendLog(sb, stats.hweCaseFail.sum(), "variants in cases with HWE P < " + filter.hweCase);
        appendLog(sb, stats.hweControlFail.sum(), "variants in controls with HWE P < " + filter.hweControl);

        String log = sb.toString();
        if (!log.isEmpty()) {
            KggAppRuntime.GlobalLogger.info("Case/Control filtration summary for {}: {}", inputFile.getName(), log);
        }
    }

    private void appendLog(StringBuilder sb, long count, String msg) {
        if (count > 0) sb.append("\n  ").append(count).append(" ").append(msg).append(" are excluded.");
    }

    private String digest(String[] phenotypeName, PopupQCOptions cohortQCMertix) {
        StringBuilder sb = new StringBuilder(256);
        sb.append(Arrays.toString(phenotypeName));
        sb.append('|').append(cohortQCMertix.hweCase).append('|').append(cohortQCMertix.hweControl).append('|').append(cohortQCMertix.minObsRateCase).append('|').append(cohortQCMertix.minObsRateControl).append('|').append(cohortQCMertix.localMafCase).append('|').append(cohortQCMertix.localMafControl).append('|').append(cohortQCMertix.localAfCase).append('|').append(cohortQCMertix.localAfControl).append('|').append(cohortQCMertix.minCaseControlMafRatio).append('|').append(cohortQCMertix.minCaseControlAfRatio);
        return ITrack.digest(sb.toString());
    }

    private static class SubjectGroupMap {
        final protected IntDList[] caseIDs;
        final protected IntDList[] controlIDs;
        final protected boolean[] haveCases;
        final protected boolean[] haveControls;

        SubjectGroupMap(int size) {
            caseIDs = new IntDList[size];
            controlIDs = new IntDList[size];
            haveCases = new boolean[size];
            haveControls = new boolean[size];
            for (int i = 0; i < size; i++) {
                caseIDs[i] = IntDList.init();
                controlIDs[i] = IntDList.init();
            }
        }
    }

    private static class PhenotypeRuntime {
        final String name;
        final IntDList caseIDs;
        final IntDList controlIDs;
        final boolean haveCase;
        final boolean haveControl;

        final String caseRefHomField;
        final String caseHetField;
        final String caseAltHomField;
        final String caseMissingField;
        final String caseNonMissingField;

        final String controlRefHomField;
        final String controlHetField;
        final String controlAltHomField;
        final String controlMissingField;
        final String controlNonMissingField;

        PhenotypeRuntime(String name, IntDList caseIDs, IntDList controlIDs, boolean haveCase, boolean haveControl) {
            this.name = name;
            this.caseIDs = caseIDs;
            this.controlIDs = controlIDs;
            this.haveCase = haveCase;
            this.haveControl = haveControl;
            String prefix = name + "_GTY_SUM@";
            this.caseRefHomField = haveCase ? prefix + FN_REF_HOM + SUFFIX_CASE : null;
            this.caseHetField = haveCase ? prefix + FN_HET + SUFFIX_CASE : null;
            this.caseAltHomField = haveCase ? prefix + FN_ALT_HOM + SUFFIX_CASE : null;
            this.caseMissingField = haveCase ? prefix + FN_MISSING + SUFFIX_CASE : null;
            this.caseNonMissingField = haveCase ? prefix + FN_NON_MISSING + SUFFIX_CASE : null;
            this.controlRefHomField = haveControl ? prefix + FN_REF_HOM + SUFFIX_CONTROL : null;
            this.controlHetField = haveControl ? prefix + FN_HET + SUFFIX_CONTROL : null;
            this.controlAltHomField = haveControl ? prefix + FN_ALT_HOM + SUFFIX_CONTROL : null;
            this.controlMissingField = haveControl ? prefix + FN_MISSING + SUFFIX_CONTROL : null;
            this.controlNonMissingField = haveControl ? prefix + FN_NON_MISSING + SUFFIX_CONTROL : null;
        }
    }

    private static class GenotypeStats {
        final int aa, ab, bb, missing;
        final int ac, an;
        final float af;

        GenotypeStats(int aa, int ab, int bb, int missing, int ac, int an) {
            this.aa = aa;
            this.ab = ab;
            this.bb = bb;
            this.missing = missing;
            this.ac = ac;
            this.an = an;
            this.af = an == 0 ? 0f : (float) ac / an;
        }
    }

    private static class QCStatistics {
        final LongAdder obsCaseFail = new LongAdder();
        final LongAdder obsControlFail = new LongAdder();
        final LongAdder hweCaseFail = new LongAdder();
        final LongAdder hweControlFail = new LongAdder();
        final LongAdder mafCase = new LongAdder();
        final LongAdder mafControl = new LongAdder();
        final LongAdder altCase = new LongAdder();
        final LongAdder altControl = new LongAdder();
        final LongAdder mafRatio = new LongAdder();
        final LongAdder altRatio = new LongAdder();
    }
}