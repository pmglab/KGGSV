package edu.sysu.pmglab.io;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.Individuals;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.text.TextRecord;
import edu.sysu.pmglab.io.text.reader.CustomSeparator;
import edu.sysu.pmglab.io.text.reader.IHeaderParser;
import edu.sysu.pmglab.io.text.reader.ISeparator;
import edu.sysu.pmglab.io.text.reader.TextRecordReader;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.io.OrderSeparator;
import gnu.trove.map.hash.THashMap;

import java.io.IOException;
import java.util.HashSet;
import java.util.Iterator;
import java.util.Map;
import java.util.Set;
import java.util.function.Supplier;

/**
 * 全局 pedigree 个体入口（单例枚举），委托给 {@link PedIndividualsCore} 完成实际加载与存储。
 */
public enum GlobalPedIndividuals implements Iterable<IRecord> {
    INSTANCE;

    /**
     * 惰性创建，避免与 {@link KggAppRuntime} 静态初始化循环依赖。
     */
    private static volatile PedIndividualsCore core;

    private static PedIndividualsCore core() {
        PedIndividualsCore c = core;
        if (c == null) {
            synchronized (GlobalPedIndividuals.class) {
                c = core;
                if (c == null) {
                    c = new PedIndividualsCore(
                            OrderSeparator::new,
                            (format, args) -> KggAppRuntime.pedIndividualsInfoLogger().info(format, args));
                    core = c;
                }
            }
        }
        return c;
    }

    public static Set<String> getSubjectWithNas() {
        return core().getSubjectWithNas();
    }

    public static boolean isBinaryPhenotypes(int index) {
        return core().isBinaryPhenotypes(index);
    }

    public static String getPhenotypeName(int i) {
        return core().getPhenotypeName(i);
    }

    public static DList<String> getPhenotypeNames() {
        return core().getPhenotypeNamesAsList();
    }

    public static DList<String> getCovariableNames() {
        return core().getCovariableNamesAsList();
    }

    public static boolean[] getIsBinaryPhenotypes() {
        return core().getIsBinaryPhenotypes();
    }

    public static GlobalPedIndividuals append(InputPhenotypeFileSet pedPhenoFileSet) throws IOException {
        GlobalPedIndividuals.load(pedPhenoFileSet.file, pedPhenoFileSet.phenotypeNameIndex,
                pedPhenoFileSet.covariableNameIndexes, pedPhenoFileSet.compositeSubjectID, pedPhenoFileSet.missingLabel);
        return INSTANCE;
    }

    public static GlobalPedIndividuals load(LiveFile pedFile, int[] majorPheItemIndex,
                                            int[] covPhenotypeColIDs, boolean compositeID, String missingLabel) throws IOException {
        core().load(pedFile, majorPheItemIndex, covPhenotypeColIDs, compositeID, missingLabel);
        return INSTANCE;
    }

    public static Individuals getIndividuals() {
        return core().getIndividuals();
    }

    public static boolean append(LiveFile pedFile, int[] majorPheItemIndex,
                                 int[] covPhenotypeColIDs, boolean compositeID, String missingLabel) throws IOException {
        return core().append(pedFile, majorPheItemIndex, covPhenotypeColIDs, compositeID, missingLabel);
    }

    public static IntDList alignIndexTo(Individuals other) {
        return core().alignIndexTo(other);
    }

    public static <V> V get(int index, String fieldName) {
        return core().get(index, fieldName);
    }

    public static <V> V get(String uid, String fieldName) {
        return core().get(uid, fieldName);
    }

    public static int size() {
        return core().size();
    }

    public static void appendUniqueIDs(IndexableSet<String> ids) {
        core().appendUniqueIDs(ids);
    }

    /**
     * 从全局 pedigree 中删除给定 UID：更新 {@link Individuals}、{@code subjectWithNas}、{@code otherInfos}，
     * 并在确有个体被移除时按剩余样本重算 {@code isBinaryPhenotypes} 及二分类表型的编码（与 load 末尾逻辑一致）。
     *
     * @param unavailableUIDs 要删除的 UID 集合；null 或空则不做任何事
     * @return 实际从 {@link Individuals} 中删除的行数
     */
    public static int removeUnavailableUIDs(IndexableSet<String> unavailableUIDs) {
        return core().removeUnavailableUIDs(unavailableUIDs);
    }

    public static IndexableSet<String> uniqueIDs() {
        return core().uniqueIDs();
    }

    public static Individuals getAllIndividuals() {
        return core().getAllIndividuals();
    }

    public static void noPedFileInput(boolean noPedFileInput) {
        core().noPedFileInput(noPedFileInput);
    }

    public static void appendIndividuals(String uid) {
        core().appendIndividuals(uid);
    }

    public static boolean noPedFileInput() {
        return core().noPedFileInput();
    }

    public void setBinaryPhenotypes(boolean[] binaryPhenotypes) {
        core().setBinaryPhenotypes(binaryPhenotypes);
    }

    @Override
    public Iterator<IRecord> iterator() {
        return null;
    }

    /**
     * 统一日志接口，避免直接依赖 SNV/SV 任一 logger 实现。
     */
    public interface InfoLogger {
        void info(String format, Object... args);
    }
}

/**
 * 共享 pedigree 个体管理器，封装 SNV/SV 公共的个体读取与 phenotype 处理逻辑。
 */
final class PedIndividualsCore {
    private final Individuals individuals = new Individuals();
    private final Map<String, Map<String, Object>> otherInfos = new THashMap<>();
    private final Set<String> subjectWithNas = new HashSet<>();
    private final Supplier<ISeparator> separatorSupplier;
    private final GlobalPedIndividuals.InfoLogger infoLogger;
    private boolean noPedFileInput = false;
    private boolean[] isBinaryPhenotypes;
    private String[] phenotypeNames;
    private String[] covariableNames;

    PedIndividualsCore(Supplier<ISeparator> separatorSupplier, GlobalPedIndividuals.InfoLogger infoLogger) {
        this.separatorSupplier = separatorSupplier;
        this.infoLogger = infoLogger;
    }

    public Set<String> getSubjectWithNas() {
        return subjectWithNas;
    }

    public boolean isBinaryPhenotypes(int index) {
        return isBinaryPhenotypes != null && isBinaryPhenotypes[index];
    }

    public String getPhenotypeName(int i) {
        return phenotypeNames[i];
    }

    public DList<String> getPhenotypeNamesAsList() {
        DList<String> names = DList.init();
        if (phenotypeNames != null) {
            names.addAll(phenotypeNames);
        }
        return names;
    }

    public String[] getPhenotypeNamesAsArray() {
        return phenotypeNames;
    }

    public String[] getCovariableNamesAsArray() {
        return covariableNames;
    }

    public DList<String> getCovariableNamesAsList() {
        DList<String> names = DList.init();
        if (covariableNames != null) {
            names.addAll(covariableNames);
        }
        return names;
    }

    public boolean[] getIsBinaryPhenotypes() {
        return isBinaryPhenotypes;
    }

    public void setBinaryPhenotypes(boolean[] binaryPhenotypes) {
        isBinaryPhenotypes = binaryPhenotypes;
    }

    public void load(LiveFile pedFile, int[] majorPheItemIndex, int[] covPhenotypeColIDs, boolean compositeID, String missingLabel) throws IOException {
        individuals.clear();
        otherInfos.clear();
        append(pedFile, majorPheItemIndex, covPhenotypeColIDs, compositeID, missingLabel);
    }

    public Individuals getIndividuals() {
        return individuals;
    }

    public boolean append(LiveFile pedFile, int[] majorPheItemIndex, int[] covPhenotypeColIDs, boolean compositeID, String missingLabel) throws IOException {
        final ISeparator orderSeparator = separatorSupplier.get();
        TextRecordReader reader = TextRecordReader.setInput(pedFile)
                .setHeaderParser((values, separator, header) -> {
                    DList<Bytes> firstLine = new CustomSeparator(orderSeparator).split(values);
                    boolean containsHeaderLine;
                    if (firstLine.size() <= 5) {
                        throw new RuntimeException("Missing mandatory fields: FID IID PID MID SEX");
                    }
                    Bytes fid = firstLine.get(0).trim();
                    if (fid.toString().equalsIgnoreCase("FID")) {
                        containsHeaderLine = true;
                        if (!(firstLine.get(1).toString().equalsIgnoreCase("IID")
                                && (firstLine.get(2).toString().equalsIgnoreCase("PID") || firstLine.get(2).toString().equalsIgnoreCase("FATID")|| firstLine.get(2).toString().equalsIgnoreCase("FAID"))
                                && (firstLine.get(3).toString().equalsIgnoreCase("MID") || firstLine.get(3).toString().equalsIgnoreCase("MOTID")|| firstLine.get(3).toString().equalsIgnoreCase("MOID"))
                                && firstLine.get(4).toString().equalsIgnoreCase("SEX"))) {
                            throw new RuntimeException("Missing mandatory fields: FID IID PID/FATID MID/MOTID SEX");

                        }
                    } else {
                        containsHeaderLine = false;
                    }

                    if (containsHeaderLine) {
                        IHeaderParser.FIRST_LINE.parse(values, separator, header);
                        return true;
                    } else {
                        header.add("FID");
                        header.add("IID");
                        header.add("PID");
                        header.add("MID");
                        header.add("SEX");
                        for (int i = 5; i < firstLine.size(); i++) {
                            header.add("Pheno_" + (i - 4));
                        }
                        return false;
                    }
                })
                .setSeparator(new CustomSeparator(separatorSupplier.get()))
                .instance();

        TextRecord input = null;
        int covTraitCol;
        boolean hasDefinedTraits = false;
        IndexableSet<String> header = reader.getFields();
        if (covPhenotypeColIDs != null) {
            hasDefinedTraits = true;
            covariableNames = new String[covPhenotypeColIDs.length];
            for (int i = 0; i < covPhenotypeColIDs.length; i++) {
                covariableNames[i] = header.valueOf(covPhenotypeColIDs[i]);
            }
        } else {
            //if covariableNames is not specified, we will not use any covariable
            //       covariableNames = new String[Math.max(0, header.size() - 6)];
//            for (int i = 0; i < covariableNames.length; i++) {
//                covariableNames[i] = header.valueOf(6 + i);
//            }
        }

        if (majorPheItemIndex != null) {
            hasDefinedTraits = true;
            phenotypeNames = new String[majorPheItemIndex.length];
            for (int i = 0; i < majorPheItemIndex.length; i++) {
                phenotypeNames[i] = header.valueOf(majorPheItemIndex[i]);
            }
        } else {
            phenotypeNames = new String[]{header.valueOf(5)};
        }

        int effectiveNum = 0;
        boolean checkMissingLabel = missingLabel != null;
        IndexableSet<Double>[] phenotypeValueSet = null;
        boolean hasNa;
        int missingNum = 0;
        try {
            subjectWithNas.clear();
            while ((input = reader.read()) != null) {
                hasNa = false;
                final String FID = input.get(0).toString().trim();
                if (FID.isEmpty()) {
                    continue;
                }
                final String IID = input.get(1).toString().trim();
                final String UID = compositeID ? FID + "_" + IID : IID;
                final String PID = input.get(2).toString().trim();
                final String MID = input.get(3).toString().trim();
                final int GENDER = input.get(4).parseTextToInt();

                double[] phenotypes = null;
                boolean hasGenotypes = false;
                double[] covarTraits = null;
                int inputSize = input.size();
                boolean anyNA;
                Bytes phenoStr;
                if (hasDefinedTraits) {
                    if (majorPheItemIndex != null) {
                        phenotypes = new double[majorPheItemIndex.length];
                        covTraitCol = 0;
                        anyNA = false;
                        for (int id : majorPheItemIndex) {
                            Bytes byteCode = input.get(id).trim();
                            if (checkMissingLabel && byteCode.toString().equals(missingLabel)) {
                                phenotypes[covTraitCol] = Double.NaN;
                                anyNA = true;
                            } else {
                                phenotypes[covTraitCol] = byteCode.parseTextToDouble();
                            }
                            covTraitCol++;
                        }
                        if (anyNA) {
                            subjectWithNas.add(UID);
                            hasNa = true;
                        }
                    }
                    if (covPhenotypeColIDs != null) {
                        covarTraits = new double[covPhenotypeColIDs.length];
                        covTraitCol = 0;
                        for (int id : covPhenotypeColIDs) {
                            Bytes byteCode = input.get(id).trim();
                            if (checkMissingLabel && byteCode.toString().equals(missingLabel)) {
                                covarTraits[covTraitCol] = Double.NaN;
                                hasNa = true;
                                subjectWithNas.add(UID);
                            } else {
                                covarTraits[covTraitCol] = byteCode.parseTextToDouble();
                            }
                            covTraitCol++;
                        }
                    }
                } else {
                    majorPheItemIndex = new int[]{5};
                    if (inputSize > 5) {
                        phenoStr = input.get(majorPheItemIndex[0]).trim();
                        if (!checkMissingLabel || !phenoStr.toString().equals(missingLabel)) {
                            phenotypes = new double[]{phenoStr.parseTextToDouble()};
                            for (double v : phenotypes) {
                                if (Double.isNaN(v)) {
                                    hasNa = true;
                                    break;
                                }
                            }
                        } else {
                            hasNa = true;
                            subjectWithNas.add(UID);
                        }
                    }
                    covTraitCol = 0;
                    covarTraits = new double[Math.max(0, inputSize - 6)];
                    for (int i = 6; i < inputSize; i++) {
                        Bytes byteCode = input.get(i).trim();
                        if (checkMissingLabel && byteCode.toString().equals(missingLabel)) {
                            covarTraits[covTraitCol] = Double.NaN;
                            hasNa = true;
                            subjectWithNas.add(UID);
                        } else {
                            covarTraits[covTraitCol] = byteCode.parseTextToDouble();
                        }
                        covTraitCol++;
                    }
                }

                individuals.add(UID, FID, IID, PID, MID, GENDER, phenotypes, hasGenotypes, covarTraits, UID);
                effectiveNum++;

                if (phenotypeValueSet == null && phenotypes != null) {
                    phenotypeValueSet = new IndexableSet[phenotypes.length];
                    for (int i = 0; i < phenotypeValueSet.length; i++) {
                        phenotypeValueSet[i] = new LinkedSet<>();
                    }
                }
                if (phenotypeValueSet != null) {
                    for (int i = 0; i < phenotypeValueSet.length; i++) {
                        if (!Double.isNaN(phenotypes[i])) {
                            phenotypeValueSet[i].add(phenotypes[i]);
                        }
                    }
                }
                if (hasNa) {
                    missingNum++;
                }
            }

            reader.close();
            if (phenotypeValueSet != null) {
                isBinaryPhenotypes = new boolean[phenotypeValueSet.length];
                double[] phenotypes;
                for (int i = 0; i < isBinaryPhenotypes.length; i++) {
                    isBinaryPhenotypes[i] = phenotypeValueSet[i].size() <= 2;
                    if (isBinaryPhenotypes[i]) {
                        DList<Double> phenoList = DList.wrap(phenotypeValueSet[i].toArray(new Double[0]));
                        phenoList.sort(Double::compareTo);
                        phenotypeValueSet[i].clear();
                        for (Double val : phenoList) {
                            phenotypeValueSet[i].add(val);
                        }
                        for (int j = 0; j < effectiveNum; j++) {
                            phenotypes = individuals.get(j, "phenotypes");
                            if (phenotypeValueSet[i].contains(phenotypes[i])) {
                                phenotypes[i] = phenotypeValueSet[i].indexOf(phenotypes[i]);
                                individuals.set(j, "phenotypes", phenotypes);
                            }
                        }
                    }
                }
            }
        } catch (Exception e) {
            e.printStackTrace();
            String info = (e.getMessage() + " when parsing at line " + effectiveNum + ": " + input);
            System.err.printf("INFO    %s%n", info);
        }
        infoLogger.info("{} effective individuals are loaded and {} with missing values are also included from {}",
                effectiveNum, missingNum, pedFile.name());
        return true;
    }

    public IntDList alignIndexTo(Individuals other) {
        return other.getUIDs().findIndicesIn(individuals.getUIDs());
    }

    public <V> V get(int index, String fieldName) {
        return individuals.get(index, fieldName);
    }

    public <V> V get(String uid, String fieldName) {
        return individuals.get(uid, fieldName);
    }

    public int indexOfIndividual(String uniqueID) {
        return individuals.indexOf(uniqueID);
    }

    public int size() {
        return individuals.getUIDs().size();
    }

    public void appendUniqueIDs(IndexableSet<String> ids) {
        for (String id : ids) {
            individuals.add(id);
        }
    }

    public IndexableSet<String> uniqueIDs() {
        return individuals.getUIDs();
    }

    public Individuals getAllIndividuals() {
        return individuals;
    }

    public void noPedFileInput(boolean noPedFileInput) {
        this.noPedFileInput = noPedFileInput;
    }

    public void appendIndividuals(String uid) {
        individuals.add(uid, (Object) null);
    }

    public boolean noPedFileInput() {
        return noPedFileInput;
    }

    /**
     * @return 从 {@link #individuals} 中删除的行数
     */
    public int removeUnavailableUIDs(IndexableSet<String> unavailableUIDs) {
        if (unavailableUIDs == null || unavailableUIDs.isEmpty()) {
            return 0;
        }
        HashSet<String> removeSet = new HashSet<>(Math.max(16, (int) (unavailableUIDs.size() / 0.75f) + 1));
        for (String uid : unavailableUIDs) {
            if (uid != null) {
                removeSet.add(uid);
            }
        }
        int removed = individuals.removeAllIn(removeSet);
        for (String uid : unavailableUIDs) {
            if (uid == null) {
                continue;
            }
            subjectWithNas.remove(uid);
            otherInfos.remove(uid);
        }
        if (removed > 0) {
            recomputeBinaryPhenotypesAfterRemoval();
        }
        return removed;
    }

    /**
     * 与 {@link #append} 末尾一致：根据当前个体重算各表型是否二分类，并对二分类表型做 0/1 索引编码。
     */
    private void recomputeBinaryPhenotypesAfterRemoval() {
        int n = individuals.getUIDs().size();
        if (n == 0) {
            isBinaryPhenotypes = null;
            return;
        }
        double[] samplePheno = null;
        for (int j = 0; j < n; j++) {
            double[] p = individuals.get(j, "phenotypes");
            if (p != null) {
                samplePheno = p;
                break;
            }
        }
        if (samplePheno == null) {
            isBinaryPhenotypes = null;
            return;
        }
        int numPheno = samplePheno.length;
        @SuppressWarnings("unchecked")
        IndexableSet<Double>[] phenotypeValueSet = new IndexableSet[numPheno];
        for (int i = 0; i < numPheno; i++) {
            phenotypeValueSet[i] = new LinkedSet<>();
        }
        for (int j = 0; j < n; j++) {
            double[] phenotypes = individuals.get(j, "phenotypes");
            if (phenotypes == null) {
                continue;
            }
            for (int i = 0; i < numPheno; i++) {
                if (!Double.isNaN(phenotypes[i])) {
                    phenotypeValueSet[i].add(phenotypes[i]);
                }
            }
        }
        isBinaryPhenotypes = new boolean[numPheno];
        for (int i = 0; i < numPheno; i++) {
            isBinaryPhenotypes[i] = phenotypeValueSet[i].size() <= 2;
            if (isBinaryPhenotypes[i]) {
                DList<Double> phenoList = DList.wrap(phenotypeValueSet[i].toArray(new Double[0]));
                phenoList.sort(Double::compareTo);
                phenotypeValueSet[i].clear();
                for (Double val : phenoList) {
                    phenotypeValueSet[i].add(val);
                }
                for (int j = 0; j < n; j++) {
                    double[] phenotypes = individuals.get(j, "phenotypes");
                    if (phenotypes == null) {
                        continue;
                    }
                    if (!Double.isNaN(phenotypes[i])) {
                        phenotypes[i] = phenotypeValueSet[i].indexOf(phenotypes[i]);
                    }
                    individuals.set(j, "phenotypes", phenotypes);
                }
            }
        }
    }
}
