package edu.sysu.pmglab.kgg;

import cern.colt.matrix.DoubleMatrix2D;
import cern.jet.stat.Probability;
import edu.sysu.pmglab.annotation.HitGenesUtils;
import edu.sysu.pmglab.container.NamedInt64RangeList;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.container.list.ShortDList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.indexer.ECCIndexer;
import edu.sysu.pmglab.ecc.indexer.bucket.RefinedBuckets;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.bridge.IBridge;
import edu.sysu.pmglab.ecc.toolkit.option.bridge.RecordBridge;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.InputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.TextRecordOutputOption;
import edu.sysu.pmglab.kgg.io.EccWideTableSupport;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.ThreadQueue;
import edu.sysu.pmglab.function.configurator.BiConfigurator;
import edu.sysu.pmglab.gecc.VariantReader;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.genotype.GenotypeModel;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.io.SourceGtyInputOption;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.io.text.TextRecord;
import edu.sysu.pmglab.plot.PValuePainter;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.stat.SpearmanRankCorrelation;
import edu.sysu.pmglab.stat.Summary;
import gnu.trove.iterator.TLongIterator;
import gnu.trove.map.hash.THashMap;
import gnu.trove.map.hash.TLongDoubleHashMap;

import java.io.File;
import java.io.IOException;
import java.util.*;
import java.util.concurrent.atomic.AtomicInteger;

import static edu.sysu.pmglab.kgg.KggAppRuntime.GlobalLogger;


public enum StatInGECC {
    INSTANCE;

    public static float[][] sampleStandardizedGenotypes(File varAnnotFile, int threadNum, int maxQTLNu, long randomSeed, IntDList selectedIndexes, IntDList retainedIndexes) throws IOException {
        ECCTable manager = new ECCTable(varAnnotFile);
        String[] necessaryFields = new String[]{"SOURCE@FILE_ID", "SOURCE@FILE_POINTER"};
        IndexableSet<String> neededFields = new LinkedSet<>(necessaryFields);

        final ThreadQueue threadqueue = new ThreadQueue(threadNum);

        VariantReader annotReader = new VariantReader(new GECCInputOption(manager, false, false)
                .addFields(neededFields));
        final Map<String, VariantReader> gtyReaders = new THashMap<>();
        final Map<String, IntDList> gtyIndividualIDs = new THashMap<>();

        String fileId;

        IntDList subjectIDs;
        int size;
        int subjectNum = GlobalPedIndividuals.size();

        long pointer;
        int numRecords = (int) manager.numOfRecords();

        Random rad = new Random();
        if (randomSeed != 0) {
            rad.setSeed(randomSeed);
            retainedIndexes.shuffle(rad);
        } else {
            rad.setSeed(System.nanoTime());
            retainedIndexes.shuffle(rad);
        }

        if (maxQTLNu >= numRecords) {
            maxQTLNu = numRecords;
        }

        IntDList addedIndex = IntDList.init();
        for (int i = selectedIndexes.size(); i < maxQTLNu; i++) {
            addedIndex.add(retainedIndexes.get(i));
        }


        selectedIndexes.addAll(addedIndex);
        selectedIndexes.sort();
        size = selectedIndexes.size();
        VariantReader gtyReader;
        float[][] genotypes = new float[maxQTLNu][subjectNum];
        int m;
        for (int j = 0; j < size; j++) {
            m = selectedIndexes.get(j);
            annotReader.seek(m);
            Variant annotVariant = annotReader.read();

            fileId = annotVariant.getProperty("SOURCE@FILE_ID");
            pointer = annotVariant.getProperty("SOURCE@FILE_POINTER");
            gtyReader = gtyReaders.get(fileId);
            if (gtyReader == null) {
                if (fileId.endsWith(".pack")) {
                    Packer packer = new Packer().unpack(LiveFile.of(fileId), LiveFile.of(fileId + ".pix"));
                    // assume the pack file has only one entry
                    gtyReader = new VariantReader(SourceGtyInputOption.gecc(new ECCTable(packer.get(0))));
                    packer.clear();
                } else {
                    gtyReader = new VariantReader(SourceGtyInputOption.gecc(new ECCTable(fileId)));
                }
                gtyReaders.put(fileId, gtyReader);
                if (GlobalPedIndividuals.size() > 0) {
                    subjectIDs = GlobalPedIndividuals.getIndividuals().getUIDs().findIndicesIn(gtyReader.getIndividuals());
                } else {
                    subjectIDs = null;
                }
                gtyIndividualIDs.put(fileId, subjectIDs);
            } else {
                subjectIDs = gtyIndividualIDs.get(fileId);
            }
            gtyReader.seek(pointer);

            // ref -> ref, alt -> alt
            Variant gtyVariant = gtyReader.read();

            IntDList finalSubjectIDs = subjectIDs;
            int finalJ = j;
            threadqueue.addTask((status, context) -> {
                annotVariant.setGenotypes(gtyVariant.getGenotypes().subGenotypes(finalSubjectIDs)
                        .toBiallelic(gtyVariant.indexOfAllele(annotVariant.alleleOfIndex(0)),
                                gtyVariant.indexOfAllele(annotVariant.alleleOfIndex(1)), -1));

                IGenotypes annotGenotypes = annotVariant.getGenotypes();
                gtyVariant.setGenotypes(null);
                annotVariant.setGenotypes(null);
                double missingRate = 0, avg = 0, var = 0;
                if (annotGenotypes.model() == GenotypeModel.DOSAGE) {
                    for (int t = 0; t < annotGenotypes.size(); t++) {
                        float dosage = annotGenotypes.getDosage(t);
                        if (Float.isNaN(dosage)) {
                            genotypes[finalJ][t] = Float.NaN;
                            missingRate++;
                        } else {
                            genotypes[finalJ][t] = dosage;
                            avg += genotypes[finalJ][t];
                            var += genotypes[finalJ][t] * genotypes[finalJ][t];
                        }
                    }
                } else {
                    for (int t = 0; t < annotGenotypes.size(); t++) {
                        Genotype genotype = annotGenotypes.get(t);
                        if (genotype.getAN() != 2) {
                            genotypes[finalJ][t] = Float.NaN;
                            missingRate++;
                        } else {
                            genotypes[finalJ][t] = genotype.getAC();
                            avg += genotypes[finalJ][t];
                            var += genotypes[finalJ][t] * genotypes[finalJ][t];
                        }
                    }
                }

                avg /= (annotGenotypes.size() - missingRate);
                var = (var / (annotGenotypes.size() - missingRate)) - (avg * avg);
                if (var < 0) var = 0;
                var = (float) Math.sqrt(var);

                missingRate /= annotGenotypes.size();

                if (missingRate > 0.5) {
                    KggAppRuntime.GlobalLogger.warn("The missing rate is {}", missingRate);
                }

                //centralization
                double imputeAvg = 0;
                int count = 0;
                for (int t = 0; t < annotGenotypes.size(); t++) {
                    if (!Float.isNaN(genotypes[finalJ][t])) {
                        genotypes[finalJ][t] = (float) ((genotypes[finalJ][t] - avg) / var);
                        imputeAvg += genotypes[finalJ][t];
                        count++;
                    }
                }
                imputeAvg /= count;
                for (int t = 0; t < annotGenotypes.size(); t++) {
                    if (Float.isNaN(genotypes[finalJ][t])) {
                        genotypes[finalJ][t] = (float) (imputeAvg);
                    }
                }
            });
        }
        threadqueue.await();
        threadqueue.close();
        annotReader.close();
        for (Map.Entry<String, VariantReader> entry : gtyReaders.entrySet()) {
            entry.getValue().close();

        }
        return genotypes;
    }

    public static DoubleDList[] collectVariantScoreList(ECCTable inputManager, String[] toBeMergedScores,
                                                        DoubleMatrix2D corMatrix, int threadNum, int maxNum, boolean toSortDataList) throws IOException {

        DList<VariantReader> partReaders = new VariantReader(new GECCInputOption(inputManager, false, true)).part(threadNum);
        threadNum = partReaders.size();
        ThreadQueue threadPool = new ThreadQueue(threadNum);
        DoubleDList[] allScores = new DoubleDList[toBeMergedScores.length];
        for (int i = 0; i < allScores.length; i++) {
            allScores[i] = DoubleDList.init();
        }
        for (int k = 0; k < threadNum; k++) {
            int finalK = k;
            threadPool.addTask((status1, context1) -> {
                VariantReader partReader = partReaders.get(finalK);
                Variant var;
                float[] tmpValues = new float[toBeMergedScores.length];
                boolean hasNA = false;
                while ((var = partReader.read()) != null) {
                    hasNA = false;
                    for (int i = 0; i < tmpValues.length; i++) {
                        tmpValues[i] = var.getProperty(toBeMergedScores[i]);
                        if (Float.isNaN(tmpValues[i])) {
                            hasNA = true;
                            break;
                        }
                    }
                    if (hasNA) {
                        continue;
                    }
                    synchronized (allScores) {
                        for (int i = 0; i < tmpValues.length; i++) {
                            allScores[i].add(tmpValues[i]);
                        }
                    }
                    // this is only used for ranking
                    //when allScores[0].size() is too large, it will be very slow
                    if (allScores[0].size() >= maxNum) {
                        break;
                    }
                }
                partReader.close();
            });
        }
        threadPool.await();
        partReaders.close();

//        double cor;
//        for (int i = 0; i < allScores.length; i++) {
//            corMatrix.setQuick(i, i, 1);
//            for (int j = i + 1; j < allScores.length; j++) {
//                cor = SpearmanRankCorrelation.spearman(allScores[i].toBaseArray(), allScores[j].toBaseArray());
//                corMatrix.setQuick(i, j, cor);
//                corMatrix.setQuick(j, i, cor);
//            }
//        }


        int scoreNum = allScores[0].size();
        for (int i = 0; i < allScores.length; i++) {
            corMatrix.setQuick(i, i, 1);
            final int i1 = i;
            for (int j = i + 1; j < allScores.length; j++) {
                final int j1 = j;
                threadPool.addTask((status, context1) -> {
                    DoubleDList scores1 = DoubleDList.init();
                    DoubleDList scores2 = DoubleDList.init();
                    double score1, score2;
                    scores1.clear();
                    scores2.clear();
                    for (int k = 0; k < scoreNum; k++) {
                        score1 = allScores[i1].get(k);
                        score2 = allScores[j1].get(k);
                        if (!Double.isNaN(score1) && !Double.isNaN(score2)) {
                            scores1.add(score1);
                            scores2.add(score2);
                        }
                    }
                    double cor = SpearmanRankCorrelation.spearman(scores1.toArray(), scores2.toArray());
                    //fill the upper triangle
                    corMatrix.setQuick(i1, j1, cor);
                    corMatrix.setQuick(j1, i1, cor);
                    scores1.clear();
                    scores2.clear();
                });
            }
        }
        threadPool.close();

        if (toSortDataList) {
            for (DoubleDList allScore : allScores) {
                allScore.sort();
            }
        } else {
            for (DoubleDList allScore : allScores) {
                allScore.close();
            }
        }

        return allScores;
    }

    public static float[][] sampleStandardizedGenotypes(File varAnnotFile, int threadNum, int maxQTLNu, long randomSeed, IntDList selectedIndexes) throws IOException {
        ECCTable manager = new ECCTable(varAnnotFile);
        String[] necessaryFields = new String[]{"SOURCE@FILE_ID", "SOURCE@FILE_POINTER"};
        IndexableSet<String> neededFields = new LinkedSet<>(necessaryFields);

        final ThreadQueue threadqueue = new ThreadQueue(threadNum);

        VariantReader annotReader = new VariantReader(new GECCInputOption(manager, false, false).addFields(neededFields));
        ;
        final Map<String, VariantReader> gtyReaders = new THashMap<>();
        final Map<String, IntDList> gtyIndividualIDs = new THashMap<>();

        String fileId;

        IntDList subjectIDs;
        int size;
        int subjectNum = GlobalPedIndividuals.size();

        long pointer;
        int numRecords = Math.toIntExact(manager.numOfRecords());
        IntDList allIndexes = IntDList.init(numRecords);
        for (int i = 0; i < numRecords; i++) {
            allIndexes.add(i);
        }

        Random rad = new Random();
        if (randomSeed != 0) {
            rad.setSeed(randomSeed);
            allIndexes.shuffle(rad);
        } else {
            rad.setSeed(System.nanoTime());
            allIndexes.shuffle(rad);
        }

        if (maxQTLNu >= numRecords) {
            maxQTLNu = numRecords;
        }

        IntDList addedIndex = IntDList.init();
        for (int i = selectedIndexes.size(); i < maxQTLNu; i++) {
            addedIndex.add(allIndexes.get(i));
        }
        allIndexes.clear();
        addedIndex.sort();
        selectedIndexes.addAll(addedIndex);
        size = selectedIndexes.size();
        VariantReader gtyReader;
        float[][] genotypes = new float[maxQTLNu][subjectNum];
        int m;
        for (int j = 0; j < size; j++) {
            m = selectedIndexes.get(j);
            annotReader.seek(m);
            Variant annotVariant = annotReader.read();

            fileId = annotVariant.getProperty("SOURCE@FILE_ID");
            pointer = annotVariant.getProperty("SOURCE@FILE_POINTER");
            gtyReader = gtyReaders.get(fileId);
            if (gtyReader == null) {
                if (fileId.endsWith(".pack")) {
                    Packer packer = new Packer().unpack(LiveFile.of(fileId), LiveFile.of(fileId + ".pix"));
                    // assume the pack file has only one entry
                    gtyReader = new VariantReader(SourceGtyInputOption.gecc(new ECCTable(packer.get(0))));
                    packer.clear();
                } else {
                    gtyReader = new VariantReader(SourceGtyInputOption.gecc(new ECCTable(fileId)));
                }
                gtyReaders.put(fileId, gtyReader);
                if (GlobalPedIndividuals.size() > 0) {
                    subjectIDs = GlobalPedIndividuals.getIndividuals().getUIDs().findIndicesIn(gtyReader.getIndividuals());
                } else {
                    subjectIDs = null;
                }
                gtyIndividualIDs.put(fileId, subjectIDs);
            } else {
                subjectIDs = gtyIndividualIDs.get(fileId);
            }
            gtyReader.seek(pointer);

            // ref -> ref, alt -> alt
            Variant gtyVariant = gtyReader.read();

            IntDList finalSubjectIDs = subjectIDs;
            int finalJ = j;
            threadqueue.addTask((status, context) -> {
                annotVariant.setGenotypes(gtyVariant.getGenotypes().subGenotypes(finalSubjectIDs)
                        .toBiallelic(gtyVariant.indexOfAllele(annotVariant.alleleOfIndex(0)),
                                gtyVariant.indexOfAllele(annotVariant.alleleOfIndex(1)), -1));
                gtyVariant.setGenotypes(null);
                annotVariant.setGenotypes(null);
                double missingRate = 0, avg = 0, var = 0;
                IGenotypes annotGenotypes = annotVariant.getGenotypes();
                if (annotGenotypes.model() == GenotypeModel.DOSAGE) {
                    for (int t = 0; t < annotGenotypes.size(); t++) {
                        float dosage = annotGenotypes.getDosage(t);
                        if (Float.isNaN(dosage)) {
                            genotypes[finalJ][t] = Float.NaN;
                            missingRate++;
                        } else {
                            genotypes[finalJ][t] = dosage;
                            avg += genotypes[finalJ][t];
                            var += genotypes[finalJ][t] * genotypes[finalJ][t];
                        }
                    }
                } else {
                    for (int t = 0; t < annotGenotypes.size(); t++) {
                        Genotype genotype = annotGenotypes.get(t);
                        if (genotype.getAN() != 2) {
                            genotypes[finalJ][t] = Float.NaN;
                            missingRate++;
                        } else {
                            genotypes[finalJ][t] = genotype.getAC();
                            avg += genotypes[finalJ][t];
                            var += genotypes[finalJ][t] * genotypes[finalJ][t];
                        }
                    }
                }

                avg /= (annotGenotypes.size() - missingRate);
                var = (var / (annotGenotypes.size() - missingRate)) - (avg * avg);
                if (var < 0) var = 0;
                var = (float) Math.sqrt(var);

                missingRate /= annotGenotypes.size();
                if (missingRate > 0.5) {
                    KggAppRuntime.GlobalLogger.warn("The missing rate is {}", missingRate);
                }


                //centralization
                double imputeAvg = 0;
                int count = 0;
                for (int t = 0; t < annotGenotypes.size(); t++) {
                    if (!Float.isNaN(genotypes[finalJ][t])) {
                        genotypes[finalJ][t] = (float) ((genotypes[finalJ][t] - avg) / var);
                        imputeAvg += genotypes[finalJ][t];
                        count++;
                    }
                }
                imputeAvg /= count;
                for (int t = 0; t < annotGenotypes.size(); t++) {
                    if (Float.isNaN(genotypes[finalJ][t])) {
                        genotypes[finalJ][t] = (float) (imputeAvg);
                    }
                }

            });
        }
        threadqueue.await();
        threadqueue.close();
        annotReader.close();
        for (Map.Entry<String, VariantReader> entry : gtyReaders.entrySet()) {
            entry.getValue().close();

        }
        return genotypes;
    }

    public static Map<String, Map<String, NamedInt64RangeList>> assignVariant2GeneRegions(int threadNum, ECCTable manager,
                                                                                          ECCIndexer<Chromosome, Integer> chromosomeTree, String[] fields, boolean considerRegionType) throws IOException {
        AtomicInteger assignedVarNum = new AtomicInteger(0);
        // 设置染色体任务
        Map<String, Map<String, NamedInt64RangeList>> chromRegions = new THashMap<>();
        ThreadQueue threadPool = new ThreadQueue(threadNum);
        ProgressBar progressBar = new ProgressBar.Builder().setTextRenderer("Processed", "variants").setInitialMax(manager.numOfRecords()).start();


        for (Chromosome curChromosome : chromosomeTree.getTags()) {
            RefinedBuckets<Integer> buckets = chromosomeTree.getTag(curChromosome);
            if (buckets == null) {
                continue;
            }
            VariantReader readerRoot = new VariantReader(new GECCInputOption(manager, false, false).addFields(fields));
            //note: the seek must be after the limit. Otherwise, it will lead to miss some variants
            readerRoot.limit(buckets.getRecordIndexRange());

            readerRoot.seek(0);
            DList<VariantReader> partReaders = readerRoot.part(threadNum);
            int partNum = partReaders.size();
            Map<String, NamedInt64RangeList>[] chromRegionIDThreads = new THashMap[partNum];
            for (int k = 0; k < partNum; k++) {
                chromRegionIDThreads[k] = new THashMap<>();
                int finalK = k;
                threadPool.addTask((status1, context1) -> {
                    VariantReader partReader = partReaders.get(finalK);
                    IntDList geneIDs;
                    ShortDList regionTypeIDs = null;

                    Variant var;
                    long varPointer;

                    //同上一方法，在需要选择类型处有不同
                    while ((var = partReader.read()) != null) {
                        progressBar.step(1);
                        geneIDs = var.getProperty(fields[0]);
                        if (geneIDs == null) {
                            continue;
                        }
                        if (considerRegionType) {
                            regionTypeIDs = var.getProperty(fields[1]);
                            if (geneIDs.isEmpty()) {
                                continue;
                            }
                        }


                        varPointer = partReader.tell() - 1;
                        final long pointer = varPointer;
                        final boolean byRegionType = considerRegionType;
                        HitGenesUtils.forEachUniqueLabel(geneIDs, regionTypeIDs, byRegionType, label -> {
                            NamedInt64RangeList regionList = chromRegionIDThreads[finalK].get(label);
                            if (regionList == null) {
                                regionList = new NamedInt64RangeList(label);
                                chromRegionIDThreads[finalK].put(label, regionList);
                            }
                            regionList.add(pointer);
                            assignedVarNum.getAndIncrement();
                        });
                    }
                });
            }
            threadPool.await();

            for (VariantReader gtbReader : partReaders) {
                gtbReader.close();
            }
            //readerRoot.close();

            Map<String, NamedInt64RangeList> currentChromRegionMap = new THashMap<>(chromRegionIDThreads[0]);
            NamedInt64RangeList gr, gr1;
            TLongIterator pbIters;

            for (int t = 1; t < partNum; t++) {
                for (Map.Entry<String, NamedInt64RangeList> entry : chromRegionIDThreads[t].entrySet()) {
                    gr = currentChromRegionMap.get(entry.getKey());
                    if (gr != null) {
                        gr1 = entry.getValue();
                        pbIters = gr1.iterator();
                        while (pbIters.hasNext()) {
                            long pointer = pbIters.next();
                            gr.add(pointer);
                        }
                        gr.sort();
                    } else {
                        currentChromRegionMap.put(entry.getKey(), entry.getValue());
                    }
                }
            }
            chromRegions.put(curChromosome.getName(), currentChromRegionMap);
        }
        threadPool.close();
        progressBar.close();
        return chromRegions;
    }

    /**
     * 对 ECC 文件中的 CCT_P 列进行 Genomic Control (GC) 修正
     *
     * @param inputFile 输入 ECC 文件
     */
    public void drawPValuePPPlotFromECC(File inputFile, int threadNum, String[] suffixLabels) throws Exception {
        ECCTable inputTable = new ECCTable(inputFile);
        FieldSchema targetColumns = new FieldSchema();
        int count = 0;
        for (FieldMeta field : inputTable.getFields()) {
            for (String suffix : suffixLabels) {
                if (field.fullName().endsWith(suffix)) {
                    targetColumns.addField(field);
                    count++;
                    break; // 如果匹配了一个后缀，就不需要检查其他后缀了，避免重复添加
                }
            }
        }
        if (count == 0) {
            GlobalLogger.warn("No " + Arrays.toString(suffixLabels) + " columns found for GC correction.");
            return;
        }

        Map<String, DoubleDList> pValuesMap = new HashMap<>();
        for (FieldMeta col : targetColumns) pValuesMap.put(col.fullName(), DoubleDList.init());
        DList<ECCReader> readers = new ECCInputOption(new ECCTable(inputFile)).addFields(targetColumns).instance().part(threadNum);
        threadNum = readers.size();
        try (ThreadQueue threadPool = new ThreadQueue(threadNum)) {
            for (int i = 0; i < threadNum; i++) {
                int finalI = i;
                threadPool.addTask((status, context) -> {
                    ECCReader reader = readers.get(finalI);
                    IRecord record = reader.getRecord();
                    while (reader.read(record)) {
                        for (FieldMeta col : targetColumns) {
                            double p = record.get(col);
                            if (!Double.isNaN(p)) {
                                DoubleDList list = pValuesMap.get(col.fullName());
                                synchronized (list) {
                                    list.add(p);
                                }
                            }
                        }
                    }
                });
            }
            threadPool.await();
        } finally {
            for (int i = 0; i < threadNum; i++) {
                readers.get(i).close();
            }
            readers.close();
        }

        PValuePainter painter = new PValuePainter(350, 300);
        double pValueTolerationLevel = 1E-10;
        DList<String> legs = DList.init();
        Set<String> strings = pValuesMap.keySet();
        legs.addAll(strings);
        DList<DoubleDList> pList = DList.init();
        for (String leg : legs) {
            pList.add(pValuesMap.get(leg));
        }

        String plotFilePath;
        if (pList.get(0).size() < 1000000) {
            plotFilePath = FileUtils.changeExtension(inputFile, "pdf", "ecc").getCanonicalPath();
            painter.drawMultipleQQPlotPDF1(pList, legs, null, plotFilePath, pValueTolerationLevel);
        } else {
            plotFilePath = FileUtils.changeExtension(inputFile, "png", "ecc").getCanonicalPath();
            painter.drawMultipleQQPlot(pList, legs, null, plotFilePath, pValueTolerationLevel);
        }
        GlobalLogger.info("QQ plot saved in {}.", plotFilePath);
    }

    public void appendMultipleTestingField2ECC(File inputFile, File outputFile, int threadNum, String suffixLabel) throws IOException {
        ECCTable inputTable = new ECCTable(inputFile);
        FieldSchema targetColumns = collectSuffixColumns(inputTable, suffixLabel);
        if (targetColumns.numOfFields() == 0) {
            GlobalLogger.warn("No " + suffixLabel + " columns found for correction.");
            return;
        }
        Map<String, DList<NameValueEntity>> rawDataMap = collectPValuesFromEccColumns(inputTable, targetColumns, threadNum);
        Map<String, TLongDoubleHashMap> fdrLookupMap = buildFdrLookupMap(rawDataMap);
        writeFdrFields2ECC(inputFile, outputFile, targetColumns, fdrLookupMap, threadNum);
    }

    /**
     * 由内存中已收集的行号→P 值映射计算 FDR 查找表，避免高维表型场景下回读 ECC 打开过多文件句柄。
     */
    public Map<String, TLongDoubleHashMap> buildFdrLookupMapFromRowMaps(TLongDoubleHashMap[] pByRow, String[] columnNames) {
        Map<String, TLongDoubleHashMap> fdrLookupMap = new HashMap<>();
        for (int i = 0; i < columnNames.length; i++) {
            if (pByRow[i] == null || pByRow[i].isEmpty()) {
                continue;
            }
            DList<NameValueEntity> entities = DList.init(pByRow[i].size());
            TLongIterator iter = pByRow[i].keySet().iterator();
            while (iter.hasNext()) {
                long idx = iter.next();
                entities.add(new NameValueEntity(idx, pByRow[i].get(idx)));
            }
            fdrLookupMap.put(columnNames[i], computeFdrRowLookup(entities));
        }
        return fdrLookupMap;
    }

    public void writeFdrFields2ECC(File inputFile, File outputFile, FieldSchema targetColumns,
                                   Map<String, TLongDoubleHashMap> fdrLookupMap, int threadNum) throws IOException {
        if (targetColumns == null || targetColumns.numOfFields() == 0 || fdrLookupMap == null || fdrLookupMap.isEmpty()) {
            GlobalLogger.warn("Skipping FDR write: no target columns or lookup values.");
            return;
        }
        ECCTable inputTable = new ECCTable(inputFile);
        writeFdrFields2ECCFullRewrite(inputTable, outputFile, targetColumns, fdrLookupMap, threadNum);
        GlobalLogger.info("The statistical association of {} records are saved in {}.", inputTable.numOfRecords(), outputFile.getCanonicalPath());
    }

    /**
     * 窄表：全量读入原有列并写回全部列 + FDR，保证 in-place 更新不会丢失 association 结果。
     */
    private void writeFdrFields2ECCFullRewrite(ECCTable inputTable, File outputFile, FieldSchema targetColumns,
                                               Map<String, TLongDoubleHashMap> fdrLookupMap, int threadNum) throws IOException {
        int activeFields = (inputTable.getFields().numOfFields() + targetColumns.numOfFields()) * 2;
        int effectiveThreads = EccWideTableSupport.capProcessorThreads(threadNum, activeFields);
        GlobalLogger.info("Writing {} FDR column(s) to {} with full rewrite using {} thread(s).",
                targetColumns.numOfFields(), outputFile.getName(), effectiveThreads);

        Processor.addInput(new ECCInputOption(inputTable))
                .setOutput(new ECCOutputOption(outputFile).addFields(inputTable.getFields())
                        .addMetas(inputTable.getMetas())
                        .addOptions(inputTable.getOptions()))
                .configureWithFirstInput((BiConfigurator<ECCInputOption, ECCOutputOption>) (input, output) -> {
                    for (FieldMeta field : input.getFields()) {
                        output.addField(field);
                    }
                    for (FieldMeta col : targetColumns) {
                        output.addField(FieldMeta.of(col.fullName() + "_FDR", FieldType.float64));
                    }
                }).bridge(() -> new RecordBridge<BoxRecord>() {
                    @Override
                    public IRecord bridge(long pointer, BoxRecord input) throws IOException {
                        this.output.setFrom(input, true);
                        for (FieldMeta col : targetColumns) {
                            String colName = col.fullName();
                            TLongDoubleHashMap lookup = fdrLookupMap.get(colName);
                            String fdrField = colName + "_FDR";
                            if (lookup != null && lookup.containsKey(pointer)) {
                                this.output.set(fdrField, lookup.get(pointer));
                            } else {
                                this.output.set(fdrField, Double.NaN);
                            }
                        }
                        return this.output;
                    }
                })
                .submit(effectiveThreads);
    }



    public void appendMultipleTestingField2TSV(File inputFile, int threadNum, String suffixLabel) throws Exception {
        ECCTable inputTable = new ECCTable(inputFile);
        FieldSchema targetColumns = collectSuffixColumns(inputTable, suffixLabel);
        if (targetColumns.numOfFields() == 0) {
            GlobalLogger.warn("No " + suffixLabel + " columns found for correction.");
            return;
        }

        Map<String, DList<NameValueEntity>> rawDataMap = collectPValuesFromEccColumns(inputTable, targetColumns, threadNum);
        Map<String, TLongDoubleHashMap> fdrLookupMap = buildFdrLookupMap(rawDataMap);
        // 输出文件设置

        File outputTextFile = FileUtils.changeExtension(inputFile, "tsv", "ecc");
        outputTextFile = FileUtils.getSubFile(outputTextFile.getParentFile().getParentFile(), outputTextFile.getName());
        // 使用 Processor 进行写入 (这部分保持原 appendMultipleTestingField2TSV 的高效写入逻辑)
        // 重新打开一个 Table 用于全量读取和写入
        ECCTable readTableForWrite = new ECCTable(inputFile);

        Processor.addInput(new ECCInputOption(readTableForWrite))
                .setOutput(new TextRecordOutputOption(outputTextFile))
                .configureWithFirstInput((BiConfigurator<ECCInputOption, TextRecordOutputOption>) (input, output) -> {
                    // 添加所有原始字段
                    for (FieldMeta field : input.getFields()) {
                        output.addField(field.fullName());
                    }
                    // 为每个目标列添加对应的 FDR 列
                    for (FieldMeta col : targetColumns) {
                        output.addField(col.fullName() + "_FDR");
                    }
                }).bridge(() -> new IBridge<BoxRecord, TextRecord, TextRecordOutputOption>() {
                    TextRecord buffer;

                    @Override
                    public void initialize(InputOption<BoxRecord> input, TextRecordOutputOption output) throws IOException {
                        buffer = new TextRecord(output.getFields());
                    }

                    @Override
                    public TextRecord bridge(long pointer, BoxRecord record) throws IOException {
                        // 1. 填充原始数据
                        for (FieldMeta field : record.getFields()) {
                            Object obj = record.get(field.fullName());
                            String valS = (obj == null) ? "." : obj.toString();
                            if (valS.equals("NaN")) valS = ".";
                            buffer.set(field.fullName(), valS);
                        }

                        // 2. 填充 FDR 数据 (通过 pointer 查找)
                        for (FieldMeta col : targetColumns) {
                            String colName = col.fullName();
                            TLongDoubleHashMap lookup = fdrLookupMap.get(colName);
                            String fdrField = colName + "_FDR";

                            if (lookup != null && lookup.containsKey(pointer)) {
                                buffer.set(fdrField, lookup.get(pointer));
                            } else {
                                buffer.set(fdrField, ".");
                            }
                        }
                        return buffer;
                    }

                    @Override
                    public void release() throws IOException {
                        buffer = null;
                    }
                }).submit(threadNum); // 写入也可以多线程

        GlobalLogger.info("Multiple testing correction completed. Saved in {}.", outputTextFile.getCanonicalPath());
    }

    public void genomicControlInECC(File inputFile, File outputFile, int threadNum, String suffixLabel, double quantile) throws IOException {
        GlobalLogger.info("Starting Genomic Control (GC) correction for {} with quantile={}", inputFile.getName(), quantile);

        // 参数校验
        if (quantile <= 0 || quantile >= 1) {
            throw new IllegalArgumentException("Quantile must be strictly between 0 and 1 (e.g., 0.5 for median).");
        }

        ECCTable inputTable = new ECCTable(inputFile);

        // 1. 识别需要修正的列
        FieldSchema targetColumns = new FieldSchema();
        int count = 0;
        for (FieldMeta field : inputTable.getFields()) {
            if (field.fullName().endsWith(suffixLabel)) {
                targetColumns.addField(field);
                count++;
            }
        }

        if (count == 0) {
            GlobalLogger.warn("No " + suffixLabel + " columns found for GC correction.");
            return;
        }

        // 2. 读取所有 P 值 (分批读取，避免高维表型打开过多文件句柄)
        Map<String, Double> lambdaMap = new HashMap<>();
        Map<String, DoubleDList> pValuesMap = collectDoubleListsFromEccColumns(inputTable, targetColumns, threadNum);
        // 3. 计算膨胀因子 Lambda (核心修改部分)

        // 3.1 预先计算理论分位数的卡方值 (Expected Chi-Square at Quantile)
        // 对应 quantile 的 P 值 (右尾概率) 为 1 - quantile
        // zScore 输入通常是单尾概率，根据原代码 p/2 的逻辑，这里应该是 (1-quantile)/2
        double expectedChiSq;
        if (Math.abs(quantile - 0.5) < 1e-9) {
            expectedChiSq = 0.4549364; // 经典中位数硬编码，保持精度
        } else {
            // 利用正态分布反函数计算卡方分布分位数 (df=1)
            double z = Summary.zScore((1.0 - quantile) / 2.0);
            expectedChiSq = z * z;
        }
        GlobalLogger.info("Theoretical Chi-Square value at quantile {}: {}", quantile, expectedChiSq);

        for (FieldMeta col : targetColumns) {
            DoubleDList pList = pValuesMap.get(col.fullName());
            if (pList.size() < 10) {
                lambdaMap.put(col.fullName(), 1.0);
                continue;
            }

            double[] chiSq = new double[pList.size()];
            for (int i = 0; i < pList.size(); i++) {
                double p = pList.get(i);
                if (p <= 0) p = 1e-300;
                if (p >= 1) p = 1.0 - 1e-16;

                double z = Summary.zScore(p / 2);
                chiSq[i] = z * z;
            }

            // 3.2 计算观测分位数的卡方值 (Observed Chi-Square at Quantile)
            Arrays.sort(chiSq); // 必须排序才能找到分位数

            // 计算索引位置
            int index = (int) (chiSq.length * quantile);
            // 边界处理
            if (index >= chiSq.length) index = chiSq.length - 1;
            if (index < 0) index = 0;

            double obsChiSqAtQuantile = chiSq[index];

            // 3.3 计算 Lambda
            double lambda = obsChiSqAtQuantile / expectedChiSq;

            if (lambda < 1.0) lambda = 1.0; // 防止向下修正

            lambdaMap.put(col.fullName(), lambda);
            GlobalLogger.info("Column {}: Obs_ChiSq_{} = {}, Exp_ChiSq = {}, Lambda_GC = {}",
                    col.fullName(), quantile, String.format("%.4f", obsChiSqAtQuantile), String.format("%.4f", expectedChiSq), lambda);
        }

        // 4. 写回文件 (保持原逻辑)
        ECCOutputOption outputOption = new ECCOutputOption(outputFile).addFields(inputTable.getFields());
        for (FieldMeta col : targetColumns) {
            outputOption.addField(col.fullName() + "_GC", FieldType.float64);
        }
        outputOption.addMetas(inputTable.getMetas()).addOptions(inputTable.getOptions());

        Processor.addInput(new ECCInputOption(inputTable))
                .setOutput(outputOption)
                .bridge(() -> new IBridge<BoxRecord, IRecord, ECCOutputOption>() {
                    IRecord output;

                    @Override
                    public void initialize(InputOption<BoxRecord> input, ECCOutputOption output) throws IOException {
                        this.output = output.getRecord();
                    }

                    @Override
                    public IRecord bridge(long pointer, BoxRecord input) throws IOException {
                        this.output.setFrom(input, true);

                        for (FieldMeta col : targetColumns) {
                            double p = input.get(col);
                            if (Double.isNaN(p)) {
                                this.output.set(col.fullName() + "_GC", Double.NaN);
                            } else {
                                double lambda = lambdaMap.get(col.fullName());
                                if (lambda == 1.0) {
                                    this.output.set(col.fullName() + "_GC", p);
                                } else {
                                    // 修正逻辑：Chi_new = Chi_old / lambda
                                    double chiObs = Summary.zScore(Math.max(p, 1e-300) / 2);
                                    chiObs *= chiObs;
                                    double chiGC = chiObs / lambda;
                                    double pGC = Probability.chiSquareComplemented(1, chiGC);
                                    this.output.set(col.fullName() + "_GC", pGC);
                                }
                            }
                        }
                        return this.output;
                    }

                    @Override
                    public void release() throws IOException {
                        this.output = null;
                    }
                })
                .submit(threadNum);

        GlobalLogger.info("Genomic Control correction completed. Results saved to {}.", outputFile.getCanonicalPath());
    }

    /** 限制列式读取时同时打开的文件句柄数量（列数 × 分片读者数）。 */
    private static final int MAX_COLUMN_READ_OPEN_FILES = 128;

    private static int pValueColumnBatchSize(int threadNum) {
        return Math.max(1, MAX_COLUMN_READ_OPEN_FILES / Math.max(1, threadNum));
    }

    private static FieldSchema collectSuffixColumns(ECCTable inputTable, String suffixLabel) {
        FieldSchema targetColumns = new FieldSchema();
        for (FieldMeta field : inputTable.getFields()) {
            if (field.fullName().endsWith(suffixLabel)) {
                targetColumns.addField(field);
            }
        }
        return targetColumns;
    }

    private static double parsePValue(Object obj) {
        if (obj instanceof Number) {
            return ((Number) obj).doubleValue();
        }
        if (obj != null) {
            try {
                String s = obj.toString();
                if (!s.equals(".") && !s.equals("NaN")) {
                    return Double.parseDouble(s);
                }
            } catch (Exception ignore) {
            }
        }
        return Double.NaN;
    }

    private Map<String, DList<NameValueEntity>> collectPValuesFromEccColumns(
            ECCTable inputTable, FieldSchema targetColumns, int threadNum) throws IOException {
        DList<FieldMeta> columns = DList.init();
        for (FieldMeta field : targetColumns) {
            columns.add(field);
        }
        Map<String, DList<NameValueEntity>> rawDataMap = new HashMap<>();
        for (FieldMeta col : targetColumns) {
            rawDataMap.put(col.fullName(), DList.init());
        }
        int batchSize = pValueColumnBatchSize(threadNum);
        for (int batchStart = 0; batchStart < columns.size(); batchStart += batchSize) {
            int batchEnd = Math.min(batchStart + batchSize, columns.size());
            FieldSchema batchColumns = new FieldSchema();
            for (int i = batchStart; i < batchEnd; i++) {
                batchColumns.addField(columns.get(i));
            }
            readPValueBatchFromEcc(inputTable, batchColumns, rawDataMap, threadNum);
        }
        return rawDataMap;
    }

    private void readPValueBatchFromEcc(ECCTable inputTable, FieldSchema batchColumns,
                                        Map<String, DList<NameValueEntity>> rawDataMap, int threadNum) throws IOException {
        DList<ECCReader> readers = new ECCInputOption(inputTable)
                .addFields(batchColumns)
                .instance()
                .part(threadNum);
        int actualThreadNum = readers.size();
        try (ThreadQueue threadPool = new ThreadQueue(actualThreadNum)) {
            for (int i = 0; i < actualThreadNum; i++) {
                int finalI = i;
                threadPool.addTask((status, context) -> {
                    ECCReader reader = readers.get(finalI);
                    IRecord record = reader.getRecord();
                    while (reader.read(record)) {
                        long currentRowIndex = reader.tell() - 1;
                        for (FieldMeta col : batchColumns) {
                            double p = parsePValue(record.get(col));
                            if (!Double.isNaN(p)) {
                                DList<NameValueEntity> list = rawDataMap.get(col.fullName());
                                synchronized (list) {
                                    list.add(new NameValueEntity(currentRowIndex, p));
                                }
                            }
                        }
                    }
                });
            }
            threadPool.await();
        } finally {
            for (ECCReader r : readers) {
                r.close();
            }
        }
    }

    private Map<String, DoubleDList> collectDoubleListsFromEccColumns(
            ECCTable inputTable, FieldSchema targetColumns, int threadNum) throws IOException {
        DList<FieldMeta> columns = DList.init();
        for (FieldMeta field : targetColumns) {
            columns.add(field);
        }
        Map<String, DoubleDList> pValuesMap = new HashMap<>();
        for (FieldMeta col : targetColumns) {
            pValuesMap.put(col.fullName(), DoubleDList.init());
        }
        int batchSize = pValueColumnBatchSize(threadNum);
        for (int batchStart = 0; batchStart < columns.size(); batchStart += batchSize) {
            int batchEnd = Math.min(batchStart + batchSize, columns.size());
            FieldSchema batchColumns = new FieldSchema();
            for (int i = batchStart; i < batchEnd; i++) {
                batchColumns.addField(columns.get(i));
            }
            readDoubleListBatchFromEcc(inputTable, batchColumns, pValuesMap, threadNum);
        }
        return pValuesMap;
    }

    private void readDoubleListBatchFromEcc(ECCTable inputTable, FieldSchema batchColumns,
                                            Map<String, DoubleDList> pValuesMap, int threadNum) throws IOException {
        DList<ECCReader> readers = new ECCInputOption(inputTable)
                .addFields(batchColumns)
                .instance()
                .part(threadNum);
        int actualThreadNum = readers.size();
        try (ThreadQueue threadPool = new ThreadQueue(actualThreadNum)) {
            for (int i = 0; i < actualThreadNum; i++) {
                int finalI = i;
                threadPool.addTask((status, context) -> {
                    ECCReader reader = readers.get(finalI);
                    IRecord record = reader.getRecord();
                    while (reader.read(record)) {
                        for (FieldMeta col : batchColumns) {
                            double p = record.get(col);
                            if (!Double.isNaN(p)) {
                                DoubleDList list = pValuesMap.get(col.fullName());
                                synchronized (list) {
                                    list.add(p);
                                }
                            }
                        }
                    }
                });
            }
            threadPool.await();
        } finally {
            for (ECCReader r : readers) {
                r.close();
            }
        }
    }

    private Map<String, TLongDoubleHashMap> buildFdrLookupMap(Map<String, DList<NameValueEntity>> rawDataMap) {
        Map<String, TLongDoubleHashMap> fdrLookupMap = new HashMap<>();
        for (String colName : rawDataMap.keySet()) {
            DList<NameValueEntity> entities = rawDataMap.get(colName);
            if (entities == null || entities.isEmpty()) {
                continue;
            }
            fdrLookupMap.put(colName, computeFdrRowLookup(entities));
            rawDataMap.put(colName, null);
        }
        rawDataMap.clear();
        return fdrLookupMap;
    }

    private static TLongDoubleHashMap computeFdrRowLookup(DList<NameValueEntity> entities) {
        entities.sort(Comparator.comparingDouble(e -> e.val));
        double[] pValues = new double[entities.size()];
        for (int i = 0; i < entities.size(); i++) {
            pValues[i] = entities.get(i).val;
        }
        double[] qValues = Summary.benjaminiHochbergFDRqValues(pValues);
        TLongDoubleHashMap rowToQValue = new TLongDoubleHashMap(entities.size(), 0.8f);
        for (int i = 0; i < entities.size(); i++) {
            rowToQValue.put(entities.get(i).index, qValues[i]);
        }
        return rowToQValue;
    }

    static class NameValueEntity {
        String name;
        long index;
        double val;

        public NameValueEntity(String name, double val) {
            this.name = name;
            this.val = val;
        }

        public NameValueEntity(long index, double val) {
            this.index = index;
            this.val = val;
        }
    }


}
