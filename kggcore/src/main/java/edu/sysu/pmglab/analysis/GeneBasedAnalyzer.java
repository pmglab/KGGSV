package edu.sysu.pmglab.analysis;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.stat.LogisticRegression;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

public class GeneBasedAnalyzer {
    private final Logger logger = LoggerFactory.getLogger("Gene Analyzer");

//
//    public void compareMutationFreqCaseControl(Map<String, GenomeRegion> geneRegionMap, LiveFile varAnnotFile, ECCTable gtyFileManager,
//                                               DList<Individual> individuals, OptionValues options, String[][] scoreNameGroups) throws Exception {
//        DList<Integer> caseSubjectIDSet = DList.init();
//        DList<Integer> controlSubjectIDSet = DList.init();
//
//        Individuals gtyIndividuals = gtyFileManager.getIndividuals();
//        for (int i = 0; i < individuals.size(); i++) {
//            if (individuals.get(i).getAffectedStatus() == 2) {
//                caseSubjectIDSet.add(gtyIndividuals.indexOf(individuals.get(i).getUniqueID()));
//            } else if (individuals.get(i).getAffectedStatus() == 1) {
//                controlSubjectIDSet.add(gtyIndividuals.indexOf(individuals.get(i).getUniqueID()));
//            }
//        }
//        DList<Integer> caseControlSubjectIDSet = DList.init(caseSubjectIDSet.size() + controlSubjectIDSet.size());
//        caseControlSubjectIDSet.addAll(caseSubjectIDSet);
//        caseControlSubjectIDSet.addAll(controlSubjectIDSet);
//        logger.info("Compare mutations at genes ...");
//
//        IndexableSet<String> neededFields = new LinkedSet<>();
//        ECCTable manager = new ECCTable(varAnnotFile);
//        for (String[] fields : scoreNameGroups) {
//            for (FieldMeta field : manager.subsetFields(fields)) {
//                neededFields.add(field.fullName());
//            }
//        }
//
//        neededFields.add("SOURCE@FILE_ID");
//        neededFields.add("SOURCE@FILE_POINTER");
//
//        // neededFields.addAll(PointerDatabase.DEFAULT_FIELDS.getFields());
//        VariantReader annotReader = new VariantReader(new GECCInputOption(manager, false, false)).addFields(neededFields));
//        VariantReader gtyReader = new VariantReader(gtyFileManager.getFile());
//
//        Int64RangeList pb;
//        Variant annotVariant, gtyVariant;
//
//        IGenotypes gtys, gtySub;
//        DList<GenomeRegion> geneRegions = DList.init();
//
//        for (Map.Entry<String, GenomeRegion> entry : geneRegionMap.entrySet()) {
//            geneRegions.add(entry.getValue());
//        }
//        geneRegions.sort(new Comparator<GenomeRegion>() {
//            @Override
//            public int compare(GenomeRegion genomeRegion, GenomeRegion t1) {
//                int cr = genomeRegion.getChromID().compareTo(t1.getChromID());
//                if (cr == 0) {
//                    cr = genomeRegion.getStart() - t1.getStart();
//                    if (cr == 0) {
//                        cr = genomeRegion.getEnd() - t1.getEnd();
//                    }
//                }
//                return cr;
//            }
//        });
//        // ProcessBar bar = new ProcessBar().setUnit("variants").start();
//        DList<Long> pointersAnnotFile = DList.init();
//        Map<Long, Variant> annotVarMap = new THashMap<>();
//        DList<Bytes[]> geneResults = DList.init();
//        geneResults.add(new Bytes[]{new Bytes("GeneSymbol"), new Bytes("Chrom"),
//                new Bytes("Start"), new Bytes("End"), new Bytes("VarNum"),
//                new Bytes("Beta"), new Bytes("SE"), new Bytes("P")});
//        int size;
//
//
//        //bar.setFinish();
//        annotReader.close();
//        gtyReader.close();
//        String outPathPrefix = options.value("--output");
//        ChannelWriterStream writer = new ChannelWriterStream(new File(outPathPrefix + ".gene.txt"));
//        // fs.write(new BytesArray(graphResults.toArray()).join("\t"));
//
//        for (Bytes[] graphResult : geneResults) {
//            if (graphResult == null) {
//                continue;
//            }
//            writer.putText(List.wrap(graphResult).toString("\t"));
//            writer.write('\n');
//        }
//
//        writer.close();
//        logger.info("The genes and association p values are saved in {}", writer.getFile());
//    }
//
//    public void compareMutationFreqCaseControl(Map<String, GenomeRegion> geneRegionMap, File varAnnotFile, ECCTable gtyFileManager,
//                                               DList<Individual> individuals, OptionValues options, String[] scoreNameGroups) throws Exception {
//        DList<Integer> caseSubjectIDSet = DList.init();
//        DList<Integer> controlSubjectIDSet = DList.init();
//
//
//        Individuals gtyIndividuals = gtyFileManager.getIndividuals();
//        for (int i = 0; i < individuals.size(); i++) {
//            if (individuals.get(i).getAffectedStatus() == 2) {
//                caseSubjectIDSet.add(gtyIndividuals.indexOf(individuals.get(i).getUniqueID()));
//            } else if (individuals.get(i).getAffectedStatus() == 1) {
//                controlSubjectIDSet.add(gtyIndividuals.indexOf(individuals.get(i).getUniqueID()));
//            }
//        }
//        DList<Integer> caseControlSubjectIDSet = DList.init(caseSubjectIDSet.size() + controlSubjectIDSet.size());
//        caseControlSubjectIDSet.addAll(caseSubjectIDSet);
//        caseControlSubjectIDSet.addAll(controlSubjectIDSet);
//        logger.info("Compare mutations at genes ...");
//
//        IndexableSet<String> neededFields = new LinkedSet<>();
//        ECCTable manager = new ECCTable(varAnnotFile);
//        String[][] scoreNameGroupFields = new String[scoreNameGroups.length][];
//        int groupID = 0;
//        for (String groupName : scoreNameGroups) {
//            FieldGroupMeta fields = manager.getFieldGroup(groupName);
//            scoreNameGroupFields[groupID] = new String[fields.numOfFields()];
//            int nameIndex = 0;
//            for (FieldMeta field : fields) {
//                neededFields.add(field.fullName());
//                scoreNameGroupFields[groupID][nameIndex++] = field.fullName();
//            }
//            groupID++;
//        }
//
//        neededFields.add("SOURCE@FILE_ID");
//        neededFields.add("SOURCE@FILE_POINTER");
//
//        // neededFields.addAll(PointerDatabase.DEFAULT_FIELDS.getFields());
//        VariantReader annotReader = new VariantReader((VariantReaderOption) new GECCInputOption(manager, false, false)).addFields(neededFields));
//        VariantReader gtyReader = new VariantReader(gtyFileManager);
//
//        Int64RangeList pb;
//        Variant annotVariant, gtyVariant;
//
//        IGenotypes gtys, gtySub;
//        DList<GenomeRegion> geneRegions = DList.init();
//
//        for (Map.Entry<String, GenomeRegion> entry : geneRegionMap.entrySet()) {
//            geneRegions.add(entry.getValue());
//        }
//        geneRegions.sort(new Comparator<GenomeRegion>() {
//            @Override
//            public int compare(GenomeRegion genomeRegion, GenomeRegion t1) {
//                int cr = genomeRegion.getChromID().compareTo(t1.getChromID());
//                if (cr == 0) {
//                    cr = genomeRegion.getStart() - t1.getStart();
//                    if (cr == 0) {
//                        cr = genomeRegion.getEnd() - t1.getEnd();
//                    }
//                }
//                return cr;
//            }
//        });
//        // ProcessBar bar = new ProcessBar().setUnit("variants").start();
//        DList<Long> pointersAnnotFile = DList.init();
//        Map<Long, Variant> annotVarMap = new THashMap<>();
//        DList<Bytes[]> geneResults = DList.init();
//        geneResults.add(new Bytes[]{new Bytes("GeneSymbol"), new Bytes("Chrom"),
//                new Bytes("Start"), new Bytes("End"), new Bytes("VarNum"),
//                new Bytes("Beta"), new Bytes("SE"), new Bytes("P")});
//        int size;
//
//        ThreadQueue threadPool = new ThreadQueue(options.value("--threads"));
////        for (GenomeRegion gr : geneRegions) {
////            pointersAnnotFile.clear();
////            pb = gr.outcomeVarPointers;
////            for (long pointer : pb) {
////                pointersAnnotFile.add(pointer);
////            }
////
////            pointersAnnotFile.sort();
////            size = pointersAnnotFile.size();
////            for (int i = 0; i < size; i++) {
////                annotReader.seek(pointersAnnotFile.get(i));
////                annotVariant = annotReader.read();
////
////                gtyReader.seek((long) annotVariant.getProperty("SOURCE@FILE_POINTER"));
////                gtyVariant = gtyReader.read();
////                gtys = gtyVariant.getGenotypes();
////                gtySub = gtys.subGenotypes(caseControlSubjectIDSet);
////                annotVariant.setGenotypes(gtySub);
////                annotVarMap.put(pointersAnnotFile.get(i), annotVariant);
////            }
////            if (annotVarMap.isEmpty()) {
////                continue;
////            }
////
////
////            pb = gr.outcomeVarPointers;
////            for (long pointer : pb) {
////                gr.addVariant(annotVarMap.get(pointer));
////            }
////
////
////            if (gr.variants.isEmpty()) {
////                continue;
////            }
////
////            threadPool.setParam(GeneAssocThread.class, DList.init());
////            for (int i = 0; i < scoreNameGroups.length; i++) {
////                for (int j = 0; j < scoreNameGroupFields[i].length; j++) {
////                    //Bytes[] geneP = testMutationPerturbationDiff(gr, caseSubjectIDSet.size(), caseControlSubjectIDSet.size(), new String[]{scoreNameGroupFields[i][j]});
////                    threadPool.addTask(new GeneAssocThread(gr, caseSubjectIDSet.size(), caseControlSubjectIDSet.size(), new String[]{scoreNameGroupFields[i][j]}));
////                }
////            }
////            threadPool.await();
////            DList<Bytes[]> returns = threadPool.getParam(GeneAssocThread.class);
////
////            if (returns != null) {
////                geneResults.addAll(returns);
////            }
////            // Bytes[] geneP = testMutationPerturbationDiff(gr, caseSubjectIDSet.size(), caseControlSubjectIDSet.size(), selectedScoreNames);
////            gr.variants.clear();
////            //geneResults.add(geneP);
////
////            //release RAM ...
////            for (Map.Entry<Long, Variant> entry : annotVarMap.entrySet()) {
////                entry.getValue().setGenotypes(null);
////            }
////            annotVarMap.clear();
////        }
//        threadPool.await();
//
//        //bar.setFinish();
//        annotReader.close();
//        gtyReader.close();
//        String outPathPrefix = options.value("--output");
//        ChannelWriterStream writer = new ChannelWriterStream(new File(outPathPrefix + ".gene.txt"));
//        // fs.write(new BytesArray(graphResults.toArray()).join("\t"));
//
//        for (Bytes[] graphResult : geneResults) {
//            if (graphResult == null) {
//                continue;
//            }
//            writer.putText(List.wrap(graphResult).toString("\t"));
//            writer.write('\n');
//        }
//        writer.close();
//
//        logger.info("The genes and association p values are saved in {}", writer.getFile());
//    }
//

    DList<Bytes[]> testMutationPerturbationDiff(GenomeRegion gene, int caseEnd, int subSize, String[][] scoreNameGroups) throws Exception {
        DList<Bytes[]> groupedResults = DList.init();
        for (int i = 0; i < scoreNameGroups.length; i++) {
            Bytes[] result = testMutationPerturbationDiff(gene, caseEnd, subSize, scoreNameGroups[i]);
            if (result != null) {
                groupedResults.add(result);
            }
        }
        return groupedResults;
    }

    Bytes[] testMutationPerturbationDiff(GenomeRegion gene, int caseEnd, int subSize, String[] scoreNames) throws Exception {
        int varSize, mutCountGty;

        Variant var;
        IGenotypes genotypes;
        DList<Variant> variants;
        DList<Double> muts = DList.init();

        double[][] x = new double[subSize][2];
        double[] y = new double[subSize];
        float tmpScore;
        double avgScore;
        int effectNum;


        int countCase = 0, countControl = 0;
        for (int i = 0; i < caseEnd; i++) {
            y[i] = 1;
            x[i][0] = 1;

            variants = gene.getVariants();
            varSize = variants.size();
            muts.clear();
            for (int j = 0; j < varSize; j++) {
                var = variants.get(j);
                genotypes = var.getGenotypes();
                mutCountGty = genotypes.get(i).getAC();
                if (mutCountGty > 0) {
                    avgScore = 0;
                    effectNum = 0;
                    for (String name : scoreNames) {
                        tmpScore = var.getProperty(name);

                        if (!Double.isNaN(tmpScore)) {
                            effectNum++;
                            avgScore += tmpScore;
                        }
                    }

                    if (effectNum > 0) {
                        avgScore /= effectNum;
                        muts.add(avgScore);
                    }
                }
            }
            if (muts.isEmpty()) {
                x[i][1] = 1;
                continue;
            }
            muts.sort();

            countCase++;
            x[i][1] = 1 - muts.get(muts.size() - 1);
        }
        if (countCase < 20) {
            return null;
        }

        for (int i = caseEnd; i < subSize; i++) {
            y[i] = 0;
            x[i][0] = 1;
            variants = gene.getVariants();
            varSize = variants.size();
            muts.clear();
            for (int j = 0; j < varSize; j++) {
                var = variants.get(j);
                genotypes = var.getGenotypes();
                mutCountGty = genotypes.get(i).getAC();
                if (mutCountGty > 0) {
                    avgScore = 0;
                    effectNum = 0;
                    for (String name : scoreNames) {
                        tmpScore = var.getProperty(name);

                        if (!Double.isNaN(tmpScore)) {
                            effectNum++;
                            avgScore += tmpScore;
                        }
                    }

                    if (effectNum > 0) {
                        avgScore /= effectNum;
                        muts.add(avgScore);
                    }
                }
            }
            if (muts.isEmpty()) {
                x[i][1] = 1;
                continue;
            }
            muts.sort();
            countControl++;

            x[i][1] = 1 - muts.get(muts.size() - 1);
        }
        if (countControl < 20) {
            return null;
        }
//        if (gene.label.equals(new Bytes("CSGALNACT2"))) {
//            for (int i = 0; i < subSize; i++) {
//                System.out.print(y[i]);
//                for (int j = 0; j < x[i].length; j++) {
//                    System.out.print("\t" + x[i][j]);
//                }
//                System.out.println();
//            }
//        }
        LogisticRegression lr = new LogisticRegression();
        lr.setX(x);
        lr.setY(y);
        try {
            lr.fitLM();
        } catch (IllegalArgumentException ex) {
            return null;
        }
        double p = lr.getCoefPValue(1);


        if (p < 1E-4) {
            Bytes[] results = new Bytes[8];
            results[0] = new Bytes(gene.label);
            results[1] = new Bytes(gene.getChromID().toString());
            results[2] = new Bytes(String.valueOf(gene.getStart()));
            results[3] = new Bytes(String.valueOf(gene.getEnd()));
            results[4] = new Bytes(String.valueOf(gene.getVariants().size()));
            results[5] = new Bytes(String.valueOf(lr.getCoef(1)));
            results[6] = new Bytes(String.valueOf(lr.getSE()[1]));
            results[7] = new Bytes(String.valueOf(lr.getCoefPValue(1)));

//            ByteStream io = new ByteStream();
//            io.putString(gene.label);
//            io.putString(Chromosome.get(gene.getChromID()).getName());
//            io.putVarInt32(gene.getStart());
//            io.putVarInt32(gene.getEnd());
//            Bytes encoded = io.asBytes();
//
//            ByteStream reader = encoded.toReaderByteStream();
//            reader.getString();
//            reader.getString();
//            reader.getVarInt32();
//            reader.getVarInt32();


            logger.info("Gene: {}\t{}\t{}\t{}\t{}", gene.label, p, lr.getCoef(1), lr.getSE()[1], scoreNames[0]);
            return results;
        } else {
            return null;
        }

    }

}
