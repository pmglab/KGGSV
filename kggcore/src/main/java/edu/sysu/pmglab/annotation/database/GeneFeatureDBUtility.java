package edu.sysu.pmglab.annotation.database;


import edu.sysu.pmglab.annotation.SeqSegment;
import edu.sysu.pmglab.annotation.Transcript;
import edu.sysu.pmglab.annotation.VarGeneFeatureType;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.rangelist.Int32RangeList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.meta.ECCOptionUtils;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.GECCOutputOption;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.coordinate.PositionType;
import edu.sysu.pmglab.gecc.genome.coordinate.Strand;
import edu.sysu.pmglab.gecc.toolkit.annotator.Annotator;
import edu.sysu.pmglab.gecc.toolkit.annotator.Database;
import edu.sysu.pmglab.io.Channel;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.text.TextRecord;
import edu.sysu.pmglab.io.text.reader.IHeaderParser;
import edu.sysu.pmglab.io.text.reader.Separator;
import edu.sysu.pmglab.io.text.reader.TextRecordReader;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.option.AnnotationOptions;
import edu.sysu.pmglab.kgg.setting.GlobalAnnotationGenomeVersion;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.utils.Downloader;
import gnu.trove.iterator.TIntIterator;
import gnu.trove.map.hash.THashMap;
import gnu.trove.set.TIntSet;
import gnu.trove.set.hash.TIntHashSet;

import java.io.File;
import java.io.IOException;
import java.util.Arrays;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.atomic.LongAdder;

import static edu.sysu.pmglab.kgg.KggAppRuntime.RESOURCE_URL;


/**
 * @author jianglin
 */
public enum GeneFeatureDBUtility {
    INSTANCE;


    public static Map<Chromosome, IntIntervalTree<Transcript>> loadRefGeneSeqs(String datbaseName, LiveFile databaseSourceFile,
                                                                               IndexableSet<String> geneSymbMap, IndexableSet<String> geneIDMap,
                                                                               IndexableSet<String> transcriptIDMap, int upstreamDis, int downstreamDis) throws IOException {
        Map<Chromosome, IntIntervalTree<Transcript>> chromTranscriptTreeMap = new THashMap<>();
        Separator separator = Separator.TAB;

        TextRecordReader reader = TextRecordReader.setInput(databaseSourceFile)
                .setHeaderParser(IHeaderParser.NO_HEADER_LINE)
                .setSeparator(separator)
                .instance();

        //Map<String, Bytes> recordMap = new THashMap<>();
        TextRecord recordMap;

        // 推断坐标系统类型
        PositionType positionType = PositionType.ZERO_BASED;
        int indexmRNAName = 1;
        int indexChom = 2;
        int indexStrand = 3;
        int indexTxStart = 4;
        int indexTxEnd = 5;
        int indexCdsStart = 6;
        int indexCdsEnd = 7;
        int indexExonCount = 8;
        int indexExonStarts = 9;
        int indexExonEnds = 10;
        int indexName2 = 12;
        int indexSeq = 16;
        int indexDelSite = 17;
        int indexInsSite = 18;
        int effectiveRNANum = 0;
        try {
            int index, geneSymbolIndex, geneIDIndex, transcriptIDIndex;
            Strand strand;
            String geneID, exonStarts, exonEnds, sequence, delSite = null, insSite = null, accession, comp1, comp2;
            String[] exonStartArray, exonEndArray;
            DList<SeqSegment> exonRegions;
            while ((recordMap = reader.read()) != null) {
                //String geneSymbol =  recordMap.get("GeneDB::name2").toString();
                String geneSymbol = recordMap.get(indexName2).toString();
                if (geneSymbol.endsWith("decay")) {
                    continue;
                }
                comp1 = recordMap.get(13).toString();
                comp2 = recordMap.get(14).toString();
                if (comp1.equals("incmpl") || comp2.equals("incmpl")) {
                    continue;
                }

                String[] infors = geneSymbol.split(";");
                if (infors.length > 1) {
                    geneSymbol = infors[1];
                    geneID = infors[0];
                } else {
                    geneSymbol = infors[0];
                    geneID = null;
                }


//                Chromosome chromosome = Chromosome.get(recordMap.get("GeneDB::chrom"));
//                String accession = recordMap.get("GeneDB::name").toString();
//                Strand strand = Strand.get(recordMap.get("GeneDB::strand").toByte()=='+');
//                int txStart =  recordMap.get("GeneDB::txStart");
//                int txEnd = (int) recordMap.get("GeneDB::txEnd");
//                int codingStart = (int) recordMap.get("GeneDB::cdsStart");
//                int codingEnd = (int) recordMap.get("GeneDB::cdsEnd");
//                String exonStarts = recordMap.get("GeneDB::exonStarts").toString();
//                String exonEnds =  recordMap.get("GeneDB::exonEnds").toString();
//                String sequence =  recordMap.get("GeneDB::sequences").toString();
//                String delSite =  recordMap.get("GeneDB::delSites").toString();
//                String insSite =  recordMap.get("GeneDB::insSites").toString();

                Chromosome chromosome = Chromosome.get(recordMap.get(indexChom).toString());
                accession = recordMap.get(indexmRNAName).toString();


                strand = Strand.get(recordMap.get(indexStrand).toString());
                int txStart = recordMap.get(indexTxStart).parseTextToInt();
                int txEnd = recordMap.get(indexTxEnd).parseTextToInt();
                int codingStart = recordMap.get(indexCdsStart).parseTextToInt();
                int codingEnd = recordMap.get(indexCdsEnd).parseTextToInt();
                exonStarts = recordMap.get(indexExonStarts).toString();
                exonEnds = recordMap.get(indexExonEnds).toString();
                sequence = recordMap.get(indexSeq).toString();
//                delSite = recordMap.get(indexDelSite).toString();
//                insSite = recordMap.get(indexInsSite).toString();

                //Note: There can be multiple transcripts with the same ID but different coordinates; we try to us the start position to make it unique
                accession += ("@" + txStart);


                exonRegions = DList.init();
                exonStartArray = exonStarts.split(",");
                exonEndArray = exonEnds.split(",");
                for (int i = 0; i < exonStartArray.length; i++) {
                    exonRegions.add(new SeqSegment(Integer.parseInt(exonStartArray[i]), Integer.parseInt(exonEndArray[i])));
                }
                //exonRegions.sort(GenomeInterval::compareTo);

                if (!chromTranscriptTreeMap.containsKey(chromosome)) {
                    chromTranscriptTreeMap.put(chromosome, new IntIntervalTree<>());
                }


                // 找到相应的转录本集合
                transcriptIDIndex = transcriptIDMap.indexOf(accession);
                Transcript mrna = new Transcript(accession, transcriptIDIndex, strand.toString().charAt(0), txStart, txEnd, codingStart, codingEnd, exonRegions);


                //chromTranscriptTreeMap.get(chromosome).addInterval(txEnd, txEnd, mrna);
                if (strand.isReverse()) {
                    chromTranscriptTreeMap.get(chromosome).add(mrna.start - downstreamDis, mrna.end + upstreamDis, mrna);
                } else {
                    //default is +
                    chromTranscriptTreeMap.get(chromosome).add(mrna.start - upstreamDis, mrna.end + downstreamDis, mrna);
                }

                mrna.setmRnaSequence(sequence.toUpperCase());
                if (delSite != null && !".".equals(delSite)) {
                    index = delSite.indexOf(":");
                    String[] delSites = delSite.substring(0, index).split(",");
                    int[] delSitesInt = new int[delSites.length];
                    for (int i = 0; i < delSitesInt.length; i++) {
                        delSitesInt[i] = Integer.parseInt(delSites[i]);
                    }
                    mrna.setDelSites(delSitesInt);
                    mrna.setDelSeq(delSite.substring(index + 1));
                }

                if (insSite != null && !".".equals(insSite)) {
                    index = insSite.indexOf(":");
                    String[] insSites = insSite.substring(0, index).split(",");
                    int[] insSitesInt = new int[insSites.length];
                    for (int i = 0; i < insSitesInt.length; i++) {
                        insSitesInt[i] = Integer.parseInt(insSites[i]);
                    }
                    mrna.setInsSites(insSitesInt);
                    mrna.setInsSeq(insSite.substring(index + 1));
                }

                mrna.generateIntervalTree(upstreamDis, downstreamDis);
                mrna.setGeneSymb(geneSymbol);
                geneSymbolIndex = geneSymbMap.indexOf(geneSymbol);
                mrna.setGeneSymbIndex(geneSymbolIndex);
                if (geneID != null) {
                    geneIDIndex = geneIDMap.indexOf(geneID);
                    mrna.setGeneIDIndex(geneIDIndex);
                }
                effectiveRNANum++;
            }
            reader.close();
        } catch (Exception e) {
            e.printStackTrace();
            String info = (e.getMessage() + " when loading gene feature file ");
            KggAppRuntime.GlobalLogger.error(info);
            //System.err.printf("INFO    %s%n", info);
        }
        KggAppRuntime.GlobalLogger.info("{} transcripts of genes have been read in the dataset {} from {}",
                effectiveRNANum, datbaseName, databaseSourceFile);
        return chromTranscriptTreeMap;

    }

    public static void loadGeneCodingRegions(LiveFile databaseSourceFile, Map<String, DList<SeqSegment>> geneExonRegions,
                                             int splicingLen, boolean onlyCodingRegions) throws IOException {
        TextRecordReader reader = TextRecordReader.setInput(databaseSourceFile)
                .setHeaderParser(IHeaderParser.NO_HEADER_LINE)
                .instance();

        DList<SeqSegment> exonRegions;
        TextRecord recordMap;
        int indexName2 = 12;
        int indexExonStarts = 9;
        int indexExonEnds = 10;
        int indexCdsStart = 6;
        int indexCdsEnd = 7;
        String geneID, exonStarts, exonEnds;
        String[] exonStartArray, exonEndArray;
        int realStart, realEnd;
        String comp1, comp2;
        while ((recordMap = reader.read()) != null) {
            String geneSymbol = recordMap.get(indexName2).toString();
            if (geneSymbol.endsWith("decay")) {
                continue;
            }
            comp1 = recordMap.get(13).toString();
            comp2 = recordMap.get(14).toString();
            if (comp1.equals("incmpl") || comp2.equals("incmpl")) {
                continue;
            }
            String[] infors = geneSymbol.split(";");
            if (infors.length > 1) {
                geneSymbol = infors[1];
                geneID = infors[0];
            } else {
                geneSymbol = infors[0];
                geneID = null;
            }

            exonStarts = recordMap.get(indexExonStarts).toString();
            exonEnds = recordMap.get(indexExonEnds).toString();

            int codingStart = (recordMap.get(indexCdsStart)).parseTextToInt();
            int codingEnd = (recordMap.get(indexCdsEnd)).parseTextToInt();
            if (codingStart >= codingEnd) {
                continue;
            }
            exonRegions = geneExonRegions.computeIfAbsent(geneSymbol, k -> DList.init());
            exonStartArray = exonStarts.split(",");
            exonEndArray = exonEnds.split(",");
            for (int i = 0; i < exonStartArray.length; i++) {
                realStart = Integer.parseInt(exonStartArray[i]);
                realEnd = Integer.parseInt(exonEndArray[i]);

                if (onlyCodingRegions && codingStart > realStart) {
                    realStart = codingStart;
                }
                if (codingStart < realEnd) {
                    realEnd += splicingLen;
                }
                if (onlyCodingRegions && codingEnd < realEnd) {
                    realEnd = codingEnd;
                }
                if (codingEnd > realStart) {
                    realStart -= splicingLen;
                }

                if (realStart < realEnd) {
                    exonRegions.add(new SeqSegment(realStart, realEnd));
                }
            }
        }
        reader.close();
    }

    public boolean fillPathWithDefaultDatabases(DatabaseDescription[] defaultDatabases) {

        if (defaultDatabases == null) {
            KggAppRuntime.GlobalLogger.info("No default databases found.");
            return false;
        }
        try {
            for (DatabaseDescription databaseDescription : defaultDatabases) {
                String standDatabaseName;
                LiveFile databaseSourceFile;
                // length() == 0, null
                if ("RefGene".equalsIgnoreCase(databaseDescription.getName())) {
                    standDatabaseName = "RefGene";
                    if (databaseDescription.getPath() == null) {
                        // databaseSourceFile = Channel.get(standDatabaseName, "gene/kggseqv1.1_" + refGenomeVersion + "_refGene.txt.gz");
                        String localPath = "gene/refGene_" + GlobalAnnotationGenomeVersion.refGenomeVersion + "_kggseq_v2.txt.gz";
                        databaseSourceFile = Channel.get(standDatabaseName, localPath);
                        if (databaseSourceFile == null || databaseSourceFile.path().startsWith("http")) {
                            File resourcePath = new File("./resources/" + localPath);
                            String url = RESOURCE_URL + localPath;
                            Downloader downloader = new Downloader(LiveFile.of(url), resourcePath);
                            downloader.setThreads(4);
                            if (downloader.compareTime() != 0) {
                                downloader.download();
                            }
                            databaseSourceFile = LiveFile.of(resourcePath.getPath());
                        }
                    } else {
                        databaseSourceFile = databaseDescription.getPath();
                    }
                    //http://hpc.snplife.com/share1/gene/kggseqv1.1_hg38_refGene.txt.gz
                } else if ("GENCODE".equalsIgnoreCase(databaseDescription.getName())) {
                    standDatabaseName = "GENCODE";
                    if (databaseDescription.getPath() == null) {
                        // databaseSourceFile = Channel.get(standDatabaseName, "gene/kggseqv1.1_" + refGenomeVersion + "_GEncode.txt.gz");

                        String localPath = "gene/GEncode_" + GlobalAnnotationGenomeVersion.refGenomeVersion + "_kggseq_v2.txt.gz";
                        databaseSourceFile = Channel.get(standDatabaseName, localPath);
                        if (databaseSourceFile == null || databaseSourceFile.path().startsWith("http")) {
                            File resourcePath = new File("./resources/" + localPath);
                            String url = RESOURCE_URL + localPath;
                            System.out.println(url);
                            Downloader downloader = new Downloader(LiveFile.of(url), resourcePath);
                            downloader.setThreads(4);
                            if (downloader.compareTime() != 0) {
                                downloader.download();
                            }
                            databaseSourceFile = LiveFile.of(resourcePath.getPath());
                        }
                    } else {
                        databaseSourceFile = databaseDescription.getPath();
                    }
                } else if ("KnownGene".equalsIgnoreCase(databaseDescription.getName())) {
                    standDatabaseName = "KnownGene";
                    if (databaseDescription.getPath() == null) {
                        //databaseSourceFile = Channel.get(standDatabaseName, "gene/kggseqv1.1_" + refGenomeVersion + "_KnownGene.txt.gz");
                        String localPath = "gene/knownGene_" + GlobalAnnotationGenomeVersion.refGenomeVersion + "_kggseq_v2.txt.gz";
                        databaseSourceFile = Channel.get(standDatabaseName, localPath);
                        if (databaseSourceFile == null || databaseSourceFile.path().startsWith("http")) {
                            File resourcePath = new File("./resources/" + localPath);
                            String url = RESOURCE_URL + localPath;
                            Downloader downloader = new Downloader(LiveFile.of(url), resourcePath);
                            downloader.setThreads(4);
                            if (downloader.compareTime() != 0) {
                                downloader.download();
                            }
                            databaseSourceFile = LiveFile.of(resourcePath.getPath());
                        }
                    } else {
                        databaseSourceFile = databaseDescription.getPath();
                    }

                } else {
                    if (databaseDescription.getPath() == null) {
                        KggAppRuntime.GlobalLogger.error("unsupported reference model gene database: {}, refGene/GEncode/knownGene expected. ", databaseDescription);
                        return false;
                    }
                    databaseSourceFile = databaseDescription.getPath();
                    standDatabaseName = databaseDescription.getName();
                }
                databaseDescription.name = standDatabaseName;
                databaseDescription.path = LiveFile.of(databaseSourceFile.path());
            }
        } catch (Exception e) {
            KggAppRuntime.GlobalLogger.error("Failed to locate the gene feature resource data! " +
                    "Ensure the file is in the expected folder, e.g. $KGG_JAR_PATH/resources/gene/refGene_hg38_kggseq_v2.txt.gz",e);
        }


        return true;
    }

    public void getUnifiedIDs(DatabaseDescription[] defaultDatabases, IndexableSet<String> geneSymbMap, IndexableSet<String> geneIDMap,
                              IndexableSet<String> transcriptIDMap, TIntSet canonicalTranscriptIDSet) throws IOException {
        Map<String, String> canonicalTranscriptGeneMap = new THashMap<>();
        File localGeneDBFile = new File(defaultDatabases[0].path.path());
        //assume the gene feature files are in the same folder
        String parentPath = localGeneDBFile.getParent();

        File canonicalTranscriptFile = new File(parentPath + "/CanonicalTranscript.txt.gz");
        if (canonicalTranscriptFile.exists()) {
            TextRecordReader canonicalTranscriptReader = TextRecordReader.setInput(canonicalTranscriptFile)
                    .setHeaderParser(IHeaderParser.NO_HEADER_LINE).setSeparator(Separator.COMMA)
                    .instance();
            TextRecord canonicalRecords;

            String transcriptID;
            int index;
            char dot = '.';
            while ((canonicalRecords = canonicalTranscriptReader.read()) != null) {
                index = canonicalRecords.get(1).toString().lastIndexOf(dot);
                if (index >= 0) {
                    transcriptID = canonicalRecords.get(1).toString().substring(0, index);
                } else {
                    transcriptID = canonicalRecords.get(1).toString();
                }
                canonicalTranscriptGeneMap.put(canonicalRecords.get(0).toString(), transcriptID);
            }
            canonicalTranscriptReader.close();
        }


        Map<String, String> canonicalTranscriptGeneMapSup = new THashMap<>();
        Set<String> geneSetWithCanonicalTranscript = new HashSet<>();

        for (DatabaseDescription defaultDatabase : defaultDatabases) {
            LiveFile file = defaultDatabase.path;
            loadIDs(file, geneSymbMap, geneIDMap, transcriptIDMap, canonicalTranscriptIDSet,
                    canonicalTranscriptGeneMap, canonicalTranscriptGeneMapSup, geneSetWithCanonicalTranscript);
        }
        //add genes without provided canonical IDs into canonicalTranscriptIDSet
        int index;
        for (Map.Entry<String, String> entry : canonicalTranscriptGeneMapSup.entrySet()) {
            index = transcriptIDMap.indexOf(entry.getValue());
            if (index >= 0) {
                canonicalTranscriptIDSet.add(index);
            }
        }
        canonicalTranscriptGeneMapSup.clear();
    }

    public Map<String, int[]> getGeneCodingLengthPoints(DatabaseDescription[] defaultDatabases, boolean onlyCodingRegions, int splicingDis) throws IOException {
        Map<String, DList<SeqSegment>> geneExonRegions = new THashMap<>();
        for (int i = 0; i < defaultDatabases.length; i++) {
            LiveFile file = defaultDatabases[i].path;
            loadGeneCodingRegions(file, geneExonRegions, splicingDis, onlyCodingRegions);
        }
        return calculateGeneCodingRegionLengthPoints(geneExonRegions);
    }

    public void annotateTo(File inputFile, File outputFilePath, IndexableSet<String> geneSymbMap, IndexableSet<String> geneIDMap,
                           IndexableSet<String> transcriptIDMap, TIntSet canonicalTranscriptIDSet,
                           AnnotationOptions annotationOptions, int threadNum) throws IOException {

        int varGeneFeatureTypeNum = VarGeneFeatureType.variantsCounterArrayLength();
        LongAdder[] variantsCounters = new LongAdder[varGeneFeatureTypeNum];
        for (int ii = 0; ii < varGeneFeatureTypeNum; ii++) {
            variantsCounters[ii] = new LongAdder();
        }
        int fullNum = VarGeneFeatureType.fullVariantsCounterArrayLength();
        LongAdder[] fullVariantsCounters = new LongAdder[fullNum];
        for (int ii = 0; ii < fullNum; ii++) {
            fullVariantsCounters[ii] = new LongAdder();
        }
        TIntSet selectedFeatureSet = new TIntHashSet();
        Int32RangeList featureIDDs = annotationOptions.geneFeatureIn;
        TIntIterator ids = featureIDDs.iterator();
        while (ids.hasNext()) {
            selectedFeatureSet.add(ids.next());
        }
        Set<String> excludedGenes = annotationOptions.geneExcluded;
        Set<String> retainedGenes = annotationOptions.geneRetained;

        boolean willFilter = !selectedFeatureSet.isEmpty() || !excludedGenes.isEmpty() || !retainedGenes.isEmpty();
        GeneFeatureDatabases geneFeatureDatabases = new GeneFeatureDatabases(selectedFeatureSet, excludedGenes, retainedGenes,
                variantsCounters, fullVariantsCounters);
        geneFeatureDatabases.setDises(annotationOptions.upstreamDis, annotationOptions.downstreamDis, annotationOptions.splicingDis);
        geneFeatureDatabases.setIndexes(geneSymbMap, geneIDMap, transcriptIDMap, canonicalTranscriptIDSet);
        geneFeatureDatabases.loadDefaultDatabases(annotationOptions.geneDatabase);


        ECCTable inputFileManager = new ECCTable(inputFile);
        long totalVarNum = inputFileManager.numOfRecords();
        try (ProgressBar bar = new ProgressBar.Builder().setTextRenderer("Annotated with Gene Feature", "variants").start()) {
            Annotator annotator = Annotator.setInput(new GECCInputOption(inputFileManager, false, true))
                    .setOutput(new GECCOutputOption(outputFilePath)
                            .addMetas(inputFileManager.getMetas())
                            .addOptions(ECCOptionUtils.exclude(inputFileManager.getOptions(), VariantPlugin.INDEXER.getName()))
                            .addFields(inputFileManager.getFields())
                            .addOption(new ECCOptionItem("$GeneSymbolIDMap", FieldType.stringIndexableSet, geneSymbMap))
                            .addOption(new ECCOptionItem("$GeneIDMap", FieldType.stringIndexableSet, geneIDMap))
                            .addOption(new ECCOptionItem("$TranscriptIDMap", FieldType.stringIndexableSet, transcriptIDMap))
                            .addOption(new ECCOptionItem("$CanonicalTranscriptIDSet", FieldType.int32Set, canonicalTranscriptIDSet)))
                    .addDatabase(new Database<IRecord, Variant>() {
                        @Override
                        public Reader<IRecord, Variant, Database<IRecord, Variant>> instance() {
                            return new Reader<IRecord, Variant, Database<IRecord, Variant>>(this) {
                                @Override
                                public DList<IRecord> find(long pointer, Variant target) {
                                    bar.step(1);
                                    return DList.EMPTY();
                                }
                            };
                        }
                    }).addDatabase(geneFeatureDatabases);

            annotator.submit(threadNum);
        }

        if (willFilter) {
            ECCTable manger = new ECCTable(outputFilePath);
            long retainedVarNum = manger.numOfRecords();
            KggAppRuntime.GlobalLogger.info("{} out of {} variants retained after filtering according to gene features.", retainedVarNum, totalVarNum);
        } else {
            KggAppRuntime.GlobalLogger.info("{} variants are annotated with gene features.", totalVarNum);
        }

        StringBuilder info = new StringBuilder();
        info.append("Gene feature summary of variants:\n");
        double totalVarNumD = 0;
        for (LongAdder variantsCounter : variantsCounters) {
            totalVarNumD += variantsCounter.sum();
        }
        for (LongAdder c : fullVariantsCounters) {
            totalVarNumD += c.sum();
        }
        int line = 1;
        for (int k = 0; k < fullVariantsCounters.length; k++) {
            if (fullVariantsCounters[k].sum() > 0) {
                int fid = VarGeneFeatureType.DEL_ALL.index + k;
                info.append(" ").append(line++).append(".").append(VarGeneFeatureType.getFeatureName(fid)).append(": ").append(fullVariantsCounters[k]).append(" (").append(String.format("%.3f", fullVariantsCounters[k].sum() / totalVarNumD * 100)).append("%)\n");
            }
        }
        for (int j = 0; j < variantsCounters.length; j++) {
            if (variantsCounters[j].sum() > 0) {
                info.append(" ").append(line++).append(".").append(VarGeneFeatureType.getFeatureName(j)).append(": ").append(variantsCounters[j]).append(" (").append(String.format("%.3f", variantsCounters[j].sum() / totalVarNumD * 100)).append("%)\n");
            }
        }
        KggAppRuntime.GlobalLogger.info(info.toString());
    }

    public Map<String, int[]> calculateGeneCodingRegionLengthPoints(Map<String, DList<SeqSegment>> geneExonRegions) {
        DList<SeqSegment> seqSegments;

        IntIntervalTree<SeqSegment> intervalTree = new IntIntervalTree<>();
        int len, size;
        Map<String, int[]> geneExonLength = new THashMap<>();
        for (Map.Entry<String, DList<SeqSegment>> entry : geneExonRegions.entrySet()) {
            intervalTree.clear();

            seqSegments = entry.getValue();
            size = seqSegments.size();
            int[] boundaries = new int[size * 2];
            for (int i = 0; i < size; i++) {
                boundaries[i * 2] = seqSegments.get(i).start;
                boundaries[i * 2 + 1] = seqSegments.get(i).end;
                if (boundaries[i * 2] < boundaries[i * 2 + 1]) {
                    intervalTree.add(boundaries[i * 2], boundaries[i * 2 + 1], seqSegments.get(i));
                }
            }

            Arrays.sort(boundaries);
            len = 0;
            for (int i = 1; i < boundaries.length; i++) {
                if (intervalTree.contains(boundaries[i - 1], boundaries[i])) {
                    len += (boundaries[i] - boundaries[i - 1]);
                }
            }
            geneExonLength.put(entry.getKey(), new int[]{len, boundaries[0], boundaries[boundaries.length - 1]});
        }
        return geneExonLength;
    }

    public Map<String, Map<Integer, int[]>> getGeneNonCodingLengthPoints(DatabaseDescription[] defaultDatabases, IndexableSet<String> transcriptIDMap,
                                                                         TIntSet canonicalTranscriptIDSet, int splicingDis, int upstreamDis, int downstreamDis) throws IOException {
        Map<String, Transcript> geneTranscript = new THashMap<>();
        boolean onlyCodingRegions = false;
        // intron definition ignored the UTR regions
        for (int i = 0; i < defaultDatabases.length; i++) {
            LiveFile file = defaultDatabases[i].path;
            loadGeneSingleTranscriptCodingRegions(file, geneTranscript, splicingDis, onlyCodingRegions, transcriptIDMap, canonicalTranscriptIDSet);
        }
        return calculateGeneNonCodingRegionLengthPoints(geneTranscript, upstreamDis, downstreamDis);
    }

    public Map<String, Map<Integer, int[]>> calculateGeneNonCodingRegionLengthPoints(Map<String, Transcript> geneTranscript, int upstreamDis, int downstreamDis) {
        DList<SeqSegment> seqSegments;
        int size;
        Map<String, Map<Integer, int[]>> geneNonCodingRegionLength = new THashMap<>();
        //•	codingExon: 0
//            •	utr5: 1
//            •	utr3: 2
//            •	upstream:3
//            •	downstream: 4
//            •	otherRegions: 5
//            •	intronXRegions:10+X(from 1) because  an intron is usually vary long

        Transcript transcript;
        for (Map.Entry<String, Transcript> entry : geneTranscript.entrySet()) {
            transcript = entry.getValue();
            seqSegments = transcript.getExons();

            size = seqSegments.size();
            int codingStart = transcript.getCodingStart();
            int codingEnd = transcript.getCodingEnd();
            Map<Integer, int[]> regionLen = new THashMap<>();
            if (size == 1) {
                if (transcript.getStrand() == '+') {
                    if (codingStart < codingEnd) {
                        regionLen.put(1, new int[]{transcript.getCodingStart() - transcript.start, transcript.start, transcript.getCodingStart()});
                        regionLen.put(2, new int[]{transcript.getEnd() - transcript.getCodingEnd(), transcript.getCodingEnd(), transcript.getEnd()});
                    } else {
                        regionLen.put(0, new int[]{seqSegments.get(0).end - seqSegments.get(0).start, seqSegments.get(0).start, seqSegments.get(0).end});
                    }
                    regionLen.put(3, new int[]{upstreamDis, transcript.getStart() - upstreamDis, transcript.start});
                    regionLen.put(4, new int[]{downstreamDis, transcript.getEnd(), transcript.getEnd() + downstreamDis});
                } else if (transcript.getStrand() == '-') {
                    if (codingStart < codingEnd) {
                        regionLen.put(2, new int[]{transcript.getCodingStart() - transcript.start, transcript.start, transcript.getCodingStart()});
                        regionLen.put(1, new int[]{transcript.getEnd() - transcript.getCodingEnd(), transcript.getCodingEnd(), transcript.getEnd()});
                    } else {
                        regionLen.put(0, new int[]{seqSegments.get(0).end - seqSegments.get(0).start, seqSegments.get(0).start, seqSegments.get(0).end});
                    }
                    regionLen.put(4, new int[]{downstreamDis, transcript.getStart() - downstreamDis, transcript.getStart()});
                    regionLen.put(3, new int[]{upstreamDis, transcript.getEnd(), transcript.getEnd() + upstreamDis});
                }
                regionLen.put(11, new int[]{-1, Integer.MAX_VALUE, Integer.MAX_VALUE});
                geneNonCodingRegionLength.put(entry.getKey(), regionLen);
                continue;
            }

            int utr5Len = 0;
            int utr3Len = 0;
            if (transcript.getStrand() == '+') {
                if (codingStart < codingEnd) {
                    for (int i = 0; i < size; i++) {
                        if (seqSegments.get(i).end <= codingStart) {
                            utr5Len += (seqSegments.get(i).end - seqSegments.get(i).start);
                        } else if (seqSegments.get(i).start < codingStart) {
                            utr5Len += (codingStart - seqSegments.get(i).start);
                        } else {
                            break;
                        }
                    }
                    regionLen.put(1, new int[]{utr5Len, transcript.start, transcript.getCodingStart()});
                    for (int i = size - 1; i >= 0; i--) {
                        if (seqSegments.get(i).start >= codingEnd) {
                            utr3Len += (seqSegments.get(i).end - seqSegments.get(i).start);
                        } else if (seqSegments.get(i).end > codingEnd) {
                            utr3Len += (seqSegments.get(i).end - codingEnd);
                        } else {
                            break;
                        }
                    }
                    regionLen.put(2, new int[]{utr3Len, transcript.getCodingEnd(), transcript.getEnd()});
                } else {
                    //it must be LNCRNA
                    int exonLen = 0;
                    for (int i = 0; i < size; i++) {
                        exonLen += (seqSegments.get(i).end - seqSegments.get(i).start);
                    }
                    regionLen.put(0, new int[]{exonLen, transcript.getStart(), transcript.getEnd()});
                }
                regionLen.put(3, new int[]{upstreamDis, transcript.getStart() - upstreamDis, transcript.start});
                regionLen.put(4, new int[]{downstreamDis, transcript.getEnd(), transcript.getEnd() + downstreamDis});

                for (int i = 1; i < size; i++) {
                    regionLen.put(i + 10, new int[]{seqSegments.get(i).start - seqSegments.get(i - 1).end, seqSegments.get(i).start, seqSegments.get(i - 1).end});
                }
            } else if (transcript.getStrand() == '-') {
                if (codingStart < codingEnd) {
                    for (int i = size - 1; i >= 0; i--) {
                        if (seqSegments.get(i).start >= codingEnd) {
                            utr5Len += (seqSegments.get(i).end - seqSegments.get(i).start);
                        } else if (seqSegments.get(i).end > codingEnd) {
                            utr5Len += (seqSegments.get(i).end - codingEnd);
                        } else {
                            break;
                        }
                    }
                    regionLen.put(1, new int[]{utr5Len, transcript.getCodingEnd(), transcript.getEnd()});

                    for (int i = 0; i < size; i++) {
                        if (seqSegments.get(i).end <= codingStart) {
                            utr3Len += (seqSegments.get(i).end - seqSegments.get(i).start);
                        } else if (seqSegments.get(i).start < codingStart) {
                            utr3Len += (codingStart - seqSegments.get(i).start);
                        } else {
                            break;
                        }
                    }
                    regionLen.put(2, new int[]{utr3Len, transcript.start, transcript.getCodingStart()});
                } else {
                    //it must be LNCRNA
                    int exonLen = 0;
                    for (int i = 0; i < size; i++) {
                        exonLen += (seqSegments.get(i).end - seqSegments.get(i).start);
                    }
                    regionLen.put(0, new int[]{exonLen, transcript.getStart(), transcript.getEnd()});
                }
                regionLen.put(4, new int[]{downstreamDis, transcript.getStart() - downstreamDis, transcript.getStart()});
                regionLen.put(3, new int[]{upstreamDis, transcript.getEnd(), transcript.getEnd() + upstreamDis});

                for (int i = size - 2; i >= 0; i--) {
                    regionLen.put((size - 2) - i + 11, new int[]{seqSegments.get(i + 1).start - seqSegments.get(i).end, seqSegments.get(i + 1).start, seqSegments.get(i).end});
                }
            }
            geneNonCodingRegionLength.put(entry.getKey(), regionLen);
        }
        return geneNonCodingRegionLength;
    }

    public void loadGeneSingleTranscriptCodingRegions(LiveFile databaseSourceFile, Map<String, Transcript> geneTranscriptMap, int splicingLen, boolean onlyCodingRegions,
                                                      IndexableSet<String> transcriptIDSet, TIntSet canonicalTranscriptIDSet) throws IOException {
        TextRecordReader reader = TextRecordReader.setInput(databaseSourceFile)
                .setHeaderParser(IHeaderParser.NO_HEADER_LINE)
                .instance();
        DList<SeqSegment> exonRegions;
        TextRecord recordMap;
        String accession;
        int indexmRNAName = 1;
        int indexName2 = 12;
        int indexExonStarts = 9;
        int indexExonEnds = 10;
        int indexCdsStart = 6;
        int indexCdsEnd = 7;
        int indexStrand = 3;
        int indexTxStart = 4;
        int indexTxEnd = 5;

        Strand strand;
        String geneID, exonStarts, exonEnds;
        String[] exonStartArray, exonEndArray;
        int realStart, realEnd, index;

        Transcript transcript;
        while ((recordMap = reader.read()) != null) {
            String geneSymbol = recordMap.get(indexName2).toString();
            if (geneSymbol.endsWith("decay")) {
                continue;
            }
            if (geneTranscriptMap.containsKey(geneSymbol)) {
                //only consider one transcript in a gene
                continue;
            }
            String[] infors = geneSymbol.split(";");
            if (infors.length > 1) {
                geneSymbol = infors[1];
                geneID = infors[0];
            } else {
                geneSymbol = infors[0];
                geneID = null;
            }
            accession = recordMap.get(indexmRNAName).toString();
            int txStart = recordMap.get(indexTxStart).parseTextToInt();

            //Note: There can be multiple transcripts with the same ID but different coordinates; we try to us the start position to make it unique
            accession += ("@" + txStart);
            index = transcriptIDSet.indexOf(accession);

            if (!canonicalTranscriptIDSet.contains(index)) {
                continue;
            }

            strand = Strand.get(recordMap.get(indexStrand).toString());

            exonStarts = recordMap.get(indexExonStarts).toString();
            exonEnds = recordMap.get(indexExonEnds).toString();


            int txEnd = recordMap.get(indexTxEnd).parseTextToInt();
            int codingStart = recordMap.get(indexCdsStart).parseTextToInt();
            int codingEnd = recordMap.get(indexCdsEnd).parseTextToInt();

            transcript = geneTranscriptMap.get(geneSymbol);
            if (transcript == null) {
                exonRegions = DList.init();
                transcript = new Transcript(accession, -1, strand.toString().charAt(0), txStart, txEnd, codingStart, codingEnd, exonRegions);
                geneTranscriptMap.put(geneSymbol, transcript);
            }
            exonRegions = transcript.getExons();
            exonStartArray = exonStarts.split(",");
            exonEndArray = exonEnds.split(",");
            for (int i = 0; i < exonStartArray.length; i++) {
                realStart = Integer.parseInt(exonStartArray[i]);
                realEnd = Integer.parseInt(exonEndArray[i]);

                if (onlyCodingRegions && codingStart > realStart) {
                    realStart = codingStart;
                }
                if (codingStart < realEnd) {
                    realEnd += splicingLen;
                }
                if (onlyCodingRegions && codingEnd < realEnd) {
                    realEnd = codingEnd;
                }
                if (codingEnd > realStart) {
                    realStart -= splicingLen;
                }

                if (realStart < realEnd) {
                    exonRegions.add(new SeqSegment(realStart, realEnd));
                }
            }
        }
        reader.close();
    }


    public void loadIDs(LiveFile databaseSourceFile, IndexableSet<String> geneSymbMap, IndexableSet<String> geneIDMap,
                        IndexableSet<String> transcriptIDMap, TIntSet canonicalTranscriptIDSet,
                        Map<String, String> canonicalTranscriptGeneMap, Map<String, String> canonicalTranscriptGeneMapSup, Set<String> geneSetWithCanonicalTranscript) throws IOException {
        Separator separator = Separator.TAB;
        TextRecordReader reader = TextRecordReader.setInput(databaseSourceFile)
                .setHeaderParser(IHeaderParser.NO_HEADER_LINE).setSeparator(separator)
                .instance();

        //Map<String, Bytes> recordMap = new THashMap<>();


        // 推断坐标系统类型
        PositionType positionType = PositionType.ZERO_BASED;
        int indexmRNAName = 1;
        int indexChom = 2;
        int indexStrand = 3;
        int indexTxStart = 4;
        int indexTxEnd = 5;
        int indexCdsStart = 6;
        int indexCdsEnd = 7;
        int indexExonCount = 8;
        int indexExonStarts = 9;
        int indexExonEnds = 10;
        int indexName2 = 12;
        int indexSeq = 16;
        int indexDelSite = 17;
        int indexInsSite = 18;

        try {
            int index;
            String geneID, accession, accessionStartPos, comp1, comp2;
            String canonicalTranscript;
            TextRecord recordMap;
            while ((recordMap = reader.read()) != null) {
                //String geneSymbol =  recordMap.get("GeneDB::name2").toString();
                String geneSymbol = recordMap.get(indexName2).toString();
                if (geneSymbol.endsWith("decay")) {
                    continue;
                }

                comp1 = recordMap.get(13).toString();
                comp2 = recordMap.get(14).toString();
                if (comp1.equals("incmpl") || comp2.equals("incmpl")) {
                    continue;
                }
                String[] infors = geneSymbol.split(";");
                if (infors.length > 1) {
                    geneSymbol = infors[1];
                    geneID = infors[0];
                    geneIDMap.add(geneID);
                } else {
                    geneSymbol = infors[0];
                    geneID = null;
                }

                accession = recordMap.get(indexmRNAName).toString();

                int txStart = recordMap.get(indexTxStart).parseTextToInt();
                //Note: There can be multiple transcripts with the same ID but different coordinates; we try to us the start position to make it unique
                accessionStartPos = accession + "@" + txStart;
                transcriptIDMap.add(accessionStartPos);
                if (!geneSymbMap.contains(geneSymbol)) {
                    geneSymbMap.add(geneSymbol);
                }
                if (geneSetWithCanonicalTranscript.contains(geneSymbol)) {
                    continue;
                }
                canonicalTranscript = canonicalTranscriptGeneMap.get(geneSymbol);
                if (canonicalTranscript != null) {
                    index = accession.indexOf(".");
                    if (index >= 0) {
                        accession = accession.substring(0, index);
                    }
                    if (canonicalTranscript.equals(accession)) {
                        canonicalTranscriptIDSet.add(transcriptIDMap.indexOf(accessionStartPos));
                        canonicalTranscriptGeneMapSup.remove(geneSymbol);
                        geneSetWithCanonicalTranscript.add(geneSymbol);
                    } else {
//the canonical set has such gene symbol but the transcript id is different
                        if (!canonicalTranscriptGeneMapSup.containsKey(geneSymbol)) {
                            canonicalTranscriptGeneMapSup.put(geneSymbol, accessionStartPos);
                        }
                    }
                } else {
                    //the canonical set has on such gene symbol
                    canonicalTranscriptIDSet.add(transcriptIDMap.indexOf(accessionStartPos));
                    geneSetWithCanonicalTranscript.add(geneSymbol);
                }
            }
            reader.close();

        } catch (Exception e) {
            e.printStackTrace();
            String info = (e.getMessage() + " when loading gene feature file ");
            KggAppRuntime.GlobalLogger.error(info);
            //System.err.printf("INFO    %s%n", info);
        }
//        logger.info("Load resource {}: {} transcripts of {} genes have been read in the dataset {}",
//                datbaseName, effectiveRNANum, geneSymbMap.size(), databaseSourceFile);

    }


}
