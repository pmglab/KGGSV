package edu.sysu.pmglab.kgg.task;


import cern.colt.list.DoubleArrayList;
import cern.jet.stat.Descriptive;
import edu.sysu.pmglab.annotation.GwasSumDatabase;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.DoubleDList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.field.FieldGroupMeta;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.meta.ECCOptionUtils;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.scanner.Query;
import edu.sysu.pmglab.ecc.toolkit.option.bridge.IBridge;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.InputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.TextRecordInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.GECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.coordinate.Coordinate;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.gecc.toolkit.annotator.Annotator;
import edu.sysu.pmglab.gecc.toolkit.annotator.SequentialDatabase;
import edu.sysu.pmglab.gecc.toolkit.liftover.LiftOver;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.scanner.Metric;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.scanner.individual.Individual;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.scanner.sequence.Sequence;
import edu.sysu.pmglab.io.*;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.text.TextRecord;
import edu.sysu.pmglab.io.text.reader.IHeaderParser;
import edu.sysu.pmglab.io.text.reader.ISeparator;
import edu.sysu.pmglab.io.text.reader.TextRecordReader;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kgg.Utility;
import edu.sysu.pmglab.kgg.io.TextSimilarity;
import edu.sysu.pmglab.kgg.setting.*;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.stat.Summary;

import java.io.File;
import java.io.IOException;
import java.util.*;

import static edu.sysu.pmglab.kgg.KggAppRuntime.globalTaskTracker;


public class AppendVariants2RootVariantSetTask implements ITask {
    File outputAnnotFile;
    DList<GwasSumFileSetting> summaryFiles;
    int threadNum;
    boolean filterVariantWithAnyNA = false;
    GwasGroupNaming groupNaming = DefaultGwasGroupNaming.INSTANCE;
    boolean allowDuplicateGWASNames = true;
    /**
     * When {@code >= 0}, use instead of loop index for {@link GwasGroupNaming#resolve(int, GwasSumFileSetting)}.
     */
    int metaIndexOverride = -1;

    public AppendVariants2RootVariantSetTask(DList<GwasSumFileSetting> summaryFiles, File outputDir, boolean makeDir, int threadNum,
                                             boolean filterVariantWithAnyNA, GwasGroupNaming groupNaming, boolean allowDuplicateGWASNames) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputAnnotFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName());
        this.summaryFiles = summaryFiles;
        this.threadNum = threadNum;
        this.filterVariantWithAnyNA = filterVariantWithAnyNA;
        this.groupNaming = groupNaming != null ? groupNaming : DefaultGwasGroupNaming.INSTANCE;
        this.allowDuplicateGWASNames = allowDuplicateGWASNames;
    }

    public AppendVariants2RootVariantSetTask(DList<GwasSumFileSetting> summaryFiles, File outputDir, boolean makeDir, int threadNum,
                                             boolean filterVariantWithAnyNA, GwasGroupNaming groupNaming) {
        this(summaryFiles, outputDir, makeDir, threadNum, filterVariantWithAnyNA, groupNaming, true);
    }

    public AppendVariants2RootVariantSetTask(DList<GwasSumFileSetting> summaryFiles, File outputDir, boolean makeDir, int threadNum,
                                             boolean filterVariantWithAnyNA) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputAnnotFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName());
        this.summaryFiles = summaryFiles;
        this.threadNum = threadNum;
        this.filterVariantWithAnyNA = filterVariantWithAnyNA;
    }

    public AppendVariants2RootVariantSetTask(DList<GwasSumFileSetting> summaryFiles, File outputDir, boolean makeDir, int threadNum) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputAnnotFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName());
        this.summaryFiles = summaryFiles;
        this.threadNum = threadNum;
    }

    public AppendVariants2RootVariantSetTask(GwasSumFileSetting summaryFile, int metaIndex, File outputDir, boolean makeDir, int threadNum,
                                             GwasGroupNaming groupNaming, boolean allowDuplicateGWASNames) {
        this(DList.wrap(new GwasSumFileSetting[]{summaryFile}), outputDir, makeDir, threadNum, false, groupNaming, allowDuplicateGWASNames);
        this.metaIndexOverride = metaIndex;
    }

    public AppendVariants2RootVariantSetTask(GwasSumFileSetting summaryFile, File outputDir, boolean makeDir, int threadNum,
                                             GwasGroupNaming groupNaming, boolean allowDuplicateGWASNames) {
        this(DList.wrap(new GwasSumFileSetting[]{summaryFile}), outputDir, makeDir, threadNum, false, groupNaming, allowDuplicateGWASNames);
    }

    public AppendVariants2RootVariantSetTask(GwasSumFileSetting summaryFile, File outputDir, boolean makeDir, int threadNum) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputAnnotFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getAnnotationFileName());
        this.summaryFiles = DList.wrap(new GwasSumFileSetting[]{summaryFile});
        this.threadNum = threadNum;
    }


    public void convertTSVSumFile2GTB(GwasSumFileSetting gwasSumFileOption, File gwasSummaryGTB, String primaryGroupName) {
        LiveFile summaryFile = gwasSumFileOption.tmpActiveInputFile;
        String groupName = primaryGroupName != null ? primaryGroupName : GwasGroupNameUtils.buildPrimaryGroupName(gwasSumFileOption);

        String[] cp12ColIndexes = gwasSumFileOption.cp12Cols;
        String[] pbsColIndexes = gwasSumFileOption.pbsCols;
        IndexableSet<FieldMeta> optionalFields = new LinkedSet<>();

        String freqA1ColIndex = gwasSumFileOption.freqA1Col;
        if (freqA1ColIndex != null && !freqA1ColIndex.isEmpty()) {
            optionalFields.add(FieldMeta.of("A1F", FieldType.float32));
        }

        String[] sampleSizeColIndex = gwasSumFileOption.sampleSizeCols;
        if (sampleSizeColIndex != null) {
            optionalFields.add(FieldMeta.of("N", FieldType.float64List));
        }
        String r2ColIndex = gwasSumFileOption.r2Col;
        if (r2ColIndex != null && !r2ColIndex.isEmpty()) {
            optionalFields.add(FieldMeta.of("R2", FieldType.float32));
        }
        ISeparator separator = gwasSumFileOption.separator;
        RefGenomeVersion summaryGenomeVersion = gwasSumFileOption.refG;

        Map<Chromosome, IntIntervalTree<?>> excludedRegions = gwasSumFileOption.excludedRegions;
        boolean excludeVariants = excludedRegions != null && !excludedRegions.isEmpty();
        String missingValueLabel = gwasSumFileOption.missingLabel;
        double genomicControl = gwasSumFileOption.genomicControl;
        boolean useGeneratedGC;
        boolean useCustomizedGC;
        final DoubleArrayList chiSquareList = new DoubleArrayList();

        if (!Double.isNaN(genomicControl) && genomicControl == -1) {
            useCustomizedGC = false;
            useGeneratedGC = true;
        } else {
            useGeneratedGC = false;
            useCustomizedGC = !Double.isNaN(genomicControl);
        }
        try {
            final LiftOver liftOver = summaryGenomeVersion.to(GlobalAnnotationGenomeVersion.refGenomeVersion);
            final String orgChrom = groupName + "@" + summaryGenomeVersion + "_CHROM";
            final String orgPos = groupName + "@" + summaryGenomeVersion + "_POS";
            FieldGroupMeta outputFields = new FieldGroupMeta(groupName).addField(liftOver == LiftOver.ITSELF ? null : FieldMeta.of(orgChrom, FieldType.chromosome)).addField(liftOver == LiftOver.ITSELF ? null : FieldMeta.of(orgPos, FieldType.varInt32)).addField("P", FieldType.float64);
            if (pbsColIndexes.length > 1) {
                outputFields.addField("Beta", FieldType.float64);
            }
            if (pbsColIndexes.length > 2) {
                outputFields.addField("SE", FieldType.float64);
            }
            outputFields.addFields(optionalFields);

            Variant.addPropertyKeys(outputFields);

            String[] headStartLine = new String[1];
            boolean hasSign = TextSimilarity.hasSignLineHead(summaryFile, headStartLine);
            IHeaderParser headerParser;
            if (hasSign) {
                headerParser = IHeaderParser.BEGIN_WITH_1_NUMBER_SIGN;
            } else {
                headerParser = IHeaderParser.beginWith(headStartLine[0], false);
            }

            try (ProgressBar bar = new ProgressBar.Builder().setTextRenderer("Processed", "variants").start()) {
                Processor.addInput(new TextRecordInputOption(summaryFile).setSeparator(separator).setHeaderParser(headerParser)
                                //It seems setCompressionLevel(22) does not improve the compression ratio for the floats
                        ).setOutput(new GECCOutputOption(gwasSummaryGTB).addFields(outputFields))
                        .bridge(() -> new IBridge<TextRecord, Variant, GECCOutputOption>() {
                            @Override
                            public Variant bridge(long pointer, TextRecord record) throws IOException {
                                Chromosome chromosome = Chromosome.get(record.get(cp12ColIndexes[0]).toString());
                                if (chromosome == Chromosome.UNKNOWN) {
                                    return null;
                                }
                                int position;
                                String valStr;
                                try {
                                    valStr = String.valueOf(record.get(cp12ColIndexes[1])).trim();
                                    if (valStr.equals(missingValueLabel)) {
                                        return null;
                                    }
                                    position = Integer.parseInt(valStr);
                                } catch (Exception ex) {
                                    KggAppRuntime.GlobalLogger.error("{} at line: {}", ex, record);
                                    ex.printStackTrace();
                                    return null;
                                }

                                if (excludeVariants && excludedRegions.containsKey(chromosome)) {
                                    if (excludedRegions.get(chromosome).contains(position)) {
                                        return null;
                                    }
                                }


                                Coordinate coordinate = liftOver.convert(new Coordinate(chromosome, position));
                                if (coordinate == null) {
                                    return null;
                                }

                                Variant variant = new Variant(coordinate);
                                if (liftOver != LiftOver.ITSELF) {
                                    variant.setProperty(orgChrom, chromosome);
                                    variant.setProperty(orgPos, position);
                                }
                                double p = record.get(pbsColIndexes[0]).parseTextToDouble();
                                if (Double.isNaN(p)) {
                                    return null;
                                }
                                if (useCustomizedGC) {
                                    p = Summary.adjustPValueByGC(p, genomicControl);
                                } else if (useGeneratedGC) {
                                    chiSquareList.add(Summary.pValue2ChiSquare(p));
                                }
                                variant.setProperty(groupName + "@P", p);


                                String[] alleles = new String[2];

                                if (cp12ColIndexes.length > 2) {
                                    if (record.get(cp12ColIndexes[2]) == null) {
                                        alleles[1] = ".";
                                    } else {
                                        alleles[1] = record.get(cp12ColIndexes[2]).toString();
                                    }
                                } else {
                                    alleles[1] = ".";
                                }
                                if (cp12ColIndexes.length > 3) {
                                    if (record.get(cp12ColIndexes[3]) == null) {
                                        alleles[0] = ".";
                                    } else {
                                        alleles[0] = record.get(cp12ColIndexes[3]).toString();
                                    }
                                } else {
                                    alleles[0] = ".";
                                }
                                if (cp12ColIndexes.length > 2) {
                                    if (alleles[1].equals(alleles[0])) {
                                        alleles[1] = ".";
                                    }
                                    variant.addAlleles(alleles);
                                }

                                if (pbsColIndexes.length > 1) {
                                    if (record.get(pbsColIndexes[1]) == null) {
                                        variant.setProperty(groupName + "@Beta", Double.NaN);
                                    } else {
                                        valStr = String.valueOf(record.get(pbsColIndexes[1])).trim();
                                        if (valStr.equals(missingValueLabel)) {
                                            return null;
                                        }
                                        variant.setProperty(groupName + "@Beta", Double.parseDouble(valStr));
                                    }
                                }
                                if (pbsColIndexes.length > 2) {
                                    if (record.get(pbsColIndexes[2]) == null) {
                                        variant.setProperty(groupName + "@SE", Float.NaN);
                                    } else {
                                        valStr = String.valueOf(record.get(pbsColIndexes[2])).trim();
                                        if (valStr.equals(missingValueLabel)) {
                                            return null;
                                        }
                                        variant.setProperty(groupName + "@SE", Double.parseDouble(valStr));
                                    }
                                }

                                if (freqA1ColIndex != null && !freqA1ColIndex.isEmpty()) {
                                    if (record.get(freqA1ColIndex) == null) {
                                        variant.setProperty(groupName + "@A1F", Float.NaN);
                                    } else {
                                        variant.setProperty(groupName + "@A1F", record.get(freqA1ColIndex).parseTextToFloat());
                                    }
                                }
                                if (r2ColIndex != null && !r2ColIndex.isEmpty()) {
                                    if (record.get(r2ColIndex) == null) {
                                        variant.setProperty(groupName + "@R2", Float.NaN);
                                    } else {
                                        variant.setProperty(groupName + "@R2", record.get(r2ColIndex).parseTextToFloat());
                                    }
                                }

                                if (sampleSizeColIndex != null && sampleSizeColIndex.length > 0) {
                                    DoubleDList sampleSizes = DoubleDList.init();
                                    for (String sizeColIndex : sampleSizeColIndex) {
                                        if (record.get(sizeColIndex) == null) {
                                            sampleSizes.add(Double.NaN);
                                        } else {
                                            sampleSizes.add(record.get(sizeColIndex).parseTextToDouble());
                                        }
                                    }
                                    variant.setProperty(groupName + "@N", sampleSizes);
                                }
                                bar.step(1);
                                return variant;
                            }
                        }).submit(threadNum);
            }

            GECCSorter.sort(gwasSummaryGTB, threadNum);

            if (useGeneratedGC) {
                chiSquareList.sort();
                double median = Descriptive.quantile(chiSquareList, 0.5);
                StringBuilder tmpBuffer = new StringBuilder();
                tmpBuffer.append("The inflation factor(λ) is ");
                double gcFactor = median / 0.4549;
                tmpBuffer.append(String.format("%.4g", gcFactor));
                tmpBuffer.append("\n");
                ECCTable manager = new ECCTable(gwasSummaryGTB);

                Processor.addInput(new GECCInputOption(manager, false, true)).setOutput(new GECCOutputOption(gwasSummaryGTB)
                        .addFields(manager.getFields())
                        .addMetas(manager.getMetas())
                ).bridge(() -> {
                    return new IBridge<Variant, Variant, GECCOutputOption>() {
                        @Override
                        public Variant bridge(long pointer, Variant variant) throws IOException {
                            double p = variant.getProperty(groupName + "@P");
                            if (!Double.isNaN(p)) {
                                p = Summary.adjustPValueByGC(p, gcFactor);
                                variant.setProperty(groupName + "@P", p);
                            }
                            return variant;
                        }
                    };
                }).submit(threadNum);

                GECCSorter.sort(gwasSummaryGTB, threadNum);
            }


        } catch (Exception e) {
            throw new RuntimeException("Parsing failed in " + summaryFile.path(), e);
        }
    }

    private Map<String, Variant> readRSIDCoordMap(LiveFile summaryFile, ISeparator separator, String[] r12ColIndexes) throws IOException {
        DList<String> rsIDList = DList.init();
        TextRecord recordMap;

        TextRecordReader reader = TextRecordReader.setInput(summaryFile).setHeaderParser(IHeaderParser.FIRST_LINE).setSeparator(separator).instance();
        while ((recordMap = reader.read()) != null) {
            String rsID = recordMap.get(r12ColIndexes[0]).toString().toLowerCase();
            if (!rsID.startsWith("rs")) {
                KggAppRuntime.GlobalLogger.warn("The rsID does not start with rs at line: {}", recordMap);
            }
            rsIDList.add(rsID);
        }
        reader.close();

        if (rsIDList.isEmpty()) {
            return Collections.emptyMap();
        }

        Set<String> rsIDs = new HashSet<>(rsIDList);
        LiveFile pathToDatabase = Channel.get("dbsnp", "/dbsnp/dbSNP_158.hg38.gtb");
        if (pathToDatabase == null) {
            throw new RuntimeException("Could not find dbsnp database! Please set the path by -vad dbsnp path=/path/to/gtb/file \n");
        }

        Query query = new Query(new ECCInputOption(new ECCTable(pathToDatabase)), threadNum);
        DList<Variant> results = query.scan(
                record -> rsIDs.contains(record.get("ID").toString().toLowerCase()),
                (pointer, record) -> {
                    Chromosome chromosome = (Chromosome) record.get("CHROM");
                    if (chromosome.getIndex() > 23) {
                        return null;
                    }
                    String rsID = record.get("ID").toString().toLowerCase();
                    return new Variant(new Coordinate(chromosome, record.get("POS")))
                            .addAlleles((IndexableSet<String>) record.get("ALLELE"))
                            .setProperty("ID", rsID);
                },
                rsIDs.size());
        query.close();

        Map<String, Variant> rsIDCoordMap = new HashMap<>();
        for (Variant result : results) {
            if (result != null) {
                rsIDCoordMap.put(result.getProperty("ID").toString(), result);
            }
        }
        return rsIDCoordMap;
    }

    public void convertTSVSumFile2GTBWithRSID(GwasSumFileSetting gwasSumFileOption, File gwasSummaryGTB) {
        convertTSVSumFile2GTBWithRSID(gwasSumFileOption, gwasSummaryGTB, null);
    }

    public void convertTSVSumFile2GTBWithRSID(GwasSumFileSetting gwasSumFileOption, File gwasSummaryGTB, String primaryGroupName) {
        LiveFile summaryFile = gwasSumFileOption.tmpActiveInputFile;
        String groupName = primaryGroupName != null ? primaryGroupName : GwasGroupNameUtils.buildPrimaryGroupName(gwasSumFileOption);

        String[] r12ColIndexes = gwasSumFileOption.r12Cols;
        String[] pbsColIndexes = gwasSumFileOption.pbsCols;

        String freqA1ColIndex = gwasSumFileOption.freqA1Col;
        String[] sampleSizeColIndex = gwasSumFileOption.sampleSizeCols;
        ISeparator separator = gwasSumFileOption.separator;
        String missingValueLabel = ".";
        boolean useGeneratedGC;
        boolean useCustomizedGC;
        final DoubleArrayList chiSquareList = new DoubleArrayList();
        double genomicControl = gwasSumFileOption.genomicControl;
        if (!Double.isNaN(genomicControl) && genomicControl == -1) {
            useCustomizedGC = false;
            useGeneratedGC = true;
        } else {
            useGeneratedGC = false;
            useCustomizedGC = !Double.isNaN(genomicControl);
        }
        try {
            Map<String, Variant> rsIDCoordMap = readRSIDCoordMap(summaryFile, separator, r12ColIndexes);
            RefGenomeVersion summaryGenomeVersion = gwasSumFileOption.refG;
            FieldGroupMeta outputFields = new FieldGroupMeta(groupName).addField("RSID", FieldType.string).addField("P", FieldType.float64).addField("Beta", FieldType.float64).addField("SE", FieldType.float64).addField("N", FieldType.float64List).addField("A1F", FieldType.float32);
            Variant.addPropertyKeys(outputFields);
            Map<Chromosome, IntIntervalTree<?>> excludedRegions = gwasSumFileOption.excludedRegions;
            boolean excludeVariants = excludedRegions != null && !excludedRegions.isEmpty();
            Map<Chromosome, IntIntervalTree<?>> excludedRegionsHg38;
            if (excludeVariants) {
//                LiftOver liftOver = summaryGenomeVersion.to(GeneralIOOptions.globalRefGenomeVersion);
//                excludedRegionsHg38=new THashMap<>();
//                for (Map.Entry<Chromosome, IntIntervalTree<Void>> entry : excludedRegions.entrySet()) {
//                    Coordinate coordinate1 = new Coordinate(entry.getKey(), entry.getValue().getEndpoint().start());
//                    Coordinate coordinate2 = new Coordinate(entry.getKey(), entry.getValue().getEndpoint().end());
//                    CoordinateInterval coordinates = liftOver.convert(new CoordinateInterval(coordinate1, coordinate2));
//                    if (coordinates == null) {
//                        continue;
//                    }
//                    excludedRegionsHg38.put(entry.getKey(),coordinates.getPositionInterval(PositionType.ONE_BASED));
//                }
            }
            String[] headStartLine = new String[1];
            boolean hasSign = TextSimilarity.hasSignLineHead(summaryFile, headStartLine);
            IHeaderParser headerParser = IHeaderParser.FIRST_LINE;
            if (hasSign) {
                headerParser = IHeaderParser.BEGIN_WITH_1_NUMBER_SIGN;
            } else {
                headerParser = IHeaderParser.beginWith(headStartLine[0], false);
            }
            Processor.addInput(new TextRecordInputOption(summaryFile).setSeparator(separator).setHeaderParser(headerParser)
                            //It seems setCompressionLevel(22) does not improve the compression ratio for the floats
                    ).setOutput(new GECCOutputOption(gwasSummaryGTB).addFields(outputFields))
                    .bridge(() -> new IBridge<TextRecord, Variant, GECCOutputOption>() {
                        @Override
                        public Variant bridge(long pointer, TextRecord record) throws IOException {
                            String rsID = record.get(r12ColIndexes[0]).toString().toLowerCase();
                            if (!rsID.startsWith("rs")) {
                                // KggAppRuntime.GlobalLogger.warn("The rsID does not start with rs at line: {}", record);
                                return null;
                            }
                            Variant rec = rsIDCoordMap.get(rsID);
                            if (rec == null) {
                                return null;
                            }

                            Coordinate coordinate = rec.getCoordinate();
                            // Note the dbSNP.gtb is made for GRCh38
                            if (excludeVariants && excludedRegions.containsKey(coordinate.getChromosome())) {
                                if (excludedRegions.get(coordinate.getChromosome()).contains(coordinate.getPosition())) {
                                    return null;
                                }
                            }
                            Variant variant = new Variant(coordinate);
                            variant.setProperty(groupName + "@RSID", rsID);
                            double p = record.get(pbsColIndexes[0]).parseTextToDouble();
                            if (Double.isNaN(p)) {
                                return null;
                            }
                            if (useCustomizedGC) {
                                p = Summary.adjustPValueByGC(p, genomicControl);
                            } else if (useGeneratedGC) {
                                chiSquareList.add(Summary.pValue2ChiSquare(p));
                            }
                            variant.setProperty(groupName + "@P", p);
                            String[] alleles = new String[2];
                            IndexableSet<String> recAlleles = rec.getAlleles();
                            if (r12ColIndexes.length > 1) {
                                if (record.get(r12ColIndexes[1]) == null) {
                                    alleles[1] = recAlleles.valueOf(1);
                                } else {
                                    alleles[1] = record.get(r12ColIndexes[1]).toString();
                                }
                            } else {
                                alleles[1] = recAlleles.valueOf(1);
                            }
                            if (r12ColIndexes.length > 2) {
                                if (record.get(r12ColIndexes[2]) == null) {
                                    alleles[0] = recAlleles.valueOf(0);
                                } else {
                                    alleles[0] = record.get(r12ColIndexes[2]).toString();
                                }
                            } else {
                                alleles[0] = recAlleles.valueOf(0);
                            }
                            if (r12ColIndexes.length > 2) {
                                variant.addAlleles(alleles);
                            }

                            if (pbsColIndexes.length > 1) {
                                if (record.get(pbsColIndexes[1]) == null) {
                                    variant.setProperty(groupName + "@Beta", Double.NaN);
                                } else {
                                    variant.setProperty(groupName + "@Beta", record.get(pbsColIndexes[1]).parseTextToDouble());
                                }
                            }
                            if (pbsColIndexes.length > 2) {
                                if (record.get(pbsColIndexes[2]) == null) {
                                    variant.setProperty(groupName + "@SE", Float.NaN);
                                } else {
                                    variant.setProperty(groupName + "@SE", record.get(pbsColIndexes[2]).parseTextToDouble());
                                }
                            }

                            if (freqA1ColIndex != null && !freqA1ColIndex.isEmpty()) {
                                if (record.get(freqA1ColIndex) == null) {
                                    variant.setProperty(groupName + "@A1F", Float.NaN);
                                } else {
                                    variant.setProperty(groupName + "@A1F", record.get(freqA1ColIndex).parseTextToFloat());
                                }
                            }
                            if (sampleSizeColIndex != null && sampleSizeColIndex.length > 0) {
                                DoubleDList sampleSizes = DoubleDList.init();
                                for (String sizeColIndex : sampleSizeColIndex) {
                                    if (record.get(sizeColIndex) == null) {
                                        sampleSizes.add(Double.NaN);
                                    } else {
                                        sampleSizes.add(record.get(sizeColIndex).parseTextToDouble());
                                    }
                                }
                                variant.setProperty(groupName + "@N", sampleSizes);
                            }
                            return variant;

                        }
                    }).submit(threadNum);

            if (useGeneratedGC) {
                chiSquareList.sort();
                double median = Descriptive.quantile(chiSquareList, 0.5);
                StringBuilder tmpBuffer = new StringBuilder();
                tmpBuffer.append("The inflation factor(λ) is ");
                double gcFactor = median / 0.4549;
                tmpBuffer.append(String.format(".4f", gcFactor));
                tmpBuffer.append("\n");

                ECCTable manager = new ECCTable(gwasSummaryGTB);

                Processor.addInput(new GECCInputOption(manager)).setOutput(new GECCOutputOption(gwasSummaryGTB).addFields(manager.getFields()).addMetas(manager.getMetas())
                ).bridge(() -> new IBridge<Variant, Variant, GECCOutputOption>() {
                    @Override
                    public Variant bridge(long pointer, Variant variant) throws IOException {
                        double p = variant.getProperty(groupName + "@P");
                        if (!Double.isNaN(p)) {
                            p = Summary.adjustPValueByGC(p, gcFactor);
                            variant.setProperty(groupName + "@P", p);
                        }
                        return variant;
                    }
                }).submit(threadNum);

                GECCSorter.sort(gwasSummaryGTB, threadNum);
            }


        } catch (Exception e) {
            throw new RuntimeException("Parsing failed in " + summaryFile.path(), e);
        }
    }

    public void convertVCFSumFile2GTB(GwasSumFileSetting gwasSumFileOption, File gwasSummaryGTB) {
        convertVCFSumFile2GTB(gwasSumFileOption, gwasSummaryGTB, null);
    }

    public void convertVCFSumFile2GTB(GwasSumFileSetting gwasSumFileOption, File gwasSummaryGTB, String primaryGroupName) {
        LiveFile summaryFile = gwasSumFileOption.tmpActiveInputFile;
        String groupName = primaryGroupName != null ? primaryGroupName : GwasGroupNameUtils.buildPrimaryGroupName(gwasSumFileOption);

        String[] pbsStrCols = gwasSumFileOption.pbsCols;
        String freqA1StrCol = gwasSumFileOption.freqA1Col;
        String[] sampleSizeStrCols = gwasSumFileOption.sampleSizeCols;
        RefGenomeVersion summaryGenomeVersion = gwasSumFileOption.refG;

        Map<Chromosome, IntIntervalTree<?>> excludedRegions = gwasSumFileOption.excludedRegions;
        boolean excludeVariants = excludedRegions != null;

//        ##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">
//##FORMAT=<ID=ES,Number=A,Type=Float,Description="Effect size estimate relative to the alternative allele">
//##FORMAT=<ID=SE,Number=A,Type=Float,Description="Standard error of effect size estimate">
//##FORMAT=<ID=LP,Number=A,Type=Float,Description="-log10 p-value for effect estimate">
//##FORMAT=<ID=AF,Number=A,Type=Float,Description="Alternate allele frequency in the association study">
//##FORMAT=<ID=SS,Number=A,Type=Float,Description="Sample size used to estimate genetic effect">
//##FORMAT=<ID=EZ,Number=A,Type=Float,Description="Z-score provided if it was used to derive the EFFECT and SE fields">
//##FORMAT=<ID=SI,Number=A,Type=Float,Description="Accuracy score of summary data imputation">
//##FORMAT=<ID=NC,Number=A,Type=Float,Description="Number of cases used to estimate genetic effect">
//##FORMAT=<ID=ID,Number=1,Type=String,Description="Study variant identifier">
// #CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  ieu-b-5099
        //1       693731  rs12238997      A       G       .       PASS    AF=0.122        ES:SE:LP:AF:SS:SI:NC:ID -0.00529595:0.0155:0.135133:0.122:161405:0.567:67390:rs12238997
        //1       706368  rs963699400     A       G       .       PASS    AF=0.47 ES:SE:LP:AF:SS:SI:NC:ID 0.00280393:0.0146:0.0717578:0.47:161405:0.289:67390:rs963699400

        try {
            final LiftOver liftOver = summaryGenomeVersion.to(GlobalAnnotationGenomeVersion.refGenomeVersion);
            final String orgChrom = groupName + "@" + summaryGenomeVersion + "_CHROM";
            final String orgPos = groupName + "@" + summaryGenomeVersion + "_POS";
            FieldGroupMeta outputFields = new FieldGroupMeta(groupName).addField("P", FieldType.float64).addField("Beta", FieldType.float64).addField("SE", FieldType.float64).addField("N", FieldType.float64List).addField("A1F", FieldType.float32).addField(liftOver == LiftOver.ITSELF ? null : FieldMeta.of(orgChrom, FieldType.chromosome)).addField(liftOver == LiftOver.ITSELF ? null : FieldMeta.of(orgPos, FieldType.varInt32));
            Variant.addPropertyKeys(outputFields);

            Processor.addInput(new TextRecordInputOption(summaryFile))
                    .setOutput(new GECCOutputOption(gwasSummaryGTB)
                            .addFields(outputFields)
                            // addMeta("formatVersion", "4.2")
                            // addMeta("formatVersion", "")
                            // addMeta("formatVersion", null)
                            // ##formatVersion=4.2
                            // ##formatVersion=
                            // ##formatVersion
                            .addMeta(summaryGenomeVersion + "_CHROM", null))
                    .bridge(() -> new IBridge<TextRecord, Variant, GECCOutputOption>() {
                        Sequence sequence = null;

                        @Override
                        public void initialize(InputOption<TextRecord> input, GECCOutputOption output) throws IOException {
                            sequence = new Sequence();
                        }

                        @Override
                        public void release() throws IOException {
                            sequence = null;
                        }

                        @Override
                        public Variant bridge(long pointer, TextRecord record) throws IOException {
                            Chromosome chromosome = Chromosome.get(record.get("CHROM").toString());
                            if (chromosome == Chromosome.UNKNOWN) {
                                return null;
                            }

                            int position = record.get("POS").parseTextToInt();
                            if (excludeVariants && excludedRegions.containsKey(chromosome)) {
                                if (excludedRegions.get(chromosome).contains(position)) {
                                    return null;
                                }
                            }

                            Coordinate coordinate = liftOver.convert(new Coordinate(chromosome, position));
                            if (coordinate == null) {
                                return null;
                            }

                            DList<String> alleleList = DList.init();
                            alleleList.add(record.get("REF").toString());
                            for (Iterator<Bytes> it = record.get("ALT").split((byte) ','); it.hasNext(); ) {
                                Bytes bytes = it.next();
                                alleleList.add(bytes.toString());
                            }

                            Variant variant = new Variant(coordinate);
                            variant.addAlleles(alleleList);
                            if (liftOver != LiftOver.ITSELF) {
                                variant.setProperty(orgChrom, chromosome);
                                variant.setProperty(orgPos, position);
                            }

                            // ES:SE:LP:AF:SS:SI:NC:ID -0.00529595:0.0155:0.135133:0.122:161405:0.567:67390:rs12238997
                            sequence.init(record.get("FORMAT").toString(), record.get(9));
                            Individual individual = sequence.next();
//        ##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">
//##FORMAT=<ID=ES,Number=A,Type=Float,Description="Effect size estimate relative to the alternative allele">
//##FORMAT=<ID=SE,Number=A,Type=Float,Description="Standard error of effect size estimate">
//##FORMAT=<ID=LP,Number=A,Type=Float,Description="-log10 p-value for effect estimate">
//##FORMAT=<ID=AF,Number=A,Type=Float,Description="Alternate allele frequency in the association study">
//##FORMAT=<ID=SS,Number=A,Type=Float,Description="Sample size used to estimate genetic effect">
//##FORMAT=<ID=EZ,Number=A,Type=Float,Description="Z-score provided if it was used to derive the EFFECT and SE fields">
//##FORMAT=<ID=SI,Number=A,Type=Float,Description="Accuracy score of summary data imputation">
//##FORMAT=<ID=NC,Number=A,Type=Float,Description="Number of cases used to estimate genetic effect">
//##FORMAT=<ID=ID,Number=1,Type=String,Description="Study variant identifier">

                            Metric metric = individual.get(pbsStrCols[0]);
                            double p = metric == null ? Double.NaN : metric.asBytes().parseTextToDouble();
                            if (Double.isNaN(p)) {
                                return null;
                            } else {
                                p = Math.pow(10, -p);
                            }
                            variant.setProperty(groupName + "@P", p);

                            if (pbsStrCols.length > 1) {
                                metric = individual.get(pbsStrCols[1]);
                                if (metric == null) {
                                    variant.setProperty(groupName + "@Beta", Double.NaN);
                                } else {
                                    double beta = metric.asBytes().parseTextToDouble();
                                    if (Double.isNaN(beta)) {
                                        variant.setProperty(groupName + "@Beta", Double.NaN);
                                    } else {
                                        variant.setProperty(groupName + "@Beta", beta);
                                    }
                                }
                            }
                            if (pbsStrCols.length > 2) {
                                metric = individual.get(pbsStrCols[2]);
                                if (metric == null) variant.setProperty(groupName + "@SE", Double.NaN);
                                else {
                                    double se = metric.asBytes().parseTextToDouble();
                                    if (Double.isNaN(se)) {
                                        variant.setProperty(groupName + "@SE", Double.NaN);
                                    } else {
                                        variant.setProperty(groupName + "@SE", se);
                                    }
                                }
                            }


                            if (freqA1StrCol != null) {
                                metric = individual.get(freqA1StrCol);
                                if (metric == null) variant.setProperty(groupName + "@A1F", Float.NaN);
                                else {
                                    float freqA1 = metric.asBytes().parseTextToFloat();
                                    if (Float.isNaN(freqA1)) {
                                        variant.setProperty(groupName + "@A1F", Float.NaN);
                                    } else {
                                        variant.setProperty(groupName + "@A1F", freqA1);
                                    }
                                }
                            }

                            if (sampleSizeStrCols != null && sampleSizeStrCols.length > 0) {
                                DoubleDList sampleSizes = DoubleDList.init();
                                for (String sampleSizeStrCol : sampleSizeStrCols) {
                                    metric = individual.get(sampleSizeStrCol);
                                    if (metric == null) {
                                        sampleSizes.add(Double.NaN);
                                    } else {
                                        double sampleSize = metric.asBytes().parseTextToDouble();
                                        if (Double.isNaN(sampleSize)) {
                                            sampleSizes.add(Double.NaN);
                                        } else {
                                            sampleSizes.add(sampleSize);
                                        }
                                    }
                                }
                                variant.setProperty(groupName + "@N", sampleSizes);
                            } else {
                                variant.setProperty(groupName + "@N", DoubleDList.EMPTY());
                            }
                            return variant;
                        }
                    }).submit(threadNum);
            GECCSorter.sort(gwasSummaryGTB, threadNum);

//            final LiftOver liftOver = summaryGenomeVersion.to(GeneralIOOptions.globalRefGenomeVersion);
//            final FieldMeta originChromosomeField = liftOver == LiftOver.ITSELF ? null : FieldMeta.of("SOURCE", summaryGenomeVersion + "_CHROM", FieldType.chromosome);
//            final FieldMeta originPosField = liftOver == LiftOver.ITSELF ? null : FieldMeta.of("SOURCE", summaryGenomeVersion + "_POS", FieldType.varInt32);
//            final DList<IVariantController> variantControllerInstances = DList.init();

        } catch (Exception e) {
            throw new RuntimeException("Parsing failed in " + summaryFile.path(), e);
        }

    }

    public File convertGTBSumFile2GTB(GwasSumFileSetting gwasSumFileOption, File gwasSummaryGTB, DList<String> gwasGroupNameList) throws IOException {
        LiveFile summaryFile = gwasSumFileOption.tmpActiveInputFile;
        ECCTable oriGWASECCTable = new ECCTable(summaryFile);
        //These are the non-GWAS group names of KGGSum
        Set<String> conservedGroupNames = new HashSet<>(Arrays.asList("SOURCE", "GTY_SUM", "GeneFeature"));
        oriGWASECCTable.getFieldGroups().forEach(s -> {
            if (conservedGroupNames.contains(s.groupName())) return;
            gwasGroupNameList.add(s.groupName());
        });

        RefGenomeVersion summaryGenomeVersion = gwasSumFileOption.refG;

        Map<Chromosome, IntIntervalTree<?>> excludedRegions = gwasSumFileOption.excludedRegions;
        boolean excludeVariants = excludedRegions != null && !excludedRegions.isEmpty();

        try {
            //Assume the GTB file was generated according to the KGGSum pipeline in which the column names are this
            // Fields in FieldGroup (2 in total):
            //        GTB_COORDINATE: CHROM (chromosome), POS (varInt32), ALLELE (bytecodeIndexableSet)
            //        phenotype1.tsv.gz: P (float64), Beta (float64), SE (float64), N (float64Array), A1F (float32)
            boolean equalRef = summaryGenomeVersion.equals(GlobalAnnotationGenomeVersion.refGenomeVersion);
            if (excludeVariants || !equalRef) {
                GECCInputOption gtbInputOption = new GECCInputOption(new ECCTable(summaryFile), false, false);

                Processor.addInput(gtbInputOption)
                        .setOutput(new GECCOutputOption(gwasSummaryGTB)
                                .addMeta("ORIGINAL_CHROM", "<Type=chromosome,Description=\"Chromosome as to " + summaryGenomeVersion + ".\">")
                                .addMeta("ORIGINAL_POS", "<Type=varInt32,Description=\"Physical position on the chromosome as to " + summaryGenomeVersion + " (1-based coordinate).\">"))
                        .bridge(() -> new IBridge<Variant, Variant, GECCOutputOption>() {
                            @Override
                            public Variant bridge(long pointer, Variant variant) throws IOException {
                                final LiftOver liftOver = summaryGenomeVersion.to(GlobalAnnotationGenomeVersion.refGenomeVersion);

                                Chromosome chromosome = variant.getChromosome();
                                //exclude variants in non-standard chromosomes
//                                if (chromosome.getIndex() > 24) {
//                                    return null;
//                                }

                                if (excludeVariants && excludedRegions.containsKey(chromosome)) {
                                    if (excludedRegions.get(chromosome).contains(variant.getPosition())) return null;
                                }
                                if (liftOver != LiftOver.ITSELF) {
                                    variant = liftOver.convert(variant);
                                    if (variant == null) {
                                        return null;
                                    }
                                }

                                //exclude variants in non-standard chromosomes
//                                if (variant.getChromosome().getIndex() > 24) {
//                                    return null;
//                                }
                                return variant;
                            }
                        }).submit(threadNum);
                GECCSorter.sort(gwasSummaryGTB, threadNum);
                return gwasSummaryGTB;
            }

//            final LiftOver liftOver = summaryGenomeVersion.to(GeneralIOOptions.globalRefGenomeVersion);
//            final FieldMeta originChromosomeField = liftOver == LiftOver.ITSELF ? null : FieldMeta.of("SOURCE", summaryGenomeVersion + "_CHROM", FieldType.chromosome);
//            final FieldMeta originPosField = liftOver == LiftOver.ITSELF ? null : FieldMeta.of("SOURCE", summaryGenomeVersion + "_POS", FieldType.varInt32);
//            final DList<IVariantController> variantControllerInstances = DList.init();

        } catch (Exception e) {
            throw new RuntimeException("Parsing failed in " + summaryFile.path(), e);
        }
        return new File(summaryFile.path());
    }


    public void execute(Status status, Context context) throws Error, IOException {
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        File inputFile = context.cast("AnnotationBaseVariantFile");
        DList<String>[] groupNames0 = context.cast("GWASGroupNames");
        DList<String>[] groupNames = new DList[summaryFiles.size()];

        ECCTable inputManager = new ECCTable(inputFile);

        StringBuilder hashCodes = new StringBuilder();
        hashCodes.append(Utility.MD5File(inputFile));
        Annotator annotator = Annotator.setInput(new GECCInputOption(inputManager, false, true))
                .setOutput(new GECCOutputOption(outputAnnotFile).addFields(inputManager.getFields()).
                        addMetas(inputManager.getMetas()).addOptions(ECCOptionUtils.exclude(inputManager.getOptions(),
                                VariantPlugin.INDEXER.getName())));

        DList<String> pFields = DList.init();

        DList<LiveFile> inputFiles = DList.init();
        Set<String> conservedGroupNames = GwasGroupNameUtils.CONSERVED_GROUP_NAMES;

        int batchNum = 4;
        for (int metaIndex = 0; metaIndex < summaryFiles.size(); metaIndex++) {
            GwasSumFileSetting gwasSumFileOption = summaryFiles.get(metaIndex);
            inputFiles.clear();
            if (gwasSumFileOption.tmpActiveInputFile != null) {
                inputFiles.add(gwasSumFileOption.tmpActiveInputFile);
            } else {
                inputFiles.addAll(gwasSumFileOption.inputFiles);
            }
            groupNames[metaIndex] = DList.init();

            for (LiveFile summaryFile : inputFiles) {
                String outputGTBPath = outputAnnotFile.getParentFile() + File.separator + summaryFile.name();
                if (gwasSumFileOption.type != GenomicFileType.GECC) {
                    outputGTBPath += ".gecc";
                }
                gwasSumFileOption.tmpActiveInputFile = summaryFile;

                GwasGroupNamingResult namingResult = groupNaming.resolve(
                        metaIndexOverride >= 0 ? metaIndexOverride : metaIndex, gwasSumFileOption);
                if (groupNaming instanceof RegistryGwasGroupNaming && !allowDuplicateGWASNames && namingResult.hasDuplicates()) {
                    String message = "Duplicated group name " + namingResult.duplicateNames
                            + " for " + gwasSumFileOption.tmpActiveInputFile.path()
                            + " by '--sum-file'! You are suggested to rename the file before inputting to KGGSum.";
                    KggAppRuntime.GlobalLogger.error(message);
                    throw new RuntimeException(message);
                }
                DList<String> gwasGroupNameList = namingResult.resolvedNames;
                String primaryGroupName = namingResult.primaryName();

                TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(summaryFile), String.valueOf(gwasSumFileOption.uniqueCode()));
                Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);
                File gwasSummaryGTB;

                if (outputPathOpt.isEmpty()) {
                    gwasSummaryGTB = new File(outputGTBPath);
                    if (gwasSumFileOption.type == GenomicFileType.TEXT_RECORD) {
                        if (gwasSumFileOption.cp12Cols != null) {
                            convertTSVSumFile2GTB(gwasSumFileOption, gwasSummaryGTB, primaryGroupName);
                        } else if (gwasSumFileOption.r12Cols != null) {
                            convertTSVSumFile2GTBWithRSID(gwasSumFileOption, gwasSummaryGTB, primaryGroupName);
                        }
                    } else if (gwasSumFileOption.type == GenomicFileType.VCF) {
                        convertVCFSumFile2GTB(gwasSumFileOption, gwasSummaryGTB, primaryGroupName);
                    } else if (gwasSumFileOption.type == GenomicFileType.GECC) {
                        gwasSummaryGTB = convertGTBSumFile2GTB(gwasSumFileOption, gwasSummaryGTB, gwasGroupNameList);
                    } else {
                        throw new RuntimeException("Unsupported GWAS sum file type: " + gwasSumFileOption.type);
                    }
                    completeTaskResult.setOutputPath(gwasSummaryGTB.getCanonicalPath());
                    globalTaskTracker().recordTaskCompletion(completeTaskResult);
                } else {
                    gwasSummaryGTB = outputPathOpt.get();
                }

                hashCodes.append(Utility.MD5File(gwasSummaryGTB)).append(',');
                int betaType = gwasSumFileOption.betaType;
                float prevalence = gwasSumFileOption.prevalence;
                for (String groupNameTmp : gwasGroupNameList) {
                    groupNames[metaIndex].add(groupNameTmp);
                    pFields.add(groupNameTmp + "@P");
                }
                annotator.addDatabase(new GwasSumDatabase(new ECCTable(gwasSummaryGTB), gwasGroupNameList, betaType, prevalence, summaryFile.name(), conservedGroupNames));
            }
        }

        hashCodes.append(filterVariantWithAnyNA);
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), ITrack.digest(hashCodes.toString()), "Append2RootVariant");
        Optional<File> outputPathOpt = globalTaskTracker().checkTask(completeTaskResult);

        if (updatedVariantSet || outputPathOpt.isEmpty()) {
            annotator.submit(threadNum);

            ECCTable outputManager = new ECCTable(outputAnnotFile);
            GECCOutputOption filterOutput = new GECCOutputOption(outputAnnotFile)
                    .addFields(outputManager.getFields())
                    .addMetas(outputManager.getMetas())
                    .addOptions(ECCOptionUtils.exclude(outputManager.getOptions(), VariantPlugin.INDEXER.getName()));
            Annotator filterAnnotator = Annotator.setInput(new GECCInputOption(outputAnnotFile, false, true))
                    .setOutput(filterOutput);
            if (filterVariantWithAnyNA) {
                filterAnnotator.addDatabase(new SequentialDatabase<Variant>() {
                    @Override
                    public boolean annotate(DList<BoxRecord> resources, long pointer, Variant variant) {
                        for (String pField : pFields) {
                            Double value = variant.getProperty(pField);
                            if (value == null || Double.isNaN(value)) {
                                return false;
                            }
                        }
                        return true;
                    }
                });
            } else {
                filterAnnotator.addDatabase(new SequentialDatabase<Variant>() {
                    @Override
                    public boolean annotate(DList<BoxRecord> resources, long pointer, Variant variant) {
                        for (String pField : pFields) {
                            Double value = variant.getProperty(pField);
                            if (value != null && !Double.isNaN(value)) {
                                return true;
                            }
                        }
                        return false;
                    }
                });
            }
            filterAnnotator.submit(threadNum);
            GECCSorter.sort(outputAnnotFile, threadNum);

            ECCTable manager = new ECCTable(outputAnnotFile);
            KggAppRuntime.GlobalLogger.info("{} valid variants are appended with GWAS summary statistics for analysis", manager.numOfRecords());
            context.put("UpdatedBaseVariantSet", true);
            completeTaskResult.setOutputPath(outputAnnotFile.getCanonicalPath());
            globalTaskTracker().recordTaskCompletion(completeTaskResult);
        } else {
            outputAnnotFile = outputPathOpt.get();
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
        }
        if (groupNames0 != null) {
            DList<String>[] groupNames1 = new DList[groupNames0.length + summaryFiles.size()];
            System.arraycopy(groupNames0, 0, groupNames1, 0, groupNames0.length);
            System.arraycopy(groupNames, 0, groupNames1, groupNames0.length, groupNames.length);
            groupNames = groupNames1;
        }
        groupNaming.syncFromContext(groupNames);
        context.put("GWASGroupNames", groupNames);
        context.put("AnnotationBaseVariantFile", outputAnnotFile);
    }

    @Override
    public String toString() {
        return "process...";
    }

}
