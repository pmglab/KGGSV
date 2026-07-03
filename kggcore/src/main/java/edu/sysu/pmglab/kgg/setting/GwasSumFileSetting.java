package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.io.ConsecutiveSeparator;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.GenomicFileType;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.text.FormatPatternParser;
import edu.sysu.pmglab.io.text.reader.ISeparator;
import edu.sysu.pmglab.io.text.reader.Separator;
import gnu.trove.map.hash.THashMap;

import java.util.Arrays;
import java.util.Map;
import java.util.NoSuchElementException;

import static edu.sysu.pmglab.kgg.KggAppRuntime.GlobalLogger;

;


public class GwasSumFileSetting {
    /**
     * file object
     */
    public DList<LiveFile> inputFiles;
    public LiveFile tmpActiveInputFile;
    public String[] cp12Cols;
    public String[] pbsCols;
    public String freqA1Col = null;
    public String r2Col = null;
    public String[] r12Cols = null;
    public String[] sampleSizeCols;
    public ISeparator separator = Separator.UNIVERSAL;
    public double genomicControl = Double.NaN;
    public final RefGenomeVersion refG;
    public int betaType = 1;
    public float prevalence = Float.NaN;
    public String missingLabel = ".";
    public Map<Chromosome, IntIntervalTree<?>> excludedRegions = new THashMap<>();

    public GenomicFileType type;


    public GwasSumFileSetting(DList<LiveFile> inputFiles, GenomicFileType type, String[] r12Cols, String[] cp12Cols, String[] pbsCols, RefGenomeVersion refG,
                              String freqA1Col, String r2Col, String[] sampleSizeCols, String missingLabel, ISeparator separator, int betaType, float prevalence,
                              Map<Chromosome, IntIntervalTree<?>> excludedRegions, double genomicControl) {
        this.inputFiles = inputFiles;
        this.r12Cols = r12Cols;
        this.cp12Cols = cp12Cols;
        this.pbsCols = pbsCols;
        this.refG = refG;
        this.freqA1Col = freqA1Col;
        this.r2Col = r2Col;
        this.sampleSizeCols = sampleSizeCols;
        this.separator = separator;
        this.betaType = betaType;
        this.prevalence = prevalence;
        this.excludedRegions = excludedRegions;
        this.type = type;
        this.genomicControl = genomicControl;
        this.missingLabel = missingLabel;
    }

    public GwasSumFileSetting(DList<LiveFile> inputFiles, GenomicFileType type, String[] r12Cols, String[] pbsStrCols, RefGenomeVersion refG,
                              String freqA1StrCol, String r2Col, String[] sampleSizeStrCols, int betaType, float prevalence, Map<Chromosome, IntIntervalTree<?>> excludedRegions) {
        this.inputFiles = inputFiles;
        this.pbsCols = pbsStrCols;
        this.r12Cols = r12Cols;
        this.refG = refG;
        this.freqA1Col = freqA1StrCol;
        this.freqA1Col = freqA1Col;
        this.sampleSizeCols = sampleSizeStrCols;
        this.betaType = betaType;
        this.prevalence = prevalence;
        this.excludedRegions = excludedRegions;
        this.type = type;
    }


    public String uniqueCode() {
        StringBuilder sb = new StringBuilder();
        if (r12Cols != null) {
            for (String name : r12Cols) {
                sb.append(name);
                sb.append(",");
            }
        }
        if (cp12Cols != null) {
            for (String name : cp12Cols) {
                sb.append(name);
                sb.append(",");
            }
        }
        if (pbsCols != null) {
            for (String name : pbsCols) {
                sb.append(name);
                sb.append(",");
            }
        }


        if (sampleSizeCols != null) {
            for (String name : sampleSizeCols) {
                sb.append(name);
                sb.append(",");
            }
        }
        sb.append(r2Col);
        sb.append(",");
        sb.append(freqA1Col);
        sb.append(",");
        sb.append(separator.toString());
        sb.append(",");
        sb.append(refG.toString());
        sb.append(",");
        sb.append(betaType);
        sb.append(",");
        sb.append(prevalence);
        sb.append(",");
        sb.append(genomicControl);
        sb.append(",");
        sb.append(excludedRegions == null ? "." : excludedRegions.toString());
        for (LiveFile liveFile : inputFiles) {
            sb.append(liveFile.hashCode());
        }
        return ITrack.digest(sb.toString());

    }

    @Override
    public boolean equals(Object obj) {
        return inputFiles.equals(obj);
    }

    public static class Converter implements IDynamicConverter<GwasSumFileSetting> {
        @Override
        public GwasSumFileSetting convert(String name, ArgumentBinding options) {
            // --sum-file file=xxx cp12Cols=xxx sep=xxx type=auto freqA1Col=xxx sampleSizeCol=xxx refG=xxx betaType=x  prevalence=x exclude=chr6:23~3233,23345545,545554~444555545;,
            String filePath = options.get("file");
            String cp12ColsOption = options.get("cp12Cols");
            String r12ColsOption = options.get("r12Cols");
            String pbsColsOption = options.get("pbsCols");
            String sepOption = options.get("sep");
            String freqA1ColOption = options.get("freqA1Col");
            String r2ColOption = options.get("r2Col");
            String sampleSizeColOption = options.get("sampleSizeCols");
            String refGOption = options.get("refG").toLowerCase();
            String betaTypeOption = options.get("betaType");
            String prevalenceOption = options.get("prevalence");
            String excludeOption = options.get("exclude");
            String inputTypeOption = options.get("type").toUpperCase();
            String genomicControlOption = options.get("genomicControl");
            String missingLabelOption = options.get("missingTag");


            RefGenomeVersion refG;
            switch (refGOption) {
                case "hg18":
                    refG = RefGenomeVersion.hg18;
                    break;
                case "hg19":
                    refG = RefGenomeVersion.hg19;
                    break;
                case "hg38":
                    refG = RefGenomeVersion.hg38;
                    break;
                case "unknown":
                    //because the system uses hg38 by default, assigning hg38 means it will not do any coordinate conversion
                    refG = RefGenomeVersion.hg38;
                    break;
                default:
                    throw new ParameterException("Invalid parameter \"" + name + "\": cannot get reference genome from --sum-file " + filePath);
            }


            Map<Chromosome, IntIntervalTree<?>> excludedRegions = null;
            if (excludeOption != null && !excludeOption.trim().isEmpty()) {
                excludedRegions = new THashMap<>();
                Map<Chromosome, IntIntervalTree<?>> excludedRegionsBuilder = new THashMap<>();
                FormatPatternParser sep1 = new FormatPatternParser("{}:{}", "{}");
                for (String region : excludeOption.split(";")) {
                    if (!region.contains(":")) {
                        excludedRegions.put(Chromosome.get(region), new IntIntervalTree<Void>().add(1, Integer.MAX_VALUE, null));
                    } else {
                        DList<Bytes> results = sep1.split(region); // chr1:1,2,3,4,5~9

                        Chromosome chromosome = Chromosome.get(results.get(0).toString());
                        if (!excludedRegions.containsKey(chromosome)) {
                            excludedRegions.put(chromosome, new IntIntervalTree<>());
                        }

                        for (String posPair : results.get(1).toString().split(",")) {
                            if (posPair.contains("~") || posPair.contains("-")) {
                                excludedRegions.get(chromosome).add(FieldType.intInterval.parseText(posPair), null);
                            } else {
                                int pos = FieldType.varInt32.parseText(posPair);
                                excludedRegions.get(chromosome).add(pos, pos, null);
                            }
                        }
                    }
                }
                // chr6:23~3233,23345545,545554~444555545
            }

            int betaType = -1;
            if (betaTypeOption != null && !betaTypeOption.trim().isEmpty()) {
                betaType = Integer.parseInt(betaTypeOption);
                String message = "Specifies the type of effect sizes:\\n\" +\n" +
                        "                                \"0 means coefficients of linear regression for a quantitative phenotype beta;\\n\" +\n" +
                        "                                \"1 means coefficients of logistic regression or the logarithms of odds ratio for a qualitative phenotype;\\n\" +\n" +
                        "                                \"2 means the odds ratio for a binary phenotype\",\n" +
                        "                        format = \"--betaType <0/1/2> ";
                if (betaType < 0 || betaType > 2) {
                    throw new ParameterException(message);
                }
                if (pbsColsOption.toLowerCase().contains(",or") && betaType != 2) {
                    String msg = "It seems your betaType=" + betaType + " does not match the beta name! Please check it.";
                    GlobalLogger.warn(msg);
                }
            }

            DList<LiveFile> inputFiles = DList.init();
            Bytes line = OutputFileNameSet.collectFiles(filePath, inputFiles);
            final GenomicFileType type;
            if ("AUTO".equals(inputTypeOption)) {
                if (FileUtils.withExtension(filePath, "gtb")) {
                    type = GenomicFileType.GECC;
                } else if (FileUtils.withExtension(filePath, "vcf", "vcf.gz", "vcf.bgz")) {
                    type = GenomicFileType.VCF;
                } else {
                    type = GenomicFileType.TEXT_RECORD;
                    if (!cp12ColsOption.isEmpty() && !r12ColsOption.isEmpty()) {
                        try {
                            throw new Exception("Error: cp12Cols and r12Cols are mutually exclusive in the --sum-file option for " + filePath + ".");
                        } catch (Exception e) {
                            throw new RuntimeException(e);
                        }
                    } else if (cp12ColsOption.isEmpty() && r12ColsOption.isEmpty()) {
                        try {
                            throw new Exception("Error: cp12Cols or r12Cols should be specified in the --sum-file option for " + filePath + ".");
                        } catch (Exception e) {
                            throw new RuntimeException(e);
                        }
                    }
                }
            } else {
                try {
                    type = GenomicFileType.valueOf(inputTypeOption);
                } catch (NoSuchElementException e) {
                    throw new ParameterException("Invalid parameter \"" + name + "\": cannot get file type from " + inputTypeOption);
                }
            }
            GwasSumFileSetting fileMeta = null;
            float prevalence = Float.NaN;
            if (prevalenceOption != null && !prevalenceOption.trim().isEmpty()) {
                prevalence = Float.parseFloat(prevalenceOption);
            }
            String[] cp12Cols = cp12ColsOption.isEmpty() ? null : cp12ColsOption.split(",");
            String[] pbsCols = pbsColsOption.split(",");
            String[] r12Cols = r12ColsOption.isEmpty() ? null : r12ColsOption.split(",");

            if (pbsCols.length > 1) {
                if (!Float.isNaN(prevalence)) {
                    if (betaType == 0) {
                        String message = "The specified prevalence (" + prevalence + ") indicates that the input GWAS " + filePath + " is a binary trait. " +
                                "But the beta type 0 indicates that it is a quantitative trait!";
                        throw new ParameterException(message);
                    }
                } else {
                    if (betaType > 0) {
//                        String message = "The specified beta-type " + betaType + " indicates that the input GWAS " + filePath + " is a binary trait. "
//                                + " But no prevalence is specified!";
//                        throw new ParameterException(message);
                        prevalence = 0.01f;
                        String message = "The specified beta-type " + betaType + " indicates that the input GWAS " + filePath + " is a binary trait. "
                                + "The prevalence is set as " + prevalence + " by default, which may effect heritability estimate (if available).";
                        GlobalLogger.warn(message);
                    }
                }
            }

            if (type == GenomicFileType.VCF) {
                //define the columns by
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

                if (pbsColsOption.isEmpty()) {
                    pbsColsOption = "LP,ES,SE";
                    pbsCols = pbsColsOption.split(",");
                }


                if (sampleSizeColOption.isEmpty()) {
                    sampleSizeColOption = "NC,SS";
                }
                String[] sampleSizeCols = sampleSizeColOption.split(",");
                if (betaType > 0) {
                    if (sampleSizeCols.length == 1) {
                        throw new ParameterException("The GWAS summary data are for binary phenotype and the sample sizes of both groups are required for heritability estimate!");
                    }
                }
                if (freqA1ColOption.isEmpty()) {
                    freqA1ColOption = "AF";
                }

                fileMeta = new GwasSumFileSetting(inputFiles, type, null, pbsCols, refG,
                        freqA1ColOption, r2ColOption, sampleSizeCols, betaType, prevalence, excludedRegions);

            } else if (type == GenomicFileType.TEXT_RECORD || type == GenomicFileType.GECC) {
                //Separator separator = (sepOption == null || sepOption.trim().isEmpty()) ? Separator.UNIVERSAL : Separator.valueOf(sepOption);
                ISeparator separator = new ConsecutiveSeparator(sepOption);
                DList<Bytes> cells = separator.split(line);
                int size = cells.size();
                int[] cp12ColIndexes = null;
                if (type == GenomicFileType.TEXT_RECORD) {
                    if (cp12Cols != null) {
                        cp12ColIndexes = new int[cp12Cols.length];
                        Arrays.fill(cp12ColIndexes, -1);
                        for (int j = 0; j < cp12Cols.length; j++) {
                            for (int i = 0; i < size; i++) {
                                if (cells.get(i).toString().equals(cp12Cols[j])) {
                                    cp12ColIndexes[j] = i;
                                    break;
                                }
                            }
                            if (cp12ColIndexes[j] < 0) {
                                throw new ParameterException("The \"" + cp12Cols[j] + "\" does not exist in " + filePath + "!.\n" +
                                        "Re-specify the column names of chromosome, positions, effective (alternative, a1) allele, base (reference, a2) allele, " +
                                        "in the input GWAS summary file by option by --sum-file cp12Cols=.");
                            }
                        }
                    } else if (r12Cols != null) {
                        int[] r12ColIndexes = new int[r12Cols.length];
                        Arrays.fill(r12ColIndexes, -1);
                        for (int j = 0; j < r12Cols.length; j++) {
                            for (int i = 0; i < size; i++) {
                                if (cells.get(i).toString().equals(r12Cols[j])) {
                                    r12ColIndexes[j] = i;
                                    break;
                                }
                            }
                            if (r12ColIndexes[j] < 0) {
                                throw new ParameterException("The \"" + r12Cols[j] + "\" does not exist in " + filePath + "!.\n" +
                                        "Re-specify the column names of rsID, effective (alternative, a1) allele, base (reference, a2) allele, " +
                                        "in the input GWAS summary file by option by --sum-file r12Cols=.");
                            }
                        }
                    }
                }

                int[] pbsColIndexes = new int[pbsCols.length];
                Arrays.fill(pbsColIndexes, -1);
                for (int j = 0; j < pbsCols.length; j++) {
                    for (int i = 0; i < size; i++) {
                        if (cells.get(i).toString().equals(pbsCols[j])) {
                            pbsColIndexes[j] = i;
                            break;
                        }
                    }
                    if (pbsColIndexes[j] < 0) {
                        throw new ParameterException("The \"" + pbsCols[j] + "\" does not exist in " + filePath + "!.\n" +
                                "Re-specify the column names of p-values, effect size, standard errors of effect size, in the input GWAS summary file by --sum-file pbsCols=.");
                    }
                }

                int freqA1ColIndex = -1;
                if (freqA1ColOption != null && !freqA1ColOption.trim().isEmpty()) {
                    for (int i = 0; i < size; i++) {
                        if (cells.get(i).toString().equals(freqA1ColOption)) {
                            freqA1ColIndex = i;
                            break;
                        }
                    }
                    if (freqA1ColIndex < 0) {
                        throw new ParameterException("The \"" + freqA1ColOption + "\" does not exist in " + filePath + "!.");
                    }
                }

                String[] sampleSizeCols = null;
                int[] sampleSizeColIndexes = null;
                if (sampleSizeColOption != null && !sampleSizeColOption.trim().isEmpty()) {
                    sampleSizeCols = sampleSizeColOption.split(",");
                    sampleSizeColIndexes = new int[sampleSizeCols.length];
                    Arrays.fill(sampleSizeColIndexes, -1);
                    for (int j = 0; j < sampleSizeCols.length; j++) {
                        for (int i = 0; i < size; i++) {
                            if (cells.get(i).toString().equals(sampleSizeCols[j])) {
                                sampleSizeColIndexes[j] = i;
                                break;
                            }
                        }
                        if (sampleSizeColIndexes[j] < 0) {
                            throw new ParameterException("The \"" + sampleSizeCols[j] + "\" does not exist in " + filePath + "!.");
                        }
                    }
                    if (betaType > 0) {
                        if (sampleSizeCols.length == 1) {
                            //  throw new ParameterException("The GWAS summary data are for binary phenotype and the sample sizes of both groups are required for heritability estimate!");
                        }
                    }
                }
                double genomicControl = Double.NaN;
                if (genomicControlOption != null && !genomicControlOption.trim().isEmpty()) {
                    genomicControl = Double.parseDouble(genomicControlOption);
                }
                String missingTag = ".";
                if (!missingLabelOption.isEmpty()) {
                    missingTag = missingLabelOption;
                }
                fileMeta = new GwasSumFileSetting(inputFiles, type, r12Cols, cp12Cols, pbsCols, refG,
                        freqA1ColOption, r2ColOption, sampleSizeCols, missingTag, separator, betaType, prevalence, excludedRegions, genomicControl);
            }
            return fileMeta;
        }
    }
}
