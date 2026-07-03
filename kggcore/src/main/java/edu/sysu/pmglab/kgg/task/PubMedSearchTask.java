package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.analysis.TNBRegressionResultSet;
import edu.sysu.pmglab.commandparser.OptionValues;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.internet.NCBIRetriever;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.setting.PubMedFieldsSetting;
import gnu.trove.map.hash.THashMap;

import java.io.File;
import java.io.IOException;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;


public class PubMedSearchTask implements ITask {
    final File outputFolder;
    final PubMedFieldsSetting pubmedMining;

    public PubMedSearchTask(File outputDir, boolean makeDir, PubMedFieldsSetting pubmedMining) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.outputFolder = outputDir;
        this.pubmedMining = pubmedMining;
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        ITrack track = context.getTracker();
        OptionValues options = context.cast(OptionValues.class);
        DList<File> inputFiles = context.cast("MutationCountRegressionTaskOutput");

        Boolean updatedGeneSet = context.cast("UpdatedBaseGeneSet");
        if (pubmedMining == null) {
            return;
        }
        String[] phenotypeTerms = pubmedMining.getKeywords();
        if (phenotypeTerms == null) {
            return;
        }


        boolean[] hasFailed = new boolean[]{false};
        // if (!this.outputFolder.exists() || !track.contains(digest(inputFile, weightedMutationScoreCountFields, options)))
        {
            KggAppRuntime.GlobalLogger.info("Retrieving papers co-mentioning the gene and phenotypes in PubMed database.");
            // File[] inputFiles = inputFile.listFiles((Function<File, Boolean>) file -> file.getName().endsWith(".regression.prioritized.genes.txt"));
            DList<TNBRegressionResultSet> resultSets = DList.init();
            for (File fileSource : inputFiles) {
                String fileName = fileSource.getName();
                fileName = fileName.substring(0, fileName.lastIndexOf("."));
                String outputPrefix = outputFolder + File.separator + fileName + ".pubmed.xls";
                File outputFile = new File(outputPrefix);
                //if(file.exists()) continue;;
                TNBRegressionResultSet resultSet = new TNBRegressionResultSet(fileSource, outputFile);
                resultSet.readData();
                resultSets.add(resultSet);
            }
            if (!resultSets.isEmpty()) {
                //field=  [All%20Fields] [tiab]
                String fieldType = pubmedMining.getField();
                fieldType = "[" + fieldType + "]";
                fieldType = fieldType.replaceAll("\\+", "%20");
                Map<String, String[]> genePubMedIDs = pubmedSearch(fieldType, resultSets, phenotypeTerms, hasFailed);
                //Map<String, String[]> genePubMedIDs = new THashMap<>();
                resultSets.sort((o1, o2) -> {
                    int rank = Double.compare(o1.MLFC, o2.MLFC);
                    if (Math.abs(o1.MLFC - o2.MLFC) < 0.03) {
                        rank = 0;
                    }
                    if (rank == 0) {
                        rank = o2.getGeneNumWithHitPaper() - o1.getGeneNumWithHitPaper();
                    }
                    if (rank == 0) {
                        rank = o2.getHitPaperNum() - o1.getHitPaperNum();
                    }
                    if (rank == 0) {
                        rank = o2.getSigGeneNum() - o1.getSigGeneNum();
                    }
                    return rank;
                });
                //only output the most relevant one
                // resultSets.get(0).appendOneColumn2TextFile("PubMedIDs", genePubMedIDs);
                resultSets.get(0).appendOneColumn2ExcelFile("PubMedIDs", genePubMedIDs);

                KggAppRuntime.GlobalLogger.info("The gene-prioritization results are saved in {}", resultSets.get(0).toString());
                for (int i = 1; i < resultSets.size(); i++) {
                    // resultSets.get(i).appendOneColumn2TextFile("PubMedIDs", genePubMedIDs);
                    resultSets.get(i).appendOneColumn2ExcelFile("PubMedIDs", genePubMedIDs);
//                    TNBRegressionResultSet resultSet = resultSets.get(i);
//                    LiveFile file = new LiveFile(resultSet.getResultFilePath());
//                    file.delete();
//                    int index = resultSet.getResultFilePath().lastIndexOf(".prioritizedGenes");
//                    String pngFile = resultSet.getResultFilePath().substring(0, index) + ".qq.pdf";
//                    file = new LiveFile(pngFile);
//                    file.delete();
                }
            }
            if (!hasFailed[0]) {

            }
        }

    }

    public Map<String, String[]> pubmedSearch(String fieldType, DList<TNBRegressionResultSet> resultSets, String[] phenotypeTerms, boolean[] hasFailed) throws Exception {
        DList<String> dl = DList.wrap(phenotypeTerms);
      /*
            dl.add("Amyotrophic lateral sclerosis");
            dl.add("motor neurone disease");
            dl.add("Lou Gehrig's disease");
             *
       */


        DList<String> filter = DList.init();
        filter.add("gene");
        filter.add("genes");
        filter.add("mRNA");
        filter.add("protein");
        filter.add("proteins");
        filter.add("transcription");
        filter.add("transcript");
        filter.add("transcripts");
        filter.add("expressed");
        filter.add("expression");
        filter.add("expressions");
        filter.add("locus");
        filter.add("loci");
        filter.add("SNP");

        DList<String> geneNames = DList.init();

        Set<String> allGenes = new HashSet<>();
        for (int i = 0; i < resultSets.size(); i++) {
            allGenes.addAll(resultSets.get(i).getSelectedGenes().keySet());
        }
        Map<String, String[]> genePubMedIDs = new THashMap<>();

        for (String gene : allGenes) {
            geneNames.clear();
            geneNames.add(gene);
            // String[] ids = NCBIRetriever.pubMedIDESearchInTitleAbstract(dl, geneNames, filter, 10);
            boolean[] succeeded = new boolean[]{true};
            String[] ids = NCBIRetriever.pubMedIDESearch(fieldType, dl, geneNames, filter, 3, succeeded);
            if (ids != null && ids.length > 0) {
                genePubMedIDs.put(gene.replaceAll(" ", ";"), ids);
            }
            if (!succeeded[0]) {
                hasFailed[0] = true;
            }

        }
        for (int i = 0; i < resultSets.size(); i++) {
            resultSets.get(i).countHitPaper(genePubMedIDs);
        }
        return genePubMedIDs;
    }

    public String digest(File inputFile, String[] weightedMutationScoreCountFields, OptionValues options) throws IOException {
        StringBuilder fileInfor = new StringBuilder();
        for (String weightedMutationScoreCountField : weightedMutationScoreCountFields) {
            String outputPrefix = outputFolder.toString() + File.separator + weightedMutationScoreCountField.substring(weightedMutationScoreCountField.lastIndexOf(":") + 1) + ".";
            File file = new File(outputPrefix + "prioritizedGenes.PubMed.txt");
            fileInfor.append(file.getCanonicalPath());
            fileInfor.append(file.length());
            fileInfor.append(file.lastModified());
        }
        String[] phenotypeTerms = options.value("--pubmed-mining");
        StringBuilder sb = new StringBuilder();

        sb.append(inputFile.getCanonicalPath()).append("|")
                .append(inputFile.length()).append("|")
                .append(inputFile.lastModified()).append("|")
                .append(fileInfor.toString()).append("|")
                .append(phenotypeTerms);

        return sb.toString();
    }
}
