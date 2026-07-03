package edu.sysu.pmglab.analysis;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.io.text.TextRecord;
import edu.sysu.pmglab.io.text.reader.IHeaderParser;
import edu.sysu.pmglab.io.text.reader.IMetadataParser;
import edu.sysu.pmglab.io.text.reader.Separator;
import edu.sysu.pmglab.io.text.reader.TextRecordReader;
import edu.sysu.pmglab.io.text.writer.IHeaderFormatter;
import edu.sysu.pmglab.io.text.writer.TextRecordWriter;
import edu.sysu.pmglab.io.ZebraExcelExporter;
import gnu.trove.map.hash.THashMap;
import jxl.write.WriteException;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.util.Map;

public class TNBRegressionResultSet {
    public double scoreBinCut;
    public double freqCut = Double.NaN;
    public int truncationPoint;

    public double MLFC;
    Map<String, double[]> selectedGenes;
    File inputFilePath;
    File outputFilePath;
    int sigGeneNum;
    int geneNumWithHitPaper;
    int hitPaperNum;

    public int getSigGeneNum() {
        return sigGeneNum;
    }

    public int getGeneNumWithHitPaper() {
        return geneNumWithHitPaper;
    }

    public int getHitPaperNum() {
        return hitPaperNum;
    }

    public String toString() {
        return outputFilePath + " (SignificantGeneNum: " + sigGeneNum + " GeneNumWithHitPaper: " + geneNumWithHitPaper + ")";
    }

    public String getInputFilePath() throws IOException {
        return inputFilePath.getCanonicalPath();
    }

    public void readData() throws Exception {
        BufferedReader reader = new BufferedReader(new FileReader(inputFilePath));
        String line, gene;
        String[] cells;
        String geneStr = "#ID", qValueStr = "FDRq";
        int qValueIndex = -1, geneIndex = -1;
        double q;
        int minGeneNum = 10, maxGeneNum = 20;
        double fdrCut = 0.1;
        selectedGenes = new THashMap<>();
        //System.out.println(resultFilePath.toString());
        while ((line = reader.readLine()) != null) {
            if (!line.startsWith("##")) {
                break;
            }
            cells = line.split("=");
            if (line.startsWith("##MLFC")) {
                this.MLFC = Double.parseDouble(cells[1]);
            } else if (line.startsWith("##scoreBinCut")) {
                this.scoreBinCut = Double.parseDouble(cells[1]);
            } else if (line.startsWith("##truncationPoint")) {
                this.truncationPoint = Integer.parseInt(cells[1]);
            }
        }

        String[] heads = line.split("\t");
        int sigNum = 0;
        for (int i = 0; i < heads.length; i++) {
            if (heads[i].equals(geneStr)) {
                geneIndex = i;
            } else if (heads[i].equals(qValueStr)) {
                qValueIndex = i;
            }
            if (geneIndex > -1 && qValueIndex > -1) {
                break;
            }
        }
        if (geneIndex < 0 || qValueIndex < 0) {
            if (geneIndex < 0) {
                throw new Exception("Unrecognized column of " + geneStr);
            } else {
                throw new Exception("Unrecognized column of " + qValueStr);
            }
        }
        int rank = 0;
        StringBuilder sb = new StringBuilder();
        while ((line = reader.readLine()) != null) {
            cells = line.split("\t");
            gene = cells[geneIndex];
            q = Double.parseDouble(cells[qValueIndex]);
            rank++;
            if (selectedGenes.size() > maxGeneNum) {
                break;
            }
            if (q < fdrCut) {
                if (gene.contains(";")) {
                    String[] genes = gene.split(";");

                    for (String geneName : genes) {
                        sb.append(geneName);
                        sb.append(" ");
                    }
                    selectedGenes.put(sb.substring(0, sb.length() - 1), new double[]{q, rank});
                    sb.delete(0, sb.length());
                } else {
                    selectedGenes.put(gene, new double[]{q, rank});
                }

                sigNum++;
            } else if (selectedGenes.size() < minGeneNum) {
                if (gene.contains(";")) {
                    String[] genes = gene.split(";");
                    for (String geneName : genes) {
                        sb.append(geneName);
                        sb.append(" ");
                    }
                    selectedGenes.put(sb.substring(0, sb.length() - 1), new double[]{q, rank});
                    sb.delete(0, sb.length());
                } else {
                    selectedGenes.put(gene, new double[]{q, rank});
                }
            }
        }
        this.sigGeneNum = sigNum;
        reader.close();
    }

    public void countHitPaper(Map<String, String[]> genePubMedIDMap) {
        geneNumWithHitPaper = 0;
        hitPaperNum = 0;
        int minHit = 1;
        for (Map.Entry<String, double[]> entry : selectedGenes.entrySet()) {
            String[] ids = genePubMedIDMap.get(entry.getKey());
            if (ids != null && ids.length > minHit) {
                geneNumWithHitPaper++;
                hitPaperNum += ids.length;
            }
        }


    }

    public TNBRegressionResultSet(File inputFilePath, File outputFilePath) {
        this.inputFilePath = inputFilePath;
        this.outputFilePath = outputFilePath;
    }

    public void setSelectedGenes(Map<String, double[]> selectedGenes) {
        this.selectedGenes = selectedGenes;
    }

    public Map<String, double[]> getSelectedGenes() {
        return this.selectedGenes;
    }

    public void setSigGeneNum(int sigGeneNum) {
        this.sigGeneNum = sigGeneNum;
    }

    public void appendOneColumn2TextFile(String colNames, Map<String, String[]> genePubMedIDMap) throws IOException {
        TextRecordReader reader = TextRecordReader.setInput(inputFilePath)
                .setHeaderParser(IHeaderParser.beginWith("ID", false))
                .setMetadataParser(IMetadataParser.BEGIN_WITH_1_NUMBER_SIGN)
                // chrom pos "xxx xxx"
                .setSeparator(Separator.TAB)
                //.setSeparator(separator)
                .instance();


        TextRecordWriter writer = TextRecordWriter.setOutput(outputFilePath)
                .setHeaderFormatter(IHeaderFormatter.DIRECTLY)
                .addFields(reader.getFields())
                .addField("PubMedIDs")
                .instance();

        TextRecord input;
        TextRecord output = writer.getRecord();
        int lastIndex = output.size() - 1;

        while ((input = reader.read()) != null) {
            for (int i = 0; i < input.size(); i++) {
                output.set(i, input.get(i));
            }

            String[] ids = genePubMedIDMap.get(output.get(0).toString());

            if (ids != null) {
                output.set(lastIndex, DList.wrap(ids).joinToString(","));
            } else {
                output.set(lastIndex, ".");
            }

            writer.write(output);
        }
        writer.close();
        reader.close();
    }

    public void appendOneColumn2ExcelFile(String colNames, Map<String, String[]> genePubMedIDMap) throws IOException, WriteException {
        TextRecordReader reader = TextRecordReader.setInput(inputFilePath)
                .setHeaderParser(IHeaderParser.beginWith("#ID", false))
                .setMetadataParser(IMetadataParser.BEGIN_WITH_2_NUMBER_SIGN)
                // chrom pos "xxx xxx"
                .setSeparator(Separator.TAB)
                //.setSeparator(separator)
                .instance();


        TextRecord input;
        DList<String[]> dataSheet = DList.init();
        IndexableSet<String> head = reader.getFields();
        int size = head.size();
        String[] cells = new String[size + 1];
        head.toArray(cells);
        cells[size] = "PubMedIDs";
        dataSheet.add(cells);

        while ((input = reader.read()) != null) {
            cells = new String[size + 1];
            for (int colIndex = 0; colIndex < size; colIndex++) {
                cells[colIndex] = input.get(colIndex).toString();
            }
            String[] ids = genePubMedIDMap.get(input.get(0).toString());

            if (ids != null) {
                cells[size] = DList.wrap(ids).joinToString(",");
            } else {
                cells[size] = ".";
            }
            dataSheet.add(cells);
        }
        reader.close();
        ZebraExcelExporter excelExporter=new ZebraExcelExporter();
        excelExporter.exportToExcel(dataSheet, outputFilePath, true);
    }


}
