package edu.sysu.pmglab.annotation.database.gene;

import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.utils.Downloader;

import java.io.File;
import java.io.IOException;

public class MakeAll {

    /*
    # README

This repository provides functions to convert three types of reference genomes (refGene, GENCODE, and KnownGene) into a format compatible with KGGSeq.

**Reference Genomes**

1.	**refGene** and **GENCODE**: These formats require two input files:
     - **GTF File**: Contains records of all genes and transcripts.
   - Example: GRCh38_latest_genomic.gtf.gz, available from [RefGene](https://ftp.ncbi.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/)
     - **FNA File**: Contains genomic sequences.
   - Example: GRCh38_latest_genomic.fna.gz, available from [RefGene](https://ftp.ncbi.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/)

Alternatively, GTF files can be obtained from [GENCODE](https://www.gencodegenes.org/human/).

2. **KnownGene**: Unlike refGene and GENCODE, KnownGene data does not include a GTF file. Instead, the knownGene.txt file is used as the input. However, since this file does not contain gene names for each transcript, additional databases (such as GENCODE) are required to map and complete the gene names.
   In this repository, we use the gene mapping data from Ensembl’s [BioMart](https://asia.ensembl.org/info/data/biomart/index.html).
     */

    public static void main(String[] args) throws IOException, InterruptedException {
        String outputFolder = "./resources/gene/";
        // rna seq
        String rnsSeqFileName = outputFolder + "GRCh38_latest_genomic.fna.gz";
        File localRnsSeqFile = new File(rnsSeqFileName);
        if (!localRnsSeqFile.exists()) {
//            Downloader downloader = new Downloader(new HTTPFile(
//                    new URL("https://ftp.ncbi.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/GRCh38_latest_genomic.fna.gz"),
//                    null, 60), localRnsSeqFile);
            Downloader downloader = new Downloader(LiveFile.of("https://ftp.ncbi.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/GRCh38_latest_genomic.fna.gz"),
                     localRnsSeqFile);
            if (downloader.compareTime() != 0) {
                downloader.setThreads(2);
                downloader.download();
            }
        }

        // refGene
        String refseqGTFFileName = outputFolder + "GRCh38_latest_genomic.gtf.gz";
        File refseqGTFFile = new File(refseqGTFFileName);
        if (!refseqGTFFile.exists()) {
            Downloader downloader = new Downloader(LiveFile.of(
                    "https://ftp.ncbi.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/GRCh38_latest_genomic.gtf.gz"
            ), refseqGTFFile);
            if (downloader.compareTime() != 0) {
                downloader.setThreads(2);
                downloader.download();
            }

        }
        new RefSeq2KggSeqGeneProducer().setInputGTFFile(refseqGTFFileName)
                .setInputFNAFile(localRnsSeqFile)
                .setOutputDir(outputFolder)
                .submit("refGene_hg38_kggseq_v2.txt.gz");
        // GEncode
//        String gencodeGTFFileName = outputFolder + "gencode.v47.annotation.gtf.gz";
//        File gencodeGTFFile = new File(gencodeGTFFileName);
//        if (!gencodeGTFFile.exists()) {
//            Downloader downloader = new Downloader(LiveFile.of(
//                    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gtf.gz"
//            ), gencodeGTFFile);
//            if (downloader.compareTime() != 0) {
//                downloader.setThreads(10);
//                downloader.download();
//            }
//        }
//        new GEncode2KggSeqGeneProducer().setInputGTFFile(gencodeGTFFileName)
//                .setInputFNAFile(localRnsSeqFile)
//                .setOutputDir(outputFolder)
//                .submit("GEncode_hg38_kggseq_v2.txt.gz");
//        // known gene
//        String knowngeneFileName = outputFolder + "knownGene.txt.gz";
//        File knowngeneFile = new File(knowngeneFileName);
//        if (!knowngeneFile.exists()) {
//            // Note: too slowly
//            Downloader downloader = new Downloader(LiveFile.of(
//                    "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/knownGene.txt.gz"
//            ), knowngeneFile);
//            if (downloader.compareTime() != 0) {
//                downloader.setThreads(10);
//                downloader.download();
//            }
//        }
//        /* extra map file */
//        String extraGeneFile = outputFolder + "mart_export-3.txt";
//        new KnownGene2KggSeqGeneProducer().setInputKnownGeneFile(knowngeneFile)
//                .setExtraGeneFile(extraGeneFile)
//                .setInputFNAFile(localRnsSeqFile)
//                .setOutputDir(outputFolder)
//                .submit();
    }
}
