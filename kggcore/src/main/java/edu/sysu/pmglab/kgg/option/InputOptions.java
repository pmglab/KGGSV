package  edu.sysu.pmglab.kgg.option;

import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.DynamicOption;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;

import edu.sysu.pmglab.io.InputPhenotypeFileSet;
import edu.sysu.pmglab.io.genomic.GenomicInput;
import edu.sysu.pmglab.io.genomic.GenomicInputConverter;
import edu.sysu.pmglab.kgg.setting.GlobalAnnotationGenomeVersion;
import edu.sysu.pmglab.kgg.setting.GwasSumFileSetting;

import java.io.File;


/**
 * 基因型、GWAS 摘要与表型等输入相关命令行选项。
 */
public class InputOptions {

    @DynamicOption(names = {"--input-gty-file", "-i", "--ref-gty-file", "-rgf"}, args = {"file", "type=AUTO", "refG=hg38", "include=", "exclude="}, required = true,
            repeated = true, converter = GenomicInputConverter.class, description = "Specify input genotype files and their formats.",
            documents = @DocItem(key = "Format", value = "--input-gty-file|--ref-gty-file <file> [type=AUTO/VCF/GECC/PLINK] [refG=hg18/hg19/hg38] [include=regions] [exclude=regions]"))
    public GenomicInput<?>[] inputGTYFiles;

    @DynamicOption(names = {"--sum-file", "-sf"}, args = {"file", "cp12Cols=", "pbsCols=", "r12Cols=", "freqA1Col=",
            "sampleSizeCols=", "r2Col=", "refG=hg38", "type=AUTO", "sep=", "betaType=", "prevalence=", "exclude=", "genomicControl=", "missingTag=."}, repeated = true, converter =  GwasSumFileSetting.Converter.class,
            description = "Specify GWAS summary statistics files and column mappings.",
            documents = @DocItem(key = "Format", value = "--sum-file <file> [cp12Cols=CHR,POS,...] [pbsCols=P,BETA,SE] [refG=hg18/hg19/hg38] [sep=] [sampleSizeCols=xxx] [betaType=1] [prevalence=0.01] [exclude=regions]"))
    public  GwasSumFileSetting[] gwasSumFileOptions;

    @Option(names = {"--annotation-genome-version"}, description = "Set the reference genome version for annotation and output variants.",
            documents = @DocItem(key = "Format", value = "--annotation-genome-version <hg18/hg19/hg38>"), group = "General settings")
    public RefGenomeVersion globalAnnotationGenomeVersion = RefGenomeVersion.hg38;

    @DynamicOption(names = {"--ped-file"}, args = {"file", "pheno=", "covar=", "composite=F", "missing=-9", "format=pfam"},
            required = false, converter = InputPhenotypeFileSet.Converter.class,
            description = "Specify pedigree file with phenotypes and covariates for analysis.",
            documents = @DocItem(key = "Format", value = "--ped-file <file> [pheno=columnName] [covar=columnNames] [composite=T/F|true/false] [missing=label] [format=pfam]"))
    public InputPhenotypeFileSet phenoFileSet = null;

    @Option(names = {"--input-bam-dir"}, description = "Directory containing per-sample BAM/CRAM files for SV regenotyping depth extraction (matched to sample IDs by prefix rules).",
            documents = @DocItem(key = "Format", value = "--input-bam-dir <dir>"), group = "General settings")
    public File inputBamDir = null;

    public InputOptions() {
        GlobalAnnotationGenomeVersion.setRefGenomeVersion(globalAnnotationGenomeVersion);
    }
}
