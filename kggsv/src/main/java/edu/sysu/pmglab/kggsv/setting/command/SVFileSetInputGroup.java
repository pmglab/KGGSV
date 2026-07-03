package edu.sysu.pmglab.kggsv.setting.command;

import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.DynamicOption;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.io.genomic.GenomicInput;
import edu.sysu.pmglab.io.genomic.GenomicInputConverter;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kggsv.io.InputType;
import edu.sysu.pmglab.kggsv.setting.SVFileOption;

import java.io.File;

/**
 * @author Wenjie Peng
 * @create 2025-11-25 15:22
 * @description
 */
public class SVFileSetInputGroup {
    final String svInputFileGroupName = "SV Input Options";
    // annotate --input file1 type1 --input file1 type2
    // annotate --input file1 --input file1 type2
    @DynamicOption(names = {"--input-sv-file", "-i"},
            args = {"file", "type=AUTO", "refG=hg38", "caller=standard"},
            repeated = true, converter = SVFileOption.SingFileConverter.class,
            group = svInputFileGroupName,
            description = "Set the absolute path of  input sv file (supporting .sdf, .vcf, .vcf.gz, .vcf.bgz, .zip, .pack). " +
                    "Note the zip file contains a set of .vcf.gz files by default.")
    public SVFileOption[] inputFromSVFiles;

    @DynamicOption(names = {"--input-sv-dir"},
            args = {"dir", "refG=hg38", "caller=standard"},
            converter = SVFileOption.DirConverter.class,
            group = svInputFileGroupName,
            description = "Set the input directory which contains multiple sv files. " +
                    "And the program will extract the files whose type is depicted in `--input-sv-file` as input sv file",
            documents = @DocItem(key = "Format", value = "--input-sv-dir <input_dir_path>")
    )
    public Void inputFromSVDir = null;

    @DynamicOption(names = {"--input-gty-file"}, args = {"file", "type=AUTO", "refG=hg38", "include=", "exclude="}, required = false,
            repeated = true, converter = GenomicInputConverter.class, description = "Specify input genotype files and their formats.",
            documents = @DocItem(key = "Format", value = "--input-gty-file <file> [type=AUTO/VCF/GTB/MAF] [refG=hg18/hg19/hg38] [include=regions] [exclude=regions]"))
    public GenomicInput<?>[] inputGTYFiles=null;

    @Option(names = {"--annotation-genome-version"},
            group = svInputFileGroupName,
            description = "Set the reference genome of annotated and output variants. \n" +
                    "It is hg38. Note: this can only be modified by developers.",
            documents = @DocItem(key = "Format", value = "--annotation-genome-version <hg38>")
    )
    public RefGenomeVersion globalAnnotationGenomeVersion = RefGenomeVersion.hg38;

    @Option(names = {"--input-bam-dir"},
            group = svInputFileGroupName,
            description = "Directory containing per-sample BAM/CRAM files for SV regenotyping depth extraction. " +
                    "Each file stem is matched to an SDF sample ID from the start: the first 6 characters must match exactly; " +
                    "when multiple files qualify, the one sharing the longest common prefix with the sample ID is chosen.",
            documents = @DocItem(key = "Format", value = "--input-bam-dir <dir>")
    )
    public File inputBamDir = null;

    public boolean inputOnePack() {
        SVFileOption instance = SVFileOption.getINSTANCE();
        return instance.inputFiles.size() == 1 && (instance.getType().equals(InputType.SDF_PACK));
    }

    public SVFileOption getInputFromSVFiles() {
        return SVFileOption.getINSTANCE();
    }

    public LiveFile getInputPackFile() {
        return SVFileOption.getINSTANCE().getInputFiles().get(0).getFile();
    }

}
