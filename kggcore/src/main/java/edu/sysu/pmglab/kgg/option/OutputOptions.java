package edu.sysu.pmglab.kgg.option;

import edu.sysu.pmglab.RuntimeProperty;
import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.DynamicOption;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.io.GenomicFileType;
import edu.sysu.pmglab.kgg.setting.ToolOptionsSetting;

import java.io.File;

/**
 * 输出目录、输出格式与下游外部工具相关命令行选项。
 */
public class OutputOptions {

    @Option(names = {"--output", "-o"}, description = "Specify the output directory path.",
            documents = @DocItem(key = "Format", value = "--output <dir>"), group = "General settings")
    public File output = new File(RuntimeProperty.WORKSPACE_PATH, "kggsnv");

    @Option(names = {"--output-gty-format", "-ogf"}, description = "Specify the output format for genotype data.",
            documents = @DocItem(key = "Format", value = "--output-gty-format <format>"), group = "General settings")
    public GenomicFileType outputGtyFormat = null;

    @DynamicOption(names = {"--plink"}, args = {"options", "path=./tools/plink2", "gtyFormat=PLINK_BED"}, converter = ToolOptionsSetting.Converter.class,
            description = "Specify PLINK options for follow-up analysis of output genotypes.",
            documents = @DocItem(key = "Format", value = "--plink <plink-options> [path=/path/to/plink] [gtyFormat=PLINK_BED]"))
    public ToolOptionsSetting plinkOptionsSet;

    @DynamicOption(names = {"--plink2"}, args = {"options", "path=./tools/plink2", "gtyFormat=PLINK_PGEN"}, converter = ToolOptionsSetting.Converter.class,
            description = "Specify PLINK2 options for follow-up analysis of output genotypes.",
            documents = @DocItem(key = "Format", value = "--plink2 <plink2-options> [path=/path/to/plink2] [gtyFormat=PLINK_PGEN]"))
    public ToolOptionsSetting plink2OptionsSet;

    @DynamicOption(names = {"--gcta"}, args = {"options", "path=./tools/gcta64", "gtyFormat=PLINK_BED"}, converter = ToolOptionsSetting.Converter.class,
            description = "Specify GCTA options for follow-up analysis of output genotypes.",
            documents = @DocItem(key = "Format", value = "--gcta <gcta-options> [path=/path/to/gcta] [gtyFormat=PLINK_BED]"))
    public ToolOptionsSetting gctaOptionsSet;
}
