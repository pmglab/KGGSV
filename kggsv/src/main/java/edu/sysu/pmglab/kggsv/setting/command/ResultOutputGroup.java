package edu.sysu.pmglab.kggsv.setting.command;

import edu.sysu.pmglab.RuntimeProperty;
import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.io.GenomicFileType;

import java.io.File;

/**
 * @author Wenjie Peng
 * @create 2025-11-25 15:58
 * @description
 */
public class ResultOutputGroup {

    final String outputGroup = "Output Group";

    @Option(names = {"--output", "-o"},
            group = outputGroup,
            description = "Specify the output folder path.",
            documents = {@DocItem(key = "Format", value = "--output <dir>"),
                    @DocItem(key = "Default", value = "./kggsv")})
    public File output = new File(RuntimeProperty.WORKSPACE_PATH, "kggsv");

    @Option(names = {"--output-gty-format", "-ogf"})
//    @OptionUsage(group = "General settings",
//            description = "Specify the output format for genotype data.",
//            item = @DocItem(key = "Default", value = "GTB"))
    public GenomicFileType outputGtyFormat = null;
}
