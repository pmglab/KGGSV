package edu.sysu.pmglab.kggsv.setting.command;

import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.DynamicOption;
import edu.sysu.pmglab.kgg.setting.ToolOptionsSetting;

/**
 * @author Wenjie Peng
 * @create 2025-11-25 15:44
 * @description
 */
public class AlternativeToolGroup {
    @DynamicOption(names = {"--plink"},
            args = {"options", "path=./tools/plink2", "gtyFormat=PLINK_BED"},
            converter = ToolOptionsSetting.Converter.class,
            group = "Launch PLINK Options",
                    description = "Specify PLINK's options for follow-up analysis of output genotypes by plink\n" +
                            "By default this function is inactivated.",
                    documents = {
                            @DocItem(key = "Format", value = "--plink <plink options except for file path of input genotypes and output path>"),
                    }
    )
    public ToolOptionsSetting plinkOptionsSet;


    @DynamicOption(names = {"--plink2"},
            args = {"options", "path=./tools/plink2", "gtyFormat=PLINK_PGEN"},
            converter = ToolOptionsSetting.Converter.class,
            group = "Launch PLINK2 Options",
                    description = "Specify PLINK's options for follow-up analysis of output genotypes by plink\n" +
                            "By default this function is inactivated.",
                    documents = {
                            @DocItem(key = "Format", value = "--plink2 <plink options except for file path of input genotypes and output path>")
                    }
    )
    public ToolOptionsSetting plink2OptionsSet;
}
