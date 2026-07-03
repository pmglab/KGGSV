package edu.sysu.pmglab.kggsv.setting.command;

import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.DynamicOption;
import edu.sysu.pmglab.io.InputPhenotypeFileSet;

/**
 * @author Wenjie Peng
 * @create 2025-11-25 15:46
 * @description
 */
public class PhenotypeInputGroup {
    // --ped-file file=xxx pheno=xxx  covar=xxx,xxxx,xxx composite=F
    @DynamicOption(names = {"--ped-file"},
            args = {"file", "pheno=", "covar=", "composite=F", "missing=-9", "train=", "validate="},
            converter = InputPhenotypeFileSet.Converter.class,
            group = "Phenotype Setting Options",
            description = "Specify the path of a pedigree file with phenotypes. The the column names in the pedigree file can be specified for major phenotype and co-variate phenotype(s).",
            documents = {
                    @DocItem(key = "Format", value = "--ped-file file [pheno=columnName] [covar=columnName2,columnName2,...] [composite=T/F|true/false] [missing=missingLabel]"),
                    @DocItem(key = "Default", value = "<path/to/file>")
            }
    )
    public InputPhenotypeFileSet phenotypeFileSet = null;
}
