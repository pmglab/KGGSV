package edu.sysu.pmglab.kggsv.setting.command;

import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.Option;

/**
 * @author Wenjie Peng
 * @create 2025-11-25 15:56
 * @description
 */
public class GeneMergeGroup {

    final String geneMergeGroupName = "Gene Merge Group";
    @Option(names = {"--gene-centered-merge", "-gcm"}, arity = -1,
            group = geneMergeGroupName,
                    description = "Use the pan-annotation to merge all the SVs from different individuals at the gene-centered level. " +
                            "A table where genes are in rows, samples are in columns, " +
                            "and each element represents the impact ratio of each functional region can be obtained.",
                    documents = {
                            @DocItem(key = "Format", value = "--gene-centered-merge")
                    }
    )
    public boolean geneLevelMerge = false;


    @Option(names = {"--max-load-transcript","--load-transcript"},
            group = geneMergeGroupName,
                    description = "Specify the maximum number of loaded transcripts within a batch in gene-level merge.",
                    documents = {
                            @DocItem(key = "Format", value = "--max-load-transcript <int>")
                    }
    )
    public int numOfLoadedRNA = 1000;
}
