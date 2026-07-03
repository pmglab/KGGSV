package edu.sysu.pmglab.easytools.annotation.genome;

import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.annotation.preprocess.GenomeSourceConvertor;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-10-05 20:35
 * @description
 */
public class test {
    public static void main(String[] args) throws IOException {
        GenomeSourceConvertor.KGGGenomeSourceConvertor.of(
                LiveFile.of("/Users/wenjiepeng/Desktop/SDFA3.0/annotation/annotation/resource/genome/kggseq_version.txt"),
                new File("/Users/wenjiepeng/Desktop/SDFA3.0/annotation/annotation/resource/genome/refGene/tmp")
        ).convert();
    }
}
