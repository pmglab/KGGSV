package edu.sysu.pmglab.easytools.annotation.resource;

import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.toolkit.conversion.VCF2SDF;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-08-27 10:34
 * @description
 */
public class GnomADConversion {
    public static void main(String[] args) throws IOException {
        String rawVCFPath = "/Users/wenjiepeng/Desktop/SDFA3.0/SV_resource/public_database/gnomAD/v4.1/gnomad.v4.1.sv.sites.vcf.gz";
        String outputPath = "/Users/wenjiepeng/Desktop/SDFA3.0/SV_resource/public_database/gnomAD/v4.1/gnomAD_all_info.sdf";
        new VCF2SDF(LiveFile.of(rawVCFPath))
                .setOutputFile(new File(outputPath))
//                .setInfoParser(SVSpecificINFOParser.instance("FREQ_HOMREF", "FREQ_HET", "FREQ_HOMALT"))
                .disableINFO(false)
                .setCallingParser("gnomAD")
                .convert();
    }
}
