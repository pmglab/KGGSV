package edu.sysu.pmglab.sdfa.toolkit.conversion;

import edu.sysu.pmglab.gecc.toolkit.vcf.parser.info.INFOParser;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.genome.SV;
import edu.sysu.pmglab.sdfa.input.vcf.VCFReader;
import edu.sysu.pmglab.sdfa.SDFWriter;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-08-12 04:24
 * @description
 */
public class VCF2SDF {
    File outputFile;
    String callingParser;
    INFOParser infoParser;
    final LiveFile vcfFile;
    boolean disableINFO = true;
    boolean disableGTMetrics = true;

    public VCF2SDF(LiveFile vcfFile) {
        this.vcfFile = vcfFile;
    }

    public void convert() throws IOException {
        VCFReader vcfReader = VCFReader.setInput(vcfFile.path())
                .setInfoParser(infoParser)
                .setCallingParser(callingParser)
                .instance();
        SDFWriter sdfWriter = SDFWriter.setOutput(outputFile)
                .addIndividuals(vcfReader.getIndividuals())
                .disableINFO(disableINFO)
                .disableGTMetric(disableGTMetrics)
                .instance()
                .addMetas(vcfReader.getMeta());
        SV sv;
        while ((sv = vcfReader.read()) != null) {
            sdfWriter.write(sv.getStandardDecompositionSVList());
        }
        vcfReader.close();
        sdfWriter.close();
    }

    public VCF2SDF disableINFO(boolean disableINFO) {
        this.disableINFO = disableINFO;
        return this;
    }

    public VCF2SDF disableGTMetrics(boolean disableGTMetrics) {
        this.disableGTMetrics = disableGTMetrics;
        return this;
    }

    public VCF2SDF setOutputFile(File outputFile) {
        this.outputFile = outputFile;
        return this;
    }


    public VCF2SDF setCallingParser(String callingParser) {
        this.callingParser = callingParser;
        return this;
    }

    public VCF2SDF setInfoParser(INFOParser infoParser) {
        this.infoParser = infoParser;
        return this;
    }
}
