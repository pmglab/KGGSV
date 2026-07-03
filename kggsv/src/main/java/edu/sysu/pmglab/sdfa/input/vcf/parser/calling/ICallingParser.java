package edu.sysu.pmglab.sdfa.input.vcf.parser.calling;

import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.sdfa.genome.SV;

import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2025-07-11 07:53
 * @description
 */
public interface ICallingParser {
    SV extractSV(Chromosome chromosome, int pos, Map<String, Bytes> info, Bytes alt);

    static ICallingParser getCallingParser(String callingType) {
        if (callingType == null) {
            return StandardCallingParser.INSTANCE;
        }
        switch (callingType) {
            case "CuteSV":
                return CuteSVParser.INSTANCE;
            case "Debreak":
                return DebreakParser.INSTANCE;
            case "Delly":
                return DellyParser.INSTANCE;
            case "NanoSV":
                return NanoSVParser.INSTANCE;
            case "NanoVar":
                return NanoVarParser.INSTANCE;
            case "Pbsv":
                return PbsvParser.INSTANCE;
            case "Sniffles":
                return SnifflesParser.INSTANCE;
            case "Svim":
                return SvimParser.INSTANCE;
            case "Svision":
                return SvisionParser.INSTANCE;
            case "gnomAD":
                return GnomADCallingParser.INSTANCE;
            case "ukbb":
                return UKBBSVParser.INSTANCE;
            case "standard":
                return StandardCallingParser.INSTANCE;
            default:
                LogBackOptions.getRootLogger().warn(callingType + " is not defined in the SDFA and we use the standard calling parser to parse VCF");
                return StandardCallingParser.INSTANCE;
        }
    }

    static int parseToInt(Bytes value) {
        if (value == null) {
            return -1;
        }
        try {
            return value.parseTextToInt();
        } catch (NumberFormatException e) {
            return -1;
        }
    }
}
