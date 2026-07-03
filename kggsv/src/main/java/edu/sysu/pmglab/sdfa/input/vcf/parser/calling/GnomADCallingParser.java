package edu.sysu.pmglab.sdfa.input.vcf.parser.calling;

import edu.sysu.pmglab.easytools.constant.VCFConstant;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.sdfa.genome.SV;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2025-08-26 09:56
 * @description
 */
public enum GnomADCallingParser  implements ICallingParser {
    INSTANCE;

    @Override
    public SV extractSV(Chromosome chromosome, int pos, Map<String, Bytes> info, Bytes alt) {
        int end = ICallingParser.parseToInt(info.get(VCFConstant.INFOKey.END));
        SVType type = SVType.getByName(info.get(VCFConstant.INFOKey.SVTYPE));
        if (type.isComplex()){
            Bytes chr2Bytes = info.get(VCFConstant.INFOKey.CHR2);
            Chromosome chr2 = chr2Bytes == null ? null : Chromosome.get(chr2Bytes.toString());
//            int pos2 = ICallingParser.parseToInt(info.get(VCFConstant.INFOKey.END));
            return new SV(
                    new StandardDecompositionSV(chromosome, type, pos, -1),
                    new StandardDecompositionSV(chr2, type, end, -1)
            ).sort();
        }
        int len = ICallingParser.parseToInt(info.get(VCFConstant.INFOKey.SVLEN));
        return new SV(
                new StandardDecompositionSV(chromosome, type, pos, end).setLength(len)
        );
    }
}
