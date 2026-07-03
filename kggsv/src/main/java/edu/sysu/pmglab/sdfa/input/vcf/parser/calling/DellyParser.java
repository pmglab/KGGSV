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
 * @create 2025-08-24 11:03
 * @description
 */
public enum DellyParser implements ICallingParser {
    INSTANCE;

    @Override
    public SV extractSV(Chromosome chromosome, int pos, Map<String, Bytes> info, Bytes alt) {
        int len1 = ICallingParser.parseToInt(info.get(VCFConstant.INFOKey.SVLEN));
        int end1 = ICallingParser.parseToInt(info.get(VCFConstant.INFOKey.END));
        SVType type1 = SVType.getByName(info.get(VCFConstant.INFOKey.SVTYPE));
        if (!type1.isComplex()) {
            return new SV(
                    new StandardDecompositionSV(chromosome, type1, pos, end1).setLength(len1)
            );
        }
        int pos2 = ICallingParser.parseToInt(info.get(VCFConstant.INFOKey.POS2));
        Bytes chr2Bytes = info.get(VCFConstant.INFOKey.CHR2);
        Chromosome chr2 = chr2Bytes == null?chromosome:Chromosome.get(chr2Bytes.toString());
        return new SV(
                new StandardDecompositionSV(chromosome, type1, pos, end1),
                new StandardDecompositionSV(chr2, type1, pos2, -1)
        ).sort();
    }
}
