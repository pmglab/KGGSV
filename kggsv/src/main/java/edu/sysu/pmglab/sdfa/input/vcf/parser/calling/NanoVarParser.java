package edu.sysu.pmglab.sdfa.input.vcf.parser.calling;

import edu.sysu.pmglab.easytools.constant.VCFConstant;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.sdfa.genome.SV;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.genome.bnd.DetailedBND;
import edu.sysu.pmglab.sdfa.genome.bnd.JointBNDType;

import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2025-08-24 11:02
 * @description
 */
public enum NanoVarParser implements ICallingParser {
    INSTANCE;

    @Override
    public SV extractSV(Chromosome chromosome, int pos, Map<String, Bytes> info, Bytes alt) {
        Bytes len1Bytes = info.get(VCFConstant.INFOKey.SVLEN);
        int len1 = ICallingParser.parseToInt(len1Bytes);
        int end1 = ICallingParser.parseToInt(info.get(VCFConstant.INFOKey.END));
        SVType SVType1 = SVType.getByName(info.get(VCFConstant.INFOKey.SVTYPE));
        if (SVType1.isComplex()) {
            if (len1 == -1) {
                len1 = ICallingParser.parseToInt(len1Bytes.subBytes(1));
            }
            DetailedBND altParser = DetailedBND.parse(alt);
            if (altParser instanceof JointBNDType) {
                int pos2 = altParser.getOtherBNDPosition();
                String chr2 = altParser.getOtherBNDContig();
                return new SV(
                        new StandardDecompositionSV(chromosome, SVType.BND, pos, -1),
                        new StandardDecompositionSV(chr2 == null ? chromosome : Chromosome.get(chr2), SVType.BND, pos2, -1)
                ).sort();
            }
            return new SV(
                    new StandardDecompositionSV(chromosome, SVType1, pos, end1).setLength(len1)
            );
        }
        return new SV(
                new StandardDecompositionSV(chromosome, SVType1, pos, end1).setLength(len1)
        );
    }
}