package edu.sysu.pmglab.sdfa.input.vcf.parser.calling;

import edu.sysu.pmglab.easytools.constant.VCFConstant;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.sdfa.genome.SV;
import edu.sysu.pmglab.sdfa.genome.SVCoordinate;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.genome.bnd.DetailedBND;

import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2025-07-11 07:53
 * @description
 */
public enum StandardCallingParser implements ICallingParser {
    INSTANCE;

    @Override
    public SV extractSV(Chromosome chromosome, int pos, Map<String, Bytes> info, Bytes alt) {
        int end = ICallingParser.parseToInt(info.get(VCFConstant.INFOKey.END));
        SVType type = SVType.getByName(info.get(VCFConstant.INFOKey.SVTYPE));
        if (type == null) {
            return new SV(new StandardDecompositionSV(new SVCoordinate(chromosome, pos, -1), SVType.BND.getIndex()));
        }

        Bytes otherChr = info.get(VCFConstant.INFOKey.CHR2);
        Chromosome otherChromosome = otherChr == null ? null : Chromosome.get(otherChr.toString());

        if (otherChromosome != null && type.spanChromosome()) {
            // contains multiple sdsvs
            StandardDecompositionSV var1 = new StandardDecompositionSV(
                    chromosome, type, pos, -1
            );
            DetailedBND detailedBND = type == SVType.BND ? DetailedBND.parse(alt) : null;

            Chromosome chr2 = Chromosome.get(
                    detailedBND == null ?
                            otherChromosome.toString() : detailedBND.getOtherBNDContig());
            end = detailedBND == null ? end : detailedBND.getOtherBNDPosition();
            StandardDecompositionSV var2 = new StandardDecompositionSV(
                    chr2 == null ? chromosome : chr2,
                    type, end, -1
            );
            return new SV(var1, var2).sort();
        } else {
            // only one sdsv
            int length = ICallingParser.parseToInt(info.get(VCFConstant.INFOKey.SVLEN));
            StandardDecompositionSV var = new StandardDecompositionSV(
                    chromosome, type, pos, end
            ).setLength(Math.abs(length));
            return new SV(var).sort();
        }
    }


}
