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
 * @create 2025-08-24 11:00
 * @description
 */
public enum CuteSVParser implements ICallingParser {
    INSTANCE;

    @Override
    public SV extractSV(Chromosome chromosome, int pos, Map<String, Bytes> info, Bytes alt) {
        int len1 = ICallingParser.parseToInt(info.get(VCFConstant.INFOKey.SVLEN));
        int end1 =ICallingParser. parseToInt(info.get(VCFConstant.INFOKey.END));
        SVType type1 = SVType.getByName(info.get(VCFConstant.INFOKey.SVTYPE));
        if (!type1.isComplex()) {
            return new SV(new StandardDecompositionSV(chromosome, type1, pos, end1).setLength(len1));
        }
        Bytes pos2Bytes = info.get(VCFConstant.INFOKey.POS2);
        int pos2 = ICallingParser.parseToInt(pos2Bytes);
        Bytes len2Bytes = info.get(VCFConstant.INFOKey.SVLEN2);
        int len2 = ICallingParser.parseToInt(len2Bytes);
        Bytes end2Bytes = info.get(VCFConstant.INFOKey.END2);
        int end2 = ICallingParser.parseToInt(end2Bytes);
        if (type1.spanChromosome()) {
            Chromosome chromosome2;
            Bytes chr2Bytes = info.get(VCFConstant.INFOKey.CHR2);
            if (type1 == SVType.BND) {
                if (chr2Bytes == null) {
                    DetailedBND altParser = DetailedBND.parse(alt);
                    if (altParser instanceof JointBNDType) {
                        chromosome2 = Chromosome.get(altParser.getOtherBNDContig());
                        pos2 = altParser.getOtherBNDPosition();
                        return new SV(
                                new StandardDecompositionSV(chromosome, SVType.BND, pos, end1),
                                new StandardDecompositionSV(chromosome2, SVType.BND, pos2, end2)
                        ).sort();
                    }
                } else {
                    chromosome2 = chr2Bytes == null ? chromosome : Chromosome.get(chr2Bytes.toString());
                    if (end1 == -1 && pos2 == -1) {
                        return new SV(
                                new StandardDecompositionSV(chromosome, SVType.BND, pos, end1)
                        );
                    } else {
                        pos2 = pos2 == -1 ? end1 : pos2;
                        return new SV(
                                new StandardDecompositionSV(chromosome, type1, pos, -1),
                                new StandardDecompositionSV(chromosome2, type1, pos2, -1)
                        ).sort();
                    }
                }
            }
            chromosome2 = chr2Bytes == null ? chromosome : Chromosome.get(chr2Bytes.toString());
            return new SV(
                    new StandardDecompositionSV(chromosome, type1, pos, end1).setLength(len1),
                    new StandardDecompositionSV(chromosome2, type1, pos2, end2).setLength(len2)
            ).sort();
        }

        // isComplex
        Bytes type2Bytes = info.get(VCFConstant.INFOKey.SVTYPE2);
        SVType type2 = SVType.getByName(type2Bytes);
        if (type2 == SVType.UNKNOWN) {
            type2 = type1;
        }
        return new SV(
                new StandardDecompositionSV(chromosome, type1, pos, end1).setLength(len1),
                new StandardDecompositionSV(chromosome, type2, pos2, end2).setLength(len1)
        ).sort();
    }
}
