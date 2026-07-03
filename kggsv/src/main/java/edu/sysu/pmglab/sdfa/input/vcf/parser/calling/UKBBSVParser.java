package edu.sysu.pmglab.sdfa.input.vcf.parser.calling;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.sdfa.genome.SV;

import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2025-08-28 16:36
 * @description
 */
public enum UKBBSVParser implements ICallingParser {
    INSTANCE;

    @Override
    public SV extractSV(Chromosome chromosome, int pos, Map<String, Bytes> info, Bytes alt) {
        // TODO:
        return null;
    }
}
