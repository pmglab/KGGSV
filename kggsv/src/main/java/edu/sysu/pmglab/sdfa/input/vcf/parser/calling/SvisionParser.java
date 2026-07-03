package edu.sysu.pmglab.sdfa.input.vcf.parser.calling;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.constant.VCFConstant;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.sdfa.genome.SV;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.util.Iterator;
import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2025-08-24 11:01
 * @description
 */
public enum SvisionParser implements ICallingParser {
    INSTANCE;

    @Override
    public SV extractSV(Chromosome chromosome, int pos, Map<String, Bytes> info, Bytes alt) {
        int len1 = ICallingParser.parseToInt(info.get(VCFConstant.INFOKey.SVLEN));
        int end1 = ICallingParser.parseToInt(info.get(VCFConstant.INFOKey.END));
        SVType type1 = SVType.getByName(info.get(VCFConstant.INFOKey.SVTYPE));
        if (!alt.toString().startsWith(VCFConstant.INFOKey.CSV)) {
            return new SV(
                    new StandardDecompositionSV(chromosome, type1, pos, end1).setLength(len1)
            );
        } else {
            DList<StandardDecompositionSV> svs = DList.init(4);
            Bytes csvInfo = info.get(VCFConstant.INFOKey.BKPS);
            Iterator<Bytes> iterator = csvInfo.split(Constant.COMMA);
            while (iterator.hasNext()) {
                Bytes subSVItem = iterator.next();
                Iterator<Bytes> var1 = subSVItem.split(Constant.COLON);
                SVType varType = SVType.getByName(var1.next());
                Bytes varCoordinate = iterator.next();
                Iterator<Bytes> coordinateItem = varCoordinate.split(Constant.MINUS);
                int varLen = coordinateItem.next().parseTextToInt();
                int varPos = coordinateItem.next().parseTextToInt();
                int varEnd = coordinateItem.next().parseTextToInt();
                svs.add(new StandardDecompositionSV(chromosome, varType, varPos, varEnd).setLength(varLen));
            }
            return new SV(svs.toArray(new StandardDecompositionSV[0])).sort();
        }
    }
}
