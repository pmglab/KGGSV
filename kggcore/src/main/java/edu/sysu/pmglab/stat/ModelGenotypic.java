package edu.sysu.pmglab.stat;

import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;

public class ModelGenotypic extends AbstractAssociationTest {
//    private static final ThreadLocal<FisherExact> fisherExactThreadLocal = ThreadLocal.withInitial(() -> new FisherExact(maxSize));
    //                   Ref_Ref       Ref_Alt     Alt_Alt
    //      case          case1        case2        case3
    //      control       control1     control2     case3
    @Override
    public void fillTable(int AACase, int AaCase, int aaCase, int AAControl, int AaControl, int aaControl) {
        table = new int[2][3];
        table[0][0] = AACase;
        table[0][1] = AaCase;
        table[0][2] = aaCase;
        table[1][0] = AAControl;
        table[1][1] = AaControl;
        table[1][2] = aaControl;
    }

    @Override
    public void fillTable(IGenotypes caseGenotypes, IGenotypes controlGenotypes) {
        table = new int[2][3];
        int ac;
        for (Genotype genotype : caseGenotypes) {
            ac = genotype.getAC();
            if (ac == 0) {
                table[0][0]++;
            } else if (ac == 1) {
                table[0][1]++;
            } else {
                table[0][2]++;
            }
        }
        for (Genotype genotype : controlGenotypes) {
            ac = genotype.getAC();
            if (ac == 0) {
                table[1][0]++;
            } else if (ac == 1) {
                table[1][1]++;
            } else {
                table[1][2]++;
            }
        }
    }

    @Override
    public void calculate() {
        boolean flag = true;
        int sum = 0;
        for (int[] ints : table) {
            for (int j = 0; j < table[0].length; j++) {
                sum += ints[j];
                if (ints[j] < minCell) {
                    pVal = Double.NaN;
                    flag = false;
                    break;
                }
            }
        }
        if (flag && sum < maxSize) {
            FisherExact FisherExact = new FisherExact(maxSize);
//            pVal = fisherExactThreadLocal.get().getTwoTailedP(table[0][0], table[0][1], table[1][0], table[1][1]);
            pVal = FisherExact.getTwoTailedP(table[0][1], table[1][1], table[0][2], table[1][2]);
            orLowerUpper = FisherExact.getOddsRatioAnd95thConfidenceInterval(table[0][1], table[1][1], table[0][2], table[1][2]);
        } else {
            pVal = Double.NaN;
            orLowerUpper = new double[]{Double.NaN, Double.NaN, Double.NaN};
        }
    }
}
