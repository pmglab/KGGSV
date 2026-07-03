package edu.sysu.pmglab.stat;

import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;

public class ModelAllelic extends AbstractAssociationTest {

//    private final FisherExact FisherExact = new FisherExact(maxSize);

    //                     Ref          Alt
    //      case          case1        case2
    //      control       control1     control2
    @Override
    public void fillTable(int AACase, int AaCase, int aaCase, int AAControl, int AaControl, int aaControl) {
        table = new int[2][2];
        table[0][0] = AACase + AACase + AaCase;
        table[0][1] = AaCase + aaCase + aaCase;
        table[1][0] = AAControl + AAControl + AaControl;
        table[1][1] = AaControl + aaControl + aaControl;
    }

    @Override
    public void fillTable(IGenotypes caseGenotypes, IGenotypes controlGenotypes) {
        int ac;
        for (Genotype genotype : caseGenotypes) {
            ac = genotype.getAC();
            if (ac == 0) {
                table[0][0] += 2;
            } else if (ac == 1) {
                table[0][1]++;
                table[1][1]++;
            } else if (ac == 2) {
                table[0][1] += 2;
            }
        }
        for (Genotype genotype : controlGenotypes) {
            ac = genotype.getAC();
            if (ac == 0) {
                table[1][0] += 2;
            } else if (ac == 1) {
                table[0][1]++;
                table[1][1]++;
            } else if (ac == 2) {
                table[1][1] += 2;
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
            FisherExact fe = new FisherExact(maxSize);
            pVal = fe.getTwoTailedP(table[0][0], table[0][1], table[1][0], table[1][1]);
//            pVal = fisherExactThreadLocal.get().getTwoTailedP(table[0][0], table[0][1], table[1][0], table[1][1]);
            orLowerUpper = FisherExact.getOddsRatioAnd95thConfidenceInterval(table[0][0], table[0][1], table[1][0], table[1][1]);
        } else {
            pVal = Double.NaN;
            orLowerUpper = new double[]{Double.NaN, Double.NaN, Double.NaN};
        }
    }
}
