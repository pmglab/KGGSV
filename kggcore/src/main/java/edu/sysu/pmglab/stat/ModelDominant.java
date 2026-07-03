package edu.sysu.pmglab.stat;

import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;

public class ModelDominant extends AbstractAssociationTest {

    //    private final FisherExact FisherExact = new FisherExact(maxSize);
    //                   Ref_Ref   Alt_Alt+Ref_Alt
    //      case          case1        case2
    //      control       control1     control2
    @Override
    public void fillTable(int AACase, int AaCase, int aaCase, int AAControl, int AaControl, int aaControl) {
        table = new int[2][2];
        table[0][0] = AACase;
        table[0][1] = AaCase + aaCase;
        table[1][0] = AAControl;
        table[1][1] = AaControl + aaControl;
    }


    @Override
    public void fillTable(IGenotypes caseGenotypes, IGenotypes controlGenotypes) {
        table = new int[2][2];
        int ac;
        for (Genotype genotype : caseGenotypes) {
            ac = genotype.getAC();
            if (ac == 2) {
                table[0][1]++;
            } else {
                table[0][0]++;
            }
        }
        for (Genotype genotype : controlGenotypes) {
            ac = genotype.getAC();
            if (ac == 2) {
                table[1][1]++;
            } else {
                table[1][0]++;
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
            FisherExact fisherExact = new FisherExact(maxSize);
            pVal = fisherExact.getTwoTailedP(table[0][0], table[0][1], table[1][0], table[1][1]);
            orLowerUpper = fisherExact.getOddsRatioAnd95thConfidenceInterval(table[0][0], table[0][1], table[1][0], table[1][1]);
        } else {
            pVal = Double.NaN;
            orLowerUpper = new double[]{Double.NaN, Double.NaN, Double.NaN};
        }
    }


}
