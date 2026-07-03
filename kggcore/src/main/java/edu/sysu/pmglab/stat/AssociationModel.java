package edu.sysu.pmglab.stat;

import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;

interface AssociationMethodStrategy {
    void setGenotypes(IGenotypes caseGenotypes, IGenotypes controlGenotypes);

    void calculate();

    double getPValue();

    double[] getORLowerUpper();

    void setMaxSize(int maxSize);

    void setMinCell(int minCell);

    void fillTable(int AACase, int AaCase, int aaCase, int AAControl, int AaControl, int aaControl);
}

public class AssociationModel {
    private AssociationMethodStrategy strategy;
    public double pVal;
    public double[] orLowerUpper;

    public void setMethodStrategy(AssociationMethodStrategy strategy) {
        this.strategy = strategy;
    }

    public void execute(IGenotypes caseGenotypes, IGenotypes controlGenotypes, int maxSize, int minCell) {
        if (strategy != null) {
            strategy.setGenotypes(caseGenotypes, controlGenotypes);
            strategy.setMinCell(minCell);
            strategy.setMaxSize(maxSize);
            strategy.calculate();
            pVal = strategy.getPValue();
            orLowerUpper = strategy.getORLowerUpper();
        }
    }

    public void execute(int AA_case, int Aa_case, int aa_case,
                        int AA_control, int Aa_control, int aa_control,
                        int maxSize, int minCell) {
        if (strategy != null) {
            strategy.fillTable(AA_case, Aa_case, aa_case, AA_control, Aa_control, aa_control);
            strategy.setMinCell(minCell);
            strategy.setMaxSize(maxSize);
            strategy.calculate();
            pVal = strategy.getPValue();
            orLowerUpper = strategy.getORLowerUpper();
        }
    }
}

abstract class AbstractAssociationTest implements AssociationMethodStrategy {
    IGenotypes caseGenotypes;
    IGenotypes controlGenotypes;
    int[][] table;
    double pVal;
    double[] orLowerUpper; // [OR, ORLower, ORUpper]
    static int maxSize = 1000000;
    int minCell;

    public abstract void fillTable(IGenotypes caseGenotypes, IGenotypes controlGenotypes);

    @Override
    public void setGenotypes(IGenotypes caseGenotypes, IGenotypes controlGenotypes) {
        if (caseGenotypes == null || controlGenotypes == null) {
            throw new IllegalArgumentException("Genotypes data cannot be null.");
        }
        this.caseGenotypes = caseGenotypes;
        this.controlGenotypes = controlGenotypes;
        fillTable(caseGenotypes, controlGenotypes);
        if (table[0][0] + table[0][1] == 0 || table[1][0] + table[1][1] == 0) {
            throw new IllegalStateException("Invalid data: no valid entries in the table.");
        }
    }

    @Override
    public abstract void calculate();

    @Override
    public double getPValue() {
        return pVal;
    }

    @Override
    public void setMaxSize(int maxSize) {
        this.maxSize = maxSize;
    }

    @Override
    public void setMinCell(int minCell) {
        this.minCell = minCell;
    }

    @Override
    public double[] getORLowerUpper() {
        return orLowerUpper;
    }
}
