package edu.sysu.pmglab.stat;

import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;

public enum GenotypeCounter {
    INSTANCE;

    /**
     * This class is not instantiable.
     */
    private GenotypeCounter() {
    }

    public static int[] countByAltIndex(IGenotypes gtys, int currentAltIndex, IntDList subIDMapper, IntDList subIDs) {
        int refAllele = 0;
        int altAllele = 0;
        int refHom = 0;
        int het = 0;
        int altHom = 0, index;
        int subNum = subIDMapper.size();
        for (int i = 0; i < subNum; i++) {
            index = subIDMapper.get(i);
            Genotype genotype = gtys.get(index);
            if (genotype.isHomozygous()) {
                if (genotype.left() == 0) {
                    refHom++;
                    refAllele += 2;
                } else if (genotype.left() == currentAltIndex) {
                    altHom++;
                    altAllele += 2;
                    subIDs.add(index);
                    subIDs.add(index);
                }
            } else {
                if (genotype.left() == currentAltIndex || genotype.right() == currentAltIndex) {
                    //it requires the heterozygous must contain at least one currentAltIndex
                    het++;
                }

                //note the alternative allele homozygous will count twice
                if (genotype.left() == 0) {
                    refAllele++;
                } else if (genotype.left() == currentAltIndex) {
                    altAllele++;
                    subIDs.add(index);
                }

                if (genotype.right() == 0) {
                    refAllele++;
                } else if (genotype.right() == currentAltIndex) {
                    altAllele++;
                    subIDs.add(index);
                }
            }
        }
        return new int[]{refAllele, altAllele, refHom, het, altHom};
    }

    public static int[] countByAltIndexByMAF(IGenotypes gtys, int currentAltIndex, IntDList subIDMapper, IntDList subIDs, boolean[] switchFlag) {
        int refAllele = 0;
        int altAllele = 0;
        int refHom = 0;
        int het = 0;
        int altHom = 0, index;
        IntDList refSubIds = IntDList.init();
        int subNum = subIDMapper.size();
        for (int i = 0; i < subNum; i++) {
            index = subIDMapper.get(i);
            Genotype genotype = gtys.get(index);
            if (genotype.isHomozygous()) {
                if (genotype.left() == 0) {
                    refHom++;
                    refAllele += 2;
                    refSubIds.add(index);
                    refSubIds.add(index);
                } else if (genotype.left() == currentAltIndex) {
                    altHom++;
                    altAllele += 2;
                    subIDs.add(index);
                    subIDs.add(index);
                }
            } else {
                if (genotype.left() == currentAltIndex || genotype.right() == currentAltIndex) {
                    //it requires the heterozygous must contain at least one currentAltIndex
                    het++;
                }

                //note the alternative allele homozygous will count twice
                if (genotype.left() == 0) {
                    refAllele++;
                    refSubIds.add(index);
                } else if (genotype.left() == currentAltIndex) {
                    altAllele++;
                    subIDs.add(index);
                }

                if (genotype.right() == 0) {
                    refAllele++;
                    refSubIds.add(index);
                } else if (genotype.right() == currentAltIndex) {
                    altAllele++;
                    subIDs.add(index);
                }
            }
        }

        int[] nums = new int[]{refAllele, altAllele, refHom, het, altHom};
//        return nums;
        if (refAllele > altAllele) {
            switchFlag[0] = false;
            return nums;
        } else {
            subIDs.clear();
            subIDs.addAll(refSubIds);
            switchFlag[0] = true;
            return new int[]{altAllele, refAllele, altHom, het, refHom};
        }
    }
}
