package edu.sysu.pmglab.kggsv;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.codec.GenotypesBox;
import edu.sysu.pmglab.gecc.genome.genotype.container.Genotypes;

public class Test {
    public static void main(String[] args) {
        Genotypes genotypes = new Genotypes(1);
        GenotypesBox box = new GenotypesBox();
        Bytes encode = box.set(genotypes.set(0, Genotype.of(1, 1))).getAndEncode();
        IGenotypes string = FieldType.genotypes.decode(encode);
        System.out.println(string);
    }
}
