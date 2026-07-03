package edu.sysu.pmglab.annotation;

import gnu.trove.map.hash.THashMap;

import java.util.Map;

/**
 * @author jianglin
 */

public enum CodonTable {
    INSTANCE;
     final  Map<String, Character> codonMap = new THashMap<>();

    CodonTable() {
        codonMap.put("TTT", 'F');
        codonMap.put("TTC", 'F');
        codonMap.put("TTA", 'L');
        codonMap.put("TTG", 'L');
        codonMap.put("CTT", 'L');
        codonMap.put("CTC", 'L');
        codonMap.put("CTA", 'L');
        codonMap.put("CTG", 'L');
        codonMap.put("ATT", 'I');
        codonMap.put("ATC", 'I');
        codonMap.put("ATA", 'I');
        codonMap.put("ATG", 'M');
        codonMap.put("GTT", 'V');
        codonMap.put("GTC", 'V');
        codonMap.put("GTA", 'V');
        codonMap.put("GTG", 'V');
        codonMap.put("TCT", 'S');
        codonMap.put("TCC", 'S');
        codonMap.put("TCA", 'S');
        codonMap.put("TCG", 'S');
        codonMap.put("CCT", 'P');
        codonMap.put("CCC", 'P');
        codonMap.put("CCA", 'P');
        codonMap.put("CCG", 'P');
        codonMap.put("ACT", 'T');
        codonMap.put("ACC", 'T');
        codonMap.put("ACA", 'T');
        codonMap.put("ACG", 'T');
        codonMap.put("GCT", 'A');
        codonMap.put("GCC", 'A');
        codonMap.put("GCA", 'A');
        codonMap.put("GCG", 'A');
        codonMap.put("TAT", 'Y');
        codonMap.put("TAC", 'Y');
        codonMap.put("TAA", '*');
        codonMap.put("TAG", '*');
        codonMap.put("CAT", 'H');
        codonMap.put("CAC", 'H');
        codonMap.put("CAA", 'Q');
        codonMap.put("CAG", 'Q');
        codonMap.put("AAT", 'N');
        codonMap.put("AAC", 'N');
        codonMap.put("AAA", 'K');
        codonMap.put("AAG", 'K');
        codonMap.put("GAT", 'D');
        codonMap.put("GAC", 'D');
        codonMap.put("GAA", 'E');
        codonMap.put("GAG", 'E');
        codonMap.put("TGT", 'C');
        codonMap.put("TGC", 'C');
        codonMap.put("TGA", '*');
        codonMap.put("TGG", 'W');
        codonMap.put("CGT", 'R');
        codonMap.put("CGC", 'R');
        codonMap.put("CGA", 'R');
        codonMap.put("CGG", 'R');
        codonMap.put("AGT", 'S');
        codonMap.put("AGC", 'S');
        codonMap.put("AGA", 'R');
        codonMap.put("AGG", 'R');
        codonMap.put("GGT", 'G');
        codonMap.put("GGC", 'G');
        codonMap.put("GGA", 'G');
        codonMap.put("GGG", 'G');
    }

}
