package edu.sysu.pmglab.io;

public enum GenomicFileType {
    TEXT_RECORD,
    MAF,
    /**
     * hardcall vcf
     */
    VCF,

    /**
     * dosage vcf
     */
    VCF_DOSAGE,

    GECC,
    ECC,
    ECC_PACK,
    GECC_PACK,
    OXFORD_BGEN,
    PLINK_BED,
    PLINK_PGEN;
}
