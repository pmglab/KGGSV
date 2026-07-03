package edu.sysu.pmglab.easytools.constant;

import edu.sysu.pmglab.bytecode.Bytes;

/**
 * @author Wenjie Peng
 * @create 2025-08-10 11:22
 * @description
 */
public final class VCFConstant {
    public static String ID = "ID";
    public static String POS = "POS";
    public static String REF = "REF";
    public static String ALT = "ALT";
    public static String CHR = "CHR";
    public static String QUAL = "QUAL";
    public static String INFO = "INFO";
    public static String FILTER = "FILTER";
    public static String FORMAT = "FORMAT";
    public static final Bytes VCF_HEADER = new Bytes(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    );

    public static class INFOKey {
        public static final String SVTYPE = "SVTYPE";
        public static final String SVTYPE2 = "SVTYPE2";
        public static final String SVLEN = "SVLEN";
        public static final String SVLEN2 = "SVLEN2";
        public static final String POS = "POS";
        public static final String POS2 = "POS2";
        public static final String END = "END";
        public static final String END2 = "END2";
        public static final String CHR = "CHR";
        public static final String CHR2 = "CHR2";
        public static final String BKPS = "BKPS";
        public static final String CSV = "CSV";
        public static final String[] INFO_KEY_LIST = new String[]{
                CHR, CHR2, POS, POS2, END, END2, SVTYPE, SVTYPE2, SVLEN, SVLEN2,
                BKPS, CSV
        };
    }
}
