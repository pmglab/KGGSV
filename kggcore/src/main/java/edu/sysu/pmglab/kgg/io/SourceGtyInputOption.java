package edu.sysu.pmglab.kgg.io;

import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.gecc.VariantPlugin;

/**
 * Input options for reading genotypes from {@code SOURCE@FILE_ID} reference files.
 * Only loads CHROM, POS, ALLELE and GT to avoid decompressing unused columns.
 */
public final class SourceGtyInputOption {


    private SourceGtyInputOption() {
    }

    /**
     * Default for {@code new GECCInputOption(table)}-style access: load individuals, but only variant core columns.
     */
    public static GECCInputOption gecc(ECCTable table) {
        return gecc(table, true, false);
    }

    public static GECCInputOption gecc(ECCTable table, boolean compact, boolean ordered) {
        // ordered=true auto-adds every plugin field in GECCInputOption's constructor, which defeats selective IO.
        GECCInputOption option = new GECCInputOption(table, compact, false);
        return option.addFields(VariantPlugin.FIELDS);
    }

    public static ECCInputOption ecc(ECCTable table, boolean snapshot) {
        return new ECCInputOption(table, snapshot).addFields(VariantPlugin.FIELDS);
    }
}
