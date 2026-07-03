package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.io.GenomicFileType;
import edu.sysu.pmglab.io.livefile.LiveFile;

import java.io.IOException;
import java.util.Arrays;
import java.util.HashSet;
import java.util.Set;

/** Shared inference of GWAS field-group names from a summary file setting. */
public final class GwasGroupNameUtils {

    public static final Set<String> CONSERVED_GROUP_NAMES = new HashSet<>(
            Arrays.asList("SOURCE", "GTY_SUM", "GeneFeature"));

    private GwasGroupNameUtils() {
    }

    /**
     * Infer effective field-group names without cross-file de-duplication.
     * For GECC inputs, reads non-conserved field groups from the file.
     */
    public static DList<String> inferGroupNames(GwasSumFileSetting setting) throws IOException {
        LiveFile summaryFile = setting.tmpActiveInputFile;
        if (summaryFile == null) {
            throw new IllegalStateException("tmpActiveInputFile is not set on GwasSumFileSetting");
        }
        if (setting.type == GenomicFileType.GECC) {
            ECCTable table = new ECCTable(summaryFile);
            DList<String> groupNames = DList.init();
            for (String group : table.getFieldGroupNames()) {
                if (!CONSERVED_GROUP_NAMES.contains(group)) {
                    groupNames.add(group);
                }
            }
            return groupNames;
        }
        DList<String> groupNames = DList.init();
        groupNames.add(buildPrimaryGroupName(setting));
        return groupNames;
    }

    /** Primary group name for TSV/VCF summary files (may include {@code pbsCols} suffix). */
    public static String buildPrimaryGroupName(GwasSumFileSetting setting) {
        LiveFile summaryFile = setting.tmpActiveInputFile;
        StringBuilder nameBuilder = new StringBuilder(summaryFile.name());
        if (setting.pbsCols != null) {
            for (String subName : setting.pbsCols) {
                int iat = subName.indexOf('@');
                if (iat > 0) {
                    nameBuilder.append('_').append(subName, 0, iat);
                    break;
                }
            }
        }
        return nameBuilder.toString();
    }
}
