package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.container.list.DList;

/**
 * Result of resolving GWAS field-group names for one active summary file.
 */
public final class GwasGroupNamingResult {

    /** Names to attach in GECC / downstream analysis for this summary file. */
    public final DList<String> resolvedNames;
    /** Names that collide with names registered earlier in the pipeline. */
    public final DList<String> duplicateNames;

    public GwasGroupNamingResult(DList<String> resolvedNames, DList<String> duplicateNames) {
        this.resolvedNames = resolvedNames;
        this.duplicateNames = duplicateNames;
    }

    public boolean hasDuplicates() {
        return duplicateNames != null && !duplicateNames.isEmpty();
    }

    public String primaryName() {
        if (resolvedNames == null || resolvedNames.isEmpty()) {
            return null;
        }
        return resolvedNames.get(0);
    }
}
