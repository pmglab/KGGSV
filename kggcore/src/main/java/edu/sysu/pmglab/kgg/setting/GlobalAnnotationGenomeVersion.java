package edu.sysu.pmglab.kgg.setting;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;

public enum GlobalAnnotationGenomeVersion {
    INSTANCE;
    public static  RefGenomeVersion refGenomeVersion =RefGenomeVersion.hg38;

    public static void setRefGenomeVersion(RefGenomeVersion refGenomeVersion) {
        GlobalAnnotationGenomeVersion.refGenomeVersion = refGenomeVersion;
    }
}

