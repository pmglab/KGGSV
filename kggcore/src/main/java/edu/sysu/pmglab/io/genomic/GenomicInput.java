package edu.sysu.pmglab.io.genomic;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCTableLoader;
import edu.sysu.pmglab.gecc.IndividualAccessor;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.io.GenomicFileType;

import java.util.Map;

public interface GenomicInput<T> extends IndividualAccessor {
    static void main(String[] args) {
        new ECCTableLoader();
    }

    default GenomicInput<T> setECCTable(ECCTable table) {
        return setECCTables(new ECCTable[]{table});
    }

    GenomicInput<T> setECCTables(ECCTable[] table);

    T getSource(int index);

    default int numOfSources() {
        return sourcePaths().size();
    }

    DList<String> sourcePaths();

    DList<T> sources();

    ECCTable[] getStandardECCTables();

    IndexableSet<String> getIndividuals();

    RefGenomeVersion refGenomeVersion();

    GenomicFileType type();

    Map<Chromosome, IntIntervalTree<?>> getExcludedRegion();

    Map<Chromosome, IntIntervalTree<?>> getIncludedRegion();

    String getUniqueCharacters();

    String getFileUniqueCharacters();

    /**
     * <input>.vcf.gz -> <input>.gecc
     * cache=true
     */
    boolean useCache();
}
