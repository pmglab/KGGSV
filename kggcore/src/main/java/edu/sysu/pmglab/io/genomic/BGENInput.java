package edu.sysu.pmglab.io.genomic;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.gecc.toolkit.bgen.BGENReader;
import edu.sysu.pmglab.io.GenomicFileType;

import java.util.Map;

public class BGENInput implements GenomicInput<String> {
    final DList<String> sources;
    final RefGenomeVersion refGenomeVersion;
    final IndexableSet<String> individuals = new LinkedSet<>();
    volatile ECCTable[] ecc;

    final Map<Chromosome, IntIntervalTree<?>> includes;
    final Map<Chromosome, IntIntervalTree<?>> excludes;

    public BGENInput(String[] sources, RefGenomeVersion refGenomeVersion, Map<Chromosome, IntIntervalTree<?>> includes, Map<Chromosome, IntIntervalTree<?>> excludes) {
        this.sources = DList.wrap(sources).asUnmodifiable();
        this.refGenomeVersion = refGenomeVersion;
        for (String input: this.sources) {
            try {
                BGENReader bgen = new BGENReader(input);
                individuals.addAll(bgen.getIndividuals());
                bgen.close();
            } catch (Exception | Error e) {
                throw new RuntimeException("Cannot parse '" + input + "' to oxford bgen file");
            }
        }
        this.includes = includes;
        this.excludes = excludes;
    }

    @Override
    public String getUniqueCharacters() {
        StringBuilder sb = new StringBuilder();
        sb.append(individuals);
        sb.append("|");
        sb.append(refGenomeVersion.toString());
        for (String path : sources) {
            sb.append("|");
            sb.append(path);
        }

        sb.append("|");
        sb.append(includes==null?".":includes.toString());

        sb.append("|");
        sb.append(excludes==null?".":excludes.toString());
        return sb.toString();
    }
    @Override
    public String getFileUniqueCharacters() {
        StringBuilder sb = new StringBuilder();
        for (String file : this.sources) {
            if (sb.length() > 0) {
                sb.append("|");
            }
            sb.append(file);
        }
        return sb.toString();
    }

    @Override
    public BGENInput setECCTables(ECCTable[] table) {
        this.ecc = table;
        return this;
    }

    @Override
    public String getSource(int index) {
        return this.sources.get(index);
    }

    @Override
    public DList<String> sourcePaths() {
        return this.sources;
    }

    @Override
    public DList<String> sources() {
        return this.sources;
    }

    @Override
    public ECCTable[] getStandardECCTables() {
        return this.ecc;
    }

    @Override
    public IndexableSet<String> getIndividuals() {
        return this.individuals.asUnmodifiable();
    }

    @Override
    public RefGenomeVersion refGenomeVersion() {
        return this.refGenomeVersion;
    }

    @Override
    public GenomicFileType type() {
        return GenomicFileType.OXFORD_BGEN;
    }

    @Override
    public Map<Chromosome, IntIntervalTree<?>> getExcludedRegion() {
        return this.excludes;
    }

    @Override
    public Map<Chromosome, IntIntervalTree<?>> getIncludedRegion() {
        return this.includes;
    }

    @Override
    public boolean useCache() {
        return false;
    }
}
