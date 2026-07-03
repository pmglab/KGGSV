package edu.sysu.pmglab.io.genomic;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.exception.InvalidFileFormatException;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.gecc.toolkit.plink.PLINKFile;
import edu.sysu.pmglab.gecc.toolkit.plink.PLINKType;
import edu.sysu.pmglab.io.GenomicFileType;

import java.io.IOException;
import java.util.Map;

public class PLINKInput implements GenomicInput<PLINKFile> {
    final DList<String> sources;
    final DList<PLINKFile> typedSources;
    final RefGenomeVersion refGenomeVersion;
    final PLINKType type;
    final IndexableSet<String> individuals = new LinkedSet<>();
    volatile ECCTable[] ecc;

    final Map<Chromosome, IntIntervalTree<?>> includes;
    final Map<Chromosome, IntIntervalTree<?>> excludes;

    public PLINKInput(String[] sources, PLINKType type, RefGenomeVersion refGenomeVersion, Map<Chromosome, IntIntervalTree<?>> includes, Map<Chromosome, IntIntervalTree<?>> excludes) {
        this.sources = DList.wrap(sources).asUnmodifiable();
        this.type = type == null ? PLINKType.BED : PLINKType.PGEN;
        this.typedSources = this.sources.map(s -> {
            try {
                return PLINKFile.load(s, type);
            } catch (IOException e) {
                throw new InvalidFileFormatException("Cannot cast '" + s + "' to " + type());
            }
        });
        this.refGenomeVersion = refGenomeVersion;
        for (PLINKFile input: this.typedSources) {
            individuals.addAll(input.getIndividuals().getUIDs());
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
        sb.append(includes == null ? "." : includes.toString());
        sb.append("|");
        sb.append(excludes == null ? "." : excludes.toString());
        return sb.toString();
    }
    @Override
    public String getFileUniqueCharacters() {
        StringBuilder sb = new StringBuilder();
        for (PLINKFile file : typedSources) {
            if (sb.length() > 0) {
                sb.append("|");
            }
            sb.append(file.toString());
        }
        return sb.toString();
    }

    @Override
    public PLINKInput setECCTables(ECCTable[] table) {
        this.ecc = table;
        return this;
    }

    @Override
    public PLINKFile getSource(int index) {
        return this.typedSources.get(index);
    }

    @Override
    public DList<String> sourcePaths() {
        return this.sources;
    }

    @Override
    public DList<PLINKFile> sources() {
        return typedSources;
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
        return type == PLINKType.BED ? GenomicFileType.PLINK_BED : GenomicFileType.PLINK_PGEN;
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
