package edu.sysu.pmglab.io.genomic;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.gecc.toolkit.vcf.VCFReader;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.GenomicFileType;

import java.io.IOException;
import java.util.Map;
import java.util.Objects;

public class VCFInput implements GenomicInput<LiveFile> {
    final DList<String> sources;
    final DList<LiveFile> typedSources;
    final RefGenomeVersion refGenomeVersion;
    final IndexableSet<String> individuals = new LinkedSet<>();
    final Map<Chromosome, IntIntervalTree<?>> includes;
    final Map<Chromosome, IntIntervalTree<?>> excludes;
    // .length == 1
    volatile ECCTable[] ecc;
    String commonFileName;

    public String getCommonFileName() {
        return commonFileName;
    }

    public VCFInput(DList<String> sources, RefGenomeVersion refGenomeVersion, Map<Chromosome, IntIntervalTree<?>> includes,
                    Map<Chromosome, IntIntervalTree<?>> excludes, String commonFileName) {
        this.sources = sources;
        this.includes = includes;
        this.excludes = excludes;
        this.typedSources = this.sources.map(s -> {
            try {
                return LiveFile.of(s);
            } catch (IOException e) {
                throw new RuntimeException(e);
            }
        }).asUnmodifiable();
        this.refGenomeVersion = refGenomeVersion;
        for (LiveFile input : this.typedSources) {
            try {
                VCFReader reader = VCFReader.setInput(input).instance();
                individuals.addAll(reader.getIndividuals());
                reader.close();
            } catch (IOException e) {
                throw new RuntimeException("Cannot parse individuals from VCF file '" + input + "'");
            }
        }
        this.commonFileName = Objects.requireNonNullElse(commonFileName, "VCFInput");
    }

    @Override
    public VCFInput setECCTables(ECCTable[] table) {
        this.ecc = table;
        return this;
    }

    @Override
    public LiveFile getSource(int index) {
        return this.typedSources.get(index);
    }

    @Override
    public DList<String> sourcePaths() {
        return this.sources;
    }

    @Override
    public DList<LiveFile> sources() {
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
        return GenomicFileType.VCF;
    }

    @Override
    public Map<Chromosome, IntIntervalTree<?>> getExcludedRegion() {
        return excludes;
    }

    @Override
    public Map<Chromosome, IntIntervalTree<?>> getIncludedRegion() {
        return includes;
    }

    @Override
    public String getUniqueCharacters() {
        StringBuilder sb = new StringBuilder();
        sb.append(individuals);
        sb.append("|");
        sb.append(refGenomeVersion.toString());
        for (LiveFile file : typedSources) {
            sb.append("|");
            sb.append(file.path());
            sb.append("|");
            sb.append(file.size());
            sb.append("|");
            sb.append(file.lastModified());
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
        for (LiveFile file : typedSources) {
            if (sb.length() > 0) {
                sb.append("|");
            }
            sb.append(file.path());
            sb.append("|");
            sb.append(file.size());
            sb.append("|");
            sb.append(file.lastModified());
        }
        return sb.toString();
    }

    @Override
    public boolean useCache() {
        return false;
    }
}
