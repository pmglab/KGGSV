package edu.sysu.pmglab.io.genomic;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.text.reader.ISeparator;
import edu.sysu.pmglab.io.GenomicFileType;

import java.io.IOException;
import java.util.Collections;
import java.util.Map;

// FIXME, TODO
public class TextRecordInput implements GenomicInput<LiveFile> {
    final DList<String> sources;
    final ISeparator separator;
    final DList<LiveFile> typedSources;
    final RefGenomeVersion refGenomeVersion;
    volatile ECCTable[] ecc;

    public TextRecordInput(String[] sources, ISeparator separator, RefGenomeVersion refGenomeVersion) {
        this.sources = DList.wrap(sources).asUnmodifiable();
        this.typedSources = this.sources.map(s -> {
            try {
                return LiveFile.of(s);
            } catch (IOException e) {
                throw new RuntimeException(e);
            }
        }).asUnmodifiable();
        this.refGenomeVersion = refGenomeVersion;
        this.separator = separator;
    }
    @Override
    public String getUniqueCharacters() {
        StringBuilder sb = new StringBuilder();

        sb.append(refGenomeVersion.toString());
        for (String path : sources) {
            sb.append(path);
        }
        return sb.toString();
    }
    @Override
    public String getFileUniqueCharacters() {
        StringBuilder sb = new StringBuilder();
        for (LiveFile file : typedSources) {
            sb.append(file.path());
            sb.append(file.size());
            sb.append(file.lastModified());
        }
        return sb.toString();
    }

    @Override
    public GenomicInput<LiveFile> setECCTables(ECCTable[] table) {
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
        return IndexableSet.EMPTY();
    }

    @Override
    public RefGenomeVersion refGenomeVersion() {
        return this.refGenomeVersion;
    }

    @Override
    public GenomicFileType type() {
        return GenomicFileType.TEXT_RECORD;
    }

    @Override
    public Map<Chromosome, IntIntervalTree<?>> getExcludedRegion() {
        return Collections.emptyMap();
    }

    @Override
    public Map<Chromosome, IntIntervalTree<?>> getIncludedRegion() {
        return Collections.emptyMap();
    }

    @Override
    public boolean useCache() {
        return false;
    }
}
