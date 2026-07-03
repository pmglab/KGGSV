package edu.sysu.pmglab.io.genomic;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCTableLoader;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.coordinate.RefGenomeVersion;
import edu.sysu.pmglab.io.GenomicFileType;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.packer.Packer;

import java.io.IOException;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

public class ECCPackInput implements GenomicInput<ECCTable> {
    final DList<String> sources;
    final DList<ECCTable> typedSources;
    final RefGenomeVersion refGenomeVersion;
    final IndexableSet<String> individuals = new LinkedSet<>();
    volatile ECCTable[] ecc;
    Map<Chromosome, IntIntervalTree<?>> includes;
    Map<Chromosome, IntIntervalTree<?>> excludes;

    public ECCPackInput(DList<String> sources, RefGenomeVersion refGenomeVersion, Map<Chromosome, IntIntervalTree<?>> includes, Map<Chromosome, IntIntervalTree<?>> excludes) {
        this.sources = sources;
        this.includes = includes;
        this.excludes = excludes;
        DList<ECCTable> allTables = DList.init();          // 创建空的 DList
        for (String s : sources) {
            try {
                Packer packer = new Packer();
                packer.unpack(LiveFile.of(s), LiveFile.of(s + ".pix"));
                for (int i = 0; i < packer.size(); i++) {
                    allTables.add(new ECCTable(packer.get(i)));
                }
            } catch (IOException e) {
                throw new RuntimeException(e);
            }
        }
        this.typedSources = allTables.asUnmodifiable();

        this.refGenomeVersion = refGenomeVersion;
        for (ECCTable input : this.typedSources) {
            individuals.addAll((IndexableSet<String>) input.getOption("INDIVIDUAL"));
        }

        this.ecc = new ECCTable[this.sources.size()];
        for (int i = 0; i < this.ecc.length; i++) {
            ECCTableLoader loader = new ECCTableLoader()
                    .addOption(ECCOptionItem.of("ECC_SOURCE_PATH", this.sources.get(i)))
                    .addOption(this.typedSources.get(i).getOptions().get("INDIVIDUAL"))
                    .addRecordsFrom(this.typedSources.get(i));
           ;
            this.ecc[i] = loader.build();
        }
    }


    @Override
    public ECCPackInput setECCTables(ECCTable[] table) {
        this.ecc = table;
        return this;
    }

    @Override
    public ECCTable getSource(int index) {
        return this.typedSources.get(index);
    }

    @Override
    public DList<String> sourcePaths() {
        return this.sources;
    }

    @Override
    public DList<ECCTable> sources() {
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
        return GenomicFileType.ECC;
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
    public boolean useCache() {
        return false;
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

        for (ECCTable file : typedSources) {
            sb.append("|");
            sb.append(file.toString());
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
        for (ECCTable file : typedSources) {
            if (!sb.isEmpty()) {
                sb.append("|");
            }
            sb.append(file.toString());
        }
        return sb.toString();
    }
}
