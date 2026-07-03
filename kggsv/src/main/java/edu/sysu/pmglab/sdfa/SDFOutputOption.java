package edu.sysu.pmglab.sdfa;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.meta.ECCMetas;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.meta.ECCOptions;
import edu.sysu.pmglab.ecc.toolkit.option.output.OutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.RecordConsumer;
import edu.sysu.pmglab.ecc.toolkit.option.output.target.OutputTarget;
import edu.sysu.pmglab.function.filter.Filter;
import edu.sysu.pmglab.sdfa.genome.SV;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.io.File;
import java.io.IOException;
import java.nio.file.FileSystemException;

/**
 * @author Wenjie Peng
 * @create 2025-07-14 07:47
 * @description
 */
public class SDFOutputOption implements OutputOption<StandardDecompositionSV> {
    boolean disableINFO = true;
    boolean disableGTMetrics = true;

    final ECCMetas metas;
    final ECCOptions options;
    final SDFWriter.Builder output;
    final DList<Filter<SV>> filters;


    public SDFOutputOption(String output) throws IOException {
        this(new File(output));
    }

    public SDFOutputOption(File output) throws IOException {
        this.metas = new ECCMetas();
        this.options = new ECCOptions();
        this.filters = DList.init();
        if (output == null) {
            throw new IllegalArgumentException("Illegal file path: null");
        } else if (output.isDirectory()) {
            throw new FileSystemException(output + " Is a directory");
        } else {
            this.output = SDFWriter.setOutput(output).disableINFO(disableINFO).disableGTMetric(disableGTMetrics);
        }
    }

    public OutputTarget getFile() {
        return this.output.getFile();
    }

    public FieldCollection getFields() {
        return this.output.getFields();
    }

    public ECCMetas getMetas() {
        return this.metas.asUnmodifiable();
    }

    public ECCOptions getOptions() {
        return this.options.asUnmodifiable();
    }

    public SDFOutputOption clearFilters() {
        this.filters.clear();
        return this;
    }

    @Override
    public RecordConsumer<StandardDecompositionSV> asConsumers(int i) throws IOException {
        SDFWriter writer = output.disableINFO(disableINFO).disableGTMetric(disableGTMetrics).instance();
        return new RecordConsumer() {
            public int write(int index, StandardDecompositionSV input) throws IOException {
                if (input == null) {
                    return 0;
                } else {

                    if (!filters.isEmpty()) {
                        for (Filter<SV> sviFilter : filters) {
                            Filter<StandardDecompositionSV> filter = (Filter) sviFilter;
                            if (!filter.filter(input)) {
                                return 0;
                            }
                        }
                    }
                    writer.write(input);
                    return 1;
                }
            }

            @Override
            public int write(int i, Object i1) throws IOException {
                if (i1 == null) {
                    return 0;
                } else {
                    if (!filters.isEmpty()) {
                        for (Filter<SV> sviFilter : filters) {
                            Filter<StandardDecompositionSV> filter = (Filter) sviFilter;
                            if (!filter.filter((StandardDecompositionSV) i1)) {
                                return 0;
                            }
                        }
                    }
                    writer.write((StandardDecompositionSV) i1);
                    return 1;
                }
            }

            public void finish(int index) throws IOException {
                writer.finish(0);
            }

            public int numOfParts() {
                return 1;
            }

            public synchronized void close() throws IOException {
                if (!writer.isClosed()) {
                    if (metas != null && metas.size() != 0) {
                        writer.addMetas(metas);
                    }
                    writer.close();
                }
            }
        };
    }

    public SDFOutputOption dropDuplicateMeta() {
        this.metas.dropDuplicates();
        return this;
    }

    public SDFOutputOption clearMeta() {
        this.metas.clear();
        return this;
    }

    public SDFOutputOption clearOptions() {
        this.options.clear();
        return this;
    }

    public SDFOutputOption addMeta(String key, String value) {
        this.metas.add(key, value);
        return this;
    }

    public SDFOutputOption addMetas(ECCMetas metas) {
        this.metas.adds(metas);
        return this;
    }

    public SDFOutputOption addOption(ECCOptionItem option) {
        this.options.add(option);
        return this;
    }

    public SDFOutputOption addOptions(Iterable<ECCOptionItem> option) {
        this.options.adds(option);
        return this;
    }

    public SDFOutputOption clearIndividuals() {
        this.output.clearIndividuals();
        return this;
    }

    public SDFOutputOption addIndividual(String individual) {
        this.output.addIndividual(individual);
        return this;
    }

    public SDFOutputOption addIndividuals(String... individuals) {
        this.output.addIndividuals(individuals);
        return this;
    }

    public SDFOutputOption addIndividuals(Iterable<String> individuals) {
        this.output.addIndividuals(individuals);
        return this;
    }

    public IndexableSet<String> getIndividuals() {
        return this.output.getIndividuals();
    }

    public SDFOutputOption setIndividuals(Iterable<String> individuals) {
        this.output.setIndividuals(individuals);
        return this;
    }

    public int numOfIndividuals() {
        return this.output.numOfIndividuals();
    }

    public SDFOutputOption disableINFO(boolean disableINFO) {
        this.disableINFO = disableINFO;
        return this;
    }

    public SDFOutputOption disableGTMetrics(boolean disableGTMetrics) {
        this.disableGTMetrics = disableGTMetrics;
        return this;
    }
}
