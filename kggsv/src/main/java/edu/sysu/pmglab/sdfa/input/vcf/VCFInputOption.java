package edu.sysu.pmglab.sdfa.input.vcf;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.field.FieldGroupMeta;
import edu.sysu.pmglab.ecc.meta.ECCMetas;
import edu.sysu.pmglab.ecc.toolkit.option.input.InputOption;
import edu.sysu.pmglab.ecc.toolkit.option.input.RecordProducer;
import edu.sysu.pmglab.function.filter.Filter;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.info.INFOParser;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.input.vcf.parser.genotype.ISVGenotypeParser;
import edu.sysu.pmglab.sdfa.genome.SV;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.util.Iterator;
import java.util.function.Function;
import java.util.function.IntFunction;

/**
 * @author Wenjie Peng
 * @create 2025-07-15 09:07
 * @description
 */
public class VCFInputOption implements InputOption<SV> {
    final ECCMetas meta;
    final VCFReader.Builder builder;
    final IndexableSet<String> individuals;
    final DList<Filter<SV>> filters = DList.init();

    public VCFInputOption(InputStream stream) throws IOException {
        this.builder = VCFReader.setInput(stream);
        VCFReader reader = this.builder.instance();
        Throwable var3 = null;

        try {
            this.individuals = reader.getIndividuals();
            this.meta = reader.getMeta();
        } catch (Throwable var12) {
            var3 = var12;
            throw var12;
        } finally {
            if (reader != null) {
                if (var3 != null) {
                    try {
                        reader.close();
                    } catch (Throwable var11) {
                        var3.addSuppressed(var11);
                    }
                }
            }
        }
    }

    public VCFInputOption(String input) throws IOException {
        this.builder = VCFReader.setInput(input);
        VCFReader reader = this.builder.instance();
        Throwable var3 = null;

        try {
            this.individuals = reader.getIndividuals();
            this.meta = reader.getMeta();
        } catch (Throwable var12) {
            var3 = var12;
            throw var12;
        } finally {
            if (reader != null) {
                if (var3 != null) {
                    try {
                        reader.close();
                    } catch (Throwable var11) {
                        var3.addSuppressed(var11);
                    }
                } else {
                    reader.close();
                }
            }

        }
    }

    public VCFInputOption(File input) throws IOException {
        this.builder = VCFReader.setInput(input);
        VCFReader reader = this.builder.instance();
        Throwable var3 = null;

        try {
            this.individuals = reader.getIndividuals();
            this.meta = reader.getMeta();
        } catch (Throwable var12) {
            var3 = var12;
            throw var12;
        } finally {
            if (reader != null) {
                if (var3 != null) {
                    try {
                        reader.close();
                    } catch (Throwable var11) {
                        var3.addSuppressed(var11);
                    }
                } else {
                    reader.close();
                }
            }

        }

    }


    public VCFInputOption(LiveFile input, String callingType) throws IOException {
        this.builder = VCFReader.setInput(input).setCallingParser(callingType);
        VCFReader reader = this.builder.instance();
        Throwable var3 = null;

        try {
            this.individuals = reader.getIndividuals();
            this.meta = reader.getMeta();
        } catch (Throwable var12) {
            var3 = var12;
            throw var12;
        } finally {
            if (reader != null) {
                if (var3 != null) {
                    try {
                        reader.close();
                    } catch (Throwable var11) {
                        var3.addSuppressed(var11);
                    }
                } else {
                    reader.close();
                }
            }

        }

    }

    public VCFInputOption(VCFReader.Builder option) throws IOException {
        if (option == null) {
            throw new NullPointerException("Invalid reader option: null");
        } else {
            this.builder = option;
            VCFReader reader = this.builder.instance();
            Throwable var3 = null;

            try {
                this.individuals = reader.getIndividuals();
                this.meta = reader.getMeta();
            } catch (Throwable var12) {
                var3 = var12;
                throw var12;
            } finally {
                if (reader != null) {
                    if (var3 != null) {
                        try {
                            reader.close();
                        } catch (Throwable var11) {
                            var3.addSuppressed(var11);
                        }
                    } else {
                        reader.close();
                    }
                }

            }

        }
    }

    public VCFInputOption setGenotypeParser(IntFunction<ISVGenotypeParser> parser) {
        this.builder.setGenotypeParser(parser);
        return this;
    }

    public VCFInputOption setInfoParser(INFOParser infoParser) {
        this.builder.setInfoParser(infoParser);
        return this;
    }

    public LiveFile getSource() {
        return this.builder.getFile();
    }

    public FieldGroupMeta getFields() {
        return this.builder.getFields();
    }

    public long numOfRecords() {
        return -1L;
    }

    public int numOfFields() throws IOException {
        return this.getFields().numOfFields();
    }

    public ECCMetas getMeta() throws IOException {
        return this.meta;
    }

    public VCFInputOption addFilter(Filter<SV> filter) {
        if (filter != null) {
            this.filters.add(filter);
        }

        return this;
    }

    public VCFInputOption addFilters(Iterable<Filter<SV>> filters) {
        if (filters != null) {
            Iterator var2 = filters.iterator();

            while (var2.hasNext()) {
                Filter<SV> filter = (Filter) var2.next();
                if (filter != null) {
                    this.filters.add(filter);
                }
            }
        }

        return this;
    }

    public DList<RecordProducer<SV>> asProducers(int nParts) throws IOException {

        DList<RecordProducer<SV>> res = DList.init();
        VCFReader reader = this.builder.instance();
        res.add(new RecordProducer<>() {
            @Override
            public SV read() throws IOException {
                SV variant;
                out:
                while ((variant = reader.read()) != null) {
                    if (!filters.isEmpty()) {

                        for (Filter<SV> filter : filters) {
                            if (!filter.filter(variant)) {
                                continue out;
                            }
                        }
                    }

                    return variant;
                }
                return null;
            }

            public long tell() {
                return reader.tell();
            }

            public void close() throws IOException {
                reader.close();
            }
        });
        return res;
    }

    public VCFInputOption addInputPreFilter(Function<SV, SV> filter) {
        this.builder.addFilter(filter);
        return this;
    }

    public IndexableSet<String> getIndividuals() {
        return this.individuals;
    }


}
