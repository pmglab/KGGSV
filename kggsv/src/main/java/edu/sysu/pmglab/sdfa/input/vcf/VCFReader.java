package edu.sysu.pmglab.sdfa.input.vcf;

import edu.sysu.pmglab.easytools.constant.VCFConstant;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.field.FieldGroupMeta;
import edu.sysu.pmglab.ecc.field.IFieldGroupMeta;
import edu.sysu.pmglab.ecc.meta.ECCMetas;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.toolkit.vcf.VCFSeparator;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.HeaderParser;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.FormatParser;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.info.AllINFOParser;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.info.INFOParser;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.GZIPReaderStream;
import edu.sysu.pmglab.io.text.TextRecord;
import edu.sysu.pmglab.io.text.reader.IMetadataParser;
import edu.sysu.pmglab.io.text.reader.TextRecordReader;
import edu.sysu.pmglab.sdfa.input.vcf.parser.SVINFOParser;
import edu.sysu.pmglab.sdfa.input.vcf.parser.calling.ICallingParser;
import edu.sysu.pmglab.sdfa.input.vcf.parser.genotype.ISVGenotypeParser;
import edu.sysu.pmglab.sdfa.input.vcf.parser.genotype.IgnoreGenotypeParser;
import edu.sysu.pmglab.sdfa.input.vcf.parser.genotype.StandardVCFGenotypeParser1;
import edu.sysu.pmglab.sdfa.genome.SV;

import java.io.Closeable;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.util.Map;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.function.Function;
import java.util.function.IntFunction;

/**
 * @author Wenjie Peng
 * @create 2025-07-09 08:05
 * @description
 */
public class VCFReader implements AutoCloseable, Closeable {
    final LiveFile file;
    final TextRecordReader reader;
    final TextRecord record;
    final INFOParser infoParser;
    final ICallingParser callingParser;
    ISVGenotypeParser genotypeParser;
    final DList<Function<SV, SV>> filters;
    final IndexableSet<String> individuals;

    private static final IFieldGroupMeta fields;

    private static final AtomicBoolean RETAIN_HEADER = new AtomicBoolean(false);

    static {
        fields = new FieldGroupMeta()
                .addField("ID", FieldType.string)
                .addField("QUAL", FieldType.string)
                .addField("FILTER", FieldType.string)
                .addField("INFO", FieldType.string)
                .addField("FORMAT", FieldType.stringIndexableSet);
    }


    public VCFReader(String file) throws IOException {
        this(LiveFile.of(file));
    }

    public VCFReader(File file) throws IOException {
        this(LiveFile.of(file.getAbsolutePath()));
    }

    public VCFReader(LiveFile file) throws IOException {
        VCFReader reader = (new Builder(file)).instance();
        this.file = reader.file;
        this.reader = reader.reader;
        this.individuals = reader.individuals;
        this.genotypeParser = reader.genotypeParser;
        this.infoParser = reader.infoParser;
        this.record = reader.record;
        this.filters = reader.filters;
        this.callingParser = ICallingParser.getCallingParser(null);
    }


    private VCFReader(LiveFile file, IndexableSet<String> individuals,
                      TextRecordReader reader, ISVGenotypeParser genotypeParser,
                      String callingType,
                      INFOParser infoParser, DList<Function<SV, SV>> filters) {
        this.file = file;
        this.reader = reader;
        this.filters = filters;
        this.individuals = individuals;
        this.genotypeParser = genotypeParser;
        this.record = this.reader.getRecord();
        this.callingParser = ICallingParser.getCallingParser(callingType);
        this.infoParser = infoParser == null ? new SVINFOParser() : infoParser;
    }

    public static Builder setInput(String path) throws IOException {
        return new Builder(LiveFile.of(path));
    }

    public static Builder setInput(InputStream stream) throws IOException {
        return new Builder(stream);
    }

    public static Builder setInput(File path) throws IOException {
        return new Builder(LiveFile.of(path.getAbsolutePath()));
    }

    public static Builder setInput(LiveFile path) {
        return new Builder(path);
    }

    public IndexableSet<String> getIndividuals() {
        return this.individuals;
    }

    public LiveFile getFile() {
        return this.file;
    }

    public SV read() throws IOException {
        out:
        while (reader.read(record)) {
            Chromosome chr = Chromosome.get(record.get("CHROM").toString());
            int pos = record.get(VCFConstant.POS).parseTextToInt();
            Bytes alt = record.get(VCFConstant.ALT);
            Map<String, Bytes> info = infoParser.parse(this.record.get(VCFConstant.INFO));
            SV sv = callingParser.extractSV(chr, pos, info, alt);
            IndexableSet<String> format = FormatParser.parse(this.record.get(VCFConstant.FORMAT));

            sv.setProperty(VCFConstant.ID, record.get(VCFConstant.ID))
                    .setProperty(VCFConstant.QUAL, record.get(VCFConstant.QUAL))
                    .setProperty(VCFConstant.FILTER, record.get(VCFConstant.FILTER))
                    .setProperty(VCFConstant.INFO, info)
                    .setProperty(VCFConstant.REF, record.get(VCFConstant.REF))
                    .setProperty(VCFConstant.ALT, alt)
                    .setProperty(VCFConstant.FORMAT, format);

            if (!this.filters.isEmpty()) {
                for (Function<SV, SV> svFunction : this.filters) {
                    Function<SV, SV> filter = svFunction;
                    sv = filter.apply(sv);
                    if (sv == null) {
                        continue out;
                    }
                }
            }
            if (sv.isCSV()) {
                sv.setCSVMarker((int) reader.tell());
            }
            Bytes genotype = record.get("GENOTYPE");
            if (genotype != null) {
                sv.setGenotypes(this.genotypeParser.parse(format, genotype));
            }
            return sv;
        }

        return null;
    }

    public ECCMetas getMeta() {
        ECCMetas meta = this.reader.getMetas();
        if (RETAIN_HEADER.get()) {
            return meta;
        } else {
            return null;
        }
    }

    public FieldGroupMeta getFields() {
        return (FieldGroupMeta) fields;
    }

    public long tell() {
        return reader.tell();
    }

    public void close() throws IOException {
        this.reader.close();
        this.genotypeParser.close();
    }

    public static class Builder {
        LiveFile path;
        InputStream stream;
        String callingParser;
        INFOParser infoParser;
        DList<Function<SV, SV>> filters;
        private VCFReader reader;
        IntFunction<ISVGenotypeParser> genotypeParser;

        private Builder(InputStream stream) {
            this.stream = stream;
            this.filters = DList.init();
            this.infoParser = new SVINFOParser();
            this.genotypeParser = (size) -> new StandardVCFGenotypeParser1(size, false);
        }

        private Builder(LiveFile path) {
            this.path = path;
            this.filters = DList.init();
            this.infoParser = new SVINFOParser();
            this.genotypeParser = (size) -> new StandardVCFGenotypeParser1(size, false);
        }

        public Builder setCallingParser(String callingParser) {
            this.callingParser = callingParser;
            return this;
        }

        public Builder setGenotypeParser(IntFunction<ISVGenotypeParser> parser) {
            if (reader != null) {
                reader.genotypeParser = parser.apply(reader.individuals.size());
                return this;
            }
            this.genotypeParser = parser == null ?
                    (size) -> (ISVGenotypeParser) new IgnoreGenotypeParser(size, false) : parser;
            return this;
        }

        public Builder setInfoParser(INFOParser parser) {
            this.infoParser = parser == null ? AllINFOParser.INSTANCE : parser;
            return this;
        }

        public FieldGroupMeta getFields() {
            return (FieldGroupMeta) VCFReader.fields;
        }

        public int numOfFields() throws IOException {
            return fields.numOfFields();
        }

        public LiveFile getFile() {
            return this.path;
        }

        public Builder addFilter(Function<SV, SV> filter) {
            if (filter != null) {
                this.filters.add(filter);
            }
            return this;
        }

        public VCFReader instance() throws IOException {
            if (this.reader != null) {
                return reader;
            }
            HeaderParser header = new HeaderParser();
            TextRecordReader.Builder builder = stream != null ? TextRecordReader.setInput(new GZIPReaderStream(stream)) : TextRecordReader.setInput(this.path);
            TextRecordReader reader = builder.setHeaderParser(header)
                    .setMetadataParser(IMetadataParser.BEGIN_WITH_2_NUMBER_SIGN)
                    .setSeparator(VCFSeparator.INSTANCE)
                    .instance();
            IndexableSet<String> individuals = header.getIndividuals();
            return (this.reader = new VCFReader(
                    this.path, individuals, reader,
                    this.genotypeParser.apply(individuals.size()),
                    callingParser, this.infoParser, this.filters
            ));
        }

        public DList<VCFReader> instance(int nParts) throws IOException {
            HeaderParser header = new HeaderParser();
            DList<TextRecordReader> readers = TextRecordReader.setInput(this.path)
                    .setHeaderParser(header)
                    .setMetadataParser(IMetadataParser.BEGIN_WITH_2_NUMBER_SIGN)
                    .setSeparator(VCFSeparator.INSTANCE)
                    .instance(nParts);
            IndexableSet<String> individuals = header.getIndividuals();
            return readers.map((reader) -> new VCFReader(
                    this.path, individuals, reader,
                    this.genotypeParser.apply(individuals.size()),
                    callingParser, this.infoParser, this.filters
            ));
        }
    }

    public static void retainHeader() {
        RETAIN_HEADER.set(true);
    }
}
