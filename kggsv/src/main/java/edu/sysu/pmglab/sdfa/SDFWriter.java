package edu.sysu.pmglab.sdfa;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableMap;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.field.FieldAccessor;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.meta.ECCMetas;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.target.OutputTarget;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.gecc.IndividualAccessor;
import edu.sysu.pmglab.gecc.exception.InvalidIndividualException;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.codec.GenotypesBox;
import edu.sysu.pmglab.gecc.genome.genotype.container.ConstantGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.container.EmptyGenotypes;
import edu.sysu.pmglab.sdfa.genome.SV;
import edu.sysu.pmglab.sdfa.genome.SVCoordinate;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.conversion.type.*;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFField;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;

import java.io.File;
import java.io.IOException;
import java.util.Comparator;

/**
 * @author Wenjie Peng
 * @create 2025-07-16 03:39
 * @description
 */
public class SDFWriter implements FieldAccessor {
    final ECCWriter writer;
    final SDFHeader header;
    final BoxRecord[] records;
    final boolean sortAfterWriter;
    final IGenotypes EMPTY_GENOTYPES;
    final IndexableSet<String> individuals;
    private final DList<IRecord> cache = DList.init();

    final boolean disableINFO;
    final boolean disableGTMetrics;
    final IIDConversion IDConversion;
    final IREFConversion REFConversion;
    final IALTConversion ALTConversion;
    final IQUALConversion QUALConversion;
    final IINFOConversion INFOConversion;
    final IFILTERConversion FILTERConversion;
    final IGTMetricsConversion GTMetricsConversion;
    final GenotypesBox genotypesBox = new GenotypesBox();

    private static final Comparator<IRecord> SDSV_RECORD_COMPARATOR = (o1, o2) -> {
        SVCoordinate var1 = SVCoordinate.decode((IntDList) o1.get(0));
        SVCoordinate var2 = SVCoordinate.decode((IntDList) o2.get(0));
        int status = var1.compareTo(var2);
        return status == 0 ? Integer.compare(o1.get(1), o2.get(1)) : status;
    };

    private SDFWriter(ECCWriter writer, Builder builder) {
        this.writer = writer;
        this.header = builder.header;
        this.individuals = builder.getIndividuals();
        this.records = new BoxRecord[writer.numOfParts()];
        if (this.individuals.isEmpty()) {
            this.EMPTY_GENOTYPES = EmptyGenotypes.INSTANCE;
        } else {
            header.setIndividuals(this.individuals);
            this.EMPTY_GENOTYPES = new ConstantGenotypes(this.individuals.size(), Genotype.MISSING);
        }
        this.disableINFO = builder.disableINFO;
        this.disableGTMetrics = builder.disableGTMetric;

        this.IDConversion = builder.IDConversion;
        this.REFConversion = builder.REFConversion;
        this.ALTConversion = builder.ALTConversion;
        this.QUALConversion = builder.QUALConversion;
        this.INFOConversion = builder.INFOConversion;
        this.sortAfterWriter = builder.sortAfterWrite;
        this.FILTERConversion = builder.FILTERConversion;
        this.GTMetricsConversion = builder.GTMetricsConversion;
    }

    public static Builder setOutput(String output) throws IOException {
        return new Builder(new File(output));
    }

    public static Builder setOutput(File output) throws IOException {
        return new Builder(output);
    }

    public SDFWriter addMeta(String key, String value) {
        this.writer.addMeta(key, value);
        return this;
    }

    public SDFWriter addMetas(ECCMetas metas) {
        if (metas != null) {
            this.writer.addMetas(metas);
        }
        return this;
    }

    public SDFWriter addOption(ECCOptionItem option) {
        this.writer.addOption(option);
        return this;
    }

    public SDFWriter addOptions(Iterable<ECCOptionItem> options) {
        this.writer.addOptions(options);
        return this;
    }

    public OutputTarget getFile() {
        return this.writer.getOutputOption().target();
    }

    @Override
    public FieldCollection getFields() {
        return this.writer.getFields();
    }

    public int numOfFields() {
        return this.writer.getFields().numOfFields();
    }

    public boolean isClosed() {
        return this.writer.isClosed();
    }

    public long numOfSDSVs() {
        return this.writer.numOfRecords();
    }

    public int numOfIndividuals() {
        return this.individuals.size();
    }

    public String getIndividual(int index) {
        return (String) this.individuals.valueOf(index);
    }

    public int indexOfIndividual(String individual) {
        return this.individuals.indexOf(individual);
    }

    public boolean containsIndividual(String individual) {
        return this.individuals.contains(individual);
    }

    public IndexableSet<String> getIndividuals() {
        return this.individuals;
    }

    public int numOfParts() {
        return this.writer.numOfParts();
    }

    public void write(SV sv) throws IOException {
        write(sv.getStandardDecompositionSVList());
    }

    public void write(StandardDecompositionSV standardDecompositionSV) throws IOException {
        write(0, standardDecompositionSV);
    }

    public void write(Iterable<StandardDecompositionSV> variants) throws IOException {
        if (variants != null) {
            for (StandardDecompositionSV variant : variants) {
                write(0, variant);
            }
        }

    }

    private void write(int partIndex, StandardDecompositionSV sdsv) throws IOException {
        if (sdsv != null) {
            if (records[partIndex] == null) {
                records[partIndex] = writer.getRecord();
            }
            BoxRecord record = writer.getRecord();
            SVCoordinate coordinate = sdsv.getCoordinate();

            Chromosome chromosome = coordinate.getChromosome();
            header.count0(chromosome);
            record.set(0, coordinate.encode());
            record.set(1, sdsv.length());
            record.set(2, sdsv.getType().getIndex());

            record.set(3, genotypesBox.set(sdsv.getGenotypes()).getAndEncode().detach());
            record.set(4,
                    disableGTMetrics ?
                            Constant.EMPTY_BYTES_LIST :
                            GTMetricsConversion.encode()
            );
            record.set(5, IDConversion.setValue((Bytes) (sdsv.getProperty("ID"))).encode().detach());
            record.set(6, REFConversion.setValue((Bytes) sdsv.getProperty("REF")).encode().detach());
            record.set(7, ALTConversion.setValue((Bytes) sdsv.getProperty("ALT")).encode().detach());
            record.set(8, QUALConversion.setValue((Bytes) sdsv.getProperty("QUAL")).encode().detach());
            record.set(9, FILTERConversion.setValue((Bytes) sdsv.getProperty("FILTER")).encode().detach());
            record.set(10,
                    disableINFO ?
                            Constant.EMPTY_BYTES_LIST :
                            INFOConversion.setProperties((IndexableMap<String, Bytes>) sdsv.getProperty("INFO")).getValidValues()
            );
            record.set(11, sdsv.getCSVLocation());
            IntDList annotateIndexes = (IntDList) sdsv.getProperty(sdsv.getAnnotationKey());
            record.set(12, annotateIndexes == null ? Constant.EMPTY_INT_LIST : annotateIndexes);
            if (sortAfterWriter) {
                writer.write(partIndex, record);
            } else {
                cache.add(record);
            }
        }
    }

    public SDFWriter finish(int partIndex) throws IOException {
        this.writer.finish(partIndex);
        return this;
    }

    public synchronized void close() throws IOException {
        if (!writer.isClosed()) {
            if (!sortAfterWriter) {
                writer.addOptions(header.buildOptions(disableINFO, disableGTMetrics));
                IndexableSet<Chromosome> chromosomeSet = header.getLocalChromosomeSet();
                cache.sort(SDSV_RECORD_COMPARATOR);
                while (!cache.isEmpty()) {
                    IRecord record = cache.popFirst();
                    IntDList coordinate = record.get(0);
                    Chromosome chromosome = Chromosome.get(coordinate.get(0));
                    int indexOfPrivateChromosome = chromosomeSet.indexOf(chromosome);
                    coordinate.set(0, indexOfPrivateChromosome);
                    IntDList csvLocation = record.get(11);
                    if (csvLocation != null && !csvLocation.isEmpty()) {
                        for (int i = 1; i < csvLocation.size(); i++) {
                            int chromosomeIndex = csvLocation.get(i);
                            if (chromosomeIndex != -1) {
                                csvLocation.set(
                                        i,
                                        chromosomeSet.indexOf(Chromosome.get(chromosomeIndex))
                                );
                            }
                        }
                    }
                    writer.write(record);
                }
            }
            writer.close();
            cache.close();
        }
    }

    public static class Builder {
        boolean disableINFO = true;
        boolean disableGTMetric = true;

        IIDConversion IDConversion;
        IREFConversion REFConversion;
        IALTConversion ALTConversion;
        IQUALConversion QUALConversion;
        IINFOConversion INFOConversion;
        IFILTERConversion FILTERConversion;
        IGTMetricsConversion GTMetricsConversion;

        boolean sortAfterWrite = false;
        final SDFHeader header;
        final ECCOutputOption eccOutputOption;
        private ECCWriter builder;
        final IndexableSet<String> individuals;

        private Builder(File file) throws IOException {
            this.header = new SDFHeader();
            this.individuals = new LinkedSet<>();
            this.IDConversion = new IIDConversion.DefaultIDConversion();
            this.REFConversion = new IREFConversion.DefaultREFConversion();
            this.ALTConversion = new IALTConversion.DefaultALTConversion();
            this.QUALConversion = new IQUALConversion.DefaultQUALConversion();
            this.INFOConversion = new IINFOConversion(header.getLocalINFOKeySet());
            this.FILTERConversion = new IFILTERConversion.DefaultFilterConversion();
            this.GTMetricsConversion = new IGTMetricsConversion.DefaultGTMetricsConversion();
            this.eccOutputOption = new ECCOutputOption(file).addFields(SDFReaderMode.FULL.getMandatoryFields());
        }

        public Builder disableINFO(boolean disableINFO) {
            this.disableINFO = disableINFO;
            return this;
        }

        public Builder disableGTMetric(boolean disableGTMetric) {
            this.disableGTMetric = disableGTMetric;
            return this;
        }

        public Builder setIDConversion(IIDConversion IDConversion) {
            this.IDConversion = IDConversion;
            return this;
        }

        public Builder setREFConversion(IREFConversion REFConversion) {
            this.REFConversion = REFConversion;
            return this;
        }

        public Builder setALTConversion(IALTConversion ALTConversion) {
            this.ALTConversion = ALTConversion;
            return this;
        }

        public Builder setQUALConversion(IQUALConversion QUALConversion) {
            this.QUALConversion = QUALConversion;
            return this;
        }

        public Builder setFILTERConversion(IFILTERConversion FILTERConversion) {
            this.FILTERConversion = FILTERConversion;
            return this;
        }

        public FieldCollection getFields() {
            return SDFReaderMode.FULL.getMandatoryFields();
        }

        public Builder clearIndividuals() {
            this.individuals.clear();
            return this;
        }

        public Builder addIndividual(String individual) {
            if (!IndividualAccessor.isValidIndividual(individual)) {
                throw new InvalidIndividualException("Invalid individual: " + individual);
            } else {
                this.individuals.add(individual);
                return this;
            }
        }


        public Builder addIndividuals(String... individuals) {
            if (individuals != null) {
                String[] var2 = individuals;
                int var3 = individuals.length;

                for (int var4 = 0; var4 < var3; ++var4) {
                    String individual = var2[var4];
                    if (!IndividualAccessor.isValidIndividual(individual)) {
                        throw new InvalidIndividualException("Invalid individual: " + individual);
                    }
                    this.individuals.add(individual);
                }
            }
            return this;
        }

        public Builder addIndividuals(Iterable<String> individuals) {
            if (individuals != null) {

                for (String individual : individuals) {
                    if (!IndividualAccessor.isValidIndividual(individual)) {
                        throw new InvalidIndividualException("Invalid individual: " + individual);
                    }

                    this.individuals.add(individual);
                }
            }

            return this;

        }

        public IndexableSet<String> getIndividuals() {
            return this.individuals;
        }

        public Builder setIndividuals(Iterable<String> individuals) {
            this.individuals.clear();
            if (individuals != null) {

                for (String individual : individuals) {
                    if (!IndividualAccessor.isValidIndividual(individual)) {
                        throw new InvalidIndividualException("Invalid individual: " + individual);
                    }

                    this.individuals.add(individual);
                }
            }
            return this;

        }

        public String getIndividual(int index) {
            return (String) this.individuals.valueOf(index);
        }

        public int indexOfIndividual(String individual) {
            return this.individuals.indexOf(individual);
        }

        public boolean containsIndividual(String individual) {
            return this.individuals.contains(individual);
        }

        public int numOfIndividuals() {
            return this.individuals.size();
        }

        public SDFWriter instance() throws IOException {
            return instance(1);
        }

        public SDFWriter instance(int nParts) throws IOException {
            eccOutputOption.addFields(SDFField.LOCATION_GROUP.getMetas());
            eccOutputOption.addFields(SDFField.GENOTYPE_GROUP.getMetas());
            eccOutputOption.addFields(SDFField.VCF_FIELD_GROUP.getMetas());
            eccOutputOption.addFields(SDFField.CSV_INDEX_GROUP.getMetas());
            eccOutputOption.addFields(SDFField.ANNOTATION_INDEX_GROUP.getMetas());
            return new SDFWriter(this.eccOutputOption.instance(nParts), this);
        }

        public OutputTarget getFile() {
            return this.builder.getOutputOption().target();
        }

        public Builder sortAfterWrite(boolean sortAfterWrite) {
            this.sortAfterWrite = sortAfterWrite;
            return this;
        }
    }

    public void changeIndividual(IndexableSet<String> individuals) {
        this.individuals.clear();
        this.individuals.addAll(individuals);
    }
}
