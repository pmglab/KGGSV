package edu.sysu.pmglab.sdfa.annotation.preprocess;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.field.FieldGroupMeta;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.ReaderStream;
import edu.sysu.pmglab.sdfa.annotation.source.IntervalSource;
import edu.sysu.pmglab.sdfa.annotation.source.SourceHeader;

import java.io.File;
import java.io.IOException;
import java.io.UnsupportedEncodingException;
import java.util.Comparator;
import java.util.Iterator;
import java.util.function.Function;

/**
 * @author Wenjie Peng
 * @create 2024-09-07 20:27
 * @description
 */
class IntervalSourceConvertor implements SourceConvertor {
    SourceHeader header;
    final LiveFile file;
    boolean storeHeader;
    final File outputDir;
    Comparator<IRecord> comparator;
    Function<DList<Bytes>, IRecord> definedRecordConversion;

    private static final Comparator<IRecord> defaultComparator = (o1, o2) -> {
        int status = Integer.compare(o1.get(0), o2.get(0));
        if (status == 0) {
            status = Integer.compare(o1.get(1), o2.get(1));
            if (status == 0) {
                status = Integer.compare(o1.get(2), o2.get(2));
            }
            return status;
        }
        return status;
    };

    private IntervalSourceConvertor(LiveFile file, File outputDir) {
        this.file = file;
        this.outputDir = outputDir;
    }

    public static IntervalSourceConvertor of(LiveFile file, File outputDir) {
        return new IntervalSourceConvertor(file, outputDir);
    }

    @Override
    public IntervalSource convert() throws IOException {
        if (file.name().endsWith(".ecc")) {
            // converted file
            ECCReader reader = new ECCReader(new ECCTable(file));
            header = SourceHeader.load(reader.getInputOption().getOptions());
            reader.close();
            return new IntervalSource(file, header);
        }
        this.header = new SourceHeader();
        // initial
        int indexOfFile = 1;
        boolean containHeader = false;
        ByteStream cache = new ByteStream();
        ReaderStream readerStream = new ReaderStream(file.openReaderStream());
        while (readerStream.readline(cache) != -1) {
            Bytes line = cache.asBytes(false);
            if (line.byteAt(0) == Constant.NUMBER_SIGN) {
                if (line.byteAt(1) == Constant.NUMBER_SIGN) {
                    cache.clear();
                    continue;
                }
                indexOfFile++;
                containHeader = true;
                break;
            }
        }
        // column parse
        if (!containHeader) {
            throw new UnsupportedEncodingException(file.name() + " has no column line, which starts with '#'");
        }

        Iterator<Bytes> colIterate = cache.asBytes(false).split(Constant.TAB);
        while (colIterate.hasNext()) {
            header.addColumn(colIterate.next().toString());
        }
        if (header.getColumns().size() <= 2) {
            throw new UnsupportedEncodingException("Interval Source needs 3 columns at least");
        }
        cache.clear();
        DList<IRecord> records = DList.init();
        File outputFile = new File(outputDir.getPath() + File.separator + file.name() + ".ecc");
        ECCWriter writer = new ECCOutputOption(outputFile)
                .addFields(new FieldGroupMeta().addFields(buildFieldMetas()))
                .instance();
        IRecord temRecord = writer.getRecord();
        int columnSize = header.getColumns().size();
        int indexOfContig, pos, end;
        readerStream.readline(cache);
        do {

            DList<Bytes> line = DList.init();
            Iterator<Bytes> iterator1 = cache.asBytes(true).split(Constant.TAB);
            while (iterator1.hasNext()) line.add(iterator1.next().detach());

            cache.clear();
            indexOfContig = Chromosome.get(line.get(0).toString()).getIndex();
            try {
                pos = line.get(1).parseTextToInt();
                end = line.get(2).parseTextToInt();
            } catch (NumberFormatException e) {
                throw new UnsupportedEncodingException("The coordinate of " + indexOfFile + "'th line can't be parsed to integer");
            }
            IRecord item = temRecord.clone();
            if (definedRecordConversion != null) {
                item = definedRecordConversion.apply(line);
            } else {
                // default transfer
                item.set(0, indexOfContig)
                        .set(1, pos)
                        .set(2, end);
                for (int i = 3; i < columnSize; i++) {
                    item.set(i, line.get(i).detach());
                }
            }
            records.add(item);
            header.count(Chromosome.get(indexOfContig), 1);
            indexOfFile++;
        } while (readerStream.readline(cache) != -1);
        // write data
        comparator = comparator == null ? defaultComparator : comparator;
        records.sort(comparator);
        writer.addOptions(header.save());
        while (!records.isEmpty()) {
            IRecord record = records.popFirst();
            int tmpContigIndex = record.get(0);
            record.set(0, header.covertToChromosomeIndexInSourceFrom(tmpContigIndex));
            writer.write(record);
            record.clear();
        }
        writer.close();
        return new IntervalSource(LiveFile.of(outputFile.getAbsolutePath()), header);
    }

    public IntervalSourceConvertor setDefinedRecordConversion(Function<DList<Bytes>, IRecord> definedRecordConversion) {
        this.definedRecordConversion = definedRecordConversion;
        return this;
    }

    private DList<FieldMeta> buildFieldMetas() {
        IndexableSet<String> columns = header.getColumns();
        DList<FieldMeta> fields = DList.init(columns.size());
        fields.addAll(new FieldMeta[]{
                FieldMeta.of(columns.valueOf(0), FieldType.varInt32),
                FieldMeta.of(columns.valueOf(1), FieldType.varInt32),
                FieldMeta.of(columns.valueOf(2), FieldType.varInt32)
        });
        for (int i = 3; i < columns.size(); i++) {
            fields.add(FieldMeta.of(columns.valueOf(i), FieldType.bytecode));
        }
        return fields;
    }

    public IntervalSourceConvertor setComparator(Comparator<IRecord> comparator) {
        this.comparator = comparator;
        return this;
    }

    public IntervalSourceConvertor storeHeader(boolean storeHeader) {
        this.storeHeader = storeHeader;
        return this;
    }
}
