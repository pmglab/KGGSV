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
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.ReaderStream;
import edu.sysu.pmglab.sdfa.annotation.source.SVSource;
import edu.sysu.pmglab.sdfa.annotation.source.SourceHeader;
import edu.sysu.pmglab.sdfa.genome.SVType;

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
public class SVSourceConvertor implements SourceConvertor {
    final LiveFile file;
    boolean storeHeader;
    final File outputDir;
    SourceHeader header;
    Comparator<IRecord> comparator;
    Function<DList<Bytes>, IRecord> definedRecordConversion;
    private static final Comparator<IRecord> defaultComparator = (o1, o2) -> {
        for (int i = 0; i < 4; i++) {
            int status = Integer.compare(o1.get(i), o2.get(i));
            if (status != 0) {
                return status;
            }
        }
        return 0;
    };

    private SVSourceConvertor(LiveFile file, File outputDir) {
        this.file = file;
        this.outputDir = outputDir;
    }

    public static SVSourceConvertor of(LiveFile file, File outputDir) {
        return new SVSourceConvertor(file, outputDir);
    }

    @Override
    public SVSource convert() throws IOException {
        if (file.name().endsWith(".ecc")) {
            // converted file
            ECCReader reader = new ECCReader(new ECCTable(file));
            header = SourceHeader.load(reader.getInputOption().getOptions());
            reader.close();
            return new SVSource(file, header);
        }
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
                // header
                indexOfFile++;
                // column
                containHeader = true;
                break;
            }
        }
        // column parse
        this.header = new SourceHeader();
        if (!containHeader) {
            throw new UnsupportedEncodingException(file.name() + " has no column line");
        }
        Iterator<Bytes> colIterator = cache.asBytes(false).split(Constant.TAB);
        while (colIterator.hasNext()){
            header.addColumn(colIterator.next().toString());
        }
        if (header.getColumns().size() < 5) {
            throw new UnsupportedEncodingException("SV Source needs 5 columns at least");
        }
        cache.clear();
        DList<IRecord> records = DList.init();
        File outputFile = FileUtils.getSubFile(outputDir, file.name() + ".ecc");
        ECCWriter writer = new ECCOutputOption(outputFile)
                .addFields(new FieldGroupMeta().addFields(buildFieldMetas()))
                .instance();
        IRecord temRecord = writer.getRecord();
        int indexOfContig = -1;
        readerStream.readline(cache);
        int count;
        do {
            count = 0;
            IRecord item = temRecord.clone();
            Iterator<Bytes> iterator = cache.asBytes(true).split(Constant.TAB);
            while (iterator.hasNext()) {
                switch (count++) {
                    case 0:
                        item.set(0, indexOfContig = Chromosome.get(iterator.next().toString()).getIndex());
                        break;
                    case 1:
                        try {
                            item.set(1, iterator.next().parseTextToInt());
                        } catch (NumberFormatException e) {
                            throw new UnsupportedEncodingException("The first 5 columns of " + indexOfFile + "'th line can't be parsed to integer");
                        }
                        break;
                    case 2:
                        try {
                            item.set(2, iterator.next().parseTextToInt());
                        } catch (NumberFormatException e) {
                            throw new UnsupportedEncodingException("The first 5 columns of " + indexOfFile + "'th line can't be parsed to integer");
                        }
                        break;
                    case 3:
                        try {
                            item.set(3, iterator.next().parseTextToInt());
                        } catch (NumberFormatException e) {
                            throw new UnsupportedEncodingException("The first 5 columns of " + indexOfFile + "'th line can't be parsed to integer");
                        }
                        break;
                    case 4:
                        Bytes type = iterator.next();
                        item.set(4, SVType.getByName(type).getIndex());
                        break;
                    default:
                        item.set(count - 1, iterator.next().detach());
                        break;
                }
            }
            cache.clear();
            records.add(item);
            header.count(Chromosome.get(indexOfContig), 1);
            indexOfFile++;
        } while (readerStream.readline(cache) != -1);
        // write data
        comparator = comparator == null ? defaultComparator : comparator;
        writer.addOptions(header.save());
        records.sort(comparator);
        while (!records.isEmpty()) {
            IRecord record = records.popFirst();
            int i = header.covertToChromosomeIndexInSourceFrom(record.get(0));
            record.set(0, i);
            writer.write(record);
        }
        readerStream.close();
        writer.close();

//        Sorter.SorterSetting<ReaderOption, Integer, SVCoordinate> sortProcess =
//                Sorter.setInput(writer.getFile())
//                        .getTagFrom(record -> (int) record.get(0))
//                        .getValueFrom(
//                                record -> SVCoordinate.decode(IntDList.wrap((int) record.get(0), (int) record.get(1), (int) record.get(2)))
//                        )
//                        .projectValue(coordinate -> coordinate.getPos());
//
//        boolean ordered = sortProcess.isOrdered(1);
//
//        if (!ordered) {
//            sortProcess.bucketSort(new CCFOutputOption(writer.getFile()), 1);
//        }
        return new SVSource(LiveFile.of(outputFile.getAbsolutePath()), header);
    }

    public SVSourceConvertor setDefinedRecordConversion
            (Function<DList<Bytes>, IRecord> definedRecordConversion) {
        this.definedRecordConversion = definedRecordConversion;
        return this;
    }

    private DList<FieldMeta> buildFieldMetas() {
        IndexableSet<String> columns = header.getColumns();
        DList<FieldMeta> fields = DList.init(columns.size());
        fields.addAll(new FieldMeta[]{
                // chr
                FieldMeta.of(columns.valueOf(0), FieldType.varInt32),
                // pos
                FieldMeta.of(columns.valueOf(1), FieldType.varInt32),
                // end
                FieldMeta.of(columns.valueOf(2), FieldType.varInt32),
                // length
                FieldMeta.of(columns.valueOf(3), FieldType.varInt32),
                // type
                FieldMeta.of(columns.valueOf(4), FieldType.varInt32),
        });
        for (int i = 5; i < columns.size(); i++) {
            fields.add(FieldMeta.of(columns.valueOf(i), FieldType.bytecode));
        }
        return fields;
    }

    public SVSourceConvertor setComparator(Comparator<IRecord> comparator) {
        this.comparator = comparator;
        return this;
    }

    public SVSourceConvertor storeHeader(boolean storeHeader) {
        this.storeHeader = storeHeader;
        return this;
    }
}
