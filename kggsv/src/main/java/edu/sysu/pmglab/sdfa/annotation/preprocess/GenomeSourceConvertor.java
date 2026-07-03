package edu.sysu.pmglab.sdfa.annotation.preprocess;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.annotation.genome.prefix.RefSeqGTFParser;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.bytecode.BytesSplitter;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.record.Record;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.ReaderStream;
import edu.sysu.pmglab.sdfa.annotation.source.GenomeSource;
import edu.sysu.pmglab.sdfa.annotation.source.SourceHeader;
import gnu.trove.map.hash.TIntObjectHashMap;

import java.io.File;
import java.io.IOException;
import java.io.UnsupportedEncodingException;
import java.util.Comparator;
import java.util.HashMap;
import java.util.Iterator;
import java.util.UUID;

/**
 * @author Wenjie Peng
 * @create 2024-09-07 20:26
 * @description
 */
public abstract class GenomeSourceConvertor implements SourceConvertor {
    protected LiveFile file;
    protected SourceHeader header;
    protected boolean storeHeader;
    protected final File outputDir;
    TIntObjectHashMap<HashMap<String, Integer>> contigGeneCountMap = new TIntObjectHashMap<>();

    private static final Comparator<IRecord> comparator = (o1, o2) -> {
        int status = Integer.compare(o1.get(0), o2.get(0));
        return status == 0 ? ((IntInterval) o1.get(6)).compareTo(o2.get(6)) : status;
    };

    protected static final FieldCollection GENOME_METAS = new FieldSchema().addFields(
            FieldMeta.of("Chr", "index", FieldType.varInt32),
            FieldMeta.of("Gene", "name", FieldType.string),
            FieldMeta.of("Gene", "numOfRNA", FieldType.varInt32),
            FieldMeta.of("RNA", "index", FieldType.varInt32),
            FieldMeta.of("RNA", "name", FieldType.string),
            FieldMeta.of("RNA", "strand", FieldType.varInt32),
            FieldMeta.of("RNA", "range", FieldType.intInterval),
            FieldMeta.of("RNA", "codingRange", FieldType.intInterval),
            FieldMeta.of("RNA", "exons", FieldType.int32List)
    );
    private static final IRecord record = new Record(GENOME_METAS);

    public GenomeSourceConvertor(LiveFile file, File outputDir) {
        this.file = file;
        this.outputDir = outputDir;
    }

    protected abstract IRecord covertLineToRecord(DList<Bytes> lineItems, IRecord record);

    @Override
    public GenomeSource convert() throws IOException {
        String name = file.name();
        if (name.endsWith(".ecc")) {
            // converted file
            ECCReader reader = new ECCReader(new ECCTable(file));
            header = SourceHeader.load(reader.getInputOption().getOptions());
            reader.close();
            return new GenomeSource(file, header);
        }
        // initial
        int indexOfFile = 0;
        this.header = new SourceHeader();
        ByteStream cache = new ByteStream();
        ReaderStream readerStream = new ReaderStream(file.openReaderStream());
        while (readerStream.readline(cache) != -1) {
            Bytes line = cache.asBytes(false);
            if (line.byteAt(0) == Constant.NUMBER_SIGN) {
                // header
                if (storeHeader) {
                    header.addColumn(cache.asBytes(false).toString());
                }
                indexOfFile++;
                cache.clear();
                continue;
            }
            break;
        }
        DList<IRecord> records = DList.init();
        File outputFile = new File(outputDir.getPath() + File.separator + file.name() + ".ecc");
        ECCWriter writer = new ECCOutputOption(outputFile).addFields(GENOME_METAS).instance();
        IRecord temRecord = writer.getRecord();
        DList<Bytes> line = DList.init();
        BytesSplitter splitter = new BytesSplitter(Constant.TAB);
        do {
            line.clear();
            splitter.init(cache.asBytes(false));
            while (splitter.hasNext()) line.add(splitter.next().detach());
            try {
                IRecord record = covertLineToRecord(line, temRecord.clone());
                records.add(record);
                int indexOfContig = record.get(0);
                header.count(Chromosome.get(indexOfContig), 1);
                HashMap<String, Integer> geneNameCount = contigGeneCountMap.get(indexOfContig);
                if (geneNameCount == null) {
                    geneNameCount = new HashMap<>();
                    contigGeneCountMap.put(indexOfContig, geneNameCount);
                }
                String tmpGeneName = record.get(1);
                geneNameCount.merge(tmpGeneName, 1, Integer::sum);
            } catch (Exception e) {
                throw new UnsupportedEncodingException("Encounter error when parsing " + indexOfFile + "'th line");
            }
            indexOfFile++;
            cache.clear();
        } while (readerStream.readline(cache) != -1);
        readerStream.close();
        // write data
        records.sort(comparator);
        HashMap<String, Integer> rnaIndexMap = new HashMap<>();
        int contigIndex = 0;
        writer.addOptions(header.save());
        while (!records.isEmpty()) {
            IRecord popRecord = records.popFirst();
            int tmpContigIndex = popRecord.get(0);
            if (tmpContigIndex != contigIndex) {
                contigGeneCountMap.get(contigIndex).clear();
                contigIndex = tmpContigIndex;
                rnaIndexMap.clear();
            }
            HashMap<String, Integer> geneNameCount = contigGeneCountMap.get(tmpContigIndex);
            String tmpGeneName = popRecord.get(1);
            Integer count = geneNameCount.get(tmpGeneName);
            if (count == 1) {
                geneNameCount.remove(tmpGeneName);
                popRecord.set(2, count).set(3, 0);
            } else {
                Integer curIndex = rnaIndexMap.get(tmpGeneName);
                if (curIndex == null) {
                    rnaIndexMap.put(tmpGeneName, 1);
                    popRecord.set(2, count).set(3, 0);
                } else {
                    popRecord.set(2, count).set(3, curIndex);
                    if (curIndex + 1 == count) {
                        geneNameCount.remove(tmpGeneName);
                        rnaIndexMap.remove(tmpGeneName);
                    } else {
                        rnaIndexMap.put(tmpGeneName, curIndex + 1);
                    }
                }
            }
            int i = header.covertToChromosomeIndexInSourceFrom(tmpContigIndex);
            popRecord.set(0, i);
            writer.write(popRecord);
        }
        writer.addOptions(header.save());
        writer.close();
        return new GenomeSource(LiveFile.of(outputFile.getAbsolutePath()), header);
    }

    public GenomeSourceConvertor storeHeader(boolean storeHeader) {
        this.storeHeader = storeHeader;
        return this;
    }

    public static class KGGGenomeSourceConvertor extends GenomeSourceConvertor {
        boolean gtfFile = false;

        private KGGGenomeSourceConvertor(LiveFile file, File outputDir) {
            super(file, outputDir);
        }

        public static KGGGenomeSourceConvertor of(LiveFile file, File outputDir) {
            return new KGGGenomeSourceConvertor(file, outputDir);
        }

        @Override
        public IRecord covertLineToRecord(DList<Bytes> lineItems, IRecord record) {
            int indexOfContig = Chromosome.get(lineItems.get(2).toString()).getIndex();
            String geneName = lineItems.get(12).toString();
            String rnaName = lineItems.get(1).toString();
            byte strand = lineItems.get(3).startsWith(Constant.ADD) ? (byte) 0 : (byte) 1;
            IntInterval range = new IntInterval(lineItems.get(4).parseTextToInt(), lineItems.get(5).parseTextToInt());
            IntInterval codingRange = new IntInterval(lineItems.get(6).parseTextToInt(), lineItems.get(7).parseTextToInt());
            // decode exons positions
            IntDList exonsStartList = IntDList.init();
            Iterator<Bytes> exonSplit1 = lineItems.get(9).trim().split(Constant.COMMA);
            while (exonSplit1.hasNext()) {
                Bytes item = exonSplit1.next().trim();
                if (item.length() == 0) {
                    continue;
                }
                exonsStartList.add(item.parseTextToInt());
            }

            IntDList exonsEndList = IntDList.init();
            Iterator<Bytes> exonSplit2 = lineItems.get(10).trim().split(Constant.COMMA);
            while (exonSplit2.hasNext()) {
                Bytes item = exonSplit2.next().trim();
                if (item.length() == 0) {
                    continue;
                }
                exonsEndList.add(item.parseTextToInt());
            }
            // finish decode
            int[] exonsStart = exonsStartList.toArray();
            int[] exonsEnd = exonsEndList.toArray();
            IntDList exons = IntDList.init(2 * exonsStart.length);
            for (int i = 0; i < 2 * exonsStart.length; i++) {
                if (i % 2 == 0) {
                    exons.set(i, exonsStart[i / 2]);
                } else {
                    exons.set(i, exonsEnd[i / 2]);
                }
            }
            return record.set(0, indexOfContig)
                    .set(1, geneName)
                    .set(2, -1)
                    .set(3, -1)
                    .set(4, rnaName)
                    .set(5, strand)
                    .set(6, range)
                    .set(7, codingRange)
                    .set(8, exons);
        }

        @Override
        public GenomeSource convert() throws IOException {
            if (gtfFile) {
                String tmpKggFile = FileUtils.getSubFile(outputDir.toString(), UUID.randomUUID() + ".txt");
                RefSeqGTFParser refSeqGTFParser = new RefSeqGTFParser()
                        .setGtfFile(file)
                        .setOutputKggFile(tmpKggFile);
                refSeqGTFParser.submit();
                String kggVersionFile = FileUtils.changeExtension(file.path(), "_kggseq_version.txt", FileUtils.getExtension(file.path()));
                new File(tmpKggFile).renameTo(new File(kggVersionFile));
                this.file = LiveFile.of(kggVersionFile);
            }
            return super.convert();
        }

        public KGGGenomeSourceConvertor isGTF() {
            this.gtfFile = true;
            return this;
        }
    }

    public static void main(String[] args) throws IOException {
        new KGGGenomeSourceConvertor(
                LiveFile.of("/Users/wenjiepeng/Desktop/SDFA3.0/annotation/annotation/resource/genome/kggseq_version.txt"),
                new File("/Users/wenjiepeng/Desktop/SDFA3.0/annotation/annotation/resource/genome/refGene/tmp")
        ).convert();
    }

}
