package edu.sysu.pmglab.sdfa;

import edu.sysu.pmglab.container.indexable.IndexableMap;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.interval.LongInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCTableLoader;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.meta.ECCMetas;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.meta.ECCOptionUtils;
import edu.sysu.pmglab.ecc.meta.ECCOptions;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.target.PackedEntryTarget;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.packer.writer.PackerWriter;
import edu.sysu.pmglab.sdfa.genome.SV;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.reader.ISDFReaderMode;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;
import gnu.trove.map.hash.TIntObjectHashMap;
import gnu.trove.map.hash.TObjectIntHashMap;

import java.io.File;
import java.io.IOException;
import java.util.UUID;
import java.util.concurrent.locks.Lock;
import java.util.concurrent.locks.ReentrantLock;

/**
 * @author Wenjie Peng
 * @create 2025-07-14 07:47
 * @description
 */
public class SDFReader {
    long pointer;
    BoxRecord record;
    ECCReader reader;
    final LiveFile file;
    final ECCMetas meta;
    final SDFHeader header;
    final ECCTable emptyFieldTable;
    final SDFReaderOption option;
    private ISDFReaderMode readerMode;
    Lock lock = new ReentrantLock();
    TIntObjectHashMap<SV> CSVMarkerMap = new TIntObjectHashMap<>();

    private SDFReader(LiveFile file, ECCMetas meta, SDFHeader header, BoxRecord record,
                      SDFReaderOption option, ISDFReaderMode readerMode, ECCTable emptyFieldTable) {
        this.file = file;
        this.meta = meta;
        this.header = header;
        this.record = record;
        this.option = option;
        this.readerMode = readerMode;
        this.emptyFieldTable = emptyFieldTable;
    }

    public SDFReader(String file) throws IOException {
        this(LiveFile.of(file), null);
    }

    public SDFReader(LiveFile file) throws IOException {
        this(file, null);
    }

    public SDFReader(LiveFile file, SDFReaderMode readerMode) throws IOException {
        this.file = file;
        this.readerMode = readerMode == null ? SDFReaderMode.FULL.getReaderMode() : readerMode.getReaderMode();
        this.emptyFieldTable = new ECCTableLoader()
                .addOptionsFrom(file)
                .addRecordsFrom(file)
                .build();
        reader = new ECCInputOption(emptyFieldTable, false).addFields(this.readerMode.getMandatoryFields()).instance();
//                , (i, fieldMeta) -> this.readerMode.instance().getReaderMode().contains(fieldMeta));
        record = reader.getRecord();
        ECCInputOption inputOption = reader.getInputOption();
        meta = inputOption.getMetas();
        header = SDFHeader.load(inputOption.getOptions());
        option = new SDFReaderOption(header);
    }

    public SV readOneSV() throws IOException {
        SV sv;
        StandardDecompositionSV sdsv;
        while (reader.remaining() != 0) {
            reader.read(record);
            sdsv = readerMode.parse(record, option, header);
            if (sdsv.getCSVMarker() != -1) {
                int csvMarker = sdsv.getCSVMarker();
                lock.lock();
                sv = CSVMarkerMap.get(csvMarker);
                if (sv == null) {
                    CSVMarkerMap.put(csvMarker, sv);
                } else if (sv.completeCollection()) {
                    CSVMarkerMap.remove(csvMarker);
                    return sv;
                }
                lock.unlock();
                continue;
            }
            return sdsv.getParent();
        }
        return null;
    }

    public StandardDecompositionSV read() throws IOException {
        StandardDecompositionSV sdsv;
        if (reader.read(record)) {
            sdsv = readerMode.parse(record, option, header);
            if (sdsv.getCSVMarker() != -1) {
                lock.lock();
                int csvMarker = sdsv.getCSVMarker();
                SV sv = CSVMarkerMap.get(csvMarker);
                if (sv == null) {
                    CSVMarkerMap.put(csvMarker, sv);
                }
                lock.unlock();
            }
            return sdsv;
        }
        return null;
    }

    public IRecord readRecord() throws IOException {
        boolean read = reader.read(record);
        return read ? record : null;
    }

    public LongInterval range() {
        return this.reader.available();
    }

    public long numOfRecords() {
        return this.reader.getInputOption().numOfRecords();
    }

    public void seek(long variantIndex) throws IOException {
        this.reader.seek(variantIndex);
    }

    public long tell() {
        return this.reader.tell();
    }

    public LiveFile getFile() {
        return file;
    }

    public void close() throws IOException {
        this.pointer = reader.tell();
        this.record.clear();
        this.reader.close();
    }

    public ECCReader getECCReader() {
        return reader;
    }

    public long remaining() {
        return this.reader.remaining();
    }

    public boolean isClosed() {
        return this.reader.isClosed();
    }

    public SDFReader limit(long minPointer, long maxPointer) {
        this.reader.limit(minPointer, maxPointer);
        return this;
    }

    public SDFReader limit(Chromosome chromosome) throws IOException {
        IntInterval range = header.getRange(chromosome);
        if (range == null) {
            return null;
        }
        if (reader.isClosed()) {
            reader = new ECCInputOption(emptyFieldTable, false).addFields(
                    readerMode == null ? SDFReaderMode.FULL.getMandatoryFields() : readerMode.getMandatoryFields()
            ).instance();
        }
        int start = range.start();
        int end = range.end();
        if (end - start == 0) {
            return null;
        }
        reader.limit(range.start(), range.end());
        if (range.start() != reader.tell()) {
            reader.clearLimit();
            reader.limit(range.start(), range.end());
            reader.seek(range.start());
        }
        return this;
    }

    public SDFReader limit(String nameOfContig) throws IOException {
        return limit(Chromosome.get(nameOfContig));
    }

    public IndexableSet<String> getIndividuals() {
        return header.getIndividuals();
    }

    public SDFReader open() throws IOException {
        return open(readerMode.instance());
    }

    public SDFReader open(SDFReaderMode readerMode) throws IOException {
        if (readerMode == null) {
            throw new NullPointerException("ReaderMode can't be null");
        }
        if (readerMode.getReaderMode() == this.readerMode) {
            if (reader.isClosed()) {
                reader = new ECCInputOption(emptyFieldTable, false).addFields(
                        readerMode.getMandatoryFields()
                ).instance();
                record = reader.getRecord();
            }
        } else {
            reader.close();
            this.readerMode = readerMode.getReaderMode();
            reader = new ECCInputOption(emptyFieldTable, false).addFields(
                    readerMode.getMandatoryFields()
            ).instance();
            record = reader.getRecord();
            this.record = reader.getRecord();
        }
        return this;
    }

    public SDFHeader getHeader() {
        return header;
    }

    public void openLastWithLimit() throws IOException {
        open(readerMode.instance());
        reader.seek(pointer);
    }

    public DList<String> getValidContigNames() {
        IndexableMap<Chromosome, IntInterval> chromosomePointerRangeMap = header.chromosomePointerRangeMap;
        int size = chromosomePointerRangeMap.size();
        DList<String> validContigNames = DList.init(size);
        for (int i = 0; i < size; i++) {
            IntInterval range = chromosomePointerRangeMap.getByIndex(i);
            if (range != null && range.end() != range.start()) {
                validContigNames.add(chromosomePointerRangeMap.keyOfIndex(i).getName());
            }
        }
        return validContigNames;
    }

    public TIntObjectHashMap<SV> getCSVMarkerMap() {
        return CSVMarkerMap;
    }

    public SDFReader instancePart() {
        SDFReader sdfReader = new SDFReader(file, meta, header, reader.getRecord(), option, readerMode, emptyFieldTable);
        sdfReader.CSVMarkerMap = CSVMarkerMap;
        ECCTable table = new ECCTableLoader()
                .addRecordsFrom(file, null)
                .addOptionsFrom(file, null).build();
        sdfReader.reader = new ECCReader(table);
        return sdfReader;
    }

    public ECCMetas getMeta() {
        return meta;
    }

    public ISDFReaderMode getReaderMode() {
        return readerMode;
    }

    /**
     * 顺序扫描 ECC 中 {@code LOCATION@coordinate}，按当前表头中的染色体顺序重建连续的 {@code chromosomePointerRangeMap}，
     * 并写回文件头（可选覆盖原文件）。用于过滤/多路合并后，使各染色体记录区间与真实行数一致。
     * <p>
     * {@link #sortIfUnordered} 依赖已存在的区间图做分块排序，<b>不会</b>根据内容重新计算区间；若表头缺少区间应先调用本方法。
     */
    public static void refreshChromosomePointerRanges(String sdfFilePath, boolean cover) throws IOException {
        LiveFile liveFile = LiveFile.of(sdfFilePath);
        ECCReader countReader = new ECCReader(new ECCTable(liveFile));
        ECCInputOption countInputOption = countReader.getInputOption();
        SDFHeader header = SDFHeader.load(countInputOption.getOptions());
        IndexableSet<Chromosome> chrSet = header.getLocalChromosomeSet();
        if (chrSet == null || chrSet.isEmpty()) {
            countReader.close();
            return;
        }
        TObjectIntHashMap<Chromosome> counts = new TObjectIntHashMap<>();
        IRecord rec = countReader.getRecord();
        while (countReader.read(rec)) {
            IntDList coord = rec.get("LOCATION", "coordinate");
            if (coord == null || coord.size() < 1) {
                continue;
            }
            Chromosome c = header.convertLocalChromosomeIndex2ChromosomeName(coord.get(0));
            counts.adjustOrPutValue(c, 1, 1);
        }
        countReader.close();

        header.installContiguousChromosomeRangesFromCounts(counts);

        String[] excludeKeys = new String[chrSet.size() + 1];
        excludeKeys[0] = SDFHeader.SDF_CHR_SET;
        for (int i = 0; i < chrSet.size(); i++) {
            excludeKeys[i + 1] = chrSet.valueOf(i).getName();
        }
        ECCOptions merged = new ECCOptions();
        for (ECCOptionItem item : ECCOptionUtils.exclude(countInputOption.getOptions(), excludeKeys)) {
            merged.add(item);
        }
        for (ECCOptionItem item : header.buildChromosomeRangeOptionsOnly()) {
            merged.add(item);
        }

        File tmpOut = FileUtils.getSubFile(new File(sdfFilePath).getParentFile(), UUID.randomUUID().toString());
        ECCReader copyReader = new ECCReader(new ECCTable(liveFile));
        ECCInputOption copyInputOption = copyReader.getInputOption();
        ECCWriter writer = new ECCOutputOption(tmpOut).addFields(copyReader.getFields()).instance();
        writer.addMetas(copyInputOption.getMetas());
        writer.addOptions(merged);
        IRecord copyRec = copyReader.getRecord();
        while (copyReader.read(copyRec)) {
            writer.write(copyRec);
        }
        copyReader.close();
        writer.close();

        if (cover) {
            FileUtils.delete(sdfFilePath);
            FileUtils.rename(tmpOut, sdfFilePath);
        }
    }

    public static void main(String[] args) throws IOException {
        LiveFile file = LiveFile.of("packed:///data/MyJava/idea/kgg/data/fy23_1/sv.base.hg38.pack:FY23.Father.sniffles2.vcf.gz");
        new ECCTableLoader().addOptionsFrom(file)
                        .addMetasFrom(file)
                .build();
        System.out.println( new ECCTable(LiveFile.of("packed:///data/MyJava/idea/kgg/data/fy23_1/sv.base.hg38.pack:FY23.Father.sniffles2.vcf.gz")));;
    }
}
