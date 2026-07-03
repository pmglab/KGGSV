package edu.sysu.pmglab.sdfa.annotation.source;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCTableLoader;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.annotation.output.frame.IntervalSourceOutputFrame;
import edu.sysu.pmglab.sdfa.annotation.output.frame.SourceOutputFrame;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceIntervalTree;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRecord;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceSVRecord;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.io.IOException;
import java.util.function.BiFunction;
import java.util.function.Function;

/**
 * @author Wenjie Peng
 * @create 2024-09-07 08:55
 * @description
 */
public class SVSource implements Source {
    int sourceID;
    final LiveFile file;
    final SourceHeader header;
    private SourceIntervalTree tree;
    IntervalSourceOutputFrame frame;
    private BiFunction<StandardDecompositionSV, IRecord, Boolean> furtherOverlap;

    public SVSource(LiveFile file, SourceHeader meta) {
        this.file = file;
        this.header = meta;
    }

    @Override
    public LiveFile getFile() {
        return file;
    }

    @Override
    public void buildIntervalTree() throws IOException {
        this.tree = new SourceIntervalTree();
        ECCTable table = new ECCTableLoader().addRecordsFrom(file, null)
                .addOptionsFrom(file, null).build();
//        FieldMeta contigField = table.getField(0);
//        FieldMeta posField = table.getField(1);
//        FieldMeta endField = table.getField(2);
//        FieldMeta lenField = table.getField(3);
//        FieldMeta typeField = table.getField(4);
        ECCReader reader = new ECCInputOption(table, false)
                .addField(table.getField(0))
                .addField(table.getField(1))
                .addField(table.getField(2))
                .addField(table.getField(3))
                .addField(table.getField(4))
                .instance();
        IRecord record = reader.getRecord();
        int indexOfFile = 0;
        while (reader.read(record)) {
            SourceSVRecord svRecord = SourceSVRecord.loadCoordinate(record).setIndexOfFile(indexOfFile++);
            tree.update(header.nameOfContig(svRecord.getIndexOfContig()).getName(), svRecord);
        }
        reader.close();
        tree.asUnmodified();
    }

    @Override
    public SourceHeader getSourceMeta() {
        return header;
    }

    @Override
    public SourceOutputFrame getSourceOutputFrame() {
        return frame;
    }

    @Override
    public DList<SourceRecord> getOverlappedSourceRecords(StandardDecompositionSV sdsv) {
        return null;
    }

    @Override
    public boolean furtherRelated(StandardDecompositionSV sdsv, IRecord sourceRecord) {
        if (furtherOverlap == null) {
            return true;
        }
        return furtherOverlap.apply(sdsv, sourceRecord);
    }

    @Override
    public boolean contain(String contigName) {
        return header.chromosomePointerMap.containsKey(Chromosome.get(contigName));
    }

    @Override
    public void annotateContig(DList<StandardDecompositionSV> svs, String contig) {
        IntIntervalTree<SourceRecord> intervalTree = tree.getChrIntervalTree().get(contig);
        int min, max;
        int size = svs.size();
        for (int i = 0; i < size; i++) {
            min = Integer.MAX_VALUE;
            max = Integer.MIN_VALUE;
            StandardDecompositionSV item = svs.get(i);
            IntInterval coordinateInterval = item.getCoordinate().getCoordinateInterval();
            DList<SourceRecord> overlaps = intervalTree.getOverlaps(
                    coordinateInterval.start(), coordinateInterval.end()
            );
            if (overlaps.isEmpty()) {
                continue;
            }
            for (int j = 0; j < overlaps.size(); j++) {
                int indexOfFile = overlaps.get(j).getIndexOfFile();
                min = Math.min(min, indexOfFile);
                max = Math.max(max, indexOfFile);
            }
            IntDList annotationIndexes = (IntDList) item.getProperty(item.getAnnotationKey());
            annotationIndexes.set(sourceID * 2, min);
            annotationIndexes.set(sourceID * 2 + 1, max);
        }
    }

    @Override
    public Bytes encode(DList<SourceRecord> relatedSourceRecords) {
        return null;
    }

    public BiFunction<StandardDecompositionSV, IRecord, Boolean> getFurtherOverlap() {
        return furtherOverlap;
    }

    public SVSource setFurtherOverlap(BiFunction<StandardDecompositionSV, IRecord, Boolean> furtherOverlap) {
        this.furtherOverlap = furtherOverlap;
        return this;
    }

    @Override
    public Function<IRecord, SourceRecord> getRecordToSourceFunction() {
        return SourceSVRecord::load;
    }

    @Override
    public int getSourceID() {
        return sourceID;
    }

    @Override
    public SVSource setSourceID(int sourceID) {
        this.sourceID = sourceID;
        return this;
    }

    @Override
    public Source setFrame(IntervalSourceOutputFrame frame) {
        this.frame = frame;
        return this;
    }

    public SourceIntervalTree getTree() {
        return tree;
    }

    @Override
    public void clearSourceContent() {
        tree = null;
    }
}
