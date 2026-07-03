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
import edu.sysu.pmglab.sdfa.annotation.output.frame.GenomeSourceOutputFrame;
import edu.sysu.pmglab.sdfa.annotation.output.frame.IntervalSourceOutputFrame;
import edu.sysu.pmglab.sdfa.annotation.output.frame.SourceOutputFrame;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceIntervalTree;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRNARecord;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRecord;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.io.IOException;
import java.util.function.BiFunction;
import java.util.function.Function;

/**
 * @author Wenjie Peng
 * @create 2024-09-07 08:55
 * @description
 */
public class GenomeSource implements Source {
    int sourceID;
    final LiveFile file;
    final SourceHeader header;
    GenomeSourceOutputFrame frame;
    protected SourceIntervalTree tree;
    BiFunction<StandardDecompositionSV, IRecord, Boolean> furtherOverlap;


    public GenomeSource(LiveFile file, SourceHeader header) {
        this.file = file;
        this.header = header;
        this.tree = new SourceIntervalTree();
    }

    @Override
    public boolean contain(String contigName) {
        return header.chromosomePointerMap.containsKey(Chromosome.get(contigName));
    }

    @Override
    public void annotateContig(DList<StandardDecompositionSV> svs, String contig) {
        IntIntervalTree<SourceRecord> intervalTree = tree.getChrIntervalTree().get(contig);
        if (intervalTree==null||intervalTree.size() == 0){
            return;
        }
        for (int i = 0; i < svs.size(); i++) {
            StandardDecompositionSV item = svs.get(i);
            IntInterval coordinateInterval = item.getCoordinate().getCoordinateInterval();
            DList<SourceRecord> overlaps = intervalTree.getOverlaps(coordinateInterval.start(), coordinateInterval.end());
            int overlapSize = overlaps.size();
            if (overlapSize == 0) {
                continue;
            }
            int pointer;
            int min = Integer.MAX_VALUE;
            int max = Integer.MIN_VALUE;
            for (int j = 0; j < overlapSize; j++) {
                pointer = overlaps.get(j).getIndexOfFile();
                min = Math.min(pointer, min);
                max = Math.max(pointer, max);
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

    @Override
    public LiveFile getFile() {
        return file;
    }

    @Override
    public void buildIntervalTree() throws IOException {
        this.tree = new SourceIntervalTree();
        ECCTable table = new ECCTableLoader().addOptionsFrom(file, null).addRecordsFrom(file, null).build();
        ECCReader reader = new ECCInputOption(table, false)
                .addField("Chr@index")
                .addField("RNA@range")
                .instance();
        IRecord record = reader.getRecord();
        int lineIndex = 0;
        while (reader.read(record)) {
            Chromosome chromosomeBySourceIndex = header.getChromosomeBySourceIndex(record.get(0));
            String chrName = chromosomeBySourceIndex.getName();
            record.set(0, chromosomeBySourceIndex.getIndex());
            SourceRNARecord sourceRNARecord = SourceRNARecord.loadCoordinateFromPartialReader(record).setIndexOfFile(lineIndex++);
            sourceRNARecord.setChr(chrName);
            tree.update(chrName, sourceRNARecord);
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

    public BiFunction<StandardDecompositionSV, IRecord, Boolean> getFurtherOverlap() {
        return furtherOverlap;
    }

    public GenomeSource setFurtherOverlap(BiFunction<StandardDecompositionSV, IRecord, Boolean> furtherOverlap) {
        this.furtherOverlap = furtherOverlap;
        return this;
    }

    @Override
    public Function<IRecord, SourceRecord> getRecordToSourceFunction() {
        return SourceRNARecord::load;
    }

    @Override
    public int getSourceID() {
        return sourceID;
    }

    @Override
    public GenomeSource setSourceID(int sourceID) {
        this.sourceID = sourceID;
        return this;
    }

    @Override
    public Source setFrame(IntervalSourceOutputFrame frame) {
        return this;
    }

    public NAGFGenomeSource transfer() {
        NAGFGenomeSource returns = new NAGFGenomeSource(file, header).setSourceID(sourceID);
        returns.tree = tree;
        returns.furtherOverlap = furtherOverlap;
        returns.frame = frame;
        return returns;
    }

    public static class NAGFGenomeSource extends GenomeSource {

        public NAGFGenomeSource(LiveFile file, SourceHeader meta) {
            super(file, meta);
        }

        @Override
        public NAGFGenomeSource setSourceID(int sourceID) {
            super.setSourceID(sourceID);
            return this;
        }
    }

    public SourceIntervalTree getTree() {
        return tree;
    }

    @Override
    public void clearSourceContent() {
        tree = null;
    }
}
