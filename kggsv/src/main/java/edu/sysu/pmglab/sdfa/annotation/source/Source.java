package edu.sysu.pmglab.sdfa.annotation.source;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.annotation.output.frame.IntervalSourceOutputFrame;
import edu.sysu.pmglab.sdfa.annotation.output.frame.SourceOutputFrame;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRecord;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.annotation.AnnotateTask;

import java.io.IOException;
import java.util.function.BiFunction;
import java.util.function.Function;

/**
 * @author Wenjie Peng
 * @create 2024-09-07 07:12
 * @description
 */
public interface Source extends AnnotateTask {
    IntDList NULL_ANNOTATION = IntDList.wrap(new int[]{-1, -1});

    int getSourceID();

    LiveFile getFile();

    SourceHeader getSourceMeta();

    SourceOutputFrame getSourceOutputFrame();

    void buildIntervalTree() throws IOException;

    BiFunction<StandardDecompositionSV, IRecord, Boolean> getFurtherOverlap();

    Source setFurtherOverlap(BiFunction<StandardDecompositionSV, IRecord, Boolean> furtherOverlapFunc);

    DList<SourceRecord> getOverlappedSourceRecords(StandardDecompositionSV sdsv);

    boolean furtherRelated(StandardDecompositionSV sdsv, IRecord record);

    Function<IRecord, SourceRecord> getRecordToSourceFunction();

    Source setSourceID(int sourceID);

    Source setFrame(IntervalSourceOutputFrame frame);

    void clearSourceContent();
}
