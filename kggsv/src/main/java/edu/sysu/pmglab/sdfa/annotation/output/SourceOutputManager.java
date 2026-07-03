package edu.sysu.pmglab.sdfa.annotation.output;

import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.container.sv.SDFManager;
import edu.sysu.pmglab.easytools.container.sv.SDSVCachedLoserTree;
import edu.sysu.pmglab.easytools.container.sv.SDSVLoserTree;
import edu.sysu.pmglab.easytools.container.sv.SingleSDFManager;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.io.bgzip.BGZIPWriterStream;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.annotation.source.GenomeSource;
import edu.sysu.pmglab.sdfa.annotation.source.Source;
import edu.sysu.pmglab.sdfa.annotation.source.SourceManager;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2024-09-13 01:45
 * @description
 */
public class SourceOutputManager {
    private static final byte[] header = "#FileIndex\tChr\tPos\tEnd\t".getBytes();
    private static int maxOutputRecord = 5;
    private static int sdsvRecordThreshold = 8192 / 2;
    private static int referenceRecordThreshold = 8194 * 4;
    private static SourceOutputManager instance;
    final File outputDir;
    int numOfSource;
    SDSVLoserTree loserTree;
    BGZIPWriterStream writeForSDFFiles;
    static String TEXT_ANNOTATION_RESULT_FILE_NAME;


    DList<SourceOutput> sourceOutputSet = DList.init();
    private DList<LiveFile> annotatedSDFFiles;

    private SourceOutputManager(File outputDir) {
        this.outputDir = outputDir;
    }

    public static synchronized SourceOutputManager init(File outputDir) {
        if (instance == null) {
            instance = new SourceOutputManager(outputDir);
        }
        return instance;
    }

    public static SourceOutputManager getInstance() {
        return instance;
    }

    public static void switchToWrite(SDFReaderMode readerMode) throws IOException {
        SourceManager.switchToWrite();
        buildLoserTree(readerMode);
        initOutputStream();
    }

    public synchronized static void addSourceOutput(Source source) throws IOException {
        if (instance != null) {
            instance.sourceOutputSet.add(SourceOutput.of(source));
            instance.numOfSource++;
            return;
        }
        throw new UnsupportedOperationException("Source output manager has not been init.");
    }

    /**
     * init annotated file list
     *
     * @param numOfSDFFiles
     */
    public static void numOfAnnotatedSDFFiles(int numOfSDFFiles) {
        DList<LiveFile> files = DList.init(numOfSDFFiles);
        for (int i = 0; i < numOfSDFFiles; i++) {
            files.add(null);
        }
        instance.annotatedSDFFiles = files;
    }

    public static void attachAnnotatedFile(int index, LiveFile annotatedSDF) {
        instance.annotatedSDFFiles.set(index, annotatedSDF);
    }

    private static void buildLoserTree(SDFReaderMode readerMode) throws IOException {
        instance.loserTree = new SDSVCachedLoserTree(instance.annotatedSDFFiles, readerMode);
    }

    private static void initOutputStream() throws IOException {
        File outputDir = instance.outputDir;
        File outputFile = FileUtils.getSubFile(outputDir, OutputFileNameSet.getOutputFileName());
        //WriterStream writerStream = new WriterStream(new ChannelWriterStream(outputFile));
        BGZIPWriterStream writerStream = new BGZIPWriterStream(outputFile);
        writeFileIDDetails(writerStream);
        writerStream.write(header);
        int size = instance.numOfSource;
        for (int i = 0; i < size; i++) {
            Bytes header = instance.sourceOutputSet.get(i).getHeader();
            writerStream.write(header);
            if (i != size - 1) {
                writerStream.write(Constant.TAB);
            } else {
                writerStream.write(Constant.NEWLINE);
            }
        }
        writerStream.flush();
        instance.writeForSDFFiles = writerStream;

    }

    private static void writeFileIDDetails(BGZIPWriterStream writerStream) throws IOException {
        LinkedSet<SingleSDFManager> fileManagers = SDFManager.getInstance().getFileManagers();
        int size = fileManagers.size();
        Bytes prefix = new Bytes("<fileID=");
        Bytes value = new Bytes("value=");
        for (int i = 0; i < size; i++) {
            SingleSDFManager singleFileSDSVManager = fileManagers.valueOf(i);
            String path = singleFileSDSVManager.getFile().path();
            writerStream.write(Constant.DOUBLE_NUMBER_SIGN);
            writerStream.write(prefix);
            writerStream.write(ASCIIUtility.toASCII(i));
            writerStream.write(ASCIIUtility.toASCII(", ", Constant.CHAR_SET));
            writerStream.write(value);
            writerStream.write(ASCIIUtility.toASCII(path, Constant.CHAR_SET));
            writerStream.write(Constant.GREATER_THAN_SIGN);
            writerStream.write(Constant.NEWLINE);
        }
    }

    public static String getTextAnnotationResultFileName() {
        return TEXT_ANNOTATION_RESULT_FILE_NAME;
    }

    public static void setTextAnnotationResultFileName(String textAnnotationResultFileName) {
        SourceOutputManager.TEXT_ANNOTATION_RESULT_FILE_NAME = textAnnotationResultFileName;
    }

    public static void setMaxOutputRecord(int maxOutputRecord) {
        SourceOutputManager.maxOutputRecord = maxOutputRecord;
    }

    public void partialOutput() throws IOException {
        int sizeOfSDSV;
        boolean successLoad;
        IntDList fileIDList = IntDList.init();
        ByteStream lineWriter = new ByteStream();
        DList<StandardDecompositionSV> collectedSDSVList = DList.init();
        this.numOfSource = SourceManager.numOfSource();
        ProgressBar bar = new ProgressBar.Builder().setTextRenderer("Output Speed", "SVs").start();
        while (true) {
            successLoad = sdsvRecordThreshold - collectedSDSVList.size() != 0;
            successLoad = successLoad && loserTree.getMinRecords(
                    sdsvRecordThreshold - collectedSDSVList.size(),
                    collectedSDSVList, fileIDList, sourceOutputSet
            );
            sizeOfSDSV = collectedSDSVList.size();
            if (!successLoad && sizeOfSDSV == 0) {
                // finish outputting
                break;
            }
            if (successLoad) {
                boolean belowThreshold = checkReferenceRecords(referenceRecordThreshold);
                if (belowThreshold && sizeOfSDSV != sdsvRecordThreshold) {
                    // number of reference files and SV records did not reach the threshold
                    continue;
                }
            }
            collectReferenceRecords();
            for (int i = 0; i < sizeOfSDSV; i++) {
                int fileID = fileIDList.get(i);
                StandardDecompositionSV sdsv = collectedSDSVList.get(i).setFileIndex(fileID);
                lineWriter.clear();
                sdsv.writeCoordinateWithFileIndexTo(lineWriter);
                lineWriter.write(Constant.TAB);
                IntDList annotationIndex = sdsv.getAnnotationIndexes();
                for (int j = 0; j < numOfSource; j++) {
                    SourceOutput sourceOutput = sourceOutputSet.get(j);
                    sourceOutput.writeAnnotation(sdsv, lineWriter, annotationIndex.get(2 * j), annotationIndex.get(2 * j + 1));
                    if (j != numOfSource - 1) {
                        lineWriter.write(Constant.TAB);
                    }
                }
                bar.step(1);
                lineWriter.write(Constant.NEWLINE);
                writeForSDFFiles.write(lineWriter.asBytes(false));
            }
            fileIDList.clear();
            collectedSDSVList.clear();
        }
        bar.close();
        writeForSDFFiles.close();
    }

    private boolean checkReferenceRecords(int numOfSourceRecords) {
        int num = 0;
        for (int i = 0; i < sourceOutputSet.size(); i++) {
            num += sourceOutputSet.get(i).numOfNeededRecords();
        }
        return num < numOfSourceRecords;
    }

    private void collectReferenceRecords() throws IOException {
        for (SourceOutput sourceOutput : sourceOutputSet) {
            sourceOutput.mapPointer();
        }
    }

    public void switchToNAGF() {
        SourceManager manager = SourceManager.getManager();
        Source source = manager.getSourceByIndex(0);
        if (source instanceof GenomeSource) {
            manager.clearAllSources();
            manager.addExtraSource(((GenomeSource) source).transfer());
        }
    }
}
