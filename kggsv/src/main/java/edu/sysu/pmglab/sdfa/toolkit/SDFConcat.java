package edu.sysu.pmglab.sdfa.toolkit;

import ch.qos.logback.classic.Logger;
import edu.sysu.pmglab.easytools.container.sv.SDFManager;
import edu.sysu.pmglab.easytools.container.sv.SingleSDFManager;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.executor.Pipeline;
import edu.sysu.pmglab.executor.Workflow;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;
import edu.sysu.pmglab.sdfa.SDFHeader;
import edu.sysu.pmglab.sdfa.SDFReader;

import java.io.File;
import java.io.IOException;
import java.util.UUID;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.concurrent.atomic.AtomicInteger;

/**
 * @author Wenjie Peng
 * @create 2024-10-10 18:57
 * @description
 */
public class SDFConcat {
    int thread = 4;
    Logger logger;
    File outputPath;
    private int concatTime;
    boolean silent = false;
    boolean ignoreOutputLog = false;
    IndexableSet<String> individuals;
    private ConcurrentLinkedQueue<WrappedFile> concatQueue;

    private final File inputDir;
    private final File outputDir;

    final AtomicInteger concatCount = new AtomicInteger();
    final AtomicInteger concatRound = new AtomicInteger();

    public SDFConcat(DList<File> inputFileList, Object outputDir, String concatFileName) {
        this.inputDir = null;
        SDFManager.loadFromFileList(inputFileList.toArray(new File[0]));
        this.outputDir = new File(outputDir.toString());
        SDFManager.getInstance().setOutputDir(outputDir);
        this.concatQueue = new ConcurrentLinkedQueue<>();
        this.outputPath = FileUtils.getSubFile(this.outputDir, concatFileName);
    }

    public SDFConcat(File inputDir, Object outputDir) {
        this.inputDir = inputDir;
        this.outputDir = new File(outputDir.toString());
        this.outputPath = FileUtils.getSubFile(this.outputDir, "concat_result.sdf");
    }

    /**
     * return a flag in an int value:\n
     * -1: both SDF files is empty\n
     * 0: both SDF files are full and individuals are same\n
     * 1: the first SDF file is full in the same individuals, the second is empty\n
     * 2: the first SDF file is empty, the second is full in the same individuals
     *
     * @param reader1
     * @param reader2
     * @return int
     */
    private int check(SDFReader reader1, SDFReader reader2) {
        boolean check1 = reader1.remaining() != 0, check2 = reader2.remaining() != 0;
        if (!check1 && !check2) {
            // both are empty
            return -1;
        }
        if (check1 && check2) {
            // both are full
            synchronized (this.getClass()) {
                if (individuals == null) {
                    individuals = reader1.getIndividuals();
                }
            }
            return 0;
        }
        synchronized (this.getClass()) {
            if (individuals == null) {
                individuals = new LinkedSet<>((check1 ? reader1 : reader2).getIndividuals().asUnmodifiable());
            }
        }
        return check1 ? 1 : 2;
    }

    private File concat(SDFReader k, SDFReader v) throws IOException {
        ECCWriter writer = null;
        File outputFile = null;

        k.open();
        k.seek(0);
        SDFHeader kHeader = k.getHeader();

        v.open();
        v.seek(0);
        SDFHeader vHeader = v.getHeader();
        int indexOfCSVLocation = k.getReaderMode().indexOfCSVLocation();
        SDFHeader header = SDFHeader.mergeHeader(kHeader, vHeader);

        ECCReader kReader = k.getECCReader();
        ECCReader vReader = v.getECCReader();
        IRecord kRecord = kReader.getRecord();
        IRecord vRecord = vReader.getRecord();

        IntDList kCoordinateCache = IntDList.init(3);
        IntDList vCoordinateCache = IntDList.init(3);
        for (int i = 0; i < 3; i++) {
            kCoordinateCache.add(0);
            vCoordinateCache.add(0);
        }
        IntDList kCSVLocationCache = IntDList.init();
        IntDList vCSVLocationCache = IntDList.init();
        synchronized (this) {
            outputFile = FileUtils.getSubFile(outputDir, concatCount.getAndIncrement() + ".sdf");
        }
        writer = new ECCOutputOption(outputFile).addFields(kReader.getFields()).instance();
        IndexableSet<Chromosome> chromosomeSet = header.getLocalChromosomeSet();
        int numOfChromosomeSet = chromosomeSet.size();
        for (int i = 0; i < numOfChromosomeSet; i++) {
            Chromosome chromosome = chromosomeSet.valueOf(i);
            boolean kLimit = k.limit(chromosome) != null;
            boolean vLimit = v.limit(chromosome) != null;
            if (kLimit || vLimit) {
                if (kLimit && vLimit) {
                    //region both contain records of current contig
                    boolean kRead = kReader.read(kRecord);
                    boolean vRead = vReader.read(vRecord);
                    if (kRead && vRead) {
                        int compare;
                        IntDList kCoordinate;
                        IntDList vCoordinate;
                        while (true) {
                            // update chr index within coordinate
                            kCoordinate = kRecord.get(0);
                            vCoordinate = vRecord.get(0);
                            // update csv chr index list
                            IntDList kCSVLocation = kRecord.get(indexOfCSVLocation);
                            updateCSVLocation(kHeader, chromosomeSet, kRecord, kCSVLocation, kCSVLocationCache);
                            IntDList vCSVLocation = vRecord.get(indexOfCSVLocation);
                            updateCSVLocation(vHeader, chromosomeSet, vRecord, vCSVLocation, vCSVLocationCache);

                            compare = Integer.compare(kCoordinate.get(1), vCoordinate.get(1));
                            compare = compare == 0 ? Integer.compare(kCoordinate.get(2), vCoordinate.get(2)) : compare;
                            if (compare < 0) {
                                updateCoordinate(kHeader, chromosomeSet, kCoordinate, kCoordinateCache);
                                kRecord.set(0, kCoordinateCache);
                                writer.write(kRecord);
                                kRead = kReader.read(kRecord);
                                if (!kRead) {
                                    updateCoordinate(vHeader, chromosomeSet, vCoordinate, vCoordinateCache);
                                    vRecord.set(0, vCoordinateCache);
                                    writer.write(vRecord);
                                    while (vReader.read(vRecord)) {
                                        updateCoordinate(vHeader, chromosomeSet, vRecord.get(0), vCoordinateCache);
                                        vRecord.set(0, vCoordinateCache);
                                        writer.write(vRecord);
                                    }
                                    break;
                                }
                            } else {
                                updateCoordinate(vHeader, chromosomeSet, vCoordinate, vCoordinateCache);
                                vRecord.set(0, vCoordinateCache);
                                writer.write(vRecord);
                                vRead = vReader.read(vRecord);
                                if (!vRead) {
                                    updateCoordinate(kHeader, chromosomeSet, kCoordinate, kCoordinateCache);
                                    kRecord.set(0, kCoordinateCache);
                                    writer.write(kRecord);
                                    while (kReader.read(kRecord)) {
                                        updateCoordinate(kHeader, chromosomeSet, kRecord.get(0), kCoordinateCache);
                                        kRecord.set(0, kCoordinateCache);
                                        writer.write(kRecord);
                                    }
                                    break;
                                }
                            }
                        }
                    }
                    //endregion
                } else {
                    //region only one contain records of current contig
                    SDFReader tmp = kLimit ? k : v;
                    SDFHeader tmpHeader = tmp.getHeader();
                    ECCReader tmpReader = kLimit ? kReader : vReader;
                    IntDList coordCache = kLimit ? kCoordinateCache : vCoordinateCache;
                    IntDList csvCache = kLimit ? kCSVLocationCache : vCSVLocationCache;
                    IRecord record = tmpReader.getRecord();
                    while (tmpReader.read(record)) {
                        // update coordinate
                        IntDList coordinate = record.get(0);
                        updateCoordinate(tmpHeader, chromosomeSet, coordinate, coordCache);
                        record.set(0, coordCache);
                        // update csv location
                        IntDList csvLocation = record.get(indexOfCSVLocation);
                        updateCSVLocation(tmpHeader, chromosomeSet, record, csvLocation, csvCache);
                        writer.write(record);
                    }
                    //endregion
                }
            }
        }
        kReader.close();
        vReader.close();
        writer.addOptions(header.buildOptions(false, false, true));
        writer.close();
        return ((File) writer.getOutputOption().target().target());
    }

    public void submitTo(Workflow workflow) throws IOException {
        ProgressBar bar = null;
        prepare(workflow);
//        if (!silent && LogBackOptions.getRootLogger() != null) {
//            LogBackOptions.getRootLogger().info("The concat task will spend " + concatTime + " rounds to concatenate all into one.");
//        }
        DList<WrappedFile> currentRoundFiles = DList.init();
        do {
            if (concatQueue.size() >= 2) {
                bar = new ProgressBar.Builder()
                        .setTextRenderer("Start round " + concatRound.get() + " concat", "times")
                        .setInitialMax(concatQueue.size() / 2)
                        .start();
                concatRound.incrementAndGet();
            }
            while (concatQueue.size() >= 2) {
                WrappedFile k = concatQueue.poll();
                WrappedFile v = concatQueue.poll();
                if (concatRound.get() > 1) {
                    currentRoundFiles.add(k);
                    currentRoundFiles.add(v);
                }
                ProgressBar finalBar = bar;
                workflow.addTask((status, context) ->
                        {
                            SDFReader var1 = new SDFReader(k.file);
                            SDFReader var2 = new SDFReader(v.file);
                            int checkFlag = check(var1, var2);
                            if (checkFlag == 0) {
                                updateArray(concat(var1, var2), false);
                                var1.close();
                                var2.close();
                                var1 = null;
                                var2 = null;
                            } else {
                                LiveFile file1 = var1.getFile();
                                LiveFile file2 = var2.getFile();
                                var1.close();
                                var2.close();
                                var1 = null;
                                var2 = null;
                                synchronized (SDFConcat.class) {
                                    File outputFile = FileUtils.getSubFile(outputDir, concatCount.get() + ".sdf");
                                    switch (checkFlag) {
                                        case -1:
                                        case 1:
                                            // both is empty
                                            // first is full
                                            file1.copyFileTo(outputFile);
                                            updateArray(outputFile, false);
                                            break;
                                        case 2:
                                            // second is full
                                            file2.copyFileTo(outputFile);
                                            updateArray(outputFile, false);
                                            break;
                                        default:
                                            break;
                                    }
                                    concatCount.incrementAndGet();
                                }
                            }
                            if (!silent && LogBackOptions.getRootLogger() != null) {
                                finalBar.step(1);
                            }
                        }
                );
            }
            workflow.execute();
            workflow.clearTasks();
            if (bar != null) {
                bar.close();
            }
            // 在每轮合并后立即删除该轮使用的中间文件
            if (concatRound.get() > 1 && !currentRoundFiles.isEmpty()) {
                for (WrappedFile deleteFile : currentRoundFiles) {
                    if (!deleteFile.raw) {
                        FileUtils.delete(deleteFile.file.path());
                    }
                }
            }

        } while (concatQueue.size() != 1);
        WrappedFile file = concatQueue.poll();
        boolean successRename = new File(file.file.path()).renameTo(outputPath);
        if (!successRename) {
            outputPath = FileUtils.getSubFile(outputDir, UUID.randomUUID().toString());
            assert LogBackOptions.getRootLogger() != null;
            LogBackOptions.getRootLogger().warn("The concat task finishes and the result is stored at " + outputPath);
        }
        if (!ignoreOutputLog) {
            assert LogBackOptions.getRootLogger() != null;
            LogBackOptions.getRootLogger().info("The concat task finishes and the result is stored at " + outputPath);
        }

    }

    public void submit() throws IOException {
        submitTo(new Workflow(thread));
    }

    private synchronized void updateArray(File file, boolean raw) throws IOException {
        concatQueue.add(new WrappedFile(LiveFile.of(file.getAbsolutePath()), raw));
    }

    public SDFConcat threads(int thread) {
        this.thread = thread;
        return this;
    }

    public SDFConcat setLogger(Logger logger) {
        this.logger = logger;
        return this;
    }

    public SDFConcat silent(boolean silent) {
        this.silent = silent;
        return this;
    }

    private void updateCoordinate(SDFHeader rawHeader, IndexableSet<Chromosome> chromosomeSet, IntDList raw, IntDList replace) {
        Chromosome chromosome = rawHeader.convertLocalChromosomeIndex2ChromosomeName(raw.get(0));
        int index = chromosomeSet.indexOf(chromosome);
        replace.set(0, index);
        replace.set(1, raw.get(1));
        replace.set(2, raw.get(2));
    }

    private void updateCSVLocation(SDFHeader varHeader, IndexableSet<Chromosome> chromosomeSet, IRecord record, IntDList raw, IntDList replace) {
        replace.clear();
        if (!raw.isEmpty()) {
            for (int j = 1; j < raw.size(); j++) {
                int indexOfContigInRaw = raw.get(j);
                if (indexOfContigInRaw == -1) {
                    replace.add(-1);
                    continue;
                }
                Chromosome chromosome = varHeader.convertLocalChromosomeIndex2ChromosomeName(indexOfContigInRaw);
                replace.add(chromosomeSet.indexOf(chromosome));
            }
            record.set(SDFReaderMode.FULL.getReaderMode().indexOfCSVLocation(), replace);
        }
    }

    public File getOutputPath() {
        return outputPath;
    }

    private void prepare(Workflow workflow) {
        SDFManager sdsvManager = SDFManager.getInstance();
        if (sdsvManager == null && inputDir != null) {
            sdsvManager = SDFManager.of(inputDir).setOutputDir(outputDir);
        }
        if (sdsvManager == null) {
            throw new IllegalStateException("SDFManager is null");
        }
        concatQueue = new ConcurrentLinkedQueue<>();
        DList<Pipeline> pipelines = sdsvManager.parseToSDFFileTask();
        for (Pipeline pipeline : pipelines) {
            workflow.addTask(pipeline);
        }
        workflow.execute();
        workflow.clearTasks();
        for (SingleSDFManager singleFileSDSVManager : sdsvManager.getFileManagers()) {
            concatQueue.add(new WrappedFile(singleFileSDSVManager.getFile(), true));
        }
        concatTime = (int) (Math.log(concatQueue.size()) / Math.log(2)) + 1;
    }

    private static class WrappedFile {
        final boolean raw;
        final LiveFile file;

        public WrappedFile(LiveFile file, boolean raw) {
            this.file = file;
            this.raw = raw;
        }
    }

    public SDFConcat ignoreOutputLog() {
        this.ignoreOutputLog = true;
        return this;
    }
}
