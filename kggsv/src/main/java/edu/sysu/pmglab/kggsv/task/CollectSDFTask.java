package edu.sysu.pmglab.kggsv.task;


import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import edu.sysu.pmglab.io.InputPhenotypeFileSet;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kggsv.Utility;
import edu.sysu.pmglab.kggsv.setting.GeneralIOOptions;
import edu.sysu.pmglab.packer.PackedEntry;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.packer.writer.PackedEntryIndexer;
import edu.sysu.pmglab.packer.writer.PackedEntryWriter;
import edu.sysu.pmglab.progressbar.ProgressBar;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.StandardCopyOption;
import java.util.Optional;


public class CollectSDFTask implements ITask {

    public static final String SDF_PACKER_SUFFIX = "sv.base.hg38.pack";
    public static final String SDF_PACKER_PIX_SUFFIX = "sv.base.hg38.pack.pix";
    /**
     * 低于该条数时直接单线程写包，避免多份 Packer 索引的开销。
     */
    private static final int DIRECT_WRITE_THRESHOLD = 8000;
    /**
     * 限制同时打开的 Packer 份数，防止海量条目 × 多副本索引 OOM。
     */
    private static final int MAX_PARALLEL_READERS = 16;
    int threadNum;
    File outputFile;
    GeneralIOOptions inputsOptions;

    /**
     * 使用频率数据库进行过滤
     *
     * @param outputDir 输出数据文件夹, 由上层任务决定
     */
    public CollectSDFTask(GeneralIOOptions inputsOptions, File outputDir, boolean makeDir, int threadNum) {
        if (makeDir) {
            outputDir = FileUtils.getSubFile(outputDir, this.getClass().getSimpleName());
            outputDir.mkdirs();
        }
        this.threadNum = threadNum;
        this.inputsOptions = inputsOptions;
        this.outputFile = FileUtils.getSubFile(outputDir, SDF_PACKER_PIX_SUFFIX);
    }

    private IntDList generatePedIndivIndexesinPack(File packFile, LiveFile indexFile) throws IOException {
        IndexableSet<String> packSubjectIDs = new LinkedSet<>();
        Packer collectedPacker = new Packer().unpack(LiveFile.of(packFile.getCanonicalPath()), indexFile);
        int packSize = collectedPacker.size();
        for (int i = 0; i < packSize; i++) {
            String uid = collectedPacker.get(i).name();
            packSubjectIDs.add(uid);
        }
        IndexableSet<String> pedIndivs = GlobalPedIndividuals.getIndividuals().getUIDs();
        IntDList indexes = packSubjectIDs.findIndicesIn(pedIndivs);
        if (indexes == null) {
            indexes = IntDList.init(packSize);
            for (int i = 0; i < packSize; i++) {
                indexes.add(i);
            }
        }
        return indexes;
    }

    public void execute(Status status, Context context) throws Exception, Error {
        File inputFile = inputsOptions.getSVInputFileGroup().inputOnePack() ? new File(inputsOptions.getSVInputTypeGroup().getInputPackFile().path()) : context.cast("AnnotationBaseVariantSet");
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        if (updatedVariantSet == null) {
            updatedVariantSet = false;
        }
        InputPhenotypeFileSet pedPhenoFileSet = inputsOptions.getPhenotypeInputGroup().phenotypeFileSet;


        if (pedPhenoFileSet == null) {
            context.put("UpdatedBaseVariantSet", updatedVariantSet);
            context.put("AnnotationBaseVariantSet", inputFile);
            context.put("AnnotationBaseVariantSetIndex", LiveFile.of(inputFile + ".pix"));
            context.put("packIndivIndexesInPed", generatePedIndivIndexesinPack(inputFile, LiveFile.of(inputFile + ".pix")));
            context.put("UpdatedPhenotypeSet", false);
            return;
        }
        // TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), digest(pedPhenoFileSet.getFile()));
        GlobalPedIndividuals.append(pedPhenoFileSet);
        IndexableSet<String> uids = GlobalPedIndividuals.getIndividuals().getUIDs();
        String code = ITrack.digest(pedPhenoFileSet.hashCodeSetting(), uids.toString());
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(this.getClass().getName(), Utility.MD5File(inputFile), code);

        Optional<File> outputPathOpt = KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputFile = file);
        File origOutputFile = outputFile;

        if (!updatedVariantSet && this.outputFile.exists() && outputPathOpt.isPresent()) {
            context.put("UpdatedBaseVariantSet", false);
            context.put("UpdatedPhenotypeSet", false);
            context.put("AnnotationBaseVariantSet", inputFile);
            context.put("AnnotationBaseVariantSetIndex", LiveFile.of(outputFile.getCanonicalPath()));
            context.put("packIndivIndexesInPed", generatePedIndivIndexesinPack(inputFile, LiveFile.of(outputFile.getCanonicalPath())));
            return;
        }

        if (this.outputFile.exists()) {
            outputFile.delete();
        }
        try {
            final IntDList sampleIDsInPed = IntDList.init();

            // 解析表型文件
            Packer packer = new Packer().unpack(LiveFile.of(inputFile.getCanonicalPath()),
                    LiveFile.exists(inputFile + ".pix") ? LiveFile.of(inputFile + ".pix") : null);
            //System.out.println(convertedInputVariantFileSet.getGTB().getIndividuals());
            // System.out.println(GlobalPedIndividuals.getIndividuals());
            // local: b, c, d; global: a, b, c(2), d, e, f
            // sampleIDsInPed: -1, -1, 1, -1, -1, -1, -1
            // unavailableIDs: 0, 1, 3, 4, 5, 6
            // TODO: here we assume each file contains one subject
            IndexableSet<String> sdfIndivs = new LinkedSet<>();
            boolean noPedIndivs = GlobalPedIndividuals.noPedFileInput();
            for (int i = 0; i < packer.size(); i++) {
                String individualName = packer.get(i).name();
                sdfIndivs.add(individualName);
                if (noPedIndivs) {
                    GlobalPedIndividuals.appendIndividuals(individualName);
                }
            }


            IntDList sdfIDofPedSubsWork = GlobalPedIndividuals.getIndividuals().getUIDs().findIndicesIn(sdfIndivs);
            int subjectNum = GlobalPedIndividuals.size();
            if (sdfIDofPedSubsWork == null) {
                //It means the two sets are identical examples
                sdfIDofPedSubsWork = IntDList.init();
                for (int i = 0; i < subjectNum; i++) {
                    sdfIDofPedSubsWork.add(i);
                }
                //directly use the input file as the output file.
                outputFile = new File(inputFile + ".pix");
                Files.copy(outputFile.toPath(), origOutputFile.toPath(), StandardCopyOption.REPLACE_EXISTING);
            } else {
                int unavailableIDNum = 0;
                StringBuffer unavailableIDs = new StringBuffer();
                int size = sdfIDofPedSubsWork.size();
                uids = GlobalPedIndividuals.getIndividuals().getUIDs();
                int minimalShowNum = 10;
                for (int i = 0; i < size; i++) {
                    if (sdfIDofPedSubsWork.get(i) == -1) {
                        if (unavailableIDNum < minimalShowNum) {
                            unavailableIDs.append(uids.valueOf(i));
                            unavailableIDs.append(", ");
                        }
                        unavailableIDNum++;
                    }
                }
                if (unavailableIDNum > minimalShowNum) {
                    unavailableIDs.append("...");
                } else {
                    if (unavailableIDs.length() > 2) {
                        unavailableIDs.delete(unavailableIDs.length() - 2, unavailableIDs.length());
                    }
                }

                if (unavailableIDNum == subjectNum) {
                    KggAppRuntime.GlobalLogger.warn("All subject IDs in the ped-file are unavailable in SDF or VCF file! The program aborts.");
                    System.exit(-1);
                }
                if (!unavailableIDs.isEmpty()) {
                    // a, b, d, e, f (String)
                    KggAppRuntime.GlobalLogger.warn("The following {} subject IDs are unavailable in SDF or VCF file:\n{}", unavailableIDNum, unavailableIDs);
                }

                FieldSchema fields = new FieldSchema();
                //.addField("SDF Indexer", FieldType.bytecode);
                ProgressBar bar = new ProgressBar.Builder().setBarRenderer("Integrate SDF Speed", "file").setInitialMax(sdfIDofPedSubsWork.count(v -> v != -1)).start();

                PackedEntryIndexer indexer = new PackedEntryIndexer(outputFile, fields);
                IndexableSet<String> globalIndividuals = GlobalPedIndividuals.getIndividuals().getUIDs();

                for (int i = 0; i < packer.size(); i++) {
                    PackedEntry entry = (PackedEntry) packer.get(i);
                    // entry.setProperty("SDF Indexer", null);
                    indexer.add(entry, entry.cryptoMethod(), entry.cryptoKey(), globalIndividuals.contains(entry.name()));
                    bar.step(1);
                }
                indexer.close();
                bar.close();

//                long startTime = System.currentTimeMillis();  // 记录开始时间
//                PackedEntryWriter writer = new PackedEntryWriter(outputFile.getCanonicalPath(), false);
//                PackedEntryIndexer indexer1 = new PackedEntryIndexer(outputFile.getCanonicalPath() + ".pix", null);
//                for (int i = 0; i < subjectNum; i++) {
//                    int pi = sdfIDofPedSubsWork.get(i);
//                    if (pi == -1) {
//                        continue;
//                    }
//
//                    writer.add(packer.get(pi));
//                    indexer1.add(packer.get(pi));
//                    bar.step(1);
//                }
//                indexer1.close();
//                writer.close();
//                long endTime = System.currentTimeMillis();    // 记录结束时间
//                long elapsedMs = endTime - startTime;         // 计算耗时（毫秒）
//                System.out.println("构建耗时：" + elapsedMs + " ms");

                //Remove the subjects with unavailableIDs
                context.put("UpdatedBaseVariantSet", true);
            }
            final IntDList sdfIDofPedSubs = sdfIDofPedSubsWork;
            sampleIDsInPed.clear();

            for (int i = 0; i < subjectNum; i++) {
                if (sdfIDofPedSubs.get(i) == -1) {
                    continue;
                }
                sampleIDsInPed.add(i);
            }

            if (sampleIDsInPed.isEmpty()) {
                KggAppRuntime.GlobalLogger.error("No subject IDs are available in SDF or VCF file for analysis. The program is aborted");
                System.exit(-1);
            }
            context.put("SubjectNum", sampleIDsInPed.size());

            completeTaskResult.setOutputPath(origOutputFile);
            KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResult);
//            KggAppRuntime.GlobalLogger.info("{} variants are annotated with allele frequencies.", ECCTable.load(this.outputFile).numOfVariants());
            context.put("AnnotationBaseVariantSet", inputFile);

            context.put("packIndivIndexesInPed", generatePedIndivIndexesinPack(inputFile, LiveFile.of(outputFile.getCanonicalPath())));
            context.put("AnnotationBaseVariantSetIndex", LiveFile.of(outputFile.getCanonicalPath()));
            context.put("UpdatedPhenotypeSet", true);

        } catch (Exception e) {
            // outputFile.delete();
            throw new RuntimeException(e);
        }
    }

    public String digest(LiveFile pedFile) throws IOException {
        if (pedFile == null) {
            return ITrack.digest(".");
        }
        String sb = pedFile.name() + "," + pedFile.size() + "," + pedFile.lastModified();
        return ITrack.digest(sb);

    }
}