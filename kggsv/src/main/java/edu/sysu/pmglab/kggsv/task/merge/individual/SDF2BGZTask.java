package edu.sysu.pmglab.kggsv.task.merge.individual;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.constant.VCFConstant;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.writer.ChannelWriterStream;
import edu.sysu.pmglab.io.writer.WriterStream;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.kggsv.task.merge.individual.base.IndividualManager;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.SDFHeader;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.merge.output.GlobalMergeResultWriter;
import edu.sysu.pmglab.kggsv.Utility;

import java.io.File;
import java.io.IOException;
import java.util.Date;
import java.util.Optional;

/**
 * @author Wenjie Peng
 * @create 2025-11-29 22:37
 * @description
 */
public class SDF2BGZTask implements ITask {
    File outputBGZFile;
    final File outputDir;
    private static final String MERGED_BGZ_SUFFIX = "position_based_merge.vcf.bgz";

    public SDF2BGZTask(File outputDir) {
        this.outputDir = outputDir;
        this.outputBGZFile = FileUtils.getSubFile(outputDir, MERGED_BGZ_SUFFIX);
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        File mergedFile = (File) context.get(SDF2BGZTask.class);
        if (mergedFile == null || !mergedFile.exists()) {
            LogBackOptions.getRootLogger().error("SDF2BGZTask: merged file does not exist");
        }
        Boolean updatedVariantSet = context.cast("UpdatedBaseVariantSet");
        TaskTracker.TaskResult completeTaskResult = new TaskTracker.TaskResult(
                this.getClass().getName(),
                Utility.MD5File(mergedFile),
                outputBGZFile.getAbsolutePath()
        );
        Optional<File> outputPathOpt =  KggAppRuntime.globalTaskTracker().checkTask(completeTaskResult);
        outputPathOpt.ifPresent(file -> outputBGZFile = file);
        if (outputPathOpt.isPresent() && updatedVariantSet != null && !updatedVariantSet && outputBGZFile.exists()) {
//            context.put("UpdatedBaseVariantSet", true);
            context.put(SDF2BGZTask.class, this.outputBGZFile);
//            context.put("AnnotationBaseVariantSet", this.outputBGZFile);
            return;
        }
        ProgressBar bar = new ProgressBar.Builder()
                .setBarRenderer("Convert SDF file to BGZ file")
                .start();

        if (mergedFile.exists()) {
            ByteStream cache = new ByteStream();
            WriterStream writerStream = new WriterStream(new ChannelWriterStream(outputBGZFile));
            writeVCFHeaderTo(writerStream, cache);
            cache.clear();
            SDFReader reader = new SDFReader(LiveFile.of(mergedFile.getAbsolutePath()));
            SDFHeader header = reader.getHeader();
            StandardDecompositionSV sdsv;
            while ((sdsv = reader.read()) != null) {
                sdsv.toVCFRecord(header.getLocalINFOKeySet(), cache);
                cache.write(Constant.NEWLINE);
                writerStream.write(cache.asBytes(false));
                bar.step(1);
                cache.clear();
            }
            bar.close();
            reader.close();
            writerStream.close();
            LogBackOptions.getRootLogger().info("The BGZ file has stored at " + outputBGZFile.getAbsolutePath());
        }
        completeTaskResult.setOutputPath(this.outputBGZFile);
        KggAppRuntime.globalTaskTracker().recordTaskCompletion(completeTaskResult);
        context.put(SDF2BGZTask.class, this.outputBGZFile);
//        context.put("UpdatedBaseVariantSet", true);
//        context.put("AnnotationBaseVariantSet", this.outputBGZFile);
    }

    public void writeVCFHeaderTo(WriterStream writerStream, ByteStream cache) throws IOException {
        writerStream.write(ASCIIUtility.toASCII("##fileformat=VCFv4.1\n", Constant.CHAR_SET));
        writerStream.write(ASCIIUtility.toASCII("##source=sdfa\n", Constant.CHAR_SET));
        writerStream.write(ASCIIUtility.toASCII("##fileDate=" + new Date() + "\n", Constant.CHAR_SET));
        GlobalMergeResultWriter.HeaderContigConfig.writeContigTo(cache);
        writerStream.write(cache.asBytes(false));
        cache.clear();
        // 写INFO的ID
        String format = "##INFO=<ID=%s,Number=%s,Type=%s,Description=\"%s\">\n";
        writerStream.write(ASCIIUtility.toASCII(
                String.format(format, "SVTYPE", "1", "Integer", "Record the SV Type"),
                Constant.CHAR_SET)
        );
        writerStream.write(ASCIIUtility.toASCII(
                String.format(format, "END", "1", "Integer", "Record the End position of one merged SV"),
                Constant.CHAR_SET)
        );
        writerStream.write(ASCIIUtility.toASCII(
                String.format(format, "SVLEN", "1", "Integer", "Record the SV Length"),
                Constant.CHAR_SET)
        );
        writerStream.write(ASCIIUtility.toASCII(
                String.format(format, "AF", "1", "Float", "Record the SV Allele Frequency"),
                Constant.CHAR_SET)
        );
        writerStream.write(ASCIIUtility.toASCII(
                String.format(format, "CI_POS", "2", "Integer", "Record the Confidence Interval of Start Position for Merged SV Position"),
                Constant.CHAR_SET)
        );
        writerStream.write(ASCIIUtility.toASCII(
                String.format(format, "CI_END", "2", "Integer", "Record the Confidence Interval of End Position  for Merged SV Position"),
                Constant.CHAR_SET)
        );
        writerStream.write(ASCIIUtility.toASCII(
                String.format(format, "CI_LEN", "2", "Integer", "Record the Confidence Interval of Length  for Merged SV Position"),
                Constant.CHAR_SET)
        );
        writerStream.write(VCFConstant.VCF_HEADER);
        writerStream.write(Constant.TAB);
        IndexableSet<String> individuals = IndividualManager.getInstance().getIndividuals();
        int size = individuals.size(), endLoop = size - 1;
        for (int i = 0; i < individuals.size(); i++) {
            writerStream.write(ASCIIUtility.toASCII(individuals.valueOf(i), Constant.CHAR_SET));
            if (i == endLoop) {
                writerStream.write(Constant.NEWLINE);
            } else {
                writerStream.write(Constant.TAB);
            }
        }
    }
}
