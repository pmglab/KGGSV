package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.GenomicFileType;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.option.OutputOptions;
import edu.sysu.pmglab.kgg.setting.ToolOptionsSetting;
import edu.sysu.pmglab.utils.ShellUtils;

import java.io.File;
import java.io.IOException;

/**
 * 输出数据到 TSV 文件
 */
public class RunOtherToolTask implements ITask {
    /**
     * 输出文件
     */
    final File outputFile;
    GenomicFileType format;
    ToolOptionsSetting plinkOptionsSet;
    ToolOptionsSetting gctaOptionsSet;
    ToolOptionsSetting plink2OptionsSet;
    /**
     * 筛选的字段
     */
    String[] otherOutputFields;
    public RunOtherToolTask(OutputOptions outputOptions, File workSpace) {
        this.outputFile = FileUtils.getSubFile(workSpace, OutputFileNameSet.getAnnotationFileName());
        this.format = outputOptions.outputGtyFormat;
        this.plinkOptionsSet = outputOptions.plinkOptionsSet;
        this.plink2OptionsSet = outputOptions.plink2OptionsSet;
        this.gctaOptionsSet = outputOptions.gctaOptionsSet;
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        ITrack track = context.getTracker();

        ECCTable inputManager = new ECCTable((File) context.cast("AnnotationBaseVariantFile"));
        String outputPath = outputFile.getCanonicalPath();
        outputPath = outputPath.substring(0, outputPath.length() - 4);

        if (!this.outputFile.exists() || !track.contains(digest(inputManager, this.outputFile))) {
            if (inputManager.numOfRecords() == 0) {
                KggAppRuntime.GlobalLogger.info("No variants are retained for output finally!");
                return;
            }

            String gtyFilePath = FileUtils.getSubFile(outputFile.getParentFile().getCanonicalPath() + "/GenerateAnnotationBaseTask0/", OutputFileNameSet.getAnnotationGtyFileName());
            ECCTable gtyManger = new ECCTable(gtyFilePath);
            if (plinkOptionsSet != null) {
                String cmd = plinkOptionsSet.getAppPath() + " --bfile " + outputPath + " --out " + outputPath + " " + plinkOptionsSet.getOptions();
                int statueCode = ShellUtils.execute(cmd);
//    StringFormatter formatter = new StringFormatter("plink2 {input} --glm xxx");
//    System.out.println(formatter.format("input", "./output").toString());
            }
            if (gctaOptionsSet != null) {
                String cmd = gctaOptionsSet.getAppPath() + " --bfile " + outputPath + " --out " + outputPath + " " + gctaOptionsSet.getOptions();
                int statueCode = ShellUtils.execute(cmd);
            }
            if (plink2OptionsSet != null) {
                String cmd = plink2OptionsSet.getAppPath() + " --pfile " + outputPath + " --out " + outputPath + " " + plink2OptionsSet.getOptions();
                int statueCode = ShellUtils.execute(cmd);

            }


            track.add(this.getClass().getName(), digest(inputManager, this.outputFile));
            //KggAppRuntime.GlobalLogger.info("{} retained variants' genotypes of {} subjects are saved in {} with {} format.", inputManager.numOfRecords(), gtyManger.getIndividuals().size(), outputPath, format);
        }


    }

    private String digest(ECCTable inputManager, File outputFile) throws IOException {
        StringBuilder stringBuilder = new StringBuilder();

        stringBuilder.append(inputManager.toString()).append("|");
        stringBuilder.append(outputFile.getCanonicalPath()).append("|");
        stringBuilder.append(outputFile.length()).append("|");
        stringBuilder.append(outputFile.lastModified());

        return stringBuilder.toString();
    }
}
