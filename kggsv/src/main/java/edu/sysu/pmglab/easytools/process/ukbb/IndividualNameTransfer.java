package edu.sysu.pmglab.easytools.process.ukbb;

import ch.qos.logback.classic.Logger;
import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.commandparser.CommandProgram;
import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.container.indexable.ConcurrentLinkedSet;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.meta.ECCOptions;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.Workflow;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.ReaderStream;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.packer.TaggedFile;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.SDFHeader;

import java.io.File;
import java.io.IOException;
import java.util.HashMap;
import java.util.Iterator;

/**
 * @author Wenjie Peng
 * @create 2025-12-17 10:12
 * @description
 */
public class IndividualNameTransfer extends CommandProgram {
    @Option(names = {"--pack-file", "-pf"},
            description = "Specify the pack file path")
    public File pack;
    @Option(names = {"-output"},
            description = "Specify the output directory")
    public File output;
    @Option(names = {"--conversion-file", "-cf"},
            description = "Specify the conversion file path")
    public File conversionFile;
    @Option(names = {"--threads", "-t"},
            description = "Specify the number of parallel tasks",
            documents = @DocItem(key = "Default", value = "4"))
    public int threads = 4;

    public static void main(String[] args) throws IOException {
        Logger logger = LogBackOptions.getRootLogger();
        IndividualNameTransfer program = new IndividualNameTransfer();
        program.parse(args);
        // 准备转换文件
        HashMap<String, String> conversionFile = convert(program.conversionFile);
        // 准备读入pack
        Packer packer = new Packer().unpack(LiveFile.of(program.pack.getCanonicalPath()),
                LiveFile.exists(program.pack + ".pix") ? LiveFile.of(program.pack + ".pix") : null);
        logger.info("Start converting individual names");
        ProgressBar bar = new ProgressBar.Builder().setTextRenderer("Transfer individual speed", "packed file")
                .setInitialMax(packer.size())
                .start();
        // 准备输出pack
        File outputPath = FileUtils.getSubFile(program.output, program.pack.getName());
        Packer outputPacker = new Packer();

        Workflow workflow = new Workflow(program.threads);
        ConcurrentLinkedSet<String> invalidIndividualNames = new ConcurrentLinkedSet<>();
        int count = 0, total = 0;
        while (total < packer.size()) {
            int finalI = total;
            workflow.addTask(((status, context) -> {
                String convertedName = null;
                TaggedFile entry = packer.get(finalI);
                ECCReader reader = new ECCReader(new ECCTable(entry));
                IRecord record = reader.getRecord();
                ECCOptions option = reader.getInputOption().getOptions();
                ECCOptions writeOptions = new ECCOptions();
                for (ECCOptionItem item : option) {
                    if (!item.key().equals(SDFHeader.SDF_INDIVIDUAL)) {
                        writeOptions.add(item);
                    } else {
                        IndexableSet<String> individuals = item.value();
                        LinkedSet<String> newIndividuals = new LinkedSet<>();
                        convertedName = conversionFile.get(individuals.valueOf(0));
                        if (convertedName == null) {
                            reader.close();
                            bar.step(1);
                            invalidIndividualNames.add(individuals.valueOf(0));
                            return;
                        }
                        newIndividuals.add(convertedName);
                        writeOptions.add(new ECCOptionItem(
                                SDFHeader.SDF_INDIVIDUAL,
                                FieldType.stringIndexableSet,
                                newIndividuals
                        ));
                    }
                }
                ECCWriter writer = new ECCOutputOption(FileUtils.getSubFile(program.output, entry.name()))
                        .addFields(reader.getFields()).instance();
                while (reader.read(record)) {
                    writer.write(record);
                }
                writer.addOptions(writeOptions);
                writer.close();
                reader.close();
                String outputECCWriterPath = program.output.getAbsolutePath();
                outputPacker.add(TaggedFile.wrap(convertedName, LiveFile.of(outputECCWriterPath)));
                bar.step(1);
                FileUtils.delete(outputECCWriterPath);
            }));
            count++;
            total++; // 移动指针
            // 2. 检查是否凑够了一批
            if (count == program.threads) {
                workflow.execute();
                workflow.clearTasks();
                count = 0;
            }
        }
        if (count > 0) {
            workflow.execute();
            workflow.clearTasks();
        }
        bar.close();
        outputPacker.pack(outputPath.getCanonicalPath());
        if(!invalidIndividualNames.isEmpty())

        {
            logger.warn("Existing individual names could not be matched: \n{}", invalidIndividualNames);
        }
        logger.info("Finished converting individual names");
    }

    public static HashMap<String, String> convert(File conversionFile) throws IOException {
        ByteStream cache = new ByteStream();
        HashMap<String, String> res = new HashMap<>();
        ReaderStream reader = new ReaderStream(LiveFile.of(conversionFile.getAbsolutePath()).openReaderStream());
        while (reader.readline(cache) != -1) {
            Bytes line = cache.asBytes(false);
            Iterator<Bytes> items = line.split(Constant.TAB);
            while (items.hasNext()) {
                Bytes key = items.next().detach();
                Bytes value = items.next().detach();
                res.put(key.toString(), value.toString());
            }
            cache.clear();
        }
        reader.close();
        return res;
    }
}
