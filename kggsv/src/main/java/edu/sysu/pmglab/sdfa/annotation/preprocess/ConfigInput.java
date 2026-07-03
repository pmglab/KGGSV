package edu.sysu.pmglab.sdfa.annotation.preprocess;

import ch.qos.logback.classic.Logger;
import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.Pipeline;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.ReaderStream;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.annotation.output.frame.IntervalSourceOutputFrame;
import edu.sysu.pmglab.sdfa.annotation.source.GenomeSource;
import edu.sysu.pmglab.sdfa.annotation.source.Source;
import edu.sysu.pmglab.sdfa.annotation.source.SourceManager;

import java.io.File;
import java.io.IOException;
import java.nio.file.Path;
import java.nio.file.Paths;

/**
 * @author Wenjie Peng
 * @create 2024-09-22 21:08
 * @description
 */
public class ConfigInput {
    LiveFile configPath;
    final File outputDir;
    boolean silent = false;
    private static final Bytes ANNOTATION_RESOURCE_BLOCK_HEADER = new Bytes("[[annotation]]");

    public ConfigInput(File outputDir, LiveFile configPath) {
        this.outputDir = outputDir;
        this.outputDir.mkdirs();
        this.configPath = configPath;
        AnnotationConfig.outputDir = this.outputDir;
    }

    /**
     * annotation resource prepare: load annotation resources and initialize to CCF files
     *
     * @return
     * @throws IOException
     */
    public DList<Pipeline> annotationResourcePrepareTasks() throws IOException {
        DList<Pipeline> tasks = DList.init();
        ByteStream cache = new ByteStream();
        Logger logger = LogBackOptions.getRootLogger();
        //region parse annotation config file
        ReaderStream readerStream = new ReaderStream(configPath.openReaderStream());
        DList<DList<Bytes>> configOfResources = DList.init();
        boolean hasNextContentInCurrBlock;
        AnnotationConfig.configFilePath = new File(configPath.path()).getCanonicalFile();
        while (cache.asBytes(false).startsWith(ANNOTATION_RESOURCE_BLOCK_HEADER) || readerStream.readline(cache) != -1) {
            cache.clear();
            DList<Bytes> annotation = DList.init();

            // collect block content
            while ((hasNextContentInCurrBlock = (readerStream.readline(cache) != -1))) {
                Bytes line = cache.asBytes(false);
                if (line.length() != 0 &&
                        line.byteAt(0) != Constant.NUMBER_SIGN &&
                        !cache.asBytes(false).startsWith(ANNOTATION_RESOURCE_BLOCK_HEADER)) {
                    annotation.add(cache.asBytes(true));
                    cache.clear();
                    continue;
                }
                cache.clear();
                break;
            }

            if (!annotation.isEmpty()) {
                configOfResources.add(annotation);
            }
            if (!hasNextContentInCurrBlock) {
                break;
            }
        }
        cache.close();
        readerStream.close();

        int numOfAnnotationBlocks = configOfResources.size();
        DList<AnnotationConfig> resourceConfigs = DList.init(numOfAnnotationBlocks);
        for (int i = 0; i < numOfAnnotationBlocks; i++) {
            resourceConfigs.add(new AnnotationConfig(configOfResources.get(i)));
        }
        //endregion
        if (!silent) {
            StringBuilder resourceOptions = new StringBuilder();
            resourceOptions.append("Collect ")
                    .append(numOfAnnotationBlocks)
                    .append(" annotation resources from config:\n");
            for (int i = 0; i < numOfAnnotationBlocks; i++) {
                resourceOptions.append(resourceConfigs.get(i).toString());
                if (i != numOfAnnotationBlocks - 1) {
                    resourceOptions.append("\n");
                }
            }
            logger.info(resourceOptions.toString());
            logger.info("Start to prepare annotation resources.");
            tasks.add(new Pipeline(true,(status, context) -> context.put(
                    ProgressBar.class,
                    new ProgressBar.Builder().setTextRenderer("Annotation Resource Parsing and Loading Speed", "file(s)")
                            .setInitialMax(numOfAnnotationBlocks).start()
            )));
        }
        for (int i = 0; i < numOfAnnotationBlocks; i++) {
            int finalI = i;
            tasks.add((new Pipeline(true,
                    (status, context) -> {
                        SourceManager.addSource(configPath, resourceConfigs.get(finalI).toSource());
                        Object o = context.get(ProgressBar.class);
                        if (!silent && o instanceof ProgressBar o1) {
                            o1.step(1);
                        }
                    })));
        }
        if (!silent) {
            tasks.add(new Pipeline(true, ((status, context) -> {
                Object o = context.get(ProgressBar.class);
                if (o != null) {
                    ((ProgressBar) o).close();
                }
            })));
        }
        return tasks;
    }

    static class AnnotationConfig {
        String type;
        // output dir has the same name with raw file
        LiveFile file;
        File loadFile;
        static int index = 1;
        static File outputDir;
        DList<Bytes> config;
        static File configFilePath;

        public AnnotationConfig(DList<Bytes> allConfigs) {
            // resource file
            Bytes fileConfig = allConfigs.get(0);
            try {
                String resourceFile = fileConfig.subBytes(5, fileConfig.length()).trim().toString();
                Path fullPath = Paths.get(resourceFile);
                if (!fullPath.isAbsolute()) {
                    fullPath = Paths.get(configFilePath.getAbsolutePath()).getParent().resolve(fullPath);
                }
                this.file = LiveFile.of(fullPath.normalize().toAbsolutePath().toFile().getAbsolutePath());
            } catch (IOException e) {
                throw new UnsupportedOperationException("Please check the file path: " + fileConfig);
            }
            loadFile = FileUtils.getSubFile(outputDir, file.name() + ".ecc");
            // resource type
            Bytes typeConfig = allConfigs.get(1).subBytes(5, allConfigs.get(1).length());
            this.type = typeConfig.toString();
            // resource output settings
            config = DList.init();
            for (int i = 2; i < allConfigs.size(); i++) {
                config.add(allConfigs.get(i));
            }
        }

        @Override
        public String toString() {
            StringBuilder builder = new StringBuilder();
            builder.append(index++);
            builder.append(".\t");
            builder.append(file.name());
            builder.append("\n\tType:\t");
            builder.append(type);
            if (!config.isEmpty()) {
                builder.append("\n\tConfig:\t");
                int size = config.size();
                for (int i = 0; i < size; i++) {
                    builder.append(config.get(i).toString());
                    if (i != size - 1) {
                        builder.append(';');
                    }
                }
            }
            return builder.toString();
        }

        public Source toSource() throws IOException {
            Source source = SourceConvertorFactory.createSourceConvertor(type, file, outputDir).convert();
            if (!(source instanceof GenomeSource)) {
                // configure the output format
                IntervalSourceOutputFrame frame = new IntervalSourceOutputFrame(source.getSourceMeta());
                for (int i = 0; i < config.size(); i++) {
                    frame.accept(config.get(i));
                }
                source.setFrame(frame);
            }
            return source;
        }
    }
}
