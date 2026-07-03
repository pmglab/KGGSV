package edu.sysu.pmglab.kggsv.setting.command;

import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.annotation.source.SourceManager;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-11-25 15:38
 * @description
 */
public class AnnotationGroup {
    final String annotationGroupName = "Annotation Group";

    @Option(names = {"--annotation-resource-config", "-rrc"},
            group = annotationGroupName,
            description = "Specify the file path which contains annotation config.",
            documents = @DocItem(key = "Format", value = "--annotation-resource-config <config_path>")
    )
    public File refResourcesConfig;

    public String[] buildAnnotationParameters(int threads, File toBeAnnotatedFile, File outputDir) throws IOException {
        SourceManager.getManager().clearAllSources();
        DList<String> parameters = DList.init();
        parameters.add("annotate");
        parameters.add("--config");
        parameters.add(refResourcesConfig.getCanonicalPath());
        parameters.add("--threads");
        parameters.add(Integer.toString(threads));
        parameters.add("-file");
        parameters.add(toBeAnnotatedFile.getAbsolutePath());
        parameters.add("--output");
        parameters.add(outputDir.getAbsolutePath());
        return parameters.toArray(new String[0]);
    }
}
