package edu.sysu.pmglab.io.resource;

import java.util.List;
import java.util.Map;

/**
 * Built-in transcription / gene-expression score files: {@code resources.transcription.<source>.<unit>}.
 */
public final class TranscriptionResourceCatalog implements BuiltInResourceCatalog {

    public static final TranscriptionResourceCatalog INSTANCE = new TranscriptionResourceCatalog();

    private TranscriptionResourceCatalog() {
    }

    @Override
    public String category() {
        return "transcription";
    }

    @Override
    public void register(Map<String, BuiltInResourceSpec> registry) {
        registerFile(registry, "resources.transcription.gtex.gene",
                "GTEx_v8_TMM_all.gene.meanSE.txt.gz");
        registerFile(registry, "resources.transcription.gtex.transcript",
                "GTEx_v8_TMM.transcript.meanSE.txt.gz");
    }

    private static void registerFile(Map<String, BuiltInResourceSpec> registry, String alias, String fileName) {
        registry.put(alias, new BuiltInResourceSpec(
                alias,
                "transcription",
                null,
                List.of(new BuiltInResourceFile(fileName, fileName))
        ));
    }
}
