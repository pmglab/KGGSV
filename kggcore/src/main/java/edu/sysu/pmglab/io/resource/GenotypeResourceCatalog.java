package edu.sysu.pmglab.io.resource;

import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/**
 * Built-in 1KG population genotype packs: {@code resources.genotype.<pop>.<refG>}.
 */
public final class GenotypeResourceCatalog implements BuiltInResourceCatalog {

    public static final GenotypeResourceCatalog INSTANCE = new GenotypeResourceCatalog();

    private GenotypeResourceCatalog() {
    }

    @Override
    public String category() {
        return "genotype";
    }

    @Override
    public void register(Map<String, BuiltInResourceSpec> registry) {
        registerPopulation(registry, "hg19", "EUR", "SAS", "AFR", "AMR", "EAS");
        registerPopulation(registry, "hg38", "EUR", "SAS", "AFR", "AMR", "EAS");
    }

    private static void registerPopulation(Map<String, BuiltInResourceSpec> registry,
                                           String refGenome, String... populations) {
        for (String population : populations) {
            String pop = population.toLowerCase(Locale.ROOT);
            String alias = "resources.genotype." + pop + "." + refGenome;
            String packFileName = "1KG." + population + "." + refGenome + ".gecc.pack";
            registry.put(alias, new BuiltInResourceSpec(
                    alias,
                    "genotype",
                    refGenome,
                    List.of(
                            new BuiltInResourceFile(packFileName, packFileName),
                            new BuiltInResourceFile(packFileName + ".pix", packFileName + ".pix")
                    )
            ));
        }
    }
}
