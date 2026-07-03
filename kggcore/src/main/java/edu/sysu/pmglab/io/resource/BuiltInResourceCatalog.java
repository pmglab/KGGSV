package edu.sysu.pmglab.io.resource;

import java.util.Map;

/**
 * Registers built-in resource aliases for one category (e.g. genotype, transcription).
 */
public interface BuiltInResourceCatalog {

    /** Category segment in aliases: {@code resources.<category>.…} */
    String category();

    void register(Map<String, BuiltInResourceSpec> registry);
}
