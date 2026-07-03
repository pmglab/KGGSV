package edu.sysu.pmglab.io.resource;

import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.HTTPFile;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kgg.TaskTracker;
import edu.sysu.pmglab.utils.Downloader;

import java.io.File;
import java.io.IOException;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/**
 * Resolves built-in resource aliases of the form {@code resources.<category>.…} to cached local files.
 * <p>
 * Examples:
 * <ul>
 *   <li>{@code resources.genotype.eur.hg19} → 1KG.EUR.hg19.gecc.pack (+ .pix)</li>
 *   <li>{@code resources.transcription.gtex.gene} → GTEx_v8_TMM_all.gene.meanSE.txt.gz</li>
 * </ul>
 */
public final class BuiltInResources {

    public static final String ALIAS_PREFIX = "resources.";
    /** IDC KGG resource root; paths below mirror alias segments ({@code resources.<category>/…}). */
    public static final String RESOURCE_ROOT_URL =
            "https://idc.biosino.org/pmglab/resource/kgg/";

    public static final File CACHE_ROOT = TaskTracker.DEFAULT_CACHE;

    private static final List<BuiltInResourceCatalog> CATALOGS = List.of(
            GenotypeResourceCatalog.INSTANCE,
            TranscriptionResourceCatalog.INSTANCE
    );

    private static final Map<String, BuiltInResourceSpec> ALIAS_REGISTRY = buildRegistry();

    /** Resolved local primary path plus optional metadata inferred from the alias. */
    public record Resolved(String localPath, String refGenome, String category, String alias) {
    }

    private BuiltInResources() {
    }

    /**
     * If {@code filePath} is a known built-in alias, ensure associated files are cached locally
     * and return resolution metadata; otherwise {@code null}.
     */
    public static Resolved resolve(String filePath) throws IOException {
        if (filePath == null || filePath.isEmpty()) {
            return null;
        }
        String alias = normalizeAlias(filePath);
        if (!alias.startsWith(ALIAS_PREFIX)) {
            return null;
        }
        BuiltInResourceSpec spec = ALIAS_REGISTRY.get(alias);
        if (spec == null) {
            return null;
        }
        File cacheDir = categoryCacheDir(spec.category());
        String remoteBaseUrl = categoryRemoteBaseUrl(spec.category());
        for (BuiltInResourceFile file : spec.files()) {
            ensureCached(cacheDir, remoteBaseUrl, file.remoteFileName(),
                    new File(cacheDir, file.localFileName()));
        }
        File primary = new File(cacheDir, spec.primaryLocalFileName());
        KggAppRuntime.GlobalLogger.info("Using built-in resource {} (category={}, refG={}) -> {}",
                alias, spec.category(), spec.refGenome(), primary.getPath());
        return new Resolved(primary.getPath(), spec.refGenome(), spec.category(), alias);
    }

    /** Returns {@code hg19}/{@code hg38}/… inferred from a built-in alias, or {@code null}. */
    public static String inferRefGenome(String filePath) {
        if (filePath == null || filePath.isEmpty()) {
            return null;
        }
        String alias = normalizeAlias(filePath);
        if (!alias.startsWith(ALIAS_PREFIX)) {
            return null;
        }
        BuiltInResourceSpec spec = ALIAS_REGISTRY.get(alias);
        return spec == null ? null : spec.refGenome();
    }

    public static boolean isBuiltInAlias(String filePath) {
        if (filePath == null || filePath.isEmpty()) {
            return false;
        }
        String alias = normalizeAlias(filePath);
        return alias.startsWith(ALIAS_PREFIX) && ALIAS_REGISTRY.containsKey(alias);
    }

    private static File categoryCacheDir(String category) {
        return new File(CACHE_ROOT, categoryResourcePath(category));
    }

    private static String categoryRemoteBaseUrl(String category) {
        return RESOURCE_ROOT_URL + categoryResourcePath(category) + "/";
    }

    /** {@code resources.genotype} → {@code resources/genotype} for local/remote path alignment. */
    static String categoryResourcePath(String category) {
        return "resources/" + category;
    }

    private static void ensureCached(File cacheDir, String remoteBaseUrl,
                                     String remoteFileName, File localFile) throws IOException {
        if (!cacheDir.exists() && !cacheDir.mkdirs()) {
            throw new IOException("Cannot create cache directory: " + cacheDir.getPath());
        }
        String url = remoteBaseUrl + remoteFileName;
        //Downloader downloader = new Downloader(LiveFile.of(url), localFile);
        Downloader downloader = new Downloader(new HTTPFile(url, null, 30), localFile);

        downloader.setThreads(4);
        if (!localFile.exists() || downloader.compareTime() != 0) {
            KggAppRuntime.GlobalLogger.info("Downloading built-in resource {} -> {}", url, localFile.getPath());
            downloader.download();
        }
    }

    static String normalizeAlias(String filePath) {
        String trimmed = filePath.trim();
        String name = FileUtils.getName(trimmed);
        if (name.isEmpty()) {
            name = trimmed;
        }
        return name.toLowerCase(Locale.ROOT);
    }

    private static Map<String, BuiltInResourceSpec> buildRegistry() {
        Map<String, BuiltInResourceSpec> registry = new LinkedHashMap<>();
        for (BuiltInResourceCatalog catalog : CATALOGS) {
            catalog.register(registry);
        }
        return Map.copyOf(registry);
    }
}
