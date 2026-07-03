package edu.sysu.pmglab.kggsv.task.merge.individual.base;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.packer.TaggedFile;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;

import java.io.IOException;
import java.util.Iterator;
import java.util.LinkedHashMap;
import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2025-11-01 16:43
 * @description
 */
public class IndividualManager {
    Packer inputSDFPacker;
//    可通过 JVM 参数调缓存大小：
//
//            -Dkggsv.merge.readerCacheSize=1024（更省内存）
//            -Dkggsv.merge.readerCacheSize=4096（更偏速度）
//            -Dkggsv.merge.readerCacheSize=0（完全不缓存，最省内存）
//    在你 64G 机器上建议先试 1024 或 2048。
    private static final int DEFAULT_READER_CACHE_SIZE = 4096;
    private final LinkedHashMap<Integer, SDFReader> readerCache = new LinkedHashMap<>(256, 0.75f, true);
    private int maxCachedReaders = DEFAULT_READER_CACHE_SIZE;

    private static IndividualManager instance;

    private IndividualManager() {

    }

    public static IndividualManager init(Packer inputSDFPacker) {
        if (instance == null) {
            instance = new IndividualManager();
        }
        instance.inputSDFPacker = inputSDFPacker;
        String cacheSizeStr = System.getProperty("kggsv.merge.readerCacheSize");
        if (cacheSizeStr != null) {
            try {
                instance.maxCachedReaders = Math.max(0, Integer.parseInt(cacheSizeStr.trim()));
            } catch (NumberFormatException ignored) {
                instance.maxCachedReaders = DEFAULT_READER_CACHE_SIZE;
            }
        } else {
            instance.maxCachedReaders = DEFAULT_READER_CACHE_SIZE;
        }
        instance.clearReaderCache();
        return instance;
    }

    public static IndividualManager getInstance() {
        return instance;
    }

    public int sizeOfIndividual() {
        return inputSDFPacker == null ? 0 : inputSDFPacker.size();
    }

    public TaggedFile getSDFEntryByIndex(int index) {
        return inputSDFPacker.get(index);
    }

    public SDFReader acquireReaderByIndex(int index, SDFReaderMode mode) throws IOException {
        SDFReader cached;
        synchronized (readerCache) {
            cached = readerCache.remove(index);
        }
        if (cached != null) {
            cached.open(mode);
            return cached;
        }
        TaggedFile entry = inputSDFPacker.get(index);
        return new SDFReader(entry, mode);
    }

    public void releaseReaderByIndex(int index, SDFReader reader) {
        if (reader == null) {
            return;
        }
        try {
            reader.getCSVMarkerMap().clear();
            reader.close();
        } catch (IOException e) {
            throw new RuntimeException("Failed to release SDF reader at index " + index, e);
        }
        if (maxCachedReaders <= 0) {
            return;
        }
        synchronized (readerCache) {
            readerCache.put(index, reader);
            while (readerCache.size() > maxCachedReaders) {
                Iterator<Map.Entry<Integer, SDFReader>> it = readerCache.entrySet().iterator();
                if (!it.hasNext()) {
                    break;
                }
                it.next();
                it.remove();
            }
        }
    }

    public void clearReaderCache() {
        synchronized (readerCache) {
            for (SDFReader reader : readerCache.values()) {
                try {
                    reader.getCSVMarkerMap().clear();
                    if (!reader.isClosed()) {
                        reader.close();
                    }
                } catch (IOException ignored) {
                    // ignore cleanup exceptions
                }
            }
            readerCache.clear();
        }
    }

    public IndexableSet<String> getIndividuals() {
        int size = sizeOfIndividual();
        LinkedSet<String> individuals = new LinkedSet<>(size);
        for (int i = 0; i < size; i++) {
            TaggedFile entry = inputSDFPacker.get(i);
            individuals.add(entry.name());
        }
        return individuals;
    }
}
