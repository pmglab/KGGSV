package edu.sysu.pmglab.kggsv.task.merge.individual.index;

import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.bin.BinManager;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.bin.ChromosomeBin;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.bin.CoordinateBin;
import edu.sysu.pmglab.sdfa.SDFReader;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.List;

/**
 * @author Wenjie Peng
 * @create 2025-10-31 00:08
 * @description
 */
public class IndexFile {
    String uid;
    boolean fix;
    int fileIndex;
    File indexFile;
    IndexFileHeader header;
    // 染色体 -> 索引
    DynamicIndexableMap<String, ChromosomeBin> chromosomeBinMap;

    private IndexFile() {
        chromosomeBinMap = new DynamicIndexableMap<>();
    }

    public static IndexFile initFromSDFReader(SDFReader sdfReader, File indexFile, String uid) {
        IndexFile instance = new IndexFile();
        instance.fix = false;
        instance.header = new IndexFileHeader();
        instance.chromosomeBinMap = new DynamicIndexableMap<>();
        instance.uid = uid;
        instance.indexFile = indexFile;
        return instance;
    }

    public static IndexFile initFromIndexFile(int fileIndex, LiveFile indexFile) throws IOException {
        IndexFile instance = new IndexFile();
        instance.fix = true;
        ECCReader reader = new ECCReader(new ECCTable(indexFile));
        BoxRecord record = reader.getRecord();
        instance.fileIndex = fileIndex;
        instance.uid = indexFile.name();
        instance.header = IndexFileHeader.parse(reader.getInputOption().getOptions());
        while (reader.read(record)) {
            String chromosome = record.get(0);
            CoordinateBin coordinateBin = CoordinateBin.loadFrom(record);
            ChromosomeBin chromosomeBin = instance.chromosomeBinMap.get(chromosome);
            if (chromosomeBin == null) {
                chromosomeBin = new ChromosomeBin();
                instance.chromosomeBinMap.put(chromosome, chromosomeBin);
            }
            chromosomeBin.add(coordinateBin);
        }
        DynamicIndexableMap<String, ChromosomeBin> chromosomeBinMap = instance.chromosomeBinMap;
        for (int i = 0; i < chromosomeBinMap.size(); i++) {
            ChromosomeBin chromosomeBin = chromosomeBinMap.getByIndex(i);
            if (chromosomeBin != null) {
                BinManager.setChromosomeMaxCoordinatePos(
                        chromosomeBinMap.keyOfIndex(i),
                        chromosomeBin.peek(chromosomeBin.size() - 1).getCoordinateEnd()
                );
            }
        }
        reader.close();
        return instance;
    }

    public void update(String chromosome, CoordinateBin coordinateBin) {
        if (!fix) {
            ChromosomeBin chromosomeBin = chromosomeBinMap.get(chromosome);
            if (chromosomeBin == null) {
                chromosomeBin = new ChromosomeBin();
                chromosomeBinMap.put(chromosome, chromosomeBin);
            }
            chromosomeBin.add(coordinateBin);
        }
    }

    public ChromosomeBin getChromosomeBin(String chromosome) {
        return chromosomeBinMap.get(chromosome);
    }

    public CoordinateBin popFirstCoordinateBin(String chromosome) {
        ChromosomeBin chromosomeBin = chromosomeBinMap.get(chromosome);
        if (chromosomeBin != null) {
            return chromosomeBin.popFirst();
        }
        return null;
    }

    public void insertFirst(String chromosome, CoordinateBin bin){
        ChromosomeBin chromosomeBin = chromosomeBinMap.get(chromosome);
        if (chromosomeBin != null) {
            chromosomeBin.insertFirst(bin);
        }
    }

    public List<String> getChromosomeNames() {
        int size = chromosomeBinMap.size();
        List<String> names = new ArrayList<>(size);
        for (int i = 0; i < size; i++) {
            names.add(chromosomeBinMap.keyOfIndex(i));
        }
        return names;
    }
}
