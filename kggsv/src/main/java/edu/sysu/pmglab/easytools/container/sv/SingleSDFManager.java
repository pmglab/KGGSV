package edu.sysu.pmglab.easytools.container.sv;

import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.meta.ECCOptions;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.packer.PackedEntry;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.annotation.source.SourceManager;
import edu.sysu.pmglab.sdfa.genome.SVCoordinate;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;
import gnu.trove.map.hash.TIntObjectHashMap;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2024-09-08 20:11
 * @description
 */
public class SingleSDFManager {
    int index;
    LiveFile sdfFile;
    SDFReader reader;
    ECCWriter writer;
    LiveFile file;
    boolean fromPacker = false;
    SDFReaderMode readerMode;
    boolean annotated = false;
    DynamicIndexableMap<String, DList<StandardDecompositionSV>> chromosomeSDSVListMap;
    TIntObjectHashMap<DList<StandardDecompositionSV>> csvAssemble = new TIntObjectHashMap<>();

    public SingleSDFManager() {
        chromosomeSDSVListMap = new DynamicIndexableMap<>();
    }

    public static SingleSDFManager loadFromRawFile(LiveFile file){
        SingleSDFManager singleSDFManager = new SingleSDFManager();
        singleSDFManager.file = file;
        return singleSDFManager;
    }

    public static SingleSDFManager loadFromSDFFile(LiveFile file){
        SingleSDFManager singleSDFManager = new SingleSDFManager();
        singleSDFManager.sdfFile = file;
        singleSDFManager.fromPacker = file instanceof PackedEntry;
        return singleSDFManager;
    }

    public void loadWithInit() throws IOException {
        String contigName;
        StandardDecompositionSV sv;
        int preContigIndex = -1, currContigIndex;

        getReader().open();
        DList<StandardDecompositionSV> svs = DList.init();
        while ((sv = reader.read()) != null) {
            SVCoordinate coordinate = sv.getCoordinate();
            contigName = coordinate.getChromosomeName();
            currContigIndex = coordinate.getIndexOfChr();
            if (preContigIndex != currContigIndex) {
                svs = DList.init();
                preContigIndex = currContigIndex;
                chromosomeSDSVListMap.put(contigName, svs);
            }
            svs.add(sv);
            sv.initAnnotationIndexes(SourceManager.numOfSource());
        }
        reader.close();
    }

    public void load() throws IOException {
        int contigIndex = -1;
        getReader().open();
        StandardDecompositionSV sv;
        DList<StandardDecompositionSV> svs = DList.init();
        String contigName;
        while ((sv = reader.read()) != null) {
            int tmpContigIndex = sv.getCoordinate().getIndexOfChr();
            if (contigIndex != tmpContigIndex) {
                contigIndex = tmpContigIndex;
                contigName = Chromosome.get(tmpContigIndex).getName();
                svs = DList.init();
                chromosomeSDSVListMap.put(contigName, svs);
            }
            svs.add(sv);
        }
        reader.close();
    }

    public void writeTo(File file) throws IOException {
        IRecord record;
        setReader(getReader().open(SDFReaderMode.FULL));
        this.readerMode = SDFReaderMode.FULL;
        BoxRecord tmpRecord = reader.getECCReader().getRecord();
        writer = new ECCOutputOption(file).addFields(SDFReaderMode.FULL.getReaderMode().getMandatoryFields()).instance();
        int index = tmpRecord.indexOf("ANNOTATION_INDEX", "indexes");
        int contigSize = chromosomeSDSVListMap.size();
        for (int i = 0; i < contigSize; i++) {
            DList<StandardDecompositionSV> svs = chromosomeSDSVListMap.getByIndex(i);
            while (!svs.isEmpty()) {
                StandardDecompositionSV sv = svs.popFirst();
                record = reader.readRecord();
                IntDList annotationIndexes = sv.getAnnotationIndexes();
                record.set(index, annotationIndexes);
                writer.write(record);
                record.clear();
            }
        }
        chromosomeSDSVListMap.clear();
        ECCOptions options = reader.getHeader().buildOptions(false, false);
        writer.addOptions(options);
        reader.close();
        writer.close();
        writer = null;
    }

    public void clear() {
        reader = null;
    }

    public SDFReader getReader() {
        if (reader == null) {
            try {
                reader = new SDFReader(sdfFile, readerMode);
                reader.close();
            } catch (IOException e) {
                throw new RuntimeException(e);
            }
        }
        return reader;
    }

    public boolean needParse() {
        if (sdfFile == null) {
            return !file.name().endsWith(".sdf") && !file.name().endsWith(".ecc");
        } else {
            return false;
        }
    }

    public LiveFile getFile() {
        return file;
    }

    public SingleSDFManager setIndex(int indexOfFile) {
        this.index = indexOfFile;
        return this;
    }

    public SingleSDFManager setReader(SDFReader reader) {
        this.reader = reader;
        return this;
    }

    public DynamicIndexableMap<String, DList<StandardDecompositionSV>> getChromosomeSDSVListMap() {
        return chromosomeSDSVListMap;
    }

    public DList<StandardDecompositionSV> getSVsByContig(String contigName) {
        return chromosomeSDSVListMap.get(contigName);
    }

    public IndexableSet<String> getIndividuals() {
        if (reader == null) {
            try {
                SDFReader sdfReader = new SDFReader(sdfFile, SDFReaderMode.COORDINATE);
                IndexableSet<String> individuals = sdfReader.getIndividuals();
                sdfReader.close();
                return individuals;
            } catch (IOException e) {
                return null;
            }
        }
        return reader.getIndividuals();
    }

    public SingleSDFManager setSdfFile(LiveFile sdfFile) {
        this.sdfFile = sdfFile;
        return this;
    }

    public SingleSDFManager setReaderMode(SDFReaderMode readerMode) {
        this.readerMode = readerMode;
        return this;
    }

    public boolean isAnnotated() {
        return annotated;
    }

    public SingleSDFManager annotated() {
        this.annotated = true;
        return this;
    }

    public void clearReader() {
        reader = null;
    }

    public int getIndex() {
        return index;
    }

    public boolean isFromPacker() {
        return fromPacker;
    }
}
