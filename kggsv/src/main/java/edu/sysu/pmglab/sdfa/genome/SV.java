package edu.sysu.pmglab.sdfa.genome;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.constant.SDFConstant;
import edu.sysu.pmglab.easytools.constant.VCFConstant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.indexable.ConcurrentLinkedSet;
import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;

import java.util.Iterator;
import java.util.Map;
import java.util.NoSuchElementException;

/**
 * @author Wenjie Peng
 * @create 2025-07-11 08:54
 * @description
 */
public class SV implements Iterator<StandardDecompositionSV>, Comparable<SV> {
    int index = -1;
    int fileIndex = -1;
    int CSVMarker = -1;
    IGenotypes genotypes;
    Map<String, Object> property;

    Chromosome[] chromosomes;
    DList<StandardDecompositionSV> standardDecompositionSVList;

    private static final IndexableSet<String> FIELDS = new ConcurrentLinkedSet<>();

    public SV(StandardDecompositionSV... standardDecompositionSVs) {
        if (standardDecompositionSVs == null) {
            throw new IllegalArgumentException("Empty list can't be passed in.");
        }
        int size = standardDecompositionSVs.length;

        this.standardDecompositionSVList = DList.wrap(standardDecompositionSVs);
        boolean isCSV = size != 1;
        this.chromosomes = isCSV ? new Chromosome[size] : null;
        for (int i = 0; i < size; i++) {
            standardDecompositionSVs[i].setParent(this);
            if (isCSV) {
                chromosomes[i] = standardDecompositionSVs[i].getCoordinate().chromosome;
            }
        }
    }

    public SV(Chromosome[] spanChromosomes, int CSVMarker, StandardDecompositionSV sdsv, int index) {
        if (spanChromosomes == null) {
            standardDecompositionSVList = DList.init(1);
            standardDecompositionSVList.add(sdsv);
        } else {
            chromosomes = spanChromosomes;
            int size = spanChromosomes.length;
            standardDecompositionSVList = DList.wrap(new StandardDecompositionSV[size]);
            standardDecompositionSVList.set(index, sdsv);
            setCSVMarker(CSVMarker);
        }
    }


    static {
        SV.addPropertyKey(VCFConstant.ID);
        SV.addPropertyKey(VCFConstant.REF);
        SV.addPropertyKey(VCFConstant.ALT);
        SV.addPropertyKey(VCFConstant.QUAL);
        SV.addPropertyKey(VCFConstant.INFO);
        SV.addPropertyKey(VCFConstant.FILTER);
        SV.addPropertyKey(VCFConstant.FORMAT);
        SV.addPropertyKey(SDFConstant.GT_METRICS);
        SV.addPropertyKey(SDFConstant.CSV_LOCATION);
        SV.addPropertyKey(SDFConstant.ANNOTATION_INDEXES);
        SV.addPropertyKey(SDFConstant.ANNOTATION_INDEXES_0);
        SV.addPropertyKey(SDFConstant.ANNOTATION_INDEXES_1);
        SV.addPropertyKey(SDFConstant.ANNOTATION_INDEXES_2);
    }

    @Override
    public boolean hasNext() {
        // 检查当前位置是否小于数组长度
        return index < standardDecompositionSVList.size();
    }

    @Override
    public StandardDecompositionSV next() {
        // 检查是否有下一个元素
        if (!hasNext()) {
            throw new NoSuchElementException("No more elements to iterate");
        }
        // 返回当前元素并将位置后移
        return standardDecompositionSVList.get(index++);
    }

    public StandardDecompositionSV get(int index) {
        return standardDecompositionSVList.get(index);
    }

    public int size() {
        return standardDecompositionSVList.size();
    }

    public SV sort() {
        if (standardDecompositionSVList.size() != 1) {
            standardDecompositionSVList.sort(StandardDecompositionSV::compareTo);
        }
        return this;
    }

    public int getFileIndex() {
        return fileIndex;
    }

    public int getCSVMarker() {
        return CSVMarker;
    }

    public SV setProperty(String key, Object value) {
        if (this.property == null) {
            if (value == null) {
                return this;
            }
            this.property = new DynamicIndexableMap<>(FIELDS);
        }

        if (value == null && !this.property.containsKey(key)) {
            return this;
        } else {
            this.property.put(key, value);
            return this;
        }
    }

    public Object getProperty(String key) {
        if (property == null) {
            return null;
        }
        return property.get(key);
    }

    public boolean isCSV() {
        return standardDecompositionSVList.size() != 1;
    }

    public SV set(IGenotypes genotypes) {
        this.genotypes = genotypes;
        return this;
    }

    public IGenotypes getGenotypes() {
        return genotypes;
    }

    public SV setGenotypes(IGenotypes genotypes) {
        this.genotypes = genotypes;
        return this;
    }

    public SV setFileIndex(int fileIndex) {
        this.fileIndex = fileIndex;
        return this;
    }

    public Chromosome getChromosome(int index) {
        return standardDecompositionSVList.get(index).getCoordinate().getChromosome();
    }

    public DList<StandardDecompositionSV> getStandardDecompositionSVList() {
        return standardDecompositionSVList;
    }

    public void addSDSV(StandardDecompositionSV sdsv) {
        this.standardDecompositionSVList.add(sdsv);
        sdsv.setParent(this);
    }

    public SV setCSVMarker(int CSVMarker) {
        this.CSVMarker = CSVMarker;
        return this;
    }

    public SVCoordinate getCoordinate(int index) {
        return standardDecompositionSVList.get(index).getCoordinate();
    }

    public static void addPropertyKey(String key) {
        FIELDS.add(key);
    }

    public int indexOf(StandardDecompositionSV sdsv) {
        if (CSVMarker == -1) {
            return -1;
        }
        for (int i = 0; i < standardDecompositionSVList.size(); i++) {
            if (sdsv == standardDecompositionSVList.get(i)) {
                return i;
            }
        }
        return Integer.MAX_VALUE;
    }

    public String toVCFRecord() {
        StandardDecompositionSV firstSubSV = standardDecompositionSVList.get(0);
        return firstSubSV.getCoordinate().getChromosomeName() +
                firstSubSV.getCoordinate().getPos() +
                property.get("ID") == null ? "." : property.get("ID").toString() +
                property.get("REF") == null ? "." : property.get("REF").toString() +
                property.get("QUAL") == null ? "." : property.get("QUAL").toString() +
                property.get("FILTER") == null ? "." : property.get("FILTER").toString() +
                property.get("INFO") == null ? "." : property.get("INFO").toString() +
                property.get("FORMAT") == null ? "." : property.get("FORMAT").toString() +
                genotypes == null || genotypes.size() == 0 ? "./." : genotypes.toString();
    }

    public boolean completeCollection() {
        int size = standardDecompositionSVList.size();
        if (size == 1) {
            return true;
        }
        for (int i = 0; i < size; i++) {
            if (standardDecompositionSVList.get(i) == null) {
                return false;
            }
        }
        return true;
    }

    @Override
    public int compareTo(SV o) {
        int size1 = size();
        int size2 = o.size();
        int size = Math.min(size1, size2);
        for (int i = 0; i < size; i++) {
            int status = standardDecompositionSVList.get(i).compareTo(o.standardDecompositionSVList.get(i));
            if (status != 0) {
                return status;
            }
        }
        if (size1 == size2) return 0;
        return size1 < size2 ? -1 : 1;
    }

    public SVType getType() {
        return standardDecompositionSVList.get(0).getType();
    }

    public int[] getChromosomes() {
        int[] res = new int[chromosomes.length];
        for (int i = 0; i < chromosomes.length; i++) {
            res[i] = chromosomes[i].getIndex();
        }
        return res;
    }

    public void toVCFRecord(IndexableSet<String> infoKeys, ByteStream cache) {
        SVCoordinate coordinate = standardDecompositionSVList.get(0).getCoordinate();
        cache.write(ASCIIUtility.toASCII(coordinate.chromosome.getName(), Constant.CHAR_SET));
        cache.write(Constant.TAB);
        cache.write(ASCIIUtility.toASCII(coordinate.pos));
        cache.write(Constant.TAB);

        Object item;
        // ID
        item = getProperty(VCFConstant.ID);
        PropertyWriterFactory.checkAndWrite(item, cache);
        // REF
        item = getProperty(VCFConstant.REF);
        PropertyWriterFactory.checkAndWrite(item, cache);
        // ALT
        item = getProperty(VCFConstant.ALT);
        PropertyWriterFactory.checkAndWrite(item, cache);
        // QUAL
        item = getProperty(VCFConstant.QUAL);
        PropertyWriterFactory.checkAndWrite(item, cache);
        // FILTER
        item = getProperty(VCFConstant.FILTER);
        PropertyWriterFactory.checkAndWrite(item, cache);
        // INFO
        item = getProperty(VCFConstant.INFO);
        if (item instanceof DynamicIndexableMap<?, ?> var1) {
            PropertyWriterFactory.checkAndWriteINFO(infoKeys, var1, cache);
        }
        // FORMAT
        item = getProperty(VCFConstant.FORMAT);
        PropertyWriterFactory.checkAndWrite(item, cache);
        // GTs
        PropertyWriterFactory.checkAndWriteGTs(genotypes, cache);
    }

    public void toVCFRecord(ByteStream cache) {
//        if (!isCSV()) {
//            standardDecompositionSVList.get(0).toVCFRecord(cache);
//            return;
//        }
        // "#CHR\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
        SVCoordinate coordinate = standardDecompositionSVList.get(0).getCoordinate();
        cache.write(ASCIIUtility.toASCII(coordinate.chromosome.getName(), Constant.CHAR_SET));
        cache.write(Constant.TAB);
        cache.write(ASCIIUtility.toASCII(coordinate.pos));
        cache.write(Constant.TAB);

        Object item;
        // ID
        item = getProperty(VCFConstant.ID);
        PropertyWriterFactory.checkAndWrite(item, cache);
        // REF
        item = getProperty(VCFConstant.REF);
        PropertyWriterFactory.checkAndWrite(item, cache);
        // ALT
        item = getProperty(VCFConstant.ALT);
        PropertyWriterFactory.checkAndWrite(item, cache);
        // QUAL
        item = getProperty(VCFConstant.QUAL);
        PropertyWriterFactory.checkAndWrite(item, cache);
        // FILTER
        item = getProperty(VCFConstant.FILTER);
        PropertyWriterFactory.checkAndWrite(item, cache);
        // INFO
        item = getProperty(VCFConstant.INFO);
        PropertyWriterFactory.checkAndWriteINFO(this, item, cache);
        // FORMAT
        item = getProperty(VCFConstant.FORMAT);
        PropertyWriterFactory.checkAndWrite(item, cache);
        // GTs
        PropertyWriterFactory.checkAndWriteGTs(genotypes, cache);
    }


    public void include(StandardDecompositionSV sdsv) {
        IntDList csvLocation = (IntDList) sdsv.getProperty(SDFConstant.CSV_LOCATION);
        int indexOfCurrSDSV = csvLocation.indexOf(-1) - 1;
        sdsv.setParent(this);
        standardDecompositionSVList.set(indexOfCurrSDSV, sdsv);
    }

    public SV setChromosomes(Chromosome[] chromosomes) {
        this.chromosomes = chromosomes;
        return this;
    }

    public void rearrange(int numOfCompleteSDSVList, StandardDecompositionSV sdsv, int index) {
        int currSize = standardDecompositionSVList.size();
        for (int i = currSize; i < numOfCompleteSDSVList; i++) {
            standardDecompositionSVList.add(null);
        }
        standardDecompositionSVList.set(index, sdsv);
    }
}
