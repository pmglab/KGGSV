package edu.sysu.pmglab.sdfa.genome;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.constant.SDFConstant;
import edu.sysu.pmglab.easytools.constant.VCFConstant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;

/**
 * @author Wenjie Peng
 * @create 2025-07-09 08:30
 * @description
 */
public class StandardDecompositionSV implements Comparable<StandardDecompositionSV>, Cloneable {
    /**
     * used to combine complex decomposition SVs
     */
    SV parent;
    private SVType type;
    private SVCoordinate coordinate;
    private int length = -1;
    /**
     * [新增字段] 用于 DBSCAN 聚类的临时标记
     * 初始值：0 (未访问)
     * 语义：
     * 0: Unvisited
     * -1: Noise
     * > 0: Cluster ID
     */
    // [DBSCAN/OPTICS 通用] 聚类 ID
    private transient int clusterId = 0;

    // [OPTICS 专用] 是否已处理
    private transient boolean processed = false;

    // [OPTICS 专用] 可达距离 (Reachability Distance)
    private transient double reachabilityDistance = Double.MAX_VALUE;

    // [OPTICS 专用] 核心距离 (Core Distance) -- 之前遗漏的字段
    private transient double coreDistance = Double.MAX_VALUE;

    // --- Getter / Setter ---

    public StandardDecompositionSV(SVCoordinate coordinate, int typeIndex) {
        this.coordinate = coordinate;
        this.type = SVType.getByIndex(typeIndex);
    }

    public StandardDecompositionSV(Chromosome chromosome, SVType type, int startPos, int endPos) {
        this.type = type;
        this.coordinate = new SVCoordinate(chromosome, startPos, endPos);
    }

    public StandardDecompositionSV(String chromosome, SVType type, int startPos, int endPos) {
        this.type = type;
        this.coordinate = new SVCoordinate(Chromosome.get(chromosome), startPos, endPos);
    }

    public int getClusterId() {
        return clusterId;
    }

    public void setClusterId(int clusterId) {
        this.clusterId = clusterId;
    }

    public boolean isProcessed() {
        return processed;
    }

    public void setProcessed(boolean processed) {
        this.processed = processed;
    }

    public double getReachabilityDistance() {
        return reachabilityDistance;
    }

    public void setReachabilityDistance(double reachabilityDistance) {
        this.reachabilityDistance = reachabilityDistance;
    }

    public double getCoreDistance() {
        return coreDistance;
    }

    public void setCoreDistance(double coreDistance) {
        this.coreDistance = coreDistance;
    }

    public int getLength() {
        return length;
    }

    public StandardDecompositionSV setLength(int length) {
        this.length = length;
        return this;
    }

    public StandardDecompositionSV setProperty(String key, Object value) {
        checkParent();
        parent.setProperty(key, value);
        return this;
    }

    public StandardDecompositionSV setPropertyFrom(StandardDecompositionSV sdsv) {
        checkParent();
        parent.property = sdsv.parent.property;
        return this;
    }

    public Object getProperty(String key) {
        checkParent();
        return parent.getProperty(key);
    }

    public IGenotypes getGenotypes() {
        checkParent();
        return parent.getGenotypes();
    }

    public StandardDecompositionSV setGenotypes(IGenotypes genotypes) {
        checkParent();
        parent.setGenotypes(genotypes);
        return this;
    }

    public SVCoordinate getCoordinate() {
        return coordinate;
    }

    @Override
    public int compareTo(StandardDecompositionSV o) {
        int status = this.coordinate.compareTo(o.coordinate);
        return status == 0 ? Integer.compare(length, o.length) : status;
    }

    public int getCSVMarker() {
        checkParent();
        return parent.getCSVMarker();
    }

    public StandardDecompositionSV setCSVMarker(int CSVMarker) {
        checkParent();
        parent.setCSVMarker(CSVMarker);
        return this;
    }

    public int getFileIndex() {
        checkParent();
        return parent.getFileIndex();
    }

    public StandardDecompositionSV setFileIndex(int fileIndex) {
        checkParent();
        parent.setFileIndex(fileIndex);
        return this;
    }

    public int indexOfChromosome() {
        return coordinate.chromosome.getIndex();
    }

    public IntDList getCSVLocation() {
        checkParent();
        int CSVMarker = parent.getCSVMarker();
        if (CSVMarker == -1) {
            return Constant.EMPTY_INT_LIST;
        }
        int[] chromosomeIndexes = parent.getChromosomes();
        IntDList res;
        if (chromosomeIndexes != null) {
            res = IntDList.init(1 + chromosomeIndexes.length);
            res.add(CSVMarker);
            for (int i = 0; i < chromosomeIndexes.length; i++) {
                res.add(
                        // TODO
                        parent.standardDecompositionSVList.get(i) == this ? -1 : chromosomeIndexes[i]
                );
            }
        } else {
            int sizeOfCSV = parent.size() + 1;
            res = IntDList.wrap(new int[sizeOfCSV]);
            res.set(0, CSVMarker);
            for (int i = 1; i < sizeOfCSV; i++) {
                StandardDecompositionSV standardDecompositionSV = parent.get(i - 1);
                res.set(
                        i,
                        standardDecompositionSV == this ? -1 : standardDecompositionSV.indexOfChromosome()
                );
            }
        }
        return res;
    }

    public SVType getType() {
        if (isCSV()) {
            return type == SVType.BND ? type : type.getSubTypeByIndex(indexOfSDSVInCSV());
        }
        return type;
    }

    public int length() {
        return length;
    }

    public SV getParent() {
        checkParent();
        return parent;
    }

    public void setParent(SV parent) {
        this.parent = parent;
    }

    private void checkParent() {
        if (parent == null) {
            parent = new SV(this);
        }
    }

    public int indexOfSDSVInCSV() {
        return parent.indexOf(this);
    }

    public void check(Chromosome[] spanChromosomes, int CSVLocation, int index, StandardDecompositionSV sdsv) {
        if (parent == null) {
            parent = new SV(spanChromosomes, CSVLocation, sdsv, index);
        } else if (parent.chromosomes == null) {
            // first load CSV INFO
            parent.chromosomes = spanChromosomes;
            parent.chromosomes[index] = sdsv.getCoordinate().chromosome;
            if (parent.standardDecompositionSVList.size() != spanChromosomes.length) {
                parent.standardDecompositionSVList = DList.wrap(new StandardDecompositionSV[spanChromosomes.length]);
                parent.standardDecompositionSVList.set(index, this);
            }
        } else {
            parent.standardDecompositionSVList.set(index, sdsv);
        }
    }

    public void initAnnotationIndexes(int numOfResources) {
        int size = numOfResources * 2;
        IntDList annotationIndexes = IntDList.wrap(new int[size]);
        for (int i = 0; i < size; i++) {
            annotationIndexes.set(i, -1);
        }
        setProperty(getAnnotationKey(), annotationIndexes);
    }

    public String getAnnotationKey() {
        checkParent();
        if (parent.isCSV()) {
            return SDFConstant.getAnnotationIndexStringByIndex(indexOfSDSVInCSV());
        }
        return SDFConstant.ANNOTATION_INDEXES;
    }

    public IntDList getAnnotationIndexes() {
        return (IntDList) getProperty(getAnnotationKey());
    }

    public boolean isCSV() {
        if (parent == null) {
            checkParent();
        }
        return parent.isCSV();
    }

    public void writeCoordinateWithFileIndexTo(ByteStream cache) {
        cache.write(ASCIIUtility.toASCII(getFileIndex()));
        cache.write(Constant.TAB);
        cache.write(ASCIIUtility.toASCII(coordinate.getChromosome().getName(), Constant.CHAR_SET));
        cache.write(Constant.TAB);
        cache.write(ASCIIUtility.toASCII(coordinate.pos));
        cache.write(Constant.TAB);
        cache.write(ASCIIUtility.toASCII(coordinate.end));
    }

    public void toVCFRecord(ByteStream cache) {
        // "#CHR\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
        parent.toVCFRecord(cache);
    }

    public void toVCFRecord(IndexableSet<String> infoKeys, ByteStream cache) {
        parent.toVCFRecord(infoKeys, cache);
    }

    public String[] toGUIRecord(long lineIndex) {
        String[] guiRecord = new String[12];
        // index
        guiRecord[0] = String.valueOf((lineIndex - 1));
        guiRecord[1] = coordinate.toString();
        guiRecord[2] = length <= 0 ? "." : String.valueOf(length);
        guiRecord[3] = type.getName();
        guiRecord[4] = getGenotypes().counter().toString();
        guiRecord[5] = getProperty(VCFConstant.ID).toString();
        guiRecord[6] = getProperty(VCFConstant.REF).toString();
        guiRecord[7] = getProperty(VCFConstant.ALT).toString();
        guiRecord[8] = getProperty(VCFConstant.QUAL).toString();
        guiRecord[9] = getProperty(VCFConstant.FILTER).toString();
        Object property = getProperty(VCFConstant.INFO);
        guiRecord[10] = property == null ? Bytes.EMPTY.toString() : property.toString();
        if (!isCSV()) {
            guiRecord[10] = "";
        } else {
            guiRecord[11] = getCSVLocation().toString();
        }
        return guiRecord;
    }

    public void setSpanChromosomes(Chromosome[] spanChromosomes) {
        checkParent();
        parent.setChromosomes(spanChromosomes);
    }

    @Override
    public StandardDecompositionSV clone() {
        try {
            // 1. 基础浅拷贝 (复制基本类型和引用)
            StandardDecompositionSV cloned = (StandardDecompositionSV) super.clone();
            cloned.type = this.type;
            cloned.length = this.length;
            // 2. 【关键】深拷贝可变的 SVCoordinate 对象
            // 确保不同线程/Chunk中的 SV 对象拥有独立的坐标副本，互不干扰
            if (this.coordinate != null) {
                cloned.coordinate = new SVCoordinate(
                        this.coordinate.getChromosome(),
                        this.coordinate.getPos(),
                        this.coordinate.getEnd()
                );
            }

            // 3. 重置并行 OPTICS 算法所需的瞬态状态
            cloned.clusterId = 0;
            cloned.processed = false;
            cloned.reachabilityDistance = Double.MAX_VALUE;
            cloned.coreDistance = Double.MAX_VALUE;

            // 4. Parent 字段保持浅拷贝 (共享引用)
            // 因为 Parent 通常包含只读的元数据 (如 Genotypes)，无需深拷贝
            cloned.parent = this.parent;

            return cloned;
        } catch (CloneNotSupportedException e) {
            throw new RuntimeException("StandardDecompositionSV clone failed", e);
        }
    }
}
