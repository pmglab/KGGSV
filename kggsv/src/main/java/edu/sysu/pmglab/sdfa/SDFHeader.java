package edu.sysu.pmglab.sdfa;

import edu.sysu.pmglab.container.indexable.*;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.meta.ECCOptions;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.ecc.type.interval.IntIntervalBox;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import gnu.trove.map.hash.TObjectIntHashMap;

import java.util.Set;

/**
 * @author Wenjie Peng
 * @create 2025-12-04 01:30
 * @description
 */
public class SDFHeader {
    IndexableSet<String> individuals;
    ChromosomeCounterStrategy chromosomeCounterStrategy;

    IndexableSet<Chromosome> localChromosomeSet;
    IndexableSet<String> localINFOKeySet = new LinkedSet<>();
    IndexableSet<String> localGTMetricKeySet = new LinkedSet<>();

    IndexableMap<Chromosome, IntInterval> chromosomePointerRangeMap;

    static final String SDF_CHR_SET = "CHR_SET";
    static final String SDF_INFO_SET = "INFO_KEY_SET";
    static final String SDF_GT_METRIC_SET = "GT_METRIC_SET";
    public static final String SDF_INDIVIDUAL = "INDIVIDUAL";

    private final IntIntervalBox rangeBox = new IntIntervalBox();

    public IntInterval getRange(Chromosome chromosome) {
        if (chromosomePointerRangeMap == null) {
            return null;
        }
        boolean exist = chromosomePointerRangeMap.containsKey(chromosome);
        if (!exist) {
            return null;
        }
        return chromosomePointerRangeMap.get(chromosome);
    }

    public static SDFHeader load(ECCOptions options) {
        SDFHeader header = new SDFHeader();
        if (options.contains(SDF_INDIVIDUAL)) {
            header.individuals = options.get(SDF_INDIVIDUAL).value();
        }
        // 加载染色体及范围信息
        header.loadLocalINFOKeys(options);
        header.loadLocalGTMetrics(options);
        header.loadLocalChromosomeNameSet(options);
        header.loadChromosomePointerRange(options);
        return header;
    }

    public int count0(Chromosome chromosome) {
        return count0(chromosome, 1, false);
    }

    public int count0(Chromosome chromosome, int count) {
        return count0(chromosome, count, false);
    }

    public int countByOrderAdd(Chromosome chromosome) {
        return count0(chromosome, 1, true);
    }

    public int countByOrderAdd(Chromosome chromosome, int count) {
        return count0(chromosome, count, true);
    }

    private int count0(Chromosome chromosome, int count, boolean order) {
        int indexOfChr;
        if (localChromosomeSet == null) {
            localChromosomeSet = new LinkedSet<>();
            localChromosomeSet.add(chromosome);
            indexOfChr = 0;
        } else {
            indexOfChr = localChromosomeSet.indexOf(chromosome);
            if (indexOfChr == -1) {
                localChromosomeSet.add(chromosome);
                indexOfChr = localChromosomeSet.size() - 1;
            }
        }
        if (chromosomeCounterStrategy == null) {
            chromosomeCounterStrategy = new ChromosomeCounterStrategy();
            chromosomeCounterStrategy.orderCount = order;
        }
        chromosomeCounterStrategy.count(chromosome, count);
        return indexOfChr;
    }
    public ECCOptions buildOptions(boolean dropINFO, boolean dropGTMetrics){
        return this.buildOptions(dropINFO, dropGTMetrics, false);
    }
    public ECCOptions buildOptions(boolean dropINFO, boolean dropGTMetrics, boolean concat) {
        ECCOptions options = new ECCOptions();
        if (individuals != null) {
            options.add(new ECCOptionItem(SDF_INDIVIDUAL, FieldType.stringIndexableSet, individuals));
        }
        if (!dropINFO) {
            options.add(new ECCOptionItem(SDF_INFO_SET, FieldType.stringIndexableSet, localINFOKeySet));
        }
        if (!dropGTMetrics) {
            options.add(new ECCOptionItem(SDF_GT_METRIC_SET, FieldType.stringIndexableSet, localGTMetricKeySet));
        }
        addChromosomeAndRangeSet(options, concat);
        return options;
    }

    /**
     * 仅写入 {@code CHR_SET} 与各染色体在文件中的记录下标区间，供在保留其余 ECC 选项的前提下覆盖旧范围。
     */
    public ECCOptions buildChromosomeRangeOptionsOnly() {
        ECCOptions options = new ECCOptions();
        addChromosomeAndRangeSet(options, false);
        return options;
    }

    /**
     * 按 {@link #localChromosomeSet} 的顺序，将各染色体在输出中的记录数映射为连续的 {@code [start,end)} 指针区间。
     * 用于过滤/合并写入后，使元数据与实际行数一致。
     */
    public void installContiguousChromosomeRangesFromCounts(TObjectIntHashMap<Chromosome> countsPerChromosome) {
        if (localChromosomeSet == null || localChromosomeSet.isEmpty()) {
            return;
        }
        chromosomePointerRangeMap = new DynamicIndexableMap<>(localChromosomeSet);
        int pointer = 0;
        for (int i = 0; i < localChromosomeSet.size(); i++) {
            Chromosome c = localChromosomeSet.valueOf(i);
            int n = countsPerChromosome.get(c);
            chromosomePointerRangeMap.put(c, new IntInterval(pointer, pointer + n));
            pointer += n;
        }
    }

    private void addChromosomeAndRangeSet(ECCOptions eccOptions, boolean concat) {
        if (localChromosomeSet != null) {
            DList<Chromosome> localChromosomeList = DList.wrap(localChromosomeSet.toArray(new Chromosome[0]));
//            if (!concat) localChromosomeList.sort(Comparator.comparingInt(Chromosome::getIndex));
            LinkedSet<String> chromosomeNameList = new LinkedSet<>(localChromosomeList.size());
            for (Chromosome chromosome : localChromosomeList) {
                chromosomeNameList.add(chromosome.getName());
            }
            eccOptions.add(new ECCOptionItem(SDF_CHR_SET, FieldType.stringIndexableSet, chromosomeNameList));
            int pointer = 0;
            if (chromosomePointerRangeMap == null || chromosomePointerRangeMap.isEmpty()) {
                TObjectIntHashMap<Chromosome> chromosomeCountMap =
                        chromosomeCounterStrategy != null ? chromosomeCounterStrategy.chromosomeCountMap : null;
                for (Chromosome chromosome : localChromosomeList) {
                    int count = chromosomeCountMap != null ? chromosomeCountMap.get(chromosome) : 0;
                    rangeBox.set(new IntInterval(pointer, pointer += count));
                    eccOptions.add(new ECCOptionItem(chromosome.getName(), FieldType.string, rangeBox.toString()));
                }
            } else {
                for (int i = 0; i < chromosomePointerRangeMap.size(); i++) {
                    Chromosome chromosome = chromosomePointerRangeMap.keyOfIndex(i);
                    IntInterval range = chromosomePointerRangeMap.getByIndex(i);
                    if (range != null) {
                        rangeBox.set(new IntInterval(pointer, pointer += (range.end() - range.start())));
                    }
                    eccOptions.add(new ECCOptionItem(chromosome.getName(), FieldType.string, rangeBox.toString()));
                }
            }
        }
    }

    public SDFHeader setIndividuals(IndexableSet<String> individuals) {
        this.individuals = individuals;
        return this;
    }

    static class ChromosomeCounterStrategy {
        boolean orderCount = false;
        TObjectIntHashMap<Chromosome> chromosomeCountMap = new TObjectIntHashMap<>();

        public ChromosomeCounterStrategy() {

        }

        void count(Chromosome chromosome) {
            chromosomeCountMap.put(
                    chromosome,
                    chromosomeCountMap.contains(chromosome) ? chromosomeCountMap.get(chromosome) + 1 : 1
            );
        }

        void count(Chromosome chromosome, int count) {
            chromosomeCountMap.put(
                    chromosome,
                    chromosomeCountMap.contains(chromosome) ? chromosomeCountMap.get(chromosome) + count : count
            );
        }
    }

    private synchronized void loadLocalChromosomeNameSet(ECCOptions options) {
        ECCOptionItem encodedChromosomeSet = options.get(SDF_CHR_SET);
        if (encodedChromosomeSet != null) {
            IndexableSet<String> chromosomeNameSet = encodedChromosomeSet.value();
            if (chromosomeNameSet == null || chromosomeNameSet.isEmpty()) {
                return;
            }
            int size = chromosomeNameSet.size();
            localChromosomeSet = new LinkedSet<>(size);
            for (int i = 0; i < size; i++) {
                String name = chromosomeNameSet.valueOf(i);
                synchronized (Chromosome.class) {
                    Chromosome chromosome = Chromosome.get(name);
                    localChromosomeSet.add(chromosome);
                }
            }
        }
    }

    private void loadChromosomePointerRange(ECCOptions options) {
        if (localChromosomeSet != null && !localChromosomeSet.isEmpty()) {
            chromosomePointerRangeMap = new FixedIndexableMap<>(localChromosomeSet);
            for (Chromosome chromosome : localChromosomeSet) {
                Object value = options.getValue(chromosome.getName());
                if (value instanceof String encodeV) {
                    chromosomePointerRangeMap.put(chromosome, rangeBox.parseText(encodeV));
                }
            }
        }
    }

    private void loadLocalINFOKeys(ECCOptions options) {
        IndexableSet<String> value = options.getValue(SDF_INFO_SET);
        if (value != null && !value.isEmpty()) {
            this.localINFOKeySet = value;
        }
    }

    private void loadLocalGTMetrics(ECCOptions options) {
        IndexableSet<String> value = options.getValue(SDF_GT_METRIC_SET);
        if (value != null && !value.isEmpty()) {
            this.localGTMetricKeySet = value;
        }
    }

    public Chromosome convertLocalChromosomeIndex2ChromosomeName(int chromosomeIndex) {
        return localChromosomeSet.valueOf(chromosomeIndex);
    }

    public IndexableSet<String> getIndividuals() {
        return individuals;
    }

    public IndexableSet<String> getLocalGTMetricKeySet() {
        return localGTMetricKeySet;
    }

    public IndexableSet<String> getLocalINFOKeySet() {
        return localINFOKeySet;
    }

    public IndexableSet<Chromosome> getLocalChromosomeSet() {
        return localChromosomeSet;
    }

    public static SDFHeader mergeHeader(SDFHeader var1, SDFHeader var2) {
        SDFHeader header = new SDFHeader();
        header.localChromosomeSet = new LinkedSet<>();
        if (var1.localChromosomeSet != null && !var1.localChromosomeSet.isEmpty()) {
            header.localChromosomeSet.addAll(var1.localChromosomeSet);
        }
        if (var2.localChromosomeSet != null && !var2.localChromosomeSet.isEmpty()) {
            header.localChromosomeSet.addAll(var2.localChromosomeSet);
        }
        if (header.localChromosomeSet.isEmpty()) {
            return header;
        }
        header.chromosomePointerRangeMap = new DynamicIndexableMap<>(header.localChromosomeSet);
        int pointer = 0;
        for (int i = 0; i < header.localChromosomeSet.size(); i++) {
            Chromosome chromosome = header.localChromosomeSet.valueOf(i);
            IntInterval var1Range = var1.getRange(chromosome);
            int var1Count = var1Range == null ? 0 : var1Range.end() - var1Range.start();

            IntInterval var2Range = var2.getRange(chromosome);
            int var2Count = var2Range == null ? 0 : var2Range.end() - var2Range.start();

            header.chromosomePointerRangeMap.put(
                    chromosome,
                    new IntInterval(pointer, pointer += (var1Count + var2Count))
            );
        }
        header.setIndividuals(var1.getIndividuals());
        header.localINFOKeySet = var1.localINFOKeySet;
        header.localGTMetricKeySet = var1.localGTMetricKeySet;
        return header;
    }

    public void forceClearINFOKeys() {
        this.localINFOKeySet.clear();
    }

    public void appendINFOKeys(Set<String> infoKeys) {
        this.localINFOKeySet.addAll(infoKeys);
    }

}

