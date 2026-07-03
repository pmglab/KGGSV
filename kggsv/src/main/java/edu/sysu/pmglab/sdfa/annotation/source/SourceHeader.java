package edu.sysu.pmglab.sdfa.annotation.source;

import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.meta.ECCOptions;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.ecc.type.interval.IntIntervalBox;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import gnu.trove.map.hash.TObjectIntHashMap;

import java.util.Comparator;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2024-09-07 08:54
 * @description
 */
public class SourceHeader {
    boolean fixed = false;
    IndexableSet<String> columns;
    Map<String, String> properties;
    IndexableSet<Chromosome> privateChromosomeSet;
    DynamicIndexableMap<Chromosome, IntInterval> chromosomePointerMap;
    TObjectIntHashMap<Chromosome> chromosomeCountMap = new TObjectIntHashMap<>(100, 0.75f, -1);

    private IntIntervalBox rangeBox = new IntIntervalBox();

    private static final String COLUMN_KEY = "COLUMN";
    private static final String PROPERTY_KEY = "PROPERTY";
    private static final String CHROMOSOME_SET = "CHROMOSOME_SET";
    private static final String CHROMOSOME_RANGE = "CHROMOSOME_RANGE";

    public SourceHeader() {
        columns = new LinkedSet<>();
        properties = new LinkedHashMap<>();
        chromosomePointerMap = new DynamicIndexableMap<>();
    }

    private final IntIntervalBox box = new IntIntervalBox();

    public ECCOptions save() {
        ECCOptions options = new ECCOptions();
        if (properties != null && !properties.isEmpty()) {
            options.add(new ECCOptionItem(PROPERTY_KEY, FieldType.stringMap, properties));
        }
        generateChromosomeRange();
        if (chromosomePointerMap != null && !chromosomePointerMap.isEmpty()) {
            IndexableSet<String> chromosomeSet = new LinkedSet<>();
            HashMap<String, String> chromosomeNamePointerRangerMap = new HashMap<>();
            for (int i = 0; i < chromosomePointerMap.size(); i++) {
                String name = chromosomePointerMap.keyOfIndex(i).getName();
                chromosomeSet.add(name);
                IntInterval range = chromosomePointerMap.getByIndex(i);
                chromosomeNamePointerRangerMap.put(name, box.set(range).toString());
            }
            options.add(new ECCOptionItem(CHROMOSOME_SET, FieldType.stringIndexableSet, chromosomeSet));
            options.add(new ECCOptionItem(CHROMOSOME_RANGE, FieldType.stringMap, chromosomeNamePointerRangerMap));
        }
        if (columns != null && !columns.isEmpty()) {
            options.add(new ECCOptionItem(COLUMN_KEY, FieldType.stringIndexableSet, columns));
        }
        return options;
    }

    public static SourceHeader load(ECCOptions options) {
        SourceHeader sourceHeader = new SourceHeader();
        sourceHeader.columns = options.contains(COLUMN_KEY) ? options.get(COLUMN_KEY).value() : new LinkedSet<>();
        sourceHeader.loadChromosomeSet(options.get(CHROMOSOME_SET).value());
        sourceHeader.loadChromosomePointerRange(options.get(CHROMOSOME_RANGE).value());
        sourceHeader.properties = options.contains(PROPERTY_KEY) ? options.get(PROPERTY_KEY).value() : new HashMap<>();
        return sourceHeader;
    }

    private void loadChromosomeSet(IndexableSet<String> chromosomeSet) {
        if (chromosomeSet != null && !chromosomeSet.isEmpty()) {
            privateChromosomeSet = new LinkedSet<>(chromosomeSet.size());
            synchronized (Chromosome.class) {
                for (int i = 0; i < chromosomeSet.size(); i++) {
                    privateChromosomeSet.add(Chromosome.get(chromosomeSet.valueOf(i)));
                }
            }
        }
    }

    public SourceHeader addColumn(String column) {
        if (columns == null) {
            columns = new LinkedSet<>();
        }
        columns.add(column);
        return this;
    }

    public SourceHeader addProperty(String key, String value) {
        this.properties.put(key, value);
        return this;
    }

    public IndexableSet<String> getColumns() {
        return columns;
    }

    public Map<String, String> getProperties() {
        return properties;
    }

    public String getProperty(String key) {
        return properties.get(key);
    }

    public int indexOfColumn(String column) {
        return columns.indexOf(column);
    }

    public IntInterval getPointerRange(String chromosome) {
        return chromosomePointerMap.get(Chromosome.get(chromosome));
    }

    public int numOfCols() {
        return columns.size();
    }

    public Chromosome nameOfContig(int indexOfContig) {
        return chromosomePointerMap.keyOfIndex(indexOfContig);
    }

    private void loadChromosomePointerRange(Map<String, String> chromosomeRangeMap) {
        if (privateChromosomeSet != null && !privateChromosomeSet.isEmpty()) {
            this.chromosomePointerMap = new DynamicIndexableMap<>(privateChromosomeSet);
            for (String chromosomeName : chromosomeRangeMap.keySet()) {
                Chromosome chromosome = Chromosome.get(chromosomeName);
                String range = chromosomeRangeMap.get(chromosomeName);
                chromosomePointerMap.put(chromosome, box.parseText(range));
            }
            chromosomePointerMap.asUnmodifiable();
        }
        fixed = true;
    }

    public void count(Chromosome chromosome, int count) {
        int varCount = chromosomeCountMap.get(chromosome);
        if (varCount == -1) {
            chromosomeCountMap.put(chromosome, 1);
            return;
        }
        chromosomeCountMap.put(chromosome, chromosomeCountMap.get(chromosome) + count);
    }

    private void generateChromosomeRange() {
        if (chromosomeCountMap != null && !chromosomeCountMap.isEmpty()) {
            DList<Chromosome> chromosomes = DList.init();
            chromosomes.addAll(chromosomeCountMap.keySet());
            chromosomes.sort((Comparator.comparingInt(Chromosome::getIndex)));
            privateChromosomeSet = new LinkedSet<>(chromosomes);
            int pointer = 0;
            for (int i = 0; i < privateChromosomeSet.size(); i++) {
                Chromosome chromosome = privateChromosomeSet.valueOf(i);
                int count = chromosomeCountMap.get(chromosome);
                if (count == -1) {
                    count = 0;
                }
                chromosomePointerMap.put(chromosome, new IntInterval(pointer, pointer += count));
            }
        }
    }

    public Chromosome getChromosomeBySourceIndex(int chromosomeIndexInSource) {
        return privateChromosomeSet.valueOf(chromosomeIndexInSource);
    }

    public int getIndexInSource(Chromosome chromosome) {
        return privateChromosomeSet.indexOf(chromosome);
    }

    public int covertToChromosomeIndexInSourceFrom(int globalChromosomeIndex) {
        return privateChromosomeSet.indexOf(Chromosome.get(globalChromosomeIndex));
    }

    public void covertToChromosomeIndexesFrom(IntDList globalChromosomeIndex) {
        if (globalChromosomeIndex != null && !globalChromosomeIndex.isEmpty()) {
            int size = globalChromosomeIndex.size();
            for (int i = 1; i < size; i++) {
                globalChromosomeIndex.set(i,
                        covertToChromosomeIndexInSourceFrom(globalChromosomeIndex.get(i))
                );
            }
        }
    }


}
