package edu.sysu.pmglab.sdfa.toolkit;

import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.function.filter.Filter;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.IHardCallFilter;
import edu.sysu.pmglab.sdfa.genome.SV;
import edu.sysu.pmglab.sdfa.sdf.conversion.type.metrics.GTMetric;
import gnu.trove.map.hash.THashMap;
import gnu.trove.map.hash.TObjectIntHashMap;

import java.util.Iterator;
import java.util.Map;
import java.util.concurrent.atomic.LongAdder;


/**
 * @author Wenjie Peng
 * @create 2025-08-05 03:41
 * @description
 */
public class SDFFilter {

    static boolean showGTFilterInfo = true;
    static boolean showSVFilterInfo = true;

    int filterSVCounter = 0;
    private DList<Filter<SV>> filteredSV = DList.init();

    private DList<IHardCallFilter> filterGT = DList.init();
    private TObjectIntHashMap<String> gtyFilterCounters = new TObjectIntHashMap<>(10, 0.75f, -1);

    private SDFFilter() {

    }

    public static SDFFilter newInstance() {
        return new SDFFilter();
    }

    public SDFFilter cloneFrom(SDFFilter filter) {
        SDFFilter newInstance = newInstance();
        newInstance.filterGT = filter.filterGT;
        newInstance.filteredSV = filter.filteredSV;
        THashMap<String, LongAdder> gtyFilterCounters = new THashMap<>();
        Iterator<IHardCallFilter> iterator = filterGT.iterator();
        while (iterator.hasNext()) {
            gtyFilterCounters.put(iterator.next().getKeyWord(), new LongAdder());
        }
        return newInstance;
    }

    public SDFFilter addGTFilter(IHardCallFilter genotypeController) {
        filterGT.add(genotypeController);
        gtyFilterCounters.put(genotypeController.getKeyWord(), 0);
        return this;
    }

    public SDFFilter addSVFilter(Filter<SV> filter) {
        filteredSV.add(filter);
        return this;
    }

    public String getFilterInfo() {
        StringBuilder info = new StringBuilder();
        if (filterSVCounter != 0) {
            info.append(filterSVCounter + " SVs are dropped under filter condition.\n");
        }
        Iterator<IHardCallFilter> iterator = filterGT.iterator();
        while (iterator.hasNext()) {
            String keyWord = iterator.next().getKeyWord();
            int count = gtyFilterCounters.get(keyWord);
            if (count != 0) {
                info.append("Genotypes is are changed to non-call due to ");
                info.append(keyWord);
                info.append(".\n");
            }
        }
        String message = info.toString();
        info.delete(0, info.length());
        return message;
    }

    public SV filterSV(SV sv) {
        int size = filteredSV.size();
        if (size != 0) {
            for (int i = 0; i < size; i++) {
                Filter<SV> filterItem = filteredSV.get(i);
                if (!filterItem.filter(sv)) {
                    return null;
                }
            }
        }
        return sv;
    }

    public SV filterGT(SV sv) {
        if (sv == null) {
            return null;
        }
        int size = filterGT.size();
        if (size != 0) {
            IGenotypes genotypes = sv.getGenotypes();
            Map<String, GTMetric> gtMetrics = (Map<String, GTMetric>) sv.getProperty("GTMetrics");
            if (genotypes == null || genotypes.size() == 0 || gtMetrics == null || gtMetrics.isEmpty()) {
                return sv;
            }
            ByteStream alloc = new ByteStream();
            for (int sampleIndex = 0; sampleIndex < genotypes.size(); sampleIndex++) {
                for (int j = 0; j < size; j++) {
                    IHardCallFilter gtyController = filterGT.get(j);
                    String keyWord = gtyController.getKeyWord();
                    GTMetric gtMetricBox = gtMetrics.get(keyWord);
                    if (gtMetricBox != null) {
                        gtMetricBox.readItemByIndexTo(sampleIndex, alloc);
                        boolean retain = gtyController.filter(alloc.asBytes(false), genotypes.get(sampleIndex));
                        if (!retain && showGTFilterInfo) {
                            genotypes.set(sampleIndex, Genotype.MISSING);
                            int count = gtyFilterCounters.get(keyWord);
                            if (count == -1) {
                                gtyFilterCounters.put(keyWord, 1);
                            } else {
                                gtyFilterCounters.put(keyWord, count + 1);
                            }
                            break;
                        }
                    }
                }
            }
        }
        return sv;
    }

    public SV filter(SV sv) {
        SV filterSV = filterSV(sv);
        return filterGT(filterSV);
    }

    public static void showGTFilterInfo(boolean showGTFilterInfo) {
        SDFFilter.showGTFilterInfo = showGTFilterInfo;
    }

    public static void showSVFilterInfo(boolean showSVFilterInfo) {
        SDFFilter.showSVFilterInfo = showSVFilterInfo;
    }
}
