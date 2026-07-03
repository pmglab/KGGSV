package edu.sysu.pmglab.sdfa.sdf.conversion.type;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.ConcurrentLinkedSet;
import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.sdf.conversion.type.metrics.GTMetric;
import edu.sysu.pmglab.sdfa.sdf.conversion.type.metrics.GTMetricType;

/**
 * @author Wenjie Peng
 * @create 2025-07-14 14:34
 * @description
 */
public interface IGTMetricsConversion {
    IndexableSet<String> FIELDS = new ConcurrentLinkedSet<>();

    String getRawAttr(String attrName, int sampleIndex);

    void addMetric(String attr, Bytes value);

    DynamicIndexableMap<String, GTMetric> getProperties(DList<Bytes> encodeValueList);

    DList<Bytes> encode();

    class DefaultGTMetricsConversion implements IGTMetricsConversion {
        DynamicIndexableMap<String, GTMetric> metricsMap = new DynamicIndexableMap<>(FIELDS);

        public String getRawAttr(String attrName, int sampleIndex) {
            GTMetric box = metricsMap.get(attrName);
            if (box == null || box.size() <= sampleIndex) {
                return null;
            }
            return box.get(sampleIndex);
        }

        public void addMetric(String attr, Bytes value) {
            GTMetric box = metricsMap.get(attr);
            if (box == null) {
                box = GTMetricType.getByName(attr);
                metricsMap.put(attr, box);
            }
            box.add(value);
        }

        public DynamicIndexableMap<String, GTMetric> getProperties(DList<Bytes> encodeValueList) {
            if (encodeValueList.isEmpty()){
                return null;
            }
            DynamicIndexableMap<String, GTMetric> metricsMap = new DynamicIndexableMap<>();
            GTMetric box;
            for (int i = 0; i < encodeValueList.size(); i++) {
                if (i >= metricsMap.size()) {
                    box = GTMetricType.getByName(metricsMap.keyOfIndex(i));
                    metricsMap.putByIndex(i, box);
                }
                box = metricsMap.getByIndex(i);
                box.decode(encodeValueList.get(i));
            }
            this.metricsMap = metricsMap;
            return metricsMap;
        }

        public DList<Bytes> encode() {
            int size = metricsMap.size();
            DList<Bytes> encode = DList.init(size);
            for (int i = 0; i < size; i++) {
                GTMetric box = metricsMap.getByIndex(i);
                encode.add(box == null ? null : box.encode());
            }
            return encode;
        }
    }

    static String name() {
        return "SDF_GT_METRIC_KEY";
    }

    static void load(IndexableSet<String> metrics) {
        if (metrics != null) {
            FIELDS.addAll(metrics);
        }
    }
}
