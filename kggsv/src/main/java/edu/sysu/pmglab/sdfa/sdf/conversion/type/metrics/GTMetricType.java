package edu.sysu.pmglab.sdfa.sdf.conversion.type.metrics;

import java.util.concurrent.ConcurrentHashMap;

/**
 * @author Wenjie Peng
 * @create 2024-12-19 20:48
 * @description
 */
public enum GTMetricType {
    AD(new ADBox()),
    DP(new DPBox()),
    DR(new DRBox()),
    DV(new DVBox()),
    FT(new FTBox()),
    GQ(new GQBox()),
    MD(new MDBox()),
    PL(new PLBox()),
    PP(new PPBox()),
    RA(new RABox());
    GTMetric box;

    GTMetricType(GTMetric box) {
        this.box = box;
    }

    static ConcurrentHashMap<String, GTMetric> formatAttrTypeList = new ConcurrentHashMap<>();

    static {
        GTMetricType[] values = GTMetricType.values();
        for (GTMetricType value : values) {
            formatAttrTypeList.put(value.box.getBriefName(), value.box);
        }
    }

    public static void addFormatAttrType(GTMetric attrBox) {
        formatAttrTypeList.put(attrBox.getBriefName(), attrBox.newInstance());
    }

    public static GTMetric getByName(String briefName) {
        GTMetric box = formatAttrTypeList.get(briefName);
        if (box == null) {
            return new SingleStringValue.SingleStringValueBoxInstance()
                    .setBriefName(briefName)
                    .setDescription(null);
        }else {
            box = box.newInstance();
        }
        return box;
    }
}
