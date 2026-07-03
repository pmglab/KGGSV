package edu.sysu.pmglab.easytools.constant;

import edu.sysu.pmglab.container.indexable.ConcurrentLinkedSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;

/**
 * @author Wenjie Peng
 * @create 2025-08-10 15:09
 * @description
 */
public class SDFConstant {
    public static String GT_METRICS = "GTMetrics";
    public static String CSV_LOCATION = "CSVLocation";
    public static String ANNOTATION_INDEXES = "ANNOTATION_INDEXES";
    public static String ANNOTATION_INDEXES_0 = "ANNOTATION_INDEXES_0";
    public static String ANNOTATION_INDEXES_1 = "ANNOTATION_INDEXES_1";
    public static String ANNOTATION_INDEXES_2 = "ANNOTATION_INDEXES_2";
    private static LinkedSet<String> EXTRA_ANNOTATION_INDEXES = new ConcurrentLinkedSet<>();

    public static String getAnnotationIndexStringByIndex(int index) {
        switch (index) {
            case -1:
                return ANNOTATION_INDEXES;
            case 0:
                return ANNOTATION_INDEXES_0;
            case 1:
                return ANNOTATION_INDEXES_1;
            case 2:
                return ANNOTATION_INDEXES_2;
            case Integer.MAX_VALUE:
                throw new UnsupportedOperationException("ANNOTATION INDEXES is wrong");
            default:
                int extraIndex = index - 2;
                int size = EXTRA_ANNOTATION_INDEXES.size();
                if (size < extraIndex) {
                    for (int i = size; i < extraIndex; i++) {
                        EXTRA_ANNOTATION_INDEXES.add("ANNOTATION_INDEXES_" + (i + 3));
                    }
                }
                return EXTRA_ANNOTATION_INDEXES.valueOf(extraIndex);
        }
    }
}
