package edu.sysu.pmglab.annotation;

import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.container.list.ShortDList;
import gnu.trove.set.hash.THashSet;

import java.util.LinkedHashSet;
import java.util.function.Consumer;

/**
 * {@code GeneFeature@HitGenes} 与 {@code HitGeneRegionTypes} 按 feature 逐条对齐存储，
 * 同一基因可能因多个亚区/feature 重复出现。消费侧按基因或基因-亚区映射时应去重（保留首次出现顺序）。
 */
public final class HitGenesUtils {

    private HitGenesUtils() {
    }

    /**
     * 对每个唯一的基因或基因-亚区标签调用 {@code labelConsumer}（首次出现顺序）。
     *
     * @param considerRegionType false 时标签为基因 ID 字符串；true 时为 {@code geneId#regionType}
     * @return 去重后的标签数
     */
    public static int forEachUniqueLabel(IntDList geneIDs, ShortDList regionTypeIDs,
                                         boolean considerRegionType, Consumer<String> labelConsumer) {
        if (geneIDs == null || geneIDs.isEmpty() || labelConsumer == null) {
            return 0;
        }
        THashSet<String> seen = new THashSet<>();
        int emitted = 0;
        int size = geneIDs.size();
        for (int i = 0; i < size; i++) {
            int geneId = geneIDs.get(i);
            if (geneId < 0) {
                continue;
            }
            String label = geneRegionLabel(geneId, regionTypeIDs, i, considerRegionType);
            if (seen.add(label)) {
                labelConsumer.accept(label);
                emitted++;
            }
        }
        return emitted;
    }

    /** 唯一基因 symbol ID（跳过负值），保留首次出现顺序。 */
    public static LinkedHashSet<Integer> uniqueGeneIds(IntDList geneIDs) {
        LinkedHashSet<Integer> uniq = new LinkedHashSet<>();
        if (geneIDs == null || geneIDs.isEmpty()) {
            return uniq;
        }
        for (int i = 0; i < geneIDs.size(); i++) {
            int geneId = geneIDs.get(i);
            if (geneId >= 0) {
                uniq.add(geneId);
            }
        }
        return uniq;
    }

    /** 唯一 feature type index（跳过负值），保留首次出现顺序。 */
    public static LinkedHashSet<Integer> uniqueFeatureTypeIds(ShortDList featureTypeIDs) {
        LinkedHashSet<Integer> uniq = new LinkedHashSet<>();
        if (featureTypeIDs == null || featureTypeIDs.isEmpty()) {
            return uniq;
        }
        for (int i = 0; i < featureTypeIDs.size(); i++) {
            int id = featureTypeIDs.get(i);
            if (id >= 0) {
                uniq.add(id);
            }
        }
        return uniq;
    }

    /**
     * 对每个唯一的基因或基因-亚区标签调用 {@code labelConsumer}（首次出现顺序）。
     */
    public static int forEachUniqueLabel(int[] geneIDs, short[] regionTypeIDs,
                                         boolean considerRegionType, Consumer<String> labelConsumer) {
        if (geneIDs == null || geneIDs.length == 0 || labelConsumer == null) {
            return 0;
        }
        THashSet<String> seen = new THashSet<>();
        int emitted = 0;
        for (int i = 0; i < geneIDs.length; i++) {
            int geneId = geneIDs[i];
            if (geneId < 0) {
                continue;
            }
            String label = geneRegionLabel(geneId, regionTypeIDs, i, considerRegionType);
            if (seen.add(label)) {
                labelConsumer.accept(label);
                emitted++;
            }
        }
        return emitted;
    }

    public static String geneRegionLabel(int geneId, short[] regionTypeIDs, int index, boolean considerRegionType) {
        if (considerRegionType) {
            short regionType = regionTypeIDs != null && index < regionTypeIDs.length ? regionTypeIDs[index] : 0;
            return geneId + "#" + regionType;
        }
        return String.valueOf(geneId);
    }

    public static String geneRegionLabel(int geneId, ShortDList regionTypeIDs, int index, boolean considerRegionType) {
        if (considerRegionType) {
            short regionType = regionTypeIDs != null && index < regionTypeIDs.size() ? regionTypeIDs.get(index) : 0;
            return geneId + "#" + regionType;
        }
        return String.valueOf(geneId);
    }
}
