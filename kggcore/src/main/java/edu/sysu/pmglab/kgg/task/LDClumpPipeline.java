package edu.sysu.pmglab.kgg.task;

import edu.sysu.pmglab.container.LDPairs;
import edu.sysu.pmglab.container.LDPruner;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.linkagedisequilibrium.LDProperty;
import edu.sysu.pmglab.kgg.option.LDPruneOptions;
import edu.sysu.pmglab.objectpool.SlottedObjectPool;
import gnu.trove.map.TIntObjectMap;
import gnu.trove.map.hash.THashMap;
import gnu.trove.map.hash.TIntObjectHashMap;
import gnu.trove.set.hash.TIntHashSet;

import java.io.IOException;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;

/**
 * In-memory LD clumping for a sorted variant list (same ranking rules as {@link LDPruningTask}).
 */
public final class LDClumpPipeline {

    private static final Comparator<LDPairs> LD_PAIRS_COMPARATOR = (t0, t1) -> {
        int size = t0.scores.length;
        for (int i = 0; i < size; i++) {
            double s0 = t0.scores[i];
            double s1 = t1.scores[i];
            boolean isNaN0 = Double.isNaN(s0);
            boolean isNaN1 = Double.isNaN(s1);
            if (isNaN0 != isNaN1) {
                return isNaN0 ? -1 : 1;
            }
            if (isNaN0) {
                continue;
            }
            int comp = Double.compare(s0, s1);
            if (comp != 0) {
                return comp;
            }
        }
        return 0;
    };

    private static final Comparator<Variant> VAR_FILE_ID_COMPARATOR = (o1, o2) -> {
        Object id1 = o1.getProperty("SOURCE@FILE_ID");
        Object id2 = o2.getProperty("SOURCE@FILE_ID");
        int cmp = String.valueOf(id1).compareTo(String.valueOf(id2));
        if (cmp == 0) {
            return Long.compare(o1.getProperty("SOURCE@FILE_POINTER"), o2.getProperty("SOURCE@FILE_POINTER"));
        }
        return cmp;
    };

    private final LDPruneOptions ldPruneOptions;
    private final String[] pFieldLabels;
    private final int[] leadPFieldIndexes;
    private final boolean retainSignificantOnly;
    private final boolean ldClumping;
    private final boolean prioritizeGeneFeature;

    public LDClumpPipeline(LDPruneOptions ldPruneOptions, String[] pFieldLabels, int[] leadPFieldIndexes,
                           boolean retainSignificantOnly, boolean ldClumping, boolean prioritizeGeneFeature) {
        this.ldPruneOptions = ldPruneOptions;
        this.pFieldLabels = pFieldLabels;
        this.leadPFieldIndexes = leadPFieldIndexes;
        this.retainSignificantOnly = retainSignificantOnly;
        this.ldClumping = ldClumping;
        this.prioritizeGeneFeature = prioritizeGeneFeature;
    }

    public void clumpSortedVariants(DList<Variant> sortedVariants, DList<Variant> retained,
                                    SlottedObjectPool<LDProperty> pool) throws IOException {
        retained.clear();
        if (sortedVariants == null || sortedVariants.isEmpty()) {
            return;
        }
        sortedVariants.sort(Comparator.comparingInt(Variant::getPosition));

        final float r2Cutoff = ldPruneOptions.pruneR2;
        final int windowSizeBP = ldPruneOptions.pruneWindow * 1000;
        final String[] pFieldsPrioritization = resolvePFieldsPrioritization();
        final String[] fieldsPrioritization = resolveFieldsPrioritization();
        final int checkBatchSize = 1000;
        final int mapSizeLimit = 500_000;

        Map<String, edu.sysu.pmglab.gecc.VariantReader> gtyReaders = new THashMap<>();
        TIntObjectMap<TIntHashSet> simplifiedLDUpper = new TIntObjectHashMap<>();
        TIntObjectMap<TIntHashSet> simplifiedLDLower = new TIntObjectHashMap<>();

        DList<Variant> unpruned = DList.init();
        DList<Variant> prePruned = DList.init();

        try {
            int firstPosInBatch = sortedVariants.get(0).getPosition();
            for (Variant variant : sortedVariants) {
                if (variant.numOfAlleles() <= 1) {
                    continue;
                }
                if (!passesPFilter(variant)) {
                    continue;
                }

                if (unpruned.isEmpty() && prePruned.isEmpty()) {
                    firstPosInBatch = variant.getPosition();
                }

                int distance = variant.getPosition() - firstPosInBatch;
                if (distance <= windowSizeBP) {
                    unpruned.add(variant);
                    if (unpruned.size() >= checkBatchSize) {
                        flushAndClean(unpruned, prePruned, gtyReaders, pFieldsPrioritization, fieldsPrioritization,
                                r2Cutoff, simplifiedLDUpper, simplifiedLDLower, pool);
                        if (simplifiedLDUpper.size() > mapSizeLimit) {
                            simplifiedLDUpper.clear();
                            simplifiedLDLower.clear();
                        }
                        if (!prePruned.isEmpty()) {
                            firstPosInBatch = prePruned.get(0).getPosition();
                        }
                    }
                } else {
                    unpruned.add(variant);
                    flushAndClean(unpruned, prePruned, gtyReaders, pFieldsPrioritization, fieldsPrioritization,
                            r2Cutoff, simplifiedLDUpper, simplifiedLDLower, pool);
                    DList<Variant> refined = LDPruner.ldPruning(prePruned, gtyReaders, pFieldsPrioritization, fieldsPrioritization,
                            r2Cutoff, VAR_FILE_ID_COMPARATOR, LD_PAIRS_COMPARATOR, simplifiedLDUpper, simplifiedLDLower, pool);
                    cleanDiscardedMaps(prePruned, refined, simplifiedLDUpper, simplifiedLDLower, pool);
                    prePruned.clear();
                    prePruned.addAll(refined);

                    int safeIndex = 0;
                    while (safeIndex < prePruned.size()
                            && variant.getPosition() - prePruned.get(safeIndex).getPosition() > windowSizeBP) {
                        safeIndex++;
                    }
                    if (safeIndex > 0) {
                        appendAndRelease(prePruned, 0, safeIndex, retained, pool, simplifiedLDUpper, simplifiedLDLower);
                        if (safeIndex < prePruned.size()) {
                            DList<Variant> remaining = DList.init();
                            remaining.addAll(prePruned.subList(safeIndex, prePruned.size()));
                            prePruned.clear();
                            prePruned.addAll(remaining);
                        } else {
                            prePruned.clear();
                        }
                    }
                }
                if (!prePruned.isEmpty()) {
                    firstPosInBatch = prePruned.get(0).getPosition();
                }
            }

            if (!unpruned.isEmpty()) {
                flushAndClean(unpruned, prePruned, gtyReaders, pFieldsPrioritization, fieldsPrioritization,
                        r2Cutoff, simplifiedLDUpper, simplifiedLDLower, pool);
            }
            if (!prePruned.isEmpty()) {
                DList<Variant> finalPruned = LDPruner.ldPruning(prePruned, gtyReaders, pFieldsPrioritization, fieldsPrioritization,
                        r2Cutoff, VAR_FILE_ID_COMPARATOR, LD_PAIRS_COMPARATOR, simplifiedLDUpper, simplifiedLDLower, pool);
                appendAndRelease(finalPruned, 0, finalPruned.size(), retained, pool, simplifiedLDUpper, simplifiedLDLower);
            }
        } finally {
            for (edu.sysu.pmglab.gecc.VariantReader reader : gtyReaders.values()) {
                reader.close();
            }
        }
    }

    private boolean passesPFilter(Variant variant) {
        if (pFieldLabels == null) {
            return true;
        }
        for (int leadPFieldIndex : leadPFieldIndexes) {
            double p = variant.getProperty(pFieldLabels[leadPFieldIndex]);
            if (Double.isNaN(p)) {
                continue;
            }
            if (retainSignificantOnly) {
                if (p <= ldPruneOptions.pruneP) {
                    return true;
                }
            } else if (p > ldPruneOptions.pruneP) {
                return true;
            }
        }
        return false;
    }

    private String[] resolvePFieldsPrioritization() {
        if (!ldClumping || pFieldLabels == null) {
            return null;
        }
        return pFieldLabels;
    }

    private String[] resolveFieldsPrioritization() {
        String[] fields = ldPruneOptions.pruneScoreField;
        if (!prioritizeGeneFeature) {
            return fields;
        }
        if (fields == null || fields.length == 0) {
            return new String[]{"GeneFeature@MarkGeneFeature"};
        }
        for (String field : fields) {
            if (field.endsWith("@MarkGeneFeature")) {
                return fields;
            }
        }
        String[] merged = Arrays.copyOf(fields, fields.length + 1);
        merged[fields.length] = "GeneFeature@MarkGeneFeature";
        return merged;
    }

    private static void flushAndClean(DList<Variant> unpruned, DList<Variant> prePruned,
                                      Map<String, edu.sysu.pmglab.gecc.VariantReader> readers,
                                      String[] pFields, String[] fields, float r2,
                                      TIntObjectMap<TIntHashSet> uMap, TIntObjectMap<TIntHashSet> lMap,
                                      SlottedObjectPool<LDProperty> pool) throws IOException {
        DList<Variant> retained = LDPruner.ldPruning(unpruned, readers, pFields, fields, r2,
                VAR_FILE_ID_COMPARATOR, LD_PAIRS_COMPARATOR, uMap, lMap, pool);
        Set<Variant> retainedSet = new HashSet<>();
        for (Variant v : retained) {
            retainedSet.add(v);
        }
        for (Variant v : unpruned) {
            if (!retainedSet.contains(v)) {
                releaseVariant(v, uMap, lMap, pool);
            }
        }
        unpruned.clear();
        prePruned.addAll(retained);
    }

    private static void cleanDiscardedMaps(DList<Variant> before, DList<Variant> after,
                                           TIntObjectMap<TIntHashSet> uMap, TIntObjectMap<TIntHashSet> lMap,
                                           SlottedObjectPool<LDProperty> pool) {
        if (before.size() == after.size()) {
            return;
        }
        int afterIdx = 0;
        for (int i = 0; i < before.size(); i++) {
            Variant v = before.get(i);
            if (afterIdx < after.size() && v == after.get(afterIdx)) {
                afterIdx++;
            } else {
                releaseVariant(v, uMap, lMap, pool);
            }
        }
    }

    private static void appendAndRelease(DList<Variant> source, int start, int end, DList<Variant> target,
                                         SlottedObjectPool<LDProperty> pool,
                                         TIntObjectMap<TIntHashSet> uMap, TIntObjectMap<TIntHashSet> lMap) {
        for (int i = start; i < end; i++) {
            Variant v = source.get(i);
            target.add(v);
            releaseVariant(v, uMap, lMap, pool);
        }
    }

    private static void releaseVariant(Variant v, TIntObjectMap<TIntHashSet> uMap, TIntObjectMap<TIntHashSet> lMap,
                                       SlottedObjectPool<LDProperty> pool) {
        if (uMap != null) {
            uMap.remove(v.getPosition());
        }
        if (lMap != null) {
            lMap.remove(v.getPosition());
        }
        LDProperty prop = v.getProperty(LDProperty.class.getName());
        if (prop != null) {
            pool.free(prop);
        }
        v.setGenotypes(null);
    }
}
