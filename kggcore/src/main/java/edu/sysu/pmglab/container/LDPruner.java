package edu.sysu.pmglab.container;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.gecc.VariantReader;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.linkagedisequilibrium.GenotypeLD;
import edu.sysu.pmglab.gecc.linkagedisequilibrium.LDProperty;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.io.SourceGtyInputOption;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.objectpool.SlottedObjectPool;
import gnu.trove.map.TIntObjectMap;
import gnu.trove.map.hash.THashMap;
import gnu.trove.set.TIntSet;
import gnu.trove.set.hash.TIntHashSet;

import java.io.IOException;
import java.util.Comparator;
import java.util.Map;

public enum LDPruner {
    INSTANCE;

    static public DList<Variant> ldPruning(DList<Variant> initialVariants, Map<String, VariantReader> gtyReaders,
                                           String[] fieldsPrioritization, float r2Cut,
                                           Comparator<Variant> varFileIDComparator, Comparator<LDPairs> ldPairsComparator,
                                           TIntObjectMap<TIntHashSet> simplifiedLDUpper, TIntObjectMap<TIntHashSet> simplifiedLDLower,
                                           SlottedObjectPool<LDProperty> ldPropertyObjectPool) throws IOException {
        return ldPruning(initialVariants, gtyReaders, null, fieldsPrioritization, r2Cut,
                varFileIDComparator, ldPairsComparator, simplifiedLDUpper, simplifiedLDLower, ldPropertyObjectPool);
    }

    static public DList<Variant> ldPruning(DList<Variant> initialVariants, Map<String, VariantReader> gtyReaders,
                                           String[] pFieldsPrioritization, String[] fieldsPrioritization, float r2Cut,
                                           Comparator<Variant> varFileIDComparator, Comparator<LDPairs> ldPairsComparator,
                                           TIntObjectMap<TIntHashSet> simplifiedLDUpper, TIntObjectMap<TIntHashSet> simplifiedLDLower,
                                           SlottedObjectPool<LDProperty> ldPropertyObjectPool) throws IOException {
        initialVariants.sort(varFileIDComparator);

        String fileId1;
        long pointer1;
        VariantReader reader1;
        Map<String, IntDList> gtyIndividualIDs = new THashMap<>();

        IntDList subjectIDs;
        DList<Variant> gtyAvailableList = DList.init(initialVariants.size());
        for (Variant variant : initialVariants) {
            fileId1 = variant.getProperty("SOURCE@FILE_ID");
            pointer1 = variant.getProperty("SOURCE@FILE_POINTER");
            reader1 = gtyReaders.get(fileId1);
            if (reader1 == null) {
                if (fileId1.endsWith(".pack")) {
                    Packer packer = new Packer().unpack(LiveFile.of(fileId1), LiveFile.of(fileId1 + ".pix"));
                    reader1 = new VariantReader(SourceGtyInputOption.gecc(new ECCTable(packer.get(0))));
                    packer.clear();
                } else {
                    reader1 = new VariantReader(SourceGtyInputOption.gecc(new ECCTable(fileId1)));
                }
                gtyReaders.put(fileId1, reader1);
                if (GlobalPedIndividuals.size() > 0) {
                    subjectIDs = GlobalPedIndividuals.getIndividuals().getUIDs().findIndicesIn(reader1.getIndividuals());
                } else {
                    subjectIDs = null;
                }
                gtyIndividualIDs.put(fileId1, subjectIDs);
            } else {
                subjectIDs = gtyIndividualIDs.get(fileId1);
            }
            reader1.seek(pointer1);

            Variant gtyVariant = reader1.read();
            variant.setGenotypes(gtyVariant.getGenotypes().subGenotypes(subjectIDs).toBiallelic(
                    gtyVariant.indexOfAllele(variant.alleleOfIndex(0)),
                    gtyVariant.indexOfAllele(variant.alleleOfIndex(1)), -1));
            if (variant.getGenotypes() == null || variant.getGenotypes().size() == 0) {
                continue;
            }
            gtyAvailableList.add(variant);
        }
        gtyAvailableList.sort(Variant::compareTo);

        DList<LDPairs> linkedVarScores = DList.init();
        int size = gtyAvailableList.size();
        DList<TIntSet> linkedIndexes = DList.init(size);
        for (int i = 0; i < size; i++) {
            TIntSet linkedIndex = new TIntHashSet();
            linkedIndex.add(i);
            linkedIndexes.add(linkedIndex);
        }

        Variant variant0, variant1;
        IRecord record;
        int pos0, pos1;
        TIntHashSet upperSet, lowerSet;
        TIntSet linkedIndex;
        for (int i = 0; i < size; i++) {
            variant0 = gtyAvailableList.get(i);
            pos0 = variant0.getPosition();
            upperSet = simplifiedLDUpper.get(pos0);
            if (upperSet == null) {
                upperSet = new TIntHashSet();
                simplifiedLDUpper.put(variant0.getPosition(), upperSet);
            }

            lowerSet = simplifiedLDLower.get(variant0.getPosition());
            if (lowerSet == null) {
                lowerSet = new TIntHashSet();
                simplifiedLDLower.put(variant0.getPosition(), lowerSet);
            }
            linkedIndex = linkedIndexes.get(i);

            for (int t = i + 1; t < size; t++) {
                variant1 = gtyAvailableList.get(t);
                pos1 = variant1.getPosition();
                if (lowerSet.contains(pos1)) {
                    continue;
                }
                if (upperSet.contains(pos1)) {
                    linkedIndex.add(t);
                    linkedIndexes.get(t).add(i);
                    continue;
                }

                if (variant0.getProperty(LDProperty.class.getName()) == null) {
                    variant0.setProperty(LDProperty.class.getName(), ldPropertyObjectPool.alloc().reload(variant0));
                }
                if (variant1.getProperty(LDProperty.class.getName()) == null) {
                    variant1.setProperty(LDProperty.class.getName(), ldPropertyObjectPool.alloc().reload(variant1));
                }

                record = GenotypeLD.INSTANCE.map(variant0, variant1);
                if (Math.abs((float) record.get("R^2")) >= r2Cut) {
                    linkedIndex.add(t);
                    linkedIndexes.get(t).add(i);
                    upperSet.add(pos1);
                } else {
                    lowerSet.add(pos1);
                }
            }
        }

        String valS;
        double[] rankScores;
        DList<Variant> retainedVariants = DList.init(size);
        int sizeScoreIndex, mafScoreIndex;
        double p, nonNA;
        for (int i = 0; i < size; i++) {
            variant0 = gtyAvailableList.get(i);
            if (pFieldsPrioritization == null && fieldsPrioritization == null) {
                rankScores = new double[2];
                rankScores[1] = variant0.getGenotypes().counter().getAF();
                if (rankScores[1] > 0.5) {
                    rankScores[1] = 1 - rankScores[1];
                }
                sizeScoreIndex = 0;
            } else if (pFieldsPrioritization != null && fieldsPrioritization == null) {
                rankScores = new double[4];
                valS = variant0.getProperty(pFieldsPrioritization[0]).toString();
                p = Double.parseDouble(valS);
                if (p == 0) {
                    rankScores[1] = 300;
                } else {
                    rankScores[1] = -Math.log10(p);
                }
                nonNA = 0;
                for (int j = 1; j < pFieldsPrioritization.length; j++) {
                    valS = variant0.getProperty(pFieldsPrioritization[j]).toString();
                    p = Double.parseDouble(valS);
                    if (!Double.isNaN(p)) {
                        nonNA += 1;
                    }
                }
                rankScores[0] += nonNA;
                mafScoreIndex = rankScores.length - 1;
                rankScores[mafScoreIndex] = variant0.getGenotypes().counter().getAF();
                if (rankScores[mafScoreIndex] > 0.5) {
                    rankScores[mafScoreIndex] = 1 - rankScores[mafScoreIndex];
                }
                sizeScoreIndex = rankScores.length - 2;
            } else if (pFieldsPrioritization == null) {
                rankScores = new double[fieldsPrioritization.length + 2];
                for (int j = 0; j < fieldsPrioritization.length; j++) {
                    valS = variant0.getProperty(fieldsPrioritization[j]).toString();
                    rankScores[j] = Double.parseDouble(valS);
                    if (fieldsPrioritization[j].endsWith("@MarkGeneFeature") || fieldsPrioritization[j].endsWith("@P")) {
                        rankScores[j] = -rankScores[j];
                    }
                }
                mafScoreIndex = fieldsPrioritization.length + 1;
                rankScores[mafScoreIndex] = variant0.getGenotypes().counter().getAF();
                if (rankScores[mafScoreIndex] > 0.5) {
                    rankScores[mafScoreIndex] = 1 - rankScores[mafScoreIndex];
                }
                sizeScoreIndex = fieldsPrioritization.length;
            } else {
                rankScores = new double[2 + fieldsPrioritization.length + 2];
                valS = variant0.getProperty(pFieldsPrioritization[0]).toString();
                p = Double.parseDouble(valS);
                if (p == 0) {
                    rankScores[1] = 300;
                } else {
                    rankScores[1] = -Math.log10(p);
                }
                nonNA = 0;
                for (int j = 1; j < pFieldsPrioritization.length; j++) {
                    valS = variant0.getProperty(pFieldsPrioritization[j]).toString();
                    p = Double.parseDouble(valS);
                    if (!Double.isNaN(p)) {
                        nonNA += 1;
                    }
                }
                rankScores[0] += nonNA;
                for (int j = 0; j < fieldsPrioritization.length; j++) {
                    valS = variant0.getProperty(fieldsPrioritization[j]).toString();
                    rankScores[j + 2] = Double.parseDouble(valS);
                    if (fieldsPrioritization[j].endsWith("@MarkGeneFeature")) {
                        rankScores[j + 2] = -rankScores[j + 2];
                    }
                }
                mafScoreIndex = rankScores.length - 1;
                rankScores[mafScoreIndex] = variant0.getGenotypes().counter().getAF();
                if (rankScores[mafScoreIndex] > 0.5) {
                    rankScores[mafScoreIndex] = 1 - rankScores[mafScoreIndex];
                }
                sizeScoreIndex = rankScores.length - 2;
            }
            linkedVarScores.add(new LDPairs(i, linkedIndexes.get(i), rankScores, sizeScoreIndex));
        }

        if (!linkedVarScores.isEmpty()) {
            IntDList retainedIndexes = multiConditionalPrune(linkedVarScores, ldPairsComparator);
            size = retainedIndexes.size();
            TIntSet retainedIndexSet = new TIntHashSet();
            for (int i = 0; i < size; i++) {
                retainedVariants.add(gtyAvailableList.get(retainedIndexes.get(i)));
                retainedIndexSet.add(retainedIndexes.get(i));
            }
            size = gtyAvailableList.size();
            for (int i = 0; i < size; i++) {
                if (!retainedIndexSet.contains(i)) {
                    gtyAvailableList.get(i).setGenotypes(null);
                }
            }
        }
        retainedVariants.sort(Variant::compareTo);
        return retainedVariants;
    }

    static IntDList multiConditionalPrune(DList<LDPairs> linkedVarScores, Comparator<LDPairs> comparator) {
        int size, id;
        LDPairs first;
        TIntSet indices;

        DList<LDPairs> linkedVarScoresTmp0 = DList.init();
        for (LDPairs ldPairs : linkedVarScores) {
            if (ldPairs.indices.size() > 1) {
                linkedVarScoresTmp0.add(ldPairs);
            }
        }
        DList<LDPairs> linkedVarScoresTmp1 = DList.init();
        while (!linkedVarScoresTmp0.isEmpty()) {
            linkedVarScoresTmp0.sort(comparator);
            id = 0;
            size = linkedVarScoresTmp0.size();
            while (id < size) {
                if (linkedVarScoresTmp0.get(id).indices.size() <= 1) {
                    id++;
                } else {
                    break;
                }
            }
            if (id == size) {
                break;
            }
            first = linkedVarScoresTmp0.get(id);
            indices = first.indices;
            int finalIndex = first.initIndex;
            indices.forEach(i -> {
                linkedVarScores.get(i).indices.remove(finalIndex);
                linkedVarScores.get(i).updateSizeScore();
                return true;
            });
            indices.clear();

            for (LDPairs ldPairs : linkedVarScoresTmp0) {
                if (ldPairs.indices.size() > 1) {
                    linkedVarScoresTmp1.add(ldPairs);
                }
            }
            linkedVarScoresTmp0.clear();
            linkedVarScoresTmp0.addAll(linkedVarScoresTmp1);
            linkedVarScoresTmp1.clear();
        }
        IntDList retainedIndices = IntDList.init();
        for (LDPairs linkedVar : linkedVarScores) {
            if (!linkedVar.indices.isEmpty()) {
                retainedIndices.add(linkedVar.initIndex);
            }
        }
        return retainedIndices;
    }
}
