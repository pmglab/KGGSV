package edu.sysu.pmglab.analysis;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.container.list.DList;
import gnu.trove.map.hash.THashMap;
import gnu.trove.set.hash.THashSet;

import java.util.Arrays;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;

public class CalcRegionSet {
    DList<GenomeRegion> regions;
    double interactedMutCountScoreCase = Double.NaN;
    double interactedMutCountCase = Double.NaN;
    double interactedMutCountScoreCtl = Double.NaN;
    double interactedMutCountCtl = Double.NaN;
    String allRegionIDsFull;
    String allRegionNameFull;
    String allRegionIDs;
    String name;
    String description;
    int[] types;
    double[] finalFeatureScore;

    public String getName() {
        return name;
    }

    public String getDescription() {
        return description;
    }

    public CalcRegionSet(String name, String description) {
        this.name = name;
        this.description = description;
    }


    public void setFinalFeatureScore(double[] finalFeatureScore) {
        this.finalFeatureScore = finalFeatureScore;
    }

    //in case this will be updated by parallel tasks. The interactedMutCountScoreCtl,interactedMutCountScoreCase are not thread-safe.
    public void preComputeAllMutScores() {
        getMutNumCase(0.5);
        getInteractedMutNumCase(0.5, false);
        getMutNumRef(0.5, false);
        getInteractedMutNumControl(0.5, false);
        getMutNumControl(0.5);
    }

    public double[] getFinalFeatureScore() {
        return finalFeatureScore;
    }

    public CalcRegionSet() {
    }

    public void setRegions(DList<GenomeRegion> regions) {
        this.regions = regions;
    }

    public void addRegion(GenomeRegion region) {
        if (regions == null) {
            regions = DList.init();
        }
        regions.add(region);
    }

    public DList<GenomeRegion> getRegions() {
        return regions;
    }


    public String getStart() {
        if (regions == null) {
            return null;
        }

        StringBuilder sb = new StringBuilder();
        for (GenomeRegion region : regions) {
            sb.append(region.start);
            sb.append(";");
        }
        return sb.substring(0, sb.length() - 1);
    }

    public String getChromID() {
        if (regions == null) {
            return null;
        }

        StringBuilder sb = new StringBuilder();
        for (GenomeRegion region : regions) {
            sb.append(region.getChromID());
            sb.append(";");
        }
        return sb.substring(0, sb.length() - 1);
    }


    public String getEnd() {
        if (regions == null) {
            return null;
        }

        StringBuilder sb = new StringBuilder();
        for (GenomeRegion region : regions) {
            sb.append(region.end);
            sb.append(";");
        }
        return sb.substring(0, sb.length() - 1);
    }

    public int[] getTypes() {
        if (regions == null) {
            return null;
        }
        if (types == null) {
            types = new int[regions.size()];
            for (int i = 0; i < types.length; i++) {
                types[i] = regions.get(i).getType();
            }
        }
        return types;
    }

    public String getAllRegionIDsFull() {
        if (regions == null) {
            return null;
        }
        if (allRegionIDsFull == null) {
            StringBuilder sb = new StringBuilder();
            for (GenomeRegion region : regions) {
                sb.append(region.getLabel()).append("#").append(region.getType());
                sb.append(";");
            }
            allRegionIDsFull = sb.substring(0, sb.length() - 1);
        }
        return allRegionIDsFull;
    }

    public String getAllRegionNameFull(IndexableSet<String> geneSymbolMap) {

        if (regions == null) {
            return null;
        }
        if (allRegionNameFull == null) {
            StringBuilder sb = new StringBuilder();
            for (GenomeRegion region : regions) {
                sb.append(geneSymbolMap.valueOf(Integer.parseInt(region.getLabel())));
                sb.append(";");
            }
            allRegionNameFull = sb.substring(0, sb.length() - 1);
        }
        return allRegionNameFull;
    }

    public String getAllRegionIDs() {
        if (regions == null) {
            return null;
        }
        if (allRegionIDs == null) {
            StringBuilder sb = new StringBuilder();
            for (GenomeRegion region : regions) {
                sb.append(region.getLabel());
                sb.append(";");
            }
            allRegionIDs = sb.substring(0, sb.length() - 1);
        }
        return allRegionIDs;
    }

    public int getInteractedMutNumCaseFull(double bin) {
        if (regions == null) {
            return 0;
        }
        int size = regions.size();

        if (!Double.isNaN(interactedMutCountScoreCase)) {
            if (bin <= 0) {
                return (int) (interactedMutCountCase);
            } else
                return (int) (interactedMutCountScoreCase / bin);
        }

        Set<String> intersectIDs = new THashSet<>(regions.get(0).caseIDMutMaxScoreMap.keySet());
        for (int i = 1; i < size; i++) {
            intersectIDs.retainAll(regions.get(i).caseIDMutMaxScoreMap.keySet());
            if (intersectIDs.isEmpty()) {
                interactedMutCountCase = 0;
                interactedMutCountScoreCase = 0;
                return 0;
            }
        }
        interactedMutCountCase = intersectIDs.size();
        double combinedScore;
        interactedMutCountScoreCase = 0;
        for (String id : intersectIDs) {
            combinedScore = 1;
            for (GenomeRegion region : regions) {
                combinedScore *= region.getScoreByCaseID(id);
            }
            interactedMutCountScoreCase += combinedScore;
        }
        if (bin <= 0) {
            return intersectIDs.size();
        }
        combinedScore = interactedMutCountScoreCase / bin;
        return (int) combinedScore;
    }

    public int getInteractedMutNumCase(double bin, boolean cutoffModel) {
        if (cutoffModel) {
            return getInteractedMutNumCaseCutoff(bin);
        } else {
            return getInteractedMutNumCaseFull(bin);
        }
    }

    public int getInteractedMutNumCaseCutoff(double bin) {
        if (regions == null) {
            return 0;
        }
        int size = regions.size();

        Set<String> intersectIDs = new THashSet<>(regions.get(0).caseIDMutMaxScoreMap.keySet());
        for (int i = 1; i < size; i++) {
            intersectIDs.retainAll(regions.get(i).caseIDMutMaxScoreMap.keySet());
            if (intersectIDs.isEmpty()) {
                return 0;
            }
        }
        if (bin <= 0) {
            return intersectIDs.size();
        }

        float number, score = 0, combinedScore = 0;
        for (String id : intersectIDs) {
            number = 1;
            for (GenomeRegion region : regions) {
                score = region.getScoreByCaseID(id);
                if (Float.isNaN(score)) {
                    if (region.getMidMutScoreCase() >= bin) {
                        score = 1;
//                        score = region.getMidMutScoreCase();
                    } else {
                        score = 0;
                    }
                } else {
                    if (score >= bin) {
                        score = 1;
                    } else {
                        score = 0;
                    }
                }
                number *= score;
                if (number == 0) {
                    break;
                }
            }
            combinedScore += number;
        }
        return (int) combinedScore;
    }


    public double[][] getInteractedMutNumCaseControlCutoff(double bin, double[][] mutCountIndiv, boolean hasIntercept, int[] altCountIndiv) {
        if (regions == null) {
            return null;
        }

        Map<String, int[]> interactedMutCountScoreMap = new THashMap<>();
        float score = 0;
        int[] counts;

        for (GenomeRegion region : regions) {
            for (String id : region.caseIDMutMaxScoreMap.keySet()) {
                score = region.getScoreByCaseID(id);
                if (bin <= 0) {
                    interactedMutCountScoreMap.getOrDefault(id, new int[]{0})[0]++;
                    continue;
                }
                if (Float.isNaN(score)) {
                    if (region.getMidMutScoreCase() >= bin) {
                        score = 1;
                    } else {
                        score = 0;
                    }
                } else {
                    if (score >= bin) {
                        score = 1;

                    } else {
                        score = 0;
                    }
                }
                counts = interactedMutCountScoreMap.computeIfAbsent(id, k -> new int[]{0});
                counts[0] += (int) score;

            }
            for (String id : region.controlIDMutMaxScoreMap.keySet()) {
                score = region.getScoreByCaseID(id);
                if (bin <= 0) {
                    interactedMutCountScoreMap.getOrDefault(id, new int[]{0})[0]++;
                    continue;
                }
                if (Float.isNaN(score)) {
                    if (region.getMidMutScoreCase() >= bin) {
                        score = 1;
                    } else {
                        score = 0;
                    }
                } else {
                    if (score >= bin) {
                        score = 1;
                    } else {
                        score = 0;
                    }
                }
                counts = interactedMutCountScoreMap.computeIfAbsent(id, k -> new int[]{0});
                counts[0] += (int) score;
            }
        }
        int size = mutCountIndiv.length;
        double[][] generatedMutCountCoves = new double[size][];
        if (hasIntercept) {
            for (int i = 0; i < size; i++) {
                generatedMutCountCoves[i] = new double[2 + mutCountIndiv[i].length];
                generatedMutCountCoves[i][0] = 1;
                generatedMutCountCoves[i][1] = 0;
                System.arraycopy(mutCountIndiv[i], 0, generatedMutCountCoves[i], 2, mutCountIndiv[i].length);
            }
        } else {
            for (int i = 0; i < size; i++) {
                generatedMutCountCoves[i] = new double[1 + mutCountIndiv[i].length];
                generatedMutCountCoves[i][0] = 0;
                System.arraycopy(mutCountIndiv[i], 0, generatedMutCountCoves[i], 1, mutCountIndiv[i].length);
            }
        }

        altCountIndiv[0] = 0;
        int id;
        int index = 0;
        if (hasIntercept) {
            index = 1;
        }
        for (Map.Entry<String, int[]> entry : interactedMutCountScoreMap.entrySet()) {
            id = Integer.parseInt(entry.getKey());
            generatedMutCountCoves[id][index] = entry.getValue()[0];
            if (generatedMutCountCoves[id][index] > 0) {
                altCountIndiv[0]++;
            }
        }

        return generatedMutCountCoves;
    }


    public double[][] getMutScores4CaseControl(int subjectNum, DList<String> availableGenes) {
        if (regions == null) {
            return null;
        }

        float score = 0;
        GenomeRegion region;
        int regionNum = regions.size();

        double[][] indiviGeneMutScores = new double[subjectNum][regionNum];

        for (int i = 0; i < subjectNum; i++) {
            Arrays.fill(indiviGeneMutScores[i], 0);
        }
        int subID, regionID;
        IntDList nonZeroRegions = IntDList.init();
        boolean hasNonZero;
        Set<String> availableGeneSet = new HashSet<>();
        for (int i = 0; i < regionNum; i++) {
            region = regions.get(i);
            hasNonZero = false;
            for (String id : region.caseIDMutMaxScoreMap.keySet()) {
                score = region.getScoreByCaseID(id);
                availableGeneSet.add(region.label);
                if (!Float.isNaN(score)) {
                    hasNonZero = true;
                }
                //subID=subjectIDMap.indexOf(id);
                //Note the case control IDS are from  COUNT_ALT_*_SubID fields which has the same order of GlobalPedIndividuals
                subID = Integer.parseInt(id);
                indiviGeneMutScores[subID][i] = score;

            }
            for (String id : region.controlIDMutMaxScoreMap.keySet()) {
                score = region.getScoreByControlID(id);
                if (!Float.isNaN(score)) {
                    hasNonZero = true;
                }
                //subID=subjectIDMap.indexOf(id);
                //Note the case control IDS are from  COUNT_ALT_*_SubID fields which has the same order of GlobalPedIndividuals
                subID = Integer.parseInt(id);
                indiviGeneMutScores[subID][i] = score;
            }
            if (hasNonZero) {
                nonZeroRegions.add(i);
            }
        }
        if (nonZeroRegions.size() < regionNum) {
            regionNum = nonZeroRegions.size();
            availableGenes.clear();
            availableGenes.addAll(availableGeneSet);
//            DList<String> tmpGenes = DList.init(availableGeneSet);
//            availableGenes.clear();
//            for (int j = 0; j < regionNum; j++) {
//                availableGenes.add(tmpGenes.get(nonZeroRegions.get(j)));
//            }
            double[][] indiviGeneMutScoreTmp = indiviGeneMutScores;
            indiviGeneMutScores = new double[subjectNum][regionNum];
            for (int i = 0; i < subjectNum; i++) {
                for (int j = 0; j < regionNum; j++) {
                    indiviGeneMutScores[i][j] = indiviGeneMutScoreTmp[i][nonZeroRegions.get(j)];
                }
            }
        }


        return indiviGeneMutScores;
    }

    public int getInteractedMutNumControl(double bin, boolean cutoffModel) {
        if (cutoffModel) {
            return getInteractedMutNumControlCutoff(bin);
        } else {
            return getInteractedMutNumControlFull(bin);
        }
    }

    private int getInteractedMutNumControlFull(double bin) {
        if (regions == null) {
            return 0;
        }
        int size = regions.size();

        if (!Double.isNaN(interactedMutCountScoreCtl)) {
            if (bin <= 0) {
                return (int) (interactedMutCountCtl);
            } else
                return (int) (interactedMutCountScoreCtl / bin);
        }

        Set<String> intersectIDs = new HashSet<>(regions.get(0).controlIDMutMaxScoreMap.keySet());
        for (int i = 1; i < size; i++) {
            intersectIDs.retainAll(regions.get(i).controlIDMutMaxScoreMap.keySet());
            if (intersectIDs.isEmpty()) {
                interactedMutCountCtl = 0;
                interactedMutCountScoreCtl = 0;
                return 0;
            }
        }
        interactedMutCountCtl = intersectIDs.size();
        double combinedScore;
        interactedMutCountScoreCtl = 0;
        for (String id : intersectIDs) {
            combinedScore = 1;
            for (GenomeRegion region : regions) {
                combinedScore *= region.getScoreByControlID(id);
            }
            interactedMutCountScoreCtl += combinedScore;
        }
        if (bin <= 0) {
            return intersectIDs.size();
        }
        combinedScore = interactedMutCountScoreCtl / bin;
        return (int) combinedScore;
    }

    public int getInteractedMutNumControlCutoff(double bin) {
        if (regions == null) {
            return 0;
        }
        int size = regions.size();

        Set<String> intersectIDs = new HashSet<>(regions.get(0).controlIDMutMaxScoreMap.keySet());
        for (int i = 1; i < size; i++) {
            intersectIDs.retainAll(regions.get(i).controlIDMutMaxScoreMap.keySet());
            if (intersectIDs.isEmpty()) {
                return 0;
            }
        }
        if (bin <= 0) {
            return (intersectIDs.size());
        }
        float totalScore = 0, combinedScore, score;

        for (String id : intersectIDs) {
            combinedScore = 1;
            for (GenomeRegion region : regions) {
                score = region.getScoreByControlID(id);
                if (Float.isNaN(score)) {
                    if (region.getMidMutScoreControl() >= bin) {
                        score = 1;
                    } else {
                        score = 0;
                    }
                } else {
                    if (score >= bin) {
                        score = 1;
                    } else {
                        score = 0;
                    }
                }
                combinedScore *= score;
                if (combinedScore == 0) {
                    break;
                }
            }
            totalScore += combinedScore;
        }

        return (int) totalScore;
    }

    public double getMutNumControl(double bin) {
        if (regions == null) {
            return 0;
        }
        double mutNum = 1;
        for (GenomeRegion region : regions) {
            mutNum *= region.getMutNumControl(bin);
        }
        return mutNum;
    }

    public double getMutNumCase(double bin) {
        if (regions == null) {
            return 0;
        }
        double mutNum = 1;
        for (GenomeRegion region : regions) {
            mutNum *= region.getMutNumCase(bin);
        }
        return mutNum;
    }


    public double getMutNumRef(double bin, boolean cutoffModel) {
        if (regions == null) {
            return 0;
        }
        double mutNum = 1;
        for (GenomeRegion region : regions) {
            if (cutoffModel) {
                mutNum *= region.getRefMutNumCutoff(bin);
            } else {
                mutNum *= region.getRefMutNumFull(bin);
            }

        }
        return mutNum;
    }

    public int getDiff(double bin, boolean cutoffModel) {
        if (regions == null) {
            return 0;
        }
        float mutNum = getInteractedMutNumCase(bin, cutoffModel) - (float) getMutNumRef(bin, cutoffModel);
        return Math.round(mutNum);
    }


    public double[] getRegionScores() {
        if (regions == null) {
            return null;
        }
        if (regions.size() == 1) {
            return regions.get(0).getRegionScores();
        }
        double[] regionScores = new double[regions.get(0).getRegionScores().length];
        Arrays.fill(regionScores, 1);
        for (GenomeRegion region : regions) {
            double[] regionScores1 = region.getRegionScores();
            for (int i = 0; i < regionScores.length; i++) {
                regionScores[i] *= regionScores1[i]; // FIXME: 这个在IRUNNER里应该是乘法
            }
        }
        return regionScores;
    }

    double z = Double.NaN, p = Double.NaN, q = Double.NaN;

    public double getZ() {
        return z;
    }

    public void setZ(double z) {
        this.z = z;
    }

    public double getP() {
        return p;
    }

    public void setP(double p) {
        this.p = p;
    }

    public double getQ() {
        return q;
    }

    public void setQ(double q) {
        this.q = q;
    }
}
