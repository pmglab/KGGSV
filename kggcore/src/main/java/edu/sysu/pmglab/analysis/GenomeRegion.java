package edu.sysu.pmglab.analysis;

import cern.colt.list.DoubleArrayList;
import cern.jet.stat.Descriptive;

import edu.sysu.pmglab.annotation.SeqSegment;
import edu.sysu.pmglab.container.NamedInt64RangeList;
import edu.sysu.pmglab.container.list.FloatDList;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.rangelist.Int64RangeList;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import gnu.trove.map.TObjectFloatMap;
import gnu.trove.map.hash.TObjectFloatHashMap;

import java.lang.reflect.Field;
import java.util.Map;

/**
 * @author jianglin
 * This is a broad-sense of genomic regions to store calculation results.
 * The convetional genes can also be treated as a types of genomic regions
 */
public class GenomeRegion extends SeqSegment {

    // GeneSubRegionInt64RangeList outcomeVarPointers = new GeneSubRegionInt64RangeList();
    Int64RangeList outcomeVarPointers;
    // GeneSubRegionInt64RangeList explainVarPointers = new GeneSubRegionInt64RangeList();
    Int64RangeList explainVarPointers;
    DList<String> sameRegionsLabel = null;


    String label;
    int type;
    long startPointer = -1, endPointer = -1;

    DList<Variant> variants;
    double midMutScoreCase = Double.NaN;
    double accuMutCountScoreCase = Double.NaN;
    boolean allScoreMissingCase = false;
    double midRefMutScore = Double.NaN;
    double accuMutCountRef = Double.NaN;
    double accuMutCountScoreRef = Double.NaN;
    boolean allScoreMissingRef = false;
    TObjectFloatMap<String> caseIDMutMaxScoreMap;
    FloatDList mutUniqueScoreCase;
    TObjectFloatMap<String> controlIDMutMaxScoreMap;
    FloatDList mutUniqueScoreControl;
    double midMutScoreControl = Double.NaN;
    double accuMutCountScoreControl = Double.NaN;
    boolean allScoreMissingControl = false;
    Map<String, FloatDList> controlIDMutAllScoreMap;
    Map<String, FloatDList> caseIDMutAllScoreMap;
    FloatDList mutCountScoreListRef;
    double[] regionScores;
    int[] featureScoreCounts;

    public void setMutCountScoreListRef(FloatDList mutCountScoreListRef) {
        this.mutCountScoreListRef = mutCountScoreListRef;
    }

    public FloatDList getMutCountScoreListRef() {
        return mutCountScoreListRef;
    }

    public int getMutNumCase(double bin) {
        if (caseIDMutMaxScoreMap == null || caseIDMutMaxScoreMap.isEmpty()) {
            return 0;
        }
        if (bin <= 0) {
            return caseIDMutMaxScoreMap.size();
        }
        if (!Double.isNaN(accuMutCountScoreCase)) {
            return (int) (accuMutCountScoreCase / bin);
        }
        getAccuMutCountScoreCase();
        return (int) (accuMutCountScoreCase / bin);
    }

    public int getMutNumControl(double bin) {
        if (controlIDMutMaxScoreMap == null || controlIDMutMaxScoreMap.isEmpty()) {
            return 0;
        }
        if (bin <= 0) {
            return controlIDMutMaxScoreMap.size();
        }
        if (!Double.isNaN(accuMutCountScoreControl)) {
            return (int) (accuMutCountScoreControl / bin);
        }
        getAccuMutCountScoreControl();
        return (int) (accuMutCountScoreControl / bin);
    }

    public float getScoreByCaseID(String caseID) {
        float score = this.caseIDMutMaxScoreMap.get(caseID);
        if (Float.isNaN(score)) {
            return this.getMidMutScoreCase();
        }
        return score;
    }


    public float getScoreByControlID(String ctlID) {
        float score = this.controlIDMutMaxScoreMap.get(ctlID);
        if (Float.isNaN(score)) {
            return this.getMidMutScoreCase();
        }
        return score;
    }

    public void addCaseSubjectIDMutMaxScore(String[] ids, float score) {
        if (caseIDMutMaxScoreMap == null) {
            caseIDMutMaxScoreMap = new TObjectFloatHashMap<>();
        }
        if (mutUniqueScoreCase == null) {
            mutUniqueScoreCase = FloatDList.init();
        }
        if (ids == null) {
            return;
        }
        if (!Float.isNaN(score)) {
            mutUniqueScoreCase.add(score);
        }
        //recode the variant with the largest score or the sum of score decide by countOnce
        for (String id : ids) {
            if (!caseIDMutMaxScoreMap.keySet().contains(id)) {
                caseIDMutMaxScoreMap.put(id, score);
            } else {
                float availScore = caseIDMutMaxScoreMap.get(id);
                if (availScore < score) {
                    caseIDMutMaxScoreMap.put(id, score);
                }
            }
        }
    }

    public void addControlSubjectIDMutMaxScore(String[] ids, float score) {
        if (controlIDMutMaxScoreMap == null) {
            controlIDMutMaxScoreMap = new TObjectFloatHashMap<>();
        }
        if (mutUniqueScoreControl == null) {
            mutUniqueScoreControl = FloatDList.init();
        }
        if (ids == null) {
            return;
        }
        if (!Float.isNaN(score)) {
            mutUniqueScoreControl.add(score);
        }
        //recode the variant with the largest score or the sum of score decide by countOnce
        for (String id : ids) {
            if (!controlIDMutMaxScoreMap.keySet().contains(id)) {
                controlIDMutMaxScoreMap.put(id, score);
            } else {
                float availScore = controlIDMutMaxScoreMap.get(id);
                if (availScore < score) {
                    controlIDMutMaxScoreMap.put(id, score);
                }
            }
        }
    }

    public void addCaseSubjectIDMutSumScore(String[] ids, float score) {
        if (caseIDMutMaxScoreMap == null) {
            caseIDMutMaxScoreMap = new TObjectFloatHashMap<>();
        }
        if (mutUniqueScoreCase == null) {
            mutUniqueScoreCase = FloatDList.init();
        }
        if (ids == null) {
            return;
        }
        if (!Float.isNaN(score)) {
            mutUniqueScoreCase.add(score);
        }
        //recode the variant with the largest score or the sum of score decide by countOnce
        for (String id : ids) {
            if (!caseIDMutMaxScoreMap.keySet().contains(id)) {
                caseIDMutMaxScoreMap.put(id, score);
            } else {
//                float availScore = caseIDMutMaxScoreMap.get(id) + score;
//                caseIDMutMaxScoreMap.put(id, availScore);
                StringBuilder idBuilder = new StringBuilder(id);
                while (true){
                    idBuilder.append("+");
                    if(!caseIDMutMaxScoreMap.keySet().contains(idBuilder.toString())){
                        caseIDMutMaxScoreMap.put(id, score);
                        break;
                    }
                }
            }
        }
    }
    public void addRefFreqScore(float freq, float score) {
        if (mutCountScoreListRef == null) {
            mutCountScoreListRef = FloatDList.init();
        }
        mutCountScoreListRef.add(freq);
        mutCountScoreListRef.add(score);
    }


    public void addControlSubjectIDMutSumScore(String[] ids, float score) {
        if (controlIDMutMaxScoreMap == null) {
            controlIDMutMaxScoreMap = new TObjectFloatHashMap<>();
        }
        if (mutUniqueScoreControl == null) {
            mutUniqueScoreControl = FloatDList.init();
        }
        if (ids == null) {
            return;
        }
        if (!Float.isNaN(score)) {
            mutUniqueScoreControl.add(score);
        }
        //recode the variant with the largest score or the sum of score decide by countOnce
        for (String id : ids) {
            if (!controlIDMutMaxScoreMap.keySet().contains(id)) {
                controlIDMutMaxScoreMap.put(id, score);
            } else {
//                float availScore = controlIDMutMaxScoreMap.get(id) + score;
//                controlIDMutMaxScoreMap.put(id, availScore);
//                mutUniqueScoreControl.add(availScore);
                StringBuilder idBuilder = new StringBuilder(id);
                while (true){
                    idBuilder.append("+");
                    if(!controlIDMutMaxScoreMap.keySet().contains(idBuilder.toString())){
                        controlIDMutMaxScoreMap.put(id, score);
                        break;
                    }
                }
            }
        }
    }

    public void calcMidMutScoreCase() {
        DoubleArrayList values = new DoubleArrayList();
        int missingNum = 0, size = mutUniqueScoreCase.size();
        for (int i = 0; i < size; i++) {
            float score = mutUniqueScoreCase.get(i);
            if (Double.isNaN(score)) {
                missingNum++;
            } else {
                //midMutScore += mutCountScore.get(i + i + 1);
                values.add(score);
            }
        }
        if (size - missingNum == 0) {
            // assume  no weight score =-1
            midMutScoreCase = Float.NaN;
            allScoreMissingCase = true;
        } else {
            values.quickSort();
            midMutScoreCase = Descriptive.median(values);
            //midMutScore = midMutScore / (size - missingNum);
        }
    }

    public float[] getMutMaxScoreCase() {
        return caseIDMutMaxScoreMap.values();
    }

    public FloatDList getMutUniqueScoreCase() {
        return mutUniqueScoreCase;
    }

    public FloatDList getMutUniqueScoreControl() {
        return mutUniqueScoreControl;
    }

    public double getAccuMutCountScoreCase() {
        if (!Double.isNaN(accuMutCountScoreCase)) {
            return accuMutCountScoreCase;
        }
        float[] scores = caseIDMutMaxScoreMap.values();
        if (Double.isNaN(midMutScoreCase)) {
            calcMidMutScoreCase();
            if (allScoreMissingCase) {
                //warning; when all scores are missing, the count is used. but the scale may be different
//                for (int i = 0; i < size; i++) {
//                    num += depMutCountScore.get(i + i);
//                }
                return 0;
            }
        }
        accuMutCountScoreCase = 0;
        for (float score : scores) {
            if (Double.isNaN(score)) {
                accuMutCountScoreCase += midMutScoreCase;
            } else {
                accuMutCountScoreCase += score;
            }
        }
        return accuMutCountScoreCase;
    }

    public float[] getMutMaxScoreControl() {
        return controlIDMutMaxScoreMap.values();
    }

    public void calcMidMutScoreControl() {
        DoubleArrayList values = new DoubleArrayList();
        int missingNum = 0, size = mutUniqueScoreControl.size();
        for (int i = 0; i < size; i++) {
            float score = mutUniqueScoreControl.get(i);
            if (Double.isNaN(score)) {
                missingNum++;
            } else {
                //midMutScore += mutCountScore.get(i + i + 1);
                values.add(score);
            }
        }
        if (size - missingNum == 0) {
            // assume  no weight score =-1
            midMutScoreControl = Float.NaN;
            allScoreMissingControl = true;
        } else {
            values.quickSort();
            midMutScoreControl = Descriptive.median(values);
            //midMutScore = midMutScore / (size - missingNum);
        }
    }

    public double getAccuMutCountScoreControl() {
        if (!Double.isNaN(accuMutCountScoreControl)) {
            return accuMutCountScoreControl;
        }
        float[] scores = controlIDMutMaxScoreMap.values();
        if (Double.isNaN(midMutScoreControl)) {
            calcMidMutScoreControl();
            if (allScoreMissingControl) {
                //warning; when all scores are missing, the count is used. but the scale may be different
//                for (int i = 0; i < size; i++) {
//                    num += depMutCountScore.get(i + i);
//                }
                return 0;
            }
        }
        accuMutCountScoreControl = 0;
        for (float score : scores) {
            if (Double.isNaN(score)) {
                accuMutCountScoreControl += midMutScoreControl;
            } else {
                accuMutCountScoreControl += score;
            }
        }
        return accuMutCountScoreControl;
    }


    public void calcMidScoreRef() {
        if(mutCountScoreListRef==null) return;
        DoubleArrayList values = new DoubleArrayList();
        int missingNum = 0;
        int size = mutCountScoreListRef.size() / 2;
        for (int i = 0; i < size; i++) {
            if (Double.isNaN(mutCountScoreListRef.get(i + i + 1))) {
                missingNum++;
            } else {
                //midRefMutScore += refMutCountScore.get(i + i + 1);
                values.add(mutCountScoreListRef.get(i + i + 1));
            }
        }

        //all missing
        if (size - missingNum == 0) {
            // assume  no weight score =-1
            midRefMutScore = 0;
            allScoreMissingRef = true;
        } else {
            values.quickSort();
            midRefMutScore = Descriptive.median(values);
            //midRefMutScore = midRefMutScore / (size - missingNum);
        }
    }

    public double getRefMutNumFull(double bin) {
        if (mutCountScoreListRef == null || mutCountScoreListRef.isEmpty()) {
            return 0;
        }
        if (allScoreMissingRef) {
            return 0;
        }

        if (Double.isNaN(midRefMutScore)) {
            calcMidScoreRef();
        }
        int size = mutCountScoreListRef.size() / 2;
        if (Double.isNaN(accuMutCountScoreRef)) {
            accuMutCountScoreRef = 0;
            accuMutCountRef = 0;
            float score;
            for (int i = 0; i < size; i++) {
                if (Double.isNaN(mutCountScoreListRef.get(i + i + 1))) {
                    score = (float) midRefMutScore;
                } else {
                    score = mutCountScoreListRef.get(i + i + 1);
                }
                accuMutCountScoreRef += (mutCountScoreListRef.get(i + i) * score);
                accuMutCountRef += mutCountScoreListRef.get(i + i);
            }
        }
        if (bin <= 0) {
            return accuMutCountRef;
        }

        return accuMutCountScoreRef / bin;
    }


    public double getRefMutNumCutoff(double bin) {
        if (mutCountScoreListRef == null || mutCountScoreListRef.isEmpty()) {
            return 0;
        }
        if (allScoreMissingRef) {
            return 0;
        }

        if (Double.isNaN(midRefMutScore)) {
            calcMidScoreRef();
        }
        int size = mutCountScoreListRef.size() / 2;
        double accuMutCountRef1;

        accuMutCountRef1 = 0;
        float score;
        if (bin > 0) {
            for (int i = 0; i < size; i++) {
                if (Double.isNaN(mutCountScoreListRef.get(i + i + 1))) {
                    score = (float) midRefMutScore;
                } else {
                    score = mutCountScoreListRef.get(i + i + 1);
                }
                if (score > bin) {
                    accuMutCountRef1 += mutCountScoreListRef.get(i + i);
                }
            }
        } else {
            for (int i = 0; i < size; i++) {
                accuMutCountRef1 += mutCountScoreListRef.get(i + i);
            }
        }
        return accuMutCountRef1;
    }


    public void setSameRegionsLabel(DList<String> sameRegionsLabel) {
        this.sameRegionsLabel = sameRegionsLabel;
    }

    public GenomeRegion addExplainVarPointer(long varPointer) throws Exception {
        this.explainVarPointers.add(varPointer);
        return this;
    }

    public <T extends Int64RangeList> void setOutcomeVarPointers(Int64RangeList outcomeVarPointers) {
        this.outcomeVarPointers = outcomeVarPointers;
    }

    public <T extends Int64RangeList> void setExplainVarPointers(T explainVarPointers) {
        this.explainVarPointers = explainVarPointers;
    }

    public Int64RangeList getOutcomeVarPointers() {
        return outcomeVarPointers;
    }


    public Int64RangeList getExplainVarPointers() {
        return explainVarPointers;
    }

    public void setCoordinate(Chromosome chrID, int startPos, int endPos) {
        this.chromID = chrID;
        this.start = startPos;
        this.end = endPos;
    }

    public long getStartPointer() {
        return startPointer;
    }

    public void setStartPointer(long startPointer) {
        this.startPointer = startPointer;
    }

    public long getEndPointer() {
        return endPointer;
    }

    public void setEndPointer(long endPointer) {
        this.endPointer = endPointer;
    }

    public void setType(int type) {
        this.type = type;
    }

    public float getMidMutScoreCase() {
        if (Double.isNaN(midMutScoreCase)) {
            calcMidMutScoreCase();
        }
        return (float) midMutScoreCase;
    }

    public float getMidMutScoreControl() {
        if (Double.isNaN(midMutScoreControl)) {
            calcMidMutScoreControl();
        }
        return (float) midMutScoreControl;
    }

    public double getMidRefMutScore() {
        return midRefMutScore;
    }

    public void setMidRefMutScore(double midRefMutScore) {
        this.midRefMutScore = midRefMutScore;
    }

    public void setMidMutScoreCase(double midMutScoreCase) {
        this.midMutScoreCase = midMutScoreCase;
    }

    public Map<String, FloatDList> getCaseIDMutAllScoreMap() {
        return caseIDMutAllScoreMap;
    }

    public Map<String, FloatDList> getControlIDMutAllScoreMap() {
        return controlIDMutAllScoreMap;
    }

    public TObjectFloatMap<String> getCaseIDMutMaxScoreMap() {
        return caseIDMutMaxScoreMap;
    }

    public TObjectFloatMap<String> getControlIDMutMaxScoreMap() {
        return controlIDMutMaxScoreMap;
    }

    public int[] getFeatureScoreCounts() {
        return featureScoreCounts;
    }

    public void setFeatureScoreCounts(int[] featureScoreCounts) {
        this.featureScoreCounts = featureScoreCounts;
    }

    public GenomeRegion(String regionLabel) {
        this.label = regionLabel;
        outcomeVarPointers = new NamedInt64RangeList();
    }


    public GenomeRegion(String regionLabel, int type) {
        this.label = regionLabel;
        this.type = type;
        this.variants = DList.init();
    }

    public void setLabel(String label) {
        this.label = label;
    }

    public DList<Variant> getVariants() {
        return variants;
    }

    public void addVariant(Variant variant) {
        variants.add(variant);
    }

    public int getType() {
        return type;
    }


    public String getLabel() {
        return label;
    }

    public double[] getRegionScores() {
        return regionScores;
    }

    public boolean standardizeFeatureScore(int index, double mean, double sd) {
        if (Double.isNaN(regionScores[index])) {
            return false;
        } else {
            regionScores[index] = (regionScores[index] - mean) / sd;
        }
        return true;
    }

    public void setRegionScores(double[] regionScores) {
        this.regionScores = regionScores;
    }


    public static void setFieldValue(Object obj, String fieldName, Object value) throws Exception {
        Class<?> clazz = obj.getClass();
        Field field = clazz.getDeclaredField(fieldName);
        field.setAccessible(true);
        field.set(obj, value);
    }

    public static FloatDList getFloatDListValue(Object obj, String fieldName) throws Exception {
        Class<?> clazz = obj.getClass();
        Field field = clazz.getDeclaredField(fieldName);
        field.setAccessible(true);
        return (FloatDList) field.get(obj);
    }

    public static <T> T getFieldValue(Object obj, String fieldName) throws Exception {
        Class<?> clazz = obj.getClass();
        Field field = clazz.getDeclaredField(fieldName);
        field.setAccessible(true);
        return (T) field.get(obj);
    }

    public double getMutNumCase(double bin, FloatDList MutCountScore) {
        if (MutCountScore == null || MutCountScore.isEmpty()) {
            return 0;
        }
        int size = MutCountScore.size() / 2;
        double num = 0;
        double midMutScore;
        //the format is count1,score1,count2,score2,...
        if (bin <= 0) {
            for (int i = 0; i < size; i++) {
                num += MutCountScore.get(i + i);
            }
        } else {
            midMutScore = screenMidMutScore(MutCountScore);
            if (Double.isNaN(midMutScore)) {
                return 0;
            }
            double intScore = 0;
            for (int i = 0; i < size; i++) {
                if (Double.isNaN(MutCountScore.get(i + i + 1))) {
                    intScore = midMutScore / bin;
                } else {
                    intScore = MutCountScore.get(i + i + 1) / bin;
                }
                num += (MutCountScore.get(i + i) * intScore);
            }
        }
        return num;
    }


    public double screenMidMutScore(FloatDList mutCountScore) {
        //the format is count1,score1,count2,score2,...
        double midMutScore;
        if (mutCountScore == null || mutCountScore.isEmpty()) {
            return Float.NaN;
        }
        int size = mutCountScore.size() / 2;

        DoubleArrayList values = new DoubleArrayList();
        int missingNum = 0;
        for (int i = 0; i < size; i++) {
            if (Double.isNaN(mutCountScore.get(i + i + 1))) {
                missingNum++;
            } else {
                values.add(mutCountScore.get(i + i + 1));
            }
        }

        //all missing
        if (size - missingNum == 0) {
            midMutScore = Float.NaN;
        } else {
            values.quickSort();
            midMutScore = Descriptive.median(values);
        }
        return midMutScore;
    }

    double p;

    public void setP(double p) {
        this.p = p;
    }

//
//    public DoubleArrayList standardizeAllScoreWithRanks(DoubleArrayList sortedScoreList) {
//        double num = sortedScoreList.size();
//        float score;
//        int index;
//        if (accuMutCountScoreCase != null && !accuMutCountScoreCase.isEmpty()) {
//            int size = accuMutCountScoreCase.size() / 2;
//            for (int i = 0; i < size; i++) {
//                score = accuMutCountScoreCase.get(i + i + 1);
//                if (!Double.isNaN(score)) {
//                    index = sortedScoreList.binarySearch(score);
//                    if (index < 0) {
//                        index = -index - 1;
//                    }
//                    while (sortedScoreList.getQuick(index) == score) {
//                        index--;
//                        if (index <= 0) {
//                            index = 0;
//                            break;
//                        }
//                    }
//                    score = (float) (index / num);
//                    accuMutCountScoreCase.set(i + i + 1, score);
//                }
//            }
//        }
//        if (accuMutCountScoreRef != null && !accuMutCountScoreRef.isEmpty()) {
//            int size = accuMutCountScoreRef.size() / 2;
//            for (int i = 0; i < size; i++) {
//                score = accuMutCountScoreRef.get(i + i + 1);
//                if (!Double.isNaN(score)) {
//                    index = sortedScoreList.binarySearch(score);
//                    if (index < 0) {
//                        index = -index - 1;
//                    }
//                    while (sortedScoreList.getQuick(index) == score) {
//                        index--;
//                        if (index <= 0) {
//                            index = 0;
//                            break;
//                        }
//                    }
//                    score = (float) (index / num);
//                    accuMutCountScoreRef.set(i + i + 1, score);
//                }
//            }
//        }
//        return sortedScoreList;
//    }
//
//    public void screenMidRefMutScore() {
//        if (accuMutCountScoreRef == null || accuMutCountScoreRef.isEmpty()) {
//            return;
//        }
//        int size = accuMutCountScoreRef.size() / 2;
//        //the format is count1,score1,count2,score2,...
//
//        if (Double.isNaN(midRefMutScore)) {
//            DoubleArrayList values = new DoubleArrayList();
//            int missingNum = 0;
//            for (int i = 0; i < size; i++) {
//                if (Double.isNaN(accuMutCountScoreRef.get(i + i + 1))) {
//                    missingNum++;
//                } else {
//                    //midMutScore += refMutCountScore.get(i + i + 1);
//                    values.add(accuMutCountScoreRef.get(i + i + 1));
//                }
//            }
//
//            //all missing
//            if (size - missingNum == 0) {
//                // assume  no weight score =-1
//                midRefMutScore = Float.NaN;
//                allScoreMissingRefMut = true;
//            } else {
//                values.quickSort();
//                midRefMutScore = Descriptive.median(values);
//                //midMutScore = midMutScore / (size - missingNum);
//            }
//        }
//    }
//
//    public int getDiff(double bin) {
//        //the format is count1,score1,count2,score2,...
//        if (accuMutCountScoreRef == null || accuMutCountScoreRef.isEmpty() || accuMutCountScoreCase == null || accuMutCountScoreCase.isEmpty()) {
//            return 0;
//        }
//
//        double tmpNum = 0;
//        int num;
//        int mutSize = accuMutCountScoreCase.size() / 2;
//        int refSize = accuMutCountScoreRef.size() / 2;
//        if (bin <= 0) {
//            for (int i = 0; i < mutSize; i++) {
//                tmpNum += accuMutCountScoreCase.get(i + i);
//            }
//            for (int i = 0; i < refSize; i++) {
//                tmpNum -= accuMutCountScoreRef.get(i + i);
//            }
//            return (int) tmpNum;
//        } else {
//            if (Double.isNaN(midRefMutScore)) {
//                screenMidRefMutScore();
//            }
//
//            if (Double.isNaN(midMutScoreCase)) {
//                screenMidMutScore();
//            }
//
//            if (allScoreMissingRefMut || allScoreMissingCase) {
//                return 0;
//            }
//
//            double ceilScore;
//            double refMut, mut;
//            double scoreRef, scoreCase;
//            for (int i = 0; i < mutSize; i++) {
//                mut = accuMutCountScoreCase.get(i + i);
//                if (Double.isNaN(accuMutCountScoreCase.get(i + i + 1))) {
//                    scoreCase = midMutScoreCase / bin;
//                } else {
//                    scoreCase = accuMutCountScoreCase.get(i + i + 1) / bin;
//                }
//                tmpNum += mut * scoreCase;
//            }
//
//            for (int i = 0; i < refSize; i++) {
//                refMut = accuMutCountScoreRef.get(i + i);
//                if (Double.isNaN(accuMutCountScoreRef.get(i + i + 1))) {
//                    scoreRef = midRefMutScore / bin;
//                } else {
//                    scoreRef = accuMutCountScoreRef.get(i + i + 1) / bin;
//                }
//                tmpNum -= refMut * scoreRef;
//            }
//            num = Math.round((float) tmpNum);
//
//        }
//        return num;
//    }


//    public void updateMutCountScoreBySubjectID() {
//        accuMutCountScoreCase.clear();
//        for (String key : caseIDMutMaxScoreMap.keySet()) {
//            accuMutCountScoreCase.add(1);
//            accuMutCountScoreCase.add(caseIDMutMaxScoreMap.get(key));
//        }
//    }
//    public void setAccuMutCountScoreRef(FloatDList accuMutCountScoreRef) {
//        this.accuMutCountScoreRef = accuMutCountScoreRef;
//    }
//
//    public void setAccuMutCountScoreRef(FloatDList accuMutCountScoreRef) {
//        this.accuMutCountScoreRef = accuMutCountScoreRef;
//    }
//    public void setAccuMutCountScoreCase(FloatDList accuMutCountScoreCase) {
//        this.accuMutCountScoreCase = accuMutCountScoreCase;
//    }
//public FloatDList getAccuMutCountScoreRef() {
//    return accuMutCountScoreRef;
//}
    //    public void screenMidMutScore() {
//        if (accuMutCountScoreCase == null || accuMutCountScoreCase.isEmpty()) {
//            return;
//        }
//        int size = accuMutCountScoreCase.size() / 2;
//        //the format is count1,score1,count2,score2,...
//
//        if (Double.isNaN(midMutScoreCase)) {
//            DoubleArrayList values = new DoubleArrayList();
//            int missingNum = 0;
//            for (int i = 0; i < size; i++) {
//                if (Double.isNaN(accuMutCountScoreCase.get(i + i + 1))) {
//                    missingNum++;
//                } else {
//                    //midMutScore += mutCountScore.get(i + i + 1);
//                    values.add(accuMutCountScoreCase.get(i + i + 1));
//                }
//            }
//
//            //all missing
//            if (size - missingNum == 0) {
//                // assume  no weight score =-1
//                midMutScoreCase = Float.NaN;
//                allScoreMissingCase = true;
//            } else {
//                values.quickSort();
//                midMutScoreCase = Descriptive.median(values);
//                //midMutScore = midMutScore / (size - missingNum);
//            }
//        }
//    }
//
//    public DoubleArrayList getAllScores() {
//        DoubleArrayList scoreList = new DoubleArrayList();
//        double score;
//        if (accuMutCountScoreCase != null && !accuMutCountScoreCase.isEmpty()) {
//            int size = accuMutCountScoreCase.size() / 2;
//            for (int i = 0; i < size; i++) {
//                score = accuMutCountScoreCase.get(i + i + 1);
//                if (!Double.isNaN(score)) {
//                    scoreList.add(score);
//                }
//            }
//        }
//        if (accuMutCountScoreRef != null && !accuMutCountScoreRef.isEmpty()) {
//            int size = accuMutCountScoreRef.size() / 2;
//            for (int i = 0; i < size; i++) {
//                score = accuMutCountScoreRef.get(i + i + 1);
//                if (!Double.isNaN(score)) {
//                    scoreList.add(score);
//                }
//            }
//        }
//        return scoreList;
//    }

}
