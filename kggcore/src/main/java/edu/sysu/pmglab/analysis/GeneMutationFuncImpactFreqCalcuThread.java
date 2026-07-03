package edu.sysu.pmglab.analysis;

import cern.colt.list.FloatArrayList;
import cern.colt.list.IntArrayList;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.IFieldSchema;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.record.Record;
import edu.sysu.pmglab.container.array.FloatArray;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.stat.SimpleLinearRegression;
import gnu.trove.map.hash.THashMap;

import java.util.Arrays;
import java.util.Comparator;
import java.util.Map;

public class GeneMutationFuncImpactFreqCalcuThread implements ITask {
    String name;
    int regionTypeID;
    Chromosome chromID;
    int startPos;
    int endPos;
    DList<Variant> variants;
    IndexableSet<String> geneSymbolMap;

    String[] freqFieldNames;
    String[] scoreFieldNames;

    //the scale correspond to the prevalence of variants, say -1000 is for very rare disease
    int[] scales;
    Map<Integer, Map<Integer, int[]>> geneRegionLength;
    FieldCollection outputFields;
    IRecord record;

    public void setGeneProperties(String name, int regionTypeID, Chromosome chromID, DList<Variant> variants) {
        this.name = name;
        this.regionTypeID = regionTypeID;
        this.chromID = chromID;
        if (!variants.isEmpty()) {
            this.startPos = variants.get(0).getPosition();
            this.endPos = variants.get(variants.size() - 1).getPosition();
        }
        this.variants = variants;
        this.record = null;
    }

    public void setGeneSymbolMap(IndexableSet<String> geneSymbolMap) {
        this.geneSymbolMap = geneSymbolMap;
    }

    public IRecord getRecord() {
        return record;
    }


    public GeneMutationFuncImpactFreqCalcuThread(String[] freqFieldNames, String[] scoreFieldNames,
                                                 FieldCollection outputFields, Map<Integer, Map<Integer, int[]>> geneRegionLength) {
        this.freqFieldNames = freqFieldNames;
        this.scoreFieldNames = scoreFieldNames;
        this.outputFields = outputFields;
        this.geneRegionLength = geneRegionLength;
    }


    public void setParameters(int[] scales) {
        this.scales = new int[scales.length];
        //when the prevalence of the disease is specified.
        //this.scales[i] = 0.1/scales[i];
        System.arraycopy(scales, 0, this.scales, 0, scales.length);
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        int varSize = variants.size();
        int freqNum = freqFieldNames.length;
        Variant var;
        float tmpScore, tmpFreq;
        double maxFreq;
        float[][] varFreqs = new float[varSize][freqNum];

        int folder = 1000;
        FloatArrayList floatArrayList = new FloatArrayList(freqNum);
        IntArrayList ereasedIDs = new IntArrayList();

        Map<Integer, int[]> typeLenMap = geneRegionLength.get(Integer.parseInt(name));
        if (typeLenMap == null) {
            record = null;
            return;
        }
        int[] lens = typeLenMap.get(regionTypeID);
        float exonLengthDouble = 1.0f;
        if (lens != null) {
            exonLengthDouble = lens[0];
            //convert bp to kb
            exonLengthDouble /= 1000;
        }

        //
        // Later on, we found that using coding length adjustment is not good for some diseases. eg. mdd, rb, and Hirschsprung,
        //but I have no idea why the weighting does not do better.
        exonLengthDouble = 1;
        int num;
        boolean valid;
        for (int j = 0; j < varSize; j++) {
            var = variants.get(j);
            Arrays.fill(varFreqs[j], 0);
            ereasedIDs.clear();

            for (int i = 0; i < freqNum; i++) {
                tmpFreq = var.getProperty(freqFieldNames[i]);
                if (Float.isNaN(tmpFreq) || tmpFreq == 0) {
                    continue;
                }
                varFreqs[j][i] = tmpFreq;
            }
            floatArrayList.elements(varFreqs[j]);
            floatArrayList.quickSort();
            for (int i = 1; i < freqNum; i++) {
                //remove variant which have too large difference in a population, which may be error.
                if (varFreqs[j][i - 1] > 0 && varFreqs[j][i] > varFreqs[j][i - 1] * folder) {
                    ereasedIDs.add(i);
                }
            }
            //very likely the outlier frequencies are errors
            if (!ereasedIDs.isEmpty()) {
                num = ereasedIDs.size();
                for (int i = 0; i < num; i++) {
                    varFreqs[j][ereasedIDs.getQuick(i)] = 0;
                }
            }
        }

        Map<String, float[]> scoreFreqMap = new THashMap<>();
        DList<double[]> scoreFreqs = DList.init();
        int ii;
        for (String scoreName : scoreFieldNames) {
            scoreFreqs.clear();
            for (int j = 0; j < varSize; j++) {
                var = variants.get(j);
                tmpScore = var.getProperty(scoreName);
                if (!Double.isNaN(tmpScore)) {
//                    maxFreq = 0;
//                    for (int i = 0; i < freqNum; i++) {
//                        maxFreq += varFreqs[j][i];
//                    }
                    //change to use maximal frequency
                    maxFreq = varFreqs[j][freqNum - 1];
                    if (freqNum > 1) {
                        ii = freqNum - 2;
                        while (maxFreq < varFreqs[j][ii]) {
                            maxFreq = varFreqs[j][ii];
                            ii--;
                            if (ii < 0) {
                                break;
                            }
                        }
                    }
                    scoreFreqs.add(new double[]{tmpScore, maxFreq / exonLengthDouble});
                }
            }
            if (scoreFreqs.isEmpty()) {
                continue;
            }
            float[] results = generateFreqImpact(scoreFreqs);
            scoreFreqMap.put(scoreName, results);
        }
        if (scoreFreqMap.isEmpty()) {
            //sometimes all scores are missing
            record = null;
            return;
        }

        record = new Record(outputFields);
        record.set("Basic@SymbolID", Integer.parseInt(name));
        record.set("Basic@GeneSubRegionTypeID", regionTypeID);
        record.set("Basic@Chromosome", chromID);
        record.set("Basic@Start", startPos);
        record.set("Basic@End", endPos);
        for (String fieldName : scoreFieldNames) {
            float[] scoreWeights = scoreFreqMap.get(fieldName);
            record.set(fieldName, scoreWeights == null ? new FloatArray(0) : FloatArray.wrap(scoreWeights));
        }
    }

    float[] generateFreqImpactNew(DList<double[]> scoreFreqs) {
        scoreFreqs.sort((doubles, t1) -> Double.compare(t1[0], doubles[0]));
        int size = scoreFreqs.size();

        int i = 1;
        double curScore = scoreFreqs.get(0)[0];
        DList<double[]> scoreWeights = DList.init();

        double freqScoreSum = scoreFreqs.get(0)[1] * curScore;
        //double freqScoreSum = scoreFreqs.get(0)[1];
        while (i < size) {
            //add up variants with the same scores
            if (curScore != scoreFreqs.get(i)[0]) {
                double[] impacts = new double[scales.length + 1];
                impacts[0] = curScore;
                for (int t = 1; t < impacts.length; t++) {
                    impacts[t] = scales[t - 1] / freqScoreSum;
                }
                scoreWeights.add(impacts);
                curScore = scoreFreqs.get(i)[0];
            }
            freqScoreSum += (scoreFreqs.get(i)[1] * curScore);
            //freqScoreSum += (scoreFreqs.get(i)[1]);
            i++;
        }
        //the last one not added into the scoreFreqs
        double[] impacts = new double[scales.length + 1];
        impacts[0] = curScore;
        for (int t = 1; t < impacts.length; t++) {
            impacts[t] = scales[t - 1] / freqScoreSum;
        }
        scoreWeights.add(impacts);


        //sort according to weight
        scoreWeights.sort(Comparator.comparingDouble(doubles -> doubles[0]));
        size = scoreWeights.size();
        // 23931

        //set the weights by binary search
        float[] results = new float[size * (scales.length + 1)];
        for (i = 0; i < size; i++) {
            results[i] = (float) scoreWeights.get(i)[0];
        }
        int base;
        for (int j = 0; j < scales.length; j++) {
            base = size * (j + 1);
            for (i = 0; i < size; i++) {
                results[i + base] = (float) scoreWeights.get(i)[j + 1];
            }
        }
        return results;
    }

    float[] generateFreqImpact(DList<double[]> scoreFreqs) {
        scoreFreqs.sort((doubles, t1) -> Double.compare(t1[0], doubles[0]));
        int size = scoreFreqs.size();

        int i = 1;
        double curScore = scoreFreqs.get(0)[0];
        DList<double[]> scoreWeights = DList.init();

        double freqSum = scoreFreqs.get(0)[1];
        // double freqSum = scoreFreqs.get(0)[1] * curScore;
        while (i < size) {
            //add up variants with the same scores
            if (curScore != scoreFreqs.get(i)[0]) {
                double[] impacts = new double[scales.length + 1];
                impacts[0] = curScore;
                for (int t = 1; t < impacts.length; t++) {
                    impacts[t] = Math.exp(-scales[t - 1] * freqSum);
                }
                scoreWeights.add(impacts);
                curScore = scoreFreqs.get(i)[0];
            }
            freqSum += scoreFreqs.get(i)[1];
            // freqSum += (scoreFreqs.get(i)[1] * curScore);
            i++;
        }
        double[] impacts = new double[scales.length + 1];
        impacts[0] = curScore;
        for (int t = 1; t < impacts.length; t++) {
            impacts[t] = Math.exp(-scales[t - 1] * freqSum);
        }
        scoreWeights.add(impacts);


        //sort according to weight
        scoreWeights.sort(Comparator.comparingDouble(doubles -> doubles[0]));
        size = scoreWeights.size();
        // 23931

        //set the weights by binary search
        float[] results = new float[size * (scales.length + 1)];
        for (i = 0; i < size; i++) {
            results[i] = (float) scoreWeights.get(i)[0];
        }
        int base;
        for (int j = 0; j < scales.length; j++) {
            base = size * (j + 1);
            for (i = 0; i < size; i++) {
                results[i + base] = (float) scoreWeights.get(i)[j + 1];
            }
        }
        return results;
    }

    float[] generateFreqImpact1(DList<double[]> scoreFreqs) {

        scoreFreqs.sort((doubles, t1) -> Double.compare(t1[0], doubles[0]));
        int size = scoreFreqs.size();


        int i = 1;
        double curScore = scoreFreqs.get(0)[0];
        DList<double[]> scoreWeights = DList.init();

        double freqSum = scoreFreqs.get(0)[1];
        do {
            if (curScore != scoreFreqs.get(i)[0]) {
                double[] impacts = new double[2];
                impacts[0] = curScore;
                impacts[1] = freqSum;
                scoreWeights.add(impacts);
                curScore = scoreFreqs.get(i)[0];
            }
            freqSum += scoreFreqs.get(i)[1];
            i++;
        } while (i < size);
        double[] impacts = new double[2];
        impacts[0] = curScore;
        impacts[1] = freqSum;
        scoreWeights.add(impacts);


        scoreWeights.sort(Comparator.comparingDouble(doubles -> doubles[0]));

        size = scoreWeights.size();


        double[] scores = new double[size];
        double[] weights = new double[size];
        for (i = 0; i < size; i++) {
            scores[i] = scoreWeights.get(i)[0];
        }
        for (i = 0; i < size; i++) {
            weights[i] = scoreWeights.get(i)[1];
        }

        SimpleLinearRegression lr = new SimpleLinearRegression(scores, weights);
        lr.compute();
        return new float[]{(float) lr.getSlope(), (float) lr.getIntercept()};
    }

//    @Override
//    public ErrorPolicy getErrorPolicy() {
//        return ErrorPolicy.SKIP_TASK;
//    }
}
