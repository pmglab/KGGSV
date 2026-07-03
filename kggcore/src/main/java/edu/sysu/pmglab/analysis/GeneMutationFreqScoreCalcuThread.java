package edu.sysu.pmglab.analysis;

import cern.colt.list.IntArrayList;
import edu.sysu.pmglab.ecc.field.IFieldSchema;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.record.Record;
import edu.sysu.pmglab.container.interval.FloatInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.field.IFieldSchema;
import edu.sysu.pmglab.executor.Context;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.executor.Status;
import edu.sysu.pmglab.gecc.genome.Variant;
import gnu.trove.list.array.TFloatArrayList;

import java.util.Arrays;
import java.util.Map;

public class GeneMutationFreqScoreCalcuThread implements ITask {
    String name;
    int regionTypeID;
    int chromID;
    int startPos;
    int endPos;
    DList<Variant> variants;

    public void setGeneProperties(String name, int regionTypeID, int chromID, DList<Variant> variants) {
        this.name = name;
        this.regionTypeID = regionTypeID;
        this.chromID = chromID;
        if (variants.size() > 0) {
            this.startPos = variants.get(0).getPosition();
            this.endPos = variants.get(variants.size() - 1).getPosition();
        }
        this.variants = variants;
        iRecord = null;
    }

    String[] freqFieldNames;
    String[] scoreFieldNames;

    FloatInterval mafCut;
    FloatInterval altFreqCut;

    Map<Integer, Map<Integer, int[]>> geneRegionLength;
    IFieldSchema outputFields;
    IRecord iRecord = null;


    public IRecord getiRecord() {
        return iRecord;
    }


    public GeneMutationFreqScoreCalcuThread(String[] freqFieldNames, String[] scoreFieldNames,
                                            IFieldSchema outputFields, Map<Integer, Map<Integer, int[]>> geneRegionLength) {
        this.freqFieldNames = freqFieldNames;
        this.scoreFieldNames = scoreFieldNames;
        this.outputFields = outputFields;
        this.geneRegionLength = geneRegionLength;
    }


    public void setParameters(FloatInterval mafCut, FloatInterval altFreqCut) {
        this.mafCut = mafCut;
        this.altFreqCut = altFreqCut;
    }

    @Override
    public void execute(Status status, Context context) throws Exception, Error {
        int varSize = variants.size();
        int freqNum = freqFieldNames.length;
        int scoreNum = scoreFieldNames.length;
        Variant var;
        float tmpScore, tmpFreq;

        IntArrayList erasedIDDs = new IntArrayList();


        Map<Integer, int[]> typeLenMap = geneRegionLength.get(Integer.parseInt(name));
        if (typeLenMap == null) {
            iRecord = null;
            return;
        }
        int[] lens = typeLenMap.get(regionTypeID);
        float exonLengthDouble = 1.0f;
        if (lens != null) {
            exonLengthDouble = lens[0];
            //convert bp to kb
            exonLengthDouble /= 1000;
        }


        boolean valid;
        TFloatArrayList[] varScores = new TFloatArrayList[scoreNum];
        TFloatArrayList[] varFreqs = new TFloatArrayList[freqNum];
        for (int i = 0; i < freqNum; i++) {
            varFreqs[i] = new TFloatArrayList();
        }
        for (int i = 0; i < scoreNum; i++) {
            varScores[i] = new TFloatArrayList();
        }
        float[] freqs = new float[freqNum];
        float[] vals = new float[scoreNum];
        for (int j = 0; j < varSize; j++) {
            var = variants.get(j);
            Arrays.fill(freqs, 0);
            erasedIDDs.clear();
            valid = true;
            for (int i = 0; i < freqNum; i++) {
                tmpFreq = var.getProperty(freqFieldNames[i]);
                if (Float.isNaN(tmpFreq)) {
                    tmpFreq = 0;
                }
                freqs[i] = tmpFreq;
                //Note: assume the NA freq is equal to zero
                if (mafCut != null && !mafCut.contains(tmpFreq)) {
                    valid = false;
                    break;
                }
                if (altFreqCut != null && !altFreqCut.contains(tmpFreq)) {
                    valid = false;
                    break;
                }
            }

            if (valid) {
                continue;
            }

            int naNum = 0;
            for (int i = 0; i < scoreNum; i++) {
                tmpScore = var.getProperty(scoreFieldNames[i]);
                vals[i] = tmpScore;
                if (Float.isNaN(tmpScore)) {
                    naNum++;
                }
            }
            //this is used to calculate correlation. So it require at least two non-NA scores
            if (naNum >= scoreNum - 1) {
                continue;
            }
            for (int i = 0; i < freqNum; i++) {
                varFreqs[i].add(freqs[i]);
            }
            for (int i = 0; i < scoreNum; i++) {
                varScores[i].add(vals[i]);
            }
        }
        if (varFreqs[0].isEmpty()) {
            return;
        }
        iRecord = new Record(outputFields);
        iRecord.set("Basic@SymbolID", name);
        iRecord.set("Basic@GeneSubRegionTypeID", regionTypeID);
        iRecord.set("Basic@Chromosome", chromID);
        iRecord.set("Basic@Start", startPos);
        iRecord.set("Basic@End", endPos);
        for (int i = 0; i < freqNum; i++) {
            iRecord.set(freqFieldNames[i], varFreqs[i]);
        }
        for (int i = 0; i < scoreNum; i++) {
            iRecord.set(scoreFieldNames[i], varScores[i]);
        }
    }
}
