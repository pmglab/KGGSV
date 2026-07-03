package edu.sysu.pmglab.sdfa.nagf.numeric.process;

import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRNARecord;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.util.HashMap;

/**
 * @author Wenjie Peng
 * @create 2024-09-26 01:55
 * @description
 */
public interface RNAAffectedCalculator {
    HashMap<String, RNAAffectedCalculator> cache = new HashMap<>();
    float[] EMPTY = new float[7];

    RNAAffectedCalculator DEFAULT_CALCULATOR = new RNAAffectedCalculator() {
        @Override
        public float[] affect(StandardDecompositionSV sdsv, SourceRNARecord rnaRecord) {
            return rnaRecord.getCalc().locateProportion(sdsv);
        }

        @Override
        public float[] writeAffectTo(StandardDecompositionSV sdsv, SourceRNARecord rnaRecord, float[] affectedCache) {
            return rnaRecord.getCalc().locateProportionTo(sdsv, affectedCache);
        }
    };
    RNAAffectedCalculator INV_DEFAULT_CALC = new RNAAffectedCalculator() {
        @Override
        public float[] affect(StandardDecompositionSV sdsv, SourceRNARecord rnaRecord) {
            if (sdsv.getType() == SVType.INV) {
                IntInterval coordinateInterval = sdsv.getCoordinate().getCoordinateInterval();
                if (rnaRecord.getWholeRange().contains(coordinateInterval.start(), coordinateInterval.end())) {
                    return EMPTY;
                }
            }
            return rnaRecord.getCalc().locateProportion(sdsv);
        }

        @Override
        public float[] writeAffectTo(StandardDecompositionSV sdsv, SourceRNARecord rnaRecord, float[] affectedCache) {
            if (sdsv.getType() == SVType.INV) {
                IntInterval coordinateInterval = sdsv.getCoordinate().getCoordinateInterval();
                if (rnaRecord.getWholeRange().contains(coordinateInterval.start(), coordinateInterval.end())) {
                    return EMPTY;
                }
            }
            return rnaRecord.getCalc().locateProportionTo(sdsv, affectedCache);
        }
    };

    float[] affect(StandardDecompositionSV sdsv, SourceRNARecord rnaRecord);

    float[] writeAffectTo(StandardDecompositionSV sdsv, SourceRNARecord rnaRecord, float[] affectedCache);

    static RNAAffectedCalculator getByDefault(String name) {
        if (name == null) {
            return DEFAULT_CALCULATOR;
        }
        return cache.getOrDefault(name, DEFAULT_CALCULATOR);
    }
}
