package edu.sysu.pmglab.kggsv.task.merge.gene.simulation;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRNARecord;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.patr.simulation.SVSimulator;

import java.io.IOException;
import java.util.Random;

/**
 * @author Wenjie Peng
 * @create 2025-08-23 03:32
 * @description
 */
public class GeneSelector {
    private long range;
    private Random random;
    private ECCReader geneReader;
    private SourceRNARecord rnaRecord;

    public GeneSelector(LiveFile genomeFile) throws IOException {
        this(genomeFile, 20010604);
    }

    public GeneSelector(LiveFile genomeFile, long seed) throws IOException {
        random = new Random(seed);
        geneReader = new ECCReader(new ECCTable(genomeFile));
        range = geneReader.getInputOption().numOfRecords();
    }

    private SourceRNARecord randRecord(Boolean isCoding) throws IOException {
        while (true) {
            long pointer = random.nextLong(range);
            geneReader.seek(pointer);
            SourceRNARecord sourceRNARecord = SourceRNARecord.load(geneReader.read());
            if (isCoding == null || sourceRNARecord.isCodingRNA() == isCoding) {
                return (rnaRecord = sourceRNARecord);
            }
        }
    }

    public SourceRNARecord randCodingRecord() throws IOException {
        return randRecord(true);
    }

    public SourceRNARecord randNonCodingRecord() throws IOException {
        return randRecord(false);
    }

    public SourceRNARecord randRecord() throws IOException {
        return randRecord(null);
    }

    public float calcPanAnnotation(DList<StandardDecompositionSV> svs, int calcPanAnnotationIndex) {
        float res = 0f;
        if (!svs.isEmpty()) {
            for (StandardDecompositionSV sv : svs) {
                IGenotypes genotypes = sv.getGenotypes();
                res += (rnaRecord.getCalc().locateProportion(sv)[calcPanAnnotationIndex] * (genotypes == SVSimulator.HET ? 1 : 2));
            }
        }
        return res;
    }

}
