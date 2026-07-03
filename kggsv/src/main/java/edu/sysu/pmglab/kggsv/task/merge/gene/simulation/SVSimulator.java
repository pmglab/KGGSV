package edu.sysu.pmglab.kggsv.task.merge.gene.simulation;

import edu.sysu.pmglab.easytools.constant.VCFConstant;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.FloatDList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.container.SparseGenotypes;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRNARecord;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import org.apache.commons.math3.random.Well19937c;

import java.io.IOException;
import java.util.Random;

/**
 * @author Wenjie Peng
 * @create 2025-08-23 03:35
 * @description
 */
public class SVSimulator {
    final int seed;
    final long range;
    final Random rand;
    final SDFReader reader;
    final Well19937c well19937c;
    private IntDList indexesList = IntDList.init();

    DList<IntDList> populationTrueSVIndexes = DList.init();
    DList<StandardDecompositionSV> globalTrueSVList = DList.init();
    DList<DList<IGenotypes>> populationTrueGenotypes = DList.init();

    FloatDList globalTrueSVPanAnnotationList = FloatDList.init();
    DList<StandardDecompositionSV> simulateBiasedSVList = DList.init();

    public static float BIAS_RATE = 0.05f;
    public static float DOUBLE_RATE = 0.05f;

    public static String RANGE = "FREQ_TREE";
    public static String FREQ_HET = "FREQ_HET";
    public static String FREQ_HOMALT = "FREQ_HOMALT";
    public static String FREQ_HOMREF = "FREQ_HOMREF";

    public static IGenotypes REF = new SparseGenotypes(1, new Bytes("0/0").toGenotype());
    public static IGenotypes HET = new SparseGenotypes(1, new Bytes("0/1").toGenotype());
    public static IGenotypes ALT = new SparseGenotypes(1, new Bytes("1/1").toGenotype());
    private static DynamicIndexableMap<String, IGenotypes> genotypeMap = new DynamicIndexableMap<>(3);

    static {
        genotypeMap.put(FREQ_HET, HET);
        genotypeMap.put(FREQ_HOMALT, ALT);
        genotypeMap.put(FREQ_HOMREF, REF);
    }

    public SVSimulator(LiveFile file) throws IOException {
        this(file, 20010604);
    }

    public SVSimulator(LiveFile file, int seed) throws IOException {
        this.seed = seed;
        reader = new SDFReader(file);
        range = reader.numOfRecords();
        rand = new Random(seed);
        well19937c = new Well19937c(seed);
    }

    private StandardDecompositionSV randSV() throws IOException {
        while (true) {
            long pointer = rand.nextLong(range);
            reader.seek(pointer);
            StandardDecompositionSV sdsv = reader.read();
            if (!sdsv.isCSV() && sdsv.getType() != SVType.BND && sdsv.getProperty(VCFConstant.INFO) != null) {
                DynamicIndexableMap<String, Bytes> info = (DynamicIndexableMap<String, Bytes>) sdsv.getProperty(VCFConstant.INFO);
                Bytes hetBytes = info.get(FREQ_HET);
                Bytes refBytes = info.get(FREQ_HOMREF);
                Bytes altBytes = info.get(FREQ_HOMALT);
                if (hetBytes != null && refBytes != null) {
                    double hetV = hetBytes.parseTextToDouble();
                    double refV = refBytes.parseTextToDouble();
                    double altV = altBytes.parseTextToDouble();
                    if (hetV >= 0.99 || refV >= 0.99 || altV >= 0.99) {
                        continue;
                    }
                    sdsv.setProperty(FREQ_HOMREF, refV);
                    sdsv.setProperty(FREQ_HOMALT, altV);
                    sdsv.setProperty(FREQ_HET, hetV);
                    return sdsv;
                }
            }
        }
    }

    private int randSVCount() {
        int k = 0;
        double p = 1.0;
        double L = Math.exp(-1);

        do {
            k++;
            // 生成[0,1)的均匀随机数
            p *= rand.nextDouble();
        } while (p > L);

        return k - 1;
    }

    public DList<StandardDecompositionSV> randGlobalTrueSVList(SourceRNARecord rnaRecord, int calculateIndex) throws IOException {
        int count;
        globalTrueSVList.clear();
        indexesList.clear();
        while (true) {
            count = randSVCount();
            if (count != 0) {
                break;
            }
        }
        globalTrueSVPanAnnotationList = FloatDList.wrap(new float[count]);
        boolean containNonZeroValue;
        int tmpCount = 0;
        while (true) {
            StandardDecompositionSV sdsv = randSV();
            SVType type = sdsv.getType();
            IntInterval range = rnaRecord.getWholeRange();
            int newPos = randPos(range.start(), range.end());
            StandardDecompositionSV newSDSV = new StandardDecompositionSV
                    (
                            sdsv.getCoordinate().getChromosome(), type,
                            newPos, type == SVType.INS ? newPos + 1 : newPos + sdsv.length()
                    ).setLength(sdsv.length()).setPropertyFrom(sdsv);
            float[] res = rnaRecord.getCalc().locateProportion(newSDSV);
            if (res[calculateIndex] > 0) {
                globalTrueSVList.add(newSDSV);
                containNonZeroValue = true;
                globalTrueSVPanAnnotationList.set(tmpCount, res[calculateIndex]);
                indexesList.add(tmpCount);
                tmpCount++;
                if (tmpCount >= count) {
                    break;
                }
            }
        }
        return containNonZeroValue ? globalTrueSVList : null;
    }

    private int randPos(int geneUpstreamStart, int geneDownstreamEnd) {
        return geneUpstreamStart + (int) ((geneDownstreamEnd - geneUpstreamStart) * rand.nextDouble());
    }

    private StandardDecompositionSV bias(StandardDecompositionSV sdsv) {
        int length = sdsv.length();
        SVType type = sdsv.getType();
        int pos = sdsv.getCoordinate().getPos();
        int biasPos = (int) ((double) (length * BIAS_RATE) * well19937c.nextGaussian() + pos);
        int biasLen = (int) ((double) (length * BIAS_RATE) * well19937c.nextGaussian() + length);
        return new StandardDecompositionSV(
                sdsv.getCoordinate().getChromosome(), type,
                biasPos, type == SVType.INS ? biasPos + 1 : biasPos + biasLen
        ).setLength(biasLen);
    }


    public void initSampleTrueSVList(int sampleIndex) {
        if (populationTrueSVIndexes.size() <= sampleIndex) {
            for (int i = populationTrueSVIndexes.size(); i <= sampleIndex; i++) {
                populationTrueSVIndexes.add(IntDList.init());
            }
        }
        if (populationTrueGenotypes.size() <= sampleIndex) {
            for (int i = populationTrueGenotypes.size(); i <= sampleIndex; i++) {
                populationTrueGenotypes.add(DList.init());
            }
        }
        IntDList trueIndexes = populationTrueSVIndexes.get(sampleIndex);
        DList<IGenotypes> trueGenotypes = populationTrueGenotypes.get(sampleIndex);

        trueIndexes.clear();
        trueGenotypes.clear();

        for (int i = 0; i < globalTrueSVList.size(); i++) {
            StandardDecompositionSV sdsv = globalTrueSVList.get(i);
            IGenotypes genotypes = setGenotype(rand.nextDouble(), sdsv);
            if (genotypes != REF) {
                trueIndexes.add(i);
                trueGenotypes.add(genotypes);
            }
        }
    }

    public DList<StandardDecompositionSV> biasTrueSimulatedSVs(int sampleIndex, int chooseIndex) {
        simulateBiasedSVList.clear();
        IntDList indexesOfTrueSV = populationTrueSVIndexes.get(sampleIndex);
        DList<IGenotypes> genotypesOfSVs = populationTrueGenotypes.get(sampleIndex);
        for (int i = 0; i < indexesOfTrueSV.size(); i++) {
            int index = indexesOfTrueSV.get(i);
            simulateBiasedSVList.add(
                    bias(globalTrueSVList.get(index))
                            .setFileIndex(chooseIndex)
                            .setGenotypes(genotypesOfSVs.get(i))
            );
        }
        return simulateBiasedSVList;
    }

    public float calculate(int sampleIndex) {
        IntDList indexesOfTrueSVList = populationTrueSVIndexes.get(sampleIndex);
        DList<IGenotypes> genotypesList = populationTrueGenotypes.get(sampleIndex);
        if (indexesOfTrueSVList.isEmpty()) {
            return 0;
        }
        float res = 0f;
        for (int i = 0; i < indexesOfTrueSVList.size(); i++) {
            int index = indexesOfTrueSVList.get(i);
            IGenotypes genotypes = genotypesList.get(i);
            res += (globalTrueSVPanAnnotationList.get(index) * (genotypes == HET ? 1 : 2));
        }
        return res;
    }


    private IGenotypes setGenotype(double rand, StandardDecompositionSV sdsv) {
        IGenotypes gty;
        double refV = (double) sdsv.getProperty(FREQ_HOMREF);
        double hetV = (double) sdsv.getProperty(FREQ_HET);
        if (rand < refV) {
            gty = genotypeMap.get(FREQ_HOMREF);
        } else if (rand >= refV + hetV) {
            gty = genotypeMap.get(FREQ_HOMALT);
        } else {
            gty = genotypeMap.get(FREQ_HET);
        }
        return gty;
    }
}
