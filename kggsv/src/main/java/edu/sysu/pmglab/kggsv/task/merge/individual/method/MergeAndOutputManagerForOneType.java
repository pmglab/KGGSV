package edu.sysu.pmglab.kggsv.task.merge.individual.method;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.codec.GenotypesBox;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.kggsv.task.merge.individual.method.output.DefaultMergedSVECCOutputRule;
import edu.sysu.pmglab.kggsv.task.merge.individual.method.rule.CollapsedForkJoinLimitNeighborOPTICSMergeRule;
import edu.sysu.pmglab.kggsv.task.merge.individual.method.rule.FixedThresholdSVMergeRule;
import edu.sysu.pmglab.kggsv.task.merge.individual.method.rule.SVTypeMergeRule;
import edu.sysu.pmglab.sdfa.SDFHeader;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFField;

import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-11-19 17:41
 * @description
 */
public class MergeAndOutputManagerForOneType {
    final String type;
    final SDFHeader header;
    final String outputFile;

    IRecord record;
    ECCWriter eccWriter;
    SVTypeMergeRule mergeRule;
    DefaultMergedSVECCOutputRule defaultMergedSVECCOutputRule;

    private static final String OUTPUT_PREFIX = "individual_merged_res_";

    public MergeAndOutputManagerForOneType(String type, String outputDir, int threadNum, String mergeMethod) throws IOException {
        this.type = type;
        this.header = new SDFHeader();
        this.outputFile = FileUtils.getSubFile(outputDir, OUTPUT_PREFIX + type + ".sdf");
        this.eccWriter = new ECCOutputOption(outputFile)
                .addFields(SDFField.LOCATION_GROUP.getMetas())
                .addFields(SDFField.GENOTYPE_GROUP.getMetas())
                .addFields(SDFField.VCF_FIELD_GROUP.getMetas())
                .addFields(SDFField.CSV_INDEX_GROUP.getMetas())
                .addFields(SDFField.ANNOTATION_INDEX_GROUP.getMetas())
                .instance();
        if (threadNum == 0) threadNum = 1;
        this.record = eccWriter.getRecord();
        this.defaultMergedSVECCOutputRule = new DefaultMergedSVECCOutputRule();
        this.mergeRule = mergeMethod.equalsIgnoreCase("pico") ? new CollapsedForkJoinLimitNeighborOPTICSMergeRule(threadNum) : new FixedThresholdSVMergeRule();
    }

    public void setIndividuals(IndexableSet<String> individuals) {
        this.header.setIndividuals(individuals);
    }

    public void init(DList<StandardDecompositionSV> svs) {
        defaultMergedSVECCOutputRule.init(svs);
    }

    public void writeOneMergedSV() throws IOException {
        defaultMergedSVECCOutputRule.buildRecord(record);
        IntDList coordinate = record.get(0);
        int rawChrIndex = coordinate.get(0);

        Chromosome chromosome = Chromosome.get(rawChrIndex);
        int convertedID = header.countByOrderAdd(chromosome);
        coordinate.set(0, convertedID);
        eccWriter.write(record);
    }

    public void close() throws IOException {
        eccWriter.close();
    }

    public void writeOptions() {
        header.forceClearINFOKeys();
        header.appendINFOKeys(defaultMergedSVECCOutputRule.requiredInfoMap.keySet());
        header.appendINFOKeys(defaultMergedSVECCOutputRule.optionalInfoMap.keySet());
        eccWriter.addOptions(header.buildOptions(false, true));
    }

    public SVTypeMergeRule getMergeRule() {
        return mergeRule;
    }

    public String getOutputFile() {
        return outputFile;
    }
}
