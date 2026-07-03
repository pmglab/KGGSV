package edu.sysu.pmglab.sdfa.sdf.reader.mode;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
import edu.sysu.pmglab.container.indexable.IndexableMap;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.field.IFieldSchema;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.sdfa.SDFHeader;
import edu.sysu.pmglab.sdfa.SDFReaderOption;
import edu.sysu.pmglab.sdfa.genome.SVCoordinate;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.conversion.type.metrics.GTMetric;
import edu.sysu.pmglab.sdfa.sdf.reader.ISDFReaderMode;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFField;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;

/**
 * @author Wenjie Peng
 * @create 2025-07-18 03:58
 * @description
 */
public class FullMode implements ISDFReaderMode {

    private static final FullMode instance = new FullMode();

    private FullMode() {

    }

    public static FullMode getInstance() {
        return instance;
    }

    final IFieldSchema metas = new FieldSchema()
            .addFields(SDFField.LOCATION_GROUP.getMetas())
            .addFields(SDFField.GENOTYPE_GROUP.getMetas())
            .addFields(SDFField.VCF_FIELD_GROUP.getMetas())
            .addFields(SDFField.CSV_INDEX_GROUP.getMetas())
            .addFields(SDFField.ANNOTATION_INDEX_GROUP.getMetas());
    private static final FieldMeta[] FIELD_METAS;

    static {
        FIELD_METAS = new FieldMeta[instance.metas.numOfFields()];
        for (int i = 0; i < instance.metas.numOfFields(); i++) {
            FIELD_METAS[i] = instance.metas.getField(i);
        }
    }

    @Override
    public FieldMeta[] getMandatoryFieldArray() {
        return FIELD_METAS;
    }

    @Override
    public FieldCollection getMandatoryFields() {
        return metas;
    }

    @Override
    public StandardDecompositionSV parse(BoxRecord record, SDFReaderOption option, SDFHeader header) {
        IntDList encodedCoordinate = record.get(indexOfCoordinate());
        SVCoordinate coordinate = new SVCoordinate(
                header.convertLocalChromosomeIndex2ChromosomeName(encodedCoordinate.get(0)),
                encodedCoordinate.get(1), encodedCoordinate.get(2)
        );
        int len = record.get(indexOfLength());
        int typeIndex = record.get(indexOfType());
        StandardDecompositionSV standardDecompositionSV = new StandardDecompositionSV(coordinate, typeIndex).setLength(len);

        // CSV handle
        parseCSV(standardDecompositionSV, record, header);

        IGenotypes genotypes = FieldType.genotypes.decode(record.get(indexOfGT()));
        standardDecompositionSV.setGenotypes(genotypes);

        Bytes ID = option.getIDConversion().decode(record.get(indexOfID())).detach();
        Bytes REF = option.getREFConversion().decode(record.get(indexOfREF())).detach();
        Bytes ALT = option.getALTConversion().decode(record.get(indexOfALT())).detach();
        Bytes QUAL = option.getQUALConversion().decode(record.get(indexOfQUAL())).detach();
        Bytes FILTER = option.getFILTERConversion().decode(record.get(indexOfFILTER())).detach();
        // 处理INFO字段
        Object info = record.get(indexOfINFO());
        IndexableMap<String, Bytes> INFO = null;
        if (info instanceof DList<?> var1 && !var1.isEmpty()) {
            @SuppressWarnings("unchecked")
            DList<Bytes> bytesList = (DList<Bytes>) info;
            INFO = option.getINFOConversion().setProperties(bytesList);
        }
        DynamicIndexableMap<String, GTMetric> GTMetrics = option.getGTMetricsConversion()
                .getProperties(record.get(indexOfGTMetrics()));

        return standardDecompositionSV.setProperty("ID", ID)
                .setProperty("REF", REF)
                .setProperty("ALT", ALT)
                .setProperty("QUAL", QUAL)
                .setProperty("FILTER", FILTER)
                .setProperty("INFO", INFO)
                .setProperty("GTMetrics", GTMetrics)
                .setProperty(standardDecompositionSV.getAnnotationKey(), record.get(indexOfAnnotationIndexes()));
    }

    @Override
    public SDFReaderMode instance() {
        return SDFReaderMode.FULL;
    }

    @Override
    public boolean contains(FieldMeta field) {
        return metas.containsField(field.fullName());
    }

}
