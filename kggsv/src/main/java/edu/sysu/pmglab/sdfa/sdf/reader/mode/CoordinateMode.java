package edu.sysu.pmglab.sdfa.sdf.reader.mode;

import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.field.IFieldSchema;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.sdfa.SDFHeader;
import edu.sysu.pmglab.sdfa.SDFReaderOption;
import edu.sysu.pmglab.sdfa.genome.SVCoordinate;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.reader.ISDFReaderMode;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFField;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;

/**
 * @author Wenjie Peng
 * @create 2025-07-18 03:57
 * @description
 */
public class CoordinateMode implements ISDFReaderMode {
    private static final CoordinateMode instance = new CoordinateMode();

    final IFieldSchema metas = new FieldSchema()
            .addFields(SDFField.LOCATION_GROUP.getMetas())
            .addFields(SDFField.CSV_INDEX_GROUP.getMetas());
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
        parseCSV(standardDecompositionSV, record, header);
        return standardDecompositionSV;
    }

    @Override
    public int indexOfCSVLocation() {
        return 3;
    }

    public static CoordinateMode getInstance() {
        return instance;
    }

    @Override
    public SDFReaderMode instance() {
        return SDFReaderMode.COORDINATE;
    }

    @Override
    public boolean contains(FieldMeta field) {
        return metas.containsField(field.fullName());
    }
}
