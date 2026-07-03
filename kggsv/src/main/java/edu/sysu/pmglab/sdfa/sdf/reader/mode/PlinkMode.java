package edu.sysu.pmglab.sdfa.sdf.reader.mode;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.sdfa.SDFHeader;
import edu.sysu.pmglab.sdfa.SDFReaderOption;
import edu.sysu.pmglab.sdfa.genome.SVCoordinate;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.reader.ISDFReaderMode;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFField;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;

/**
 * @author Wenjie Peng
 * @create 2025-07-18 03:58
 * @description
 */
public class PlinkMode implements ISDFReaderMode {
    private static final PlinkMode instance = new PlinkMode();
    final FieldCollection metas = new FieldSchema()
            .addFields(SDFField.LOCATION_GROUP.getMetas())
            .addField(SDFField.GENOTYPE_GROUP.getMetas().getField(0))
            .addFields(SDFField.VCF_FIELD_GROUP.getMetas().getField(0))
            .addFields(SDFField.VCF_FIELD_GROUP.getMetas().getField(1))
            .addFields(SDFField.VCF_FIELD_GROUP.getMetas().getField(2))
            .addFields(SDFField.CSV_INDEX_GROUP.getMetas().getField(0))
            .asUnmodifiable();
    private static FieldMeta[] FIELD_METAS;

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
        IGenotypes genotypes = FieldType.genotypes.decode(record.get(indexOfGT()));
        StandardDecompositionSV standardDecompositionSV = new StandardDecompositionSV(coordinate, typeIndex)
                .setLength(len)
                .setGenotypes(genotypes);
        Bytes ID = option.getIDConversion().decode(record.get(indexOfID())).detach();
        Bytes REF = option.getREFConversion().decode(record.get(indexOfREF())).detach();
        Bytes ALT = option.getALTConversion().decode(record.get(indexOfALT())).detach();

        parseCSV(standardDecompositionSV, record, header);
        return standardDecompositionSV.setProperty("ID", ID)
                .setProperty("REF", REF)
                .setProperty("ALT", ALT);
    }

    public static PlinkMode getInstance() {
        return instance;
    }

    @Override
    public int indexOfID() {
        return 4;
    }

    @Override
    public int indexOfREF() {
        return 5;
    }

    @Override
    public int indexOfALT() {
        return 6;
    }

    @Override
    public int indexOfCSVLocation() {
        return 7;
    }

    @Override
    public SDFReaderMode instance() {
        return SDFReaderMode.PLINK;
    }

    @Override
    public boolean contains(FieldMeta field) {
        return metas.containsField(field.fullName());
    }
}
