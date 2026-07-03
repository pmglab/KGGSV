package edu.sysu.pmglab.sdfa.sdf.reader;

import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.field.IFieldSchema;
import edu.sysu.pmglab.ecc.type.FieldType;

/**
 * @author Wenjie Peng
 * @create 2025-04-27 08:43
 * @description
 */
public enum SDFField {
    LOCATION_GROUP(
            "LOCATION",
            new String[]{"coordinate", "length", "type"},
            new FieldType[]{FieldType.int32List, FieldType.int32, FieldType.int32}
    ),
    GENOTYPE_GROUP(
            "GENOTYPE",
            new String[]{"genotype", "metrics"},
            new FieldType[]{FieldType.bytecode, FieldType.bytecodeList}
    ),
    VCF_FIELD_GROUP(
            "VCF_FIELD",
            new String[]{"id", "ref", "alt", "qual", "filter", "info"},
            new FieldType[]{
                    FieldType.bytecode, FieldType.bytecode,
                    FieldType.bytecode, FieldType.bytecode,
                    FieldType.bytecode, FieldType.bytecodeList
            }
    ),
    CSV_INDEX_GROUP(
            "CSV_LOCATION",
            new String[]{"chr"},
            new FieldType[]{FieldType.int32List}
    ),
    ANNOTATION_INDEX_GROUP(
            "ANNOTATION_INDEX",
            new String[]{"indexes"},
            new FieldType[]{FieldType.int32List}
    );

    final String group;
    final IFieldSchema metas;
    final String[] groupNames;
    final FieldType[] groupFields;

    SDFField(String group, String[] groupNames, FieldType[] groupFields) {
        this.group = group;
        this.groupNames = groupNames;
        this.groupFields = groupFields;
        FieldSchema fieldMetas = new FieldSchema();
        for (int i = 0; i < groupNames.length; i++) {
            fieldMetas.addField(group, groupNames[i], groupFields[i]);
        }
        this.metas = fieldMetas;
    }

    public IFieldSchema getMetas() {
        return metas;
    }
}
