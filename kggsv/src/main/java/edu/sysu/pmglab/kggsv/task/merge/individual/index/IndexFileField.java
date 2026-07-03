package edu.sysu.pmglab.kggsv.task.merge.individual.index;

import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.type.FieldType;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-10-30 23:31
 * @description
 */
public enum IndexFileField {
    CHROMOSOME(0),
    START_POSITION(1),
    END_POSITION(2),
    TRUE_MIN_POS(3),
    TRUE_MAX_END(4),
    SV_COUNT(5),
    POINTER_START(6),
    POINTER_END(7);

    private final int index;

    IndexFileField(int index) {
        this.index = index;
    }

    public int getIndex() {
        return index;
    }

    public static ECCWriter createNewIndexFileWriter(File file) throws IOException {
        return new ECCOutputOption(file).addField(FieldMeta.of("Basic@Chromosome", FieldType.string))
                .addField(FieldMeta.of("Basic@StartPosition", FieldType.varInt32))
                .addField(FieldMeta.of("Basic@EndPosition", FieldType.varInt32))
                .addField(FieldMeta.of("Index@TureMinPos", FieldType.varInt32))
                .addField(FieldMeta.of("Index@TrueMaxEnd", FieldType.varInt32))
                .addField(FieldMeta.of("Index@SVCount", FieldType.varInt32))
                .addField(FieldMeta.of("Index@PointerStart", FieldType.varInt32))
                .addField(FieldMeta.of("Index@PointerEnd", FieldType.varInt32))
                .instance();
    }
}
