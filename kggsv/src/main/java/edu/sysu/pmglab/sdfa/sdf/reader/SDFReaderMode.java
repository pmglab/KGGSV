package edu.sysu.pmglab.sdfa.sdf.reader;

import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.sdfa.sdf.reader.mode.*;

import java.util.HashMap;

/**
 * @author Wenjie Peng
 * @create 2025-04-27 15:08
 * @description
 */
public enum SDFReaderMode {
    FULL(FullMode.getInstance()),
    PLINK(PlinkMode.getInstance()),
    MERGE(MergeMode.getInstance()),
    COORDINATE(CoordinateMode.getInstance()),
    ANNOTATION(AnnotationMode.getInstance()),
    ANNOTATION_GT(AnnotationGTMode.getInstance());

    final ISDFReaderMode readerMode;

    public static final HashMap<String, SDFReaderMode> readModeMap = new HashMap<>();

    static {
        readModeMap.put("full", FULL);
        readModeMap.put("plink", PLINK);
        readModeMap.put("merge", MERGE);
        readModeMap.put("coordinate", COORDINATE);
        readModeMap.put("annotation", ANNOTATION);
        readModeMap.put("annotation_GT", ANNOTATION_GT);
    }

    SDFReaderMode(ISDFReaderMode readerMode) {
        this.readerMode = readerMode;
    }

    public static void add(String name, SDFReaderMode readType) {
        readModeMap.put(name, readType);
    }

    public ISDFReaderMode getReaderMode() {
        return readerMode;
    }

    public FieldCollection getMandatoryFields(){
        return readerMode.getMandatoryFields();
    }

    public FieldMeta[] getMandatoryFieldArray(){
        return readerMode.getMandatoryFieldArray();
    }
}
