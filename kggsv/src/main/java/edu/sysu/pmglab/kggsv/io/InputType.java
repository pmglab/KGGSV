package edu.sysu.pmglab.kggsv.io;

import edu.sysu.pmglab.kggsv.io.sv.*;

public enum InputType {
    SDF(new SingleSDFConverter()),
    // 这里我们默认Pack中只包含一种文件格式:SDF或者VCF
    SDF_PACK(new SDFPackerConverter()),
    VCF_PACK(new VCFPackerConverter()),

    ZIP(new Zip2SDFConverter()),
    VCF(new SingleVCFConverter());

    final SDFConverter converter;

    InputType(SDFConverter converter) {
        this.converter = converter;
    }

    public SDFConverter getConverter() {
        return converter;
    }
}