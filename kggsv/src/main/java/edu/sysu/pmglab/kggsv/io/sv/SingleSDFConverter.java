package edu.sysu.pmglab.kggsv.io.sv;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.SDFReader;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-11-27 12:28
 * @description
 */
public class SingleSDFConverter implements SDFConverter {
    @Override
    public DList<SDFReader> convert(LiveFile inputPath, File outputDir) throws IOException {
        SDFReader sdfReader = new SDFReader(inputPath);
        sdfReader.close();
        return DList.wrap(new SDFReader[]{sdfReader});
    }
}