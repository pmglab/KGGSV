package edu.sysu.pmglab.kggsv.io.sv;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.packer.Packer;
import edu.sysu.pmglab.sdfa.SDFReader;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-12-16 22:35
 * @description
 */
public class VCFPackerConverter implements SDFConverter {
    @Override
    public DList<SDFReader> convert(LiveFile inputPath, File outputDir) throws IOException {
        Packer packer = new Packer().unpack(inputPath, LiveFile.of(inputPath + ".pix"));
        DList<SDFReader> readers = DList.wrap(new SDFReader[packer.size()]);
        for (int i = 0; i < packer.size(); i++) {
            SDFReader sdfReader = SDFConverter.convert2SDFByDefault(
                    null, packer.get(i),
                    FileUtils.getSubFile(outputDir, inputPath.name() + ".sdf"),
                    1
            );
            sdfReader.close();
            readers.set(i, sdfReader);
        }
        packer.clear();
        return readers;
    }
}