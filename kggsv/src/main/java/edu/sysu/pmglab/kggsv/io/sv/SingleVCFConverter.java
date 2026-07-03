package edu.sysu.pmglab.kggsv.io.sv;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.ISeekableReaderStream;
import edu.sysu.pmglab.sdfa.SDFReader;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-11-27 21:52
 * @description
 */
public class SingleVCFConverter implements SDFConverter {
    @Override
    public DList<SDFReader> convert(LiveFile inputPath, File outputDir) throws IOException {
        ISeekableReaderStream readerStream = inputPath.openReaderStream();
        File outputFile = FileUtils.changeExtension(new File(outputDir, inputPath.name()), ".sdf", ".vcf", ".gz", ".bgz", ".vcf.gz", ".vcf.bgz");
        SDFReader sdfReader = SDFConverter.convert2SDFByDefault(
                readerStream, inputPath, outputFile, 1
        );
        return DList.wrap(new SDFReader[]{sdfReader});
    }
}
