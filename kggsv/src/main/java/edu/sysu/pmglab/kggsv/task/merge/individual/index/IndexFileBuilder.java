package edu.sysu.pmglab.kggsv.task.merge.individual.index;

import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kggsv.setting.command.merge.sv.MergeMethodParam;
import edu.sysu.pmglab.kggsv.task.merge.individual.BuildIndexFileTask;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.bin.CoordinateBin;
import edu.sysu.pmglab.kggsv.task.merge.individual.index.bin.CreateBinConfig;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.genome.SVCoordinate;
import edu.sysu.pmglab.sdfa.genome.SVType;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2025-10-31 00:06
 * @description
 */
public class IndexFileBuilder {
    final String outputDirPath;
    final CreateBinConfig createBinConfig;

    public IndexFileBuilder(String outputDirPath, CreateBinConfig createBinConfig) {
        this.outputDirPath = outputDirPath;
        this.createBinConfig = createBinConfig;
    }

    public File buildIndexFile(LiveFile inputSDFFile) throws IOException {
        StandardDecompositionSV sdsv;
        SDFReader sdfReader = new SDFReader(inputSDFFile, SDFReaderMode.COORDINATE);
        File outputIndexFile = new File(FileUtils.getSubFile(outputDirPath, inputSDFFile.name()));
        IndexFile indexFile = IndexFile.initFromSDFReader(sdfReader, outputIndexFile, inputSDFFile.name());
        ECCWriter indexFileWriter = IndexFileField.createNewIndexFileWriter(new File(outputIndexFile.getPath()));
        IRecord record = indexFileWriter.getRecord();
        CoordinateBin coordinateBin = null;
        String preChromosomeName = null;
        while ((sdsv = sdfReader.read()) != null) {
            if (sdsv.getType() != SVType.INS && (sdsv.length() >= MergeMethodParam.maxSVLen || sdsv.length() <= MergeMethodParam.minSVLen)) {
                BuildIndexFileTask.excludeSVNum.increment();
                continue;
            }
            SVCoordinate coordinate = sdsv.getCoordinate();
            String chromosomeName = coordinate.getChromosomeName();
            preChromosomeName = preChromosomeName == null ? chromosomeName : preChromosomeName;
            int pos = coordinate.getPos(), end = coordinate.getEnd();
            if (end == -1) {
                end = pos;
            }
            int pointer = (int) sdfReader.tell() - 1;
            if (coordinateBin == null) {
                coordinateBin = CoordinateBin.createFrom(pos, end, pointer, createBinConfig);
            } else {
                if (preChromosomeName.equals(chromosomeName)) {
                    boolean accept = coordinateBin.accept(pos, end, pointer, createBinConfig);
                    if (!accept) {
                        writeBin(chromosomeName, coordinateBin, record, indexFileWriter);
                        indexFile.update(chromosomeName, coordinateBin);
                        coordinateBin = CoordinateBin.createFrom(pos, end, pointer, createBinConfig);
                    }
                } else {
                    writeBin(preChromosomeName, coordinateBin, record, indexFileWriter);
                    preChromosomeName = chromosomeName;
                    coordinateBin = CoordinateBin.createFrom(pos, end, pointer, createBinConfig);
                }
            }
        }
        assert coordinateBin != null;
        writeBin(preChromosomeName, coordinateBin, record, indexFileWriter);
        indexFileWriter.addOptions(IndexFileHeader.buildOptions(indexFile));
        sdfReader.seek(0);
        sdfReader.close();
        indexFileWriter.close();
        return outputIndexFile;
    }

    private void writeBin(String chromosome, CoordinateBin bin, IRecord record, ECCWriter indexFileWriter) throws IOException {
        record.set(0, chromosome);
        record.set(1, bin.getCoordinateStart());
        record.set(2, bin.getCoordinateEnd());
        record.set(3, bin.getTrueMinPos());
        record.set(4, bin.getTrueMaxEnd());
        record.set(5, bin.getNumOfSV());
        record.set(6, bin.getPointerStart());
        record.set(7, bin.getPointerEnd());
        indexFileWriter.write(record);
    }
}
