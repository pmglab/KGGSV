package edu.sysu.pmglab.kggsv.io.sv;

import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.GZIPReaderStream;
import edu.sysu.pmglab.sdfa.SDFReader;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.util.Enumeration;
import java.util.zip.ZipEntry;
import java.util.zip.ZipFile;

/**
 * @author Wenjie Peng
 * @create 2025-11-27 19:44
 * @description
 */
public class Zip2SDFConverter implements SDFConverter {
    @Override
    public DList<SDFReader> convert(LiveFile inputPath, File outputDir) throws IOException {
        ZipFile zipFile = new ZipFile(String.valueOf(inputPath));
        Enumeration<? extends ZipEntry> entries = zipFile.entries();
        DList<SDFReader> readers = DList.init();
        while (entries.hasMoreElements()) {
            ZipEntry entry = entries.nextElement();
            if (entry.isDirectory()) {
                // 跳过目录
                continue;
            }
            String entryName = entry.getName();
            // 获取当前的输入流
            InputStream inputStream = zipFile.getInputStream(entry);
            if (entry.getName().endsWith(".gz")) {
                inputStream = new GZIPReaderStream(inputStream);
            } else if (entry.getName().endsWith("vcf")) {
                // TODO: 测试
//                inputStream = new InputStreamWrapper(inputStream);
            } else {
                LogBackOptions.getRootLogger().error("Only support VCF files with .vcf or .vcf.gz extension");
            }
            readers.add(SDFConverter.convert2SDFByDefault(
                    inputStream, null,
                    FileUtils.getSubFile(outputDir, entryName),
                    1
            ));
        }
        return readers;
    }
}
