package edu.sysu.pmglab.sdfa.toolkit.conversion;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.ecc.meta.ECCMetas;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.writer.ChannelWriterStream;
import edu.sysu.pmglab.io.writer.WriterStream;
import edu.sysu.pmglab.sdfa.genome.SV;
import edu.sysu.pmglab.sdfa.SDFHeader;
import edu.sysu.pmglab.sdfa.SDFReader;

import java.io.File;
import java.io.IOException;
import java.util.Iterator;
import java.util.Set;

/**
 * @author Wenjie Peng
 * @create 2025-08-12 14:44
 * @description
 */
public class SDF2VCF {
    File vcfFile;
    final LiveFile sdfFile;

    public SDF2VCF(LiveFile sdfFile) {
        this.sdfFile = sdfFile;
    }

    public void convert() throws IOException {
        ByteStream cache = new ByteStream();
        WriterStream writer = new WriterStream(new ChannelWriterStream(vcfFile));
        SDFReader reader = new SDFReader(sdfFile);
        SDFHeader header = SDFHeader.load(reader.getECCReader().getInputOption().getOptions());
        ECCMetas meta = reader.getMeta();
        if (meta != null && meta.size() != 0) {
            // write meta header
            Set<String> keys = meta.keys();
            Iterator<String> iterator = keys.iterator();
            while (iterator.hasNext()){
                cache.write(ASCIIUtility.toASCII(iterator.next(), Constant.CHAR_SET));
            }
        }
        writer.write(cache.asBytes(false));
        cache.clear();
        SV sv;
        while ((sv = reader.readOneSV()) != null) {
            sv.toVCFRecord(cache);
            cache.write(Constant.NEWLINE);
            writer.write(cache.asBytes(false));
            cache.clear();
        }
        reader.close();
        writer.close();
    }

    public static void main(String[] args) throws IOException {
        new SDF2VCF(LiveFile.of(
                "/Users/wenjiepeng/Desktop/SDFA_4.1/test/annotation/res/gene_only/sdf/HG01258_HiFi_aligned_GRCh38_winnowmap.sniffles.vcf.sdf"
        )).setVcfFile(new File(
                "/Users/wenjiepeng/Desktop/SDFA_4.1/test/annotation/res/gene_only/sdf/a.vcf"
        )).convert();
    }

    public SDF2VCF setVcfFile(File vcfFile) {
        this.vcfFile = vcfFile;
        return this;
    }
}
