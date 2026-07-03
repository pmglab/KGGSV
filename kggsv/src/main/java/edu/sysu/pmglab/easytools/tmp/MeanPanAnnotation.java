package edu.sysu.pmglab.easytools.tmp;

import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.FloatDList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.io.writer.ChannelWriterStream;
import edu.sysu.pmglab.io.writer.WriterStream;
import edu.sysu.pmglab.packer.Packer;

import java.io.File;
import java.io.IOException;

/**
 * @author Wenjie Peng
 * @create 2026-01-20 14:04
 * @description
 */
public class MeanPanAnnotation {
    public static void main(String[] args) throws IOException {
        String packedFilePath = "";
        String partFile = "/Users/pwj/Desktop/PATR/1019_normal/cuteSV/PanAnnotationCalculateTask/gene_pstr.ecc";
        String outputMeanPatrFile = "/Users/pwj/Desktop/PATR/1019_normal/cuteSV/population_analysis/mean_cuteSV_patr.txt";
        int startColumnIndex = 5;
        ByteStream cache = new ByteStream();
        ECCReader reader = new ECCReader(new ECCTable(partFile));
        BoxRecord record = reader.getRecord();
        WriterStream writerStream = new WriterStream(new ChannelWriterStream(new File(outputMeanPatrFile)));
        IndexableSet<String> individuals = new LinkedSet<>();
        Packer packedFile = new Packer().unpack(LiveFile.of(packedFilePath),
                LiveFile.exists(packedFilePath + ".pix") ? LiveFile.of(packedFilePath + ".pix") : null);
        for (int i = 0; i < packedFile.size(); i++) {
            individuals.add(packedFile.get(i).name());
        }

        cache.write(Constant.NUMBER_SIGN);
        for (String individual : individuals) {
            cache.write(ASCIIUtility.toASCII(individual, Constant.CHAR_SET));
            cache.write(Constant.TAB);
        }
        cache.write(Constant.NEWLINE);
        writerStream.write(cache.asBytes(true));
        cache.clear();
        writerStream.write(ASCIIUtility.toASCII(
                "CHR\tPOS\tEND\tGENE\tIsCoding\tUpstream\tUTR5\tCodingExon\tExon\tIntro\tUTR3\tDownstream\n"
                , Constant.CHAR_SET));
        writerStream.flush();
        while (reader.read(record)) {
            for (int i = 0; i < startColumnIndex; i++) {
                writerStream.write(ASCIIUtility.toASCII(record.get(i).toString(), Constant.CHAR_SET));
                writerStream.write(Constant.TAB);
            }
            for (int i = startColumnIndex; i < record.numOfFields(); i++) {
                double mean = mean(record.get(i));
                writerStream.write(ASCIIUtility.toASCII(mean));
                writerStream.write(Constant.TAB);
            }
        }
        reader.close();
        writerStream.close();
    }

    private static double mean(FloatDList values) {
        double sum = 0.0;
        for (int i = 0; i < values.size(); i++) {
            sum += values.get(i);
        }
        return sum / values.size();
    }

}
