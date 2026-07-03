package edu.sysu.pmglab.sdfa.gwas;

import ch.qos.logback.classic.Logger;
import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.constant.GenotypeConstant;
import edu.sysu.pmglab.easytools.constant.VCFConstant;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.ChannelReaderStream;
import edu.sysu.pmglab.io.reader.ReaderStream;
import edu.sysu.pmglab.io.writer.ChannelWriterStream;
import edu.sysu.pmglab.io.writer.WriterStream;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.io.File;
import java.io.IOException;
import java.nio.charset.Charset;
import java.util.Arrays;
import java.util.Iterator;

/**
 * @author Wenjie Peng
 * @create 2024-10-11 03:17
 * @description
 */
public class SDF2Plink {
    File pedFile;
    File outputDir;
    LiveFile sdfFile;
    String outputName;
    Boolean controlSample;
    Bytes separatorForFamily;

    private SDF2Plink(LiveFile sdfFile, File outputDir) {
        this.sdfFile = sdfFile;
        this.outputDir = outputDir;
    }


    private static final byte[] BED_HEADER = {0x6C, 0x1B, 0x01};
    private static final byte[] FAMILY_ID = new byte[]{Constant.F, Constant.a, Constant.m, Constant.I, Constant.D};
    private static final byte[] EMPTY_FATHER_MOTHER_SEX_TAG = {Constant.ZERO, Constant.TAB, Constant.ZERO, Constant.TAB, Constant.ZERO};

    public static SDF2Plink of(Object sdfFile, Object outputDir) throws IOException {
        return new SDF2Plink(LiveFile.of(sdfFile.toString()), new File(outputDir.toString())
        );
    }

    public void submit() throws IOException {
        outputDir.mkdirs();
        SDFReader sdfReader = new SDFReader(sdfFile, SDFReaderMode.PLINK);
        IndexableSet<String> individuals = sdfReader.getIndividuals();
        writeFamFile(individuals);
        int subjectSize = individuals.size();
        if (outputName == null) {
            Logger logger = LogBackOptions.getRootLogger();
            logger.warn("Output will be stored in a file starting with a dot, as no file name is specified.");
        }
        String bimFileName = outputName == null ? ".bim" : outputName + ".bim";
        String bedFileName = outputName == null ? ".bed" : outputName + ".bed";
        WriterStream bimFile = new WriterStream(new ChannelWriterStream(FileUtils.getSubFile(outputDir, bimFileName)));
        WriterStream bedFile = new WriterStream(new ChannelWriterStream(FileUtils.getSubFile(outputDir, bedFileName)));
        bedFile.write(BED_HEADER);
        StandardDecompositionSV sv;
        ProgressBar bar = new ProgressBar.Builder()
                .setTextRenderer("Conversion Speed", "SVs")
                .setInitialMax(sdfReader.getECCReader().getInputOption().numOfRecords())
                .start();
        while ((sv = sdfReader.read()) != null) {
            if (sv.isCSV() && sv.indexOfSDSVInCSV() != 0){
                // avoid multiple standardized decomposition SV GWAS
                continue;
            }
            // write bim: contig, ID, centiMorgan(0 by default), POS, MIN_AF_ALLELE, MAX_AF_ALLELE
            bimFile.write(ASCIIUtility.toASCII(sv.getCoordinate().getChromosomeName(), Constant.CHAR_SET));
            bimFile.write(Constant.TAB);
            bimFile.write(ASCIIUtility.toASCII(sv.getProperty(VCFConstant.ID).toString(), Constant.CHAR_SET));
            bimFile.write(Constant.TAB);
            bimFile.write(Constant.ZERO);
            bimFile.write(Constant.TAB);
            bimFile.write(ASCIIUtility.toASCII(sv.getCoordinate().getPos()));
            bimFile.write(Constant.TAB);
            bimFile.write(ASCIIUtility.toASCII(sv.getProperty(VCFConstant.ALT).toString(), Constant.CHAR_SET));
            bimFile.write(Constant.TAB);
            bimFile.write(ASCIIUtility.toASCII(sv.getProperty(VCFConstant.REF).toString(), Constant.CHAR_SET));
            bimFile.write(Constant.NEWLINE);
            // write bed: genotypes
            bedFile.write(gty2BEDBytes(sv.getGenotypes(), subjectSize));
            bar.step(1);
        }
        bar.close();
        bimFile.close();
        bedFile.close();
    }

    private static byte[] gty2BEDBytes(IGenotypes gtys, int subjectSize) {
        byte[] genotypeBytes = new byte[(subjectSize + 3) / 4];
        Arrays.fill(genotypeBytes, (byte) 0x00);
        Genotype hom1 = GenotypeConstant.Wild_TYPE_Homozygous;
        Genotype wildGty1 = GenotypeConstant.Mutant_Homozygous;
        Genotype het1 = GenotypeConstant.Heterozygous_0_1;
        Genotype het2 = GenotypeConstant.Heterozygous_1_0;
        byte genoCode;
        for (int i = 0; i < gtys.size(); i++) {
            Genotype gty = gtys.get(i);
            if (gty.equals(hom1)) {
                // 0/0
                genoCode = 0b00;
            } else if (gty.equals(wildGty1)) {
                // 1/1
                genoCode = 0b11;
            } else if (gty.equals(het1) || gty.equals(het2)) {
                // 0/1
                genoCode = 0b10;
            } else {
                // missing
                genoCode = 0b01;
            }
            genotypeBytes[i / 4] |= (genoCode << ((i % 4) * 2));
        }
        return genotypeBytes;
    }

    private void writeFamFile(IndexableSet<String> subjects) throws IOException {
        Logger logger = LogBackOptions.getRootLogger();
        // init
        String famFileName = outputName == null ? ".fam" : outputName + ".fam";
        WriterStream famWriter = new WriterStream(new ChannelWriterStream(FileUtils.getSubFile(outputDir, famFileName)));

        if (pedFile != null) {
            DList<FamRecord> individualsFromPed = DList.init();
            ByteStream cache = new ByteStream();
            ReaderStream pedReader = new ReaderStream(new ChannelReaderStream(pedFile.toString()));
            while (pedReader.readline(cache) != -1) {
                FamRecord famRecord = new FamRecord(cache.asBytes(false));
                int index = subjects.indexOf(famRecord.iid.toString());
                if (index == -1) {
                    cache.clear();
                    continue;
                }
                famRecord.ID = index;
                famRecord.asUnmodified();
                individualsFromPed.add(famRecord);
                famWriter.write(ASCIIUtility.toASCII(famRecord.toString(), Constant.CHAR_SET));
                famWriter.write(Constant.NEWLINE);
                cache.clear();
            }
            pedReader.close();
            individualsFromPed.sort(FamRecord::compareTo);
            logger.info("Load " + individualsFromPed.size() + " individuals from PED file.");
            File famFile = FileUtils.getSubFile(outputDir, ".fam");
            WriterStream writer = new WriterStream(new ChannelWriterStream(famFile));
            for (FamRecord famRecord : individualsFromPed) {
                writer.write(ASCIIUtility.toASCII(famRecord.toString(), Charset.defaultCharset()));
                writer.write(Constant.NEWLINE);
            }
            pedReader.close();
            famWriter.close();
            return;
        }
        logger.warn("There is no ped file passed in, so here we built the fam file based on individuals from SDF file, with all phenotypes as UNKNOWN(marked as '0').");
        ByteStream cache = new ByteStream();
        for (int i = 0; i < subjects.size(); i++) {
            Bytes name = new Bytes(subjects.valueOf(i));
            //region parse the family ID and sample ID
            //region need parse for family id
            separatorForFamily = separatorForFamily == null ? new Bytes(new byte[]{Constant.UNDERLINE}) : separatorForFamily;
            DList<Bytes> split = DList.init();
            Iterator<Bytes> iterator = name.split(Constant.UNDERLINE);
            while (iterator.hasNext()) split.add(iterator.next().detach());
            if (split.size() == 2) {
                cache.write(split.get(0));
                cache.write(Constant.TAB);
                cache.write(split.get(1));
            } else {
                if (split.size() > 2) {
                    cache.write(split.get(0));
                    cache.write(Constant.TAB);
                    cache.write(name.subBytes(split.size()));
                } else {
                    cache.write(FAMILY_ID);
                    cache.write(Constant.TAB);
                    cache.write(name);
                }
            }
            //endregion
            cache.write(Constant.TAB);
            cache.write(EMPTY_FATHER_MOTHER_SEX_TAG);
            cache.write(Constant.TAB);
            if (controlSample == null) {
                cache.write(Constant.ZERO);
            } else {
                if (controlSample) {
                    cache.write(Constant.ONE);
                } else {
                    cache.write(Constant.TWO);
                }
            }
            cache.write(Constant.NEWLINE);
            famWriter.write(cache.asBytes(false));
            cache.clear();
            //endregion
        }
        famWriter.close();
    }

    public SDF2Plink setControlSample(Boolean controlSample) {
        this.controlSample = controlSample;
        return this;
    }

    public SDF2Plink setSeparatorForFamily(Bytes separatorForFamily) {
        this.separatorForFamily = separatorForFamily;
        return this;
    }

    public SDF2Plink setPedFile(File pedFile) {
        this.pedFile = pedFile;
        return this;
    }

    public SDF2Plink setOutputName(String outputName) {
        this.outputName = outputName;
        return this;
    }
}

class FamRecord implements Comparable<FamRecord> {
    int ID;
    Bytes famID;
    Bytes iid;
    Bytes fid;
    Bytes mid;
    int sex;
    int phenotype;

    @Override
    public int compareTo(FamRecord o) {
        return Integer.compare(ID, o.ID);
    }

    public FamRecord(Bytes eachRecordInPed) {
        Iterator<Bytes> split = eachRecordInPed.split(Constant.TAB);
        int count = 0;
        while (split.hasNext()) {
            switch (count++) {
                case 0:
                    famID = split.next();
                    break;
                case 1:
                    iid = split.next();
                    break;
                case 2:
                    fid = split.next();
                    break;
                case 3:
                    mid = split.next();
                    break;
                case 4:
                    sex = split.next().parseTextToInt();
                    break;
                case 5:
                    phenotype = split.next().parseTextToInt();
                    break;
            }
        }
    }

    public void asUnmodified() {
        famID = famID.detach();
        iid = iid.detach();
        fid = fid.detach();
        mid = mid.detach();
    }

    @Override
    public String toString() {
        return famID + "\t" + iid + "\t" + fid + "\t" + mid + "\t" + sex + "\t" + phenotype;
    }
}