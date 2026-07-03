package edu.sysu.pmglab.sdfa.merge.output;

import edu.sysu.pmglab.easytools.Constant;
import edu.sysu.pmglab.easytools.constant.VCFConstant;
import edu.sysu.pmglab.easytools.container.sv.SDFManager;
import edu.sysu.pmglab.bytecode.ASCIIUtility;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.writer.ChannelWriterStream;
import edu.sysu.pmglab.io.writer.WriterStream;
import edu.sysu.pmglab.sdfa.SDFReader;

import java.io.File;
import java.io.IOException;
import java.util.Date;
import java.util.UUID;

/**
 * @author Wenjie Peng
 * @create 2024-09-10 21:34
 * @description
 */
public class GlobalMergeResultWriter {
    File outputFilePath;
    final File outputDir;
    WriterStream writerStream;

    private static GlobalMergeResultWriter instance;

    private GlobalMergeResultWriter(File outputDir) {
        this.outputDir = outputDir;
    }

    public static GlobalMergeResultWriter init(File outputDir) throws IOException {
        if (instance == null) {
            instance = new GlobalMergeResultWriter(outputDir);
            File outputFile = FileUtils.getSubFile(outputDir, UUID.randomUUID().toString());
            while (!outputDir.exists()) {
                outputFile = FileUtils.getSubFile(outputDir, UUID.randomUUID().toString());
            }
            instance.outputFilePath = outputFile;
            WriterStream fs = new WriterStream(new ChannelWriterStream(outputFile));
            initHeader(fs);
            instance.writerStream = fs;
        }
        return instance;
    }

    /**
     * 生成合并VCF文件的注释头信息
     *
     * @param fs 输出的文件流
     * @throws IOException IO Exception
     */
    private static void initHeader(WriterStream fs) throws IOException {
        fs.write(ASCIIUtility.toASCII("##fileformat=VCFv4.1\n", Constant.CHAR_SET));
        fs.write(ASCIIUtility.toASCII("##source=sdfa\n", Constant.CHAR_SET));
        fs.write(ASCIIUtility.toASCII("##fileDate=" + new Date() + "\n", Constant.CHAR_SET));
        fs.write(HeaderContigConfig.buildHeader());
        fs.write(HeaderINFOConfig.buildHeader());
        fs.write(VCFConstant.VCF_HEADER);
        fs.write(Constant.TAB);
        DList<SDFReader> sdfReaders = SDFManager.getInstance().getSDFReaders();
        int size = sdfReaders.size(), endSize = size - 1;
        for (int i = 0; i < size; i++) {
            IndexableSet<String> individuals = sdfReaders.get(i).getIndividuals();
            int numOfIndividuals = individuals.size(), endIndividualIndex = numOfIndividuals - 1;
            for (int j = 0; j < numOfIndividuals; j++) {
                fs.write(ASCIIUtility.toASCII(individuals.valueOf(j), Constant.CHAR_SET));
                if (i == endSize && j == endIndividualIndex) {
                    fs.write(Constant.NEWLINE);
                } else {
                    fs.write(Constant.TAB);
                }
            }
        }
    }

    /**
     * 线程安全的写入合并VCF文件
     *
     * @param mergedRes 合并的SV信息
     * @throws IOException IO Exception
     */
    public synchronized void safeWrite(Bytes mergedRes) throws IOException {
        if (mergedRes.length() == 0) {
            return;
        }
        writerStream.write(mergedRes);
        writerStream.write(Constant.NEWLINE);
    }

    /**
     * 线程不安全的写入合并VCF文件
     *
     * @param mergedRes 合并的SV信息
     * @throws IOException IO Exception
     */
    public void unsafeWrite(Bytes mergedRes) throws IOException {
        writerStream.write(mergedRes);
        if (mergedRes.length() != 0) {
            writerStream.write(Constant.NEWLINE);
        }
    }

    /**
     * 关闭合并VCF文件的输出流并重命名
     * @return 关闭成功且重命名成功
     * @throws IOException IO Exception
     */
    public boolean closeAndRename() throws IOException {
        writerStream.close();
        File subFile = FileUtils.getSubFile(outputDir, "merged.vcf");
        boolean exists = subFile.exists();
        if (!exists) {
            this.outputFilePath.renameTo(subFile);
            this.outputFilePath = subFile;
            return true;
        }
        return false;
    }

    public static GlobalMergeResultWriter getInstance() {
        return instance;
    }

    public File getOutputFilePath() {
        return outputFilePath;
    }

    /**
     * 管理合并后VCF文件的INFO注释行
     */
    public static class HeaderINFOConfig {
        public static DList<String> ID = DList.init();
        public static IntDList Number = IntDList.init();
        public static DList<String> Type = DList.init();
        public static DList<String> Description = DList.init();

        public static final Bytes ID_PREFIX = new Bytes("##INFO=<ID=");
        static final Bytes Number_PREFIX = new Bytes(",Number=");
        static final Bytes Type_PREFIX = new Bytes(",Type=");
        static final Bytes Description_PREFIX = new Bytes(",Description=\"");
        static final Bytes END = new Bytes("\"\n");

        /**
         * 默认的INFO字段
         */
        static {
            ID.add("CIEND");
            Number.add(2);
            Type.add("Integer");
            Description.add("PE confidence interval around SVLEN");
            ID.add("SUPP_VEC");
            Number.add(1);
            Type.add("String");
            Description.add("Vector of supporting samples.");
            ID.add("AVG_POS");
            Number.add(1);
            Type.add("Float");
            Description.add("Average of SV POS.");
            ID.add("AVG_END");
            Number.add(1);
            Type.add("Float");
            Description.add("Average of SV END.");
            ID.add("AVG_LEN");
            Number.add(1);
            Type.add("Float");
            Description.add("Average of SV LEN.");
            ID.add("AF");
            Number.add(1);
            Type.add("Float");
            Description.add("Allele Frequency of SV");
            ID.add("STDEV_POS");
            Number.add(1);
            Type.add("Float");
            Description.add("Standard Deviation of SV POS.");
            ID.add("STDEV_END");
            Number.add(1);
            Type.add("Float");
            Description.add("Standard Deviation of SV END.");
            ID.add("STDEV_LEN");
            Number.add(1);
            Type.add("Float");
            Description.add("Standard Deviation of SV LEN.");
        }

        /**
         * 加入合并后VCF文件的Header注释行中的INFO信息
         *
         * @param id          ID
         * @param number      Number
         * @param type        Type
         * @param description Description
         */
        public static void add(String id, Integer number, String type, String description) {
            ID.add(id);
            Number.add(number == null ? -1 : number);
            Type.add(type);
            Description.add(description);
        }

        /**
         * 生成输出合并后VCF文件的Header注释行中的INFO
         *
         * @return 返回多行Header注释行中的INFO字符串
         */
        public static Bytes buildHeader() {
            ByteStream cache = new ByteStream();
            cache.clear();
            for (int i = 0; i < ID.size(); i++) {
                cache.write(ID_PREFIX);
                cache.write(ASCIIUtility.toASCII(ID.get(i), Constant.CHAR_SET));
                if (Number.get(i) != -1) {
                    cache.write(Number_PREFIX);
                    cache.write(Number.get(i));
                }
                cache.write(Type_PREFIX);
                cache.write(ASCIIUtility.toASCII(Type.get(i), Constant.CHAR_SET));
                cache.write(Description_PREFIX);
                cache.write(ASCIIUtility.toASCII(Description.get(i), Constant.CHAR_SET));
            }

            return cache.asBytes();
        }

    }


    /**
     * 管理合并后VCF文件的CONTIG注释行
     */
    public static class HeaderContigConfig {
        static final Bytes PREFIX_CONTIG = new Bytes("##contig=<ID=");
        static final Bytes PREFIX_LENGTH = new Bytes(",length=");
        static final Bytes END = new Bytes(">\n");
        static DynamicIndexableMap<String, Integer> contigLengthMap = new DynamicIndexableMap<>();

        private HeaderContigConfig() {
            throw new UnsupportedOperationException("Can't build an instance.");
        }

        static {
            contigLengthMap.put("chr1", 248956422);
            contigLengthMap.put("chr2", 242193529);
            contigLengthMap.put("chr3", 198295559);
            contigLengthMap.put("chr4", 190214555);
            contigLengthMap.put("chr5", 181538259);
            contigLengthMap.put("chr6", 170805979);
            contigLengthMap.put("chr7", 159345973);
            contigLengthMap.put("chr8", 145138636);
            contigLengthMap.put("chr9", 138394717);
            contigLengthMap.put("chr10", 133797422);
            contigLengthMap.put("chr11", 135086622);
            contigLengthMap.put("chr12", 133275309);
            contigLengthMap.put("chr13", 114364328);
            contigLengthMap.put("chr14", 107043718);
            contigLengthMap.put("chr15", 101991189);
            contigLengthMap.put("chr16", 90338345);
            contigLengthMap.put("chr17", 83257441);
            contigLengthMap.put("chr18", 80373285);
            contigLengthMap.put("chr19", 58617616);
            contigLengthMap.put("chr20", 64444167);
            contigLengthMap.put("chr21", 46709983);
            contigLengthMap.put("chr22", 50818468);
            contigLengthMap.put("chrX", 156040895);
            contigLengthMap.put("chrY", 57227415);
            contigLengthMap.put("chrM", 16569);
            contigLengthMap.put("chr1_KI270706v1_random", 175055);
            contigLengthMap.put("chr1_KI270707v1_random", 32032);
            contigLengthMap.put("chr1_KI270708v1_random", 127682);
            contigLengthMap.put("chr1_KI270709v1_random", 66860);
            contigLengthMap.put("chr1_KI270710v1_random", 40176);
            contigLengthMap.put("chr1_KI270711v1_random", 42210);
            contigLengthMap.put("chr1_KI270712v1_random", 176043);
            contigLengthMap.put("chr1_KI270713v1_random", 40745);
            contigLengthMap.put("chr1_KI270714v1_random", 41717);
            contigLengthMap.put("chr2_KI270715v1_random", 161471);
            contigLengthMap.put("chr2_KI270716v1_random", 153799);
            contigLengthMap.put("chr3_GL000221v1_random", 155397);
            contigLengthMap.put("chr4_GL000008v2_random", 209709);
            contigLengthMap.put("chr5_GL000208v1_random", 92689);
            contigLengthMap.put("chr9_KI270717v1_random", 40062);
            contigLengthMap.put("chr9_KI270718v1_random", 38054);
            contigLengthMap.put("chr9_KI270719v1_random", 176845);
            contigLengthMap.put("chr9_KI270720v1_random", 39050);
            contigLengthMap.put("chr11_KI270721v1_random", 100316);
            contigLengthMap.put("chr14_GL000009v2_random", 201709);
            contigLengthMap.put("chr14_GL000225v1_random", 211173);
            contigLengthMap.put("chr14_KI270722v1_random", 194050);
            contigLengthMap.put("chr14_GL000194v1_random", 191469);
            contigLengthMap.put("chr14_KI270723v1_random", 38115);
            contigLengthMap.put("chr14_KI270724v1_random", 39555);
            contigLengthMap.put("chr14_KI270725v1_random", 172810);
            contigLengthMap.put("chr14_KI270726v1_random", 43739);
            contigLengthMap.put("chr15_KI270727v1_random", 448248);
            contigLengthMap.put("chr16_KI270728v1_random", 1872759);
            contigLengthMap.put("chr17_GL000205v2_random", 185591);
            contigLengthMap.put("chr17_KI270729v1_random", 280839);
            contigLengthMap.put("chr17_KI270730v1_random", 112551);
            contigLengthMap.put("chr22_KI270731v1_random", 150754);
            contigLengthMap.put("chr22_KI270732v1_random", 41543);
            contigLengthMap.put("chr22_KI270733v1_random", 179772);
            contigLengthMap.put("chr22_KI270734v1_random", 165050);
            contigLengthMap.put("chr22_KI270735v1_random", 42811);
            contigLengthMap.put("chr22_KI270736v1_random", 181920);
            contigLengthMap.put("chr22_KI270737v1_random", 103838);
            contigLengthMap.put("chr22_KI270738v1_random", 99375);
            contigLengthMap.put("chr22_KI270739v1_random", 73985);
            contigLengthMap.put("chrY_KI270740v1_random", 37240);
            contigLengthMap.put("chrUn_KI270302v1", 2274);
            contigLengthMap.put("chrUn_KI270304v1", 2165);
            contigLengthMap.put("chrUn_KI270303v1", 1942);
            contigLengthMap.put("chrUn_KI270305v1", 1472);
            contigLengthMap.put("chrUn_KI270322v1", 21476);
            contigLengthMap.put("chrUn_KI270320v1", 4416);
            contigLengthMap.put("chrUn_KI270310v1", 1201);
            contigLengthMap.put("chrUn_KI270316v1", 1444);
            contigLengthMap.put("chrUn_KI270315v1", 2276);
            contigLengthMap.put("chrUn_KI270312v1", 998);
            contigLengthMap.put("chrUn_KI270311v1", 12399);
            contigLengthMap.put("chrUn_KI270317v1", 37690);
            contigLengthMap.put("chrUn_KI270412v1", 1179);
            contigLengthMap.put("chrUn_KI270411v1", 2646);
            contigLengthMap.put("chrUn_KI270414v1", 2489);
            contigLengthMap.put("chrUn_KI270419v1", 1029);
            contigLengthMap.put("chrUn_KI270418v1", 2145);
            contigLengthMap.put("chrUn_KI270420v1", 2321);
            contigLengthMap.put("chrUn_KI270424v1", 2140);
            contigLengthMap.put("chrUn_KI270417v1", 2043);
            contigLengthMap.put("chrUn_KI270422v1", 1445);
            contigLengthMap.put("chrUn_KI270423v1", 981);
            contigLengthMap.put("chrUn_KI270425v1", 1884);
            contigLengthMap.put("chrUn_KI270429v1", 1361);
            contigLengthMap.put("chrUn_KI270442v1", 392061);
            contigLengthMap.put("chrUn_KI270466v1", 1233);
            contigLengthMap.put("chrUn_KI270465v1", 1774);
            contigLengthMap.put("chrUn_KI270467v1", 3920);
            contigLengthMap.put("chrUn_KI270435v1", 92983);
            contigLengthMap.put("chrUn_KI270438v1", 112505);
            contigLengthMap.put("chrUn_KI270468v1", 4055);
            contigLengthMap.put("chrUn_KI270510v1", 2415);
            contigLengthMap.put("chrUn_KI270509v1", 2318);
            contigLengthMap.put("chrUn_KI270518v1", 2186);
            contigLengthMap.put("chrUn_KI270508v1", 1951);
            contigLengthMap.put("chrUn_KI270516v1", 1300);
            contigLengthMap.put("chrUn_KI270512v1", 22689);
            contigLengthMap.put("chrUn_KI270519v1", 138126);
            contigLengthMap.put("chrUn_KI270522v1", 5674);
            contigLengthMap.put("chrUn_KI270511v1", 8127);
            contigLengthMap.put("chrUn_KI270515v1", 6361);
            contigLengthMap.put("chrUn_KI270507v1", 5353);
            contigLengthMap.put("chrUn_KI270517v1", 3253);
            contigLengthMap.put("chrUn_KI270529v1", 1899);
            contigLengthMap.put("chrUn_KI270528v1", 2983);
            contigLengthMap.put("chrUn_KI270530v1", 2168);
            contigLengthMap.put("chrUn_KI270539v1", 993);
            contigLengthMap.put("chrUn_KI270538v1", 91309);
            contigLengthMap.put("chrUn_KI270544v1", 1202);
            contigLengthMap.put("chrUn_KI270548v1", 1599);
            contigLengthMap.put("chrUn_KI270583v1", 1400);
            contigLengthMap.put("chrUn_KI270587v1", 2969);
            contigLengthMap.put("chrUn_KI270580v1", 1553);
            contigLengthMap.put("chrUn_KI270581v1", 7046);
            contigLengthMap.put("chrUn_KI270579v1", 31033);
            contigLengthMap.put("chrUn_KI270589v1", 44474);
            contigLengthMap.put("chrUn_KI270590v1", 4685);
            contigLengthMap.put("chrUn_KI270584v1", 4513);
            contigLengthMap.put("chrUn_KI270582v1", 6504);
            contigLengthMap.put("chrUn_KI270588v1", 6158);
            contigLengthMap.put("chrUn_KI270593v1", 3041);
            contigLengthMap.put("chrUn_KI270591v1", 5796);
            contigLengthMap.put("chrUn_KI270330v1", 1652);
            contigLengthMap.put("chrUn_KI270329v1", 1040);
            contigLengthMap.put("chrUn_KI270334v1", 1368);
            contigLengthMap.put("chrUn_KI270333v1", 2699);
            contigLengthMap.put("chrUn_KI270335v1", 1048);
            contigLengthMap.put("chrUn_KI270338v1", 1428);
            contigLengthMap.put("chrUn_KI270340v1", 1428);
            contigLengthMap.put("chrUn_KI270336v1", 1026);
            contigLengthMap.put("chrUn_KI270337v1", 1121);
            contigLengthMap.put("chrUn_KI270363v1", 1803);
            contigLengthMap.put("chrUn_KI270364v1", 2855);
            contigLengthMap.put("chrUn_KI270362v1", 3530);
            contigLengthMap.put("chrUn_KI270366v1", 8320);
            contigLengthMap.put("chrUn_KI270378v1", 1048);
            contigLengthMap.put("chrUn_KI270379v1", 1045);
            contigLengthMap.put("chrUn_KI270389v1", 1298);
            contigLengthMap.put("chrUn_KI270390v1", 2387);
            contigLengthMap.put("chrUn_KI270387v1", 1537);
            contigLengthMap.put("chrUn_KI270395v1", 1143);
            contigLengthMap.put("chrUn_KI270396v1", 1880);
            contigLengthMap.put("chrUn_KI270388v1", 1216);
            contigLengthMap.put("chrUn_KI270394v1", 970);
            contigLengthMap.put("chrUn_KI270386v1", 1788);
            contigLengthMap.put("chrUn_KI270391v1", 1484);
            contigLengthMap.put("chrUn_KI270383v1", 1750);
            contigLengthMap.put("chrUn_KI270393v1", 1308);
            contigLengthMap.put("chrUn_KI270384v1", 1658);
            contigLengthMap.put("chrUn_KI270392v1", 971);
            contigLengthMap.put("chrUn_KI270381v1", 1930);
            contigLengthMap.put("chrUn_KI270385v1", 990);
            contigLengthMap.put("chrUn_KI270382v1", 4215);
            contigLengthMap.put("chrUn_KI270376v1", 1136);
            contigLengthMap.put("chrUn_KI270374v1", 2656);
            contigLengthMap.put("chrUn_KI270372v1", 1650);
            contigLengthMap.put("chrUn_KI270373v1", 1451);
            contigLengthMap.put("chrUn_KI270375v1", 2378);
            contigLengthMap.put("chrUn_KI270371v1", 2805);
            contigLengthMap.put("chrUn_KI270448v1", 7992);
            contigLengthMap.put("chrUn_KI270521v1", 7642);
            contigLengthMap.put("chrUn_GL000195v1", 182896);
            contigLengthMap.put("chrUn_GL000219v1", 179198);
            contigLengthMap.put("chrUn_GL000220v1", 161802);
            contigLengthMap.put("chrUn_GL000224v1", 179693);
            contigLengthMap.put("chrUn_KI270741v1", 157432);
            contigLengthMap.put("chrUn_GL000226v1", 15008);
            contigLengthMap.put("chrUn_GL000213v1", 164239);
            contigLengthMap.put("chrUn_KI270743v1", 210658);
            contigLengthMap.put("chrUn_KI270744v1", 168472);
            contigLengthMap.put("chrUn_KI270745v1", 41891);
            contigLengthMap.put("chrUn_KI270746v1", 66486);
            contigLengthMap.put("chrUn_KI270747v1", 198735);
            contigLengthMap.put("chrUn_KI270748v1", 93321);
            contigLengthMap.put("chrUn_KI270749v1", 158759);
            contigLengthMap.put("chrUn_KI270750v1", 148850);
            contigLengthMap.put("chrUn_KI270751v1", 150742);
            contigLengthMap.put("chrUn_KI270752v1", 27745);
            contigLengthMap.put("chrUn_KI270753v1", 62944);
            contigLengthMap.put("chrUn_KI270754v1", 40191);
            contigLengthMap.put("chrUn_KI270755v1", 36723);
            contigLengthMap.put("chrUn_KI270756v1", 79590);
            contigLengthMap.put("chrUn_KI270757v1", 71251);
            contigLengthMap.put("chrUn_GL000214v1", 137718);
            contigLengthMap.put("chrUn_KI270742v1", 186739);
            contigLengthMap.put("chrUn_GL000216v2", 176608);
            contigLengthMap.put("chrUn_GL000218v1", 161147);
            contigLengthMap.put("chrEBV", 171823);
        }

        /**
         * 加入输出合并后VCF文件的Header注释行中的contig及其长度
         *
         * @param contigName 设置的contig名称
         * @param length     设置的contig长度
         */
        public static void putContigLength(String contigName, int length) {
            contigLengthMap.put(contigName, length);
        }

        /**
         * 删除输出合并后VCF文件的Header注释行中的contig
         *
         * @param contigName 删除的contig名称
         */
        public static void clearContig(String contigName) {
            contigLengthMap.remove(contigName);
        }

        /**
         * 生成输出合并后VCF文件的Header注释行中的contig
         *
         * @return 返回多行Header注释行中的contig字符串
         */
        public static Bytes buildHeader() {
            ByteStream cache = new ByteStream();
            int size = contigLengthMap.size();
            for (int i = 0; i < size; i++) {
                // "##contig=<ID=chrUn_KI270384v1,length=1658>\n" +
                cache.write(PREFIX_CONTIG);
                cache.write(ASCIIUtility.toASCII(contigLengthMap.keyOfIndex(i), Constant.CHAR_SET));
                cache.write(PREFIX_LENGTH);
                cache.write(ASCIIUtility.toASCII(contigLengthMap.getByIndex(i)));
                cache.write(END);
            }
            return cache.asBytes();
        }

        public static void writeContigTo(ByteStream cache) {
            cache.clear();
            int size = contigLengthMap.size();
            for (int i = 0; i < size; i++) {
                // "##contig=<ID=chrUn_KI270384v1,length=1658>\n" +
                cache.write(PREFIX_CONTIG);
                cache.write(ASCIIUtility.toASCII(contigLengthMap.keyOfIndex(i), Constant.CHAR_SET));
                cache.write(PREFIX_LENGTH);
                cache.write(ASCIIUtility.toASCII(contigLengthMap.getByIndex(i)));
                cache.write(END);
            }
        }
    }
}
