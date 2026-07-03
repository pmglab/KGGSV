package edu.sysu.pmglab.annotation;

import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.progressbar.ProgressBar;
import gnu.trove.set.TIntSet;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import java.util.Arrays;
import java.util.HashSet;
import java.util.Locale;
import java.util.Map;
import java.util.Set;


public class Transcript extends SeqSegment {

    private static final int CODON_LENGTH = 3;
    private static final char UNKNOWN_AMINO_ACID = '?';
    private static final char STOP_CODON = '*';
    private static final char START_CODON_MET = 'M';

    private final Logger logger = LoggerFactory.getLogger("Reference Transcript Gene Feature");
    private final Set<Character> seqSet = new HashSet<Character>() {
        {
            add('A');
            add('T');
            add('G');
            add('C');
            add('a');
            add('t');
            add('g');
            add('c');
        }
    };
    //Note: The end boundary of each exon is not included in refGene database
    public DList<SeqSegment> exons;
    public int codingStart;
    //probably codingEnd is exclusive
    public int codingEnd;
    public IntIntervalTree<GeneSubRegion> exonIntronUDStreamTree = null;
    boolean noCodingExon = true;
    short exonNum = 0;
    int codingStartRelativeSiteInSequence = -1;
    int codingStartSiteExonID = 0;
    int codingEndSiteExonID = 0;
    DList<Integer> intronLength = DList.init();
    String uniprotID = null;
    String geneSymb = null;
    int geneSymbIndex = -1;
    int geneIDIndex = -1;
    String geneID;
    int[] delSites;
    int[] insSites;
    String delSeq;
    String insSeq;
    boolean multipleMapping = false;
    int codingStartR;
    int codingEndR;
    private char strand = '0';
    private String refID;
    private int refIDIndex;
    private String mRnaSequence;

    public Transcript(String refID, int start, int end) {
        super(start, end);
        this.refID = refID;
        this.exons = DList.init();
    }

    public Transcript(String refID, int start, int end, int codingStart, int codingEnd) {
        super(start, end);

        this.refID = refID;
        this.codingStart = codingStart;
        this.codingEnd = codingEnd;
        this.exons = DList.init();
        if (codingStart != codingEnd) {
            noCodingExon = false;
        }
    }

    public Transcript(String refID, int refIDIndex, char strand, int start, int end, int codingStart, int codingEnd, DList<SeqSegment> exons) {
        super(start, end);
        this.refID = refID;
        this.refIDIndex = refIDIndex;
        this.codingStart = codingStart;
        this.codingEnd = codingEnd;

        if (codingStart != codingEnd) {
            noCodingExon = false;
        }
        this.exons = exons;
        this.strand = strand;
        exonNum = (short) exons.size();
        if (codingStart != codingEnd) {
            //it is true by default
            noCodingExon = false;
        }
    }

    public String getDelSeq() {
        return delSeq;
    }

    public void setDelSeq(String delSeq) {
        this.delSeq = delSeq;
    }

    public String getInsSeq() {
        return insSeq;
    }

    public void setInsSeq(String insSeq) {
        this.insSeq = insSeq;
    }

    public boolean isMultipleMapping() {
        return multipleMapping;
    }

    public void setMultipleMapping(boolean multipleMapping) {
        this.multipleMapping = multipleMapping;
    }

    public String getGeneSymb() {
        return geneSymb;
    }

    public void setGeneSymb(String geneSymb) {
        this.geneSymb = geneSymb;
    }

    public int[] getDelSites() {
        return delSites;
    }

    public void setDelSites(int[] delSites) {
        this.delSites = delSites;
    }

    public int[] getInsSites() {
        return insSites;
    }

    public void setInsSites(int[] insSites) {
        this.insSites = insSites;
    }

    public int getExonNum() {
        return exonNum;
    }

    public void setExonNum(short exonNum) {
        this.exonNum = exonNum;
    }

    public DList<SeqSegment> getExons() {
        return exons;
    }

    public void setExons(DList<SeqSegment> exons) {
        this.exons = exons;
    }

    public void setGeneSymbIndex(int geneSymbIndex) {
        this.geneSymbIndex = geneSymbIndex;
    }

    public void setGeneIDIndex(int geneIDIndex) {
        this.geneIDIndex = geneIDIndex;
    }

    public void setGeneID(String geneID) {
        this.geneID = geneID;
    }

    public void setUniprotID(String uniprotID) {
        this.uniprotID = uniprotID;
    }

    public int getCodingEnd() {
        return codingEnd;
    }

    public int getCodingStart() {
        return codingStart;
    }

    public void setmRnaSequenceStart(int mRnaSequenceStart) {
    }

    public void setmRnaSequence(String mRnaSequence) {
        this.mRnaSequence = mRnaSequence;
    }

    /**
     * 计算由于删除位点导致的相对编码位置偏移
     *
     * @param relativeCodingStartPosIncDNA 相对编码起始位置
     * @return 偏移量
     */
    private int calculateShiftBpDel(int relativeCodingStartPosIncDNA) {
        if (delSites == null) {
            return 0;
        }
        int shift = Arrays.binarySearch(delSites, relativeCodingStartPosIncDNA + codingStartRelativeSiteInSequence);
        return shift < 0 ? -shift - 1 : shift;
    }

    /**
     * 计算由于插入位点导致的相对编码位置偏移
     *
     * @param relativeCodingStartPosIncDNA 相对编码起始位置
     * @return 偏移量
     */
    private int calculateShiftBpIns(int relativeCodingStartPosIncDNA) {
        if (insSites == null) {
            return 0;
        }
        int shift = Arrays.binarySearch(insSites, relativeCodingStartPosIncDNA + codingStartRelativeSiteInSequence);
        return shift < 0 ? -shift - 1 : shift;
    }

    /**
     * 计算并应用删除和插入位点的偏移
     *
     * @param relativeCodingStartPosIncDNA 相对编码起始位置（会被修改）
     * @return 调整后的位置
     */
    private int adjustPositionForIndels(int relativeCodingStartPosIncDNA) {
        relativeCodingStartPosIncDNA += calculateShiftBpDel(relativeCodingStartPosIncDNA);
        relativeCodingStartPosIncDNA -= calculateShiftBpIns(relativeCodingStartPosIncDNA);
        return relativeCodingStartPosIncDNA;
    }

    /**
     * 标准化密码子索引（确保在 0-2 范围内）
     *
     * @param incodonIndex 密码子索引
     * @return 标准化后的索引
     */
    private int normalizeCodonIndex(int incodonIndex) {
        while (incodonIndex < 0) {
            incodonIndex += CODON_LENGTH;
        }
        return incodonIndex;
    }

    /**
     * 从 CodonTable 获取氨基酸，如果不存在返回未知字符
     *
     * @param codon    密码子
     * @param codonMap CodonTable 映射
     * @return 氨基酸字符
     */
    private Character getAminoAcid(String codon, java.util.Map<String, Character> codonMap) {
        Character aa = codonMap.get(codon);
        return aa != null ? aa : UNKNOWN_AMINO_ACID;
    }

    public String getRefID() {
        return refID;
    }

    public void setRefID(String refID) {
        this.refID = refID;
    }

    public char getStrand() {
        return strand;
    }

    public void setStrand(char strand) {
        this.strand = strand;
    }

    public void addExon(SeqSegment exon) {
        exons.add(exon);
        exonNum++;
    }

    public void generateIntervalTree(int upstreamExt, int downstreamExt) throws Exception {
        if (exons == null || exons.isEmpty()) {
            return;
        }
        int accumIntronLen = 0;
        GeneSubRegion fr1;
        GeneSubRegion fr2;

        int relativeCodingStartPos = 0, relativeExonStartPos = 0;
        exonIntronUDStreamTree = new IntIntervalTree<>();
        switch (strand) {

            case '+': {
                SeqSegment exon = exons.get(0);
                //assume the boundary is not inclusive
                if (codingStart >= exon.start && codingStart <= exon.end) {
                    codingStartRelativeSiteInSequence = codingStart - exon.start;
                    codingStartSiteExonID = 0;
                }
                if (codingEnd >= exon.start && codingEnd <= exon.end) {
                    codingEndSiteExonID = 0;
                }
                accumIntronLen = 0;
                for (int i = 1; i < exonNum; i++) {
                    exon = exons.get(i);
                    //assume the boundary is not inclusive
                    intronLength.add(exons.get(i).start - exons.get(i - 1).end);
                    accumIntronLen += intronLength.get(i - 1);
                    if (codingStart >= exon.start && codingStart <= exon.end) {
                        codingStartRelativeSiteInSequence = codingStart - exons.get(0).start - accumIntronLen;
                        codingStartSiteExonID = i;
                    }
                    if (codingEnd >= exon.start && codingEnd <= exon.end) {
                        codingEndSiteExonID = i;
                    }
                }       //generate region trees
                //https://qinqianshan.com/biology/bioknowledge/one-based-and-zero-based/
                //0-start, half-open (0-based)	1-start, fully-closed (1-based)
                //Note: all start coordinates in UCSC database are 0-based, not 1-based.
                //Ensembl uses 1-based coordinate system UCSC uses 0-based coordinate system
                //However the VCF is usually 1-based, So i convert ucsc refgene  into 1-based ONLY in the tree
                //System.out.println(refID);
                boolean toPrint = false;
                //Strangely, the first position of the left side of an exon region from the UCSC refGene
                //cannot be included into the true exon region. Otherwise, many splicing variants would be mappped into exon regions.
                //the first position of the right side of an exon region
                int base = 1;
                for (int i = 0; i < exonNum; i++) {
                    //0: upstream; 1: exon; 2; intron; 3: downstream
                    fr1 = new GeneSubRegion((byte) 1, (short) (i + 1), exons.get(i).start + base, exons.get(i).end);
                    if (toPrint) {
                        System.out.println(fr1.toString());
                    }
                    exonIntronUDStreamTree.add(fr1.start, fr1.end, fr1);
                    fr1.setRelativeExonStartPos(relativeExonStartPos);
                    relativeExonStartPos += (fr1.end - fr1.start + 1);
                }


                DList<GeneSubRegion> locatedRegions = exonIntronUDStreamTree.getContains(codingStart);
                if (!locatedRegions.isEmpty()) {
                    codingStartSiteExonID = locatedRegions.get(0).index - 1;
                }
                locatedRegions = exonIntronUDStreamTree.getContains(codingEnd);
                if (!locatedRegions.isEmpty()) {
                    codingEndSiteExonID = locatedRegions.get(0).index - 1;
                }
                if (codingStartSiteExonID >= 0) {
                    for (int i = 0; i < exonNum; i++) {
                        locatedRegions = exonIntronUDStreamTree.getContains(exons.get(i).start + base, exons.get(i).end);
                        if (locatedRegions.size() > 1) {
                            logger.error("Duplicated exon [" + (exons.get(i).start) + "," + (exons.get(i).end - base) + " in " + refID);
                        }
                        fr1 = locatedRegions.get(0);
                        relativeCodingStartPos = 0;
                        if (i < codingStartSiteExonID) {
                            //consider the relative site to the coding site from the left side
                            for (int j = i; j < codingStartSiteExonID; j++) {
                                relativeCodingStartPos += (exons.get(j).end - exons.get(j).start);
                            }
                            relativeCodingStartPos += (codingStart - exons.get(codingStartSiteExonID).start);
                            relativeCodingStartPos = -relativeCodingStartPos;
                        } else {
                            for (int j = codingStartSiteExonID; j < i; j++) {
                                relativeCodingStartPos += (exons.get(j).end - exons.get(j).start);
                            }
                            relativeCodingStartPos -= (codingStart - exons.get(codingStartSiteExonID).start);
                        }
                        fr1.setRelativeCodingStartPos(relativeCodingStartPos);
                    }
                }       // add intron regions
                for (int i = 1; i < exonNum; i++) {
                    //assum the exon boundaries are inclusive
                    //0: upstream; 1: exon; 2; intron; 3: downstream
                    fr1 = new GeneSubRegion((byte) 2, (short) i, exons.get(i - 1).end + base, exons.get(i).start);
                    if (toPrint) {
                        System.out.println(fr1.toString());
                    }
                    if (fr1.start > fr1.end) {
                        //this could be error in the refseq genes
                        continue;
                    }
                    exonIntronUDStreamTree.add(fr1.start, fr1.end, fr1);
                }

                // add relative positions to introns
                for (int i = 1; i < exonNum; i++) {
                    //introns
                    locatedRegions = exonIntronUDStreamTree.getContains(exons.get(i - 1).end + base, exons.get(i).start);
                    if (locatedRegions.size() > 1) {
                        logger.error("Duplicated inton [" + (exons.get(i - 1).end) + "," + (exons.get(i).start - base) + " in " + refID);
                    }
                    if (locatedRegions.isEmpty()) {
                        continue;
                    }
                    fr1 = locatedRegions.get(0);
                    //exons
                    locatedRegions = exonIntronUDStreamTree.getContains(exons.get(i).start + base, exons.get(i).end);
                    fr2 = locatedRegions.get(0);

                    fr1.setRelativeCodingStartPos(fr2.relativeCodingStartPos);
                    fr1.setRelativeExonStartPos(fr2.relativeExonStartPos);
                }
                locatedRegions = exonIntronUDStreamTree.getContains(exons.get(0).start + base, exons.get(0).end);
                fr2 = locatedRegions.get(0);
                //0: upstream; 1: exon; 2; intron; 3: downstream
                fr1 = new GeneSubRegion((byte) 0, (short) -1, exons.get(0).start - upstreamExt, exons.get(0).start);
                exonIntronUDStreamTree.add(fr1.start, fr1.end, fr1);

                fr1.setRelativeCodingStartPos(fr2.relativeCodingStartPos);
                fr1.setRelativeExonStartPos(0);
                locatedRegions = exonIntronUDStreamTree.getContains(exons.get(exons.size() - 1).start + base, exons.get(exons.size() - 1).end);
                fr2 = locatedRegions.get(0);
                //0: upstream; 1: exon; 2; intron; 3: downstream
                fr1 = new GeneSubRegion((byte) 3, (short) -1, exons.get(exons.size() - 1).end + base, exons.get(exons.size() - 1).end + base + downstreamExt);
                exonIntronUDStreamTree.add(fr1.start, fr1.end, fr1);

                //fr1.setRelativeCodingStartPos(fr3.relativeCodingStartPos + fr2.end - fr2.start+1);
                fr1.setRelativeExonStartPos(fr2.relativeExonStartPos + fr2.end - fr2.start);
                break;
            }
            case '-': {
                SeqSegment exon = exons.get(exonNum - 1);
                //assume the boundary is not inclusive
                if (codingEnd >= exon.start && codingEnd <= exon.end) {
                    codingStartRelativeSiteInSequence = exon.end - codingEnd;
                    codingStartSiteExonID = exonNum - 1;
                }       //codingStart and codingEnd are defined by the orginal RefGene file
                if (codingStart >= exon.start && codingStart <= exon.end) {
                    codingEndSiteExonID = exonNum - 1;
                }
                accumIntronLen = 0;
                for (int i = exonNum - 2; i >= 0; i--) {
                    exon = exons.get(i);
                    //assume the boundary is not inclusive
                    accumIntronLen += (exons.get(i + 1).start - exons.get(i).end);
                    if (codingEnd >= exon.start && codingEnd <= exon.end) {
                        codingStartRelativeSiteInSequence = exons.get(exonNum - 1).end - codingEnd - accumIntronLen;
                        codingStartSiteExonID = i;
                    }
                    if (codingStart >= exon.start && codingStart <= exon.end) {
                        codingEndSiteExonID = i;
                    }
                }
                for (int i = 1; i < exonNum; i++) {
                    intronLength.add(exons.get(i).start - exons.get(i - 1).end);
                }
                //intronLength.reverse();
                //in the database the starting and ending are
                codingStartR = codingEnd;
                codingEndR = codingStart;
                //generate region trees
                relativeCodingStartPos = 0;
                relativeExonStartPos = 0;
                int base = 1;
                boolean toPrint = false;
                for (int i = exonNum - 1; i >= 0; i--) {
                    //0: upstream; 1: exon; 2; intron; 3: downstream
                    //fr1 = new edu.sysu.edu.sysu.pmglab.annotation.GeneSubRegion(1, i + 1, exons.get(i).start + base, exons.get(i).end);
                    fr1 = new GeneSubRegion((byte) 1, (short) (exonNum - i), exons.get(i).start + base, exons.get(i).end);
                    if (toPrint) {
                        System.out.println(fr1.toString());
                    }
                    exonIntronUDStreamTree.add(fr1.start, fr1.end, fr1);
                    fr1.setRelativeExonStartPos(relativeExonStartPos);
                    relativeExonStartPos += (fr1.end - fr1.start + 1);
                }

                DList<GeneSubRegion> locatedRegions = exonIntronUDStreamTree.getContains(codingStartR);
                if (!locatedRegions.isEmpty()) {
                    //codingStartSiteExonID = locatedRegions.get(0).index - 1;

                    //because  codingStartSiteExonID will be always used with original exons, so it converted back according to the original exons indexes
                    codingStartSiteExonID = exonNum - locatedRegions.get(0).index;
                }
                locatedRegions = exonIntronUDStreamTree.getContains(codingEndR);
                if (!locatedRegions.isEmpty()) {
                    //codingEndSiteExonID = locatedRegions.get(0).index - 1;

                    //because  codingStartSiteExonID will be always used with original exons, so it converted back according to the original exons indexes
                    codingEndSiteExonID = exonNum - locatedRegions.get(0).index;
                }
                if (codingStartSiteExonID >= 0) {
                    for (int i = exonNum - 1; i >= 0; i--) {
                        locatedRegions = exonIntronUDStreamTree.getContains(exons.get(i).start + base, exons.get(i).end);
                        if (locatedRegions.size() > 1) {
                            logger.error("Duplicated exon [" + (exons.get(i).start) + "," + (exons.get(i).end - base) + " in " + refID);
                        }
                        fr1 = locatedRegions.get(0);
                        relativeCodingStartPos = 0;
                        if (i > codingStartSiteExonID) {
                            //consider the relative site to the coding site from the right side
                            for (int j = exonNum - 1; j > i; j--) {
                                relativeCodingStartPos += (exons.get(j).end - exons.get(j).start);
                            }
                            relativeCodingStartPos += (exons.get(codingStartSiteExonID).end - codingStartR);
                            relativeCodingStartPos = -relativeCodingStartPos;
                        } else {
                            for (int j = i + 1; j <= codingStartSiteExonID; j++) {
                                relativeCodingStartPos += (exons.get(j).end - exons.get(j).start);
                            }
                            relativeCodingStartPos -= (exons.get(codingStartSiteExonID).end - codingStartR);
                        }
                        fr1.setRelativeCodingStartPos(relativeCodingStartPos);
                    }
                }       // add intron regions
                for (int i = exonNum - 1; i > 0; i--) {
                    //assum the exon boundaries are inclusive
                    //0: upstream; 1: exon; 2; intron; 3: downstream
                    //fr1 = new edu.sysu.edu.sysu.pmglab.annotation.GeneSubRegion(2, i + 1, exons.get(i - 1).end + base, exons.get(i).start);
                    fr1 = new GeneSubRegion((byte) 2, (short) (exonNum - i), exons.get(i - 1).end + base, exons.get(i).start);
                    if (toPrint) {
                        System.out.println(fr1.toString());
                    }
                    if (fr1.start > fr1.end) {
                        //this could be error in the refseq genes
                        continue;
                    }
                    exonIntronUDStreamTree.add(fr1.start, fr1.end, fr1);
                }

                // add relative positions to introns
                for (int i = exonNum - 1; i > 0; i--) {
                    //introns
                    locatedRegions = exonIntronUDStreamTree.getContains(exons.get(i - 1).end + base, exons.get(i).start);
                    if (locatedRegions.size() > 1) {
                        logger.error("Duplicated inton [" + (exons.get(i - 1).end) + "," + (exons.get(i).start - base) + " in " + refID);
                    }
                    if (locatedRegions.isEmpty()) {
                        continue;
                    }
                    fr1 = locatedRegions.get(0);
                    //exons
                    locatedRegions = exonIntronUDStreamTree.getContains(exons.get(i - 1).start + base, exons.get(i - 1).end);
                    fr2 = locatedRegions.get(0);

                    fr1.setRelativeCodingStartPos(fr2.relativeCodingStartPos);
                    fr1.setRelativeExonStartPos(fr2.relativeExonStartPos);
                }
                locatedRegions = exonIntronUDStreamTree.getContains(exons.get(exons.size() - 1).start + base, exons.get(exons.size() - 1).end);
                fr2 = locatedRegions.get(0);
                //0: upstream; 1: exon; 2; intron; 3: downstream
                fr1 = new GeneSubRegion((byte) 0, (short) -1, exons.get(exons.size() - 1).end + base, exons.get(exons.size() - 1).end + base + upstreamExt);
                exonIntronUDStreamTree.add(fr1.start, fr1.end, fr1);

                //fr1.setRelativeCodingStartPos(fr3.relativeCodingStartPos + fr2.end - fr2.start+1);
                fr1.setRelativeExonStartPos(fr2.relativeExonStartPos + fr2.end - fr2.start);
                locatedRegions = exonIntronUDStreamTree.getContains(exons.get(0).start + base, exons.get(0).end);
                fr2 = locatedRegions.get(0);
                //0: upstream; 1: exon; 2; intron; 3: downstream
                fr1 = new GeneSubRegion((byte) 3, (short) -1, exons.get(0).start - downstreamExt, exons.get(0).start);
                exonIntronUDStreamTree.add(fr1.start, fr1.end, fr1);

                fr1.setRelativeCodingStartPos(fr2.relativeCodingStartPos);
                fr1.setRelativeExonStartPos(0);
                break;
            }
            default:
                throw new Exception("Unknown strand at " + refID + "; and cannot make AccuExonLength!");
        }

        /*
         if(this.refID.equals("NM_001128929")){
         int sss=0;
         }
         */
        //We only need adjust for gaps after the codingStartRelativeSiteInSequence
        //Note the sequences in the kggsnv file are cDNA sequence from 5' to 3'. So we ingnore the direction here
//        delSites=null;//***********************************
        if (delSites != null) {
            DList<Integer> effectiveSites = DList.init();
            StringBuilder effectiveBase = new StringBuilder();
            for (int i = 0; i < delSites.length; i++) {
                if (delSites[i] > codingStartRelativeSiteInSequence) {
                    effectiveSites.add(delSites[i]);
                    effectiveBase.append(delSeq.charAt(i));
                }
            }
            if (effectiveSites.isEmpty()) {
                delSites = null;
                delSeq = null;
            } else if (delSites.length != effectiveSites.size()) {
                delSites = new int[effectiveSites.size()];
                for (int i = 0; i < delSites.length; i++) {
                    delSites[i] = effectiveSites.get(i);
                }
                delSeq = effectiveBase.toString();
            }
        }

        //  insSites=null;//**************************************************
        if (insSites != null) {
            DList<Integer> effectiveSites = DList.init();
            StringBuilder effectiveBase = new StringBuilder();
            for (int i = 0; i < insSites.length; i++) {
                if (strand == '+') {
                    //it is very confusing whether to incoude the deletion at tail
                    if (insSites[i] > codingStartRelativeSiteInSequence) {
                        effectiveSites.add(insSites[i]);
                        effectiveBase.append(insSeq.charAt(i));
                    }
                } else if (insSites[i] > codingStartRelativeSiteInSequence) {
                    effectiveSites.add(insSites[i]);
                    effectiveBase.append(insSeq.charAt(i));
                }
            }
            if (effectiveSites.isEmpty()) {
                insSites = null;
                insSeq = null;
            } else if (insSites.length != effectiveSites.size()) {
                insSites = new int[effectiveSites.size()];
                for (int i = 0; i < insSites.length; i++) {
                    insSites[i] = effectiveSites.get(i);
                }

                insSeq = effectiveBase.toString();
            }
        }

    }


    private String getReverseComplementalSquences(String str1) {
        if (str1 == null || (str1.length() == 0)) {
            return null;
        }
        int len = str1.length();
        StringBuilder complement = new StringBuilder();
        complement.setLength(len);
        len--;
        for (int i = len; i >= 0; i--) {
            switch (str1.charAt(i)) {
                case 'A':
                    complement.setCharAt(len - i, 'T');
                    break;
                case 'T':
                    complement.setCharAt(len - i, 'A');
                    break;
                case 'G':
                    complement.setCharAt(len - i, 'C');
                    break;
                case 'C':
                    complement.setCharAt(len - i, 'G');
                    break;
                case 'R':
                    complement.setCharAt(len - i, 'Y');
                    break;
                case 'Y':
                    complement.setCharAt(len - i, 'R');
                    break;
                case '[':
                    complement.setCharAt(len - i, ']');
                    break;
                case ']':
                    complement.setCharAt(len - i, '[');
                    break;
                default:
                    complement.setCharAt(len - i, str1.charAt(i));
                    break;
            }
        }
        return complement.toString();
    }

    /*
     The possible values of the finding is summarized below:
     Value 	Default precedence 	Explanation
     0	1	2	3	4	5	6
     frameshift	nonframeshift	stoploss	stopgain	missense	synonymous	splicing
     7	8	9	10	11	12	13
     ncRNA	5UTR	3UTR	intronic	upstream	downstream	intergenic

     *
     */


    public DList<GeneFeature> findFeatureSV(String chr, Variant var, boolean isForwardStrandInput, int splicingDis,
                                            TIntSet selectedFeatureSet, boolean includeExonic, ProgressBar bar) {
        int oldStartPos = var.getPosition();


        String refOrg = var.alleleOfIndex(0).toString();

        //only use the values of alt alleles because it may be changed by other functions
        String[] altAlleles = new String[var.numOfAlleles() - 1];
        //only use the values of alt alleles because it may be changed by other functions
        for (int i = 0; i < altAlleles.length; i++) {
            altAlleles[i] = var.alleleOfIndex(i + 1).toString();
        }

        if (strand == '0') {
            //throw new Exception("Unknown strand at " + refID + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")"));
            logger.warn("Unknown strand at " + refID + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")"));
        }
        byte exonicFeatureID = VarGeneFeatureType.EXONIC.index;

        if (isForwardStrandInput) {
            if (strand == '-') {
                //assume the input allele are all in forward strand
                refOrg = getReverseComplementalSquences(refOrg);
                for (int i = 0; i < altAlleles.length; i++) {
                    altAlleles[i] = getReverseComplementalSquences(altAlleles[i]);
                }

            }
        }

        int count = 0;
        int startPos;
        byte[] errorCode = new byte[1];
        errorCode[0] = 0;
        int startAllele, endAllele;
        int index = 0;
        int exonIDStartPos;
        int delLen;
        String origAltAllele;
        DList<GeneFeature> gfList = DList.init();
        DList<GeneFeature> gfListTmp;
        GeneFeature gf;
        String ref;
        int extLen;
        DList<Integer> idsList = DList.init();
        for (String allele : altAlleles) {
            startPos = oldStartPos;
            startAllele = 0;
            ref = refOrg;
            int effectiveLen = ref.length();

            if (ref.length() > allele.length()) {
                // Deletion case
                int lengthDiff = ref.length() - allele.length();
                char[] result = new char[ref.length()];

                if (ref.startsWith(allele)) {
                    // Case: ref starts with allele
                    System.arraycopy(allele.toCharArray(), 0, result, 0, allele.length());
                    Arrays.fill(result, allele.length(), ref.length(), '-');
                    allele = new String(result);
                } else if (ref.endsWith(allele)) {
                    // Case: ref ends with allele
                    Arrays.fill(result, 0, lengthDiff, '-');
                    System.arraycopy(allele.toCharArray(), 0, result, lengthDiff, allele.length());
                    allele = new String(result);
                } else {
                    // logger.warn("Problematic format for allele names of variant at chr" + chr + ":" + oldStartPos + "-" + ref + "-" + allele);
                }
            } else if (ref.length() < allele.length()) {
                // Insertion case
                char[] result = allele.toCharArray();

                if (allele.startsWith(ref)) {
                    // Case: allele starts with ref
                    Arrays.fill(result, 0, ref.length(), '+');
                    allele = new String(result);
                } else if (allele.endsWith(ref)) {
                    // Case: allele ends with ref
                    Arrays.fill(result, allele.length() - ref.length(), allele.length(), '+');
                    allele = new String(result);
                } else {
                    // logger.warn("Problematic format for allele names of variant at chr" + chr + ":" + oldStartPos + "-" + ref + "-" + allele);
                }
            }


            if (ref.length() > 1 && ref.length() == allele.length() && (!allele.startsWith("-")) && (!allele.endsWith("-"))) {
//                    System.out.println(chr+":"+oldStartPos+":"+ref);
//On May 1, 2017, the alogrithm is modified to consider variants with multiple consecutive variants
//GGCGATGGGCTCCCCGCAGCGGAGAGAGACGCCAGAGCC CGCGATGGGCTCCCCGCAGCGGAGAGAGACGCCAGAGCC G--------------------------------------
                int length = ref.length();
                boolean isForwardStrand = (strand == '+');

// Determine startAllele where ref and allele diverge
                while (startAllele < length && ref.charAt(startAllele) == allele.charAt(startAllele)) {
                    startAllele++;
                    effectiveLen--;
                }

// Update start position
                startPos = isForwardStrand ? oldStartPos + startAllele : oldStartPos + (length - 1 - startAllele);

// Determine endAllele where ref and allele converge again
                endAllele = startAllele + 1;
                while (endAllele < length && ref.charAt(endAllele) != allele.charAt(endAllele)) {
                    endAllele++;
                }

// Update ref and allele substrings
                ref = ref.substring(startAllele, endAllele);
                allele = allele.substring(startAllele, endAllele);
// Reset startAllele
                startAllele = 0;
            }
            origAltAllele = allele;
            delLen = 0;
            if (allele.startsWith("-")) {
                //it must be reversed
                delLen = allele.lastIndexOf('-');
                origAltAllele = allele.substring(delLen + 1);
                delLen = allele.length() - origAltAllele.length();
                startPos = oldStartPos;
            } else if (allele.endsWith("-")) {
                delLen = allele.indexOf('-');
                origAltAllele = allele.substring(0, delLen);
                delLen = allele.length() - origAltAllele.length();
                startPos = oldStartPos;
            }

            extLen = 0;
            //it is an deletion
            if (ref.length() > origAltAllele.length()) {
                extLen = ref.length() - origAltAllele.length();
            }


            gfListTmp = findCrudeFeatureSV(startPos, startPos + extLen, splicingDis, ref, origAltAllele, selectedFeatureSet, includeExonic, null);
//            if(true){
//                return gfListTmp;
//            }
            if (gfListTmp == null || gfListTmp.isEmpty()) {
                continue;
            }

            if (gfListTmp.size() > 1) {
                int size = gfListTmp.size();
                idsList.clear();
                for (int i = 0; i < size; i++) {
                    GeneFeature gf0 = gfListTmp.get(i);
                    if (gf0.typeID == exonicFeatureID) {
                        idsList.add(i);
                    } else {
                        gfList.add(gf0);
                    }
                }

                //because the regions are not overlapped, it must be a deletion
                size = idsList.size();
                if (size > 0) {
                    GeneFeature gf0;
                    if (startPos < codingEnd && startPos + extLen >= codingEnd) {
                        gf0 = gfListTmp.get(idsList.get(size - 1));
                        // int relativeCodingStartPos = Integer.parseInt(gf0.infor.substring(gf0.infor.indexOf(':') + 1));

                        //note calculateAminoAcidDeletionAtRightTail has not finished yet and simple put is as unknonw
                        //gfList.add(gfEnd);
                        // System.out.println(oldStartPos);
                        calculateAminoAcidDeletionAtRightTail(gf0, ref, allele, delLen, startPos + extLen);

                    } else if (startPos < codingStart && startPos + extLen >= codingStart) {
                        gf0 = gfListTmp.get(idsList.get(0));
                        // int relativeCodingStartPos = Integer.parseInt(gf0.infor.substring(gf0.infor.indexOf(':') + 1));
                        calculateAminoAcidDeletionAtLeftTail(gf0, ref, allele, delLen, startPos);

                    } else {
                        int delCodingLen = 0;
                        for (int i = 0; i < size; i++) {
                            gf0 = gfListTmp.get(idsList.get(i));
                            delCodingLen += Math.abs(gf0.cutCodingLen);

                        }
                        gf0 = gfListTmp.get(idsList.get(0));
                        //int relativeCodingStartPos = Integer.parseInt(gf0.infor.substring(gf0.infor.indexOf(':') + 1));
                        calculateAminoAcidDeletion(gf0, ref, allele, delCodingLen);
                    }
                    gfList.add(gf0);
                }

            } else {
                gf = gfListTmp.get(0);
                if (gf == null) {
                    continue;
                }

                if (gf.typeID == exonicFeatureID) {
                    //int exonID = gf.exonID; //Integer.parseInt(gf.name.substring(0, gf.name.indexOf(':')));
                    //int relativeCodingStartPos = gf.relativeCodingStartPos;// Integer.parseInt(gf.name.substring(gf.name.indexOf(':') + 1));
                    int exonID = gf.subRegionID;
                    errorCode[0] = 0;
                    //System.out.println(relativeCodingStartPos);
                    if (allele.startsWith("+") || allele.endsWith("+")) {
                        calculateAminoAcidInsertion(gf, ref, allele);
                    } else if (allele.startsWith("-") || allele.endsWith("-")) {
                        calculateAminoAcidDeletion(gf, ref, allele, delLen);
                    } else {
                        if (effectiveLen > 1 && seqSet.contains(allele.charAt(startAllele))) {
                            calculateAminoAcidChangeMulti(gf, strand == '+', ref.substring(startAllele), allele.substring(startAllele), startPos, gf.pos2CondingEnd, errorCode);
                        } else {
                            calculateAminoAcidChange(gf, ref.charAt(startAllele), allele.charAt(startAllele), startPos, gf.pos2CondingEnd, errorCode);
                        }
                    }

                    String info;
                    if (errorCode[0] > 0) {
                        if (bar != null) bar.pause();
                        switch (errorCode[0]) {
                            case 1:
                                info = ("The RefmRNA " + refID + " has no sequence data for the variant at chr" + chr + ":" + oldStartPos);
                                logger.warn(info);
                                break;
                            case 2:
                                info = ("The RefmRNA " + refID + " has no sequence data for the variant at chr" + chr + ":" + oldStartPos);
                                logger.warn(info);
                                break;
                            case 3:
                                info = ("The reference allele " + ref + " of chr" + chr + ":" + oldStartPos + " in the sample data and database are not identical on " + refID + " of " + geneSymb);
                                //logger.warn( info);
                                break;
                            // logger.warn("The variant chr" + chr + ":" + oldStartPos + " is mapped against problematic codon on " + refID + " of " + geneSym);
                            case 4:
                                break;
                            default:
                                break;
                        }
                        if (bar != null) bar.resume();
                    }
//                    index = gf1.getName().lastIndexOf(':');
//                    if (index < 0) {
//                        gf1.setName(refID + ":" + gf1.getName() + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")") + ":exon" + exonID);
//                    } else {
//                        gf1.setName(refID + ":" + gf1.getName().substring(0, index) + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")") + ":exon" + exonID + ":" + gf1.getName().substring(index + 1));
//                    }
                    if (selectedFeatureSet.isEmpty()) {
                        gfList.add(gf);
                    } else if (selectedFeatureSet.contains(gf.typeID)) {
                        gfList.add(gf);
                    }
                    //ensure the format are consistent
                    gf.sequencePos = ":exon" + gf.subRegionID + gf.sequencePos;
                } else {
                    if (selectedFeatureSet.isEmpty()) {
                        gfList.add(gf);
                    } else if (selectedFeatureSet.contains(gf.typeID)) {
                        gfList.add(gf);
                    }
                }
            }
        }
        if (gfList.isEmpty()) {
            return null;
        }

        //if(true) return null;
        return gfList;

    }

    /**
     * @param explicitWholeTranscriptType 若为非 null 且为 {@link VarGeneFeatureType#DEL_ALL}/{@link VarGeneFeatureType#INV_ALL}/{@link VarGeneFeatureType#DUP_ALL}，
     *                                    则在 SV 完全覆盖转录本 span 时直接使用该类型，无需从 {@code ref}/{@code alt} 解析；
     *                                    为 {@code null} 时仍可根据符号等位基因等从 {@code ref}/{@code alt} 推断。
     */
    public DList<GeneFeature> findCrudeFeatureSV(int pos1, int pos2, int splicingDis, String ref, String alt, TIntSet selectedFeatureSet, boolean includeExonic,
                                                 Byte explicitWholeTranscriptType) {
        int relativeCodingStartPos = -1;
        int relativeExonPos;

        //Very important: In UCSC refGene regardless of strand the exon start site is not included . eg. for example in 93615298-93620445, the acual coding region should be 93615299-93620445
        //all coordinates are 1-based
        //note in the refgene database
        //the leftside boundaries of exon region are inclusive and rightside boundaries are exclusive
        //Since v0.8, we start to use the hgvs format to output the annotation http://www.hgvs.org/mutnomen/examplesDNA.html#sub
        DList<GeneFeature> geneFeatureList = DList.init();
        GeneFeature gf = null;
        int size, pos = 0;

        boolean cutDownstream;
        int cutLen = pos2 - pos1;
        if (cutLen < 0) {
            String info = ("Reversed positions at structure variant in getVarFeature " + pos1 + " of transcript " + this.refID);
            logger.error(info);
        } else if (cutLen > 0) {
            //the Del starts at the deleted position
            cutLen++;
        }

        int svSpanLow = Math.min(pos1, pos2);
        int svSpanHigh = Math.max(pos1, pos2);
        Byte wholeTranscriptSvType = explicitWholeTranscriptType != null
                && VarGeneFeatureType.isWholeTranscriptStructuralSv(explicitWholeTranscriptType)
                ? explicitWholeTranscriptType
                : resolveWholeTranscriptSvType(ref, alt);
        if (wholeTranscriptSvType != null
                && svSpanLow <= this.start
                && svSpanHigh >= this.end) {
            byte wt = wholeTranscriptSvType;
            String seqWhole = ":whole_transcript:" + VarGeneFeatureType.getFeatureName(wt);
            if (!".".equals(ref) || !".".equals(alt)) {
                seqWhole = seqWhole + ":" + ref + ">" + alt;
            }
            GeneFeature wholeGf = new GeneFeature(wt, (byte) -1, 0, 0, exonNum,
                    geneSymbIndex, geneIDIndex, refIDIndex,
                    seqWhole, (short) 0);
            boolean keepWhole = selectedFeatureSet.isEmpty()
                    || selectedFeatureSet.contains(wt)
                    || (includeExonic && !noCodingExon);
            if (keepWhole) {
                geneFeatureList.add(wholeGf);
            }
            return geneFeatureList;
        }

        try {
            // System.out.println(exonIntronUDStreamTree.toString());
            DList<GeneSubRegion> locatedRegions = exonIntronUDStreamTree.getOverlaps(pos1, pos2);
            size = locatedRegions.size();

            //because the intervals are not overlapped. multiple regions means the internal is overlapped with multiple regions
            int offSet1, offSet2;
            for (int i = 0; i < size; i++) {
                cutDownstream = true;
// Precompute shared variables
                GeneSubRegion region = locatedRegions.get(i);
                int regionStart = region.start;
                int regionEnd = region.end;
                int regionType = region.type;
                relativeCodingStartPos = region.relativeCodingStartPos;
                short regionIndex = region.index;

                if (pos1 >= regionStart && pos1 <= regionEnd) {
                    pos = pos1;
                } else if (pos2 >= regionStart && pos2 <= regionEnd) {
                    pos = pos2;
                    cutDownstream = false;
                } else {
                    // Fully covered gene feature
                    offSet1 = regionEnd - regionStart + 1;
                    switch (regionType) {
                        case 2: // Intron
                            StringBuilder sbIntron = new StringBuilder(":intron").append(regionIndex).append(":c.");
                            offSet2 = 0;

                            if (offSet1 < offSet2) {
                                if (relativeCodingStartPos < 0) {
                                    relativeCodingStartPos--;
                                }
                                sbIntron.append(relativeCodingStartPos).append('+').append(offSet1);
                            } else {
                                if (relativeCodingStartPos > 0) {
                                    relativeCodingStartPos++;
                                }
                                sbIntron.append(relativeCodingStartPos).append('-').append(offSet2);
                            }
                            sbIntron.append(ref).append(">").append(alt);
                            gf = new GeneFeature(VarGeneFeatureType.INTRONIC.index, (byte) -1, offSet1, offSet2, exonNum,
                                    geneSymbIndex, geneIDIndex, refIDIndex, sbIntron.toString(), regionIndex);
                            geneFeatureList.add(gf);
                            break;

                        case 1: // Exon
                            relativeCodingStartPos += offSet1 - 1;
                            gf = new GeneFeature(VarGeneFeatureType.EXONIC.index, (byte) -1, offSet1, 0, exonNum,
                                    geneSymbIndex, geneIDIndex, refIDIndex,
                                    ":exon" + regionIndex + ":c." + relativeCodingStartPos + ref + ">" + alt, regionIndex);
                            gf.cutCodingLen = offSet1;
                            geneFeatureList.add(gf);
                            break;

                        case 0: // Upstream
                            offSet1 = regionEnd - regionStart;
                            gf = new GeneFeature(VarGeneFeatureType.UPSTREAM.index, (byte) -1, offSet1, -999, exonNum,
                                    geneSymbIndex, geneIDIndex, refIDIndex,
                                    ":n." + offSet1 + ref + ">" + alt, regionIndex);
                            geneFeatureList.add(gf);
                            break;

                        case 3: // Downstream
                            offSet1 = regionEnd - regionStart;
                            gf = new GeneFeature(VarGeneFeatureType.DOWNSTREAM.index, (byte) -1, offSet1, -999, exonNum,
                                    geneSymbIndex, geneIDIndex, refIDIndex,
                                    ":n.*" + offSet1 + ref + ">" + alt, regionIndex);
                            geneFeatureList.add(gf);
                            break;

                        default:
                            // Handle any unexpected cases if necessary
                            break;
                    }

                    // Post-processing: Filter by selected features if needed
                    if (!selectedFeatureSet.isEmpty()) {
                        int lastIndex = geneFeatureList.size() - 1;
                        gf = geneFeatureList.get(lastIndex);

                        if (!(includeExonic && VarGeneFeatureType.EXONIC.index == gf.typeID) &&
                                !selectedFeatureSet.contains(gf.typeID)) {
                            geneFeatureList.remove(lastIndex);
                        }
                    }
                    continue;
                }

                switch (strand) {
                    case '+':
                        switch (region.type) {
                            //0: upstream; 1: exon; 2; intron; 3: downstream
                            case 2:
                                if (pos <= (region.start + splicingDis)) {
                                    //this is a donor
                                    if (relativeCodingStartPos < 0) {
                                        relativeCodingStartPos--;
                                    }
                                    //both sides are inclusive, put the current pos into the starting side
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    relativeExonPos = region.relativeExonStartPos;
                                    if (noCodingExon) {
                                        gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.SPLICING.index, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index + 1) + ":n." + relativeExonPos + "+" + (offSet1 - 1) + ref + ">" + alt + "(GTdonor)", region.index);

                                        geneFeatureList.add(gf);
                                    } else {
                                        gf = new GeneFeature(VarGeneFeatureType.SPLICING.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index + 1) + ":c." + relativeCodingStartPos + "+" + (offSet1) + ref + ">" + alt + "(GTdonor)", region.index);
                                        geneFeatureList.add(gf);
                                    }

                                } else if (pos <= (region.end - splicingDis)) {
                                    //5UTR	8	variant overlaps a 5' untranslated region
                                    int offSet11 = pos - region.start + 1;
                                    int offSet12 = region.end - pos;
                                    if (noCodingExon) {
                                        relativeExonPos = region.relativeExonStartPos;
                                        offSet1 = pos - region.start;
                                        offSet2 = region.end - pos + 1;
                                        StringBuilder sb = new StringBuilder(":intron" + (region.index) + ":n.");

                                        if (offSet1 < offSet2) {
                                            if (relativeExonPos < 0) {
                                                relativeExonPos--;
                                            }
                                            sb.append(relativeExonPos);
                                            sb.append('+');
                                            sb.append(offSet1);
                                        } else {
                                            if (relativeExonPos > 0) {
                                                relativeExonPos++;
                                            }
                                            sb.append(relativeExonPos);
                                            sb.append('-');
                                            sb.append(offSet2);
                                        }

                                        sb.append(ref).append(">").append(alt);

                                        gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.INTRONIC.index, offSet11, offSet12, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, sb.toString(), region.index);
                                        geneFeatureList.add(gf);

                                    } else {
                                        offSet1 = pos - region.start + 1;
                                        offSet2 = region.end - pos + 1;
                                        StringBuilder sb = new StringBuilder(":intron" + (region.index) + ":c.");

                                        if (offSet1 < offSet2) {
                                            if (relativeCodingStartPos < 0) {
                                                relativeCodingStartPos--;
                                            }
                                            sb.append(relativeCodingStartPos);
                                            sb.append('+');
                                            sb.append(offSet1);
                                        } else {
                                            if (relativeCodingStartPos > 0) {
                                                relativeCodingStartPos++;
                                            }
                                            sb.append(relativeCodingStartPos);
                                            sb.append('-');
                                            sb.append(offSet2);
                                        }
                                        sb.append(ref).append(">").append(alt);

                                        gf = new GeneFeature(VarGeneFeatureType.INTRONIC.index, (byte) -1, offSet11, offSet12, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, sb.toString(), region.index);
                                        geneFeatureList.add(gf);
                                    }
                                } else {
                                    //the 5' and 3' are relative to the closet exon
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    if (noCodingExon) {
                                        gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.SPLICING.index, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":n." + (region.relativeExonStartPos + 1) + "-" + (offSet2 + 1) + ref + ">" + alt + "(AGacceptor)", region.index);
                                        geneFeatureList.add(gf);

                                    } else {
                                        gf = new GeneFeature(VarGeneFeatureType.SPLICING.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c." + (relativeCodingStartPos) + "-" + (offSet2 + 1) + ref + ">" + alt + "(AGacceptor)", region.index, relativeCodingStartPos);
                                        geneFeatureList.add(gf);
                                    }
                                }
                                break;
                            case 1:
                                //0: upstream; 1: exon; 2; intron; 3: downstream
                                if (noCodingExon) {
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;

                                    int relativeExonStartPos = region.relativeExonStartPos + offSet1 - 1;
                                    //  return new GeneFeature(VarGeneFeatureType.EXONIC.index, refID + ":c." + relativeCodingStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")") + ":exon" + (exonIndex) + "(" + offSet1 + "," + offSet2 + ")");
                                    gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.EXONIC.index, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":n." + relativeExonStartPos + ref + ">" + alt, region.index, relativeExonStartPos);
                                    geneFeatureList.add(gf);
                                    // return new GeneFeature(VarGeneFeatureType.EXONIC.index, "1:" + relativeCodingStartPos, (codingEnd - pos));
                                } else if (pos <= codingStart) {
                                    //5UTR	8	variant overlaps a 5' untranslated region
                                    //relativeCodingStartPos = codingStart - pos + 1;
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    relativeCodingStartPos = region.relativeCodingStartPos + offSet1 - 1;

                                    gf = new GeneFeature(VarGeneFeatureType.FIVE_PRIME_UTR.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c." + relativeCodingStartPos + ref + ">" + alt, region.index);
                                    geneFeatureList.add(gf);

                                } else if (pos <= codingEnd) {
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    //relativeCodingStartPos starts from 0
                                    relativeCodingStartPos = region.relativeCodingStartPos + offSet1 - 1;
                                    gf = new GeneFeature(VarGeneFeatureType.EXONIC.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c." + relativeCodingStartPos + ref + ">" + alt, region.index, relativeCodingStartPos);
                                    geneFeatureList.add(gf);
                                    int shorterEnd = Math.min(region.end, codingEnd);
                                    int shorterStart = Math.max(region.start, codingStart);
                                    if (cutLen > 0) {
                                        if (cutDownstream) {
                                            gf.cutCodingLen = Math.min(cutLen, (shorterEnd - pos + 1));
                                        } else {
                                            gf.cutCodingLen = Math.min(cutLen, (pos - shorterStart + 1));
                                            gf.cutCodingLen = -gf.cutCodingLen;
                                        }
                                    }
                                    // return new GeneFeature(VarGeneFeatureType.EXONIC.index, "1:" + relativeCodingStartPos, (codingEnd - pos));
                                } else {
                                    //it is ver unlikely
                                    // 3UTR	9	variant overlaps a 3' untranslated region
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    relativeCodingStartPos = pos - codingEnd;
                                    gf = new GeneFeature(VarGeneFeatureType.THREE_PRIME_UTR.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c.*" + relativeCodingStartPos + ref + ">" + alt, region.index, relativeCodingStartPos);
                                    geneFeatureList.add(gf);
                                }
                                break;
                            case 0:
                                relativeCodingStartPos = pos - region.end;
                                if (noCodingExon) {
                                    gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.UPSTREAM.index, -999, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n." + (relativeCodingStartPos) + ref + ">" + alt, region.index, relativeCodingStartPos);
                                } else {
                                    gf = new GeneFeature(VarGeneFeatureType.UPSTREAM.index, (byte) -1, -999, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n." + (relativeCodingStartPos) + ref + ">" + alt, region.index, relativeCodingStartPos);
                                }
                                geneFeatureList.add(gf);
                                break;
                            case 3:
                                offSet1 = pos - region.start;
                                if (noCodingExon) {
                                    gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.DOWNSTREAM.index, offSet1, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n.*" + (offSet1) + ref + ">" + alt, region.index);
                                } else {
                                    gf = new GeneFeature(VarGeneFeatureType.DOWNSTREAM.index, (byte) -1, offSet1, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n.*" + (offSet1) + ref + ">" + alt, region.index);
                                }
                                geneFeatureList.add(gf);
                                break;
                            default:
                                break;
                        }


                        break;
                    case '-':
                        switch (region.type) {
                            case 2:
                                if (pos <= (region.start + splicingDis)) {
                                    //this is a donor
                                    relativeCodingStartPos = region.relativeCodingStartPos + 1;
                                    if (relativeCodingStartPos < 0) {
                                        relativeCodingStartPos -= 1;
                                    }
                                    //both sides are inclusive, put the current pos into the starting side
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    relativeExonPos = region.relativeExonStartPos;
                                    if (noCodingExon) {
                                        gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.SPLICING.index, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index + 1) + ":n." + relativeExonPos + "-" + (offSet1) + ref + ">" + alt + "(AGacceptor)", region.index);
                                        geneFeatureList.add(gf);
                                    } else {
                                        gf = new GeneFeature(VarGeneFeatureType.SPLICING.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index + 1) + ":c." + relativeCodingStartPos + "-" + (offSet1) + ref + ">" + alt + "(AGacceptor)", region.index, relativeCodingStartPos);
                                        geneFeatureList.add(gf);
                                    }

                                } else if (pos <= (region.end - splicingDis)) {
                                    //5UTR	8	variant overlaps a 5' untranslated region
                                    int offSet11 = pos - region.start + 1;
                                    int offSet12 = region.end - pos;

                                    if (noCodingExon) {
                                        relativeExonPos = region.relativeExonStartPos;
                                        offSet1 = pos - region.start;
                                        offSet2 = region.end - pos + 1;
                                        StringBuilder sb = new StringBuilder(":intron" + (region.index) + ":n.");

                                        if (offSet1 < offSet2) {
                                            if (relativeExonPos < 0) {
                                                relativeExonPos--;
                                            }
                                            sb.append(relativeExonPos);
                                            sb.append('+');
                                            sb.append(offSet1);
                                        } else {
                                            if (relativeExonPos > 0) {
                                                relativeExonPos++;
                                            }
                                            sb.append(relativeExonPos);
                                            sb.append('-');
                                            sb.append(offSet2);
                                        }

                                        sb.append(ref).append(">").append(alt);

                                        gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.INTRONIC.index, offSet11, offSet12, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, sb.toString(), region.index);
                                        geneFeatureList.add(gf);

                                    } else {
                                        if (relativeCodingStartPos < 0) {
                                            relativeCodingStartPos--;
                                        }
                                        offSet1 = pos - region.start + 1;
                                        offSet2 = region.end - pos + 1;
                                        StringBuilder sb = new StringBuilder(":intron" + (region.index) + ":c.");

                                        if (offSet1 < offSet2) {
                                            if (relativeCodingStartPos < 0) {
                                                relativeCodingStartPos--;
                                            }
                                            relativeCodingStartPos++;
                                            sb.append(relativeCodingStartPos);
                                            sb.append('-');
                                            sb.append(offSet1);
                                        } else {
                                            sb.append(relativeCodingStartPos);
                                            sb.append('+');
                                            sb.append(offSet2);
                                        }
                                        sb.append(ref).append(">").append(alt);
                                        gf = new GeneFeature(VarGeneFeatureType.INTRONIC.index, (byte) -1, offSet11, offSet12, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, sb.toString(), region.index);
                                        geneFeatureList.add(gf);
                                    }
                                } else {
                                    //the 5' and 3' are relative to the closet exon
                                    if (relativeCodingStartPos < 0) {
                                        relativeCodingStartPos--;
                                    }
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    if (noCodingExon) {
                                        gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.SPLICING.index, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":n." + (region.relativeExonStartPos) + "+" + (offSet2 + 1) + ref + ">" + alt + "(GTdonor)", region.index);
                                        geneFeatureList.add(gf);

                                    } else {
                                        gf = new GeneFeature(VarGeneFeatureType.SPLICING.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c." + (relativeCodingStartPos) + "+" + (offSet2 + 1) + ref + ">" + alt + "(GTdonor)", region.index, relativeCodingStartPos);
                                        geneFeatureList.add(gf);
                                    }

                                }
                                break;
                            case 1:
                                if (noCodingExon) {
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;

                                    int relativeExonStartPos = region.relativeExonStartPos + offSet1 - 1;
                                    //  return new GeneFeature(VarGeneFeatureType.EXONIC.index, refID + ":c." + relativeCodingStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")") + ":exon" + (exonIndex) + "(" + offSet1 + "," + offSet2 + ")");
                                    gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.EXONIC.index, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":n." + relativeExonStartPos + ref + ">" + alt, region.index, relativeExonStartPos);
                                    geneFeatureList.add(gf);
                                    // return new GeneFeature(VarGeneFeatureType.EXONIC.index, "1:" + relativeCodingStartPos, (codingEnd - pos));
                                } else if (pos <= codingEndR) {
                                    //it is ver unlikely
                                    // 3UTR	9	variant overlaps a 3' untranslated region
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    relativeCodingStartPos = codingEndR - pos;
                                    gf = new GeneFeature(VarGeneFeatureType.THREE_PRIME_UTR.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c.*" + relativeCodingStartPos + ref + ">" + alt, region.index, relativeCodingStartPos);
                                    geneFeatureList.add(gf);
                                } else if (pos <= codingStartR) {
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    //relativeCodingStartPos starts from 0
                                    relativeCodingStartPos = region.relativeCodingStartPos + offSet2;
                                    gf = new GeneFeature(VarGeneFeatureType.EXONIC.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c." + relativeCodingStartPos + ref + ">" + alt, region.index, relativeCodingStartPos);

                                    geneFeatureList.add(gf);

                                    int shorterEnd = Math.min(region.end, codingEnd);
                                    int shorterStart = Math.max(region.start, codingStart);
                                    if (cutLen > 0) {
                                        if (cutDownstream) {
                                            gf.cutCodingLen = Math.min(cutLen, (shorterEnd - pos + 1));
                                        } else {
                                            gf.cutCodingLen = Math.min(cutLen, (pos - shorterStart + 1));
                                            gf.cutCodingLen = -gf.cutCodingLen;
                                        }
                                    }

                                } else {
                                    //5UTR	8	variant overlaps a 5' untranslated region
                                    //relativeCodingStartPos = codingStart - pos + 1;
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    relativeCodingStartPos = region.relativeCodingStartPos + offSet2 - 1;

                                    gf = new GeneFeature(VarGeneFeatureType.FIVE_PRIME_UTR.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c." + relativeCodingStartPos + ref + ">" + alt, region.index, relativeCodingStartPos);
                                    geneFeatureList.add(gf);
                                }
                                break;
                            case 0:
                                relativeCodingStartPos = pos - region.end;
                                if (noCodingExon) {
                                    gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.UPSTREAM.index, -999, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n." + (relativeCodingStartPos) + ref + ">" + alt, region.index, relativeCodingStartPos);
                                } else {
                                    gf = new GeneFeature(VarGeneFeatureType.UPSTREAM.index, (byte) -1, -999, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n." + (relativeCodingStartPos) + ref + ">" + alt, region.index, relativeCodingStartPos);
                                }
                                geneFeatureList.add(gf);
                                break;
                            case 3:
                                offSet1 = pos - region.start;
                                if (noCodingExon) {
                                    gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.DOWNSTREAM.index, -999, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n." + (relativeCodingStartPos) + ref + ">" + alt, region.index, relativeCodingStartPos);
                                } else {
                                    gf = new GeneFeature(VarGeneFeatureType.DOWNSTREAM.index, (byte) -1, offSet1, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n.*" + (offSet1) + ref + ">" + alt, region.index);

                                }
                                geneFeatureList.add(gf);
                                break;
                            default:
                                break;
                        }
                    default:
                        break;

                }

                if (!selectedFeatureSet.isEmpty()) {
                    int lastIndex = geneFeatureList.size() - 1;
                    gf = geneFeatureList.get(lastIndex);
                    boolean isExonic = includeExonic && VarGeneFeatureType.EXONIC.index == gf.typeID;
                    boolean isSelectedFeature = selectedFeatureSet.contains(gf.typeID);

                    if (!isExonic && !isSelectedFeature) {
                        geneFeatureList.remove(lastIndex);
                    }
                }


            }

        } catch (Exception e) {
            //e.printStackTrace();
            String info = (e.getMessage() + " at structure variant in getVarFeature " + pos1 + " of transcript " + this.refID);
            logger.error(info);
        }
        return geneFeatureList;
    }

    public DList<GeneFeature> findCrudeFeatureSV0(int pos1, int pos2, int splicingDis, String ref, String alt, TIntSet selectedFeatureSet, boolean includeExonic) {

        int relativeCodingStartPos = -1;
        int relativeExonPos;

        //  System.out.println(pos);
        //Very important: In UCSC refGene regardless of strand the exon start site is not included . eg. for example in 93615298-93620445, the acual coding region should be 93615299-93620445
        //all coordinates are 1-based
        //note in the refgene database
        //the leftside boundaries of exon region are inclusive and rightside boundaries are exclusive
        //Since v0.8, we start to use the hgvs format to output the annotation http://www.hgvs.org/mutnomen/examplesDNA.html#sub
        DList<GeneFeature> geneFeatureList = DList.init();
        GeneFeature gf = null;
        int size, pos;

        boolean cutDownstream = true;
        int cutLen = pos2 - pos1;
        if (cutLen < 0) {
            String info = ("Reversed positions at structure variant in getVarFeature " + pos1 + " of transcript " + this.refID);
            logger.error(info);
        } else if (cutLen > 0) {
            //the Del starts at the deleted position
            cutLen++;
        }

        try {
            // System.out.println(exonIntronUDStreamTree.toString());
            DList<GeneSubRegion> locatedRegions = exonIntronUDStreamTree.getOverlaps(pos1, pos2);
            size = locatedRegions.size();

            //because the intervals are not overlapped. multiple regions means the internal is overlapped with multiple regions
            int offSet1, offSet2;
            for (int i = 0; i < size; i++) {
                cutDownstream = true;
                //0: upstream; 1: exon; 2; intron; 3: downstream
                GeneSubRegion region = locatedRegions.get(i);
                if (pos1 >= region.start && pos1 <= region.end) {
                    pos = pos1;
                } else if (pos2 >= region.start && pos2 <= region.end) {
                    pos = pos2;
                    cutDownstream = false;
                } else {
                    //the SV variants fully covered gene feature
                    //0: upstream; 1: exon; 2; intron; 3: downstream
                    switch (region.type) {
                        case 2:
                            relativeCodingStartPos = region.relativeCodingStartPos;
                            offSet1 = region.end - region.start + 1;
                            offSet2 = 0;
                            StringBuilder sb = new StringBuilder(":intron" + region.index + ":c.");

                            if (offSet1 < offSet2) {
                                if (relativeCodingStartPos < 0) {
                                    relativeCodingStartPos--;
                                }
                                sb.append(relativeCodingStartPos);
                                sb.append('+');
                                sb.append(offSet1);
                            } else {
                                if (relativeCodingStartPos > 0) {
                                    relativeCodingStartPos++;
                                }
                                sb.append(relativeCodingStartPos);
                                sb.append('-');
                                sb.append(offSet2);
                            }
                            sb.append(ref).append(">").append(alt);
                            gf = new GeneFeature(VarGeneFeatureType.INTRONIC.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, sb.toString(), region.index);
//                                    VarGeneFeatureType.INTRONIC.index,
//                                    refID + sb.toString() + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")") + ":intron" + (region.index)
//                                            + (noNeedSplitInfo ? "" : ("(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.INTRONIC.getName());
                            //  +

                            geneFeatureList.add(gf);
                            break;
                        case 1:
                            offSet1 = region.end - region.start + 1;
                            offSet2 = 0;
                            //relativeCodingStartPos starts from 0
                            relativeCodingStartPos = region.relativeCodingStartPos + offSet1 - 1;
                            //  return new GeneFeature(VarGeneFeatureType.EXONIC.index, refID + ":c." + relativeCodingStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")") + ":exon" + (exonIndex) + "(" + offSet1 + "," + offSet2 + ")");
                            gf = new GeneFeature(VarGeneFeatureType.EXONIC.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c." + relativeCodingStartPos + ref + ">" + alt, region.index);
//                                    refID + ":c." + relativeCodingStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                            + ":exon" + (region.index) + (noNeedSplitInfo ? "" : ("(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.EXONIC.getName(),
//                                       (region.index) + ":" + relativeCodingStartPos, (codingEnd - region.end));
                            geneFeatureList.add(gf);
                            gf.cutCodingLen = offSet1;
                            break;
                        case 0:
                            offSet1 = region.end - region.start;
                            gf = new GeneFeature(VarGeneFeatureType.UPSTREAM.index, (byte) -1, offSet1, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n." + (offSet1) + ref + ">" + alt, region.index);
//                                    refID + ":n." + (offSet1) + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                            + ":" + VarGeneFeatureType.UPSTREAM.getName());
                            geneFeatureList.add(gf);

                            break;
                        case 3:
                            offSet1 = region.end - region.start;
                            gf = new GeneFeature(VarGeneFeatureType.DOWNSTREAM.index, (byte) -1, offSet1, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n.*" + (offSet1) + ref + ">" + alt, region.index);
//                                    refID + ":n.*" + (offSet1) + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                            + ":" + VarGeneFeatureType.DOWNSTREAM.getName());
                            geneFeatureList.add(gf);
                            break;
                        default:
                    }
                    if (!selectedFeatureSet.isEmpty()) {
                        int lastIndex = geneFeatureList.size() - 1;
                        gf = geneFeatureList.get(lastIndex);
                        boolean isExonic = includeExonic && VarGeneFeatureType.EXONIC.index == gf.typeID;
                        boolean isSelectedFeature = selectedFeatureSet.contains(gf.typeID);

                        if (!isExonic && !isSelectedFeature) {
                            geneFeatureList.remove(lastIndex);
                        }
                    }
                    continue;
                }

                switch (strand) {
                    case '+':
                        switch (region.type) {
                            //0: upstream; 1: exon; 2; intron; 3: downstream
                            case 2:
                                if (pos <= (region.start + splicingDis)) {
                                    //this is a donor
                                    relativeCodingStartPos = region.relativeCodingStartPos;
                                    if (relativeCodingStartPos < 0) {
                                        relativeCodingStartPos--;
                                    }
                                    //both sides are inclusive, put the current pos into the starting side
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    relativeExonPos = region.relativeExonStartPos;
                                    if (noCodingExon) {
                                        gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.SPLICING.index, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index + 1) + ":n." + relativeExonPos + "+" + (offSet1 - 1) + ref + ">" + alt + "(GTdonor)", region.index);
//                                                refID + ":n." + relativeExonPos + "+" + (offSet1 - 1) + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                        + ":exon" + (region.index + 1) + "GTdonor"
//                                                        + (noNeedSplitInfo ? "" : (":intron" + (region.index) + "(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.NC_RNA.getName());
                                        //
                                        geneFeatureList.add(gf);
                                    } else {
                                        gf = new GeneFeature(VarGeneFeatureType.SPLICING.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index + 1) + ":c." + relativeCodingStartPos + "+" + (offSet1) + ref + ">" + alt + "(GTdonor)", region.index);
//                                                refID + ":c." + relativeCodingStartPos + "+" + (offSet1) + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                        + ":exon" + (region.index + 1) + "GTdonor"
//                                                        + (noNeedSplitInfo ? "" : (":intron" + (region.index) + "" + "(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.SPLICING.getName());
                                        //
                                        geneFeatureList.add(gf);
                                    }

                                } else if (pos <= (region.end - splicingDis)) {
                                    //5UTR	8	variant overlaps a 5' untranslated region
                                    // System.out.println("----------------------\startAllele" + ( exonIndex) + "\startAllele" + (exons.get(exonIndex).start - pos));

                                    int offSet11 = pos - region.start + 1;
                                    int offSet12 = region.end - pos;

                                    if (noCodingExon) {
                                        relativeExonPos = region.relativeExonStartPos;
                                        offSet1 = pos - region.start;
                                        offSet2 = region.end - pos + 1;
                                        StringBuilder sb = new StringBuilder(":intron" + (region.index) + ":n.");

                                        if (offSet1 < offSet2) {
                                            if (relativeExonPos < 0) {
                                                relativeExonPos--;
                                            }
                                            sb.append(relativeExonPos);
                                            sb.append('+');
                                            sb.append(offSet1);
                                        } else {
                                            if (relativeExonPos > 0) {
                                                relativeExonPos++;
                                            }
                                            sb.append(relativeExonPos);
                                            sb.append('-');
                                            sb.append(offSet2);
                                        }

                                        sb.append(ref).append(">").append(alt);

                                        gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.INTRONIC.index, offSet11, offSet12, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, sb.toString(), region.index);
//                                                refID + sb.toString() + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                        + ":intron" + (region.index)
//                                                        + (noNeedSplitInfo ? "" : ("(" + offSet11 + "," + offSet12 + ")")) + ":" + VarGeneFeatureType.NC_RNA.getName());
                                        //+
                                        geneFeatureList.add(gf);

                                    } else {
                                        relativeCodingStartPos = region.relativeCodingStartPos;
                                        offSet1 = pos - region.start + 1;
                                        offSet2 = region.end - pos + 1;
                                        StringBuilder sb = new StringBuilder(":intron" + (region.index) + ":c.");

                                        if (offSet1 < offSet2) {
                                            if (relativeCodingStartPos < 0) {
                                                relativeCodingStartPos--;
                                            }
                                            sb.append(relativeCodingStartPos);
                                            sb.append('+');
                                            sb.append(offSet1);
                                        } else {
                                            if (relativeCodingStartPos > 0) {
                                                relativeCodingStartPos++;
                                            }
                                            sb.append(relativeCodingStartPos);
                                            sb.append('-');
                                            sb.append(offSet2);
                                        }
                                        sb.append(ref).append(">").append(alt);

                                        gf = new GeneFeature(VarGeneFeatureType.INTRONIC.index, (byte) -1, offSet11, offSet12, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, sb.toString(), region.index);
//                                                refID + sb.toString() + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")") + ":intron" + (region.index)
//                                                        + (noNeedSplitInfo ? "" : ("(" + offSet11 + "," + offSet12 + ")")) + ":" + VarGeneFeatureType.INTRONIC.getName());
                                        //  +
                                        geneFeatureList.add(gf);
                                    }
                                } else {
                                    //the 5' and 3' are relative to the closet exon
                                    relativeCodingStartPos = region.relativeCodingStartPos;
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    if (noCodingExon) {
                                        gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.SPLICING.index, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":n." + (region.relativeExonStartPos + 1) + "-" + (offSet2 + 1) + ref + ">" + alt + "(AGacceptor)", region.index);
//                                                refID + ":n." + (region.relativeExonStartPos + 1) + "-" + (offSet2 + 1) + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                        + ":exon" + (region.index) + "AGacceptor"
//                                                        + (noNeedSplitInfo ? "" : (":intron" + (region.index) + "" + "(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.NC_RNA.getName()
                                        //                             );
                                        geneFeatureList.add(gf);

                                    } else {
                                        gf = new GeneFeature(VarGeneFeatureType.SPLICING.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c." + (relativeCodingStartPos) + "-" + (offSet2 + 1) + ref + ">" + alt + "(AGacceptor)", region.index, relativeCodingStartPos);
//                                                refID + ":c." + (relativeCodingStartPos) + "-" + (offSet2 + 1) + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                        + ":exon" + (region.index) + "AGacceptor"
//                                                        + (noNeedSplitInfo ? "" : (":intron" + (region.index) + "" + "(" + offSet1 + "," + offSet2 + ")"))
//                                                        + ":" + VarGeneFeatureType.SPLICING.getName()
//                                        );
                                        // +
                                        geneFeatureList.add(gf);
                                    }

                                }
                                break;
                            case 1:
                                //0: upstream; 1: exon; 2; intron; 3: downstream
                                if (noCodingExon) {
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;

                                    int relativeExonStartPos = region.relativeExonStartPos + offSet1 - 1;
                                    //  return new GeneFeature(VarGeneFeatureType.EXONIC.index, refID + ":c." + relativeCodingStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")") + ":exon" + (exonIndex) + "(" + offSet1 + "," + offSet2 + ")");
                                    gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.EXONIC.index, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":n." + relativeExonStartPos + ref + ">" + alt, region.index, relativeExonStartPos);
//                                            refID + ":n." + relativeExonStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                    + ":exon" + (region.index) + (noNeedSplitInfo ? "" : ("(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.NC_RNA.getName(),
//                                            // +
//                                            (region.index) + ":" + relativeExonStartPos, (codingEnd - pos));

                                    geneFeatureList.add(gf);
                                    // return new GeneFeature(VarGeneFeatureType.EXONIC.index, "1:" + relativeCodingStartPos, (codingEnd - pos));
                                } else if (pos <= codingStart) {
                                    //5UTR	8	variant overlaps a 5' untranslated region
                                    //relativeCodingStartPos = codingStart - pos + 1;
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    relativeCodingStartPos = region.relativeCodingStartPos + offSet1 - 1;

                                    gf = new GeneFeature(VarGeneFeatureType.FIVE_PRIME_UTR.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c." + relativeCodingStartPos + ref + ">" + alt, region.index);
//                                            refID + ":c." + relativeCodingStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                    + ":exon" + (region.index) + (noNeedSplitInfo ? "" : ("(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.FIVE_PRIME_UTR.getName());
                                    //
                                    geneFeatureList.add(gf);

                                } else if (pos <= codingEnd) {
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    //relativeCodingStartPos starts from 0
                                    relativeCodingStartPos = region.relativeCodingStartPos + offSet1 - 1;
                                    //  return new GeneFeature(VarGeneFeatureType.EXONIC.index, refID + ":c." + relativeCodingStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")") + ":exon" + (exonIndex) + "(" + offSet1 + "," + offSet2 + ")");
                                    gf = new GeneFeature(VarGeneFeatureType.EXONIC.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c." + relativeCodingStartPos + ref + ">" + alt, region.index, relativeCodingStartPos);
//                                            refID + ":c." + relativeCodingStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                    + ":exon" + (region.index) + (noNeedSplitInfo ? "" : ("(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.EXONIC.getName(),
//                                            //
//                                            (region.index) + ":" + relativeCodingStartPos, (codingEnd - pos));
                                    geneFeatureList.add(gf);
                                    int shorterEnd = Math.min(region.end, codingEnd);
                                    int shorterStart = Math.max(region.start, codingStart);
                                    if (cutLen > 0) {
                                        if (cutDownstream) {
                                            gf.cutCodingLen = Math.min(cutLen, (shorterEnd - pos + 1));
                                        } else {
                                            gf.cutCodingLen = Math.min(cutLen, (pos - shorterStart + 1));
                                            gf.cutCodingLen = -gf.cutCodingLen;
                                        }
                                    }
                                    // return new GeneFeature(VarGeneFeatureType.EXONIC.index, "1:" + relativeCodingStartPos, (codingEnd - pos));
                                } else {
                                    //it is ver unlikely
                                    // 3UTR	9	variant overlaps a 3' untranslated region
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    relativeCodingStartPos = pos - codingEnd;
                                    gf = new GeneFeature(VarGeneFeatureType.THREE_PRIME_UTR.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c.*" + relativeCodingStartPos + ref + ">" + alt, region.index, relativeCodingStartPos);
//                                            refID + ":c.*" + relativeCodingStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                    + ":exon" + (region.index) + (noNeedSplitInfo ? "" : ("(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.THREE_PRIME_UTR.getName()
//                                    );
                                    geneFeatureList.add(gf);
                                }
                                break;
                            case 0:
                                relativeCodingStartPos = pos - region.end;
                                if (noCodingExon) {
                                    gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.UPSTREAM.index, -999, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n." + (relativeCodingStartPos) + ref + ">" + alt, region.index, relativeCodingStartPos);
                                } else {
                                    gf = new GeneFeature(VarGeneFeatureType.UPSTREAM.index, (byte) -1, -999, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n." + (relativeCodingStartPos) + ref + ">" + alt, region.index, relativeCodingStartPos);
//                                        refID + ":n." + (relativeCodingStartPos) + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                + ":" + VarGeneFeatureType.UPSTREAM.getName());
                                }
                                geneFeatureList.add(gf);
                                break;
                            case 3:
                                offSet1 = pos - region.start;
                                if (noCodingExon) {
                                    gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.DOWNSTREAM.index, offSet1, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n.*" + (offSet1) + ref + ">" + alt, region.index);
                                } else {
                                    gf = new GeneFeature(VarGeneFeatureType.DOWNSTREAM.index, (byte) -1, offSet1, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n.*" + (offSet1) + ref + ">" + alt, region.index);
//                                        refID + ":n.*" + (offSet1) + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                + ":" + VarGeneFeatureType.DOWNSTREAM.getName());
                                }
                                geneFeatureList.add(gf);
                                break;
                            default:
                                break;
                        }

                        break;
                    case '-':
                        switch (region.type) {
                            case 2:
                                if (pos <= (region.start + splicingDis)) {
                                    //this is a donor
                                    relativeCodingStartPos = region.relativeCodingStartPos + 1;
                                    if (relativeCodingStartPos < 0) {
                                        relativeCodingStartPos -= 1;
                                    }
                                    //both sides are inclusive, put the current pos into the starting side
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    relativeExonPos = region.relativeExonStartPos;
                                    if (noCodingExon) {
                                        gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.SPLICING.index, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index + 1) + ":n." + relativeExonPos + "-" + (offSet1) + ref + ">" + alt + "(AGacceptor)", region.index);
//                                                refID + ":n." + relativeExonPos + "-" + (offSet1) + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                        + ":exon" + (region.index + 1) + "AGacceptor"
//                                                        + (noNeedSplitInfo ? "" : (":intron" + (region.index) + "" + "(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.NC_RNA.getName()
//                                        );
                                        geneFeatureList.add(gf);
                                    } else {
                                        gf = new GeneFeature(VarGeneFeatureType.SPLICING.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index + 1) + ":c." + relativeCodingStartPos + "-" + (offSet1) + ref + ">" + alt + "(AGacceptor)", region.index, relativeCodingStartPos);
//                                                refID + ":c." + relativeCodingStartPos + "-" + (offSet1) + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                        + ":exon" + (region.index + 1) + "AGacceptor"
//                                                        + (noNeedSplitInfo ? "" : (":intron" + (region.index) + "" + "(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.SPLICING.getName()
                                        //                  );
                                        // +
                                        geneFeatureList.add(gf);
                                    }

                                } else if (pos <= (region.end - splicingDis)) {
                                    //5UTR	8	variant overlaps a 5' untranslated region
                                    // System.out.println("----------------------\startAllele" + ( exonIndex) + "\startAllele" + (exons.get(exonIndex).start - pos));

                                    int offSet11 = pos - region.start + 1;
                                    int offSet12 = region.end - pos;

                                    if (noCodingExon) {
                                        relativeExonPos = region.relativeExonStartPos;
                                        offSet1 = pos - region.start;
                                        offSet2 = region.end - pos + 1;
                                        StringBuilder sb = new StringBuilder(":intron" + (region.index) + ":n.");

                                        if (offSet1 < offSet2) {
                                            if (relativeExonPos < 0) {
                                                relativeExonPos--;
                                            }
                                            sb.append(relativeExonPos);
                                            sb.append('+');
                                            sb.append(offSet1);
                                        } else {
                                            if (relativeExonPos > 0) {
                                                relativeExonPos++;
                                            }
                                            sb.append(relativeExonPos);
                                            sb.append('-');
                                            sb.append(offSet2);
                                        }

                                        sb.append(ref).append(">").append(alt);

                                        gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.INTRONIC.index, offSet11, offSet12, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, sb.toString(), region.index);
//                                                refID + sb.toString() + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                        + ":intron" + (region.index) + (noNeedSplitInfo ? "" : ("(" + offSet11 + "," + offSet12 + ")")) + ":" + VarGeneFeatureType.NC_RNA.getName());
                                        geneFeatureList.add(gf);

                                    } else {
                                        relativeCodingStartPos = region.relativeCodingStartPos;
                                        if (relativeCodingStartPos < 0) {
                                            relativeCodingStartPos--;
                                        }
                                        offSet1 = pos - region.start + 1;
                                        offSet2 = region.end - pos + 1;
                                        StringBuilder sb = new StringBuilder(":intron" + (region.index) + ":c.");

                                        if (offSet1 < offSet2) {
                                            if (relativeCodingStartPos < 0) {
                                                relativeCodingStartPos--;
                                            }
                                            relativeCodingStartPos++;
                                            sb.append(relativeCodingStartPos);
                                            sb.append('-');
                                            sb.append(offSet1);
                                        } else {
                                            sb.append(relativeCodingStartPos);
                                            sb.append('+');
                                            sb.append(offSet2);
                                        }
                                        sb.append(ref).append(">").append(alt);
                                        gf = new GeneFeature(VarGeneFeatureType.INTRONIC.index, (byte) -1, offSet11, offSet12, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, sb.toString(), region.index);
//                                                refID + sb.toString() + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")") + ":intron" + (region.index)
//                                                        + (noNeedSplitInfo ? "" : ("(" + offSet11 + "," + offSet12 + ")")) + ":" + VarGeneFeatureType.INTRONIC.getName());
                                        geneFeatureList.add(gf);
                                    }
                                } else {
                                    //the 5' and 3' are relative to the closet exon
                                    relativeCodingStartPos = region.relativeCodingStartPos;
                                    if (relativeCodingStartPos < 0) {
                                        relativeCodingStartPos--;
                                    }
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    if (noCodingExon) {
                                        gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.SPLICING.index, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":n." + (region.relativeExonStartPos) + "+" + (offSet2 + 1) + ref + ">" + alt + "(GTdonor)", region.index);
//                                                refID + ":n." + (region.relativeExonStartPos) + "+" + (offSet2 + 1) + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                        + ":exon" + (region.index) + "GTdonor"
//                                                        + (noNeedSplitInfo ? "" : (":intron" + (region.index) + "" + "(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.NC_RNA.getName()
                                        //                                       );
                                        geneFeatureList.add(gf);

                                    } else {
                                        gf = new GeneFeature(VarGeneFeatureType.SPLICING.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c." + (relativeCodingStartPos) + "+" + (offSet2 + 1) + ref + ">" + alt + "(GTdonor)", region.index, relativeCodingStartPos);
//                                                refID + ":c." + (relativeCodingStartPos) + "+" + (offSet2 + 1) + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                        + ":exon" + (region.index) + "GTdonor"
//                                                        + (noNeedSplitInfo ? "" : (":intron" + (region.index) + "" + "(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.SPLICING.getName()
//                                        );
                                        // +
                                        geneFeatureList.add(gf);
                                    }

                                }
                                break;
                            case 1:
                                if (noCodingExon) {
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;

                                    int relativeExonStartPos = region.relativeExonStartPos + offSet1 - 1;
                                    //  return new GeneFeature(VarGeneFeatureType.EXONIC.index, refID + ":c." + relativeCodingStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")") + ":exon" + (exonIndex) + "(" + offSet1 + "," + offSet2 + ")");
                                    gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.EXONIC.index, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":n." + relativeExonStartPos + ref + ">" + alt, region.index, relativeExonStartPos);
//                                            refID + ":n." + relativeExonStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                    + ":exon" + (region.index) + (noNeedSplitInfo ? "" : ("(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.NC_RNA.getName(),
//                                            (region.index) + ":" + relativeExonStartPos, (codingEndR - pos));
                                    geneFeatureList.add(gf);
                                    // return new GeneFeature(VarGeneFeatureType.EXONIC.index, "1:" + relativeCodingStartPos, (codingEnd - pos));
                                } else if (pos <= codingEndR) {
                                    //it is ver unlikely
                                    // 3UTR	9	variant overlaps a 3' untranslated region
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    relativeCodingStartPos = codingEndR - pos;
                                    gf = new GeneFeature(VarGeneFeatureType.THREE_PRIME_UTR.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c.*" + relativeCodingStartPos + ref + ">" + alt, region.index, relativeCodingStartPos);
//                                            refID + ":c.*" + relativeCodingStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                    + ":exon" + (region.index) + (noNeedSplitInfo ? "" : ("(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.THREE_PRIME_UTR.getName());
                                    geneFeatureList.add(gf);
                                } else if (pos <= codingStartR) {
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    //relativeCodingStartPos starts from 0
                                    relativeCodingStartPos = region.relativeCodingStartPos + offSet2;
                                    //  return new GeneFeature(VarGeneFeatureType.EXONIC.index, refID + ":c." + relativeCodingStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")") + ":exon" + (exonIndex) + "(" + offSet1 + "," + offSet2 + ")");
                                    gf = new GeneFeature(VarGeneFeatureType.EXONIC.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c." + relativeCodingStartPos + ref + ">" + alt, region.index, relativeCodingStartPos);
//                                            refID + ":c." + relativeCodingStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                    + ":exon" + (region.index) + (noNeedSplitInfo ? "" : ("(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.EXONIC.getName(),
//                                            (region.index) + ":" + relativeCodingStartPos, (pos - codingEndR));
                                    geneFeatureList.add(gf);

                                    int shorterEnd = Math.min(region.end, codingEnd);
                                    int shorterStart = Math.max(region.start, codingStart);
                                    if (cutLen > 0) {
                                        if (cutDownstream) {
                                            gf.cutCodingLen = Math.min(cutLen, (shorterEnd - pos + 1));
                                        } else {
                                            gf.cutCodingLen = Math.min(cutLen, (pos - shorterStart + 1));
                                            gf.cutCodingLen = -gf.cutCodingLen;
                                        }
                                    }
                                    // return new GeneFeature(VarGeneFeatureType.EXONIC.index, "1:" + relativeCodingStartPos, (codingEnd - pos));
                                } else {
                                    //5UTR	8	variant overlaps a 5' untranslated region
                                    //relativeCodingStartPos = codingStart - pos + 1;
                                    offSet1 = pos - region.start + 1;
                                    offSet2 = region.end - pos;
                                    relativeCodingStartPos = region.relativeCodingStartPos + offSet2 - 1;

                                    gf = new GeneFeature(VarGeneFeatureType.FIVE_PRIME_UTR.index, (byte) -1, offSet1, offSet2, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":exon" + (region.index) + ":c." + relativeCodingStartPos + ref + ">" + alt, region.index, relativeCodingStartPos);
//                                            refID + ":c." + relativeCodingStartPos + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                    + ":exon" + (region.index) + (noNeedSplitInfo ? "" : ("(" + offSet1 + "," + offSet2 + ")")) + ":" + VarGeneFeatureType.FIVE_PRIME_UTR.getName());
                                    geneFeatureList.add(gf);
                                }
                                break;
                            case 0:
                                relativeCodingStartPos = pos - region.end;
                                if (noCodingExon) {
                                    gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.UPSTREAM.index, -999, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n." + (relativeCodingStartPos) + ref + ">" + alt, region.index, relativeCodingStartPos);
                                } else {
                                    gf = new GeneFeature(VarGeneFeatureType.UPSTREAM.index, (byte) -1, -999, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n." + (relativeCodingStartPos) + ref + ">" + alt, region.index, relativeCodingStartPos);
                                }
//                                        refID + ":n." + (relativeCodingStartPos) + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                + ":" + VarGeneFeatureType.UPSTREAM.getName());
                                geneFeatureList.add(gf);
                                break;
                            case 3:
                                offSet1 = pos - region.start;
                                if (noCodingExon) {
                                    gf = new GeneFeature(VarGeneFeatureType.NC_RNA.index, VarGeneFeatureType.DOWNSTREAM.index, -999, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n." + (relativeCodingStartPos) + ref + ">" + alt, region.index, relativeCodingStartPos);
                                } else {
                                    gf = new GeneFeature(VarGeneFeatureType.DOWNSTREAM.index, (byte) -1, offSet1, -999, exonNum, geneSymbIndex, geneIDIndex, refIDIndex, ":n.*" + (offSet1) + ref + ">" + alt, region.index);
//                                        refID + ":n.*" + (offSet1) + ref + ">" + alt + ":(" + exonNum + "Exons" + (multipleMapping ? "MultiMap)" : ")")
//                                                + ":" + VarGeneFeatureType.DOWNSTREAM.getName());
                                }
                                geneFeatureList.add(gf);
                                break;
                            default:
                                break;
                        }
                    default:
                        break;

                }

                if (!selectedFeatureSet.isEmpty()) {
                    int lastIndex = geneFeatureList.size() - 1;
                    gf = geneFeatureList.get(lastIndex);
                    boolean isExonic = includeExonic && VarGeneFeatureType.EXONIC.index == gf.typeID;
                    boolean isSelectedFeature = selectedFeatureSet.contains(gf.typeID);

                    if (!isExonic && !isSelectedFeature) {
                        geneFeatureList.remove(lastIndex);
                    }
                }


            }

        } catch (Exception e) {
            //e.printStackTrace();
            String info = (e.getMessage() + " at structure variant in getVarFeature " + pos1 + " of transcript " + this.refID);
            logger.error(info);
        }
        return geneFeatureList;
    }


    /*
     nonsynonymous	0	Variants result in a codon coding for a different amino acid (missense) and an amino acid codon to a stop codon (stopgain) and a stop codon to an amino acid codon (stoplos)
     synonymous	1
     splicing	2	variant is within 2-bp of a splicing junction (use -splicing_threshold to change this)
     ncRNA	3	variant overlaps a transcript without coding annotation in the gene definition (see Notes below for more explanation)
     5UTR	4	variant overlaps a 5' untranslated region
     3UTR	5	variant overlaps a 3' untranslated region
     intronic	6	variant overlaps an intron
     upstream	7	variant overlaps 1-kb region upstream of transcription start site
     downstream	8	variant overlaps 1-kb region downtream of transcription end site (use -neargene to change this)
     intergenic	9	variant is in intergenic region
     *
     */
    public void calculateAminoAcidChange(GeneFeature gf, char ref, char alt, int absPos, int pos2CondingEnd, byte[] errorCode) {
        // 优化：缓存 CodonTable 到局部变量
        java.util.Map<String, Character> codonMap = CodonTable.INSTANCE.codonMap;

        int relativeCodingStartPosIncDNA = adjustPositionForIndels(gf.relativeCodingStartPos);
        int relativeCodingStartPosInRef = gf.relativeCodingStartPos;
        StringBuilder info = new StringBuilder(":c.");

        int incodonIndex = normalizeCodonIndex(relativeCodingStartPosIncDNA % CODON_LENGTH);
        int curCodonStart = relativeCodingStartPosIncDNA - incodonIndex;

        //start with 0
        info.append(relativeCodingStartPosIncDNA + 1);
        info.append(ref);
        info.append('>');
        info.append(alt);
        if (mRnaSequence == null) {
            // System.out.println("The Transcript " + refID + " has no sequence data so the variant at site "+absPos+ " have no detailed coding change information");
            //Warning. not sure this is opproperate or not
            errorCode[0] = 1;
            //info.append(":exonic");
            gf.sequencePos = info.toString();
            return;
        }

        curCodonStart += codingStartRelativeSiteInSequence;
        // 优化：使用提取的方法计算偏移
        int shiftBpDel = calculateShiftBpDel(relativeCodingStartPosIncDNA);
        int shiftBpIns = calculateShiftBpIns(relativeCodingStartPosIncDNA);
        curCodonStart -= shiftBpDel;
        curCodonStart += shiftBpIns;

        //warning: by default it is 4. but this mixed the synonymous and unmapped varaint
        if (curCodonStart < 0) {
            //warning: this mixed the synonymous and unmapped varaint
            //info.append(":exonic");
            gf.sequencePos = info.toString();
            return;
        }

        String codon;
        curCodonStart += CODON_LENGTH;
        if (curCodonStart > mRnaSequence.length()) {
            errorCode[0] = 2;
            gf.sequencePos = info.toString();
            return;
        }

        //mRnaSequence actually saved the cDNA sequence
        codon = mRnaSequence.substring(curCodonStart - CODON_LENGTH, curCodonStart).toUpperCase();

        //similar format c.G807A:p.Q269Q
        if (codon.charAt(incodonIndex) != ref) {
            errorCode[0] = 3;
            gf.sequencePos = info.toString();
            return;
        }

        // 优化：使用提取的方法获取氨基酸
        char refP = getAminoAcid(codon, codonMap);
        if (refP == STOP_CODON && pos2CondingEnd > CODON_LENGTH) {
            errorCode[0] = 4;
            gf.sequencePos = info.toString();
            return;
        }

        info.append(":p.").append(refP);
        int codonIndex = relativeCodingStartPosInRef / CODON_LENGTH + 1;

        // 优化：使用 StringBuilder 修改密码子
        StringBuilder sb = new StringBuilder(codon);
        sb.setCharAt(incodonIndex, alt);
        codon = sb.toString().toUpperCase();
        char altP = getAminoAcid(codon, codonMap);

        info.append(codonIndex).append(altP);

        // 优化：简化条件判断
        if (altP == UNKNOWN_AMINO_ACID || refP == UNKNOWN_AMINO_ACID) {
            gf.typeID = VarGeneFeatureType.EXONIC.index;
        } else if (refP == altP) {
            gf.typeID = VarGeneFeatureType.SYNONYMOUS.index;
        } else if (codonIndex == 1 && refP == START_CODON_MET) {
            gf.typeID = VarGeneFeatureType.START_LOSS.index;
        } else if (refP != STOP_CODON && altP != STOP_CODON) {
            gf.typeID = VarGeneFeatureType.MISSENSE.index;
        } else if (refP != STOP_CODON) {
            gf.typeID = VarGeneFeatureType.STOP_GAINED.index;
        } else {
            gf.typeID = VarGeneFeatureType.STOP_LOSS.index;
        }
        gf.sequencePos = info.toString();
    }

    public void calculateAminoAcidChangeMulti(GeneFeature gf, boolean isforward, String ref, String alt, int startPos, int pos2CondingEnd, byte[] errorCode) {
        // 优化：缓存 CodonTable 到局部变量
        java.util.Map<String, Character> codonMap = CodonTable.INSTANCE.codonMap;

        int relativeCodingStartPosIncDNA = adjustPositionForIndels(gf.relativeCodingStartPos);
        int relativeCodingStartPosInRef = gf.relativeCodingStartPos;
        StringBuilder annot = new StringBuilder();
        StringBuilder info = new StringBuilder();

        int incodonStart = normalizeCodonIndex(relativeCodingStartPosIncDNA % CODON_LENGTH);
        int curCodonStart = relativeCodingStartPosIncDNA - incodonStart;

        //start with 0
        annot.append(relativeCodingStartPosIncDNA + 1);

        if (mRnaSequence == null) {
            annot.append(ref);
            annot.append('>');
            annot.append(alt);
            // System.out.println("The Transcript " + refID + " has no sequence data so the variant at site "+absPos+ " have no detailed coding change information");
            //Warning. not sure this is opproperate or not
            errorCode[0] = 1;
            // annot.append(":exonic");
            gf.sequencePos = annot.toString();
            return;
        }

        /* //Strange! When I enable the following code, I met a lot of reference allele mistached variants
         if (delSites != null) {
         shiftBpDel = Arrays.binarySearch(delSites, curCodonStart + codingStartRelativeSiteInSequence);
         if (shiftBpDel < 0) {
         shiftBpDel = -shiftBpDel - 1;
         }
         //because the referenc genome has deletions, we should shif the relative CDNA positions
         }

         if (insSites != null) {
         shiftBpIns = Arrays.binarySearch(insSites, curCodonStart + codingStartRelativeSiteInSequence);
         if (shiftBpIns < 0) {
         shiftBpIns = -shiftBpIns - 1;
         }
         }
         */
        curCodonStart += codingStartRelativeSiteInSequence;
        // 优化：使用提取的方法计算偏移
        int shiftBpDel = calculateShiftBpDel(relativeCodingStartPosIncDNA);
        int shiftBpIns = calculateShiftBpIns(relativeCodingStartPosIncDNA);
        curCodonStart -= shiftBpDel;
        curCodonStart += shiftBpIns;

        //warning: by default it is 4. but this mixed the synonymous and unmapped varaint
        if (curCodonStart < 0) {
            annot.append(ref).append('>').append(alt);
            gf.sequencePos = annot.toString();
            return;
        }

        String codon;
        String changedSeq1;
        StringBuilder sb = new StringBuilder();

        int accumlateSizeNum = 0, totalLen = ref.length();
        int totalEnd = incodonStart + totalLen;
        int incodonEnd = Math.min(totalEnd, CODON_LENGTH);
        byte minID = Byte.MAX_VALUE;
        String tmpRef, tmpAlt;
        curCodonStart += CODON_LENGTH;
        while (accumlateSizeNum < totalLen) {
            annot.append("c.");
            if (curCodonStart <= mRnaSequence.length()) {
                //mRnaSequence acually saved the cDNA sequence
                codon = mRnaSequence.substring(curCodonStart - CODON_LENGTH, curCodonStart).toUpperCase();
            } else {
                errorCode[0] = 2;
                //warning: this mixed the synonymous and unmapped varaint
                annot.append(ref);
                annot.append('>');
                annot.append(alt);
                annot.append(":exonic");
                minID = VarGeneFeatureType.EXONIC.index;
                annot.append('&');
                break;
            }
            changedSeq1 = codon.substring(incodonStart, incodonEnd);

            sb.delete(0, sb.length());
            //fill the unknown sequence variants
            for (int t = 0; t < (incodonEnd - incodonStart); t++) {
                if (ref.charAt(t + accumlateSizeNum) == '.') {
                    sb.append(changedSeq1.charAt(t));
                } else {
                    sb.append(ref.charAt(t + accumlateSizeNum));
                }
            }
            tmpRef = sb.toString();

            sb.delete(0, sb.length());
            int len = alt.length();
            for (int t = 0; t < (incodonEnd - incodonStart); t++) {
                if (t + accumlateSizeNum >= len) {
                    break;
                }
                if (alt.charAt(t + accumlateSizeNum) == '.') {
                    sb.append(changedSeq1.charAt(t));
                } else {
                    sb.append(alt.charAt(t + accumlateSizeNum));
                }
            }
            tmpAlt = sb.toString();

            annot.append(tmpRef);
            annot.append('>');
            annot.append(tmpAlt);
            //similar format c.G807A:p.Q269Q
            if (!changedSeq1.equals(tmpRef)) {
                //logger.warn("The reference alleles in the sample data and database are not identical at site " + absPos + " on " + refID + " of " + geneSym);
                errorCode[0] = 3;
                //System.out.println("The reference alleles in the sample data and database are not identical at site " + absPos + " on " + refID + " of " + geneSym);
                //Warning. not sure this is opproperate or not

                //annot.append(":exonic");
                gf.sequencePos = annot.toString();
                return;
            } else {
                char refP = '?';
                char altP = '?';

                // 优化：使用提取的方法获取氨基酸
                refP = getAminoAcid(codon, codonMap);
                if (refP == STOP_CODON && pos2CondingEnd > CODON_LENGTH) {
                    errorCode[0] = 4;
                    gf.sequencePos = annot.toString();
                    return;
                }

                annot.append(":p.").append(refP);
                int codonIndex = relativeCodingStartPosInRef / CODON_LENGTH + 1;

                // 优化：使用 StringBuilder 修改密码子
                sb.setLength(0);
                sb.append(codon);
                for (int t = 0; t < tmpAlt.length(); t++) {
                    sb.setCharAt(incodonStart + t, tmpAlt.charAt(t));
                }
                codon = sb.toString().toUpperCase();
                altP = getAminoAcid(codon, codonMap);
                annot.append(codonIndex).append(altP);


                annot.append(":");
                if (altP == '?' || refP == '?') {
                    gf.typeID = VarGeneFeatureType.EXONIC.index;
                    gf.sequencePos = info.toString();
                } else if (refP == altP) {
                    annot.append("synonymous");
                    minID = VarGeneFeatureType.SYNONYMOUS.index;

                    // return new GeneFeature(GlobalManager.VarFeatureIDMap.get("synonymous"), info.toString());
                } else {
                    if (codonIndex == 1 && refP == 'M') {
                        annot.append("startloss");
                        minID = VarGeneFeatureType.STOP_LOSS.index;

                    } else if (refP != '*' && altP != '*') {
                        annot.append("missense");

                        minID = VarGeneFeatureType.MISSENSE.index;

                        //return new GeneFeature(GlobalManager.VarFeatureIDMap.get("missense"), info.toString());
                    } else if (refP != '*') {
                        annot.append("stopgain");
                        minID = VarGeneFeatureType.STOP_GAINED.index;
                        // return new GeneFeature(GlobalManager.VarFeatureIDMap.get("stopgain"), info.toString());
                    } else {
                        annot.append("stoploss");
                        minID = VarGeneFeatureType.STOP_LOSS.index;
                        //  return new GeneFeature(GlobalManager.VarFeatureIDMap.get("stoploss"), info.toString());
                    }
                }
            }
            //next run
            curCodonStart += CODON_LENGTH;
            accumlateSizeNum += (incodonEnd - incodonStart);
            relativeCodingStartPosInRef += CODON_LENGTH;
            //must start at o
            incodonStart = 0;
            incodonEnd = totalLen - accumlateSizeNum;
            incodonEnd = Math.min(incodonEnd, CODON_LENGTH);
            annot.append('&');
            info.append('&');
        }


        gf.typeID = minID;
        gf.sequencePos += annot.substring(0, annot.length() - 1);


    }

    public int calculateAminoAcidIndex(int relativeCodingStartPosInRef) {
        // 优化：使用提取的方法
        int relativeCodingStartPosIncDNA = adjustPositionForIndels(relativeCodingStartPosInRef);

        int incodonIndex = normalizeCodonIndex(relativeCodingStartPosIncDNA % CODON_LENGTH);
        return incodonIndex;
    }

    //Nameing regulation
//http://varnomen.hgvs.org/recommendations/DNA/variant/deletion/
    public void calculateAminoAcidDeletion(GeneFeature gf, String ref, String alt, int delSeqLen) {
        // 优化：缓存 CodonTable 到局部变量
        java.util.Map<String, Character> codonMap = CodonTable.INSTANCE.codonMap;

        int relativeCodingStartPosIncDNA = adjustPositionForIndels(gf.relativeCodingStartPos);


        String delSeq = null;
        StringBuilder info = new StringBuilder(":c.");
        if (alt.endsWith("-")) {
            //forward sequence
            relativeCodingStartPosIncDNA = relativeCodingStartPosIncDNA + (ref.length() - delSeqLen);
            info.append(relativeCodingStartPosIncDNA);
            if (delSeqLen > 1) {
                info.append("_").append(relativeCodingStartPosIncDNA + ref.length());
            }
            info.append("del");
            delSeq = ref.substring(ref.length() - delSeqLen);
            info.append(delSeq);
        } else if (alt.startsWith("-")) {
            //reverse sequence
            //info.append('?');
            //use the last char
            //GA/ -A
            info.append(relativeCodingStartPosIncDNA);
            if (delSeqLen > 1) {
                info.append("_").append(relativeCodingStartPosIncDNA + delSeqLen - 1);
            }
            info.append("del");
            delSeq = ref.substring(0, delSeqLen);
            info.append(delSeq);
        } else {
            info.append(relativeCodingStartPosIncDNA);
            if (delSeqLen > 1) {
                info.append("_").append(relativeCodingStartPosIncDNA + delSeqLen - 1);
            }
            info.append("del");
            info.append(alt);
        }

        if (delSeq == null) {
            return;
        }

        if (mRnaSequence == null) {
            // System.out.println("The Transcript " + refID + " has no sequence data so the variant at site "+absPos+ " have no detailed coding change information");
            //Warning. not sure this is opproperate or not
            //info.append(":exonic");
            gf.sequencePos = info.toString();
            return;
        }
        int incodonIndex = normalizeCodonIndex(relativeCodingStartPosIncDNA % CODON_LENGTH);
        int curCodonStart = relativeCodingStartPosIncDNA - incodonIndex;

        curCodonStart += codingStartRelativeSiteInSequence;
        // 优化：使用提取的方法计算偏移
        int shiftBpDel = calculateShiftBpDel(relativeCodingStartPosIncDNA);
        int shiftBpIns = calculateShiftBpIns(relativeCodingStartPosIncDNA);
        curCodonStart -= shiftBpDel;
        curCodonStart += shiftBpIns;

        if (curCodonStart < 0) {
            //warning: this mixed the synonymous and unmapped varaint
            //info.append(":exonic");
            gf.sequencePos = info.toString();
            return;
        }
        DList<String> orgCodons = DList.init();
        DList<String> shiftedCodons = DList.init();
        String codon, shiftedCodon;
        curCodonStart += CODON_LENGTH;
        int incLen = 0;

        // 优化：提取密码子长度常量
        while ((incLen < (incodonIndex + delSeqLen)) && (curCodonStart + incLen < mRnaSequence.length())) {
            codon = mRnaSequence.substring(curCodonStart - CODON_LENGTH + incLen, curCodonStart + incLen).toUpperCase();
            orgCodons.add(codon);
            incLen += CODON_LENGTH;
        }

        if (curCodonStart <= mRnaSequence.length()) {
            shiftedCodon = mRnaSequence.substring(curCodonStart - CODON_LENGTH, curCodonStart - CODON_LENGTH + incodonIndex);
            if (shiftedCodon.length() + delSeqLen < CODON_LENGTH) {
                shiftedCodon += delSeq.toUpperCase();
            } else {
                incLen = CODON_LENGTH - shiftedCodon.length();
                shiftedCodon += delSeq.substring(0, incLen);
                shiftedCodons.add(shiftedCodon);
                for (incLen = incLen + CODON_LENGTH; incLen < delSeqLen; incLen += CODON_LENGTH) {
                    shiftedCodons.add(delSeq.substring(incLen - CODON_LENGTH, incLen));
                }
                incLen -= CODON_LENGTH;
                shiftedCodon = delSeq.substring(incLen);
            }
            incLen = curCodonStart + incodonIndex - shiftedCodon.length();
            if (incLen < mRnaSequence.length()) {
                shiftedCodon += mRnaSequence.substring(curCodonStart - CODON_LENGTH + incodonIndex, incLen);
                shiftedCodons.add(shiftedCodon);
                if (delSeqLen % CODON_LENGTH != 0) {
                    incLen += CODON_LENGTH;
                    while (incLen <= mRnaSequence.length()) {
                        shiftedCodon = mRnaSequence.substring(incLen - CODON_LENGTH, incLen);
                        shiftedCodons.add(shiftedCodon);
                        incLen += CODON_LENGTH;
                    }
                }
            }
        } else {
            //warning: this mixed the synonymous and unmapped varaint
            //info.append(":exonic");
            gf.sequencePos = info.toString();
            return;
        }

        /*
         //ignore this, sometimes ref is not avaible for indels
         if (codon.charAt(incodonIndex) != ref) {
         System.out.println("The reference alleles in the sample data and database are not identical at site " + absPos + " on " + refID + " of " + geneSym);
         //Warning. not sure this is opproperate or not
         return new GeneFeature(VarGeneFeatureType.EXONIC.index, info.toString());
         }
         *
         */
        // 优化：使用提取的方法获取氨基酸
        info.append(":p.");
        int codonIndex = relativeCodingStartPosIncDNA / CODON_LENGTH + 1;
        info.append(codonIndex);

        for (String codon1 : orgCodons) {
            Character refP = getAminoAcid(codon1, codonMap);
            if (refP == UNKNOWN_AMINO_ACID) {
                logger.error("Unknown code for " + codon1);
            }
            info.append(refP);
        }

        info.append("del");
        boolean hasStopCodon = false;
        for (String codon1 : shiftedCodons) {
            Character altP = getAminoAcid(codon1, codonMap);
            if (altP == UNKNOWN_AMINO_ACID) {
                logger.error("Unknown code for " + codon1);
            } else if (altP == STOP_CODON) {
                info.append(altP);
                hasStopCodon = true;
                break;
            } else {
                info.append(altP);
            }
        }


        gf.sequencePos = info.toString();
        // 优化：使用常量
        gf.typeID = (delSeqLen % CODON_LENGTH == 0)
                ? VarGeneFeatureType.NON_FRAME_SHIFT.index
                : VarGeneFeatureType.FRAME_SHIFT.index;


    }

    //note:     relativeCodingStartPos is also deleted
    public void calculateAminoAcidDeletionAtRightTail(GeneFeature gf, String ref, String alt, int delSeqLen, int refGenomeEndPos) {
        // 优化：缓存 CodonTable 到局部变量
        java.util.Map<String, Character> codonMap = CodonTable.INSTANCE.codonMap;

        int relativeCodingStartPosIncDNA = adjustPositionForIndels(gf.relativeCodingStartPos);
        int incodonIndex = normalizeCodonIndex(relativeCodingStartPosIncDNA % CODON_LENGTH);
        int curCodonStart = relativeCodingStartPosIncDNA - incodonIndex;

        StringBuilder info = new StringBuilder(":c.");

        if (alt.endsWith("-")) {
            //forward sequence
            int s = ref.length() - delSeqLen - 1;
            if (s >= 0) {
                info.append(ref.charAt(s));
            }
            info.append(relativeCodingStartPosIncDNA + (ref.length() - delSeqLen));
            info.append("del-");
            info.append(ref.substring(ref.length() - delSeqLen));
        } else {
            //reverse sequence
            //info.append('?');
            info.append(ref.charAt(0));
            info.append(relativeCodingStartPosIncDNA - (ref.length() - delSeqLen));
            info.append("del");
            info.append(ref, 0, delSeqLen);
            info.append("-");
        }

        if (mRnaSequence == null) {
            // System.out.println("The Transcript " + refID + " has no sequence data so the variant at site "+absPos+ " have no detailed coding change information");
            //Warning. not sure this is opproperate or not
            //info.append(":exonic");
            gf.sequencePos = info.toString();
            return;
        }

        /*
         if (codingStartRelativeSiteInSequence >= 0&&geneSym.equals("KIF1B")) {
         StringBuilder protSeq = new StringBuilder();
         for (int i = codingStartRelativeSiteInSequence; i < mRnaSequence.length(); i += 3) {
         String codon1 = mRnaSequence.substring(i, i + 3);
         protSeq.append(CodonTable.INSTANCE.codonMap.get(codon1));
         }
         System.out.println(protSeq.toString());
         }
         *
         */
        curCodonStart += codingStartRelativeSiteInSequence;
        // 优化：使用提取的方法计算偏移
        int shiftBpDel = calculateShiftBpDel(relativeCodingStartPosIncDNA);
        int shiftBpIns = calculateShiftBpIns(relativeCodingStartPosIncDNA);
        curCodonStart -= shiftBpDel;
        curCodonStart += shiftBpIns;

        if (curCodonStart < 0) {
            gf.sequencePos = info.toString();
            return;
        }

        String codon;
        curCodonStart += CODON_LENGTH;
        if (curCodonStart > mRnaSequence.length()) {
            gf.sequencePos = info.toString();
            return;
        }

        codon = mRnaSequence.substring(curCodonStart - CODON_LENGTH, curCodonStart).toUpperCase();
        {
            int codonIndex = relativeCodingStartPosIncDNA / CODON_LENGTH + 1;
            // 优化：使用提取的方法获取氨基酸
            char refP = getAminoAcid(codon, codonMap);

            info.append(":p.").append(refP).append(codonIndex).append("del");

            // 优化：使用常量并简化条件判断
            if (refP == STOP_CODON || refGenomeEndPos >= codingEnd) {
                info.append(UNKNOWN_AMINO_ACID);
                gf.typeID = (strand == '+')
                        ? VarGeneFeatureType.STOP_LOSS.index
                        : VarGeneFeatureType.START_LOSS.index;
            } else {
                gf.typeID = (delSeqLen % CODON_LENGTH == 0)
                        ? VarGeneFeatureType.NON_FRAME_SHIFT.index
                        : VarGeneFeatureType.FRAME_SHIFT.index;
            }
            gf.sequencePos = info.toString();

//            if (delSeqLen % 3 == 0) {
//                info.append(":nonframeshift");
//                return new GeneFeature(GlobalManager.VarFeatureIDMap.get("nonframeshift"), info.toString());
//            } else {
//                //if (alt.startsWith("-"))
//
//                int startCheckSite = 0;
//                StringBuilder altSB = new StringBuilder();
//                if (alt.endsWith("-")) {
//                    //if this is a forward strand
//                    //but it looks like the same as the reverse
//                    switch (incodonIndex) {
//                        case 2:
//                            startCheckSite = 1;
//                            break;
//                        case 1:
//                            info.append('?');
//                            startCheckSite = 2;
//                            break;
//                        case 0:
//                            startCheckSite = 0;
//                            break;
//                        default:
//                            break;
//                    }
//                    altSB.append(ref.substring(ref.length() - delSeqLen));
//                } else {
//                    switch (incodonIndex) {
//                        case 2:
//                            startCheckSite = 1;
//                            break;
//                        case 1:
//                            info.append('?');
//                            startCheckSite = 2;
//                            break;
//                        case 0:
//                            startCheckSite = 0;
//                            break;
//                        default:
//                            break;
//                    }
//                    altSB.append(ref.substring(0, delSeqLen));
//                }
//
//                for (int i = startCheckSite; i < delSeqLen; i += 3) {
//                    if (i + 3 > altSB.length()) {
//                        //Unspecified or unknown amino acid
//                        info.append('?');
//                        break;
//                    }
//                    codon = altSB.substring(i, i + 3).toUpperCase();
//                    if (CodonTable.INSTANCE.codonMap.containsKey(codon)) {
//                        altP = CodonTable.INSTANCE.codonMap.get(codon);
//                        if (altP == '*') {
//                            hasStopLoss = true;
//
//                        }
//                        info.append(altP);
//                    }
//                }
//                if (hasStopLoss) {
//                    info.append(":stoploss");
//                    return new GeneFeature(GlobalManager.VarFeatureIDMap.get("stoploss"), info.toString());
//                } else {
//                    info.append(":frameshift");
//                    return new GeneFeature(GlobalManager.VarFeatureIDMap.get("frameshift"), info.toString());
//                }
//
//            }
        }
    }

    public void calculateAminoAcidDeletionAtLeftTail(GeneFeature gf, String ref, String alt, int delSeqLen, int refGenomeEndPos) {
        // 优化：缓存 CodonTable 到局部变量
        java.util.Map<String, Character> codonMap = CodonTable.INSTANCE.codonMap;

        int relativeCodingStartPosIncDNA = adjustPositionForIndels(gf.relativeCodingStartPos);
        int incodonIndex = normalizeCodonIndex(relativeCodingStartPosIncDNA % CODON_LENGTH);
        int curCodonStart = relativeCodingStartPosIncDNA - incodonIndex;

        StringBuilder info = new StringBuilder(":c.");

        if (alt.endsWith("-")) {
            //forward sequence
            int s = ref.length() - delSeqLen - 1;
            if (s >= 0) {
                info.append(ref.charAt(s));
            }
            info.append(relativeCodingStartPosIncDNA + (ref.length() - delSeqLen));
            info.append("del-");
            info.append(ref.substring(ref.length() - delSeqLen));
        } else {
            //reverse sequence
            //info.append('?');
            info.append(ref.charAt(0));
            info.append(relativeCodingStartPosIncDNA - (ref.length() - delSeqLen));
            info.append("del");
            info.append(ref.substring(0, delSeqLen));
            info.append("-");
        }

        if (mRnaSequence == null) {
            // System.out.println("The Transcript " + refID + " has no sequence data so the variant at site "+absPos+ " have no detailed coding change information");
            //Warning. not sure this is opproperate or not
            //info.append(":exonic");
            gf.sequencePos = info.toString();
            return;
        }

        /*
         if (codingStartRelativeSiteInSequence >= 0&&geneSym.equals("KIF1B")) {
         StringBuilder protSeq = new StringBuilder();
         for (int i = codingStartRelativeSiteInSequence; i < mRnaSequence.length(); i += 3) {
         String codon1 = mRnaSequence.substring(i, i + 3);
         protSeq.append(CodonTable.INSTANCE.codonMap.get(codon1));
         }
         System.out.println(protSeq.toString());
         }
         *
         */
        curCodonStart += codingStartRelativeSiteInSequence;
        // 优化：使用提取的方法计算偏移
        int shiftBpDel = calculateShiftBpDel(relativeCodingStartPosIncDNA);
        int shiftBpIns = calculateShiftBpIns(relativeCodingStartPosIncDNA);
        curCodonStart -= shiftBpDel;
        curCodonStart += shiftBpIns;

        if (curCodonStart < 0) {
            gf.sequencePos = info.toString();
            return;
        }

        String codon;
        curCodonStart += CODON_LENGTH;
        if (curCodonStart > mRnaSequence.length()) {
            gf.sequencePos = info.toString();
            return;
        }

        codon = mRnaSequence.substring(curCodonStart - CODON_LENGTH, curCodonStart).toUpperCase();
        {
            int codonIndex = relativeCodingStartPosIncDNA / CODON_LENGTH + 1;
            // 优化：使用提取的方法获取氨基酸
            char refP = getAminoAcid(codon, codonMap);

            info.append(":p.").append(refP).append(codonIndex).append("del");

            // 优化：使用常量并简化条件判断
            if (refP == START_CODON_MET || refGenomeEndPos < codingStart) {
                info.append(UNKNOWN_AMINO_ACID);
                gf.typeID = (strand == '+')
                        ? VarGeneFeatureType.START_LOSS.index
                        : VarGeneFeatureType.STOP_LOSS.index;
            } else {
                gf.typeID = (delSeqLen % CODON_LENGTH == 0)
                        ? VarGeneFeatureType.NON_FRAME_SHIFT.index
                        : VarGeneFeatureType.FRAME_SHIFT.index;
            }
            gf.sequencePos = info.toString();
        }
    }

    public void calculateAminoAcidInsertion(GeneFeature gf, String ref, String alt) {
        // 优化：缓存 CodonTable 到局部变量
        Map<String, Character> codonMap = CodonTable.INSTANCE.codonMap;

        int relativeCodingStartPosIncDNA = adjustPositionForIndels(gf.relativeCodingStartPos);

        int insSeqLen = alt.length() - ref.length();
        String instSeq;
        StringBuilder info = new StringBuilder(":c.");

        if (alt.endsWith("+")) {
            //the format will be like TC/AGC++
            //reverse sequence
            //unknown sequence
            //info.append('?');
            //use the reverse
            //c.51_52insGAGA

            info.append(relativeCodingStartPosIncDNA - 1);
            info.append('_');
            info.append(relativeCodingStartPosIncDNA);
            info.append("ins");
            instSeq = alt.substring(0, alt.length() - ref.length());
            info.append(instSeq);

        } else {
            //ensure the insertion is ahead of relativeCodingStartPosIncDNA.
            //the format will be like CT/++CGA
            relativeCodingStartPosIncDNA = relativeCodingStartPosIncDNA + ref.length();
            info.append(relativeCodingStartPosIncDNA - 1);
            info.append('_');
            info.append(relativeCodingStartPosIncDNA);
            info.append("ins");
            instSeq = alt.substring(ref.length());
            info.append(instSeq);
        }

        if (mRnaSequence == null) {
            // System.out.println("The Transcript " + refID + " has no sequence data so the variant at site "+absPos+ " have no detailed coding change information");
            //Warning. not sure this is opproperate or not
            //info.append(":exonic");
            gf.sequencePos = info.toString();
            return;
        }

        int incodonIndex = normalizeCodonIndex(relativeCodingStartPosIncDNA % CODON_LENGTH);
        int curCodonStart = relativeCodingStartPosIncDNA - incodonIndex;
        /*
         if (this.refID.equals("NM_133497") && absPos == 2707921) {
         int sss = 0;
         }
         */
        curCodonStart += codingStartRelativeSiteInSequence;
        // 优化：使用提取的方法计算偏移
        int shiftBpDel = calculateShiftBpDel(relativeCodingStartPosIncDNA);
        int shiftBpIns = calculateShiftBpIns(relativeCodingStartPosIncDNA);
        curCodonStart -= shiftBpDel;
        curCodonStart += shiftBpIns;

        if (curCodonStart < 0) {
            gf.sequencePos = info.toString();
            return;
        }

        String codon;
        curCodonStart += CODON_LENGTH;

        int inc;
        String orgCodon, shiftedCodon, index;
        DList<String> shiftedCodons = DList.init();
        if (curCodonStart > mRnaSequence.length()) {
            gf.sequencePos = info.toString();
            return;
        }
        orgCodon = mRnaSequence.substring(curCodonStart - CODON_LENGTH, curCodonStart);

        shiftedCodon = mRnaSequence.substring(curCodonStart - CODON_LENGTH, curCodonStart - CODON_LENGTH + incodonIndex);
        if (shiftedCodon.length() + instSeq.length() < CODON_LENGTH) {
            shiftedCodon += instSeq;
        } else {
            inc = CODON_LENGTH - shiftedCodon.length();

            shiftedCodon += instSeq.substring(0, inc);
            shiftedCodons.add(shiftedCodon);
            for (inc = inc + CODON_LENGTH; inc < insSeqLen; inc += CODON_LENGTH) {
                shiftedCodons.add(instSeq.substring(inc - CODON_LENGTH, inc));
            }
            inc -= CODON_LENGTH;
            shiftedCodon = instSeq.substring(inc);

        }
        inc = curCodonStart + incodonIndex - shiftedCodon.length();
        if (inc < mRnaSequence.length()) {
            shiftedCodon += mRnaSequence.substring(curCodonStart - CODON_LENGTH + incodonIndex, inc);
            shiftedCodons.add(shiftedCodon);
            if (insSeqLen % CODON_LENGTH != 0) {
                inc += CODON_LENGTH;
                while (inc <= mRnaSequence.length()) {
                    shiftedCodon = mRnaSequence.substring(inc - CODON_LENGTH, inc);
                    shiftedCodons.add(shiftedCodon);
                    inc += CODON_LENGTH;
                }
            }
        }

//        if (insSeqLen % 3 == 0) {
//            if (incodonIndex == 0) {
//                for (int i = 3; i < insSeqLen; i += 3) {
//                    shiftedCodons.add(insSeq.substring(i - 3, i));
//                }
//            } else {
//                shiftedCodon = mRnaSequence.substring(curCodonStart - 3, curCodonStart - 3 + incodonIndex);
//                if (insSeq.length() > incodonIndex + 1) {
//                    shiftedCodon += insSeq.substring(0, incodonIndex + 1);
//                    shiftedCodons.add(shiftedCodon);
//                    for (int i = incodonIndex + 4; i < insSeqLen; i += 3) {
//                        shiftedCodons.add(insSeq.substring(i - 3, i));
//                    }
//                    if (incodonIndex != 0) {
//                        shiftedCodons.add(insSeq.substring(insSeq.length() - incodonIndex, insSeq.length()));
//                        shiftedCodons.add(mRnaSequence.substring(curCodonStart - 3 + incodonIndex, curCodonStart));
//                        shiftedCodons.add(shiftedCodon);
//                    }
//                }
//            }
//        } else {
//            if (incodonIndex == 0) {
//                shiftedCodon = mRnaSequence.substring(curCodonStart - 3, curCodonStart - 3 + incodonIndex);
//                if (insSeqLen < 3 - incodonIndex) {
//                    shiftedCodon += insSeq;
//                    shiftedCodon += mRnaSequence.substring(curCodonStart - 3 + insSeqLen, curCodonStart);
//                } else {
//                    shiftedCodon += insSeq.substring(0, 3 - incodonIndex);
//                }
//                shiftedCodons.add(shiftedCodon);
//
//                if (insSeqLen > 3 - incodonIndex) {
//                    int inc = 3 - incodonIndex + 3;
//                    for (; inc < insSeqLen; inc += 3) {
//                        shiftedCodons.add(insSeq.substring(inc - 3, inc));
//                    }
//                    shiftedCodon = insSeq.substring(inc - 3);
//                    shiftedCodon += mRnaSequence.substring(curCodonStart - 3, curCodonStart - 3 + incodonIndex);
//                    shiftedCodons.add(shiftedCodon);
//                    inc = 3;
//                    while (curCodonStart + inc + incodonIndex <= mRnaSequence.length()) {
//                        shiftedCodon = mRnaSequence.substring(curCodonStart + inc + incodonIndex - 3, curCodonStart + inc + incodonIndex);
//                        shiftedCodons.add(shiftedCodon);
//                        inc += 3;
//                    }
//                }
//            }
//        }
//        if (curCodonStart <= mRnaSequence.length()) {
//            codon = mRnaSequence.substring(curCodonStart - 3, curCodonStart).toUpperCase();
//        } else {
//            //warning: this mixed the synonymous and unmapped varaint
//            //info.append(":exonic");
//            gf.sequencePos = info.toString();
//            return;
//        }
        /*
         //ignore this, sometimes ref is not avaible for indels
         if (codon.charAt(incodonIndex) != ref) {
         System.out.println("The reference alleles in the sample data and database are not identical at site " + absPos + " on " + refID + " of " + geneSym);
         //Warning. not sure this is opproperate or not
         return new GeneFeature(VarGeneFeatureType.EXONIC.index, info.toString());
         }
         */
        // 优化：使用提取的方法获取氨基酸
        info.append(":p.");
        int codonIndex = relativeCodingStartPosIncDNA / CODON_LENGTH + 1;
        info.append(codonIndex);

        Character refP = getAminoAcid(orgCodon, codonMap);
        if (refP == UNKNOWN_AMINO_ACID) {
            logger.error("Unknown code for " + orgCodon);
        }
        info.append(refP).append("ins");

        for (String codon1 : shiftedCodons) {
            Character altP = getAminoAcid(codon1, codonMap);
            if (altP == UNKNOWN_AMINO_ACID) {
                logger.error("Unknown code for " + codon1);
            } else if (altP == STOP_CODON) {
                info.append(altP);
                break;
            } else {
                info.append(altP);
            }
        }


        gf.sequencePos = info.toString();
        // 优化：使用常量
        gf.typeID = (insSeqLen % CODON_LENGTH == 0)
                ? VarGeneFeatureType.NON_FRAME_SHIFT.index
                : VarGeneFeatureType.FRAME_SHIFT.index;

    }

    /**
     * 从 VCF 式 {@code ref}/{@code alt} 识别全转录本结构变异类别；无法识别时返回 {@code null}（例如均为 {@code "."}）。
     */
    private static Byte resolveWholeTranscriptSvType(String ref, String alt) {
        String a = alt == null ? "" : alt.trim().toUpperCase(Locale.ROOT);
        if (a.isEmpty() || ".".equals(a)) {
            a = ref == null ? "" : ref.trim().toUpperCase(Locale.ROOT);
        }
        if (a.isEmpty() || ".".equals(a)) {
            return null;
        }
        if (a.contains("<INV")) {
            return VarGeneFeatureType.INV_ALL.getFeatureID();
        }
        if (a.contains("<DUP") || a.contains("<CNV")) {
            return VarGeneFeatureType.DUP_ALL.getFeatureID();
        }
        if (a.contains("<DEL")) {
            return VarGeneFeatureType.DEL_ALL.getFeatureID();
        }
        return null;
    }


}
