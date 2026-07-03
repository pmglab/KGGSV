package edu.sysu.pmglab.kggsv.setting.command;

import edu.sysu.pmglab.sdfa.input.vcf.quantitycontrol.genotype.DPJointFilter;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.bytecode.StringSplitter;
import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.commandparser.converter.IConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.container.indexable.IndexableMap;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.intervaltree.inttree.IntIntervalTree;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.function.filter.Filter;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.*;
import edu.sysu.pmglab.kggsv.task.merge.gene.IndividualForGeneCenteredMerge;
import edu.sysu.pmglab.kggsv.task.merge.individual.BatchBinMergeTask;
import edu.sysu.pmglab.objectpool.ObjectFactory;
import edu.sysu.pmglab.sdfa.genome.SV;

import java.util.*;

/**
 * VCF 入参设置
 */
public class VCFQCOptions {
    @Option(names = {"--show-gty-qc-metrics", "-sgqm"},  arity = {0, 1}, description = "Show detailed QC metrics at genotype level. This option may decrease parallel computing speed due to thread synchronization.",
            documents = @DocItem(key = "Format", value = "--show-gty-qc-metrics"), group = "Quality Control Options")
    public boolean showGTY_QCMetrics = true;
    /**
     * 禁用所有质量控制参数, 此参数被传入时, 其余参数不可用, 文档也会被相应屏蔽
     */
    @Option(names = "--disable-qc", arity = {0, 1},
            description = "Disable all quality control methods.",
            group = "Quality Control Options")
    public boolean disableQC = false;
    /**
     * 根据基因型 GQ 进行质控
     */
    @Option(names = "--gty-gq", group = "Quality Control Options",
            description = {"Exclude genotypes with a minimal genotype quality (Phred Quality Score) in the 'GQ' field is < minGq.", "'0' means to disable this filter."},
            documents= {@DocItem(key = "Format", value = "--gty-gq <minGq>"),
                            @DocItem(key = "Recommended value", value = "20")})
    public int gtyGq = 20;
    /**
     * 根据基因型 DP 进行质控
     */
    @Option(names = "--gty-dp", 
            description = {"Exclude genotypes with a minimal read depth in the 'DP' field is < minDp.", "'0' means to disable this filter."},
                    group = "Quality Control Options",
                    documents = {@DocItem(key = "Format", value = "--gty-dp <minDp>"),
                            @DocItem(key = "Recommended value", value = "4")})
    public int gtyDp = 4;
    /**
     * 根据基因型 MQ 进行质控
     */
    @Option(names = "--gty-mq", 
            description = {"Exclude genotypes with a minimal RMS mapping quality in the 'MQ' field is < minMq.", "'0' means to disable this filter."},
                    group = "Quality Control Options",
                    documents = {@DocItem(key = "Format", value = "--gty-mq <minMq>"),
                            @DocItem(key = "Recommended value", value = "30")})
    public int gtyMq = 0;
    /**
     * 根据基因型 PL 进行质控
     */
    @Option(names = "--gty-pl", 
            description = {"Exclude genotypes where the second smallest normalized Phred-scaled likelihoods in the 'PL' field is < minPl. This filters out genotypes with high uncertainty.", "'0' means to disable this filter."},
                    group = "Quality Control Options",
                    documents = {@DocItem(key = "Format", value = "--gty-pl <minPl>"),
                            @DocItem(key = "Recommended value", value = "20")})
    public int gtyPl = 0;
    /**
     * 根据基因型 LPL 进行质控
     */
    @Option(names = "--gty-lpl", 
            description = {"Exclude genotypes where the second smallest local normalized Phred-scaled likelihoods in the 'LPL' field is < minLpl. This filters out genotypes with high uncertainty.", "'0' means to disable this filter."},
                    group = "Quality Control Options",
                    documents = {@DocItem(key = "Format", value = "--gty-lpl <minLpl>"),
                            @DocItem(key = "Recommended value", value = "20")})
    public int gtyLpl = 0;
    /**
     * 根据基因型 FT 进行质控
     */
    @Option(names = "--gty-ft", arity = -1,
            description = {"Exclude genotypes where the value in the 'FT' field does not match any of the specified values. Use commas to separate multiple allowed values.", "'DISABLE' means to disable this filter."},
                    group = "Quality Control Options",
                    documents = {@DocItem(key = "Format", value = "--gty-ft <string> <string> ..."),
                            @DocItem(key = "Recommended value", value = "PASS")})
    public Set<String> gtyFt = DList.wrap("DISABLE").toIndexableSet();
    /**
     * 根据 AD 值进行质控
     */
    @Option(names = "--gty-ad-hom-ref",
            description = {"Exclude genotypes with the fraction of the reads carrying reference alleles in the 'AD' fields is < minAdHomRef at a reference-allele homozygous genotype.", "'0' means to disable this filter."},
                    group = "Quality Control Options",
                    documents = {
                            @DocItem(key = "Format", value = "--gty-ad-hom-ref <minAdHomRef>"),
                            @DocItem(key = "Recommended value", value = "0.95")
                    })
    public float gtyAdHomRef = 0;
    /**
     * 根据 AD 值进行质控
     */
    @Option(names = "--gty-ad-hom-alt",
            description = {"Exclude genotypes with the fraction of the reads carrying alternative alleles in the 'AD' and 'LAD' fields is < minAdHomAlt at a alternative-allele homozygous genotype.", "'0' means to disable this filter."},
                    group = "Quality Control Options",
                    documents = {
                            @DocItem(key = "Format", value = "--gty-ad-hom-alt <minAdHomAlt>"),
                            @DocItem(key = "Recommended value", value = "0.75")
                    })
    public float gtyAdHomAlt = 0;
    /**
     * 根据 AD 值进行质控
     */
    @Option(names = "--gty-ad-het",
            description = {"Exclude genotypes with the fraction of the reads carrying alternative alleles in the 'AD' and 'LAD' fields is < minAdHet at a heterozygous genotype.", "'0' means to disable this filter."},
                    group = "Quality Control Options",
                    documents = {@DocItem(key = "Format", value = "--gty-ad-het <minAdHet>"),
                            @DocItem(key = "Recommended value", value = "0.25")})
    public float gtyAdHet = 0;
    /**
     * 根据 FS 字段进行质控
     */
    @Option(names = "--seq-fs",
            description = {"Exclude variants with the overall strand bias Phred-scaled p-value (using Fisher's exact test) per variant > maxFs."},
                    group = "Quality Control Options",
                    documents = @DocItem(key = "Format", value = "--seq-fs <minFs>"))
    public float fs = Float.MAX_VALUE;
    /**
     * 根据 MQ 字段进行质控
     */
    @Option(names = "--seq-mq", 
            description = {"Exclude variants with the minimal overall mapping quality score (Mapping Quality Score) per variant < minMq.", "'0' means to disable this filter."},
                    group = "Quality Control Options",
                    documents = {@DocItem(key = "Format", value = "--seq-mq <minMq>"),
                            @DocItem(key = "Recommended value", value = "30")})
    public float mq = 0;
    /**
     * 根据 QUAL 字段进行质控
     */
    @Option(names = "--seq-qual", 
            description = {"Exclude variants with the minimal overall sequencing quality score (Phred Quality Score) per variant < minQual.", "'0' means to disable this filter."},
                    group = "Quality Control Options",
                    documents = {@DocItem(key = "Format", value = "--seq-qual <minQual>"),
                            @DocItem(key = "Recommended value", value = "30")})
    public  float qual = 0;


    /**
     * 获取基因型质控参数
     */
    public DList<ObjectFactory<IHardCallFilter>> getGenotypeControllers() {
        if (disableQC) {
            return DList.EMPTY();
        } else {
            Map<String, ObjectFactory<IHardCallFilter>> controllers = new LinkedHashMap<>();
            if (gtyGq > 0) {
                controllers.put("GQ", () -> new GQFilter(gtyGq));
            }

            if (gtyDp > 0) {
                controllers.put("DP", () -> new DPFilter(gtyDp));
            }

            if (gtyMq > 0) {
                controllers.put("MQ", () -> new MQFilter(gtyMq));
            }

            if (gtyPl > 0) {
                controllers.put("PL", () -> new PLFilter(gtyPl));
            }

            if (gtyLpl > 0) {
                // TODO joint filter
                // controllers.put("LPL", () -> new LPLFilter(gtyLpl));
            }

            if (!gtyFt.contains("DISABLE")) {
                controllers.put("FT", () -> new FTFilter(gtyFt));
            }

//            if (!(gtyDp == 0 && gtyAdHomRef == 0 && gtyAdHomAlt == 0 && gtyAdHet == 0)) {
//                controllers.put("AD", () -> new ADFilter(gtyDp, gtyAdHomRef, gtyAdHomAlt, gtyAdHet));
                // TODO joint filter
                //  controllers.put("LAD", () -> new GenotypeLADController(gtyDp, gtyAdHomAlt, gtyAdHet));
//            }

            // 自定义规则
            if (controllers.isEmpty()) {
                return DList.EMPTY();
            } else {
                DList<ObjectFactory<IHardCallFilter>> res = DList.init(controllers.size());
                Collection<ObjectFactory<IHardCallFilter>> values = controllers.values();
                res.addAll(values);
                return res;
            }
        }
    }

    /**
     * 获取基因型 joint 质控参数
     */
    public DList<ObjectFactory<IHardCallJointFilter>> getGenotypeJointControllers() {
        if (disableQC) {
            return DList.EMPTY();
        } else {
            Map<String, ObjectFactory<IHardCallJointFilter>> controllers = new LinkedHashMap<>();
            if (gtyDp > 0) {
                controllers.put("DP", () -> new DPJointFilter(gtyDp));
            }

            // 自定义规则
            if (controllers.isEmpty()) {
                return DList.EMPTY();
            } else {
                DList<ObjectFactory<IHardCallJointFilter>> res = DList.init(controllers.size());
                Collection<ObjectFactory<IHardCallJointFilter>> values = controllers.values();
                res.addAll(values);
                return res;
            }
        }
    }

    /**
     * 获取位点水平质控参数
     */
    public DList<Filter<SV>> getVariantControllers() {
        if (disableQC) {
            return DList.EMPTY();
        } else {
            DList<Filter<SV>> controllers = DList.init();
            if (qual > 0) {
                controllers.add(variant -> {
                    String quality = variant.getProperty("QUAL").toString();
                    if (quality == null || quality.equals(".")) {
                        return true;
                    }

                    return Float.parseFloat(quality) >= VCFQCOptions.this.qual;
                });
            }

            if (mq > 0) {
                controllers.add(variant -> {
                    IndexableMap<String, Bytes> infoMap = (IndexableMap<String, Bytes>) variant.getProperty("INFO");
                    if (infoMap != null && !infoMap.isEmpty()) {
                        int index = infoMap.indexOfKey("MQ");
                        if (index != -1 && infoMap.size() > index) {
                            try {
                                float value = infoMap.getByIndex(index).parseTextToFloat();
                                return value <= VCFQCOptions.this.fs;
                            } catch (Exception e) {
                                return true;
                            }
                        }
                    }
                    return true;
                });
            }

            if (fs != Float.MAX_VALUE) {
                controllers.add(variant -> {
                    IndexableMap<String, Bytes> infoMap = (IndexableMap<String, Bytes>) variant.getProperty("INFO");
                    if (infoMap != null && !infoMap.isEmpty()) {
                        int index = infoMap.indexOfKey("FS");
                        if (index != -1 && infoMap.size() > index) {
                            try {
                                float value = infoMap.getByIndex(index).parseTextToFloat();
                                return value <= VCFQCOptions.this.fs;
                            } catch (Exception e) {
                                return true;
                            }

                        }
                        return true;
                    }
                    return true;
                });
            }
            return controllers.isEmpty() ? DList.EMPTY() : controllers;
        }
    }

}
