package edu.sysu.pmglab.kgg.option;


import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.commandparser.OptionValues;
import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.commandparser.converter.IConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.commandparser.rule.IRule;
import edu.sysu.pmglab.container.interval.DoubleInterval;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.function.mapper.FromIntMapper;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.genotype.GenotypeModel;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.qualitycontrol.IVariantController;
import edu.sysu.pmglab.gecc.qualitycontrol.VariantACController;
import edu.sysu.pmglab.gecc.qualitycontrol.VariantAFController;
import edu.sysu.pmglab.gecc.qualitycontrol.VariantANController;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.DosageGenotypeParser;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.HardCallGenotypeParser;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.IGenotypeParser;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.*;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.genotyping.*;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.scanner.individual.Individual;

import java.util.HashMap;
import java.util.Map;
import java.util.concurrent.atomic.LongAdder;
import java.util.function.Supplier;

/**
 * VCF 文件质量控制参数
 */
public class VCFQualityControlOptions {
    public static final IRule DISABLE_VCF_QC_RULE = new IRule() {
        @Override
        public boolean filter(OptionValues options) {
            if (options.passed("--disable-vcf-qc")) {
                return !options.passedAny("--gty-gq", "--gty-dp", "--gty-pl", "--gty-mq", "--gty-gp", "--gty-ft", "--gty-ad-hom-ref", "--gty-ad-hom-alt", "--gty-ad-het", "--seq-ac", "--seq-an", "--seq-af", "--seq-qual", "--seq-mq", "--seq-fs", "--seq-info");
            }
            return true;
        }

        @Override
        public String toString() {
            return "The option '--disable-vcf-qc' cannot be used together with other quality control options (e.g., --gty-gq, --seq-ac)";
        }
    };

    /**
     * 字段组名, 创建此参数组时进行定义
     */
    private static final String group = "VCF Quality Control Options";

    @Option(names = {"--show-gty-qc-metrics", "-sgqm"},arity = 0, description = "Show detailed QC metrics at genotype level. This option may decrease parallel computing speed due to thread synchronization.",
            documents = @DocItem(key = "Format", value = "--show-gty-qc-metrics"), group = "Quality Control Options")
    public boolean showGTY_QCMetrics = false;

    @Option(names = "--disable-vcf-qc", arity = 0, description = "Disable all quality control methods.", documents = @DocItem(key = "Format", value = "--disable-vcf-qc"), group = group)
    public boolean disableQC = false;

    @Option(names = "--gty-gq", description = "Exclude genotypes with the minimal genotype quality (Phred Quality Score) per genotype < minGq. '0' means to disable this filter.", documents = @DocItem(key = "Format", value = "--gty-gq <minGq>"), group = group)
    public int gtyGq = GQFilter.DEFAULT;

    @Option(names = "--gty-dp", description = "Exclude genotypes with the minimal read depth per genotype < minDp. '0' means to disable this filter.", documents = @DocItem(key = "Format", value = "--gty-dp <minDp>"), group = group)
    public int gtyDp = DPFilter.DEFAULT;

    @Option(names = "--gty-pl", description = "Exclude genotypes with the second smallest normalized Phred-scaled likelihoods for genotypes < minPl. '0' means to disable this filter.", documents = @DocItem(key = "Format", value = "--gty-pl <minPl>"), group = group)
    public int gtyPl = PLFilter.DEFAULT;

    @Option(names = "--gty-mq", description = "Exclude genotypes with the mapping quality (MQ) per genotype < minMq. '0' means to disable this filter.", documents = @DocItem(key = "Format", value = "--gty-mq <minMq>"), group = group)
    public int gtyMq = MQFilter.DEFAULT;

    @Option(names = "--gty-gp", description = "Exclude genotypes with the minimal (localized) genotype posterior < minGp. '0' means to disable this filter.", documents = @DocItem(key = "Format", value = "--gty-gp <minGp>"), group = group)
    public float gtyGp = GPFilter.DEFAULT;

    @Option(names = "--gty-ft", arity = -1, description = "Exclude genotypes with specified FILTER tags.", documents = @DocItem(key = "Format", value = "--gty-ft <filterTag1> [filterTag2...]"), group = group)
    public DList<String> gtyFt = DList.wrap(".", "PASS");

    @Option(names = "--gty-ad-hom-ref", description = "Exclude genotypes with the fraction of reads carrying alternative allele > maxAdHomRef at a reference-allele homozygous genotype. '1' means to disable this filter.", documents = @DocItem(key = "Format", value = "--gty-ad-hom-ref <maxAdHomRef>"), group = group)
    public float gtyAdHomRef = ADFilter.HOM_REF_MIN_FRACTION_DEFAULT;

    @Option(names = "--gty-ad-hom-alt", description = "Exclude genotypes with the fraction of reads carrying alternative allele < minAdHomAlt at an alternative-allele homozygous genotype. '0' means to disable this filter.", documents = @DocItem(key = "Format", value = "--gty-ad-hom-alt <minAdHomAlt>"), group = group)
    public float gtyAdHomAlt = ADFilter.HOM_ALT_MIN_FRACTION_DEFAULT;

    @Option(names = "--gty-ad-het", description = "Exclude genotypes with the fraction of reads carrying alternative allele < minAdHet at a heterozygous genotype. '0' means to disable this filter.", documents = @DocItem(key = "Format", value = "--gty-ad-het <minAdHet>"), group = group)
    public float gtyAdHet = ADFilter.HET_ALT_MIN_FRACTION_DEFAULT;

    @Option(names = "--seq-ac", description = "Exclude variants with the alternate allele count (AC) per variant outside the range [minAc, maxAc].", documents = @DocItem(key = "Format", value = "--seq-ac <minAc>~<maxAc>"), group = group)
    public IntInterval ac = new IntInterval(1, Integer.MAX_VALUE);

    @Option(names = "--seq-an", description = "Exclude variants with the non-missing allele number (AN) per variant outside the range [minAn, maxAn].", documents = @DocItem(key = "Format", value = "--seq-an <minAn>~<maxAn>"), group = group)
    public IntInterval an = null;

    @Option(names = "--seq-af", description = "Exclude variants with the alternate allele frequency (AF) per variant outside the range [minAf, maxAf].", documents = @DocItem(key = "Format", value = "--seq-af <minAf>~<maxAf>"), group = group)
    public DoubleInterval af = null;

    @Option(names = "--seq-qual", description = "Exclude variants with the minimal overall sequencing quality score (Phred Quality Score) per variant < minQual. '0' means to disable this filter.", documents = @DocItem(key = "Format", value = "--seq-qual <minQual>"), group = group)
    public float qual = 30;

    @Option(names = "--seq-mq", description = "Exclude variants with the minimal overall mapping quality score (Mapping Quality Score) per variant < minMq. '0' means to disable this filter.", documents = @DocItem(key = "Format", value = "--seq-mq <minMq>"), group = group)
    public float mq = 20;

    @Option(names = "--seq-fs", description = "Exclude variants with the overall strand bias Phred-scaled p-value (using Fisher's exact test) per variant > maxFs. '100' means to disable this filter.", documents = @DocItem(key = "Format", value = "--seq-fs <maxFs>"), group = group)
    public float fs = 100;

    // FIXME : missing converter
//    @DynamicOption(names = "--seq-info", args = {"keyword", "rule", "default=RETAIN"}, repeated = true,
//            description = "Exclude variants where the value of the specified keyword in the INFO field does not pass the Java expression quality control.",
//            documents = @DocItem(key = "Format", value = "--seq-info <keyword> <rule> default=[RETAIN/DISCARD]"), group = group)
    public IVariantController[] infoQC = new IVariantController[0];

    /**
     * at least 1 param
     * GT[-]
     * DS[:<float>]
     * GP[:<float>]
     * PL[:<int>]
     * AD[:<int>,<float>]
     */
    @Option(names = "--gty-from", arity = -1, description = "Specify genotype fields to use for genotype calling (e.g., GT, DS, GP, PL, AD).", converter = GenotypingMethodConverter.class, documents = @DocItem(key = "Format", value = "--gty-from <field1> [field2...]"), group = group)
    public DList<Supplier<IGenotyping>> typings = DList.singleton(GTGenotyping::new);

    /**
     * --gty-model dosage --gty-from AD,GT
     * --gty-model hardcall --gty-from GT
     */
    @Option(names = "--gty-model", description = "Specify genotype calling model: hardcall (discrete genotypes) or dosage (continuous dosage values).", documents = @DocItem(key = "Format", value = "--gty-model <hardcall/dosage>"), group = group)
    public GenotypeModel gtyModel = GenotypeModel.HARDCALL;

    @Option(names = "--phased", arity = 0, description = "Input genotypes as phased if available.", documents = @DocItem(key = "Format", value = "--phased"), group = group)
    public boolean phased = false;

    public GenotypeParserWithListener getGenotypeParser( ) {
        return new GenotypeParserWithListener(showGTY_QCMetrics) {
            @Override
            public IGenotypeParser map(int size) {
                if (gtyModel == GenotypeModel.HARDCALL) {
                    HardCallGenotypeParser parser = new HardCallGenotypeParser(size, phased);
                    for (Supplier<IGenotyping> genotyping : typings) {
                        parser.addGenotyping(genotyping.get());
                    }
                    if (disableQC) {
                        return parser;
                    }

                    if (gtyGp != 0) {
                        if (enableCounter) {
                            LongAdder counter = this.counter.putIfAbsent("GP", new LongAdder());
                            parser.addController(new GPFilter(gtyGp) {
                                @Override
                                public boolean filter(Bytes metric, Genotype genotype) {
                                    boolean retain = super.filter(metric, genotype);
                                    if (!retain) {
                                        counter.add(1);
                                    }
                                    return retain;
                                }
                            });
                        } else {
                            parser.addController(new GPFilter(gtyGp));
                        }
                    }

                    if (gtyDp != 0) {
                        if (enableCounter) {
                            LongAdder counter = this.counter.putIfAbsent("DP", new LongAdder());
                            parser.addController(new DPFilter(gtyDp) {
                                @Override
                                public boolean filter(Bytes metric, Genotype genotype) {
                                    boolean retain = super.filter(metric, genotype);
                                    if (!retain) {
                                        counter.add(1);
                                    }
                                    return retain;
                                }
                            });
                        } else {
                            parser.addController(new DPFilter(gtyDp));
                        }
                    }

                    if (gtyPl != 0) {
                        if (enableCounter) {
                            LongAdder counter = this.counter.putIfAbsent("PL", new LongAdder());
                            parser.addController(new PLFilter(gtyPl) {
                                @Override
                                public boolean filter(Bytes metric, Genotype genotype) {
                                    boolean retain = super.filter(metric, genotype);
                                    if (!retain) {
                                        counter.add(1);
                                    }
                                    return retain;
                                }
                            });
                        } else {
                            parser.addController(new PLFilter(gtyPl));
                        }
                    }

                    if (gtyMq != 0) {
                        if (enableCounter) {
                            LongAdder counter = this.counter.putIfAbsent("MQ", new LongAdder());
                            parser.addController(new MQFilter(gtyMq) {
                                @Override
                                public boolean filter(Bytes metric, Genotype genotype) {
                                    boolean retain = super.filter(metric, genotype);
                                    if (!retain) {
                                        counter.add(1);
                                    }
                                    return retain;
                                }
                            });
                        } else {
                            parser.addController(new MQFilter(gtyMq));
                        }
                    }

                    if (gtyGp != 0) {
                        if (enableCounter) {
                            LongAdder counter = this.counter.putIfAbsent("GP", new LongAdder());
                            parser.addController(new GPFilter(gtyGp) {
                                @Override
                                public boolean filter(Bytes metric, Genotype genotype) {
                                    boolean retain = super.filter(metric, genotype);
                                    if (!retain) {
                                        counter.add(1);
                                    }
                                    return retain;
                                }
                            });

                            parser.addJointController(new LGPFilter(gtyGp) {
                                @Override
                                public boolean filter(Individual individual, Genotype genotype) {
                                    boolean retain = super.filter(individual, genotype);
                                    if (!retain) {
                                        counter.add(1);
                                    }
                                    return retain;
                                }
                            });
                        } else {
                            parser.addController(new GPFilter(gtyGp));
                            parser.addJointController(new LGPFilter(gtyGp));
                        }
                    }

                    if (!gtyFt.isEmpty()) {
                        if (enableCounter) {
                            LongAdder counter = this.counter.putIfAbsent("FT", new LongAdder());
                            parser.addController(new FTFilter(gtyFt.toSet()) {
                                @Override
                                public boolean filter(Bytes metric, Genotype genotype) {
                                    boolean retain = super.filter(metric, genotype);
                                    if (!retain) {
                                        counter.add(1);
                                    }
                                    return retain;
                                }
                            });
                        } else {
                            parser.addController(new FTFilter(gtyFt.toSet()));
                        }
                    }

                    if (gtyAdHomRef != 1.0 && gtyAdHomAlt != 0.0 && gtyAdHet != 0.0) {
                        if (enableCounter) {
                            LongAdder counter = this.counter.putIfAbsent("AD", new LongAdder());
                            parser.addController(new ADFilter(gtyDp, gtyAdHomRef, gtyAdHomAlt, gtyAdHet) {
                                @Override
                                public boolean filter(Bytes metric, Genotype genotype) {
                                    boolean retain = super.filter(metric, genotype);
                                    if (!retain) {
                                        counter.add(1);
                                    }
                                    return retain;
                                }
                            });

                            parser.addJointController(new LADFilter(gtyDp, gtyAdHomRef, gtyAdHomAlt, gtyAdHet) {
                                @Override
                                public boolean filter(Individual individuals, Genotype genotype) {
                                    boolean retain = super.filter(individuals, genotype);
                                    if (!retain) {
                                        counter.add(1);
                                    }
                                    return retain;
                                }
                            });
                        } else {
                            parser.addController(new ADFilter(gtyDp, gtyAdHomRef, gtyAdHomAlt, gtyAdHet));
                            parser.addJointController(new LADFilter(gtyDp, gtyAdHomRef, gtyAdHomAlt, gtyAdHet));
                        }
                    }
                    return parser;
                } else {
                    DosageGenotypeParser parser = new DosageGenotypeParser(size);
                    for (Supplier<IGenotyping> genotyping : typings) {
                        parser.addGenotyping(genotyping.get());
                    }

                    if (disableQC) {
                        return parser;
                    }

                    if (gtyDp != 0) {
                        if (enableCounter) {
                            LongAdder counter = this.counter.putIfAbsent("DP", new LongAdder());
                            parser.addController(new DPFilter(gtyDp) {
                                @Override
                                public boolean filter(Bytes metric, Genotype genotype) {
                                    boolean retain = super.filter(metric, genotype);
                                    if (!retain) {
                                        counter.add(1);
                                    }
                                    return retain;
                                }
                            });
                        } else {
                            parser.addController(new DPFilter(gtyDp));
                        }
                    }

                    if (gtyMq != 0) {
                        if (enableCounter) {
                            LongAdder counter = this.counter.putIfAbsent("MQ", new LongAdder());
                            parser.addController(new MQFilter(gtyMq) {
                                @Override
                                public boolean filter(Bytes metric, Genotype genotype) {
                                    boolean retain = super.filter(metric, genotype);
                                    if (!retain) {
                                        counter.add(1);
                                    }
                                    return retain;
                                }
                            });
                        } else {
                            parser.addController(new MQFilter(gtyMq));
                        }
                    }

                    if (!gtyFt.isEmpty()) {
                        if (enableCounter) {
                            LongAdder counter = this.counter.putIfAbsent("FT", new LongAdder());
                            parser.addController(new FTFilter(gtyFt.toSet()) {
                                @Override
                                public boolean filter(Bytes metric, Genotype genotype) {
                                    boolean retain = super.filter(metric, genotype);
                                    if (!retain) {
                                        counter.add(1);
                                    }
                                    return retain;
                                }
                            });
                        } else {
                            parser.addController(new FTFilter(gtyFt.toSet()));
                        }
                    }
                    return parser;
                }
            }
        };
    }

    /**
     * 获取位点水平质控参数
     */
    public VariantControllerWithListener getVariantController() {
        if (disableQC) {
            return null;
        } else {
            VariantControllerWithListener parser = new VariantControllerWithListener(showGTY_QCMetrics);

            if (ac != null) {
                parser.add(new VariantACController(ac));
            }

            if (an != null) {
                parser.add(new VariantANController(an));
            }

            if (af != null) {
                parser.add(new VariantAFController(af));
            }

            if (qual > 0) {
                parser.add(new IVariantController() {
                    @Override
                    public String getKeyWord() {
                        return "QUAL";
                    }

                    @Override
                    public boolean filter(Variant variant) {
                        Bytes qual = variant.getProperty("VCF::QUAL");
                        if (qual == null || (qual.length() == 1 && qual.valueEquals((byte) '.'))) {
                            return true;
                        }

                        return qual.parseTextToFloat() >= VCFQualityControlOptions.this.qual;
                    }
                });
            }

            if (mq > 0) {
                parser.add(new IVariantController() {
                    @Override
                    public String getKeyWord() {
                        return "MQ";
                    }

                    @Override
                    public boolean filter(Variant variant) {
                        Map<String, Bytes> INFO = variant.getProperty("VCF::INFO");
                        return INFO == null || (!INFO.containsKey("MQ") || INFO.get("MQ").parseTextToFloat() >= VCFQualityControlOptions.this.mq);
                    }
                });
            }

            if (fs >= 0 && fs < 100) {
                parser.add(new IVariantController() {
                    @Override
                    public String getKeyWord() {
                        return "FS";
                    }

                    @Override
                    public boolean filter(Variant variant) {
                        Map<String, Bytes> INFO = variant.getProperty("VCF::INFO");
                        return INFO == null || (!INFO.containsKey("FS") || INFO.get("FS").parseTextToFloat() <= VCFQualityControlOptions.this.fs);
                    }
                });
            }

            // 自定义规则
            for (IVariantController infoQC : this.infoQC) {
                parser.add(infoQC);
            }

            return parser;
        }
    }

    static enum GenotypingMethodConverter implements IConverter<DList<Supplier<IGenotyping>>> {
        INSTANCE;

        @Override
        public DList<Supplier<IGenotyping>> convert(String s, String... strings) {
            DList<Supplier<IGenotyping>> genotypings = DList.init();

            for (String typing : strings) {
                if (typing.startsWith("GT")) {
                    if (typing.equals("GT")) {
                        genotypings.add(() -> new GTGenotyping(false));
                    } else if (typing.startsWith("GT-")) {
                        genotypings.add(() ->new GTGenotyping(true));
                    } else {
                        throw new ParameterException("--gty-from", "GT[-], DS[:<float>], GP[:<float>], PL[:<int>], AD[:<int>,<float>]");
                    }
                } else if (typing.startsWith("DS")) {
                    if (typing.equals("DS")) {
                        genotypings.add(() ->new DSGenotyping(0.5F));
                    } else if (typing.charAt(2) == ':') {
                        genotypings.add(() ->new DSGenotyping(Float.parseFloat(typing.substring(3))));
                    } else {
                        throw new ParameterException("--gty-from", "GT[-], DS[:<float>], GP[:<float>], PL[:<int>], AD[:<int>,<float>]");
                    }
                } else if (typing.startsWith("GP")) {
                    if (typing.equals("GP")) {
                        genotypings.add(() ->new GPGenotyping(0.0F));
                    } else if (typing.charAt(2) == ':') {
                        genotypings.add(() ->new GPGenotyping(Float.parseFloat(typing.substring(3))));
                    } else {
                        throw new ParameterException("--gty-from", "GT[-], DS[:<float>], GP[:<float>], PL[:<int>], AD[:<int>,<float>]");
                    }
                } else if (typing.startsWith("PL")) {
                    if (typing.equals("PL")) {
                        genotypings.add(() ->new PLGenotyping(0));
                    } else if (typing.charAt(2) == ':') {
                        genotypings.add(() ->new PLGenotyping(Integer.parseInt(typing.substring(3))));
                    } else {
                        throw new ParameterException("--gty-from", "GT[-], DS[:<float>], GP[:<float>], PL[:<int>], AD[:<int>,<float>]");
                    }
                } else if (typing.startsWith("AD")) {
                    if (typing.equals("AD")) {
                        genotypings.add(() ->new ADGenotyping(0, 0.25F));
                    } else if (typing.charAt(2) == ':') {
                        int index = typing.indexOf(",");
                        if (index == -1) {
                            genotypings.add(() ->new ADGenotyping(Integer.parseInt(typing.substring(3)), 0.25F));
                        } else {
                            genotypings.add(() ->new ADGenotyping(Integer.parseInt(typing.substring(3, index)), Integer.parseInt(typing.substring(index + 1))));
                        }
                    } else {
                        throw new ParameterException("--gty-from", "GT[-], DS[:<float>], GP[:<float>], PL[:<int>], AD[:<int>,<float>]");
                    }
                } else {
                    throw new ParameterException("--gty-from", "GT[-], DS[:<float>], GP[:<float>], PL[:<int>], AD[:<int>,<float>]");
                }
            }

            return genotypings;
        }
    }

    public static abstract class GenotypeParserWithListener implements FromIntMapper<IGenotypeParser> {
        protected final Map<String, LongAdder> counter = new HashMap<>();
        protected final boolean enableCounter;

        public GenotypeParserWithListener(boolean enableCounter) {
            this.enableCounter = enableCounter;
        }

        public long count(String label) {
            if (enableCounter) {
                if (counter.containsKey(label)) {
                    return counter.get(label).sum();
                } else {
                    return 0L;
                }
            } else {
                return 0L;
            }
        }
    }

    public static class VariantControllerWithListener {
        protected final boolean enableCounter;
        protected Map<String, LongAdder> counters = new HashMap<>();
        protected DList<IVariantController> controllers = DList.init();

        public VariantControllerWithListener(boolean enableCounter) {
            this.enableCounter = enableCounter;
        }

        public void add(IVariantController controller) {
            if (controller != null) {
                if (enableCounter) {
                    if (!counters.containsKey(controller.getKeyWord())) {
                        counters.put(controller.getKeyWord(), new LongAdder());
                    }

                    controllers.add(new IVariantController() {
                        final LongAdder counter = counters.get(getKeyWord());

                        @Override
                        public String getKeyWord() {
                            return controller.getKeyWord();
                        }

                        @Override
                        public boolean filter(Variant variant) {
                            boolean flag = controller.filter(variant);
                            if (!flag) {
                                counter.add(1);
                            }
                            return flag;
                        }
                    });
                } else {
                    controllers.add(controller);
                }
            }
        }

        public long count(String label) {
            if (enableCounter) {
                if (counters.containsKey(label)) {
                    return counters.get(label).sum();
                } else {
                    return 0L;
                }
            } else {
                return 0L;
            }
        }

        public boolean filter(Variant variant) {
            for (IVariantController controller : this.controllers) {
                if (!controller.filter(variant)) {
                    return false;
                }
            }
            return true;
        }
    }
}
