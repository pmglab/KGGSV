package edu.sysu.pmglab.sdfa.input.vcf.parser;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.bytecode.BytesSplitter;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.gecc.exception.InvalidVCFException;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.container.ConstantGenotypes;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.FormatParser;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.IHardCallFilter;
import gnu.trove.map.hash.THashMap;
import edu.sysu.pmglab.sdfa.genome.SV;

import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2025-07-11 08:14
 * @description
 */
public class GenotypeParser {
    IGenotypes genotype;
    final IGenotypes EMPTY;
    final Map<String, IHardCallFilter> controllers = new THashMap<>();
    final DList<IHardCallFilter> validControllers = DList.init(0);
    final BytesSplitter groupSplitter = new BytesSplitter((byte) 9);
    final BytesSplitter individualSplitter = new BytesSplitter((byte) 58);
    final BytesSplitter valueSplitter = new BytesSplitter(1, (byte) 9);

    public GenotypeParser(int size, boolean phased) {
        this.EMPTY = new ConstantGenotypes(size, phased, Genotype.MISSING);
    }

    public void parse(SV variant, Bytes sequence) {
        IndexableSet<String> format = (IndexableSet<String>) variant.getProperty("FORMAT");
        int gtIndex;
        if (format.isEmpty()) {
            gtIndex = -1;
        } else if (format == FormatParser.GT) {
            gtIndex = 0;
        } else {
            gtIndex = format.indexOf("GT");
        }

        if (gtIndex == -1) {
            variant.setGenotypes(this.EMPTY);
            variant.setProperty("FORMAT", FormatParser.GT);
        } else {
            IGenotypes genotypes = new ConstantGenotypes(this.EMPTY.size());
            this.genotype = genotypes;

            int individualIndex = 0;
            if (format.size() == 1) {
                this.valueSplitter.init(sequence);

                while (this.valueSplitter.hasNext()) {
                    genotype.set(individualIndex++, this.valueSplitter.next().toGenotype());
                }

                this.valueSplitter.clear();
            } else {
                if (gtIndex != 0) {
                    throw new InvalidVCFException("When 'GT' is included, it should be the first field in FORMAT");
                }

                int maxIndex = -1;
                this.validControllers.clear();
                if (!this.controllers.isEmpty()) {
                    int i = 0;

                    for (int l = format.size() - 1; i < l; ++i) {
                        String keyword = format.valueOf(i + 1);
                        IHardCallFilter controller = this.controllers.get(keyword);
                        if (controller != null) {
                            maxIndex = i;
                        }

                        this.validControllers.add(controller);
                    }
                }

                groupSplitter.init(sequence);
                Bytes individual;
                if (maxIndex == -1) {
                    while (this.groupSplitter.hasNext()) {
                        individual = this.groupSplitter.next();
                        valueSplitter.init(individual);
                        genotype.set(individualIndex++, valueSplitter.next().toGenotype());
                    }
                } else {
                    while (this.groupSplitter.hasNext()) {
                        individual = this.groupSplitter.next();
                        valueSplitter.init(individual);
                        Genotype genotype = valueSplitter.next().toGenotype();
                        int metricIndex = 0;
                        if (genotype != Genotype.MISSING) {
                            while (valueSplitter.hasNext()) {
                                Bytes metric = valueSplitter.next();
                                IHardCallFilter controller = this.validControllers.get(metricIndex);
                                if (controller != null && !controller.filter(metric, genotype)) {
                                    genotype = Genotype.MISSING;
                                    break;
                                }

                                if (metricIndex >= maxIndex) {
                                    break;
                                }

                                ++metricIndex;
                            }
                        }
                        genotypes.set(individualIndex++, genotype);
                    }
                }
                valueSplitter.clear();
                groupSplitter.clear();
            }

            if (individualIndex != genotype.size()) {
                throw new InvalidVCFException("Expected " + genotype.size() + " individual, but " + individualIndex + " found with the SV coordinate at " + variant.getCoordinate(0));
            } else {
                variant.setGenotypes(genotype);
                variant.setProperty("FORMAT", FormatParser.GT);
            }
        }
    }

    public GenotypeParser setController(IHardCallFilter controllers) {
        if (controllers != null) {
            if (controllers.getKeyWord().equals("GT")) {
                throw new InvalidVCFException("'GT' is not a genotype quality metric in VCFInputOption file");
            }

            this.controllers.put(controllers.getKeyWord(), controllers);
        }

        return this;
    }

    public void close() {
        this.genotype = null;
        this.groupSplitter.clear();
        this.valueSplitter.clear();
    }
}

