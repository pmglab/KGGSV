package edu.sysu.pmglab.sdfa.input.vcf.parser.genotype;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.bytecode.BytesSplitter;
import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.gecc.exception.InvalidVCFException;
import edu.sysu.pmglab.gecc.genome.genotype.IGenotypes;
import edu.sysu.pmglab.gecc.genome.genotype.basic.Genotype;
import edu.sysu.pmglab.gecc.genome.genotype.container.Genotypes;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.ActiveGenotypeFilters;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.HardCallGenotypeParser;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.IHardCallFilter;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.IHardCallJointFilter;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.genotyping.GTGenotyping;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.genotyping.IGenotyping;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.scanner.Metric;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.scanner.individual.Individual;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.scanner.sequence.Sequence;
import edu.sysu.pmglab.sdfa.sdf.conversion.type.metrics.GTMetric;
import gnu.trove.map.hash.THashMap;

import java.util.HashSet;
import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2025-07-10 08:56
 * @description
 * @apiNote {@link edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.IGenotypeParser}
 */
public class StandardVCFGenotypeParser1 implements ISVGenotypeParser {
    final DynamicIndexableMap<String, GTMetric> metricBoxMap = new DynamicIndexableMap<>();
    boolean disableGTMetrics;

    final HashSet<IndexableSet> uniqueFormatMap = new HashSet<>();
    final Map<String, DList<IHardCallFilter>> filters = new THashMap();
    final DList<ActiveGenotypeFilters> activeFilters = DList.init();
    final DList<IHardCallJointFilter> jointFilters = DList.init();
    final DList<IHardCallJointFilter> activeJointFilters = DList.init();
    final BytesSplitter splitter = new BytesSplitter(1, (byte)9);
    final Sequence scanner = new Sequence();
    final Genotypes genotypes;
    final DList<IGenotyping> genotypings = DList.init();

    public StandardVCFGenotypeParser1(int size, boolean phased) {
        this.genotypes = new Genotypes(size, phased);
    }

    @Override
    public IGenotypes parse(IndexableSet<String> formatter, Bytes sequence) {
        int activeGenotypingIndex = -1;
        IGenotyping activeGenotyping = null;

        for(IGenotyping genotyping : this.genotypings) {
            if (formatter.contains(genotyping.getKeyWord())) {
                activeGenotypingIndex = formatter.indexOf(genotyping.getKeyWord());
                activeGenotyping = genotyping;
                break;
            }
        }

        if (activeGenotyping == null) {
            return this.genotypes.clear();
        } else {
            this.activeFilters.clear();
            if (!this.filters.isEmpty()) {
                int index = 0;

                for(String field : formatter) {
                    if (this.filters.containsKey(field)) {
                        this.activeFilters.add(new ActiveGenotypeFilters(index, this.filters.get(field), null));
                    }

                    ++index;
                }

                this.activeFilters.sort(ActiveGenotypeFilters::compareTo);
            }

            this.activeJointFilters.clear();
            if (!this.jointFilters.isEmpty()) {
                for(IHardCallJointFilter filter : this.jointFilters) {
                    if (filter.isApplicable(formatter)) {
                        this.activeJointFilters.add(filter);
                    }
                }
            }

            int index = 0;
            this.scanner.init(formatter, sequence);

            while (this.scanner.hasNext()) {
                Individual individual = this.scanner.next();
                Genotype genotype = Genotype.MISSING;
                if (!individual.isEmpty()) {
                    Metric gtyMetric = individual.get(activeGenotypingIndex);
                    genotype = activeGenotyping.asHardCall(gtyMetric.asBytes());
                    if (genotype != Genotype.MISSING) {
                        for(ActiveGenotypeFilters controller : this.activeFilters) {
                            Metric qcMetric = individual.get(controller.getIndex());
                            if (!controller.filter(qcMetric, genotype)) {
                                genotype = Genotype.MISSING;
                                break;
                            }
                        }
                    }

                    if (genotype != Genotype.MISSING) {
                        for(IHardCallJointFilter controller : this.activeJointFilters) {
                            if (!controller.filter(individual, genotype)) {
                                genotype = Genotype.MISSING;
                                break;
                            }
                        }
                    }
//
//                    Metric ADMetric = individual.get("AD");
//                    if (ADMetric != null) {
//                        int AD = ADMetric.asBytes().parseTextToInt();
//                    }
                }

                this.genotypes.set(index++, genotype);
            }

            if (index != this.genotypes.size()) {
                throw new InvalidVCFException("Expected " + this.genotypes.size() + " individual, but " + index + " found");
            } else {
                return this.genotypes;
            }
        }
    }

    public boolean disableGTMetrics() {
        return disableGTMetrics;
    }

    public StandardVCFGenotypeParser1 isDisableGTMetrics(boolean disableGTMetrics) {
        this.disableGTMetrics = disableGTMetrics;
        return this;
    }

    public StandardVCFGenotypeParser1 addController(IHardCallFilter controller) {
        if (controller != null) {
            DList<IHardCallFilter> controllers;
            if (!this.filters.containsKey(controller.getKeyWord())) {
                this.filters.put(controller.getKeyWord(), controllers = DList.init());
            } else {
                controllers = (DList)this.filters.get(controller.getKeyWord());
            }

            controllers.add(controller);
        }

        return this;
    }

    public StandardVCFGenotypeParser1 addJointController(IHardCallJointFilter controller) {
        if (controller != null) {
            this.jointFilters.add(controller);
        }

        return this;
    }

    public void close() {
        this.filters.clear();
        this.activeFilters.clear();
        this.jointFilters.clear();
        this.activeJointFilters.clear();
        this.genotypes.clear();
        this.genotypings.clear();
        this.scanner.clear();
        this.splitter.clear();
    }

    public StandardVCFGenotypeParser1 addGenotyping(IGenotyping genotyping) {
        if (genotyping != null) {
            this.genotypings.add(genotyping);
        }

        return this;
    }
}
