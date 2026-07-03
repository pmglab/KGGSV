package edu.sysu.pmglab.kggsv.io.sv;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.function.filter.Filter;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.IHardCallFilter;
import edu.sysu.pmglab.gecc.toolkit.vcf.parser.genotype.filter.IHardCallJointFilter;
import edu.sysu.pmglab.objectpool.ObjectFactory;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.sdfa.SDFReader;
import edu.sysu.pmglab.sdfa.genome.SV;

import java.util.Map;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.concurrent.atomic.LongAdder;

/**
 * @author Wenjie Peng
 * @create 2025-11-27 20:43
 * @description
 */
public class GlobalFilterSummaryInConverter {
    // Controllers and shared counters
    private final LongAdder totalMissingGTY;
    private final LongAdder totalOriginGTY;
    private final boolean showGTY_QCMetrics;

    private ProgressBar progressBar;
    ConcurrentLinkedQueue<SDFReader> allSDFFiles;
    private Map<String, LongAdder> gtyFilterCounters;
    private DList<Filter<SV>> variantControllerInstances;
    private Map<String, ObjectFactory<IHardCallFilter>> genotypeControllers;
    private Map<String, ObjectFactory<IHardCallJointFilter>> genotypeJointControllers;

    private static GlobalFilterSummaryInConverter instance;

    private GlobalFilterSummaryInConverter(boolean showGTY_QCMetrics) {
        this.totalMissingGTY = new LongAdder();
        this.totalOriginGTY = new LongAdder();
        this.showGTY_QCMetrics = showGTY_QCMetrics;
        this.variantControllerInstances = DList.init();
        this.gtyFilterCounters = new ConcurrentHashMap<>();
        this.genotypeControllers = new ConcurrentHashMap<>();
        this.genotypeJointControllers = new ConcurrentHashMap<>();
        this.allSDFFiles = new ConcurrentLinkedQueue<>();
    }

    public static GlobalFilterSummaryInConverter getInstance() {
        return instance;
    }

    public static GlobalFilterSummaryInConverter init(boolean showGtyAndQCMetrics) {
        if (instance == null) {
            instance = new GlobalFilterSummaryInConverter(showGtyAndQCMetrics);
        }
        return instance;
    }

    public LongAdder getTotalMissingGTY() {
        return totalMissingGTY;
    }

    public LongAdder getTotalOriginGTY() {
        return totalOriginGTY;
    }

    public boolean isShowGTY_QCMetrics() {
        return showGTY_QCMetrics;
    }

    public void endProgress() {
        if (progressBar != null) {
            progressBar.close();
        }
    }

    public void stepInProgress() {
        if (progressBar != null) {
            progressBar.step(1);
        }
    }

    public synchronized void addSDFReader(SDFReader sdfReaders) {
        this.allSDFFiles.add(sdfReaders);
    }

    public synchronized void addSDFReaders(DList<SDFReader> sdfReaders) {
        for (int i = 0; i < sdfReaders.size(); i++) {
            addSDFReader(sdfReaders.get(i));
        }
    }

    public Map<String, LongAdder> getGtyFilterCounters() {
        return gtyFilterCounters;
    }

    public DList<Filter<SV>> getVariantControllerInstances() {
        return variantControllerInstances;
    }

    public Map<String, ObjectFactory<IHardCallFilter>> getGenotypeControllers() {
        return genotypeControllers;
    }

    public Map<String, ObjectFactory<IHardCallJointFilter>> getGenotypeJointControllers() {
        return genotypeJointControllers;
    }

    public ConcurrentLinkedQueue<SDFReader> getAllSDFFiles() {
        return allSDFFiles;
    }

    public void startProgress() {
        this.progressBar = new ProgressBar.Builder()
                .setTextRenderer("SDF Generating", "files")
                .start();
    }

    public synchronized void addGtyFilter(ObjectFactory<IHardCallFilter> genotypeController) {
        IHardCallFilter value = genotypeController.create();
        this.gtyFilterCounters.put(value.getKeyWord(), new LongAdder());
        this.genotypeControllers.put(value.getKeyWord(), genotypeController);
    }

    public synchronized void addGtyJointFilter(ObjectFactory<IHardCallJointFilter> genotypeController) {
        IHardCallJointFilter value = genotypeController.create();
        this.gtyFilterCounters.put(value.getClass().getName(), new LongAdder());
        this.genotypeJointControllers.put(value.getClass().getName(), genotypeController);
    }

    private static IHardCallJointFilter getValue(IHardCallJointFilter value) {
        return value;
    }

    public synchronized void addSVFilter(Filter<SV> value) {
        this.variantControllerInstances.add(value);
    }
}
