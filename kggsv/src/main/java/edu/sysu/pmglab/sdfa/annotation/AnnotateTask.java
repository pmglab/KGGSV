package edu.sysu.pmglab.sdfa.annotation;

import edu.sysu.pmglab.easytools.container.sv.SingleSDFManager;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.executor.ITask;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.sdfa.annotation.source.record.SourceRecord;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

import java.util.Iterator;
import java.util.Set;

/**
 * @author Wenjie Peng
 * @create 2024-09-07 18:48
 * @description
 */
public interface AnnotateTask {
    default DList<ITask> annotate(SingleSDFManager fileSDSVManager) {
        if (fileSDSVManager.isAnnotated()) {
            return null;
        }
        Set<Chromosome> chromosomes = Chromosome.values();
        Iterator<Chromosome> iterator = chromosomes.iterator();
        DList<ITask> tasks = DList.init(chromosomes.size());
        while (iterator.hasNext()){
            String contigName = iterator.next().getName();
            DList<StandardDecompositionSV> svs = fileSDSVManager.getSVsByContig(contigName);

            if (svs != null && !svs.isEmpty() && contain(contigName)) {
                tasks.add((
                        (status, context) -> annotateContig(svs, contigName)
                ));
            }
        }
        return tasks;
    }

    boolean contain(String contigName);

    Bytes encode(DList<SourceRecord> relatedSourceRecords);

    void annotateContig(DList<StandardDecompositionSV> svs, String contig);
}
