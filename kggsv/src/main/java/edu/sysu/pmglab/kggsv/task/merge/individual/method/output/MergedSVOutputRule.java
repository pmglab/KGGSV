package edu.sysu.pmglab.kggsv.task.merge.individual.method.output;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;

/**
 * @author Wenjie Peng
 * @create 2025-11-17 14:37
 * @description
 */
public interface MergedSVOutputRule {
    // 必填字段定义
    IndexableSet<String> REQUIRED_INFO_KEYS = new LinkedSet<>(
            new String[]{"SVTYPE", "END", "SVLEN", "AF"}
    );

    IndexableSet<Bytes> REQUIRED_INFO_KEYS_BYTES = new LinkedSet<>(
            new Bytes[]{
                    new Bytes("SVTYPE"), new Bytes("END"),
                    new Bytes("SVLEN"), new Bytes("AF")
            }
    );

    // 可选字段定义
    IndexableSet<String> OPTIONAL_INFO_KEYS = new LinkedSet<>(
            new String[]{"CI_POS", "CI_END", "CI_LEN"}
    );

    IndexableSet<Bytes> OPTIONAL_INFO_KEYS_BYTES = new LinkedSet<>(
            new Bytes[]{
                    new Bytes("CI_POS"), new Bytes("CI_END"), new Bytes("CI_LEN")
            }
    );

    default Bytes getOutputBytes(){
        return null;
    }

    String output();

    void init(DList<StandardDecompositionSV> svs);
}
