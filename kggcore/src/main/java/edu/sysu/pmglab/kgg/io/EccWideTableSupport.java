package edu.sysu.pmglab.kgg.io;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.ECCWriter;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.FieldSchema;
import edu.sysu.pmglab.ecc.field.IFieldSchema;
import edu.sysu.pmglab.ecc.record.BoxRecord;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.bridge.RecordBridge;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.processor.Processor;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.ThreadQueue;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import org.slf4j.Logger;

import gnu.trove.map.hash.TLongDoubleHashMap;

import java.io.File;
import java.io.IOException;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;

/**
 * 宽表 ECC（例如数百个表型字段）在 {@link Processor} 中按列打开文件，
 * 容易触发 {@code Too many open files}。本类按列分批读写并限制线程数。
 */
public final class EccWideTableSupport {

    /** 单次 Processor 任务允许占用的文件句柄预算（为 DB/日志等保留余量）。 */
    public static final int DEFAULT_FD_BUDGET = 512;

    private static final Logger LOG = KggAppRuntime.GlobalLogger;

    private EccWideTableSupport() {
    }

    /**
     * @param activeFieldsPerWorker 每个 worker 同时活跃的列数（读+写两侧可近似相加后再传入）
     */
    public static int capProcessorThreads(int requestedThreads, int activeFieldsPerWorker) {
        return capProcessorThreads(requestedThreads, activeFieldsPerWorker, DEFAULT_FD_BUDGET);
    }

    public static int capProcessorThreads(int requestedThreads, int activeFieldsPerWorker, int fdBudget) {
        int perWorker = Math.max(1, activeFieldsPerWorker);
        int maxThreads = Math.max(1, fdBudget / perWorker);
        int effective = Math.max(1, Math.min(requestedThreads, maxThreads));
        if (effective < requestedThreads) {
            LOG.warn("Reducing Processor threads from {} to {} (~{} active columns per worker; fd budget {}).",
                    requestedThreads, effective, perWorker, fdBudget);
        }
        return effective;
    }


}
