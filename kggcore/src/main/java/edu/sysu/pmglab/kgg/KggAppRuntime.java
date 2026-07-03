package edu.sysu.pmglab.kgg;

import edu.sysu.pmglab.gecc.toolkit.liftover.LiftOvers;
import edu.sysu.pmglab.io.GlobalPedIndividuals;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import java.io.IOException;

/**
 * 多产品（KGGSNV、KGGSTR 等）共享的运行时入口：统一日志名、全局 TaskTracker、pedigree 日志等，
 * 避免 kggcommon 反向依赖某一具体 command.SetupApplication。
 */
public final class KggAppRuntime {

    public static final Logger GlobalLogger = LoggerFactory.getLogger("KGG");

    private static volatile GlobalPedIndividuals.InfoLogger pedIndividualsInfoOverride;

    private static final GlobalPedIndividuals.InfoLogger DEFAULT_PED_LOGGER =
            (format, args) -> GlobalLogger.info(format, args);

    private static volatile TaskTracker globalTaskTracker;
    public static final String RESOURCE_URL = "https://idc.biosino.org/pmglab/resource/kgg/kggsnv/resources/";
    private KggAppRuntime() {
    }


    static {
        try {
            globalTaskTracker = new TaskTracker();
            // 如果成功，注册 Shutdown Hook
            Runtime.getRuntime().addShutdownHook(new Thread(() -> {
                try {
                    globalTaskTracker.close();
                } catch (IOException e) {
                    throw new RuntimeException(e);
                }
            }));
            LiftOvers.register("hg19ToHg38", "./resources/liftover/hg19ToHg38.over.chain.gz","https://hgdownload.soe.ucsc.edu/gbdb/hg19/liftOver/hg19ToHg38.over.chain.gz");

        } catch (IOException e) {
            throw new RuntimeException("Failed to initialize the global TaskTracker due to a root I/O error", e);
        }
    }
    /**
     * 设置 pedigree / 全局个体加载时的 info 日志实现；传 null 则恢复为 {@link #GlobalLogger}。
     */
    public static void setPedIndividualsInfoLogger(GlobalPedIndividuals.InfoLogger logger) {
        pedIndividualsInfoOverride = logger;
    }

    public static GlobalPedIndividuals.InfoLogger pedIndividualsInfoLogger() {
        GlobalPedIndividuals.InfoLogger o = pedIndividualsInfoOverride;
        return o != null ? o : DEFAULT_PED_LOGGER;
    }

    public static TaskTracker globalTaskTracker() {
        TaskTracker t = globalTaskTracker;
        if (t == null) {
            throw new IllegalStateException(
                    "Global TaskTracker is not initialized. Call KggAppRuntime.setGlobalTaskTracker from application entry.");
        }
        return t;
    }
}
