package edu.sysu.pmglab.kgg.option;

/**
 * 聚合解析后的四类 IO/质控/环境选项，供管道与任务传递（自身无命令行注解）。
 */
public final class KggIoOptionBundles {

    public final InputOptions inputOptions;
    public final OutputOptions outputOptions;
    public final GenomicQCOptions genomicQCOptions;
    public final PopupQCOptions popupQCOptions;
    public final RuntimeOptions runtimeOptions;
    public final VCFQualityControlOptions vcfSuppOptions;

    public KggIoOptionBundles(InputOptions inputOptions, OutputOptions outputOptions,GenomicQCOptions genomicQCOptions,
                            PopupQCOptions popupQCOptions,  VCFQualityControlOptions  vcfSuppOptions, RuntimeOptions runtimeOptions) {
        this.inputOptions = inputOptions;
        this.outputOptions = outputOptions;
        this.genomicQCOptions = genomicQCOptions;
        this.popupQCOptions = popupQCOptions;
        this.runtimeOptions = runtimeOptions;
        this.vcfSuppOptions = vcfSuppOptions;

    }
}
