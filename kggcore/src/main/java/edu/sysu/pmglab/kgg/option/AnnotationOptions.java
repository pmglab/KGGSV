package edu.sysu.pmglab.kgg.option;

import edu.sysu.pmglab.annotation.database.DatabaseDescription;
import edu.sysu.pmglab.annotation.database.DatabaseDescriptionConverter;
import edu.sysu.pmglab.annotation.database.IntervalDatabaseDescription;
import edu.sysu.pmglab.annotation.database.IntervalDatabaseDescriptionConverter;
import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.DynamicOption;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.container.interval.FloatInterval;
import edu.sysu.pmglab.container.rangelist.Int32RangeList;

import java.util.Set;

/**
 * 注释文件任务管道
 */
public class AnnotationOptions {
    // Frequency Database Options
    @DynamicOption(names = {"--freq-database", "-fd"}, args = {"name", "path=", "field=", "type=GTB"}, converter = DatabaseDescriptionConverter.class,
            repeated = true, arbitrary = true, description = "Set the reference databases used for allele frequency annotation.",
            documents = @DocItem(key = "Format", value = "--freq-database <name> [field=field1,field2,...] [path=file/path] [type=GTB]"))
    public DatabaseDescription[] freqDatabase;

    @Option(names = {"--db-af"}, description = "Exclude variants with alternative allele frequency (AF) outside the range [min, max] in frequency databases.",
            documents = @DocItem(key = "Format", value = "--db-af <min>~<max>"), group = "Annotation Filtration Options")
    public FloatInterval dbAf = new FloatInterval(0f, 1f);

    @Option(names = {"--db-maf"}, description = "Exclude variants with minor allele frequency (AF) outside the range [min, max] in frequency databases.",
            documents = @DocItem(key = "Format", value = "--db-maf <min>~<max>"), group = "Annotation Filtration Options")
    public FloatInterval dbMaf = new FloatInterval(0f, 1f);

    // Expression Database Options
    @DynamicOption(names = {"--exp-database", "-ed"}, args = {"name", "path=", "field=", "type=GTB"}, converter = DatabaseDescriptionConverter.class,
            repeated = true, arbitrary = true, description = "Set the reference databases used for expression annotation at variants.",
            documents = @DocItem(key = "Format", value = "--exp-database <name> [field=field1,field2,...] [path=file/path] [type=GTB]"))
    public DatabaseDescription[] expDatabase;

    @Option(names = {"--exp-range"}, description = "Exclude variants with expression values outside the range [min, max] in expression databases.",
            documents = @DocItem(key = "Format", value = "--exp-range <min>~<max>"), group = "Annotation Filtration Options")
    public FloatInterval expRange;

    // RSID Database Options
    @DynamicOption(names = {"--rsid-database", "-rd"}, args = {"name", "path=", "field=", "type=GTB"}, converter = DatabaseDescriptionConverter.class,
            repeated = true, arbitrary = true, description = "Set the dbSNP databases for RSID annotation at variants.",
            documents = @DocItem(key = "Format", value = "--rsid-database <name> [path=file/path] [field=field1,field2,...] [type=GTB]"))
    public DatabaseDescription[] rsidDatabase;

    @Option(names = {"--remove-no-rsid"}, arity = 0, description = "Exclude variants without RS IDs in dbSNP database.",
            documents = @DocItem(key = "Format", value = "--remove-no-rsid"), group = "Annotation Filtration Options")
    public boolean removeNoRSID = false;

    // Variant Annotation Database Options
    @DynamicOption(names = {"--variant-annotation-database", "-vad"}, args = {"name", "path=", "field=", "type=GTB"}, converter = DatabaseDescriptionConverter.class,
            repeated = true, arbitrary = true, description = "Set the reference databases used for annotation at variants.",
            documents = @DocItem(key = "Format", value = "--variant-annotation-database <name> [field=field1,field2,...] [path=file/path] [type=GTB]"))
    public DatabaseDescription[] varAnnotDatabase;

    // Region Annotation Database Options
    @DynamicOption(names = {"--region-annotation-database", "-rad"}, args = {"name=", "path=", "subID=", "marker=", "field="}, converter = IntervalDatabaseDescriptionConverter.class,
            repeated = true, description = "Set the reference databases used for annotation at genomic regions.",
            documents = @DocItem(key = "Format", value = "--region-annotation-database <name> [subID=id] [marker=marker] [path=file/path] [field=field1,field2,...]"))
    public IntervalDatabaseDescription[] epigeneAnnotDatabase;

    // Gene Model Database Options
    @DynamicOption(names = {"--gene-model-database", "-gmd"}, args = {"name=", "path=","field="}, converter = DatabaseDescriptionConverter.class,
            repeated = true, arbitrary = true, description = "Set the reference gene model databases for gene feature annotation.",
            documents = @DocItem(key = "Format", value = "--gene-model-database <name> [path=file/path]"))
    public DatabaseDescription[] geneDatabase = new DatabaseDescription[]{new DatabaseDescription("refgene", null, null)};

    // Gene Feature Options
    @Option(names = {"--gene-feature-included", "-gfi"}, description = "Retain variants with specified annotated gene features.",
            documents = @DocItem(key = "Format", value = "--gene-feature-included <range1>[,<range2>...]"), group = "Gene Annotation Options")
    public Int32RangeList geneFeatureIn = new Int32RangeList().addInterval(0, 17);

    @Option(names = {"--gene-excluded", "-ge"}, description = "Exclude variants with specified genes.",
            documents = @DocItem(key = "Format", value = "--gene-excluded <gene1>[,<gene2>...]"), group = "Gene Annotation Options")
    public Set<String> geneExcluded = null;

    @Option(names = {"--gene-retained", "-gr"}, description = "Retain variants with specified genes.",
            documents = @DocItem(key = "Format", value = "--gene-retained <gene1>[,<gene2>...]"), group = "Gene Annotation Options")
    public Set<String> geneRetained = null;

    @Option(names = {"--splicing-distance"}, description = "Set the base-pairs distance for defining splicing junction variants.",
            documents = @DocItem(key = "Format", value = "--splicing-distance <int>"), group = "Gene Annotation Options")
    public int splicingDis = 3;

    @Option(names = {"--upstream-distance"}, description = "Set the region length (bp) of upstream from transcription start site.",
            documents = @DocItem(key = "Format", value = "--upstream-distance <int>"), group = "Gene Annotation Options")
    public int upstreamDis = 1000;

    @Option(names = {"--downstream-distance"}, description = "Set the region length (bp) of downstream from transcription start site.",
            documents = @DocItem(key = "Format", value = "--downstream-distance <int>"), group = "Gene Annotation Options")
    public int downstreamDis = 1000;

    @Option(names = {"--disable-gene-feature", "-ngf"}, arity = 0, description = "Disable gene feature annotation.",
            documents = @DocItem(key = "Format", value = "--disable-gene-feature"), group = "Gene Annotation Options")
    public boolean noGeneFeature = false;

    @Option(names = {"--impute-cadd"}, arity = 0, description = "impute CADD Rawscore.",
            documents = @DocItem(key = "Format", value = "--impute-cadd"), group = "Gene Annotation Options")
    public boolean imputeCADD = false;
    public int insContextSize = 4;
    public ContextCenterType insContextCenterType = ContextCenterType.POS;
    public int delContextSize = 50;
    public ContextCenterType delContextCenterType = ContextCenterType.SEQ_MID_POINT;
    public enum ContextCenterType {
        POS, SEQ_MID_POINT
    }
}
