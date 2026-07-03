package edu.sysu.pmglab.sdfa.nagf;

import edu.sysu.pmglab.ecc.field.FieldGroupMeta;
import edu.sysu.pmglab.ecc.type.FieldType;

import java.io.File;

/**
 * @author Wenjie Peng
 * @create 2025-08-25 08:57
 * @description
 */
public class NAGFBasedCCF {
    File outputDir;
    File inputNAGFFile;
    boolean geneLevel;


    public void convert(){

    }


    private enum NAGFCCFFields {
        GENE_LEVEL(
                (FieldGroupMeta)new FieldGroupMeta()
                        .addField("Gene", FieldType.string)
                        .addField("IsCoding", FieldType.bool)
                        .addField("Upstream", FieldType.float16List)
                        .addField("UTR5", FieldType.float16List)
                        .addField("CodingExon", FieldType.float16List)
                        .addField("Exon", FieldType.float16List)
                        .addField("Intro", FieldType.float16List)
                        .addField("UTR3", FieldType.float16List)
                        .addField("Downstream", FieldType.float16List)
        ),
        TRANSCRIPT_LEVEL(
                (FieldGroupMeta)new FieldGroupMeta()
                        .addField("Gene", FieldType.string)
                        .addField("RNA", FieldType.string)
                        .addField("IsCoding", FieldType.bool)
                        .addField("Upstream", FieldType.float16List)
                        .addField("UTR5", FieldType.float16List)
                        .addField("CodingExon", FieldType.float16List)
                        .addField("Exon", FieldType.float16List)
                        .addField("Intro", FieldType.float16List)
                        .addField("UTR3", FieldType.float16List)
                        .addField("Downstream", FieldType.float16List)
        );

        final FieldGroupMeta metas;

        NAGFCCFFields(FieldGroupMeta metas) {
            this.metas = metas;
        }

        public FieldGroupMeta getMetas() {
            return metas;
        }
    }
}
