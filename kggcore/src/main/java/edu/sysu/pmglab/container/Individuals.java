package edu.sysu.pmglab.container;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.ecc.LiteTable;
import edu.sysu.pmglab.ecc.field.FieldGroupMeta;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.format.NumberFormatter;
import edu.sysu.pmglab.io.text.TextRecord;
import edu.sysu.pmglab.io.text.reader.IHeaderParser;
import edu.sysu.pmglab.io.text.reader.IMetadataParser;
import edu.sysu.pmglab.io.text.reader.Separator;
import edu.sysu.pmglab.io.text.reader.TextRecordReader;
import edu.sysu.pmglab.io.text.writer.IHeaderFormatter;
import edu.sysu.pmglab.io.text.writer.TextRecordWriter;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Set;
import java.nio.file.Paths;
import java.nio.file.StandardCopyOption;

/**
 * 通用个体信息容器（FID/IID/SEX/phenotype/covariates）。
 */
public class Individuals {
    boolean isBinaryPhenotype;

    public boolean isBinaryPhenotype() {
        return isBinaryPhenotype;
    }

    public void setBinaryPhenotype(boolean binaryPhenotype) {
        isBinaryPhenotype = binaryPhenotype;
    }

    public static final String INDIVIDUALS_TABLE_KEY = "$INDIVIDUALS_TABLE";
    final LiteTable individuals;
    final IndexableSet<String> UIDs;

    public Individuals() {
        this.individuals = new LiteTable(
                new FieldGroupMeta(null)
                        .addField("FID", FieldType.string)
                        .addField("IID", FieldType.string)
                        .addField("PID", FieldType.string)
                        .addField("MID", FieldType.string)
                        .addField("SEX", FieldType.int32)
                        .addField("phenotypes", FieldType.float64Array)
                        .addField("hasGenotypes", FieldType.bool)
                        .addField("covarTraits", FieldType.float64Array)
                        .addField("UID", FieldType.string)
        );
        this.UIDs = new LinkedSet<>();
    }

    private Individuals(LiteTable individuals, IndexableSet<String> UIDs) {
        this.individuals = individuals;
        this.UIDs = UIDs;
    }

    public ECCOptionItem save() {
        return new ECCOptionItem(INDIVIDUALS_TABLE_KEY, FieldType.litetable, individuals);
    }

    public static Individuals load(Bytes bytes) {
        LiteTable table = FieldType.litetable.decode(bytes);
        IndexableSet<String> uidSet = new LinkedSet<>();

        for (int i = 0; i < table.numOfRecords(); i++) {
            uidSet.add(table.get(i, "UID"));
        }

        return new Individuals(table.asUnmodifiable(), uidSet.asUnmodifiable());
    }

    public IndexableSet<String> getUIDs() {
        return UIDs.asUnmodifiable();
    }

    public boolean isEmpty() {
        return this.UIDs.isEmpty();
    }

    public <T> T get(String UID, String field) {
        return this.individuals.get(this.UIDs.indexOf(UID), field);
    }

    public <T> T get(int UIDIndex, String field) {
        return this.individuals.get(UIDIndex, field);
    }

    public Individuals set(String UID, String field, Object value) {
        this.individuals.set(this.UIDs.indexOf(UID), field, value);
        return this;
    }

    public Individuals set(int UIDIndex, String field, Object value) {
        this.individuals.set(UIDIndex, field, value);
        return this;
    }

    public Individuals clear() {
        this.UIDs.clear();
        this.individuals.clearRecords();
        return this;
    }

    public void export2PlinkFamFile(File outputPath) throws IOException {
        TextRecordReader reader = TextRecordReader.setInput(outputPath)
                .setHeaderParser(IHeaderParser.beginWith("ID", false))
                .setMetadataParser(IMetadataParser.BEGIN_WITH_1_NUMBER_SIGN)
                .setSeparator(Separator.TAB)
                .instance();
        TextRecord input;
        String[] outputCols = new String[]{"FID", "IID", "PID", "MID", "SEX", "phenotypes", "covarTraits"};
        TextRecordWriter writer = TextRecordWriter.setOutput(outputPath + ".tmp")
                .setHeaderFormatter(IHeaderFormatter.NO_HEADER_LINE)
                .addFields(outputCols)
                .instance();
        IndexableSet<String> uIDs = this.getUIDs();
        TextRecord output = writer.getRecord();
        while ((input = reader.read()) != null) {
            for (int i = 0; i < 5; i++) {
                output.set(i, input.get(i));
            }

            int uidIndex = uIDs.indexOf(output.get("IID").toString());
            double pheno = this.individuals.get(uidIndex, "phenotypes");
            output.set(5, NumberFormatter.convertDoubleToStringWithoutTrailingZeros(pheno));
            double[] covars = this.individuals.get(uidIndex, "covarTraits");
            for (int i = 0; i < covars.length; i++) {
                output.set(i + 6, NumberFormatter.convertDoubleToStringWithoutTrailingZeros(covars[i]));
            }
            writer.write(output);
        }
        writer.close();
        reader.close();
        String oldFilePath = outputPath.getCanonicalPath();
        Files.move(Paths.get(outputPath + ".tmp"), Paths.get(oldFilePath), StandardCopyOption.REPLACE_EXISTING);
    }

    public void export2PlinkSamFile(File outputPath) throws IOException {
        TextRecordReader reader = TextRecordReader.setInput(outputPath)
                .setHeaderParser(IHeaderParser.BEGIN_WITH_1_NUMBER_SIGN)
                .setMetadataParser(IMetadataParser.BEGIN_WITH_1_NUMBER_SIGN)
                .setSeparator(Separator.TAB)
                .instance();
        TextRecord input;
        String[] outputCols = new String[]{"IID", "SID", "PAT", "MAT", "SEX", "phenotypes", "covarTraits"};
        TextRecordWriter writer = TextRecordWriter.setOutput(outputPath + ".tmp")
                .setHeaderFormatter(IHeaderFormatter.BEGIN_WITH_1_NUMBER_SIGN)
                .addFields(outputCols)
                .instance();
        IndexableSet<String> uIDs = this.getUIDs();
        TextRecord output = writer.getRecord();
        while ((input = reader.read()) != null) {
            output.set(0, input.get(0));
            int uidIndex = uIDs.indexOf(output.get(0).toString());
            output.set("SID", this.individuals.get(uidIndex, "FID").toString());
            output.set("PAT", this.individuals.get(uidIndex, "PID").toString());
            output.set("MAT", this.individuals.get(uidIndex, "MID").toString());
            output.set("SEX", this.individuals.get(uidIndex, "SEX").toString());

            double pheno = this.individuals.get(uidIndex, "phenotypes");
            output.set(5, NumberFormatter.convertDoubleToStringWithoutTrailingZeros(pheno));
            double[] covars = this.individuals.get(uidIndex, "covarTraits");
            for (int i = 0; i < covars.length; i++) {
                output.set(i + 6, NumberFormatter.convertDoubleToStringWithoutTrailingZeros(covars[i]));
            }
            writer.write(output);
        }
        writer.close();
        reader.close();
        String oldFilePath = outputPath.getCanonicalPath();
        Files.move(Paths.get(outputPath + ".tmp"), Paths.get(oldFilePath), StandardCopyOption.REPLACE_EXISTING);
    }

    public synchronized void add(String UID, Object... values) {
        if (this.UIDs.contains(UID)) {
            int uidIndex = this.UIDs.indexOf(UID);
            for (int i = 0; i < Math.min(values.length, this.individuals.numOfFields()); i++) {
                this.individuals.set(uidIndex, i, values[i]);
            }
        } else {
            this.UIDs.add(UID);
            this.individuals.add(values);
        }
    }

    /**
     * 按 UID 删除一行，保持 {@link #getUIDs()} 与内部表行序一致。
     *
     * @return 若存在该 UID 并已删除则为 true
     */
    public synchronized boolean remove(String UID) {
        int idx = this.UIDs.indexOf(UID);
        if (idx < 0) {
            return false;
        }
        this.individuals.removeByIndex(idx);
        this.UIDs.remove(UID);
        return true;
    }

    /**
     * 批量删除：相对逐条 {@link #remove(String)}，在大队列（例如数十万样本）上为线性时间；
     * 逐条删除时 {@link IndexableSet#indexOf} 与表行移动会反复扫描，总体接近 O(k×n)。
     *
     * @param uidsToRemove 要删除的 UID 集合；null 或空则返回 0
     * @return 实际删除的行数
     */
    public synchronized int removeAllIn(Set<String> uidsToRemove) {
        if (uidsToRemove == null || uidsToRemove.isEmpty()) {
            return 0;
        }
        final int n = this.UIDs.size();
        if (n == 0) {
            return 0;
        }
        boolean anyHit = false;
        for (int i = 0; i < n; i++) {
            if (uidsToRemove.contains(this.UIDs.valueOf(i))) {
                anyHit = true;
                break;
            }
        }
        if (!anyHit) {
            return 0;
        }
        int estimatedKept = n - Math.min(uidsToRemove.size(), n);
        ArrayList<String> keptUIDs = new ArrayList<>(Math.max(16, estimatedKept));
        ArrayList<Object[]> keptRows = new ArrayList<>(Math.max(16, estimatedKept));
        for (int i = 0; i < n; i++) {
            String uid = this.UIDs.valueOf(i);
            if (uidsToRemove.contains(uid)) {
                continue;
            }
            keptUIDs.add(uid);
            keptRows.add(new Object[]{
                    this.individuals.get(i, "FID"),
                    this.individuals.get(i, "IID"),
                    this.individuals.get(i, "PID"),
                    this.individuals.get(i, "MID"),
                    this.individuals.get(i, "SEX"),
                    this.individuals.get(i, "phenotypes"),
                    this.individuals.get(i, "hasGenotypes"),
                    this.individuals.get(i, "covarTraits"),
                    this.individuals.get(i, "UID")
            });
        }
        final int removed = n - keptUIDs.size();
        this.UIDs.clear();
        this.individuals.clearRecords();
        for (int j = 0; j < keptUIDs.size(); j++) {
            String uid = keptUIDs.get(j);
            Object[] v = keptRows.get(j);
            this.UIDs.add(uid);
            this.individuals.add(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8]);
        }
        return removed;
    }

    public int size() {
        return this.UIDs.size();
    }

    public int indexOf(String UID) {
        return this.UIDs.indexOf(UID);
    }
}
