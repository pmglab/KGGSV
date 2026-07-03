package edu.sysu.pmglab.io.resource;

import java.util.List;
import java.util.Objects;

/**
 * Specification of a built-in resource alias under {@code resources.<category>.…}.
 */
public final class BuiltInResourceSpec {
    private final String alias;
    private final String category;
    private final String refGenome;
    private final List<BuiltInResourceFile> files;

    public BuiltInResourceSpec(String alias, String category, String refGenome, List<BuiltInResourceFile> files) {
        this.alias = alias;
        this.category = category;
        this.refGenome = refGenome;
        this.files = files;
    }

    public String alias() {
        return alias;
    }

    public String category() {
        return category;
    }

    public String refGenome() {
        return refGenome;
    }

    public List<BuiltInResourceFile> files() {
        return files;
    }

    public String primaryLocalFileName() {
        return files.get(0).localFileName();
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        BuiltInResourceSpec that = (BuiltInResourceSpec) o;
        return Objects.equals(alias, that.alias) &&
                Objects.equals(category, that.category) &&
                Objects.equals(refGenome, that.refGenome) &&
                Objects.equals(files, that.files);
    }

    @Override
    public int hashCode() {
        return Objects.hash(alias, category, refGenome, files);
    }

    @Override
    public String toString() {
        return "BuiltInResourceSpec[" +
                "alias=" + alias +
                ", category=" + category +
                ", refGenome=" + refGenome +
                ", files=" + files +
                ']';
    }
}