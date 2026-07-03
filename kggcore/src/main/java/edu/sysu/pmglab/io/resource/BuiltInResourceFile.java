package edu.sysu.pmglab.io.resource;

import java.util.Objects;

/**
 * One remote/local file pair within a built-in resource entry.
 */
public final class BuiltInResourceFile {
    private final String remoteFileName;
    private final String localFileName;

    public BuiltInResourceFile(String remoteFileName, String localFileName) {
        this.remoteFileName = remoteFileName;
        this.localFileName = localFileName;
    }

    public String remoteFileName() {
        return remoteFileName;
    }

    public String localFileName() {
        return localFileName;
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;
        BuiltInResourceFile that = (BuiltInResourceFile) o;
        return Objects.equals(remoteFileName, that.remoteFileName) &&
                Objects.equals(localFileName, that.localFileName);
    }

    @Override
    public int hashCode() {
        return Objects.hash(remoteFileName, localFileName);
    }

    @Override
    public String toString() {
        return "BuiltInResourceFile[" +
                "remoteFileName=" + remoteFileName +
                ", localFileName=" + localFileName +
                ']';
    }
}