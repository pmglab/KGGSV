package edu.sysu.pmglab.annotation.database;

import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.io.livefile.LiveFile;

import java.util.HashSet;
import java.util.Set;

public class DatabaseDescription {
    String name;
    LiveFile path;
    final Set<String> fields;

    public String getName() {
        return name;
    }

    public LiveFile getPath() {
        return path;
    }

    public void setPath(LiveFile path) {
        this.path = path;
    }

    public Set<String> getFields() {
        return fields;
    }

    public DatabaseDescription(String name, LiveFile path, String[] fields) {
        this.name = name;
        this.path = path;
        if (fields != null && fields.length > 0) {
            this.fields = new HashSet<>();
            for (String field : fields) {
                if (field.trim().isEmpty()) {
                    continue;
                }
                this.fields.add(field.trim());
            }
        } else {
            this.fields = null;
        }
        //this.fields = fields == null ? null : DList.wrap(fields).toUnmodifiableSet();
    }

    public DatabaseDescription(String name, String[] fields) {
        this.name = name;
        this.path = null;
        if (fields != null && fields.length > 0) {
            this.fields = new HashSet<>();
            for (String field : fields) {
                if (field.trim().isEmpty()) {
                    continue;
                }
                this.fields.add(field.trim());
            }
        } else {
            this.fields = null;
        }
        //this.fields = fields == null ? null : DList.wrap(fields).toUnmodifiableSet();
    }

    public DatabaseDescription(String name) {
        this.name = name;
        this.path = null;
        this.fields = null;
    }

    @Override
    public String toString() {
        return "DatabaseDescription{" +
                "name='" + name + '\'' +
                ", path='" + (path == null ? "." : path.path()) + '\'' +
                (fields == null ? "" : ", fields=" + DList.wrap(String.valueOf(fields)).joinToString(",")) +
                '}';
    }
}