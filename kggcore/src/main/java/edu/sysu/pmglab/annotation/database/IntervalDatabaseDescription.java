package edu.sysu.pmglab.annotation.database;

import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.io.livefile.LiveFile;

import java.io.IOException;
import java.util.HashSet;
import java.util.Set;

public class IntervalDatabaseDescription {
    final String name;
    final LiveFile path;
    final String geoID;
    final String markerID;
    boolean isGib;
    final Set<String> fields;

    public String getName() {
        return name;
    }

    public LiveFile getPath() {
        return path;
    }

    public Set<String> getFields() {
        return fields;
    }

    public IntervalDatabaseDescription(String name, LiveFile path, String geoID, String markerID, String field) {
        this.path = path;
        this.geoID = geoID;
        this.markerID = markerID;
        if (name.toLowerCase().startsWith("eipmap")) {
            String subName = name.substring(6);
            if (path == null) {
                this.isGib = false;
                this.name = subName.isEmpty() ? "EipMapDatabase_" + geoID + "_" + markerID : name;
            } else {
                ECCTable table = new ECCTable(path);

               // this.isGib = table.tryAttach(GenomicIntervalPlugin.class) != null;
                this.name = name;
            }
        } else {
            this.name = name;
            this.isGib = false;
        }
        if (field != null && !field.isEmpty()) {
            String[] fields = field.split(",");
            this.fields = new HashSet<>();
            for (String field0 : fields) {
                if (field0.trim().isEmpty()) {
                    continue;
                }
                this.fields.add(field0.trim());
            }
        } else {
            this.fields = null;
        }
    }

    public String getGeoID() {
        return geoID;
    }

    public String getMarkerID() {
        return markerID;
    }

    public boolean isGib() {
        return isGib;
    }

    //    public IntervalDatabaseDescription(String name, String path, String[] fields) {
//        this.name = name;
//        this.path = path;
//        if (fields != null && fields.length > 0) {
//            this.fields = new HashSet<>();
//            for (String field : fields) {
//                if (field.trim().length() == 0) {
//                    continue;
//                }
//                this.fields.add(field.trim());
//            }
//        } else {
//            this.fields = null;
//        }
//        //this.fields = fields == null ? null : DList.wrap(fields).toUnmodifiableSet();
//    }

    @Override
    public String toString() {
        return "DatabaseDescription{" +
                "name='" + name + '\'' +
                ", path='" + path + '\'' +
                // (fields == null ? "" : ", fields=" + DList.wrap(fields).joinToString(",")) +
                '}';
    }
}