package edu.sysu.pmglab.annotation.database;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.io.livefile.LiveFile;

import java.io.IOException;

public enum DatabaseDescriptionConverter implements IDynamicConverter<DatabaseDescription> {
    INSTANCE;

    @Override
    public DatabaseDescription convert(String s, ArgumentBinding map) {
        String fieldsStr = map.get("field");
        String[] fields = null;
        if (fieldsStr != null && !fieldsStr.trim().isEmpty()) {
            fields = fieldsStr.trim().split(",");
        }
        String pathStr = map.get("path");
        LiveFile path = null;
        if (!pathStr.trim().isEmpty()) {
            try {
                path = LiveFile.of(pathStr);
            } catch (IOException e) {
                throw new RuntimeException(e);
            }
        }
        return new DatabaseDescription(map.get("name"), path, fields);
    }
}

