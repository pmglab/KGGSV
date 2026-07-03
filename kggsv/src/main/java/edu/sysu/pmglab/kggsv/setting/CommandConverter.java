package edu.sysu.pmglab.kggsv.setting;

import edu.sysu.pmglab.commandparser.converter.IConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.container.list.DList;

public enum CommandConverter implements IConverter<String[]> {
    INSTANCE;

    @Override
    public String[] convert(String name, String... values) {
        if (values.length == 0) {
            return null;
        } else if (values.length == 1) {
            return new String[]{values[0]};
        } else {
            throw new ParameterException("Invalid parameter \"" + name + "\": couldn't convert \"" + DList.wrap(values).joinToString(" ") + "\" to a file object (1 positional argument required)");
        }
    }
}