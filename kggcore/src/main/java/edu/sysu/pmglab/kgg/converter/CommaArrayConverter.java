package edu.sysu.pmglab.kgg.converter;

import edu.sysu.pmglab.commandparser.converter.basic.StringConverter;
import edu.sysu.pmglab.commandparser.converter.collection.DelimitedArrayConverter;

public class CommaArrayConverter extends DelimitedArrayConverter<String> {
    public CommaArrayConverter() {
        super(StringConverter.INSTANCE, ",", String.class);  // 加上第三个参数
    }
}