package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;

import java.util.Arrays;

public class PubMedFieldsSetting {
    String field ;
    String[] keywords;


    private PubMedFieldsSetting(String[] keywords, String field) {
        this.keywords = keywords;
        this.field = field;
    }

    public String getField() {
        return field;
    }

    public String[] getKeywords() {
        return keywords;
    }

    public static class Converter implements IDynamicConverter<PubMedFieldsSetting> {
        @Override
        public PubMedFieldsSetting convert(String name, ArgumentBinding options) {
            // --pubmed-mining disease+name1,disease+name2 [field=Title/Abstract]
            String fieldName = null;
            String[] keywords = null;

            String fieldNameOption = options.get("field");
            String keywordsOption = options.get("keywords");


            if (fieldNameOption != null) {
                fieldName = fieldNameOption;
                if (!fieldName.equals("Title/Abstract") && !fieldName.equals("Text+Word")) {
                    throw new ParameterException("Invalid field name in --pubmed-mining! " +
                            "Positional argument of --pubmed-mining follows keyword argument: <keyword1,keyword2,...> [field='Title/Abstract'/'Text+Word']");
                }
            }
            if (keywordsOption != null) {
                keywords = keywordsOption.split(",");

            }
            //FIXME: check the fieldNames exist
            return new PubMedFieldsSetting(keywords,fieldName);
        }
    }

    @Override
    public String toString() {
        return "Value{" +
                "keywords=" + Arrays.toString(keywords) +
                ", field=" + field +"}";
    }
}
