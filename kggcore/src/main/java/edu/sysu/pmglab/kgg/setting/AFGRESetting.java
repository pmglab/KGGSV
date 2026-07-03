package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.kgg.option.KggBooleanOption;

import java.util.Arrays;

public class AFGRESetting {
    String[] fields = null;
    int[] cs = null;
    boolean combine = false;

    public String[] getFields() {
        return fields;
    }

    public int[] getCs() {
        return cs;
    }

    public boolean isCombine() {
        return combine;
    }

    private AFGRESetting(String[] fields, int[] cs, boolean combine) {
        this.fields = fields;
        this.cs = cs;
        this.combine = combine;

    }

    @Override
    public String toString() {
        return "Value{" +
                "fields=" + Arrays.toString(fields) +
                ", c=" + Arrays.toString(cs) +
                ", combine='" + (combine ? "y" : "n") + '\'' +
                '}';
    }

    public static class Converter implements IDynamicConverter<AFGRESetting> {
        @Override
        public AFGRESetting convert(String name, ArgumentBinding options) {
            // --afgre <fieldGroup::field>,<fieldGroup::field>,... [c=<int>,<int>,<int>] [combine=T/F|true/false]
            String[] fieldNames = null;
            int[] cVs = null;
            String fieldNameOption = options.get("field");
            String scalesOption = options.get("scale");
            String compositeOption = options.get("combine");

            if (fieldNameOption != null) {
                fieldNames = fieldNameOption.split(",");
            }
            if (scalesOption != null) {
                String[] cVsStr = scalesOption.split(",");
                cVs = new int[cVsStr.length];
                for (int i = 0; i < cVs.length; i++) {
                    cVs[i] = Integer.parseInt(cVsStr[i]);
                }
            }
            boolean composite = KggBooleanOption.parseOptional(compositeOption, true, "combine");
            if (fieldNames == null) {
                throw new ParameterException("Positional argument of --afgre follows keyword argument: <field> [c=10,100,1000] [combine=T]");
            } else if (cVs == null) {
                throw new ParameterException("Positional argument of --afgre follows keyword argument: <field> [c=10,100,1000] [combine=T]");
            }

            //FIXME: check the fieldNames exist
            return new AFGRESetting(fieldNames, cVs, composite);
        }
    }
}
