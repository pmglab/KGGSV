package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.option.KggBooleanOption;

import java.io.File;
import java.io.IOException;
import java.util.Arrays;

public class GeneSetAssocSetting {
    LiveFile path = null;
    String separator;
    float threshold = 0.5F;
    boolean hasHeader = true;
    String[] weightFields = null;
    boolean combine = true;
    int idIndex = 0;
    int urlIndex = 1;
    int geneStartIndex = 2;

    public boolean isCombine() {
        return combine;
    }

    public String[] getWeightFields() {
        return weightFields;
    }

    public LiveFile getPath() {
        return path;
    }

    public float getThreshold() {
        return threshold;
    }


    public GeneSetAssocSetting(LiveFile path, String separator, float threshold, boolean hasHeader, String[] weightFields, boolean combine, int idIndex, int urlIndex, int geneStartIndex) {
        this.path = path;
        this.separator = separator;
        this.threshold = threshold;
        this.hasHeader = hasHeader;
        this.weightFields = weightFields;
        this.combine = combine;
        this.idIndex = idIndex;
        this.urlIndex = urlIndex;
        this.geneStartIndex = geneStartIndex;
    }

    public int getIdIndex() {
        return idIndex;
    }

    public int getUrlIndex() {
        return urlIndex;
    }

    public int getGeneStartIndex() {
        return geneStartIndex;
    }

    @Override
    public String toString() {
        return "Value{" +
                ", weight=" + Arrays.toString(weightFields) +
                ", combineWeight='" + (combine ? "y" : "n") +
                ", interaction Unit File=" + path +
                ", score Filter Threshold=" + threshold +
                ", hasHead='" + (hasHeader ? "y" : "n") +
                ", separator='" + separator +
                ", idIndex=" + idIndex +
                ", urlIndex=" + urlIndex +
                ", geneStartIndex=" + geneStartIndex +
                '}';
    }

    public static class Converter implements IDynamicConverter<GeneSetAssocSetting> {
        @Override
        public GeneSetAssocSetting convert(String name, ArgumentBinding options) {
            // --runner <fieldGroup@field>,<fieldGroup@field>,... [c=<int>,<int>,<int>] [combine=y/n]
            String correctFormat = "Positional argument of --gene-set-assoc follows keyword argument: [weight=<field3>,<field4>][combineWeight=y/n]";
            String path = null;
            float threshold = 0.5F;
            boolean hasHeader = true;
            String[] weightFieldNames = null;
            boolean composite = true;
            String weightFieldOption = options.get("weight");
            String combineWeightOption = options.get("combineWeight");
            String fileOption = options.get("file");
            String thresholdOption = options.get("threshold");
            String hasHeaderOption = options.get("hasHead");
            String separator = options.get("sep");
            String idIndexOption = options.get("idIndex");
            int idIndex = Integer.parseInt(idIndexOption);
            int urlIndex = Integer.parseInt(options.get("urlIndex"));
            int geneStartIndex = Integer.parseInt(options.get("geneStartIndex"));

            if (weightFieldOption != null) {
                if (weightFieldOption.trim().isEmpty()) {
                    weightFieldNames = new String[0];
                } else {
                    weightFieldNames = weightFieldOption.split(",");
                }
            }

            if (combineWeightOption != null) {
                composite = KggBooleanOption.parseParameter(combineWeightOption, "combineWeight");
            }
            if (thresholdOption != null && !thresholdOption.isEmpty()) {
                if (Float.parseFloat(thresholdOption) >= 1 || Float.parseFloat(thresholdOption) <= 0) {
                    throw new ParameterException("The threshold should be between 0 and 1 for --gene-set-assoc.");
                } else {
                    threshold = Float.parseFloat(thresholdOption);
                }
            }


            if (fileOption == null) {
                throw new ParameterException("File should not be null in IRunner");
            } else {
                File file = new File(fileOption);
                if (!file.exists() || !file.isFile()) {
                    throw new IllegalArgumentException("The file at the given path of --gene-set-assoc does not exist or is not a valid file: " + fileOption);
                }
                path = fileOption;
            }

            if (!(separator.equals("TAB") || separator.equals("COMMA") || separator.equals("SEMICOLON") || separator.equals("BLANK"))) {
                throw new ParameterException("Invalid separator: " + separator + ". Supported separators are TAB, COMMA, SEMICOLON, and BLANK.");
            } else {
                switch (separator) {
                    case "TAB":
                        separator = "\t";
                        break;
                    case "COMMA":
                        separator = ",";
                        break;
                    case "SEMICOLON":
                        separator = ";";
                        break;
                    case "BLANK":
                        separator = " ";
                        break;
                }
            }
            hasHeader = KggBooleanOption.parseOptional(hasHeaderOption, true, "hasHead");
            try {
                return new GeneSetAssocSetting(LiveFile.of(path), separator, threshold, hasHeader, weightFieldNames, composite, idIndex, urlIndex, geneStartIndex);
            } catch (IOException e) {
                throw new RuntimeException(e);
            }
        }
    }
}
