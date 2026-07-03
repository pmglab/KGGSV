package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.option.KggBooleanOption;

import java.io.File;
import java.io.IOException;

public class InteractionSetting {
    LiveFile interactionUnitFile = null;
    double scoreFilterThreshold = 0.0;
    String separator = ",";
    boolean hasHeader = true;

    public String getSeparator() {
        return separator;
    }

    public boolean isHasHeader() {
        return hasHeader;
    }

    public LiveFile getInteractionUnitFile() {
        return interactionUnitFile;
    }

    public double getScoreFilterThreshold() {
        return scoreFilterThreshold;
    }

    public InteractionSetting(String interactionUnitFile, double scoreFilterThreshold, boolean hasHeader, String separator) throws IOException {
        this.interactionUnitFile = LiveFile.of(interactionUnitFile);
        this.scoreFilterThreshold = scoreFilterThreshold;
        this.hasHeader = hasHeader;
        this.separator = separator;
    }

    @Override
    public String toString() {
        return "Value{" +
                "" +
                ", interaction Unit File=" + interactionUnitFile.path() +
                ", score Filter Threshold=" + scoreFilterThreshold +
                ", hasHead='" + (hasHeader ? "y" : "n") +
                ", separator='" + separator +
                '}';
    }

    public static class Converter implements IDynamicConverter<InteractionSetting> {
        @Override
        public InteractionSetting convert(String name, ArgumentBinding options) {
            // --runner <fieldGroup@field>,<fieldGroup@field>,... [c=<int>,<int>,<int>] [combine=y/n]
            String correctFormat = "Positional argument of --interaction follows keyword argument: file=path threshold=float";
            String path = null;
            float threshold = 0.5F;
            boolean hasHeader = true;

            String fileOption = options.get("file");
            String thresholdOption = options.get("threshold");
            String hasHeaderOption = options.get("hasHead");
            String separator = options.get("sep");

            if (thresholdOption == null) {
                throw new ParameterException("Threshold should not be null in IRunner.");
            } else {
                if (Float.parseFloat(thresholdOption) >= 1 || Float.parseFloat(thresholdOption) <= 0) {
                    throw new ParameterException("The threshold should be between 0 and 1.");
                } else {
                    threshold = Float.parseFloat(thresholdOption);
                }
            }

            if (fileOption == null) {
                throw new ParameterException("File should not be null in IRunner");
            } else {
                File file = new File(fileOption);
                if (!file.exists() || !file.isFile()) {
                    throw new IllegalArgumentException("The file at the given path does not exist or is not a valid file: " + fileOption);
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
                return new InteractionSetting(path, threshold, hasHeader, separator);
            } catch (IOException e) {
                throw new RuntimeException(e);
            }
        }
    }
}
