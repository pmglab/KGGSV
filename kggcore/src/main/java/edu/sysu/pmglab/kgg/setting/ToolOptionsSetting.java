package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.io.GenomicFileType;

import java.io.File;

public class ToolOptionsSetting {
    GenomicFileType inputGTYType;
    String appPath;
    String options;


    private ToolOptionsSetting(GenomicFileType inputGTYType, String options, String appPath) {
        this.options = options;
        this.appPath = appPath;
        this.inputGTYType = inputGTYType;
    }

    public String getAppPath() {
        return appPath;
    }

    public String getOptions() {
        return options;
    }

    public GenomicFileType getInputGTYType() {
        return inputGTYType;
    }

    public static class Converter implements IDynamicConverter<ToolOptionsSetting> {
        @Override
        public ToolOptionsSetting convert(String name, ArgumentBinding options) {
            String gtyTypeOption = options.get("gtyFormat").trim();
            String appPathOption = options.get("path");
            String plinkOption = options.get("options");


            if (appPathOption != null) {
                File filePath = new File(appPathOption);
                if (!filePath.exists()) {
                    throw new ParameterException("The plink application by --plink path " + appPathOption +
                            " does not exits.\nPlease download it from  https://www.cog-genomics.org/plink/2.0/ and put it under " + filePath.getParentFile());
//                    Downloader downloader = new Downloader(LiveFile.of(TOOL_URL+"download/lib/latest/kggsnv.jar"), localFile);
//                    downloader.download();
                }
            }
            if (plinkOption != null) {
                plinkOption = plinkOption.trim();

            }
            //FIXME: check the fieldNames exist
            return new ToolOptionsSetting(GenomicFileType.valueOf(gtyTypeOption), plinkOption, appPathOption);
        }
    }

    @Override
    public String toString() {
        return "Value{" +
                "options=" + options +
                ", path=" + appPath + "}";
    }
}
