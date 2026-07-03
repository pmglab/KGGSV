package edu.sysu.pmglab.kggsv.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;

import java.util.Arrays;
import java.util.HashSet;
import java.util.Set;

public class AssociationOptionSetting {
    String[] associationMethod = null;

    boolean standardBeta = false;
    int[] interactions = null;
    boolean useInter = false;
    int cell = 0;

    // 新增成员变量
    int bootstrapNum = 0;
    double bootstrapPCut = 0.0;

    // 更新构造函数
    public AssociationOptionSetting(String[] associationMethod, boolean useInter,
                                    int[] interactions, boolean standardBeta, int cell,
                                    int bootstrapNum, double bootstrapPCut) {
        this.associationMethod = associationMethod;
        this.useInter = useInter;
        this.interactions = interactions;
        this.standardBeta = standardBeta;
        this.cell = cell;
        this.bootstrapNum = bootstrapNum;
        this.bootstrapPCut = bootstrapPCut;
    }

    public String[] getAssociationMethod() {
        return associationMethod;
    }

    public boolean isUseInter() {
        return useInter;
    }

    public int[] getInteractionParameters() {
        return interactions;
    }



    public boolean getStandardBeta() {
        return standardBeta;
    }

    public int getCell() {
        return cell;
    }

    // 新增 Getter 方法
    public int getBootstrapNum() {
        return bootstrapNum;
    }

    public double getBootstrapPCut() {
        return bootstrapPCut;
    }

    @Override
    public String toString() {
        return "AssociationOptionSetting{" +
                "associationMethod=" + Arrays.toString(associationMethod) +
                ", standardBeta=" + standardBeta +
                ", interactions=" + Arrays.toString(interactions) +
                ", useInter=" + useInter +
                ", cell=" + cell +
                ", bootstrapNum=" + bootstrapNum +
                ", bootstrapPCut=" + bootstrapPCut +
                '}';
    }

    public static class Converter implements IDynamicConverter<AssociationOptionSetting> {
        @Override
        public AssociationOptionSetting convert(String name, ArgumentBinding options) {
            // 更新提示信息，加入新参数说明
            String correctFormat = "Positional argument of --assoc follows keyword argument: method=<method1>,<method2> " +
                    "[sex=y/n] [interaction=1,...] [standardBeta=y/n] [cell=<positive integer>] " +
                    "[bootstrap=<positive integer>] [bootstrapPCut=<0.0-1.0>]";

            String[] methodNames = null;
            boolean useSex = false;
            boolean useInter = false;
            boolean standardBeta = false;
            int[] interactions = null;
            int cell = 0;
            int bootstrapNum = 0;
            double bootstrapPCut = 0.0;

            String methodOption = options.get("method");
            String interactionOptions = options.get("interaction");
            String standardBetaOption = options.get("standardBeta");
            // String cellOption = options.get("minCell");
            // 获取新参数
            String bootstrapNumOption = options.get("bootstrapNum");
            String bootstrapPCutOption = options.get("bootstrapPCut");

            String[] supportedMethods = new String[]{
                    "logistic-add", "logistic-dom", "logistic-rec","tlogistic",
                    "linear-add", "linear-dom", "linear-rec","tlinear",
                    "allelic", "model-gen", "model-trend", "model-dom", "model-rec", "model-all", "anova"
            };
            Set<String> supportedMethodSet = new HashSet<>(Arrays.asList(supportedMethods));

            if (methodOption != null) {
                if (methodOption.trim().isEmpty()) {
                    methodNames = new String[0];
                    throw new ParameterException(correctFormat);
                } else {
                    methodNames = methodOption.split(",");
                    StringBuilder unsupportedMethods = new StringBuilder();
                    for (String method : methodNames) {
                        if (!supportedMethodSet.contains(method)) {
                            unsupportedMethods.append(method);
                            unsupportedMethods.append(", ");
                        }
                    }
                    if (!unsupportedMethods.isEmpty()) {
                        String name0 = unsupportedMethods.delete(unsupportedMethods.length() - 2, unsupportedMethods.length()).toString();
                        throw new ParameterException("The method names are not supported: " + name0
                                + " for '--assoc'! Supported method names are: " + String.join(", ", supportedMethods) + ".");
                    }
                }
            }

            if (standardBetaOption != null && standardBetaOption.toUpperCase().startsWith("Y")) {
                standardBeta = true;
                standardBetaOption = standardBetaOption.toUpperCase();
            }
            if (interactionOptions != null) {
                if (!interactionOptions.trim().isEmpty()) {
                    String[] var1 = interactionOptions.split(",");
                    interactions = new int[var1.length];
                    for (int i = 0; i < var1.length; i++) {
                        interactions[i] = Integer.parseInt(var1[i]);
                    }
                    useInter = true;
                }
            }
//            if (cellOption != null && !cellOption.isEmpty()) {
//                if (Integer.parseInt(cellOption) < 0) {
//                    throw new ParameterException(correctFormat);
//                } else {
//                    cell = Integer.parseInt(cellOption);
//                }
//            }

            // 解析 bootstrapNum
            if (bootstrapNumOption != null && !bootstrapNumOption.isEmpty()) {
                try {
                    bootstrapNum = Integer.parseInt(bootstrapNumOption);
                    if (bootstrapNum < 0) {
                        throw new ParameterException("The parameter 'bootstrap' should be a positive integer.");
                    }
                } catch (NumberFormatException e) {
                    throw new ParameterException("Invalid format for 'bootstrap'. Expected an integer.");
                }
            }

            // 解析 bootstrapPCut
            if (bootstrapPCutOption != null && !bootstrapPCutOption.isEmpty()) {
                try {
                    bootstrapPCut = Double.parseDouble(bootstrapPCutOption);
                    if (bootstrapPCut < 0.0 || bootstrapPCut > 1.0) {
                        throw new ParameterException("The parameter 'bootstrapPCut' should be between 0.0 and 1.0.");
                    }
                } catch (NumberFormatException e) {
                    throw new ParameterException("Invalid format for 'bootstrapPCut'. Expected a floating point number.");
                }
            }

            // 返回包含新参数的对象
            return new AssociationOptionSetting(methodNames,  useInter, interactions, standardBeta, cell, bootstrapNum, bootstrapPCut);
        }
    }
}