package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.kgg.option.KggBooleanOption;

import java.util.Arrays;
import java.util.HashSet;
import java.util.Set;

public class AssociationOptionSetting {
    String[] associationMethod = null;

    boolean standardBeta = false;
    int[] interactions = null;
    boolean useInter = false;
    int cell = 0;

    public AssociationOptionSetting(String[] associationMethod, boolean useInter,
                                    int[] interactions, boolean standardBeta, int cell) {
        this.associationMethod = associationMethod;
        this.useInter = useInter;
        this.interactions = interactions;
        this.standardBeta = standardBeta;
        this.cell = cell;
    }

    public AssociationOptionSetting(String[] associationMethod) {
        this.associationMethod = associationMethod;
        this.useInter = false;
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


    @Override
    public int hashCode() {
        String region = associationMethod == null ? "." : Arrays.toString(associationMethod);
        return region.hashCode();
    }

    public static class Converter implements IDynamicConverter<AssociationOptionSetting> {
        @Override
        public AssociationOptionSetting convert(String name, ArgumentBinding options) {
            String correctFormat = "Positional argument of --assoc follows keyword argument: method=<method1>,<method2> " +
                    " [interaction=1,...] [standardBeta=T/F|true/false] [cell=<positive integer>] [missingValue=-9]";
            String[] methodNames = null;
            boolean useSex = false;
            boolean useInter = false;
            boolean standardBeta = false;
            int[] interactions = null;
            int cell = 0;


            String methodOption = options.get("method");
            String interactionOptions = options.get("interaction");
            String standardBetaOption = options.get("standardBeta");
            String cellOption = options.get("minCell");
            String[] supportedMethods = new String[]{
                    "logistic-add", "logistic-dom", "logistic-rec",
                    "linear-add", "linear-dom", "linear-rec",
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

            if (standardBetaOption != null && !standardBetaOption.trim().isEmpty()) {
                standardBeta = KggBooleanOption.parseParameter(standardBetaOption, "standardBeta");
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
            if (cellOption != null && !cellOption.isEmpty()) {
                if (Integer.parseInt(cellOption) < 0) {
                    throw new ParameterException(correctFormat);
                } else {
                    cell = Integer.parseInt(cellOption);
                }
            }
            return new AssociationOptionSetting(methodNames, useInter, interactions, standardBeta, cell);
        }
    }
}
