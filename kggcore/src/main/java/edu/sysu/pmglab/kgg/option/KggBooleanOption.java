package edu.sysu.pmglab.kgg.option;

import edu.sysu.pmglab.commandparser.exception.ParameterException;

/**
 * Parses boolean CLI sub-parameters for the KGG toolchain.
 * Accepted values (case-sensitive): {@code T}, {@code F}, {@code true}, {@code false}.
 */
public final class KggBooleanOption {

    public static final String HINT = " Use T(rue) or F(alse), or true/false (case-sensitive).";

    private KggBooleanOption() {
    }

    public static boolean parse(String value) {
        if (value == null) {
            throw new IllegalArgumentException("Boolean value must not be null." + HINT);
        }
        String trimmed = value.trim();
        if ("T".equals(trimmed) || "true".equals(trimmed)) {
            return true;
        }
        if ("F".equals(trimmed) || "false".equals(trimmed)) {
            return false;
        }
        throw new IllegalArgumentException("Invalid boolean value '" + value + "'." + HINT);
    }

    public static boolean parseParameter(String value, String paramName) {
        try {
            return parse(value);
        } catch (IllegalArgumentException e) {
            throw new ParameterException(paramName + ": " + e.getMessage());
        }
    }

    public static boolean parseOptional(String value, boolean defaultValue, String paramName) {
        if (value == null || value.trim().isEmpty()) {
            return defaultValue;
        }
        return parseParameter(value, paramName);
    }
}
