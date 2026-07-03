package edu.sysu.pmglab.kgg.io;

import java.io.File;
import java.util.ArrayList;
import java.util.List;

/**
 * 共享命令行参数预处理器：识别 shell 展开的文件列表并尽可能还原为通配模式。
 */
public final class ArgumentProcessor {
    private ArgumentProcessor() {
    }

    /**
     * 重建参数中的通配符模式，保持原参数顺序。
     *
     * @param args 命令行参数
     * @return 处理后参数
     */
    public static String[] reconstructWildcardArgs(String[] args) {
        if (args == null || args.length == 0) {
            return new String[0];
        }
        List<String> resultArgs = new ArrayList<>();
        int i = 0;
        while (i < args.length) {
            if (!isExistingFile(args[i])) {
                resultArgs.add(args[i]);
                i++;
                continue;
            }

            List<String> potentialGroup = new ArrayList<>();
            int j = i;
            while (j < args.length && isExistingFile(args[j])) {
                potentialGroup.add(args[j]);
                j++;
            }

            if (potentialGroup.size() > 1) {
                resultArgs.add(findCommonPattern(potentialGroup));
                i = j;
            } else {
                resultArgs.add(args[i]);
                i++;
            }
        }
        return resultArgs.toArray(new String[0]);
    }

    private static boolean isExistingFile(String path) {
        if ("-".equals(path) || path.startsWith("-")) {
            return false;
        }
        try {
            return new File(path).exists();
        } catch (Exception e) {
            return false;
        }
    }

    private static String findCommonPattern(List<String> strings) {
        if (strings == null || strings.isEmpty()) {
            return "";
        }
        if (strings.size() == 1) {
            return strings.get(0);
        }
        String prefix = findLongestCommonPrefix(strings);
        String suffix = findLongestCommonSuffix(strings);
        int shortestLength = strings.stream().mapToInt(String::length).min().orElse(0);
        if (prefix.length() + suffix.length() >= shortestLength) {
            if (prefix.equals(suffix) && prefix.equals(strings.get(0))) {
                return strings.get(0);
            }
        }
        return prefix + "*" + suffix;
    }

    private static String findLongestCommonPrefix(List<String> strings) {
        String first = strings.get(0);
        for (int i = 0; i < first.length(); i++) {
            char c = first.charAt(i);
            for (int j = 1; j < strings.size(); j++) {
                if (i == strings.get(j).length() || strings.get(j).charAt(i) != c) {
                    return first.substring(0, i);
                }
            }
        }
        return first;
    }

    private static String findLongestCommonSuffix(List<String> strings) {
        List<String> reversedStrings = new ArrayList<>();
        for (String s : strings) {
            reversedStrings.add(new StringBuilder(s).reverse().toString());
        }
        String reversedLcp = findLongestCommonPrefix(reversedStrings);
        return new StringBuilder(reversedLcp).reverse().toString();
    }
}
