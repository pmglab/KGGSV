package edu.sysu.pmglab.kgg.io;

import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;

import java.util.HashSet;
import java.util.Set;

public class UniqueFileNameGenerator {
    private static final Set<String> sets = new HashSet<>();

    public static String generate(LiveFile source) {
        String name = source.name();
        if (sets.contains(name)) {
            int count = 1;
            String temp = name + "_" + count;

            while (sets.contains(temp)) {
                count++;
                temp = name + "_" + count;
            }

            name = temp;
        }

        sets.add(name);
        return name;
    }

    public static String generateWithExtension(LiveFile source, String targetExtension, String... matchers) {
        // source = chr1.vcf.gz, .gecc, .vcf.gz, .vcf, .vcf.bgz
        // name = chr1.gecc
        if (!targetExtension.startsWith(".")) {
            targetExtension = "." + targetExtension;
        }

        String name = FileUtils.changeExtension(source.name(), targetExtension, matchers);
        if (sets.contains(name)) {
            // chr1
            String nameWithoutExtension = name.substring(0, name.length() - targetExtension.length());
            int count = 1;

            // chr1_1
            String temp = nameWithoutExtension + "_" + count;
            // chr1_1.gecc
            String tempWithExtension = temp + targetExtension;

            while (sets.contains(tempWithExtension)) {
                count++;
                // chr1_2
                temp = nameWithoutExtension + "_" + count;
                tempWithExtension = temp + targetExtension;
            }

            name = tempWithExtension;
        }

        sets.add(name);
        return name;
    }
}
