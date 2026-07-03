package edu.sysu.pmglab.kggsv;

import edu.sysu.pmglab.commandparser.CommandParser;
import edu.sysu.pmglab.commandparser.OptionValues;
import edu.sysu.pmglab.commandparser.formatter.IParseFormatter;
import edu.sysu.pmglab.commandparser.formatter.ParseFormatter;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.kgg.program.AbstractKGGSubProgram;
import edu.sysu.pmglab.kggsv.io.InputType;
import edu.sysu.pmglab.kggsv.setting.SVFileOption;
import edu.sysu.pmglab.kggsv.setting.command.merge.sv.FixedThresholdMerge;
import edu.sysu.pmglab.kggsv.setting.command.merge.sv.MergeMethodParam;
import edu.sysu.pmglab.kggsv.setting.command.merge.sv.PicoMerge;

/**
 * KGGA 命令行程序的抽象基类，负责命令行参数的生命周期管理与解析流程控制。
 */
public abstract class KGGSubProgram extends AbstractKGGSubProgram {
    private static DList<String> collectPositionCenteredMergeArgs(String[] args) {
        DList<String> mergeArgs = DList.init();
        if (args == null || args.length == 0) {
            return mergeArgs;
        }
        boolean inMergeArgGroup = false;
        for (String arg : args) {
            if (arg == null) {
                continue;
            }
            String trimmed = arg.trim();
            if ("--position-centered-merge".equals(trimmed) || "-pcm".equals(trimmed)) {
                inMergeArgGroup = true;
                continue;
            }
            if (!inMergeArgGroup) {
                continue;
            }
            if (trimmed.startsWith("--")) {
                break;
            }
            mergeArgs.add(trimmed);
        }
        return mergeArgs;
    }

    private static boolean containsKey(DList<String> items, String key) {
        if (items == null || items.isEmpty()) {
            return false;
        }
        String prefix = key + "=";
        for (int i = 0; i < items.size(); i++) {
            String item = items.get(i);
            if (item != null && item.trim().startsWith(prefix)) {
                return true;
            }
        }
        return false;
    }

    boolean contains(String[] args, String target) {
        if (args == null) {
            return false;
        }
        for (String arg : args) {
            // 使用 Objects.equals 安全处理 null 比较
            if (java.util.Objects.equals(arg, target)) {
                return true;
            }
        }
        return false;
    }

    @Override
    protected ParseFormatter onSummary(CommandParser parser, OptionValues values, String[] args) {
        boolean useSvRawInput = values.passed("--input-sv-file") || values.passed("--input-sv-dir");
        boolean runAssoc = contains(args, "--assoc") && values.passedAny("--assoc");
        boolean usePositionCenteredMerge = values.passed("--position-centered-merge");
        if (useSvRawInput && runAssoc && !usePositionCenteredMerge) {
            throw new IllegalArgumentException(
                    "When using --input-sv-file/--input-sv-dir with --assoc, you must also specify --position-centered-merge."
            );
        }

        ParseFormatter formatter = super.onSummary(parser, values, args);
        IParseFormatter defaultBlock = new ParseFormatter();
        boolean hasDefaultOptions = false;

        boolean useVcfInput = values.passed("--input-sv-file") || values.passed("--input-sv-dir");
        if (useVcfInput && SVFileOption.getINSTANCE().getType() == InputType.VCF) {
            // 按“关键可调参数”逐项补默认值：用户已显式指定的参数不再提示，未指定的才提示
            if (!values.passed("--gty-gq")) {
                defaultBlock.addOption("--gty-gq", "10");
                hasDefaultOptions = true;
            }
            if (!values.passed("--gty-dp")) {
                defaultBlock.addOption("--gty-dp", "4");
                hasDefaultOptions = true;
            }
        }

        if (values.passed("--position-centered-merge")) {
            DList<String> mergeRawArgs = collectPositionCenteredMergeArgs(args);
            MergeMethodParam paramMa = values.value("--position-centered-merge");
            DList<String> mergeOptions = DList.init();

            // 按“关键可调参数”逐项补默认值：用户已显式指定的参数不再提示，未指定的才提示
            if (paramMa instanceof FixedThresholdMerge) {
                if (!containsKey(mergeRawArgs, "method")) {
                    mergeOptions.add("method=fixed_threshold");
                }
                if (!containsKey(mergeRawArgs, "distance")) {
                    mergeOptions.add("distance=1000");
                }
            } else if (paramMa instanceof PicoMerge) {
                if (!containsKey(mergeRawArgs, "method")) {
                    mergeOptions.add("method=pico");
                }
                if (!containsKey(mergeRawArgs, "radius")) {
                    mergeOptions.add("radius=1000");
                }
                if (!containsKey(mergeRawArgs, "forceSameStartEndMerge")) {
                    mergeOptions.add("forceSameStartEndMerge=false");
                }
            }
            if (!containsKey(mergeRawArgs, "maxSVLen")) {
                mergeOptions.add("maxSVLen=1_000_000");
            }
//                if (!containsKey(mergeRawArgs, "numOfLoadedSV")) {
//                    mergeOptions.add("numOfLoadedSV=100_000_000");
//                }
            if (!mergeOptions.isEmpty()) {
                defaultBlock.addOption("--position-centered-merge", mergeOptions);
                hasDefaultOptions = true;
            }
        }

        if (hasDefaultOptions) {
            formatter.addBlockContinued(defaultBlock, 2);
        }
        return formatter;
    }
}
