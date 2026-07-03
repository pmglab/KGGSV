package edu.sysu.pmglab.kgg.program;

import edu.sysu.pmglab.commandparser.CommandOption;
import edu.sysu.pmglab.commandparser.CommandParser;
import edu.sysu.pmglab.commandparser.CommandProgram;
import edu.sysu.pmglab.commandparser.OptionValue;
import edu.sysu.pmglab.commandparser.OptionValues;
import edu.sysu.pmglab.commandparser.formatter.ParseFormatter;
import edu.sysu.pmglab.commandparser.formatter.UnixStyleUsageFormatter;
import edu.sysu.pmglab.container.entry.TEntry;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.gecc.genome.genotype.GenotypeModel;
import edu.sysu.pmglab.kgg.setting.AssociationOptionSetting;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * 通用命令行子程序基类，封装统一的 usage 与参数摘要输出逻辑。
 */
public abstract class AbstractKGGSubProgram extends CommandProgram {

    /**
     * dosage 基因型下不可用的关联方法（依赖离散显隐性/基因型模型，与连续 dosage 不兼容）。
     */
    private static final Set<String> DOSAGE_INCOMPATIBLE_ASSOC_METHODS = Collections.unmodifiableSet(
            new HashSet<>(Arrays.asList(
                    "logistic-dom", "logistic-rec",
                    "linear-dom", "linear-rec",
                    "model-gen", "model-dom", "model-rec", "model-all"
            )));

    /**
     * 构建统一的使用说明（Usage）格式。
     *
     * @param parser 命令解析器
     * @param values 解析后的参数值
     * @param args 原始命令行参数
     * @return 使用说明格式化器
     */
    @Override
    protected UnixStyleUsageFormatter onUsage(CommandParser parser, OptionValues values, String[] args) {
        UnixStyleUsageFormatter formatter = new UnixStyleUsageFormatter();

        for (TEntry<String, String> document : parser.documents()) {
            formatter.add(document.getKey(), document.getValue());
        }

        Map<String, DList<CommandOption>> groups = new LinkedHashMap<>();
        for (CommandOption option : parser) {
            if (!option.isHidden()) {
                if (!groups.containsKey(option.group())) {
                    groups.put(option.group(), DList.init());
                }
                groups.get(option.group()).add(option);
            }
        }

        for (String group : groups.keySet()) {
            formatter.add(group + ": ");
            UnixStyleUsageFormatter block = new UnixStyleUsageFormatter();
            block.addOptions(groups.get(group));
            formatter.addBlock(block, 2);
        }
        return formatter;
    }

    /**
     * 构建统一的参数解析摘要（Summary）。
     *
     * @param parser 命令解析器
     * @param values 解析后的参数值
     * @param args 原始命令行参数
     * @return 解析摘要格式化器
     */
    @Override
    protected ParseFormatter onSummary(CommandParser parser, OptionValues values, String[] args) {
        validateDosageAssociationMethods(values);
        ParseFormatter formatter = new ParseFormatter();
        formatter.add(String.format("Parameter parsing completed: %d of %d defined options were provided",
                values.numOfPassedOptions(), values.numOfOptions()));

        if (values.numOfPassedOptions() > 0) {
            formatter.add("Options in effect:");
            ParseFormatter block = new ParseFormatter();
            for (CommandOption item : values.passedOptions()) {
                for (OptionValue value : values.get(item.name())) {
                    block.addOption(item.name(), value.rawInputs());
                }
            }
            formatter.addBlockContinued(block, 2);
        }

        Map<String, String> defaults = new LinkedHashMap<>();
        for (CommandOption option : values.options()) {
            if (!values.passed(option.name()) && !suppressDefaultSummaryEntry(option.name(), values)) {
                for (TEntry<String, String> document : option.documents()) {
                    if (document.getKey().equals("Default")) {
                        defaults.put(option.name(), document.getValue());
                        break;
                    }
                }
            }
        }

        if (!defaults.isEmpty()) {
            formatter.add("Options set by default:");
            ParseFormatter block = new ParseFormatter();
            for (String key : defaults.keySet()) {
                block.addOption(key, defaults.get(key));
            }
            formatter.addBlockContinued(block, 2);
        }
        return formatter;
    }

    /**
     * When true, the option is omitted from the generic {@code Options set by default} block
     * (subclasses may list it under a module-specific defaults section instead).
     */
    protected boolean suppressDefaultSummaryEntry(String optionName, OptionValues values) {
        return false;
    }

    /** 当前子程序是否注册了该选项（未注册时 {@link OptionValues#value} 会抛异常）。 */
    private static boolean isOptionRegistered(OptionValues values, String optionName) {
        for (CommandOption option : values.options()) {
            if (optionName.equals(option.name())) {
                return true;
            }
        }
        return false;
    }

    /**
     * {@code --gty-model dosage} 时，{@code --assoc method=} 不得包含显隐性/基因型模型类方法。
     */
    private static void validateDosageAssociationMethods(OptionValues values) {
        if (!isOptionRegistered(values, "--gty-model") || !isOptionRegistered(values, "--assoc")) {
            return;
        }
        GenotypeModel gtyModel = values.value("--gty-model");
        if (gtyModel != GenotypeModel.DOSAGE) {
            return;
        }
        AssociationOptionSetting assoc = values.value("--assoc");
        if (assoc == null) {
            return;
        }
        String[] methods = assoc.getAssociationMethod();
        if (methods == null || methods.length == 0) {
            return;
        }
        List<String> conflicts = new ArrayList<>();
        for (String method : methods) {
            if (method == null) {
                continue;
            }
            String name = method.trim();
            if (DOSAGE_INCOMPATIBLE_ASSOC_METHODS.contains(name)) {
                conflicts.add(name);
            }
        }
        if (conflicts.isEmpty()) {
            return;
        }
        throw new IllegalArgumentException(
                "When --gty-model is dosage, --assoc method= must not include dominant/recessive/genotypic model methods "
                        + "(discrete genotype models are incompatible with dosage). Disallowed: "
                        + String.join(", ", DOSAGE_INCOMPATIBLE_ASSOC_METHODS)
                        + ". Found: " + String.join(", ", conflicts) + ".");
    }
}
