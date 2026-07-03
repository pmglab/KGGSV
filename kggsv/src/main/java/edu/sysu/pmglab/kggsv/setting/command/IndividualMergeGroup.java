package edu.sysu.pmglab.kggsv.setting.command;

import edu.sysu.pmglab.commandparser.annotation.DynamicOption;
import edu.sysu.pmglab.commandparser.converter.ArgumentBinding;
import edu.sysu.pmglab.commandparser.converter.IDynamicConverter;
import edu.sysu.pmglab.kggsv.setting.command.merge.sv.MergeMethodParam;
import edu.sysu.pmglab.kggsv.KGGSubProgram;

/**
 * @author Wenjie Peng
 * @create 2026-01-23 14:14
 * @description
 */
public class IndividualMergeGroup extends KGGSubProgram {
    private static final String groupName = "POSITION_MERGE_GROUP";

    @DynamicOption(names = {"--position-centered-merge", "-pcm"},
            arbitrary = true, converter = ParamMapConverter.class,
            args = {"method=pico"},
            //args = {"method=fixed_threshold"},
            description = "Specify the parameters for position-centered merge.")
    public MergeMethodParam paramMa = null;

    private static class ParamMapConverter implements IDynamicConverter<MergeMethodParam> {
        @Override
        public MergeMethodParam convert(String name, ArgumentBinding map) {
            return MergeMethodParam.init(map.get("method"), map);
        }
    }
}
