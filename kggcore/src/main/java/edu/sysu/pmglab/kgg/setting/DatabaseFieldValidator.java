package edu.sysu.pmglab.kgg.setting;

import edu.sysu.pmglab.annotation.database.DataBaseFactory;
import edu.sysu.pmglab.annotation.database.DatabaseDescription;
import edu.sysu.pmglab.commandparser.OptionValues;
import edu.sysu.pmglab.commandparser.exception.ParameterException;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.IFieldGroupMeta;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.toolkit.annotator.Database;
import edu.sysu.pmglab.kgg.io.TextSimilarity;

import java.util.HashSet;
import java.util.Set;

public enum DatabaseFieldValidator {
    INSTANCE;

    public static void checkingMissingFieldsInDatabase(OptionValues options) throws Exception {
        DatabaseDescription[] databaseDescriptions = options.value("--variant-annotation-database");
        Set<String> allFieldSet = new HashSet<>();
        if (databaseDescriptions != null) {
            for (DatabaseDescription databaseDescription : databaseDescriptions) {
                Database<?, Variant> database = DataBaseFactory.instanceOf(databaseDescription);
                FieldCollection groupMetas = database.getFields();
                Iterable<? extends IFieldGroupMeta> allFieldGroups = groupMetas.getFieldGroups();
                for (IFieldGroupMeta fieldGroup : allFieldGroups) {
                    for (FieldMeta field : fieldGroup) {
                        // allFieldSet.add(databaseName + "@" + name);
                        allFieldSet.add(field.fullName());
                    }
                }
            }
        }
        if (options.passed("--afgre")) {
            AFGRESetting afgreOptions = options.value("--afgre");
            String[] scorerWeighting = afgreOptions.fields;
            Set<String> missingFieldSet = new HashSet<>();
            int index;
            for (String str : scorerWeighting) {
                if (DatabaseFieldValidator.countOrSubstring(str, "@") == 2) {
                    index = str.indexOf("@");
                    str = str.substring(index + 2);
                }
                if (!allFieldSet.contains(str)) {
                    missingFieldSet.add(str);
                }
            }
            if (!missingFieldSet.isEmpty()) {
                throw new ParameterException("The fields " + missingFieldSet + " specified by '--afgre' is unavailable in corresponding database!");
            }
        }

        if (options.passed("--runner")) {
            edu.sysu.pmglab.kgg.setting.CountRegressionRunnerSetting setting = options.value("--runner");
            String[] scores4Weighting = setting.predictorFields;
            Set<String> missingFieldSet = new HashSet<>();
            DList<String> similarFields = DList.init();
            int index;
            for (String str : scores4Weighting) {
                if (str.isEmpty()) {
                    continue;
                }

                if (!allFieldSet.contains(str)) {
                    missingFieldSet.add(str);
                    similarFields.addAll(TextSimilarity.top3Matches(allFieldSet, str));
                }
            }
            scores4Weighting = setting.getWeightFields();

            for (String str : scores4Weighting) {
                if (str.isEmpty()) {
                    continue;
                }
                if (str.equalsIgnoreCase("@AFGRE")) {
                    continue;
                }
                if (DatabaseFieldValidator.countOrSubstring(str, "@") == 2) {
                    index = str.indexOf("@");
                    str = str.substring(index + 2);
                }
                if (!allFieldSet.contains(str)) {
                    missingFieldSet.add(str);
                    similarFields.addAll(TextSimilarity.top3Matches(allFieldSet, str));
                }
            }
            if (!missingFieldSet.isEmpty()) {
                throw new ParameterException("The fields " + missingFieldSet + " specified by '--runner' is unavailable in the database!\nThe available similar fields are : " + similarFields);
            }
        }


    }

    public static int countOrSubstring(String source, String substring) {
        if (source == null || substring == null || source.isEmpty() || substring.isEmpty()) return 0;
        int count = 0;
        for (int i = source.indexOf(substring); i >= 0; i = source.indexOf(substring, i + substring.length()))
            count++;
        return count;
    }
}
