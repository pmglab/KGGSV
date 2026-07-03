package edu.sysu.pmglab.annotation.database;

import edu.sysu.pmglab.container.intervaltree.inttree.IntNode;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.field.FieldCollection;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.IFieldGroupMeta;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.ecc.toolkit.option.input.GECCInputOption;
import edu.sysu.pmglab.function.deriver.Deriver;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.genome.coordinate.PositionType;
import edu.sysu.pmglab.gecc.toolkit.annotator.Database;
import edu.sysu.pmglab.gecc.toolkit.annotator.VariantDatabase;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.Channel;
import edu.sysu.pmglab.kgg.io.TextSimilarity;

import java.io.IOException;
import java.util.HashSet;
import java.util.Set;

/**
 * 数据库工厂
 */
public class DataBaseFactory {
    private DataBaseFactory() {
    }

    public static Database<?, Variant> instanceOf(DatabaseDescription databaseDescription) throws Exception {
        LiveFile path = databaseDescription.getPath();
        Set<String> specifiedFieldNames = databaseDescription.getFields() == null ? null : databaseDescription.getFields();
        Database<?, Variant> database;
        LiveFile pathToDatabase = null;
        String databaseName = databaseDescription.getName().toLowerCase();
        // --vad clinvar path= field=xxxx,xxx,
        // --channel path
        // clinvar ./xxx sign
        // databaseSourceFile = Channel.get(standDatabaseName, "gene/kggseqv1.1_" + refGenomeVersion + "_refGene.txt.gz");

        switch (databaseName) {
            case "gnomad": {
                // --source http://pmglab.top/kggseq/resource/
                // --source /home/resource
                //
                // 1/
                // - kggsnv.jar
                // - resources
                if (path == null) {
                    pathToDatabase = Channel.get(databaseName, "/gnomad/gnomad.genomes.v4.1.sites.hg38.gecc");
                    // pathToDatabase = Channel.get(databaseName, "/home/ljh/ResourceCollation/gnomad/gnomad.joint.v4.1.sites.hg38.gtb");
                    //  pathToDatabase = Channel.get(databaseName, "/gnomad/gnomad.genomes.v4.0.sites.hg38.gtb");
                    if (pathToDatabase == null) {
                        throw new RuntimeException("Could not find gnomad database! Please set the path by -vad gnomad path=/path/to/gtb/file \n");
                    }

                } else {
                    pathToDatabase = databaseDescription.getPath();
                }

                GECCInputOption readerOption = getReadOptions(pathToDatabase, specifiedFieldNames);
                database = new VariantDatabase(readerOption);
                break;
            }
            case "dbnsfp": {
                // --source http://pmglab.top/kggseq/resource/
                // --source /home/resource/
                // - kggsnv.jar
                // - resources
                if (path == null) {
                    pathToDatabase = Channel.get(databaseName, "/dbnsfp/dbNSFP5.3.1a_variant.hg38.gecc");

                    if (pathToDatabase == null) {
                        throw new RuntimeException("Could not find dbnsfp database! Please set the path by -vad dbnsfp path=/path/to/gtb/file \n");
                    }
//                    pathToDatabase = Channel.get(databaseName, "/dbnsfp/dbNSFP4.8a_rankscore.hg38.gtb");
                } else {
                    pathToDatabase = databaseDescription.getPath();
                }

                GECCInputOption readerOption = getReadOptions(pathToDatabase, specifiedFieldNames);
                database = new VariantDatabase(readerOption);
                break;
            }
            case "conservation": {
                // --source http://pmglab.top/kggseq/resource/
                // --source /home/resource/
                // - kggsnv.jar
                // - resources
                if (path == null) {
                    pathToDatabase = Channel.get(databaseName, "/conservation/VarNoteDB_ES_Conservation_Aggregation.hg38.gtb");
                    if (pathToDatabase == null) {
                        throw new RuntimeException("Could not find conservation database! Please set the path by -vad conservation path=/path/to/gtb/file \n");
                    }
                } else {
                    pathToDatabase = databaseDescription.getPath();
                }

                GECCInputOption readerOption = getReadOptions(pathToDatabase, specifiedFieldNames);
                database = new VariantDatabase(readerOption);
                break;
            }
            case "cadd": {
                if (path == null) {
                    pathToDatabase = Channel.get(databaseName, "/cadd/whole_genome_SNVs_inclAnno.hg38.gecc");
                    if (pathToDatabase == null) {
                        throw new RuntimeException("Could not find cadd database! Please set the path by -vad cadd path=/path/to/gtb/file \n");
                    }
                } else {
                    pathToDatabase = databaseDescription.getPath();
                }

                GECCInputOption readerOption = getReadOptions(pathToDatabase, specifiedFieldNames);
                database = new VariantDatabase(readerOption);
                break;
            }
            case "favor": {
                if (path == null) {
                    pathToDatabase = Channel.get(databaseName, "/favor/FAVOR.ALL.hg38.gtb");
                    //pathToDatabase = Channel.get(databaseName, "/favor/FAVOR_1.hg38.gtb");
                    if (pathToDatabase == null) {
                        throw new RuntimeException("Could not find favor database! Please set the path by -vad favor path=/path/to/gtb/file \n");
                    }
                } else {
                    pathToDatabase = databaseDescription.getPath();
                }


                GECCInputOption readerOption = getReadOptions(pathToDatabase, specifiedFieldNames);
                database = new VariantDatabase(readerOption);
                break;
            }
            case "regbase": {
                if (path == null) {
                    pathToDatabase = Channel.get(databaseName, "/regbase/FAVOR.ALL.hg38.gtb");

                    if (pathToDatabase == null) {
                        throw new RuntimeException("Could not find regbase database! Please set the path by -vad regbase path=/path/to/gtb/file \n");
                    }
                } else {
                    pathToDatabase = databaseDescription.getPath();
                }

                GECCInputOption readerOption = getReadOptions(pathToDatabase, specifiedFieldNames);
                database = new VariantDatabase(readerOption);
                break;
            }
            case "pext": {
                if (path == null) {
                    pathToDatabase = Channel.get(databaseName, "/pext/pext.hg38.gtb");
                    if (pathToDatabase == null) {
                        throw new RuntimeException("Could not find pext database! Please set the path by -vad pext path=/path/to/gtb/file \n");
                    }
                } else {
                    pathToDatabase = databaseDescription.getPath();
                }

                GECCInputOption readerOption = getReadOptions(pathToDatabase, specifiedFieldNames);
                database = new VariantDatabase(readerOption);
                break;
            }

            case "clinvar": {
                if (path == null) {
                    pathToDatabase = Channel.get(databaseName, "/clinvar/clinvar.hg38.gtb");
                    if (pathToDatabase == null) {
                        throw new RuntimeException("Could not find clinvar database! Please set the path by -vad clinvar path=/path/to/gtb/file \n");
                    }
                } else {
                    pathToDatabase = databaseDescription.getPath();
                }


                GECCInputOption readerOption = getReadOptions(pathToDatabase, specifiedFieldNames);
                database = new VariantDatabase(readerOption);
                break;
            }
            case "dbsnp": {
                if (path == null) {
                    pathToDatabase = Channel.get(databaseName, "/dbsnp/dbSNP_157.hg38.gtb");
                    if (pathToDatabase == null) {
                        throw new RuntimeException("Could not find dbsnp database! Please set the path by -vad dbsnp path=/path/to/gtb/file \n");
                    }

                } else {
                    pathToDatabase = databaseDescription.getPath();
                }


                GECCInputOption readerOption = getReadOptions(pathToDatabase, specifiedFieldNames);
                database = new VariantDatabase(readerOption);
                break;
            }
            default:
                GECCInputOption readerOption = getReadOptions(databaseDescription.getPath(), specifiedFieldNames);
                database = new VariantDatabase(readerOption);

        }
        databaseDescription.setPath(pathToDatabase);
        return database;
    }

    public static Database<?, Variant> instanceOfBED(IntervalDatabaseDescription databaseDescription) throws Exception {
       String chromosome;
       String position_start;
       String position_end;
       String valueFields;
       PositionType type = PositionType.ZERO_BASED;

       Deriver<IRecord, IntNode<Float>> deriver;
//       if (type == PositionType.ZERO_BASED) {
//           deriver = new Deriver<IRecord, IntNode<Float>>() {
//               @Override
//               public String[] derive(IRecord record) {
//                   int pos_start = record.get(position_start);
//                   int pos_end = record.get(position_end);
//                   pos_start += 1;
//                   return new IntNode<>(pos_start, pos_end, record.get(valueFields));
//               }
//           };
//       }
        return  null;
    }

    private static GECCInputOption getReadOptions(LiveFile pathToDatabase, Set<String> specifiedFieldNames) throws IOException {
//        CCFLoader loader = new CCFLoader(List.singleton(CCFChunk.Type.FIELD_GROUP_META));
//        ECCTable table = loader.parse(pathToDatabase);
//        ECCTable manager = new ECCTable(table);

        ECCTable manager = new ECCTable(pathToDatabase);
        VariantPlugin variants = manager.attach(VariantPlugin.class);

        GECCInputOption readerOption;
        if (specifiedFieldNames != null) {
            readerOption = new GECCInputOption(manager, false, false);

            for (String fieldName : specifiedFieldNames) {
                if (fieldName.contains("@")) {
                    FieldMeta field = manager.getField(fieldName);
                    if (field != null) {
                        readerOption.addFields(field);
                    } else {
                        throw new IOException("Unavailable field '" + fieldName + "' in resource database " + pathToDatabase.name() +
                                "\nThe available similar fields are : " + TextSimilarity.top3Matches(DList.copyOf(variants.getFields()).map(FieldMeta::fullName), fieldName));
                    }
                } else {
                    //it may be group name
                    IFieldGroupMeta fieldGroup = manager.getFieldGroup(fieldName);
                    if (fieldGroup != null) {
                        readerOption.addFields(fieldGroup);
                    } else {
                        throw new IOException("Unavailable field group name '" + fieldName + "' in resource database " + pathToDatabase.name() +
                                "\nThe available similar field groups are : " + TextSimilarity.top3Matches(DList.copyOf(variants.getFieldGroups()).map(IFieldGroupMeta::groupName), fieldName));
                    }
                }
            }
        } else {
            readerOption = new GECCInputOption(manager, false, true);
        }
        return readerOption;
    }

    private static void checkFieldNames(Database<?, Variant> database, Set<String> specifiedFields) throws Exception {
        if (specifiedFields == null || specifiedFields.isEmpty()) {
            return;
        }
        if (database.getFields().numOfFields() < specifiedFields.size()) {
            DList<String> unavailableFields = DList.init();
            Set<String> allFieldNameSet = new HashSet<>();
            FieldCollection fieldMetas = database.getFields();
            for (FieldMeta name : fieldMetas) {
                allFieldNameSet.add(name.fullName());
            }
            java.util.List<String> similarFields = DList.init();
            for (String name : specifiedFields) {
                if (!fieldMetas.containsField(name)) {
                    unavailableFields.add(name);
                    similarFields.addAll(TextSimilarity.top3Matches(allFieldNameSet, name));
                }
            }
            throw new Exception("The specified fields " + unavailableFields + " for database [" + database.getDatabaseName() + "] are unavailable!" +
                    "\nThe available similar fields are : " + similarFields);
        }
    }

//    public static void Main(String[] args) throws FileSystemException {
//        ECCTable inputs = null;
//        VariantProcessor.addInput(new GECCInputOption(inputs, false, false)))
//                .setOutput(new GECCOutputOption("xxx"))
//                .submit(false, 4);
//    }
}
