//package edu.sysu.pmglab.sdfa.input.vcf.parser;
//
//import edu.sysu.pmglab.bytecode.Bytes;
//import edu.sysu.pmglab.bytecode.BytesSplitter;
//import edu.sysu.pmglab.container.indexable.ConcurrentLinkedSet;
//import edu.sysu.pmglab.container.indexable.DynamicIndexableMap;
//import edu.sysu.pmglab.container.indexable.IndexableMap;
//import edu.sysu.pmglab.container.indexable.IndexableSet;
//import edu.sysu.pmglab.easytools.constant.VCFConstant;
//import edu.sysu.pmglab.gecc.toolkit.vcf.parser.info.INFOParser;
//import edu.sysu.pmglab.sdfa.sdf.conversion.type.IINFOConversion;
//
///**
// * @author Wenjie Peng
// * @create 2025-08-29 15:12
// * @description
// */
//public class SVSpecificINFOParser implements INFOParser {
//
//    private static SVSpecificINFOParser INSTANCE;
//    final IndexableSet<String> keys = new ConcurrentLinkedSet<>();
//
//    private SVSpecificINFOParser(String... extractINFO){
//        keys.addAll(extractINFO);
//        keys.addAll(VCFConstant.INFOKey.INFO_KEY_LIST);
////        IINFOConversion.loadAll(keys);
//        IINFOConversion.addDroppedKeys(VCFConstant.INFOKey.INFO_KEY_LIST);
//    }
//
//    public synchronized static SVSpecificINFOParser instance(String... extractedINFO){
//        if (SVSpecificINFOParser.INSTANCE == null){
//            SVSpecificINFOParser.INSTANCE = new SVSpecificINFOParser(extractedINFO);
//        }
//        return SVSpecificINFOParser.INSTANCE;
//    }
//
//
//    @Override
//    public IndexableMap<String, Bytes> parse(Bytes info) {
//        if (info.length() != 0 && (info.length() != 1 || info.fastByteAt(0) != 46)) {
//            IndexableMap<String, Bytes> dict = new DynamicIndexableMap<>(keys);
//            BytesSplitter splitter = (new BytesSplitter((byte) 59)).init(info);
//
//            while (splitter.hasNext()) {
//                Bytes sequence = splitter.next();
//                if (sequence.length() > 0) {
//                    int equalIndex = sequence.indexOf((byte) 61);
//                    String key;
//                    if (equalIndex == -1) {
//                        key = sequence.toString();
//                        int index = keys.indexOf(key);
//                        if (index != -1) {
//                            dict.putByIndex(index, null);
//                        }
//                    } else {
//                        key = sequence.subBytes(0, equalIndex).toString();
//                        int index = keys.indexOf(key);
//                        if (index != -1) {
//                            dict.putByIndex(index, sequence.subBytes(equalIndex + 1));
//                        }
//                    }
//                }
//            }
//
//            if (dict.isEmpty()) {
//                return IndexableMap.EMPTY();
//            } else {
//                return dict.asUnmodifiable();
//            }
//        } else {
//            return IndexableMap.EMPTY();
//        }
//    }
//}
