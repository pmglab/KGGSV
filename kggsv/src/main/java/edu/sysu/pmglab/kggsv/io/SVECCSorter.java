package edu.sysu.pmglab.kggsv.io;

import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCTableLoader;
import edu.sysu.pmglab.ecc.chunk.config.OptionConfig;
import edu.sysu.pmglab.ecc.indexer.ECCIndexBuilder;
import edu.sysu.pmglab.ecc.indexer.ECCIndexer;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.meta.ECCOptionUtils;
import edu.sysu.pmglab.ecc.meta.ECCOptions;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.target.PackerTarget;
import edu.sysu.pmglab.ecc.toolkit.processor.ECCSorter;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.function.configurator.BiConfigurator;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.SDFHeader;

import java.io.File;
import java.io.IOException;

public class SVECCSorter {
    public static void sort(File file, SDFHeader finalSdfHeader, int threads) throws IOException {
        LiveFile liveFile = LiveFile.of(file.getCanonicalPath());
        boolean isOrdered = (new ECCIndexer<>(new ECCTableLoader().addOptionsFrom(liveFile, new OptionConfig() {
            @Override
            public Iterable<ECCOptionItem> convert(LiveFile source, ECCOptions options) {
                return ECCOptionUtils.include(options, "CHROMOSOME_RANGE");
            }
        }).build().getOption("CHROMOSOME_RANGE"))).isOrdered();

        if (!isOrdered) {
            ECCSorter.setInput(new ECCInputOption(file))
                    .setOutput(new ECCOutputOption(file)
                            .addIndexer(ECCIndexBuilder.named("CHROMOSOME_RANGE")
                                    .tagBy(record -> {
                                        IntDList coord = record.get("LOCATION@coordinate");
                                        return finalSdfHeader.convertLocalChromosomeIndex2ChromosomeName(coord.get(0)).getName();
                                    }, FieldType.string)
                                    .valueBy(record -> {
                                        IntDList coord = record.get("LOCATION@coordinate");
                                        return new IntInterval(coord.get(1), coord.get(2));
                                    }, FieldType.intInterval)
                                    .flushByBucketSize(8192)
                            ))
                    .configure(new BiConfigurator<ECCInputOption, ECCOutputOption>() {
                        @Override
                        public void configure(ECCInputOption i, ECCOutputOption o) {
                            o.addMetas(i.getMetas());
                            o.addOptions(ECCOptionUtils.exclude(i.getOptions(), "CHROMOSOME_RANGE"));
                            o.addFields(i.getFields());
                        }
                    })
                    .tagBy(record -> {
                        IntDList coord = record.get("LOCATION@coordinate");
                        return finalSdfHeader.convertLocalChromosomeIndex2ChromosomeName(coord.get(0)).getName();
                    })
                    .valueBy(record -> {
                        IntDList coord = record.get("LOCATION@coordinate");
                        return new IntInterval(coord.get(1), coord.get(2));
                    })
                    .submit(threads);
        }
    }

    public static void sortAndPack(LiveFile file, SDFHeader finalSdfHeader, int threads, String packerPath, String encryptMethod, String encryptKey) throws IOException {
        boolean isOrdered = (new ECCIndexer<>(new ECCTableLoader().addOptionsFrom(file, new OptionConfig() {
            @Override
            public Iterable<ECCOptionItem> convert(LiveFile source, ECCOptions options) {
                return ECCOptionUtils.include(options, "CHROMOSOME_RANGE");
            }
        }).build().getOption("CHROMOSOME_RANGE"))).isOrdered();

        if (!isOrdered) {
            ECCSorter.setInput(new ECCInputOption(file))
                    .setOutput(new ECCOutputOption(new PackerTarget(packerPath + ".temp", "sv.annot.gyt.hg38.ecc")
                            .setCrypto(encryptMethod, encryptKey))
                            .addIndexer(ECCIndexBuilder.named("CHROMOSOME_RANGE")
                                    .tagBy(record -> {
                                        IntDList coord = record.get("LOCATION@coordinate");
                                        return finalSdfHeader.convertLocalChromosomeIndex2ChromosomeName(coord.get(0)).getName();
                                    }, FieldType.string)
                                    .valueBy(record -> {
                                        IntDList coord = record.get("LOCATION@coordinate");
                                        return new IntInterval(coord.get(1), coord.get(2));
                                    }, FieldType.intInterval)
                                    .flushByBucketSize(8192)
                            ))
                    .configure(new BiConfigurator<ECCInputOption, ECCOutputOption>() {
                        @Override
                        public void configure(ECCInputOption i, ECCOutputOption o) {
                            o.addMetas(i.getMetas());
                            o.addOptions(ECCOptionUtils.exclude(i.getOptions(), "CHROMOSOME_RANGE"));
                            o.addFields(i.getFields());
                        }
                    })
                    .tagBy(record -> {
                        IntDList coord = record.get("LOCATION@coordinate");
                        return finalSdfHeader.convertLocalChromosomeIndex2ChromosomeName(coord.get(0)).getName();
                    })
                    .valueBy(record -> {
                        IntDList coord = record.get("LOCATION@coordinate");
                        return new IntInterval(coord.get(1), coord.get(2));
                    })
                    .submit(threads);

            FileUtils.rename(packerPath + ".temp", packerPath);
            FileUtils.rename(packerPath + ".temp.pix", packerPath + ".pix");
        }
    }
}
