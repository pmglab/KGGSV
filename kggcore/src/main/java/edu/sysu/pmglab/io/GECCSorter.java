package edu.sysu.pmglab.io;

import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.meta.ECCOptionUtils;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.target.PackerTarget;
import edu.sysu.pmglab.ecc.toolkit.processor.ECCSorter;
import edu.sysu.pmglab.function.configurator.BiConfigurator;
import edu.sysu.pmglab.gecc.VariantPlugin;
import edu.sysu.pmglab.gecc.genome.coordinate.Chromosome;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.progressbar.MultiProgressBar;
import edu.sysu.pmglab.progressbar.TextProgressRenderers;

import java.io.File;
import java.io.IOException;

public class GECCSorter {
    public static void sort(File file, int threads) throws IOException {
        ECCTable table = new ECCTable(file);
        VariantPlugin plugin = table.attach(VariantPlugin.class);

        if (!plugin.isCompactAndOrdered()) {
            MultiProgressBar sortBar = new MultiProgressBar.Builder()
                    .setRenderers(
                            new TextProgressRenderers()
                                    .add("Crude Indexed", "records")
                                    .add("Sorted", "records")
                    ).start();

            ECCSorter.setInput(new ECCInputOption(table))
                    .compareWiths("CHROM", "POS")
                    .setOutput(new ECCOutputOption(file),
                            record -> {
                        sortBar.step(0, 1);
                        return true;
                    })
                    .configure((BiConfigurator<ECCInputOption, ECCOutputOption>) (input, output) -> {
                        output.addMetas(input.getMetas());
                        output.setBlockPolicy(input.getPolicy());
                        output.addOptions(ECCOptionUtils.exclude(input.getOptions(), VariantPlugin.INDEXER.getName()));
                        output.addFields(input.getFields());
                        output.addIndexer(VariantPlugin.INDEXER);
                    })
                    .tagBy(record -> (Chromosome) record.get("CHROM"))
                    .valueBy(record -> {
                        int pos = record.get("POS");
                        sortBar.step(1, 0);
                        return pos;
                    }, p -> p)
                    .submit(threads);
            sortBar.close();
        }
    }

    public static void sortAndPack(LiveFile file, int threads, String packerPath, String encryptMethod, String encryptKey) throws IOException {
        ECCTable table = new ECCTable(file);
        VariantPlugin plugin = table.attach(VariantPlugin.class);

        if (!plugin.isCompactAndOrdered()) {
            MultiProgressBar sortBar = new MultiProgressBar.Builder()
                    .setRenderers(
                            new TextProgressRenderers()
                                    .add("Crude Indexed", "records")
                                    .add("Sorted", "records")
                    ).start();

            ECCSorter.setInput(new ECCInputOption(table))
                    .compareWiths("CHROM", "POS")
                    .setOutput(new ECCOutputOption(new PackerTarget(packerPath + ".temp", file.name()).setCrypto(encryptMethod, encryptKey)),
                            record -> {
                                sortBar.step(0, 1);
                                return true;
                            })
                    .configure((BiConfigurator<ECCInputOption, ECCOutputOption>) (input, output) -> {
                        output.addMetas(input.getMetas());
                        output.setBlockPolicy(input.getPolicy());
                        output.addOptions(ECCOptionUtils.exclude(input.getOptions(), VariantPlugin.INDEXER.getName()));
                        output.addFields(input.getFields());
                        output.addIndexer(VariantPlugin.INDEXER);
                    })
                    .tagBy(record -> (Chromosome) record.get("CHROM"))
                    .valueBy(record -> {
                        int pos = record.get("POS");
                        sortBar.step(1, 0);
                        return pos;
                    }, p -> p)
                    .submit(threads);
            sortBar.close();

            FileUtils.rename(packerPath + ".temp", packerPath);
            FileUtils.rename(packerPath + ".temp.pix", packerPath + ".pix");
        }
    }
}
