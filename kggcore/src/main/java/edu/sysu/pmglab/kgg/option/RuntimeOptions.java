package edu.sysu.pmglab.kgg.option;

import edu.sysu.pmglab.RuntimeProperty;
import edu.sysu.pmglab.commandparser.annotation.DocItem;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.commandparser.converter.IConverter;
import edu.sysu.pmglab.packer.crypto.UIDGenerator;

/**
 * 并行与随机性等运行环境相关命令行选项。
 */
public class RuntimeOptions {
    @Option(names = {"--threads", "-t"}, description = "Number of threads to use for parallel processing.",
            documents = {@DocItem(key = "Format", value = "--threads <int>"), @DocItem(key = "Default", value = "4")}, group = "General settings")
    public int threads = RuntimeProperty.INIT_THREADS;

    @Option(names = {"--rand-seed", "-r"}, description = "Random seed for reproducible results.",
            documents = @DocItem(key = "Format", value = "--rand-seed <long>"), group = "General settings")
    public long randomSeed = 0;

    @Option(names = {"--no-pack", "-np"}, description = "Ask system NOT to pack and encrypt individual genotypes data.",
            documents = @DocItem(key = "Format", value = "--no-pack <long>"), group = "General settings")
    public boolean packGtyData =true;

    //SHUFFLE@BLOCK=1048576;HOST=pan01,pan02,pan03;USER=zlb,lmx;NET=172.16.
    @Option(names = {"--crypto-method", "-cm"}, description = "Set the method for the encrypting individual data.",
            documents = {@DocItem(key = "Format", value = "--crypto-method [NONE/SHUFFLE/SHUFFLE@BLOCK=<int>/AES/KMS@URL=<server>]")
                   // ,@DocItem(key = "Default", value = "SHUFFLE@BLOCK=1048576")
            }, group = "General settings")
    public String cryptoMethod = "SHUFFLE@BLOCK=1048576";

    // FROM=2026-1-1_12:33:33 UNTIL USER HOST NET BIND,
    @Option(names = {"--crypto-policy", "-cp"}, description = "Set the method for the encrypting individual data.",
            documents = {@DocItem(key = "Format", value = "--crypto-policy HOST=pan01,pan02,pan03;USER=zlb,lmx;NET=172.16."),
            @DocItem(key = "Default", value = "")}, group = "General settings")
    String cryptoPolicy = "";

    @Option(names = {"--crypto-key", "-ck"}, description = "Set the key for the encrypting individual data.",
            converter = UIDGeneratorConverter.class,
            documents = @DocItem(key = "Format", value = "--crypto-key <project-id>"), group = "General settings")
    UIDGenerator cryptoKeyGenerator = new UIDGenerator("KGGSV");
    //will lead to being invalid of task resumming
    //UIDGenerator cryptoKeyGenerator = new UIDGenerator(System.currentTimeMillis());

    enum UIDGeneratorConverter implements IConverter<UIDGenerator> {
        INSTANCE;

        @Override
        public UIDGenerator convert(String s, String... strings) {
            return new UIDGenerator(strings[0]);
        }
    }

    public String getCryptoMethod() {
        if (cryptoPolicy.isEmpty()) {
            return cryptoMethod;
        } else {
            // SHUFFLE@HOST=pan01,pan02,pan03;USER=zlb,lmx;NET=172.16.
            if (cryptoMethod.contains("@")) {
                return cryptoMethod + ";" + cryptoPolicy;
            } else {
                return cryptoMethod + "@" + cryptoPolicy;
            }
        }
    }

    public String getCryptoKey(String key, int length) {
        return this.cryptoKeyGenerator.encode(key, length);
    }
}
