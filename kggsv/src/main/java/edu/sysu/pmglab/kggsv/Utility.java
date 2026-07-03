package edu.sysu.pmglab.kggsv;

import ch.qos.logback.classic.Level;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.interval.IntInterval;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.ecc.ECCTableLoader;
import edu.sysu.pmglab.ecc.LiteTable;
import edu.sysu.pmglab.ecc.chunk.config.OptionConfig;
import edu.sysu.pmglab.ecc.indexer.ECCIndexBuilder;
import edu.sysu.pmglab.ecc.indexer.ECCIndexer;
import edu.sysu.pmglab.ecc.meta.ECCOptionItem;
import edu.sysu.pmglab.ecc.meta.ECCOptionUtils;
import edu.sysu.pmglab.ecc.meta.ECCOptions;
import edu.sysu.pmglab.ecc.toolkit.option.input.ECCInputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.ECCOutputOption;
import edu.sysu.pmglab.ecc.toolkit.option.output.target.PackedEntryTarget;
import edu.sysu.pmglab.ecc.toolkit.processor.ECCSorter;
import edu.sysu.pmglab.ecc.type.FieldType;
import edu.sysu.pmglab.executor.IExecutor;
import edu.sysu.pmglab.executor.track.FileTracker;
import edu.sysu.pmglab.executor.track.ITrack;
import edu.sysu.pmglab.function.configurator.BiConfigurator;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.packer.writer.PackerWriter;
import edu.sysu.pmglab.sdfa.SDFHeader;

import java.io.File;
import java.io.IOException;
import java.nio.file.FileSystemException;

public enum Utility {
    INSTANCE;

    public static void setCacheLog(File workspace) throws IOException {
        if (!workspace.exists()) {
            if (workspace.mkdirs()) {
                if (!workspace.exists()) {
                    throw new FileSystemException("Readonly file system: " + workspace);
                }
            }
        }

        if (System.getProperty("ccf.cache") == null) {
            // TODO
            // RuntimeProperty.DEFAULT_CACHE.set(new File(workspace, ".cache"));
        }

        // 添加日志监听, 如果 /log 文件夹没有写权限, 则不可用
        LogBackOptions.addFileAppender(FileUtils.getSubFile(workspace.getCanonicalPath(), "/log/info.log"), level -> level.equals(Level.INFO), "%-5level %date{yyyy-MM-dd HH:mm:ss} %msg%n");
        LogBackOptions.addFileAppender(FileUtils.getSubFile(workspace.getCanonicalPath(), "/log/error.log"), level -> level.equals(Level.ERROR), "%-5level %date{yyyy-MM-dd HH:mm:ss} %logger{50} %msg%n");
    }

    public static void addTrack(IExecutor<?> workflow, File workspace) {
        // 设置基本环境变量
        workflow.addTask(
                // 设置监听器
                (status, context) -> context.setTracker(new FileTracker(FileUtils.getSubFile(workspace.getCanonicalPath(), ".track")))
                // 设置参数信息
                // (status, context) -> context.put(CommandOptions.class, options)
        );
    }

    public static String MD5File(File file) throws IOException {
        String msg = file.getCanonicalPath() + "|" +
                file.length() + "|" +
                file.lastModified() + "|";
        return ITrack.digest(msg);
    }

    public static String MD5File(File file, LiveFile file1) throws IOException {
        String msg = file.getCanonicalPath() + "|" +
                file.length() + "|" +
                file.lastModified() + "|" + file1.path() + "|" +
                file1.size() + "|" +
                file1.lastModified() + "|";
        return ITrack.digest(msg);
    }

    public static String MD5File(LiveFile file) throws IOException {
        String msg = file.path() + "|" +
                file.size() + "|" +
                file.lastModified() + "|";
        return ITrack.digest(msg);
    }

    /**
     * 判断Bytes对象是否表示一个有效的数字（整数或浮点数）
     * 支持格式：
     * - 整数：+123, -123, 123
     * - 浮点数：+123.456, -123.456, 123.456, .456, 123.
     * - 科学计数法（可选）：+1.23e+10, -1.23e-10, 1.23E10
     *
     * @param bytes Bytes对象
     * @return 如果是有效数字则返回true，否则返回false
     */
    public static boolean isNumber(Bytes bytes) {
        if (bytes == null || bytes.length() == 0) {
            return false;
        }

        byte[] byteArray = bytes.bytes();
        int offset = bytes.offset();
        int end = offset + bytes.length();
        int index = offset;

        // 检查可选的正负号
        if (index < end) {
            byte b = byteArray[index];
            if (b == '+' || b == '-') {
                index++;
            }
        }

        boolean hasDigitsBeforeDot = false;
        boolean hasDigitsAfterDot = false;
        boolean hasDot = false;
        boolean hasExponent = false;
        boolean hasDigitsInExponent = false;

        // 解析小数点前部分
        while (index < end) {
            byte b = byteArray[index];
            if (b >= '0' && b <= '9') {
                hasDigitsBeforeDot = true;
                index++;
            } else if (b == '.') {
                hasDot = true;
                index++;
                break;
            } else if (b == 'e' || b == 'E') {
                if (!hasDigitsBeforeDot && !hasDigitsAfterDot) {
                    // 指数符号前必须有数字
                    return false;
                }
                hasExponent = true;
                index++;
                break;
            } else {
                return false;
            }
        }

        // 解析小数点后部分（如果有小数点）
        if (hasDot) {
            while (index < end) {
                byte b = byteArray[index];
                if (b >= '0' && b <= '9') {
                    hasDigitsAfterDot = true;
                    index++;
                } else if (b == 'e' || b == 'E') {
                    if (!hasDigitsBeforeDot && !hasDigitsAfterDot) {
                        // 小数点后没有数字，指数符号前必须有数字
                        return false;
                    }
                    hasExponent = true;
                    index++;
                    break;
                } else {
                    return false;
                }
            }
        }

        // 检查是否需要继续解析指数部分
        if (!hasExponent && index < end) {
            byte b = byteArray[index];
            if (b == 'e' || b == 'E') {
                hasExponent = true;
                index++;
            }
        }

        // 解析指数部分（如果有）
        if (hasExponent) {
            // 检查指数部分的正负号
            if (index < end) {
                byte b = byteArray[index];
                if (b == '+' || b == '-') {
                    index++;
                }
            }

            // 指数部分必须至少有一个数字
            if (index >= end) {
                return false;
            }

            // 解析指数部分的数字
            while (index < end) {
                byte b = byteArray[index];
                if (b >= '0' && b <= '9') {
                    hasDigitsInExponent = true;
                    index++;
                } else {
                    return false;
                }
            }

            if (!hasDigitsInExponent) {
                return false;
            }
        }

        // 检查是否解析完所有字符
        if (index != end) {
            return false;
        }

        // 有效性检查：
        // 1. 如果只有符号，没有数字，则无效
        // 2. 如果有小数点，前后至少有一个数字
        // 3. 如果有指数符号，前面必须有数字，指数部分必须有数字

        if (hasExponent) {
            // 有指数：需要指数部分有数字，且主数字部分有数字
            return hasDigitsInExponent && (hasDigitsBeforeDot || hasDigitsAfterDot);
        } else {
            // 没有指数：整体需要至少一个数字
            if (hasDot) {
                // 浮点数：小数点前后至少有一个数字
                return hasDigitsBeforeDot || hasDigitsAfterDot;
            } else {
                // 整数：必须有数字
                return hasDigitsBeforeDot;
            }
        }
    }

    /**
     * 判断Bytes对象是否表示一个有效的整数
     *
     * @param bytes Bytes对象
     * @return 如果是有效整数则返回true，否则返回false
     */
    public static boolean isInteger(Bytes bytes) {
        if (bytes == null || bytes.length() == 0) {
            return false;
        }

        byte[] byteArray = bytes.bytes();
        int offset = bytes.offset();
        int end = offset + bytes.length();
        int index = offset;

        // 检查可选的正负号
        if (index < end) {
            byte b = byteArray[index];
            if (b == '+' || b == '-') {
                index++;
            }
        }

        // 必须至少有一个数字
        if (index >= end) {
            return false;
        }

        // 检查所有字符都是数字
        while (index < end) {
            byte b = byteArray[index];
            if (b < '0' || b > '9') {
                return false;
            }
            index++;
        }

        return true;
    }

    /**
     * 高性能的整数判断（不创建临时变量）
     *
     * @param bytes Bytes对象
     * @return 如果是有效整数则返回true，否则返回false
     */
    public static boolean isIntegerFast(Bytes bytes) {
        if (bytes == null || bytes.length() == 0) {
            return false;
        }

        byte[] byteArray = bytes.bytes();
        int offset = bytes.offset();
        int len = bytes.length();

        int i = 0;
        // 检查可选的正负号
        if (i < len) {
            byte b = byteArray[offset + i];
            if (b == '+' || b == '-') {
                i++;
            }
        }

        // 必须至少有一个数字
        if (i >= len) {
            return false;
        }

        // 检查所有字符都是数字
        for (; i < len; i++) {
            byte b = byteArray[offset + i];
            if (b < '0' || b > '9') {
                return false;
            }
        }

        return true;
    }

    /**
     * 高性能的数字判断（单次遍历，优化版本）
     *
     * @param bytes Bytes对象
     * @return 如果是有效数字则返回true，否则返回false
     */
    public static boolean isNumberFast(Bytes bytes) {
        if (bytes == null || bytes.length() == 0) {
            return false;
        }

        byte[] byteArray = bytes.bytes();
        int offset = bytes.offset();
        int len = bytes.length();

        int i = 0;
        // 1. 处理可选的正负号
        if (i < len) {
            byte b = byteArray[offset + i];
            if (b == '+' || b == '-') {
                i++;
            }
        }

        boolean hasDigits = false;
        boolean hasDot = false;

        // 2. 处理小数点前的数字
        while (i < len) {
            byte b = byteArray[offset + i];
            if (b >= '0' && b <= '9') {
                hasDigits = true;
                i++;
            } else if (b == '.') {
                hasDot = true;
                i++;
                break;
            } else if (b == 'e' || b == 'E') {
                // 不能以指数符号开始
                return false;
            } else {
                return false;
            }
        }

        // 3. 处理小数点后的数字
        if (hasDot) {
            boolean hasDigitsAfterDot = false;
            while (i < len) {
                byte b = byteArray[offset + i];
                if (b >= '0' && b <= '9') {
                    hasDigitsAfterDot = true;
                    i++;
                } else if (b == 'e' || b == 'E') {
                    // 小数点后遇到指数符号
                    if (!hasDigits && !hasDigitsAfterDot) {
                        // 小数点前后都没有数字，无效
                        return false;
                    }
                    i++; // 跳过e/E
                    break;
                } else {
                    return false;
                }
            }
            hasDigits = hasDigits || hasDigitsAfterDot;
        }

        // 4. 处理指数部分
        if (i < len) {
            byte b = byteArray[offset + i];
            if (b == 'e' || b == 'E') {
                i++; // 跳过e/E

                // 检查指数部分的正负号
                if (i < len) {
                    b = byteArray[offset + i];
                    if (b == '+' || b == '-') {
                        i++;
                    }
                }

                // 指数部分必须至少有一个数字
                if (i >= len) {
                    return false;
                }

                // 解析指数部分的数字
                boolean hasExponentDigits = false;
                while (i < len) {
                    b = byteArray[offset + i];
                    if (b >= '0' && b <= '9') {
                        hasExponentDigits = true;
                        i++;
                    } else {
                        return false;
                    }
                }

                // 指数部分必须有数字
                if (!hasExponentDigits) {
                    return false;
                }
            }
        }

        // 5. 检查是否处理完所有字符
        if (i != len) {
            return false;
        }

        // 6. 最终有效性检查
        return hasDigits;
    }


    public static void sortEccPackerFile(File inputFile, String uID, String cryptoMethod, String cryptoKey, SDFHeader finalSdfHeader, int threadNum) throws IOException {
        String sdfToEccPath = "packed://" + inputFile.getCanonicalPath() + ":" + uID;
        LiteTable indexer = new ECCTableLoader().addOptionsFrom(LiveFile.of(sdfToEccPath), new OptionConfig() {
            @Override
            public Iterable<ECCOptionItem> convert(LiveFile source, ECCOptions options) {
                return ECCOptionUtils.include(options, "CHROMOSOME_RANGE");
            }
        }).build().getOption("CHROMOSOME_RANGE", null);

        if (indexer == null || !new ECCIndexer<>(indexer).isOrdered()) {
            PackerWriter packer = new PackerWriter(inputFile.getCanonicalPath() + ".temp");
            ECCSorter.setInput(new ECCInputOption(sdfToEccPath))
                    .setOutput(new ECCOutputOption(new PackedEntryTarget(packer, uID)
                            .setCrypto(cryptoMethod, cryptoKey))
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
                    .submit(threadNum);
            packer.close();
            FileUtils.rename(inputFile.getCanonicalPath() + ".temp", inputFile.getCanonicalPath());
            FileUtils.rename(inputFile.getCanonicalPath() + ".temp.pix", inputFile.getCanonicalPath() + ".pix");
        }
    }

}
