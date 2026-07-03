package edu.sysu.pmglab.kggsv;


import ch.qos.logback.classic.Level;
import edu.sysu.pmglab.LogBackOptions;
import edu.sysu.pmglab.RuntimeProperty;
import edu.sysu.pmglab.commandparser.CommandOption;
import edu.sysu.pmglab.commandparser.CommandParser;
import edu.sysu.pmglab.commandparser.annotation.Option;
import edu.sysu.pmglab.commandparser.preprocessor.NameInjectPreProcessor;
import edu.sysu.pmglab.io.Channel;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.OutputFileNameSet;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.kgg.KggAppRuntime;
import edu.sysu.pmglab.kggsv.program.PackProgram;
import edu.sysu.pmglab.kggsv.program.PipeProgram;
import edu.sysu.pmglab.packer.command.PackerProgram;
import edu.sysu.pmglab.progressbar.ProgressBar;
import edu.sysu.pmglab.progressbar.console.ConsoleConsumer;
import edu.sysu.pmglab.progressbar.console.ConsoleTextColor;
import edu.sysu.pmglab.utils.Downloader;

import java.awt.*;
import java.io.File;
import java.io.IOException;
import java.util.Scanner;

public class SetupApplication extends KGGSubProgram {
    @Override
    protected void onPrepare(CommandParser parser) {
        parser.addDocument("Usage", "java -jar kggsv.jar <mode> [options]");
        parser.addDocument("Author", "(C) 2025 Precision Medicine Genomics Lab, limx54@163.com");
        parser.addDocument("About", "For documentation, citation & bug-report instructions: http://pmglab.top/kggsv/");
        //parser.addDocument("Version", "KGGSV (last edited on 2026/01/30)");

        parser.addOption(CommandOption.named("--channel")
                .converter((name, params) -> {
                    for (String value : params) {
                        int index = value.indexOf("=");
                        if (index == -1) {
                            Channel.addChannel(value);
                        } else {
                            Channel.set(value.substring(0, index), value.substring(index + 1));
                        }
                    }
                    return null;
                })

                .group("Runtime Support Options")
                .document("", "Add or specify resource channels. This option allows the configuration of resource paths.",
                        "* <name>=<path>: Add an absolute path for the specified name.",
                        "* <global_path>: Specify a general parent path for any resources not explicitly named.")
                .document("Format", "--channel <name>=<path> <global_path> ...")
                .repeated(true)
                .arity(-1)
                .build());
    }

    @Option(names = "pop-pipe", arity = -1, greedy = true, preprocessor = NameInjectPreProcessor.class,
            description = "Run multiple sequential analysis including merging, association and annotation for a cohort or population sample.")
    String[] popPile;

    @Option(names = "pop-pack", arity = -1, greedy = true,preprocessor = NameInjectPreProcessor.class,
            description = "Run multiple sequential analysis including QC and packing for a cohort or population sample.")
    String[] popPack;

    @Option(names = "packer", arity = -1, greedy = true,
            description = "Packer tool.")
    String[] packer;

    @Option(names = "update", arity = -1, greedy = true, preprocessor = NameInjectPreProcessor.class,
            description = "Update KGGSV software packages.")
    String[] update;



    public static final String PREL = "KGGSV";
    public static final String PVERSION = "1.0";
    public static final String PDATE = "12/May/2026";
    public static final String TOOL_URL = "http://pmglab.top/kggsv/";
    public static final String RESOURCE_URL = "https://idc.biosino.org/pmglab/resource/kgg/kggsv/resources/";
    public static final String LOCAL_RESOURCE_FOLDER = "./resources";

    public static void main(String[] args) {
        String headInfo =
                "@----------------------------------------------------------@\n" +
                        "|        " + PREL + "         |     v" + PVERSION + "     |    " + PDATE + "     |\n" +
                        "|----------------------------------------------------------|\n" +
                        "|      (C) 2025        PMGLab       limx54@163.com         |\n" +
                        "|----------------------------------------------------------|\n" +
                        "|           Project URL: https://pmglab.top/kggsv          |\n" +
                        "@----------------------------------------------------------@";
        LogBackOptions.reset();
        boolean isWindows = System.getProperty("os.name").toLowerCase().contains("win");
        if (isWindows) {
            LogBackOptions.addConsoleAppender("%date{yyyy-MM-dd HH:mm:ss} %msg%n", level -> level.toInt() == Level.INFO.toInt());
            LogBackOptions.addConsoleAppender("%-5level %date{yyyy-MM-dd HH:mm:ss} %msg%n", level -> level.toInt() != Level.INFO.toInt());
            ProgressBar.setDefaultConsumer(() -> new ConsoleConsumer(ConsoleTextColor.NULL));
        } else {
            LogBackOptions.addConsoleAppender("%red(%date{yyyy-MM-dd HH:mm:ss}) %cyan(%msg%n)", level -> level.toInt() == Level.INFO.toInt());
            LogBackOptions.addConsoleAppender("%highlight(%-5level) %red(%date{yyyy-MM-dd HH:mm:ss}) %cyan(%msg%n)", level -> level.toInt() != Level.INFO.toInt());
            ProgressBar.setDefaultConsumer(() -> new ConsoleConsumer(ConsoleTextColor.YELLOW));
        }

        LogBackOptions.setLevel(Level.DEBUG);
        long l = System.currentTimeMillis();
        try {
            KggAppRuntime.GlobalLogger.info("Start\n" + headInfo);
            //String[] formattedArgs = OptionsReformatory.INSTANCE.reformat(args);
            SetupApplication.execute(args);
            KggAppRuntime.GlobalLogger.info("KGGSV program finished in {} minutes.", (System.currentTimeMillis() - l) / 60 / 1E3);
            if (!GraphicsEnvironment.isHeadless()) {
                try {
                    Toolkit.getDefaultToolkit().beep();
                } catch (Throwable ignored) {
                    // Ignore AWT/X11 availability issues in non-GUI runtime environments.
                }
            }
        } catch (Exception | Error e) {
            if (KggAppRuntime.GlobalLogger.isDebugEnabled()) {
                KggAppRuntime.GlobalLogger.debug("{}", e.getMessage(), e);
            } else {
                KggAppRuntime.GlobalLogger.error("{}", e.getMessage());
            }
//            System.exit(1);
        }
    }

    public static void execute(String... args) throws Exception {
        SetupApplication options = new SetupApplication().parse(args);
        Channel.addChannel((new File(RuntimeProperty.class.getProtectionDomain().getCodeSource().getLocation().getFile())).getParentFile() + "/resources");
        Channel.addChannel((new File(RuntimeProperty.class.getProtectionDomain().getCodeSource().getLocation().getFile())).getParentFile() + "/resources/liftover");
        Channel.addChannel("./resources");
        Channel.addChannel("./resources/liftover");
        OutputFileNameSet.setAnnotationFileName("sv.annot.hg38.ecc");
        OutputFileNameSet.setOutputFileName("sv.hg38.tsv.bgz");
        OutputFileNameSet.setAnnotationGtyFileName("sv.annot.gyt.hg38.ecc");

        if (options.isHelp()) {
            KggAppRuntime.GlobalLogger.info("\n{}", options.usage());
            return;
        }

        if (options.passed("update")) {
            updatePackage();
            return;
        }

        if (options.popPile != null) {
            PipeProgram.execute(options.popPile);
            return;
        }

        if (options.popPack != null) {
            PackProgram.execute(options.popPack);
            return;
        }

        if (options.packer != null) {
            PackerProgram.main(options.packer);
            return;
        }

    }

    private static void updatePackage() throws IOException {
        File localFile = new File(FileUtils.getClassPath(SetupApplication.class), "kggsv.jar");
        if (localFile.exists()) {
            Downloader downloader = new Downloader(LiveFile.of(TOOL_URL + "download/lib/latest/kggsv.jar"), localFile);
            if (downloader.compareTime() != 0) {
                System.out.println("Are you sure the update the current " + localFile.getCanonicalPath() + "? (yes/no)");
                Scanner scanner = new Scanner(System.in);
                String input = scanner.nextLine();
                if (input.equalsIgnoreCase("yes")) {
//                    File localFileNew = new File(localFile.getCanonicalPath() + ".1");
//                    downloader = new Downloader(LiveFile.of("https://pmglab.top/kggsum/download/lib/v1/kggsum.jar"), localFileNew);
                    downloader.download();
                    System.out.println("The library of has been updated! Please re-initiate this application!");
                    //JarReplacer.replaceFile(localFile, localFileNew);
                    //JarReplacer.copyFile(localFile, localFileNew);
                    System.exit(0);
                }
            } else {
                System.out.println("The local file is already the latest version, so it does not need to be updated.");
            }
        } else {
            Downloader downloader = new Downloader(LiveFile.of(TOOL_URL + "download/lib/latest/kggsv.jar"), localFile);
            downloader.download();
        }

//            if (options.arity("update") == 1) {
//                Downloader downloader = new Downloader(LiveFile.of("http://pmglab.top/kggsv/download/kggsv.jar"), options.value("update", 0));
//                if (downloader.compareTime() != 0) {
//                    downloader.download();
//                }
//            }
    }
}
