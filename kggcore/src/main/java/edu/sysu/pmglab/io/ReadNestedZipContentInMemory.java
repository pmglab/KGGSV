package edu.sysu.pmglab.io;


import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.Enumeration;
import java.util.zip.GZIPInputStream;
import java.util.zip.ZipEntry;
import java.util.zip.ZipFile;
import java.util.zip.ZipInputStream;

public class ReadNestedZipContentInMemory {

    public static void main(String[] args) {
        String zipFilePath = "a.zip";

        System.out.println("--- 开始处理顶层 ZIP 文件: " + zipFilePath + " ---");

        // 使用 ZipFile 处理顶层文件，效率更高
        try (ZipFile zipFile = new ZipFile(zipFilePath)) {
            Enumeration<? extends ZipEntry> entries = zipFile.entries();

            while (entries.hasMoreElements()) {
                ZipEntry entry = entries.nextElement();
                if (entry.isDirectory()) {
                    continue; // 跳过目录
                }

                String entryName = entry.getName();

                // 获取当前条目的输入流
                try (InputStream inputStream = zipFile.getInputStream(entry)) {
                    processEntry(inputStream, entryName, entryName);
                }
            }
        } catch (IOException e) {
            System.err.println("处理顶层 ZIP 文件时出错: " + e.getMessage());
            e.printStackTrace();
        }
        System.out.println("\n--- 所有处理完成 ---");
    }

    /**
     * 核心处理逻辑，可以递归处理不同类型的条目
     * @param inputStream 输入流
     * @param entryName 当前条目的名称
     * @param fullPath 从顶层文件开始的完整路径，用于日志输出
     * @throws IOException
     */
    public static void processEntry(InputStream inputStream, String entryName, String fullPath) throws IOException {
        String lowerCaseName = entryName.toLowerCase();

//        System.out.println("=================================================");
//        System.out.println("正在处理: " + fullPath);

        if (lowerCaseName.endsWith(".zip")) {
//            System.out.println("(检测到嵌套 ZIP 文件，正在深入处理...)");
            // 对于嵌套的 ZIP 文件，使用 ZipInputStream 进行递归处理
            processNestedZip(inputStream, fullPath);

        } else if (lowerCaseName.endsWith(".gz")) {
            System.out.println("(检测到 Gzip 格式，正在进行内存解压...)");
            // 对于 Gzip 文件，使用 GZIPInputStream 包装
            try (GZIPInputStream gzipInputStream = new GZIPInputStream(inputStream)) {
                printTextContent(gzipInputStream);
            }
        } else if (lowerCaseName.endsWith(".txt") || lowerCaseName.endsWith(".json") || lowerCaseName.endsWith(".log")) {
            // 对于普通文本文件
            printTextContent(inputStream);
        } else {
            System.out.println("(跳过未知或非文本文件类型)");
        }
       // System.out.println("=================================================\n");
    }

    /**
     * 专门处理嵌套 ZIP 流的方法
     * @param zipStream 来自上层 ZIP 条目的输入流
     * @param pathPrefix 当前路径前缀，用于日志
     * @throws IOException
     */
    public static void processNestedZip(InputStream zipStream, String pathPrefix) throws IOException {
        // **关键**: 使用 ZipInputStream 从流中读取 ZIP 内容
        // 注意：这里的 try-with-resources 会在方法结束时关闭 zipInputStream，
        // 而 zipInputStream 在关闭时会关闭底层的 zipStream，这是我们期望的行为。
        try (ZipInputStream zipInputStream = new ZipInputStream(zipStream)) {
            ZipEntry nestedEntry;
            // 顺序读取内层 ZIP 的每一个条目
            while ((nestedEntry = zipInputStream.getNextEntry()) != null) {
                if (nestedEntry.isDirectory()) {
                    continue;
                }
                // 递归调用核心处理方法
                // **注意**: 这里传递的是 zipInputStream 本身，而不是为 nestedEntry 获取的新流。
                // ZipInputStream 在调用 getNextEntry() 后，流的读取位置就对准了当前条目的数据。
                processEntry(zipInputStream, nestedEntry.getName(), pathPrefix + " -> " + nestedEntry.getName());

                // 处理完一个条目后，关闭它，为下一个做准备
                zipInputStream.closeEntry();
            }
        }
    }

    /**
     * 从输入流中读取文本内容并打印
     * @param inputStream 包含纯文本数据的输入流
     * @throws IOException
     */
    private static void printTextContent(InputStream inputStream) throws IOException {
        // 使用 try-with-resources, 但只包装需要关闭的 Reader，而不是原始流，
        // 因为原始流的生命周期由调用者管理（特别是 ZipInputStream 的情况）。
        // 实际上，BufferedReader 关闭时也会关闭其包装的 Reader，所以这样写是安全的。
        InputStreamReader reader = new InputStreamReader(inputStream, StandardCharsets.UTF_8);
        BufferedReader bufferedReader = new BufferedReader(reader);

        System.out.println("----------------- 文件内容 -----------------");
        String line;
        while ((line = bufferedReader.readLine()) != null) {
            System.out.println(line);
        }
        System.out.println("--------------------------------------------");
    }
}