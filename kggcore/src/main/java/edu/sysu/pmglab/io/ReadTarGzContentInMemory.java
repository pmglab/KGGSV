package edu.sysu.pmglab.io;


import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.zip.GZIPInputStream;
import java.util.zip.ZipEntry;
import java.util.zip.ZipInputStream;

public class ReadTarGzContentInMemory {

    public static void main(String[] args) {
        String tarGzFilePath = "b.tar.gz";

        System.out.println("--- 开始处理文件: " + tarGzFilePath + " ---");
        try (InputStream is = new BufferedInputStream(new FileInputStream(tarGzFilePath))) {
            processEntry(is, tarGzFilePath, tarGzFilePath);
        } catch (IOException e) {
            System.err.println("处理文件时出错: " + e.getMessage());
            e.printStackTrace();
        }
        System.out.println("\n--- 所有处理完成 ---");
    }

    /**
     * 核心递归处理方法，根据文件名判断如何处理流
     */
    private static void processEntry(InputStream inputStream, String entryName, String fullPath) throws IOException {
        String lowerCaseName = entryName.toLowerCase();

        System.out.println("=================================================");
        System.out.println("正在处理: " + fullPath);

        if (lowerCaseName.endsWith(".tar.gz") || lowerCaseName.endsWith(".tgz")) {
            System.out.println("(检测到 TAR.GZ，当前构建未引入 commons-compress，跳过 TAR 解包)");
        } else if (lowerCaseName.endsWith(".tar")) {
            System.out.println("(检测到 TAR，当前构建未引入 commons-compress，跳过 TAR 解包)");
        } else if (lowerCaseName.endsWith(".zip")) {
            System.out.println("(检测到嵌套 ZIP，正在深入...)");
            try (ZipInputStream zis = new ZipInputStream(inputStream)) {
                ZipEntry nestedEntry;
                while ((nestedEntry = zis.getNextEntry()) != null) {
                    if (nestedEntry.isDirectory()) continue;
                    processEntry(zis, nestedEntry.getName(), fullPath + " -> " + nestedEntry.getName());
                }
            }
        } else if (lowerCaseName.endsWith(".gz")) {
            System.out.println("(检测到 Gzip 格式，正在解压...)");
            // 注意这里用的是 Java 原生的 GZIPInputStream
            try (GZIPInputStream gzipIs = new GZIPInputStream(inputStream)) {
                printTextContent(gzipIs);
            }
        } else if (isTextFile(lowerCaseName)) {
            printTextContent(inputStream);
        } else {
            System.out.println("(跳过未知或非文本文件类型)");
        }
        System.out.println("=================================================\n");
    }

    private static boolean isTextFile(String lowerCaseName) {
        return lowerCaseName.endsWith(".txt") || lowerCaseName.endsWith(".json") || lowerCaseName.endsWith(".log") || lowerCaseName.endsWith(".xml");
    }

    /**
     * 从输入流中读取文本内容并打印
     */
    private static void printTextContent(InputStream inputStream) throws IOException {
        // InputStreamReader 和 BufferedReader 不应该关闭底层流，因为流的生命周期由调用者（循环）管理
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