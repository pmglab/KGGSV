package edu.sysu.pmglab.easytools.terminal;

import edu.sysu.pmglab.LogBackOptions;

import java.io.*;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.TimeUnit;

/**
 * @author Wenjie Peng
 * @create 2025-07-21 03:43
 * @description
 */
public class Terminal {
    private final int id;
    private final int port;
    private final Process process;
    private final Thread outputThread;
    private final BufferedWriter writer;
    private final BufferedReader reader;
    private volatile boolean isActive = true;
    private volatile boolean isReady = false;
    private final CountDownLatch readyLatch = new CountDownLatch(1);

    private static boolean silent = true;

    public Terminal(int id) throws IOException {
        this(id, -1);
    }

    public Terminal(int id, int port) throws IOException {
        this.id = id;
        this.port = port;
        ProcessBuilder pb = new ProcessBuilder();
        if (System.getProperty("os.name").toLowerCase().contains("windows")) {
            pb.command("cmd.exe");
        } else {
            pb.command("bash");
        }

        // Redirect output to null in silent mode
        if (silent) {
            if (System.getProperty("os.name").toLowerCase().contains("windows")) {
                pb.redirectOutput(ProcessBuilder.Redirect.to(new File("NUL")));
                pb.redirectError(ProcessBuilder.Redirect.to(new File("NUL")));
            } else {
                pb.redirectOutput(ProcessBuilder.Redirect.to(new File("/dev/null")));
                pb.redirectError(ProcessBuilder.Redirect.to(new File("/dev/null")));
            }
            this.process = pb.start();
            this.writer = new BufferedWriter(new OutputStreamWriter(process.getOutputStream()));
            this.reader = null;
            this.outputThread = null;
            // In silent mode, assume ready immediately
            this.isReady = true;
            this.readyLatch.countDown();
        } else {
            pb.redirectErrorStream(true);
            this.process = pb.start();
            this.writer = new BufferedWriter(new OutputStreamWriter(process.getOutputStream()));
            this.reader = new BufferedReader(new InputStreamReader(process.getInputStream()));

            // Start output monitoring thread
            this.outputThread = new Thread(this::monitorOutput);
            this.outputThread.setDaemon(true);
            this.outputThread.start();
        }

        // Send a test command to check if terminal is ready
        checkReadiness();

        if (!silent) {
            LogBackOptions.getRootLogger().info("Terminal {} created and initializing...", id);
        }
    }

    private void checkReadiness() {
        try {
            // Wait a bit for process to fully start
            Thread.sleep(100);

            // Send a simple command to test readiness
            String testCommand = System.getProperty("os.name").toLowerCase().contains("windows")
                    ? "echo READY" : "echo READY";

            writer.write(testCommand);
            writer.newLine();
            writer.flush();

            // In silent mode, we assume it's ready after sending command
            if (silent) {
                Thread.sleep(200); // Small delay to ensure command is processed
                isReady = true;
                readyLatch.countDown();
            }
        } catch (Exception e) {
            if (!silent) {
                LogBackOptions.getRootLogger().error("Terminal {} readiness check failed: {}", id, e.getMessage());
            }
        }
    }

    private void monitorOutput() {
        if (silent || reader == null) return;

        try {
            String line;
            while (isActive && (line = reader.readLine()) != null) {
                // Check for readiness indicator
                if (!isReady && line.contains("READY")) {
                    isReady = true;
                    readyLatch.countDown();
                    if (!silent) {
                        LogBackOptions.getRootLogger().info("Terminal {} is ready", id);
                    }
                    continue;
                }

                // Skip the READY echo output
                if (line.trim().equals("READY")) {
                    continue;
                }

                LogBackOptions.getRootLogger().info("[Terminal{}] {}", id, line);
            }
        } catch (IOException e) {
            if (isActive && !silent) {
                LogBackOptions.getRootLogger().error("Terminal {} output monitoring error: {}", id, e.getMessage());
            }
        }
    }

    public boolean waitForReady(long timeout, TimeUnit unit) {
        try {
            return readyLatch.await(timeout, unit);
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            return false;
        }
    }

    public boolean isReady() {
        return isReady;
    }

    public synchronized void executeCommand(String command) throws IOException {
        if (!isActive) {
            throw new IllegalStateException("Terminal " + id + " is closed");
        }

        if (!silent) {
            LogBackOptions.getRootLogger().info("Terminal {} executing command: {}", id, command);
        }
        if (port!=-1){
            command = command.replace("$port", String.valueOf(port));
        }
        writer.write(command);
        writer.newLine();
        writer.flush();
    }

    public synchronized void close() {
        if (!isActive) return;

        isActive = false;

        try {
            // Send exit command
            if (System.getProperty("os.name").toLowerCase().contains("windows")) {
                writer.write("exit");
            } else {
                writer.write("exit");
            }
            writer.newLine();
            writer.flush();

            // Wait for process to end
            if (!process.waitFor(3, TimeUnit.SECONDS)) {
                process.destroyForcibly();
            }

        } catch (Exception e) {
            process.destroyForcibly();
        } finally {
            try {
                if (writer != null) writer.close();
                if (reader != null) reader.close();
            } catch (IOException e) {
                // Ignore close exceptions
            }

            if (outputThread != null && outputThread.isAlive()) {
                outputThread.interrupt();
            }

            if (!silent) {
                LogBackOptions.getRootLogger().info("Terminal {} closed", id);
            }
        }
    }

    public boolean isAlive() {
        return isActive && process.isAlive();
    }

    public int getId() {
        return id;
    }

    public static void main(String[] args) throws IOException {
        Terminal terminal = new Terminal(0, 6311);
        terminal.executeCommand("Rscript -e \"library(Rserve); Rserve(port=$port)\" &");
        int a = 1;
    }
}
