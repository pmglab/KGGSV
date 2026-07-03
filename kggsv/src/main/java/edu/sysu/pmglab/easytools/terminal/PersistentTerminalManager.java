package edu.sysu.pmglab.easytools.terminal;

import ch.qos.logback.classic.Logger;
import edu.sysu.pmglab.LogBackOptions;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedList;
import java.util.List;
import java.util.concurrent.*;
import java.util.stream.Collectors;

public class PersistentTerminalManager {
    private static boolean silent = false;
    private volatile boolean isShuttingDown = false;
    private LinkedList<Terminal> terminals = new LinkedList<>();
    private static final Logger logger = LogBackOptions.getRootLogger();
    private final ExecutorService executor = Executors.newCachedThreadPool();

    /**
     * Set silent mode
     *
     * @param silent true for silent mode, false for normal mode
     */
    public static void silent(boolean silent) {
        PersistentTerminalManager.silent = silent;
    }

    /**
     * Get current silent mode status
     */
    public static boolean isSilent() {
        return silent;
    }

    /**
     * Create specified number of terminals
     */
    public void createTerminals(int count) {
        for (int i = 0; i < count; i++) {
            try {
                Terminal terminal = new Terminal(i);
                terminals.add(i, terminal);
            } catch (IOException e) {
                if (!silent) {
                    logger.error("Failed to create terminal {}: {}", (i + 1), e.getMessage());
                }
            }
        }

        // Add shutdown hook
        Runtime.getRuntime().addShutdownHook(new Thread(this::closeAllTerminals));
    }

    /**
     * Wait for all terminals to be ready
     */
    public boolean waitForAllTerminalsReady(long timeout, TimeUnit unit) {
        long startTime = System.nanoTime();
        long timeoutNanos = unit.toNanos(timeout);

        for (Terminal terminal : terminals) {
            if (!terminal.isAlive()) {
                continue;
            }

            long remainingNanos = timeoutNanos - (System.nanoTime() - startTime);
            if (remainingNanos <= 0) {
                return false;
            }

            if (!terminal.waitForReady(remainingNanos, TimeUnit.NANOSECONDS)) {
                return false;
            }
        }

        if (!silent) {
            logger.info("All terminals are ready");
        }
        return true;
    }

    /**
     * Check if all terminals are ready
     */
    public boolean areAllTerminalsReady() {
        return terminals.stream()
                .filter(Terminal::isAlive)
                .allMatch(Terminal::isReady);
    }

    /**
     * Execute command on specified terminal
     */
    public void executeCommand(int terminalId, String command) {
        Terminal terminal = terminals.get(terminalId);
        if (terminal == null) {
            if (!silent) {
                logger.error("Terminal {} does not exist", terminalId);
            }
            return;
        }

        if (!terminal.isAlive()) {
            if (!silent) {
                logger.error("Terminal {} is closed", terminalId);
            }
            terminals.remove(terminalId);
            return;
        }

        if (!terminal.isReady()) {
            if (!silent) {
                logger.error("Terminal {} is not ready yet", terminalId);
            }
            return;
        }

        try {
            terminal.executeCommand(command);
        } catch (IOException e) {
            if (!silent) {
                logger.error("Terminal {} command execution failed: {}", terminalId, e.getMessage());
            }
        }
    }

    /**
     * Execute same command on all terminals
     */
    public void executeCommandOnAll(String command) {
        ArrayList<Integer> deadTerminals = new ArrayList<>();

        for (Terminal terminal : terminals) {
            if (!terminal.isAlive()) {
                deadTerminals.add(terminal.getId());
                continue;
            }

            if (!terminal.isReady()) {
                if (!silent) {
                    logger.error("Terminal {} is not ready yet", terminal.getId());
                }
                continue;
            }

            try {
                terminal.executeCommand(command);
            } catch (IOException e) {
                if (!silent) {
                    logger.error("Terminal {} command execution failed: {}", terminal.getId(), e.getMessage());
                }
                deadTerminals.add(terminal.getId());
            }
        }

        // Clean up dead terminals
        deadTerminals.forEach(terminals::remove);
    }

    /**
     * Execute command on specified terminal asynchronously
     */
    public CompletableFuture<Void> executeCommandAsync(int terminalId, String command) {
        return CompletableFuture.runAsync(() -> executeCommand(terminalId, command), executor);
    }

    /**
     * Execute command on all terminals asynchronously
     */
    public CompletableFuture<Void> executeCommandOnAllAsync(String command) {
        return CompletableFuture.runAsync(() -> executeCommandOnAll(command), executor);
    }

    /**
     * Close specified terminal
     */
    public void closeTerminal(int terminalId) {
        Terminal terminal = terminals.remove(terminalId);
        if (terminal != null) {
            terminal.close();
        }
    }

    /**
     * Close all terminals
     */
    public void closeAllTerminals() {
        if (isShuttingDown) return;
        isShuttingDown = true;

        if (!silent) {
            logger.info("Closing all terminals...");
        }

        List<CompletableFuture<Void>> closeTasks = new ArrayList<>();

        for (Terminal terminal : terminals) {
            closeTasks.add(CompletableFuture.runAsync(terminal::close, executor));
        }

        // Wait for all terminals to close
        CompletableFuture<Void> allCloseTasks = CompletableFuture.allOf(closeTasks.toArray(new CompletableFuture[0]));

        try {
            allCloseTasks.get(10, TimeUnit.SECONDS);
        } catch (TimeoutException e) {
            if (!silent) {
                logger.error("Terminal closing timeout, forcing shutdown");
            }
            closeTasks.forEach(task -> task.cancel(true));
        } catch (Exception e) {
            if (!silent) {
                logger.error("Exception occurred while closing terminals: {}", e.getMessage());
            }
        }

        terminals.clear();
        executor.shutdown();
        try {
            if (!executor.awaitTermination(5, TimeUnit.SECONDS)) {
                executor.shutdownNow();
            }
        } catch (InterruptedException e) {
            executor.shutdownNow();
            Thread.currentThread().interrupt();
        }
        if (!silent) {
            logger.info("All terminals closed");
        }
    }

    /**
     * Get active terminal list
     */
    public List<Integer> getActiveTerminals() {
        return terminals.stream()
                .filter(Terminal::isAlive)
                .map(Terminal::getId)
                .sorted()
                .collect(Collectors.toList());
    }

    /**
     * Get ready terminal list
     */
    public List<Integer> getReadyTerminals() {
        return terminals.stream()
                .filter(terminal -> terminal.isAlive() && terminal.isReady())
                .map(Terminal::getId)
                .sorted()
                .collect(Collectors.toList());
    }

    /**
     * Get terminal count
     */
    public int getTerminalCount() {
        return (int) terminals.stream().filter(Terminal::isAlive).count();
    }

    /**
     * Get ready terminal count
     */
    public int getReadyTerminalCount() {
        return (int) terminals.stream().filter(terminal -> terminal.isAlive() && terminal.isReady()).count();
    }

    // Example usage
    public static void main(String[] args) throws InterruptedException {
        // Set silent mode example
        PersistentTerminalManager.silent(false); // Normal mode, show all output and process info
        // PersistentTerminalManager.silent(true); // Silent mode, no output and process info

        PersistentTerminalManager manager = new PersistentTerminalManager();

        // Create 3 terminals
        manager.createTerminals(3);

        // Wait for terminals to be ready (with timeout)
        if (manager.waitForAllTerminalsReady(5, TimeUnit.SECONDS)) {
            logger.info("All terminals initialized successfully");
        } else {
            logger.error("Some terminals failed to initialize within timeout");
        }

        // Execute different commands on different terminals
        manager.executeCommand(1, "echo 'Terminal 1: Starting work'");
        manager.executeCommand(2, "echo 'Terminal 2: Starting work'");
        manager.executeCommand(3, "echo 'Terminal 3: Starting work'");

        Thread.sleep(1000);

        // Demonstrate dynamic mode switching
        logger.info("=== Switching to silent mode ===");
        PersistentTerminalManager.silent(true);

        // Execute same command on all terminals (silent mode, no process info displayed)
        manager.executeCommandOnAll("pwd");

        Thread.sleep(1000);

        // Switch back to normal mode
        logger.info("=== Switching back to normal mode ===");
        PersistentTerminalManager.silent(false);

        // Execute asynchronous commands
        List<CompletableFuture<Void>> futures = Arrays.asList(
                manager.executeCommandAsync(1, "sleep 2 && echo 'Terminal 1: Task completed'"),
                manager.executeCommandAsync(2, "sleep 3 && echo 'Terminal 2: Task completed'"),
                manager.executeCommandAsync(3, "sleep 1 && echo 'Terminal 3: Task completed'")
        );

        // Wait for all async tasks to complete
        CompletableFuture.allOf(futures.toArray(new CompletableFuture[0])).join();

        Thread.sleep(1000);

        // Show active terminals
        logger.info("Active terminals: {}", manager.getActiveTerminals());
        logger.info("Ready terminals: {}", manager.getReadyTerminals());

        // Close one terminal
        manager.closeTerminal(2);

        Thread.sleep(1000);

        logger.info("Remaining terminals: {}", manager.getActiveTerminals());

        // closeAllTerminals() will be called automatically when program ends
        // Can also call manually
        manager.closeAllTerminals();
    }
}