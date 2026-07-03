package edu.sysu.pmglab.kgg;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.File;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.channels.FileChannel;
import java.nio.channels.FileLock;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardCopyOption;
import java.util.HashMap;
import java.util.Map;
import java.util.Objects;
import java.util.Optional;

/**
 * 共享任务缓存跟踪器，支持多进程安全读写与原子化落盘。
 */
public class TaskTracker implements AutoCloseable {
    public static final File WORKSPACE_PATH = new File(System.getProperty("user.dir"));
    public static final File DEFAULT_CACHE = new File(System.getProperty("ccf.cache", new File(WORKSPACE_PATH, ".cache").getPath()));

    private static final String HEADER = "TaskID\tInputMD5\tParamterMD5\tOutputPath";
    private static final int EXPECTED_COLUMNS = 4;
    private static final long MAX_FILE_SIZE = 1024 * 1024;

    private final Path trackFilePath;
    private final Map<TaskKey, String> tasksByKey = new HashMap<>();
    private final Map<String, TaskKey> tasksByOutputPath = new HashMap<>();
    private final FileChannel lockFileChannel;
    private FileLock fileLock;
    /**
     * 同 JVM 内串行化文件锁申请，避免 {@link java.nio.channels.OverlappingFileLockException}。
     */
    private final Object concurrentFileLockCoordinator = new Object();
    /**
     * 跟踪文件上次已加载的修改时间；未变化时跳过全量重读，避免海量 per-file checkTask 反复扫描 TSV。
     */
    private long cachedTrackMtimeMillis = Long.MIN_VALUE;

    /**
     * 使用指定路径初始化任务跟踪器。
     *
     * @param trackFilePathStr 任务跟踪文件路径
     * @throws IOException 初始化失败时抛出
     */
    public TaskTracker(String trackFilePathStr) throws IOException {
        this.trackFilePath = Paths.get(trackFilePathStr);
        Path lockFilePath = Paths.get(trackFilePathStr + ".lock");
        this.lockFileChannel = new RandomAccessFile(lockFilePath.toFile(), "rw").getChannel();
        loadAndCompactTrackFile();
    }

    /**
     * 使用默认缓存目录初始化任务跟踪器。
     *
     * @throws IOException 初始化失败时抛出
     */
    public TaskTracker() throws IOException {
        DEFAULT_CACHE.mkdirs();
        if (!DEFAULT_CACHE.exists()) {
            throw new IllegalStateException(DEFAULT_CACHE + " cannot be written");
        }
        this.trackFilePath = new File(DEFAULT_CACHE, "GlobalTaskTracker.tsv").toPath();
        System.out.println("GlobalTaskTracker: "+trackFilePath);
        Path lockFilePath = new File(DEFAULT_CACHE, "GlobalTaskTracker.tsv.lock").toPath();
        this.lockFileChannel = new RandomAccessFile(lockFilePath.toFile(), "rw").getChannel();
        loadAndCompactTrackFile();
    }

    /**
     * 根据任务定义检查是否已有可复用输出。
     *
     * @param taskDefinition 任务定义
     * @return 命中缓存则返回输出文件，否则为空
     * @throws IOException I/O 异常
     */
    public Optional<File> checkTask(TaskResult taskDefinition) throws IOException {
        Objects.requireNonNull(taskDefinition, "TaskResult object cannot be null.");
        return checkTask(taskDefinition.getTaskID(), taskDefinition.getInputMD5(), taskDefinition.getParameterMD5());
    }

    /**
     * 根据任务摘要检查是否已有可复用输出。
     *
     * @param taskID 任务标识
     * @param inputMD5 输入摘要
     * @param parameterMD5 参数摘要
     * @return 命中缓存则返回输出文件，否则为空
     * @throws IOException I/O 异常
     */
    public Optional<File> checkTask(String taskID, String inputMD5, String parameterMD5) throws IOException {
        loadAndCompactTrackFile();
        TaskKey key = new TaskKey(taskID, inputMD5, parameterMD5);
        String outputPathStr = tasksByKey.get(key);
        if (outputPathStr == null || outputPathStr.trim().isEmpty()) {
            return Optional.empty();
        }
        Path outputPath = Paths.get(outputPathStr);
        return Files.exists(outputPath) ? Optional.of(outputPath.toFile()) : Optional.empty();
    }

    /**
     * 记录任务完成结果，采用原子读改写流程避免并发冲突。
     *
     * @param result 任务结果
     * @throws IOException I/O 异常
     */
    public void recordTaskCompletion(TaskResult result) throws IOException {
        Objects.requireNonNull(result, "TaskResult object cannot be null.");
        synchronized (concurrentFileLockCoordinator) {
            acquireLock();
            try {
                loadCurrentStateFromFile();
                TaskKey newKey = new TaskKey(result.getTaskID(), result.getInputMD5(), result.getParameterMD5());
                String newOutputPath = result.getOutputPath();
                if (newOutputPath == null || newOutputPath.trim().isEmpty()) {
                    return;
                }
                String existingPath = tasksByKey.get(newKey);
                if (newOutputPath.equals(existingPath)) {
                    return;
                }
                upsertTaskMapping(newKey, newOutputPath);
                rewriteTrackFileInternal();
            } finally {
                releaseLock();
            }
        }
    }

    /**
     * 维护 TaskKey 与 outputPath 的双向一一映射：同一 key 只对应一个 path，同一 path 只对应一个 key。
     * 后写入的记录覆盖先前的冲突项。
     *
     * @return 是否替换了已有映射（文件存在冗余行时为 true）
     */
    private boolean upsertTaskMapping(TaskKey key, String outputPath) {
        boolean conflict = tasksByOutputPath.containsKey(outputPath) || tasksByKey.containsKey(key);
        TaskKey oldKeyForPath = tasksByOutputPath.remove(outputPath);
        if (oldKeyForPath != null) {
            tasksByKey.remove(oldKeyForPath);
        }
        String oldPathForKey = tasksByKey.remove(key);
        if (oldPathForKey != null) {
            tasksByOutputPath.remove(oldPathForKey);
        }
        tasksByKey.put(key, outputPath);
        tasksByOutputPath.put(outputPath, key);
        return conflict;
    }

    private void loadAndCompactTrackFile() throws IOException {
        synchronized (concurrentFileLockCoordinator) {
            acquireLock();
            try {
                if (Files.exists(trackFilePath)) {
                    long mtime = Files.getLastModifiedTime(trackFilePath).toMillis();
                    if (mtime == cachedTrackMtimeMillis && !tasksByKey.isEmpty()) {
                        return;
                    }
                }

                if (Files.exists(trackFilePath) && Files.size(trackFilePath) > MAX_FILE_SIZE) {
                    tasksByKey.clear();
                    tasksByOutputPath.clear();
                    rewriteTrackFileInternal();
                    return;
                }

                boolean isDirty = false;
                if (!Files.exists(trackFilePath)) {
                    rewriteTrackFileInternal();
                    return;
                }

                tasksByKey.clear();
                tasksByOutputPath.clear();
                int linesRead = 0;
                try (BufferedReader reader = Files.newBufferedReader(trackFilePath, StandardCharsets.UTF_8)) {
                    String line = reader.readLine();
                    if (line == null || !line.trim().equals(HEADER)) {
                        isDirty = true;
                    } else {
                        while ((line = reader.readLine()) != null) {
                            linesRead++;
                            if (line.trim().isEmpty()) {
                                continue;
                            }
                            String[] columns = line.split("\t");
                            if (columns.length >= EXPECTED_COLUMNS) {
                                TaskKey key = new TaskKey(columns[0], columns[1], columns[2]);
                                String outputPath = columns[3];
                                if (upsertTaskMapping(key, outputPath)) {
                                    isDirty = true;
                                }
                            } else {
                                isDirty = true;
                            }
                        }
                    }
                }

                if (isDirty || linesRead > tasksByKey.size()) {
                    rewriteTrackFileInternal();
                } else {
                    cachedTrackMtimeMillis = Files.getLastModifiedTime(trackFilePath).toMillis();
                }
            } finally {
                releaseLock();
            }
        }
    }

    private void loadCurrentStateFromFile() throws IOException {
        if (Files.exists(trackFilePath)) {
            long mtime = Files.getLastModifiedTime(trackFilePath).toMillis();
            if (mtime == cachedTrackMtimeMillis && !tasksByKey.isEmpty()) {
                return;
            }
        }

        if (Files.exists(trackFilePath) && Files.size(trackFilePath) > MAX_FILE_SIZE) {
            tasksByKey.clear();
            tasksByOutputPath.clear();
            rewriteTrackFileInternal();
            return;
        }

        tasksByKey.clear();
        tasksByOutputPath.clear();
        if (!Files.exists(trackFilePath)) {
            return;
        }

        try (BufferedReader reader = Files.newBufferedReader(trackFilePath, StandardCharsets.UTF_8)) {
            String line = reader.readLine();
            if (line == null || !line.trim().equals(HEADER)) {
                return;
            }
            while ((line = reader.readLine()) != null) {
                if (line.trim().isEmpty()) {
                    continue;
                }
                String[] columns = line.split("\t");
                if (columns.length >= EXPECTED_COLUMNS) {
                    TaskKey key = new TaskKey(columns[0], columns[1], columns[2]);
                    upsertTaskMapping(key, columns[3]);
                }
            }
        }
        if (Files.exists(trackFilePath)) {
            cachedTrackMtimeMillis = Files.getLastModifiedTime(trackFilePath).toMillis();
        }
    }

    private void rewriteTrackFileInternal() throws IOException {
        Path tempFile = Files.createTempFile(trackFilePath.getParent(), "track-", ".tmp");
        try (BufferedWriter writer = Files.newBufferedWriter(tempFile, StandardCharsets.UTF_8)) {
            writer.write(HEADER);
            writer.newLine();
            for (Map.Entry<TaskKey, String> entry : tasksByKey.entrySet()) {
                TaskKey key = entry.getKey();
                writer.write(String.join("\t", key.taskID, key.inputMD5, key.parameterMD5, entry.getValue()));
                writer.newLine();
            }
        }
        Files.move(tempFile, trackFilePath, StandardCopyOption.REPLACE_EXISTING, StandardCopyOption.ATOMIC_MOVE);
        cachedTrackMtimeMillis = Files.getLastModifiedTime(trackFilePath).toMillis();
    }

    private void acquireLock() throws IOException {
        this.fileLock = this.lockFileChannel.lock();
    }

    private void releaseLock() throws IOException {
        if (this.fileLock != null && this.fileLock.isValid()) {
            this.fileLock.release();
            this.fileLock = null;
        }
    }

    /**
     * 释放文件锁与锁文件通道。
     *
     * @throws IOException 关闭异常
     */
    @Override
    public void close() throws IOException {
        synchronized (concurrentFileLockCoordinator) {
            releaseLock();
            if (this.lockFileChannel != null) {
                this.lockFileChannel.close();
            }
        }
    }

    /**
     * 任务唯一键（任务类型 + 输入摘要 + 参数摘要）。
     */
    public static final class TaskKey {
        private final String taskID;
        private final String inputMD5;
        private final String parameterMD5;

        public TaskKey(String taskID, String inputMD5, String parameterMD5) {
            this.taskID = Objects.requireNonNull(taskID);
            this.inputMD5 = Objects.requireNonNull(inputMD5);
            this.parameterMD5 = Objects.requireNonNull(parameterMD5);
        }

        @Override
        public boolean equals(Object o) {
            if (this == o) {
                return true;
            }
            if (o == null || getClass() != o.getClass()) {
                return false;
            }
            TaskKey taskKey = (TaskKey) o;
            return taskID.equals(taskKey.taskID)
                    && inputMD5.equals(taskKey.inputMD5)
                    && parameterMD5.equals(taskKey.parameterMD5);
        }

        @Override
        public int hashCode() {
            return Objects.hash(taskID, inputMD5, parameterMD5);
        }
    }

    /**
     * 任务结果定义，供缓存查询与写入使用。
     */
    public static class TaskResult {
        private final String taskID;
        private final String inputMD5;
        private final String parameterMD5;
        private String outputPath;

        public TaskResult(String taskID, String inputMD5, String parameterMD5, String outputPath) {
            this.taskID = taskID;
            this.inputMD5 = inputMD5;
            this.parameterMD5 = parameterMD5;
            this.outputPath = outputPath;
        }

        public TaskResult(String taskID, String inputMD5, String parameterMD5) {
            this.taskID = taskID;
            this.inputMD5 = inputMD5;
            this.parameterMD5 = parameterMD5;
        }

        public String getTaskID() {
            return taskID;
        }

        public String getInputMD5() {
            return inputMD5;
        }

        public String getParameterMD5() {
            return parameterMD5;
        }

        public String getOutputPath() {
            return outputPath;
        }

        /**
         * 以字符串设置输出路径。
         *
         * @param outputPath 输出文件路径
         */
        public void setOutputPath(String outputPath) {
            this.outputPath = outputPath;
        }

        /**
         * 以文件对象设置输出路径，自动转为规范路径。
         *
         * @param outputFile 输出文件
         * @throws IOException 路径解析失败时抛出
         */
        public void setOutputPath(File outputFile) throws IOException {
            this.outputPath = outputFile.getCanonicalPath();
        }
    }
}
