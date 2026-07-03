package edu.sysu.pmglab.easytools.r;

import edu.sysu.pmglab.LogBackOptions;

import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.TimeUnit;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * RServe管理器 - 用于启动、管理和关闭RServe进程
 * 支持macOS和Linux系统
 */
public class RServeManager {

    private static final int DEFAULT_TIMEOUT_SECONDS = 30;
    private static final String DEFAULT_SCRIPT_NAME = "run_rserve.sh";
    
    private boolean silence = true;
    private final String scriptPath;
    private final int timeoutSeconds;
    private int[] activePorts;
    private List<Integer> activePids;

    /**
     * 构造函数
     * @param scriptPath shell脚本的完整路径
     */
    public RServeManager(String scriptPath) {
        this(scriptPath, DEFAULT_TIMEOUT_SECONDS);
    }

    /**
     * 构造函数
     * @param scriptPath shell脚本的完整路径
     * @param timeoutSeconds 执行超时时间（秒）
     */
    public RServeManager(String scriptPath, int timeoutSeconds) {
        this.scriptPath = scriptPath;
        this.timeoutSeconds = timeoutSeconds;
        this.activePorts = null;
        this.activePids = new ArrayList<>();
    }

    /**
     * 启动指定数量的RServe实例
     * @param count 需要的RServe实例数量
     * @return 成功启动的端口数组，如果失败返回null
     */
    public int[] startRServe(int count) {
        if (count <= 0) {
            throw new IllegalArgumentException("The number of Rserves must be greater than 0");
        }

        try {
            // 检查脚本文件是否存在
            if (!Files.exists(Paths.get(scriptPath))) {
                if (!silence) LogBackOptions.getRootLogger().error("The shell script file does not exist : " + scriptPath);
                return null;
            }

            // 确保脚本有执行权限
            makeExecutable(scriptPath);

            // 执行shell脚本
            ProcessBuilder pb = new ProcessBuilder("bash", scriptPath, String.valueOf(count));
            pb.redirectErrorStream(true);

            Process process = pb.start();

            // 读取输出
            StringBuilder output = new StringBuilder();
            try (BufferedReader reader = new BufferedReader(new InputStreamReader(process.getInputStream()))) {
                String line;
                while ((line = reader.readLine()) != null) {
                    output.append(line).append("\n");
                    if (!silence) if (!silence) LogBackOptions.getRootLogger().info(line); // 实时输出
                }
            }

            // 等待进程完成
            boolean finished = process.waitFor(timeoutSeconds, TimeUnit.SECONDS);
            if (!finished) {
                process.destroyForcibly();
                if (!silence) LogBackOptions.getRootLogger().error("shell script execution timeout");
                return null;
            }

            int exitCode = process.exitValue();
            if (exitCode != 0) {
                if (!silence) LogBackOptions.getRootLogger().error("Shell script execution failed with exit code:" + exitCode);
                return null;
            }

            // 解析端口信息
            activePorts = parsePortsFromOutput(output.toString());
            if (activePorts != null) {
                // 获取当前RServe进程的PID
                activePids = getCurrentRServePids();
            }

            return activePorts;

        } catch (Exception e) {
            if (!silence) LogBackOptions.getRootLogger().error("An exception occurred while starting RServe:" + e.getMessage());
            e.printStackTrace();
            return null;
        }
    }

    /**
     * 关闭所有活跃的RServe进程
     * @return 是否成功关闭
     */
    public boolean shutdownAll() {
        if (activePids == null || activePids.isEmpty()) {
            if (!silence) LogBackOptions.getRootLogger().info("No active RServe processes to shut down");
            return true;
        }

        try {
            // 使用脚本的kill功能
            for (int i = 0; i < activePids.size(); i++) {
                new ProcessBuilder("kill", String.valueOf(activePids.get(i))).start();
            }
            return true;
        } catch (Exception e) {
            if (!silence) LogBackOptions.getRootLogger().error("An exception occurred when closing the RServe process:" + e.getMessage());
            e.printStackTrace();
            return false;
        }
    }

    /**
     * 获取当前活跃的端口
     * @return 端口数组，如果没有则返回null
     */
    public int[] getActivePorts() {
        return activePorts != null ? activePorts.clone() : null;
    }

    /**
     * 检查是否有活跃的RServe进程
     * @return true如果有活跃进程
     */
    public boolean hasActiveProcesses() {
        return activePids != null && !activePids.isEmpty();
    }

    /**
     * 设置脚本文件为可执行
     */
    private void makeExecutable(String scriptPath) {
        try {
            ProcessBuilder pb = new ProcessBuilder("chmod", "+x", scriptPath);
            Process process = pb.start();
            process.waitFor(5, TimeUnit.SECONDS);
        } catch (Exception e) {
            if (!silence) LogBackOptions.getRootLogger().error("An exception occurred when setting the script execution limit:" + e.getMessage());
        }
    }

    /**
     * 从shell脚本输出中解析端口信息
     */
    private int[] parsePortsFromOutput(String output) {
        // 查找端口列表行，格式: (java) int[] ports = new int[]{9311,9312,9313};
        Pattern pattern = Pattern.compile("int\\[]\\s+ports\\s*=\\s*new\\s+int\\[]\\{([0-9,]+)\\};");
        Matcher matcher = pattern.matcher(output);

        if (matcher.find()) {
            String portsStr = matcher.group(1);
            if (portsStr.trim().isEmpty()) {
                return new int[0];
            }

            String[] portStrings = portsStr.split(",");
            int[] ports = new int[portStrings.length];

            try {
                for (int i = 0; i < portStrings.length; i++) {
                    ports[i] = Integer.parseInt(portStrings[i].trim());
                }
                return ports;
            } catch (NumberFormatException e) {
                if (!silence) LogBackOptions.getRootLogger().error("Failed to parse port information:" + e.getMessage());
                return null;
            }
        }

        if (!silence) LogBackOptions.getRootLogger().error("Port information not found");
        return null;
    }

    /**
     * 获取当前用户的RServe进程PID
     */
    private List<Integer> getCurrentRServePids() {
        List<Integer> pids = new ArrayList<>();
        try {
            ProcessBuilder pb = new ProcessBuilder("bash", "-c", "ps -u \"$USER\" -o pid,args | grep '[R]serve'");
            Process process = pb.start();

            try (BufferedReader reader = new BufferedReader(new InputStreamReader(process.getInputStream()))) {
                String line;
                while ((line = reader.readLine()) != null) {
                    String[] parts = line.trim().split("\\s+", 2);
                    if (parts.length >= 1) {
                        try {
                            int pid = Integer.parseInt(parts[0]);
                            pids.add(pid);
                        } catch (NumberFormatException e) {
                            // 忽略解析错误
                        }
                    }
                }
            }

            process.waitFor(5, TimeUnit.SECONDS);
        } catch (Exception e) {
            if (!silence) LogBackOptions.getRootLogger().error("An exception occurred while getting the PID of the RServe process:" + e.getMessage());
        }

        return pids;
    }

    /**
     * 资源清理，自动关闭所有RServe进程
     */
    public void cleanup() {
        if (hasActiveProcesses()) {
            if (!silence) LogBackOptions.getRootLogger().info("Cleaning up the RServe process...");
            shutdownAll();
        }
    }

    /**
     * 示例用法
     */
    public static void main(String[] args) {
        // 示例用法
        String scriptPath = "/Users/wenjiepeng/Desktop/SDFA_4.1/test/patr/run_serve.sh"; // 根据实际路径调整

        RServeManager manager = new RServeManager(scriptPath);

        try {
            // 启动3个RServe实例
            LogBackOptions.getRootLogger().info("启动3个RServe实例...");
            int[] ports = manager.startRServe(3);

            if (ports != null) {
                LogBackOptions.getRootLogger().info("成功启动RServe，端口: " + Arrays.toString(ports));
                // 模拟一些工作
                LogBackOptions.getRootLogger().info("模拟工作中...");
                Thread.sleep(20200);

                // 关闭所有RServe进程
                LogBackOptions.getRootLogger().info("关闭所有RServe进程...");
                manager.shutdownAll();
            } else {
                LogBackOptions.getRootLogger().info("启动RServe失败");
            }

        } catch (Exception e) {
            e.printStackTrace();
        } finally {
            // 确保清理
            manager.cleanup();
        }
    }
}