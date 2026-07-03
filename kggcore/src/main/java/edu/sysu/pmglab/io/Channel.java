package edu.sysu.pmglab.io;

import edu.sysu.pmglab.commandparser.CommandOption;
import edu.sysu.pmglab.io.livefile.LiveFile;
import gnu.trove.map.hash.THashMap;
import gnu.trove.set.hash.TLinkedHashSet;

import java.io.IOException;
import java.util.Map;
import java.util.Set;

/**
 * 共享资源路径与通道管理器。
 * <p>
 * regulars：用户显式指定的路径映射，不受 channel 搜索影响。<br>
 * channels：按顺序尝试的父路径前缀。
 */
public final class Channel {
    private static final Map<String, String> regulars = new THashMap<>();
    private static final Set<String> channels = new TLinkedHashSet<>();

    private Channel() {
    }

    /**
     * 按 key 与相对路径查找资源。
     *
     * @param key          资源别名，可为空
     * @param relativePath 相对路径
     * @return 找到则返回 LiveFile，否则返回 null
     * @throws IOException 文件系统异常
     */
    public static LiveFile get(String key, String relativePath) throws IOException {
        if (key != null && regulars.containsKey(key)) {
            return LiveFile.of(regulars.get(key));
        }
        if (LiveFile.exists(relativePath)) {
            return LiveFile.of(relativePath);
        }
        for (String channel : channels) {
            String candidate = channel + "/" + relativePath;
            if (LiveFile.exists(candidate)) {
                if (key != null) {
                    regulars.put(key, candidate);
                }
                return LiveFile.of(candidate);
            }
        }
        return null;
    }

    /**
     * 根据 key 获取已缓存路径。
     *
     * @param key 资源别名
     * @return 绝对路径
     */
    public static String get(String key) {
        return regulars.get(key);
    }

    /**
     * 设置固定资源路径映射。
     *
     * @param key          键
     * @param absolutePath 路径，传 null 则删除
     */
    public static void set(String key, String absolutePath) {
        if (key == null) {
            throw new NullPointerException("null key");
        }
        if (absolutePath == null) {
            regulars.remove(key);
            return;
        }
        regulars.put(key, absolutePath);
    }

    /**
     * 添加一个资源搜索通道。
     *
     * @param channel 通道路径
     */
    public static void addChannel(String channel) {
        if (channel != null) {
            channels.add(channel);
        }
    }

    /**
     * 清空所有映射与通道。
     */
    public static void clear() {
        regulars.clear();
        channels.clear();
    }

    /**
     * 构造命令行 {@code --channel} 选项，用于动态注册资源路径。
     *
     * @return CommandOption
     */
    public static CommandOption getHooker() {
        return CommandOption.named("--channel")
                .converter((name, params) -> {
                    for (String value : params) {
                        int index = value.indexOf("=");
                        if (index == -1) {
                            addChannel(value);
                        } else {
                            set(value.substring(0, index), value.substring(index + 1));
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
                .build();
    }
}
