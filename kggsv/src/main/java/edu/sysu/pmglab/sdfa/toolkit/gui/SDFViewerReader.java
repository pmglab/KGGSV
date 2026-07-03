package edu.sysu.pmglab.sdfa.toolkit.gui;

import com.formdev.flatlaf.FlatLightLaf;
import edu.sysu.pmglab.container.indexable.LinkedSet;
import edu.sysu.pmglab.container.interval.LongInterval;
import edu.sysu.pmglab.ecc.ECCReader;
import edu.sysu.pmglab.ecc.ECCTable;
import edu.sysu.pmglab.ecc.field.FieldMeta;
import edu.sysu.pmglab.ecc.field.IFieldGroupMeta;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.sdfa.genome.StandardDecompositionSV;
import edu.sysu.pmglab.sdfa.sdf.reader.SDFReaderMode;
import edu.sysu.pmglab.sdfa.SDFReader;

import javax.swing.*;
import java.io.IOException;
import java.util.LinkedHashMap;
import java.util.Map;

/**
 * @author Wenjie Peng
 * @create 2024-10-29 23:30
 * @description
 */
public class SDFViewerReader {
    static {
        try {
            // improve UI
            UIManager.setLookAndFeel(new FlatLightLaf());
        } catch (Exception ignored) {

        }
    }

    final SDFReader sdfReader;
    /**
     * 读取器实例
     */
    private ECCReader reader;

    private SDFReaderMode readerMode;


    /**
     * 构造器方法
     */
    public SDFViewerReader(String path) throws IOException {
        readerMode = SDFReaderMode.FULL;
        sdfReader = new SDFReader(LiveFile.of(path), readerMode);
        reader = sdfReader.getECCReader();
    }

    /**
     * 构造器方法
     */
    public SDFViewerReader(LiveFile path) throws IOException {
        readerMode = SDFReaderMode.FULL;
        sdfReader = new SDFReader(path, readerMode);
        reader = sdfReader.getECCReader();
    }



    public Map<String, Iterable<String>> getHeaders() {
        return new LinkedHashMap<>() {
            {
                // 加入索引
                put("INDEX", new LinkedSet<>(new String[]{"index"}));

                // 加入所有的字段信息
                for (IFieldGroupMeta fieldGroup : reader.getFieldGroups()) {
                    String groupName = fieldGroup.groupName();
                    if (containsKey(groupName)) {
                        int dupIndex = 1;
                        while (true) {
                            String newGroupName = groupName + (groupName.endsWith("_") ? "" : "_") + dupIndex;
                            if (containsKey(newGroupName)) {
                                dupIndex++;
                            } else {
                                groupName = newGroupName;
                                break;
                            }
                        }
                    }

                    put(groupName, new LinkedSet<>() {
                        {
                            for (FieldMeta field : fieldGroup) {
                                String simpleName = field.simpleName();
                                if (simpleName.equals("metrics") || simpleName.equals("indexes")) {
                                    continue;
                                }
                                add(simpleName);
                            }
                        }
                    });
                }
            }
        };
    }

    public String[] read() throws IOException {
        StandardDecompositionSV sdsv;
        sdsv = sdfReader.read();
        if (sdsv != null) {
            return sdsv.toGUIRecord(reader.tell());
        }
        return null;
    }

    public void seek(long pointer) throws IOException {
        this.reader.seek(pointer);
    }

    public void close() throws IOException {
        this.reader.close();
    }

    public LongInterval range() {
        return this.reader.available();
    }

    public long tell() {
        return this.reader.tell();
    }

    public String toString() {
        return this.reader.getInputOption().toString();
    }

    public ECCTable source() {
        return this.reader.getInputOption().source();
    }

    public LongInterval available() {
        return reader.available();
    }

}
