package edu.sysu.pmglab.io;

import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.io.text.reader.ISeparator;

import java.util.Arrays;
import java.util.Collection;

public class ConsecutiveSeparator implements ISeparator {

    byte[] sepBytes;

    public ConsecutiveSeparator(String sepString) {
        if (sepString == null || sepString.isEmpty()) {
            sepBytes = new byte[]{(byte) ' ', (byte) '\t'};
        } else {
            if (sepString.equalsIgnoreCase("UNIVERSAL")) {
                sepBytes = new byte[]{(byte) '\t', (byte) ' ', (byte) ','};
            } else if (sepString.equalsIgnoreCase("TAB") || sepString.equals("\t")) {
                sepBytes = new byte[]{(byte) '\t'};
            } else if (sepString.equalsIgnoreCase("BLANK") || sepString.equals(" ")) {
                sepBytes = new byte[]{(byte) ' '};
            } else if (sepString.equalsIgnoreCase("COMMA") || sepString.equals(",")) {
                sepBytes = new byte[]{(byte) ','};
            }
        }
    }

    @Override
    public String toString() {
        StringBuilder sb = new StringBuilder();
        if (sepBytes != null) {
            Arrays.sort(sepBytes);
            for (byte sepByte : sepBytes) {
                sb.append(sepByte);
                sb.append(",");
            }
        }
        return sb.toString();
    }

    @Override
    public void splitTo(Bytes bytes, Collection<Bytes> values) {
        // parse 内容
        int mark = 0;
        bytes = bytes.trim();
        int length = bytes.length();
        int start = 0;
        boolean isHit = false;
        while (start < length) {
            isHit = false;
            for (byte sepByte : sepBytes) {
                if (bytes.byteAt(start) == sepByte) {
                    isHit = true;
                    break;
                }
            }

            if (isHit) {
                if (mark != start) {
                    values.add(bytes.subBytes(mark, start));
                }
                mark = start + 1;
            }
            start++;
        }

        values.add(bytes.subBytes(mark));
    }
}
