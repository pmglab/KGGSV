package edu.sysu.pmglab.kgg.io;

import edu.sysu.pmglab.annotation.database.gene.Constant;
import edu.sysu.pmglab.bytecode.ByteStream;
import edu.sysu.pmglab.bytecode.Bytes;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.io.FileUtils;
import edu.sysu.pmglab.io.livefile.LiveFile;
import edu.sysu.pmglab.io.reader.GZIPReaderStream;
import edu.sysu.pmglab.io.reader.ReaderStream;

import java.io.IOException;
import java.util.Collection;
import java.util.Comparator;

public enum TextSimilarity {
    INSTANCE;

    // 计算 Levenshtein 编辑距离
    private static int levenshteinDistance(String a, String b) {
        int[][] dp = new int[a.length() + 1][b.length() + 1];

        for (int i = 0; i <= a.length(); i++) {
            for (int j = 0; j <= b.length(); j++) {
                if (i == 0) {
                    dp[i][j] = j;
                } else if (j == 0) {
                    dp[i][j] = i;
                } else {
                    dp[i][j] = Math.min(
                            Math.min(dp[i - 1][j] + 1, dp[i][j - 1] + 1),
                            dp[i - 1][j - 1] + (a.charAt(i - 1) == b.charAt(j - 1) ? 0 : 1)
                    );
                }
            }
        }
        return dp[a.length()][b.length()];
    }

    // 从 Set<String> 找匹配度最高的前三个
    public static DList<String> top3Matches(Collection<String> candidates, String name) {
        DList<String> list = DList.copyOf(candidates);
        list.sort(Comparator.comparingInt(s -> levenshteinDistance(s, name)));
        return list.popFirst(Math.max(list.size(), 3), true);
    }

    public static boolean hasSignLineHead(LiveFile liveFile, String[] headStartLine) throws IOException {
        ReaderStream readerStream = new ReaderStream(FileUtils.isGZCompressed(liveFile) ? new GZIPReaderStream(liveFile) : liveFile.openReaderStream());
        boolean hasSign = false;

        String startIndex = null;

        ByteStream cache = new ByteStream();
        while (readerStream.readline(cache) != -1) {
            Bytes line = cache.asBytes();
            if (line.byteAt(0) == Constant.NUMBER_SIGN) {
                if (line.byteAt(1) != Constant.NUMBER_SIGN) {
                    hasSign = true;
                    break;
                }
            } else {
                startIndex = line.subBytes(0, 10).toString();
                break;
            }
            cache.clear();
        }
        readerStream.close();
        headStartLine[0] = startIndex;
        return hasSign;
    }

}
