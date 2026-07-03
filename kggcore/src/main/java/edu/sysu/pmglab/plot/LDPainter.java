package edu.sysu.pmglab.plot;

import cern.colt.matrix.impl.DenseDoubleMatrix2D;
import edu.sysu.pmglab.container.list.IntDList;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.ecc.record.IRecord;
import edu.sysu.pmglab.gecc.genome.Variant;
import edu.sysu.pmglab.gecc.linkagedisequilibrium.GenotypeLD;

import javax.imageio.ImageIO;
import java.awt.*;
import java.awt.image.BufferedImage;
import java.io.File;
import java.io.IOException;

public class LDPainter {

    private static final float VIOLATOR_GENOTYPE_MIN_PERCENT = 0.5f;

    public static Builder builder() {
        return new Builder();
    }

    public static class Builder {
        private int startIndex;
        private DList<Variant> subVariants;
        private IntDList boundaries;
        private String savePath;

        public Builder setStartIndex(int startIndex) {
            this.startIndex = startIndex;
            return this;
        }

        public Builder setSubVariants(DList<Variant> subVariants) {
            this.subVariants = subVariants;
            return this;
        }

        public Builder setBoundaries(IntDList boundaries) {
            this.boundaries = boundaries;
            return this;
        }

        public Builder setSavePath(String savePath) {
            this.savePath = savePath;
            return this;
        }

        public DenseDoubleMatrix2D execute() {
            return new LDPainter(startIndex, subVariants, boundaries, savePath).getLdMatrix();
        }
    }

    public DenseDoubleMatrix2D getLdMatrix() {
        return ldMatrix;
    }

    private final IntDList boundaries;
    private final DList<Variant> subVariants;
    private final int startIndex;
    private final DenseDoubleMatrix2D ldMatrix;
    private final int size;
    private final String savePath;

    private LDPainter(int startIndex, DList<Variant> subVariants, IntDList boundaries, String savePath) {
        this.startIndex = startIndex;
        this.subVariants = subVariants;
        this.boundaries = boundaries;
        this.size = subVariants.size();
        this.ldMatrix = generateMatrix();
        this.savePath = savePath;
        this.generatePng();
    }

    private DenseDoubleMatrix2D generateMatrix() {

        DenseDoubleMatrix2D matrix = new DenseDoubleMatrix2D(size, size);
        matrix.assign(0.0f);
        int minN = Math.round(subVariants.get(0).getGenotypes().size() * VIOLATOR_GENOTYPE_MIN_PERCENT);

        for (int i = 0; i < size; i++) {
            matrix.set(i, i, 1.0f);
            for (int i1 = i + 1; i1 < size; i1++) {
                IRecord record = GenotypeLD.INSTANCE.map(subVariants.get(i), subVariants.get(i1));
                float r2 = record.get("R^2");
                if (!Double.isNaN(r2)) {
                    matrix.set(i, i1, r2);
                    matrix.set(i1, i, r2);
                }
            }
        }
        return matrix;
    }


    private void generatePng() {
        try {
            // 初始化颜色查找表 (红色渐变)
            Color[] colorLUT = createRedGradientLUT();

            // 设置绘图参数
            int cellSize = 10;
            int heatmapSize = size * cellSize;
            int legendWidth = 100;  // 图例宽度
            int padding = 20;       // 边距
            int totalWidth = heatmapSize + legendWidth + padding;

            BufferedImage image = new BufferedImage(totalWidth, heatmapSize, BufferedImage.TYPE_INT_RGB);
            Graphics2D g2d = image.createGraphics();

            // 抗锯齿设置
            g2d.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
            g2d.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);

            // 绘制白色背景
            g2d.setColor(Color.WHITE);
            g2d.fillRect(0, 0, totalWidth, heatmapSize);

            // 绘制热力图主体
            for (int row = 0; row < size; row++) {
                for (int col = row; col < size; col++) {
                    float value = (float) ldMatrix.getQuick(row, col);
                    Color color;
                    if (value < 1e-4f) {
                        color = Color.WHITE;
                    } else {
                        // 使用红色渐变
                        color = getColorFromLUT(value, colorLUT);
                    }
                    g2d.setColor(color);
                    g2d.fillRect(col * cellSize, row * cellSize, cellSize, cellSize);
                }
            }

            // 绘制分割线（右上三角区域）
            for (int i = 0; i < boundaries.size(); i++) {
                int split = boundaries.get(i);
                if (split >= startIndex && split <= startIndex + size) {
                    int linePos = (split - startIndex) * cellSize + cellSize / 2;
                    g2d.setColor(Color.GREEN);
                    g2d.setStroke(new BasicStroke(6));
                    // 垂直分割线：从顶部到底部对角线位置
                    g2d.drawLine(linePos, 0, linePos, linePos);
                    // 水平分割线：从对角线位置到右侧边界
                    g2d.drawLine(linePos, linePos, heatmapSize, linePos);
                }
            }
            // 绘制图例
            drawColorLegend(g2d, heatmapSize + padding, padding, legendWidth, heatmapSize - 2 * padding, colorLUT);
            g2d.dispose();
            ImageIO.write(image, "png", new File(savePath));
        } catch (IOException e) {
            e.printStackTrace();
        }
    }

    // 创建红色渐变颜色查找表 (浅红->深红)
    private Color[] createRedGradientLUT() {
        Color[] colors = new Color[256];
        // 浅红色 (RGB: 255,240,240)
        Color lightRed = new Color(255, 240, 240);
        // 深红色 (RGB: 178,34,34)
        Color darkRed = new Color(178, 34, 34);

        for (int i = 0; i < 256; i++) {
            float ratio = (float) i / 255;
            int red = (int) (lightRed.getRed() * (1 - ratio) + darkRed.getRed() * ratio);
            int green = (int) (lightRed.getGreen() * (1 - ratio) + darkRed.getGreen() * ratio);
            int blue = (int) (lightRed.getBlue() * (1 - ratio) + darkRed.getBlue() * ratio);
            colors[i] = new Color(red, green, blue);
        }
        return colors;
    }

    // 使用LUT获取颜色 (添加对白色的处理)
    private Color getColorFromLUT(float value, Color[] lut) {
        // 将[1e-4, 1]映射到[0,1]
        float normalizedValue = (value - 1e-4f) / (1f - 1e-4f);
        int index = Math.min(lut.length - 1, (int) (normalizedValue * lut.length));
        return lut[Math.max(0, index)];
    }

    // 绘制颜色图例
    private void drawColorLegend(Graphics2D g2d, int x, int y, int width, int height, Color[] lut) {
        // 绘制渐变条
        int gradientHeight = height - 60; // 留出文字空间
        for (int i = 0; i < gradientHeight; i++) {
            float ratio = 1 - (float) i / gradientHeight; // 反向渐变
            Color color = lut[(int) (ratio * (lut.length - 1))];
            g2d.setColor(color);
            g2d.drawLine(x, y + i, x + width, y + i);
        }

        // 绘制边框
        g2d.setColor(Color.BLACK);
        g2d.drawRect(x, y, width, gradientHeight);

        // 绘制NaN颜色示例
        g2d.setColor(Color.GRAY);
        g2d.fillRect(x, y + gradientHeight + 10, width, 20);
        g2d.setColor(Color.BLACK);
        g2d.drawRect(x, y + gradientHeight + 10, width, 20);

        // 设置字体
        Font font = new Font("SansSerif", Font.PLAIN, 12);
        g2d.setFont(font);
        FontMetrics metrics = g2d.getFontMetrics();

        // 绘制刻度标签
        String[] labels = {"1.0", "0.5", "0.0"};
        int[] labelPositions = {y, y + gradientHeight / 2, y + gradientHeight, y + gradientHeight + 25};

        for (int i = 0; i < labels.length; i++) {
            int labelY = labelPositions[i];
            String text = labels[i];
            // 主要刻度线
            if (i < 2) {
                g2d.drawLine(x - 5, labelY, x, labelY);
            }
            // 文本标签
            g2d.drawString(text, x + width + 5, labelY + metrics.getAscent() / 2);
        }

        // 绘制标题
        String title = "R² Value";
        int titleWidth = metrics.stringWidth(title);
        g2d.drawString(title, x + (width - titleWidth) / 2, y - 5);
    }
}
