package edu.sysu.pmglab.plot;

import cern.colt.list.DoubleArrayList;
import cern.jet.stat.Descriptive;

import javax.imageio.IIOImage;
import javax.imageio.ImageIO;
import javax.imageio.ImageTypeSpecifier;
import javax.imageio.ImageWriteParam;
import javax.imageio.ImageWriter;
import javax.imageio.stream.ImageOutputStream;
import java.awt.Color;
import java.awt.Font;
import java.awt.GradientPaint;
import java.awt.Graphics2D;
import java.awt.Point;
import java.awt.Polygon;
import java.awt.Rectangle;
import java.awt.geom.Line2D;
import java.awt.geom.Point2D;
import java.awt.geom.Rectangle2D;
import java.awt.image.BufferedImage;
import java.io.File;
import java.util.Iterator;

/**
 * @author mxli
 */
public class BasicPainter {
    protected int canvasWidth = 650;
    protected int canvasHeight = 400;
    protected int dataPlottingOffsetLeft = 40;
    protected int dataPlottingOffsetTop = 10;
    protected int dataPlottingOffsetBottom = 30;
    protected int dataPlottingOffsetRight = 20;
    protected Rectangle dataPlottingArea;
    protected Color canvasBackgroundColor = Color.WHITE;
    protected Color axesColor = Color.DARK_GRAY;
    protected Color nonplotBackgroundColor = Color.LIGHT_GRAY;
    protected Font titleFont = new Font("SansSerif", Font.BOLD, 16);
    protected Font numFont = new Font("SansSerif", Font.BOLD, 11);
    protected int titleLineHeight = 30;
    protected int yScalDecimal = 2;
    protected PlotMargins plotMargins;

    /** 由 {@link #computePlotMargins} 计算、供 drawAxes / 刻度绘制共用的布局参数。 */
    protected static final class PlotMargins {
        int canvasPad;
        /** 左右画布留白（为 {@link #canvasPad} 的一半）。 */
        int sidePad;
        int tickLength;
        /** y 轴刻度数字与 y 轴标题之间的间距。 */
        int scaleToTitleGap;
        /** x 轴刻度数字与 x 轴标题之间的间距（为 scaleToTitleGap 的一半）。 */
        int xScaleToTitleGap;
        /** 竖排 y 轴标题在水平方向占用的宽度。 */
        int yTitleColumnWidth;
        int yTickLabelMaxWidth;
        int xTickLabelMaxWidth;
        int xTickLabelHeight;
        int xAxisLabelHeight;
        int mainTitleBand;
        /** x 轴相邻刻度文字之间的最小间距。 */
        int xTickMinGap;
        /** 刻度数字右缘到 y 轴线的间距。 */
        int tickLabelToAxisGap = 2;

        int leftMargin() {
            int left = sidePad + yTickLabelMaxWidth + tickLabelToAxisGap;
            if (yTitleColumnWidth > 0) {
                left += yTitleColumnWidth + scaleToTitleGap;
            }
            return left;
        }

        int rightMargin() {
            return sidePad + (xTickLabelMaxWidth + 1) / 2 + tickLabelToAxisGap;
        }

        int bottomMargin() {
            return canvasPad + xTickLabelHeight + xScaleToTitleGap + xAxisLabelHeight;
        }

        /** 竖排 y 轴标题右缘（靠近刻度一侧）的屏幕 x 坐标。 */
        int yTitleAnchorX(int axisX) {
            return axisX - yTickLabelMaxWidth - tickLabelToAxisGap - scaleToTitleGap;
        }

        /** x 轴标题 baseline 的屏幕 y 坐标。 */
        int xLabelBaselineY(int axisBottomY, java.awt.FontMetrics fm) {
            return axisBottomY + xTickLabelHeight + xScaleToTitleGap + fm.getAscent();
        }

        /** x 轴刻度文字 baseline 的屏幕 x（首尾刻度自动贴边对齐，避免超出画布）。 */
        float xTickLabelX(int tickIndex, int tickCount, double tickCenterX, int labelWidth, int canvasWidth, int offsetRight) {
            float labelX;
            if (tickIndex == 1) {
                labelX = (float) tickCenterX;
            } else if (tickIndex == tickCount) {
                labelX = (float) tickCenterX - labelWidth;
            } else {
                labelX = (float) tickCenterX - labelWidth / 2f;
            }
            int minX = sidePad;
            int maxX = canvasWidth - offsetRight - labelWidth;
            return Math.max(minX, Math.min(labelX, maxX));
        }
    }

    protected void applyResponsiveFonts() {
        int shortSide = Math.min(canvasWidth, canvasHeight);
        int numSize = Math.max(9, Math.min(13, Math.round(shortSide * 0.024f)));
        int titleSize = Math.max(11, Math.min(16, Math.round(shortSide * 0.032f)));
        numFont = new Font("SansSerif", Font.BOLD, numSize);
        titleFont = new Font("SansSerif", Font.BOLD, titleSize);
        titleLineHeight = Math.max(22, Math.round(shortSide * 0.055f));
    }

    protected PlotMargins computePlotMargins(Graphics2D g2, String mainTitle, String xLabel, String yLabel,
                                             int yTickLabelMaxWidth, int xTickLabelMaxWidth, boolean drawMainTitle) {
        Font oldFont = g2.getFont();
        g2.setFont(numFont);
        java.awt.FontMetrics numFm = g2.getFontMetrics();

        int shortSide = Math.min(canvasWidth, canvasHeight);
        PlotMargins m = new PlotMargins();
        m.canvasPad = Math.max(3, (int) Math.round(shortSide * 0.015));
        m.sidePad = Math.max(1, m.canvasPad / 4);
        m.tickLength = Math.max(3, (int) Math.round(shortSide * 0.007));
        m.scaleToTitleGap = Math.max(Math.round(numFm.getHeight() * 0.55f), (int) Math.round(shortSide * 0.014));
        m.xScaleToTitleGap = Math.max(2, Math.round(numFm.getHeight() * 0.22f));
        m.xTickMinGap = Math.max(3, Math.round(numFm.getHeight() * 0.25f));
        m.yTickLabelMaxWidth = yTickLabelMaxWidth;
        m.xTickLabelMaxWidth = xTickLabelMaxWidth;
        m.xTickLabelHeight = numFm.getHeight();
        m.xAxisLabelHeight = (xLabel != null && !xLabel.isEmpty()) ? numFm.getHeight() : 0;
        m.mainTitleBand = (drawMainTitle && mainTitle != null && !mainTitle.isEmpty()) ? titleLineHeight : 0;
        m.yTitleColumnWidth = (yLabel != null && !yLabel.isEmpty()) ? numFm.getHeight() : 0;

        g2.setFont(oldFont);
        return m;
    }

    protected PlotMargins computePlotMargins(Graphics2D g2, String mainTitle, String xLabel, String yLabel,
                                             int yTickLabelMaxWidth, boolean drawMainTitle) {
        return computePlotMargins(g2, mainTitle, xLabel, yLabel, yTickLabelMaxWidth, 0, drawMainTitle);
    }

    protected void applyPlotMargins(PlotMargins margins) {
        this.plotMargins = margins;
        dataPlottingOffsetLeft = margins.leftMargin();
        dataPlottingOffsetBottom = margins.bottomMargin();
        dataPlottingOffsetTop = margins.canvasPad;
        dataPlottingOffsetRight = margins.rightMargin();
        titleLineHeight = margins.mainTitleBand > 0 ? margins.mainTitleBand : titleLineHeight;
    }

    protected int tickLength() {
        return plotMargins != null ? plotMargins.tickLength : 3;
    }

    protected int tickLabelToAxisGap() {
        return plotMargins != null ? plotMargins.tickLabelToAxisGap : 2;
    }

    protected int xTickMinGap() {
        return plotMargins != null ? plotMargins.xTickMinGap : 3;
    }

    public int getDataPlottingOffsetBottom() {
        return dataPlottingOffsetBottom;
    }

    public void setDataPlottingOffsetBottom(int dataPlottingOffsetBottom) {
        this.dataPlottingOffsetBottom = dataPlottingOffsetBottom;
    }

    public int getDataPlottingOffsetLeft() {
        return dataPlottingOffsetLeft;
    }

    public void setDataPlottingOffsetLeft(int dataPlottingOffsetLeft) {
        this.dataPlottingOffsetLeft = dataPlottingOffsetLeft;
    }

    public int getDataPlottingOffsetRight() {
        return dataPlottingOffsetRight;
    }

    public void setDataPlottingOffsetRight(int dataPlottingOffsetRight) {
        this.dataPlottingOffsetRight = dataPlottingOffsetRight;
    }

    public int getDataPlottingOffsetTop() {
        return dataPlottingOffsetTop;
    }

    public void setDataPlottingOffsetTop(int dataPlottingOffsetTop) {
        this.dataPlottingOffsetTop = dataPlottingOffsetTop;
    }

    public BasicPainter(int width, int height) {
        canvasWidth = width;
        canvasHeight = height;
    }

    protected void plotTriangle(Graphics2D g, int positionX, int postionY, int triangleLen) {
        Point p1 = new Point(positionX, postionY);
        Point p2 = new Point(positionX - triangleLen / 2, postionY + triangleLen);
        Point p3 = new Point(positionX + triangleLen / 2, postionY + triangleLen);

        Polygon filledPolygon = new Polygon();
        filledPolygon.addPoint(p1.x, p1.y);
        filledPolygon.addPoint(p2.x, p2.y);
        filledPolygon.addPoint(p3.x, p3.y);

        g.fillPolygon(filledPolygon);
    }

    protected void calculateDataPlottingArea(boolean drawTitle, int legendBoxWidth) throws Exception {
        if (drawTitle) {
            dataPlottingArea = new Rectangle(dataPlottingOffsetLeft, dataPlottingOffsetTop,
                    canvasWidth - dataPlottingOffsetRight - dataPlottingOffsetLeft - legendBoxWidth, canvasHeight - dataPlottingOffsetBottom - dataPlottingOffsetTop - titleLineHeight);
        } else {
            dataPlottingArea = new Rectangle(dataPlottingOffsetLeft, dataPlottingOffsetTop,
                    canvasWidth - dataPlottingOffsetRight - dataPlottingOffsetLeft - legendBoxWidth, canvasHeight - dataPlottingOffsetBottom - dataPlottingOffsetTop);
        }
    }

    protected void calculateDataPlottingArea(boolean drawTitle) throws Exception {
        if (drawTitle) {
            dataPlottingArea = new Rectangle(dataPlottingOffsetLeft, dataPlottingOffsetTop,
                    canvasWidth - dataPlottingOffsetRight - dataPlottingOffsetLeft, canvasHeight - dataPlottingOffsetBottom - dataPlottingOffsetTop - titleLineHeight);
        } else {
            dataPlottingArea = new Rectangle(dataPlottingOffsetLeft, dataPlottingOffsetTop,
                    canvasWidth - dataPlottingOffsetRight - dataPlottingOffsetLeft, canvasHeight - dataPlottingOffsetBottom - dataPlottingOffsetTop);
        }
    }

    public static void outputJPEGFile(BufferedImage image, String outputPath) throws Exception {
        ImageWriter writer = null;
        ImageTypeSpecifier type = ImageTypeSpecifier.createFromRenderedImage(image);
        Iterator<?> iter = ImageIO.getImageWriters(type, "jpg");
        if (iter.hasNext()) {
            writer = (ImageWriter) iter.next();
        }
        if (writer == null) {
            return;
        }
        IIOImage iioImage = new IIOImage(image, null, null);
        ImageWriteParam param = writer.getDefaultWriteParam();

        param.setCompressionMode(ImageWriteParam.MODE_EXPLICIT);
        param.setCompressionQuality((float) 1.0);
        ImageOutputStream outputStream = ImageIO.createImageOutputStream(new File(outputPath));
        writer.setOutput(outputStream);
        writer.write(null, iioImage, param);
        outputStream.flush();
        outputStream.close();
        writer.dispose();
    }

    public static void outputPNGFile(BufferedImage image, String outputPath) throws Exception {
        ImageWriter writer = null;
        ImageTypeSpecifier type = ImageTypeSpecifier.createFromRenderedImage(image);
        Iterator<?> iter = ImageIO.getImageWriters(type, "png");
        if (iter.hasNext()) {
            writer = (ImageWriter) iter.next();
        }
        if (writer == null) {
            return;
        }
        IIOImage iioImage = new IIOImage(image, null, null);
        ImageWriteParam param = writer.getDefaultWriteParam();
        ImageOutputStream outputStream = ImageIO.createImageOutputStream(new File(outputPath));
        writer.setOutput(outputStream);
        writer.write(null, iioImage, param);
        outputStream.flush();
        outputStream.close();
        writer.dispose();
    }

    public void paintCanvas(Graphics2D g2d) {
        g2d.clipRect(0, 0, canvasWidth, canvasHeight);
        g2d.setColor(canvasBackgroundColor);
        Rectangle2D rc = new Rectangle2D.Double((double) 0, (double) 0, (double) canvasWidth, (double) canvasHeight);
        g2d.fill(rc);
        GradientPaint pat = new GradientPaint(0f, 0f, Color.WHITE, 100f, 45f, Color.GREEN);
        g2d.setPaint(pat);

    }

    protected void drawAxes(Graphics2D g2, String title, String xLabel, String yLabel, int maxYScalLen) {
        g2.setColor(axesColor.darker());
        Line2D.Double zz = new Line2D.Double((double) dataPlottingArea.getX(),
                (double) (dataPlottingArea.getY()), (double) dataPlottingArea.getX(), (double) (dataPlottingArea.getY() + dataPlottingArea.getHeight()));

        g2.draw(zz);
        Font oldFront = g2.getFont();
        g2.setFont(numFont);
        java.awt.FontMetrics fm = g2.getFontMetrics();

        if (yLabel != null && !yLabel.isEmpty()) {
            PlotMargins margins = plotMargins != null ? plotMargins : computePlotMargins(g2, title, xLabel, yLabel, 0, false);
            int strLen = fm.stringWidth(yLabel) + 2;
            int yTitleAnchorX = margins.yTitleAnchorX(dataPlottingArea.x);

            g2.rotate(-90.0 * Math.PI / 180.0);
            g2.drawString(yLabel, -(dataPlottingArea.height + strLen) / 2, yTitleAnchorX);
            g2.rotate(90.0 * Math.PI / 180.0);
        }

        zz = new Line2D.Double((double) dataPlottingArea.getX(),
                (double) (dataPlottingArea.getY() + dataPlottingArea.getHeight()),
                (double) (dataPlottingArea.getX() + dataPlottingArea.getWidth()),
                (double) (dataPlottingArea.getY() + dataPlottingArea.getHeight()));
        g2.draw(zz);

        if (xLabel != null && !xLabel.isEmpty()) {
            PlotMargins margins = plotMargins != null ? plotMargins : computePlotMargins(g2, title, xLabel, yLabel, 0, false);
            int axisBottom = dataPlottingArea.y + dataPlottingArea.height;
            int strLen = fm.stringWidth(xLabel);
            g2.drawString(xLabel, dataPlottingArea.x + dataPlottingArea.width / 2f - strLen / 2f,
                    margins.xLabelBaselineY(axisBottom, fm));
        }

        if (title != null && !title.isEmpty()) {
            drawTitle(g2, title);
        }
        g2.setFont(oldFront);
    }

    protected void drawTitle(Graphics2D g2d, String title) {
        g2d.setColor(axesColor.darker());
        Font oldFront = g2d.getFont();
        if (title != null && !title.isEmpty()) {
            g2d.setFont(titleFont);
            java.awt.FontMetrics fm = g2d.getFontMetrics();
            int strLen = fm.stringWidth(title);
            int axisBottom = dataPlottingArea.y + dataPlottingArea.height;
            int titleBand = plotMargins != null && plotMargins.mainTitleBand > 0
                    ? plotMargins.mainTitleBand : titleLineHeight;
            g2d.drawString(
                    title,
                    dataPlottingArea.x + (float) dataPlottingArea.width / 2 - (float) strLen / 2,
                    axisBottom + dataPlottingOffsetBottom + titleBand / 2f + fm.getAscent() / 2f);
        }

        g2d.setFont(oldFront);
    }

    protected int drawAxesSciScale(Graphics2D g2, CoordinateTransformer transformer, boolean xSci, boolean ySci) {
        g2.setColor(axesColor.darker());
        String str;
        int scaleLen = 3;
        int verticalScale = 10;
        double vMin = transformer.getDataVerticalMin();
        double vMax = transformer.getDataVerticalMax();
        double hMin = transformer.getDataHorizontalMin();
        double hMax = transformer.getDataHorizontalMax();
        double gridLen = (vMax - vMin) / verticalScale;
        Font oldFront = g2.getFont();
        g2.setFont(numFont);
        int maxYScaleLen = 0;
        int str_hei = g2.getFontMetrics().getAscent();
        for (int i = 1; i <= verticalScale; i++) {
            Point2D point1 = transformer.data2ScreenPoint(hMin, vMin + i * gridLen);
            Point2D point2 = new Point2D.Double(point1.getX() + scaleLen, point1.getY());
            Line2D.Double zz = new Line2D.Double(point1, point2);
            g2.draw(zz);
            if (ySci) {
                str = String.format("%.2e", vMin + i * gridLen);
            } else {
                str = String.format("%.2f", vMin + i * gridLen);
            }
            if (maxYScaleLen < str.length()) {
                maxYScaleLen = str.length();
            }
            int str_len = g2.getFontMetrics().stringWidth(str);
            g2.drawString(str, (float) point1.getX() - str_len,
                    (float) (point1.getY() + (double) str_hei / 2));
        }

        int horizontalScale = 10;
        gridLen = (hMax - hMin) / horizontalScale;
        for (int i = 1; i <= horizontalScale; i++) {
            Point2D point1 = transformer.data2ScreenPoint(hMin + i * gridLen, vMin);
            Point2D point2 = new Point2D.Double(point1.getX(), point1.getY() - scaleLen);
            Line2D.Double zz = new Line2D.Double(point1, point2);
            g2.draw(zz);

            if (ySci) {
                str = String.format("%.2e", hMin + i * gridLen);
            } else {
                str = String.format("%.2f", hMin + i * gridLen);
            }
            int str_len = g2.getFontMetrics().stringWidth(str);
            g2.drawString(str, (float) point1.getX() - (float) str_len / 2,
                    (float) (point1.getY() + str_hei));
        }
        g2.setFont(oldFront);
        return maxYScaleLen;
    }

    protected int drawAxesScale(Graphics2D g2, CoordinateTransformer transformer) {
        g2.setColor(axesColor.darker());
        String str;
        int scaleLen = 3;
        int verticalScale = 10;
        double vMin = transformer.getDataVerticalMin();
        double vMax = transformer.getDataVerticalMax();
        double hMin = transformer.getDataHorizontalMin();
        double hMax = transformer.getDataHorizontalMax();
        double gridLen = 0.5;
        if ((vMax - vMin) > 8) {
            gridLen = 1;
        }
        verticalScale = (int) ((vMax - vMin) / gridLen);

        Font oldFront = g2.getFont();
        g2.setFont(numFont);
        int maxYScaleLen = 0;
        int str_hei = g2.getFontMetrics().getAscent();
        DoubleArrayList allLens = new DoubleArrayList();
        for (int i = 1; i <= verticalScale; i++) {
            Point2D point1 = transformer.data2ScreenPoint(hMin, vMin + i * gridLen);
            Point2D point2 = new Point2D.Double(point1.getX() + scaleLen, point1.getY());
            Line2D.Double zz = new Line2D.Double(point1, point2);
            g2.draw(zz);

            str = String.format("%.1f", vMin + i * gridLen);
            if (maxYScaleLen < str.length()) {
                maxYScaleLen = str.length();
            }
            allLens.add(str.length());
            int str_len = g2.getFontMetrics().stringWidth(str);
            g2.drawString(str, (float) point1.getX() - (float) (str_len * 6) / 5,
                    (float) (point1.getY() + (double) str_hei / 2));
        }

        int horizontalScale = 10;
        gridLen = 0.5;
        if ((hMax - hMin) > 8) {
            gridLen = 1;
        }
        horizontalScale = (int) ((hMax - hMin) / gridLen);
        for (int i = 1; i <= horizontalScale; i++) {
            Point2D point1 = transformer.data2ScreenPoint(hMin + i * gridLen, vMin);
            Point2D point2 = new Point2D.Double(point1.getX(), point1.getY() - scaleLen);
            Line2D.Double zz = new Line2D.Double(point1, point2);
            g2.draw(zz);

            str = String.format("%.1f", vMin + i * gridLen);
            int str_len = g2.getFontMetrics().stringWidth(str);
            g2.drawString(str, (float) point1.getX() - (float) (str_len * 1) / 2,
                    (float) (point1.getY() + str_hei));
        }
        g2.setFont(oldFront);
        allLens.quickSort();
        return (int) Descriptive.median(allLens);
    }

    public static class CoordinateTransformer {
        protected int screenHorizontalMin, screenVerticalMin, screenHorizontalMax, screenVerticalMax;
        protected double dataHorizontalMin, dataVerticalMin, dataHorizontalMax, dataVerticalMax;
        double horizontalResolution, verticalResolution;

        public double getDataHorizontalMax() {
            return dataHorizontalMax;
        }

        public void setDataHorizontalMax(double dataHorizontalMax) {
            this.dataHorizontalMax = dataHorizontalMax;
        }

        public double getDataHorizontalMin() {
            return dataHorizontalMin;
        }

        public void setDataHorizontalMin(double dataHorizontalMin) {
            this.dataHorizontalMin = dataHorizontalMin;
        }

        public double getDataVerticalMax() {
            return dataVerticalMax;
        }

        public void setDataVerticalMax(double dataVerticalMax) {
            this.dataVerticalMax = dataVerticalMax;
        }

        public double getDataVerticalMin() {
            return dataVerticalMin;
        }

        public void setDataVerticalMin(double dataVerticalMin) {
            this.dataVerticalMin = dataVerticalMin;
        }

        public double getHorizontalResolution() {
            return horizontalResolution;
        }

        public void setHorizontalResolution(double horizontalResolution) {
            this.horizontalResolution = horizontalResolution;
        }

        public int getScreenHorizontalMax() {
            return screenHorizontalMax;
        }

        public void setScreenHorizontalMax(int screenHorizontalMax) {
            this.screenHorizontalMax = screenHorizontalMax;
        }

        public int getScreenHorizontalMin() {
            return screenHorizontalMin;
        }

        public void setScreenHorizontalMin(int screenHorizontalMin) {
            this.screenHorizontalMin = screenHorizontalMin;
        }

        public int getScreenVerticalMax() {
            return screenVerticalMax;
        }

        public void setScreenVerticalMax(int screenVerticalMax) {
            this.screenVerticalMax = screenVerticalMax;
        }

        public int getScreenVerticalMin() {
            return screenVerticalMin;
        }

        public void setScreenVerticalMin(int screenVerticalMin) {
            this.screenVerticalMin = screenVerticalMin;
        }

        public double getVerticalResolution() {
            return verticalResolution;
        }

        public void setVerticalResolution(double verticalResolution) {
            this.verticalResolution = verticalResolution;
        }

        public void setupBasicScope(int screenHorizontalMin, int screenHorizontalMax, int screenVerticalMin, int screenVerticalMax,
                                    double dataHorizontalMin, double dataHorizontalMax, double dataVerticalMin, double dataVerticalMax) {
            this.screenHorizontalMin = screenHorizontalMin;
            this.screenHorizontalMax = screenHorizontalMax;
            this.screenVerticalMin = screenVerticalMin;
            this.screenVerticalMax = screenVerticalMax;
            this.dataHorizontalMin = dataHorizontalMin;
            this.dataHorizontalMax = dataHorizontalMax;
            this.dataVerticalMin = dataVerticalMin;
            this.dataVerticalMax = dataVerticalMax;
            this.horizontalResolution = (dataHorizontalMax - dataHorizontalMin) / (screenHorizontalMax - screenHorizontalMin);
            this.verticalResolution = (dataVerticalMax - dataVerticalMin) / (screenVerticalMax - screenVerticalMin);
        }

        public double[] data2Screen(double xa, double ya) {
            double[] myout = new double[2];
            myout[0] = ((xa - dataHorizontalMin) / horizontalResolution + screenHorizontalMin);
            myout[1] = (screenVerticalMax - (ya - dataVerticalMin) / verticalResolution);
            return myout;
        }

        public Point data2ScreenPoint(double xa, double ya) {
            Point myout = new Point();
            myout.setLocation(((xa - dataHorizontalMin) / horizontalResolution + screenHorizontalMin),
                    (screenVerticalMax - (ya - dataVerticalMin) / verticalResolution));
            return myout;
        }

        public void data2ScreenPoint(Point myout, double xa, double ya) {
            myout.setLocation(((xa - dataHorizontalMin) / horizontalResolution + screenHorizontalMin),
                    (screenVerticalMax - (ya - dataVerticalMin) / verticalResolution));
        }

        public double[] screen2Data(int x6, int y6) {
            double[] myout = new double[2];
            myout[0] = (x6 - screenHorizontalMin) * horizontalResolution + dataHorizontalMin;
            myout[1] = (screenVerticalMax - y6) * verticalResolution + dataVerticalMin;
            return myout;
        }

        public double horizontalSegmentData2Screen(double len) {
            return len / horizontalResolution;
        }

        public double verticalSegmentData2Screen(double len) {
            return len / verticalResolution;
        }
    }
}
