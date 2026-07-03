package edu.sysu.pmglab.plot;

import cern.colt.list.DoubleArrayList;
import cern.jet.random.Uniform;
import cern.jet.random.engine.MersenneTwister;
import cern.jet.stat.Descriptive;
import com.itextpdf.awt.PdfGraphics2D;
import com.itextpdf.text.Document;
import com.itextpdf.text.pdf.PdfContentByte;
import com.itextpdf.text.pdf.PdfTemplate;
import com.itextpdf.text.pdf.PdfWriter;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.container.list.DoubleDList;
import umontreal.iro.lecuyer.probdist.BetaDist;

import java.awt.*;
import java.awt.geom.Ellipse2D;
import java.awt.geom.Line2D;
import java.awt.geom.Point2D;
import java.awt.geom.Rectangle2D;
import java.awt.image.BufferedImage;
import java.io.FileOutputStream;
import java.nio.file.Files;
import java.nio.file.Paths;


public class PValuePainter extends BasicPainter {

    private static final String QQ_X_LABEL = "Expected [-log10(P)]";
    private static final String QQ_Y_LABEL = "Observed [-log10(P)]";

    public PValuePainter(int width, int height) {
        super(width, height);
    }

    /** Reserve space for QQ axis titles and tick labels (uses {@link PlotMargins}, does not affect ScatterPlotter). */
    private void prepareQQPlotMargins(Graphics2D g2, String title, double hMin, double hMax,
                                      double vMin, double vMax) throws Exception {
        applyResponsiveFonts();
        boolean hasTitle = title != null && !title.isEmpty();
        double vGridLen = qqGridLen(vMax - vMin);
        double hGridLen = qqGridLen(hMax - hMin);
        int vTickCount = Math.max(1, (int) ((vMax - vMin) / vGridLen));
        int hTickCount = Math.max(1, (int) ((hMax - hMin) / hGridLen));

        Font oldFont = g2.getFont();
        g2.setFont(numFont);
        int yTickMaxWidth = measureQQTickLabelMaxWidth(g2, vMin, vGridLen, vTickCount);
        int xTickMaxWidth = measureQQTickLabelMaxWidth(g2, hMin, hGridLen, hTickCount);
        g2.setFont(oldFont);

        applyPlotMargins(computePlotMargins(g2, title, QQ_X_LABEL, QQ_Y_LABEL,
                yTickMaxWidth, xTickMaxWidth, hasTitle));
        calculateDataPlottingArea(hasTitle);
    }

    private static double qqGridLen(double span) {
        return span > 8 ? 1 : 0.5;
    }

    private static int measureQQTickLabelMaxWidth(Graphics2D g2, double min, double gridLen, int tickCount) {
        int maxWidth = 0;
        for (int i = 1; i <= tickCount; i++) {
            String str = String.format("%.1f", min + i * gridLen);
            maxWidth = Math.max(maxWidth, g2.getFontMetrics().stringWidth(str));
        }
        return maxWidth;
    }

    /** QQ plot axis ticks; respects {@link #plotMargins} for label placement. */
    private int drawQQPlotAxesScale(Graphics2D g2, CoordinateTransformer transformer) {
        g2.setColor(axesColor.darker());
        double vMin = transformer.getDataVerticalMin();
        double vMax = transformer.getDataVerticalMax();
        double hMin = transformer.getDataHorizontalMin();
        double hMax = transformer.getDataHorizontalMax();
        double vGridLen = qqGridLen(vMax - vMin);
        double hGridLen = qqGridLen(hMax - hMin);
        int verticalScale = Math.max(1, (int) ((vMax - vMin) / vGridLen));
        int horizontalScale = Math.max(1, (int) ((hMax - hMin) / hGridLen));

        int scaleLen = tickLength();
        int labelGap = tickLabelToAxisGap();
        Font oldFront = g2.getFont();
        g2.setFont(numFont);
        int maxYScaleLen = 0;
        int strHei = g2.getFontMetrics().getAscent();
        DoubleArrayList allLens = new DoubleArrayList();

        for (int i = 1; i <= verticalScale; i++) {
            Point2D point1 = transformer.data2ScreenPoint(hMin, vMin + i * vGridLen);
            g2.draw(new Line2D.Double(point1, new Point2D.Double(point1.getX() + scaleLen, point1.getY())));
            String str = String.format("%.1f", vMin + i * vGridLen);
            maxYScaleLen = Math.max(maxYScaleLen, str.length());
            allLens.add(str.length());
            int strLen = g2.getFontMetrics().stringWidth(str);
            g2.drawString(str, (float) point1.getX() - strLen - labelGap,
                    (float) (point1.getY() + (double) strHei / 2));
        }

        PlotMargins margins = plotMargins;
        for (int i = 1; i <= horizontalScale; i++) {
            Point2D point1 = transformer.data2ScreenPoint(hMin + i * hGridLen, vMin);
            g2.draw(new Line2D.Double(point1, new Point2D.Double(point1.getX(), point1.getY() - scaleLen)));
            String str = String.format("%.1f", hMin + i * hGridLen);
            int strLen = g2.getFontMetrics().stringWidth(str);
            float labelX = margins != null
                    ? margins.xTickLabelX(i, horizontalScale, point1.getX(), strLen, canvasWidth, dataPlottingOffsetRight)
                    : (float) point1.getX() - strLen / 2f;
            g2.drawString(str, labelX, (float) (point1.getY() + strHei));
        }

        g2.setFont(oldFront);
        allLens.quickSort();
        return allLens.isEmpty() ? maxYScaleLen : (int) Descriptive.median(allLens);
    }


    public void drawMultipleQQPlot(final DList<DoubleDList> valueLists, DList<String> legends,
                                   String title, String outputPath, double pValueTolerationLevel) throws Exception {
        if (valueLists == null || valueLists.isEmpty()) {
            System.err.println("Null p-value list");
            return;
        }

        for (int i = valueLists.size() - 1; i >= 0; i--) {
            if (valueLists.get(i) == null || valueLists.get(i).isEmpty()) {
                System.err.println("Null p-value list");
                valueLists.remove(i);
                if (legends != null && i < legends.size()) {
                    legends.remove(i);
                }
            }
        }

        if (valueLists.isEmpty()) {
            System.err.println("Null p-value list");
            return;
        }

        int listNum = valueLists.size();
        int dataSize = valueLists.get(0).size();
        calculateDataPlottingArea(title != null && !title.isEmpty());
        //max and min value in vertical
        double vMax = (valueLists.get(0).get(0));
        double vMin = vMax;
        double hMin = 0;
        double hMax = (1.0 / dataSize);

        int maxDataPointSize = dataSize;
        for (int i = 0; i < listNum; i++) {
            DoubleDList tmpValueList = valueLists.get(i);
            tmpValueList.sort();
            dataSize = tmpValueList.size();
            for (int j = 0; j < dataSize; j++) {
                if (vMax > tmpValueList.get(j)) {
                    vMax = tmpValueList.get(j);
                } else if (vMin < tmpValueList.get(j)) {
                    //vMin = tmpValueList.getQuick(j);
                }
            }
            if (hMax > (1.0 / (dataSize + 1))) {
                hMax = (1.0 / (dataSize + 1));
            }
            if (maxDataPointSize < dataSize) {
                maxDataPointSize = dataSize;
            }
        }

        vMin = 1;
        //convert them into the data to be used
        vMin = -Math.log10(vMin);
        vMax = -Math.log10(vMax);
        hMax = -Math.log10(hMax);

        //sometimes the p values are too large
        if (vMax > -Math.log10(pValueTolerationLevel)) {
            vMax = -Math.log10(pValueTolerationLevel);
        }
        hMax = Math.ceil(hMax);
        vMax = Math.ceil(vMax);

        BufferedImage image = new BufferedImage(canvasWidth, canvasHeight, BufferedImage.TYPE_INT_RGB);
        Graphics2D g2d = image.createGraphics();

        g2d.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
        paintCanvas(g2d);

        CoordinateTransformer transformer = new CoordinateTransformer();
        transformer.setupBasicScope(dataPlottingArea.x, dataPlottingArea.x + dataPlottingArea.width,
                dataPlottingArea.y, dataPlottingArea.y + dataPlottingArea.height, hMin, hMax, vMin, vMax);
        int maxYScalLen = drawAxesScale(g2d, transformer);


        drawAxes(g2d, title, "Expected [-log10(P)]", "Observed [-log10(P)]", maxYScalLen);
        //draw the standard line
        Point point1 = transformer.data2ScreenPoint(0, 0);
        Point point2 = transformer.data2ScreenPoint(Math.min(hMax, vMax), Math.min(hMax, vMax));

        Line2D.Double zz = new Line2D.Double(point1, point2);
        Stroke oldStroke = g2d.getStroke();
        Color oldColor = g2d.getColor();
        g2d.setColor(Color.GREEN);
        g2d.setStroke(new BasicStroke(2f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        g2d.draw(zz);

        int rectangleSize = 2;
        int harlfRectangleSize = rectangleSize / 2;
        int triangleLen = 4;

        double maxDiff = 0.05;
        Color[] colors = {Color.BLUE, Color.RED, Color.ORANGE, Color.MAGENTA, Color.BLACK, Color.PINK, Color.CYAN};

        //Color[] colors = {new Color(00, 00, 0xff), new Color(0xff, 00, 00), new Color(00, 0x88, 0xff),    new Color(0xff, 0x88, 00), new Color(0x88, 00, 0xff), new Color(00, 00, 00)};
        int strHei = g2d.getFontMetrics().getHeight();
        double vRectangleSize = 6;
        double hRectangleSize = 6;
        double tmpDouble1;
        double tmpDouble2;
        g2d.setStroke(oldStroke);

        Font oldFront = g2d.getFont();
        g2d.setFont(numFont);
        int maxLegentWidth = g2d.getFontMetrics().stringWidth(legends.get(listNum - 1));
        for (int i = listNum - 2; i >= 0; i--) {
            int strLen = g2d.getFontMetrics().stringWidth(legends.get(i));
            if (maxLegentWidth < strLen) {
                maxLegentWidth = strLen;
            }
        }

        double x, fmin, fmax;
        BetaDist betaDist;

        Point minP1 = new Point(), minP2 = new Point();
        Point maxP1 = new Point(), maxP2 = new Point();

        betaDist = new BetaDist(1, maxDataPointSize);
        x = betaDist.inverseF(0.5);

        x = -Math.log10(x);
        fmin = betaDist.inverseF(.025);
        fmin = -Math.log10(fmin);
        transformer.data2ScreenPoint(minP1, x, fmin);

        fmax = betaDist.inverseF(.975);
        fmax = -Math.log10(fmax);
        transformer.data2ScreenPoint(maxP1, x, fmax);

        g2d.setColor(Color.BLACK);
        float[] dashes = {3.f};
        g2d.setStroke(new BasicStroke(0.5f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 10, dashes, 0));
        // maxDataPointSize
        for (int k = 2; k <= maxDataPointSize; ) {
            betaDist = new BetaDist(k, maxDataPointSize + 1 - k);
            x = betaDist.inverseF(0.5);
            x = -Math.log10(x);
            fmin = betaDist.inverseF(.025);
            fmin = -Math.log10(fmin);

            transformer.data2ScreenPoint(minP2, x, fmin);
            g2d.drawLine(minP1.x, minP1.y, minP2.x, minP2.y);
            minP1.x = minP2.x;
            minP1.y = minP2.y;
            fmax = betaDist.inverseF(.975);
            fmax = -Math.log10(fmax);

            transformer.data2ScreenPoint(maxP2, x, fmax);
            g2d.drawLine(maxP1.x, maxP1.y, maxP2.x, maxP2.y);

            maxP1.x = maxP2.x;
            maxP1.y = maxP2.y;
            if (k <= 2000) {
                k++;
            } else {
                k += k;
            }
        }

        g2d.setStroke(oldStroke);
        for (int i = listNum - 1; i >= 0; i--) {
            DoubleDList tmpValueList = valueLists.get(i);
            dataSize = tmpValueList.size();
            g2d.setColor(colors[i % colors.length]);
            int dataSizeMore = dataSize + 1;
            for (int j = 0; j < dataSize; j++) {
                tmpDouble1 = -Math.log10((double) (j + 1) / (dataSizeMore));
                tmpDouble2 = -Math.log10(tmpValueList.get(j));
                if (Double.isNaN(tmpDouble2)) {
                    tmpDouble2 = 0;
                }
                if (tmpDouble2 <= vMax) {
                    transformer.data2ScreenPoint(point1, tmpDouble1, tmpDouble2);
                    g2d.drawRect(point1.x - harlfRectangleSize, point1.y - harlfRectangleSize, rectangleSize, rectangleSize);
                    //Rectangle2D.Double f = new Rectangle2D.Double(point1.getX() - rectangleSize / 2,  point1.getY() - rectangleSize / 2, rectangleSize, rectangleSize);
                    // g2d.draw(f);
                } else {
                    tmpDouble2 = vMax;
                    transformer.data2ScreenPoint(point1, tmpDouble1, tmpDouble2);
                    x = point1.getX();
                    double y = point1.getY();
                    plotTriangle(g2d, (int) x, (int) y, triangleLen);
                }
            }
            //plot legends

            if (legends.get(i) != null && !legends.get(i).trim().isEmpty()) {
                g2d.setStroke(new BasicStroke(1.5f));
                double xOffset = dataPlottingArea.getWidth() * 1 / 20;
                double yOffset = dataPlottingArea.getHeight() * 1 / 20;
                g2d.drawString(legends.get(i), (float) (dataPlottingArea.x + xOffset), (float) (dataPlottingArea.getY() + yOffset) + strHei * i);
                Rectangle2D.Double f = new Rectangle2D.Double(dataPlottingArea.x + xOffset + maxLegentWidth + hRectangleSize, dataPlottingArea.getY() + yOffset + strHei * i - vRectangleSize, hRectangleSize, vRectangleSize);

                g2d.fill(f);
                g2d.draw(f);
                g2d.setStroke(oldStroke);
            }

        }
        g2d.setFont(oldFront);
        g2d.setColor(oldColor);

        g2d.dispose();
        //outputJPEGFile(image, outputPath);
        outputPNGFile(image, outputPath);

    }



    public void drawMultipleQQPlotPDF1(final DList<DoubleDList> valueLists, DList<String> legends,
                                       String title, String outputPath, double pValueTolerationLevel) throws Exception {
        if (valueLists == null || valueLists.isEmpty()) {
            System.err.println("Null p-value list");
            return;
        }

        for (int i = valueLists.size() - 1; i >= 0; i--) {
            if (valueLists.get(i) == null || valueLists.get(i).isEmpty()) {
                System.err.println("Null p-value list");
                valueLists.remove(i);
                if (legends != null && i < legends.size()) {
                    legends.remove(i);
                }
            }
        }

        if (valueLists.isEmpty()) {
            System.err.println("Null p-value list");
            return;
        }

        int listNum = valueLists.size();
        int dataSize = valueLists.get(0).size();
        boolean hasTitle = title != null && title.length() > 0;

        // 先计算数据范围，用于估算Y轴刻度文字的最大宽度
        double vMax = (valueLists.get(0).get(0));
        double vMin = vMax;
        double hMin = 0;
        double hMax = (1.0 / dataSize);

        int maxDataPointSize = dataSize;
        for (int i = 0; i < listNum; i++) {
            DoubleDList tmpValueList = valueLists.get(i);
            tmpValueList.sort();
            dataSize = tmpValueList.size();
            for (int j = 0; j < dataSize; j++) {
                if (vMax > tmpValueList.get(j)) {
                    vMax = tmpValueList.get(j);
                } else if (vMin < tmpValueList.get(j)) {
                    //vMin = tmpValueList.getQuick(j);
                }
            }
            if (hMax > (1.0 / (dataSize + 1))) {
                hMax = (1.0 / (dataSize + 1));
            }
            if (maxDataPointSize < dataSize) {
                maxDataPointSize = dataSize;
            }
        }

        vMin = 1;
        //convert them into the data to be used
        vMin = -Math.log10(vMin);
        vMax = -Math.log10(vMax);
        hMax = -Math.log10(hMax);

        //sometimes the p values are too large
        if (vMax > -Math.log10(pValueTolerationLevel)) {
            vMax = -Math.log10(pValueTolerationLevel);
        }
        hMax = Math.ceil(hMax);
        vMax = Math.ceil(vMax);


        Document document = new Document(new com.itextpdf.text.Rectangle(this.canvasWidth, this.canvasHeight));
        PdfWriter writer = PdfWriter.getInstance(document, new FileOutputStream(outputPath));
        document.open();

        PdfContentByte canvas = writer.getDirectContent();
        PdfTemplate template = canvas.createTemplate(this.canvasWidth, this.canvasHeight);

        Graphics2D g2d = new PdfGraphics2D(template, this.canvasWidth, this.canvasHeight);
        g2d.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
        paintCanvas(g2d);

        // 先计算初始绘图区域
        calculateDataPlottingArea(hasTitle);

        // 估算 Y 轴刻度文字的最大长度（不真正绘制，只根据 vMin / vMax 计算）
        int estMaxYScalLen = estimateMaxYScaleLen(vMin, vMax);

        // 计算Y轴标签文字的实际宽度和高度，确保有足够的左边距
        FontMetrics fontMetrics = g2d.getFontMetrics(numFont);
        String yLabel = "Observed [-log10(P)]";
        int yLabelWidth = fontMetrics.stringWidth(yLabel);  // 标签宽度（旋转后变成高度）
        int yLabelHeight = fontMetrics.getHeight();  // 标签高度（旋转后变成宽度）

        // 计算Y轴刻度文字的实际宽度（模拟 drawAxes 中的计算）
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < estMaxYScalLen; i++) {
            sb.append('0');
        }
        int strYScalLen = fontMetrics.stringWidth(sb.toString());

        // 计算需要的左边距：精确模拟 drawAxes 中的计算
        // drawAxes 中标签位置是：dataPlottingArea.x - strYScalLen * 18 / 20 - 5
        // 标签的宽度（旋转后）是 yLabelHeight，所以标签最左边是：dataPlottingArea.x - strYScalLen * 18 / 20 - 5 - yLabelHeight
        // 为了确保标签不超出左边界，需要的左边距是：strYScalLen * 18 / 20 + 5 + yLabelHeight + 最小缓冲
        // 使用更紧凑的计算：精确计算偏移量，最小缓冲值（2像素）
        int requiredLeftMargin = (int)(strYScalLen * 10 / 20.0) +  yLabelHeight + 2;

        // 如果当前左边距不够，增加 dataPlottingOffsetLeft 并重新计算绘图区域
        int originalOffsetLeft = dataPlottingOffsetLeft;
        if (dataPlottingOffsetLeft < requiredLeftMargin) {
            dataPlottingOffsetLeft = requiredLeftMargin;
            calculateDataPlottingArea(hasTitle);
        }

        // 使用最终绘图区域创建真正的 transformer，并绘制刻度和坐标轴
        CoordinateTransformer transformer = new CoordinateTransformer();
        transformer.setupBasicScope(dataPlottingArea.x, dataPlottingArea.x + dataPlottingArea.width,
                dataPlottingArea.y, dataPlottingArea.y + dataPlottingArea.height, hMin, hMax, vMin, vMax);

        int maxYScalLen = drawAxesScale(g2d, transformer);
        drawAxes(g2d, title, "Expected [-log10(P)]", yLabel, maxYScalLen);

        // 恢复原始左边距（不影响后续绘图）
        if (dataPlottingOffsetLeft != originalOffsetLeft) {
            dataPlottingOffsetLeft = originalOffsetLeft;
        }
        //draw the standard line
        Point point1 = transformer.data2ScreenPoint(0, 0);
        Point point2 = transformer.data2ScreenPoint(Math.min(hMax, vMax), Math.min(hMax, vMax));

        Line2D.Double zz = new Line2D.Double(point1, point2);
        Stroke oldStroke = g2d.getStroke();
        Color oldColor = g2d.getColor();
        g2d.setColor(Color.GREEN);
        g2d.setStroke(new BasicStroke(2f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        g2d.draw(zz);

        int rectangleSize = 6;
        if (valueLists.size() > 2) {
            rectangleSize = 4;
        }
        int harlfRectangleSize = rectangleSize / 2;
        int triangleLen = 6;

        double maxDiff = 0.05;
        Color[] colors = {Color.BLUE, Color.RED, Color.ORANGE, Color.MAGENTA, Color.BLACK, Color.PINK, Color.CYAN};

        //Color[] colors = {new Color(00, 00, 0xff), new Color(0xff, 00, 00), new Color(00, 0x88, 0xff),    new Color(0xff, 0x88, 00), new Color(0x88, 00, 0xff), new Color(00, 00, 00)};
        int strHei = g2d.getFontMetrics().getHeight();
        double vRectangleSize = 6;
        double hRectangleSize = 6;
        double tmpDouble1;
        double tmpDouble2;
        g2d.setStroke(oldStroke);

        Font oldFront = g2d.getFont();
        g2d.setFont(numFont);
        int maxLegentWidth = g2d.getFontMetrics().stringWidth(legends.get(listNum - 1));
        for (int i = listNum - 2; i >= 0; i--) {
            int strLen = g2d.getFontMetrics().stringWidth(legends.get(i));
            if (maxLegentWidth < strLen) {
                maxLegentWidth = strLen;
            }
        }

        double x, fmin, fmax;
        BetaDist betaDist = new BetaDist(1, maxDataPointSize);

        Point minP1 = new Point(), minP2 = new Point();
        Point maxP1 = new Point(), maxP2 = new Point();

        x = betaDist.inverseF(0.5);

        x = -Math.log10(x);
        fmin = betaDist.inverseF(.025);
        fmin = -Math.log10(fmin);
        transformer.data2ScreenPoint(minP1, x, fmin);

        fmax = betaDist.inverseF(.975);
        fmax = -Math.log10(fmax);
        transformer.data2ScreenPoint(maxP1, x, fmax);

        g2d.setColor(Color.BLACK);
        float[] dashes = {3.f};
        g2d.setStroke(new BasicStroke(0.5f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 10, dashes, 0));

        int[] xPoints = new int[4];
        int[] yPoints = new int[4];

        for (int k = 2; k <= maxDataPointSize; ) {
            betaDist = new BetaDist(k, maxDataPointSize + 1 - k);
            x = betaDist.inverseF(0.5);
            x = -Math.log10(x);
            fmin = betaDist.inverseF(.025);
            fmin = -Math.log10(fmin);

            transformer.data2ScreenPoint(minP2, x, fmin);
            g2d.drawLine(minP1.x, minP1.y, minP2.x, minP2.y);
            xPoints[0] = maxP1.x;
            yPoints[0] = maxP1.y;

            xPoints[1] = maxP2.x;
            yPoints[1] = maxP2.y;

            minP1.x = minP2.x;
            minP1.y = minP2.y;
            fmax = betaDist.inverseF(.975);
            fmax = -Math.log10(fmax);

            transformer.data2ScreenPoint(maxP2, x, fmax);
            g2d.drawLine(maxP1.x, maxP1.y, maxP2.x, maxP2.y);

            xPoints[2] = maxP1.x;
            yPoints[2] = maxP1.y;

            xPoints[3] = maxP2.x;
            yPoints[3] = maxP2.y;
            //g2d.fillPolygon(xPoints, yPoints, 4);

            maxP1.x = maxP2.x;
            maxP1.y = maxP2.y;
            if (k <= 2000) {
                k++;
            } else {
                k += k;
            }
        }

        g2d.setStroke(oldStroke);

        for (int i = listNum - 1; i >= 0; i--) {
            DoubleDList tmpValueList = valueLists.get(i);
            dataSize = tmpValueList.size();
            g2d.setColor(colors[i % colors.length]);
            int dataSizeMore = dataSize + 1;
            for (int j = 0; j < dataSize; j++) {
                tmpDouble1 = -Math.log10((double) (j + 1) / (dataSizeMore));
                tmpDouble2 = -Math.log10(tmpValueList.get(j));
                if (Double.isNaN(tmpDouble2)) {
                    tmpDouble2 = 0;
                }
                if (tmpDouble2 <= vMax) {
                    transformer.data2ScreenPoint(point1, tmpDouble1, tmpDouble2);
                    //g2d.drawRect(point1.x - harlfRectangleSize, point1.y - harlfRectangleSize, rectangleSize, rectangleSize);
                    // g2d.fillRect(point1.x - harlfRectangleSize, point1.y - harlfRectangleSize, rectangleSize, rectangleSize);
                    Shape circle = new Ellipse2D.Double(point1.x - harlfRectangleSize, point1.y - harlfRectangleSize, rectangleSize, rectangleSize);
                    g2d.fill(circle);

                    //Rectangle2D.Double f = new Rectangle2D.Double(point1.getX() - rectangleSize / 2,  point1.getY() - rectangleSize / 2, rectangleSize, rectangleSize);
                    // g2d.draw(f);
                } else {
                    tmpDouble2 = vMax;
                    transformer.data2ScreenPoint(point1, tmpDouble1, tmpDouble2);
                    x = point1.getX();
                    double y = point1.getY();
                    plotTriangle(g2d, (int) x, (int) y, triangleLen);
                }
            }
            //plot legends

            oldStroke = g2d.getStroke();

            //g2d.setStroke(new BasicStroke(0.5f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 10, dashes, 0));

            if (legends.get(i) != null && legends.get(i).trim().length() > 0) {
                g2d.setStroke(new BasicStroke(1.5f));
                double xOffset = dataPlottingArea.getWidth() * 1 / 20;
                double yOffset = dataPlottingArea.getHeight() * 1 / 20;
                g2d.drawString(legends.get(i), (float) (dataPlottingArea.x + xOffset), (float) (dataPlottingArea.getY() + yOffset) + strHei * i);
                //Rectangle2D.Double f = new Rectangle2D.Double(dataPlottingArea.x + xOffset + maxLegentWidth + hRectangleSize, dataPlottingArea.getY() + yOffset + strHei * i - vRectangleSize, hRectangleSize, vRectangleSize);
                Shape circle = new Ellipse2D.Double(dataPlottingArea.x + xOffset + maxLegentWidth + hRectangleSize, dataPlottingArea.getY() + yOffset + strHei * i - vRectangleSize, hRectangleSize, vRectangleSize);


                g2d.fill(circle);
                //g2d.draw(f);
                g2d.setStroke(oldStroke);
            }


        }
        g2d.setFont(oldFront);
        g2d.setColor(oldColor);

        g2d.dispose();
        canvas.addTemplate(template, 0, 0);
        document.newPage();
        document.close();

    }
    /**
     * 粗略估算 Y 轴刻度文字的最大长度（字符个数），用于预留左边距。
     * 逻辑与 BasicPainter.drawAxesScale 中的刻度间隔保持一致（gridLen = 0.5）。
     */
    private int estimateMaxYScaleLen(double vMin, double vMax) {
        double gridLen = 0.5;
        int verticalScale = (int) ((vMax - vMin) / gridLen);
        int maxLen = 0;
        for (int i = 1; i <= verticalScale; i++) {
            String str = String.format("%.2f", vMin + i * gridLen);
            if (str.length() > maxLen) {
                maxLen = str.length();
            }
        }
        // 至少保留 4 个字符宽度，避免 vMin/vMax 范围太小时返回 0
        return Math.max(maxLen, 4);

    }

    public void drawMultipleQQPlotPDF(final DList<DoubleArrayList> valueLists, DList<String> legends,
                                      String title, String outputPath, double pValueTolerationLevel) throws Exception {
        if (valueLists == null || valueLists.isEmpty()) {
            System.err.println("Null p-value list");
            return;
        }

        for (int i = valueLists.size() - 1; i >= 0; i--) {
            if (valueLists.get(i) == null || valueLists.get(i).isEmpty()) {
                System.err.println("Null p-value list");
                valueLists.remove(i);
                if (legends != null && i < legends.size()) {
                    legends.remove(i);
                }
            }
        }

        if (valueLists.isEmpty()) {
            System.err.println("Null p-value list");
            return;
        }

        int listNum = valueLists.size();
        int dataSize = valueLists.get(0).size();
        //max and min value in vertical
        double vMax = (valueLists.get(0).getQuick(0));
        double vMin = vMax;
        double hMin = 0;
        double hMax = (1.0 / dataSize);

        int maxDataPointSize = dataSize;
        for (int i = 0; i < listNum; i++) {
            DoubleArrayList tmpValueList = valueLists.get(i);
            tmpValueList.quickSort();
            dataSize = tmpValueList.size();
            for (int j = 0; j < dataSize; j++) {
                if (vMax > tmpValueList.getQuick(j)) {
                    vMax = tmpValueList.getQuick(j);
                } else if (vMin < tmpValueList.getQuick(j)) {
                    //vMin = tmpValueList.getQuick(j);
                }
            }
            if (hMax > (1.0 / (dataSize + 1))) {
                hMax = (1.0 / (dataSize + 1));
            }
            if (maxDataPointSize < dataSize) {
                maxDataPointSize = dataSize;
            }
        }

        vMin = 1;
        //convert them into the data to be used
        vMin = -Math.log10(vMin);
        vMax = -Math.log10(vMax);
        hMax = -Math.log10(hMax);

        //sometimes the p values are too large
        if (vMax > -Math.log10(pValueTolerationLevel)) {
            vMax = -Math.log10(pValueTolerationLevel);
        }
        hMax = Math.ceil(hMax);
        vMax = Math.ceil(vMax);


        Document document = new Document(new com.itextpdf.text.Rectangle(this.canvasWidth, this.canvasHeight));
        PdfWriter writer = PdfWriter.getInstance(document, Files.newOutputStream(Paths.get(outputPath)));
        document.open();

        PdfContentByte canvas = writer.getDirectContent();
        PdfTemplate template = canvas.createTemplate(this.canvasWidth, this.canvasHeight);

        Graphics2D g2d = new PdfGraphics2D(template, this.canvasWidth, this.canvasHeight);
        g2d.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
        paintCanvas(g2d);

        prepareQQPlotMargins(g2d, title, hMin, hMax, vMin, vMax);

        CoordinateTransformer transformer = new CoordinateTransformer();
        transformer.setupBasicScope(dataPlottingArea.x, dataPlottingArea.x + dataPlottingArea.width,
                dataPlottingArea.y, dataPlottingArea.y + dataPlottingArea.height, hMin, hMax, vMin, vMax);
        int maxYScalLen = drawQQPlotAxesScale(g2d, transformer);

        drawAxes(g2d, title, QQ_X_LABEL, QQ_Y_LABEL, maxYScalLen);
        //draw the standard line
        Point point1 = transformer.data2ScreenPoint(0, 0);
        Point point2 = transformer.data2ScreenPoint(Math.min(hMax, vMax), Math.min(hMax, vMax));

        Line2D.Double zz = new Line2D.Double(point1, point2);
        Stroke oldStroke = g2d.getStroke();
        Color oldColor = g2d.getColor();
        g2d.setColor(Color.GREEN);
        g2d.setStroke(new BasicStroke(2f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        g2d.draw(zz);

        int rectangleSize = 6;
        if (valueLists.size() > 2) {
            rectangleSize = 4;
        }
        int harlfRectangleSize = rectangleSize / 2;
        int triangleLen = 6;

        double maxDiff = 0.05;
        Color[] colors = {Color.BLUE, Color.RED, Color.ORANGE, Color.MAGENTA, Color.BLACK, Color.PINK, Color.CYAN};

        //Color[] colors = {new Color(00, 00, 0xff), new Color(0xff, 00, 00), new Color(00, 0x88, 0xff),    new Color(0xff, 0x88, 00), new Color(0x88, 00, 0xff), new Color(00, 00, 00)};
        int strHei = g2d.getFontMetrics().getHeight();
        double vRectangleSize = 6;
        double hRectangleSize = 6;
        double tmpDouble1;
        double tmpDouble2;
        g2d.setStroke(oldStroke);

        Font oldFront = g2d.getFont();
        g2d.setFont(numFont);
        int maxLegentWidth = g2d.getFontMetrics().stringWidth(legends.get(listNum - 1));
        for (int i = listNum - 2; i >= 0; i--) {
            int strLen = g2d.getFontMetrics().stringWidth(legends.get(i));
            if (maxLegentWidth < strLen) {
                maxLegentWidth = strLen;
            }
        }

        double x, fmin, fmax;
        BetaDist betaDist = new BetaDist(1, maxDataPointSize);

        Point minP1 = new Point(), minP2 = new Point();
        Point maxP1 = new Point(), maxP2 = new Point();

        x = betaDist.inverseF(0.5);

        x = -Math.log10(x);
        fmin = betaDist.inverseF(.025);
        fmin = -Math.log10(fmin);
        transformer.data2ScreenPoint(minP1, x, fmin);

        fmax = betaDist.inverseF(.975);
        fmax = -Math.log10(fmax);
        transformer.data2ScreenPoint(maxP1, x, fmax);

        g2d.setColor(Color.BLACK);
        float[] dashes = {3.f};
        g2d.setStroke(new BasicStroke(0.5f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 10, dashes, 0));

        int[] xPoints = new int[4];
        int[] yPoints = new int[4];

        for (int k = 2; k <= maxDataPointSize; ) {
            betaDist = new BetaDist(k, maxDataPointSize + 1 - k);
            x = betaDist.inverseF(0.5);
            x = -Math.log10(x);
            fmin = betaDist.inverseF(.025);
            fmin = -Math.log10(fmin);

            transformer.data2ScreenPoint(minP2, x, fmin);
            g2d.drawLine(minP1.x, minP1.y, minP2.x, minP2.y);
            xPoints[0] = maxP1.x;
            yPoints[0] = maxP1.y;

            xPoints[1] = maxP2.x;
            yPoints[1] = maxP2.y;

            minP1.x = minP2.x;
            minP1.y = minP2.y;
            fmax = betaDist.inverseF(.975);
            fmax = -Math.log10(fmax);

            transformer.data2ScreenPoint(maxP2, x, fmax);
            g2d.drawLine(maxP1.x, maxP1.y, maxP2.x, maxP2.y);

            xPoints[2] = maxP1.x;
            yPoints[2] = maxP1.y;

            xPoints[3] = maxP2.x;
            yPoints[3] = maxP2.y;
            //g2d.fillPolygon(xPoints, yPoints, 4);

            maxP1.x = maxP2.x;
            maxP1.y = maxP2.y;
            if (k <= 2000) {
                k++;
            } else {
                k += k;
            }
        }

        g2d.setStroke(oldStroke);

        for (int i = listNum - 1; i >= 0; i--) {
            DoubleArrayList tmpValueList = valueLists.get(i);
            dataSize = tmpValueList.size();
            g2d.setColor(colors[i % colors.length]);
            int dataSizeMore = dataSize + 1;
            for (int j = 0; j < dataSize; j++) {
                tmpDouble1 = -Math.log10((double) (j + 1) / (dataSizeMore));
                tmpDouble2 = -Math.log10(tmpValueList.getQuick(j));
                if (Double.isNaN(tmpDouble2)) {
                    tmpDouble2 = 0;
                }
                if (tmpDouble2 <= vMax) {
                    transformer.data2ScreenPoint(point1, tmpDouble1, tmpDouble2);
                    //g2d.drawRect(point1.x - harlfRectangleSize, point1.y - harlfRectangleSize, rectangleSize, rectangleSize);
                    // g2d.fillRect(point1.x - harlfRectangleSize, point1.y - harlfRectangleSize, rectangleSize, rectangleSize);
                    Shape circle = new Ellipse2D.Double(point1.x - harlfRectangleSize, point1.y - harlfRectangleSize, rectangleSize, rectangleSize);
                    g2d.fill(circle);

                    //Rectangle2D.Double f = new Rectangle2D.Double(point1.getX() - rectangleSize / 2,  point1.getY() - rectangleSize / 2, rectangleSize, rectangleSize);
                    // g2d.draw(f);
                } else {
                    tmpDouble2 = vMax;
                    transformer.data2ScreenPoint(point1, tmpDouble1, tmpDouble2);
                    x = point1.getX();
                    double y = point1.getY();
                    plotTriangle(g2d, (int) x, (int) y, triangleLen);
                }
            }
            //plot legends

            oldStroke = g2d.getStroke();

            //g2d.setStroke(new BasicStroke(0.5f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 10, dashes, 0));

            if (legends.get(i) != null && !legends.get(i).trim().isEmpty()) {
                g2d.setStroke(new BasicStroke(1.5f));
                double xOffset = dataPlottingArea.getWidth() * 1 / 20;
                double yOffset = dataPlottingArea.getHeight() * 1 / 20;
                g2d.drawString(legends.get(i), (float) (dataPlottingArea.x + xOffset), (float) (dataPlottingArea.getY() + yOffset) + strHei * i);
                //Rectangle2D.Double f = new Rectangle2D.Double(dataPlottingArea.x + xOffset + maxLegentWidth + hRectangleSize, dataPlottingArea.getY() + yOffset + strHei * i - vRectangleSize, hRectangleSize, vRectangleSize);
                Shape circle = new Ellipse2D.Double(dataPlottingArea.x + xOffset + maxLegentWidth + hRectangleSize, dataPlottingArea.getY() + yOffset + strHei * i - vRectangleSize, hRectangleSize, vRectangleSize);


                g2d.fill(circle);
                //g2d.draw(f);
                g2d.setStroke(oldStroke);
            }


        }
        g2d.setFont(oldFront);
        g2d.setColor(oldColor);

        g2d.dispose();
        canvas.addTemplate(template, 0, 0);
        document.newPage();
        document.close();

    }


    public static void main(String[] args) {
        try {

            DList<DoubleArrayList> pList = DList.init();
            /*
            DoubleArrayList dlist = new DoubleArrayList();
            Uniform twister = new Uniform(new MersenneTwister(new java.util.Date()));
            for (int i = 0; i < 1000000; ++i) {
                dlist.add(twister.nextDouble());
            }
            PValuePainter painter = new PValuePainter(400, 400);
            double pValueTolerationLevle = 1E-20;
            DList<String> legs = new ArrayList<String>();
            legs.add("test");

            pList.add(dlist);
            painter.drawMultipleQQPlot(pList, legs, null, "qq.png", pValueTolerationLevle);
             */

            DoubleArrayList dlist = new DoubleArrayList();
            Uniform twister = new Uniform(new MersenneTwister(new java.util.Date()));
            for (int i = 0; i < 1000000; ++i) {
                dlist.add(twister.nextDouble());
            }
            PValuePainter painter = new PValuePainter(450, 350);
            double pValueTolerationLevle = 1E-20;
            DList<String> legs = DList.init();
            legs.add("Test");

            pList.add(dlist);
            painter.drawMultipleQQPlotPDF(pList, legs, null, "qq.pdf", pValueTolerationLevle);
            // painter.drawMultipleQQPlot(pList, legs, null, "qq.png", pValueTolerationLevle);

        } catch (Exception ex) {
            ex.printStackTrace();
        }
    }
}
