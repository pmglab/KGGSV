package edu.sysu.pmglab.io;

import edu.sysu.pmglab.container.indexable.IndexableSet;
import edu.sysu.pmglab.container.list.DList;
import edu.sysu.pmglab.io.text.TextRecord;
import edu.sysu.pmglab.io.text.reader.IHeaderParser;
import edu.sysu.pmglab.io.text.reader.IMetadataParser;
import edu.sysu.pmglab.io.text.reader.Separator;
import edu.sysu.pmglab.io.text.reader.TextRecordReader;
import jxl.Workbook;
import jxl.format.Alignment;
import jxl.format.Border;
import jxl.format.BorderLineStyle;
import jxl.format.Colour;
import jxl.write.*;

import java.io.File;
import java.io.IOException;


public class ZebraExcelExporter {

    // 预定义样式（提升性能）
    // 移除静态样式定义
    private WritableCellFormat headerStyle;
    private WritableCellFormat evenRowStyle;
    private WritableCellFormat oddRowStyle;

    WritableWorkbook workbookGlobal;
    WritableSheet sheetGlobal;
    int startRowGlobal = 0;

    public ZebraExcelExporter(File outputPath, String[] head) throws IOException, WriteException {
        this.workbookGlobal = Workbook.createWorkbook(outputPath);
        this.sheetGlobal = workbookGlobal.createSheet("Sheet1", 0);
        initStyles();
        addHeaderRow(sheetGlobal, head);
    }

    public ZebraExcelExporter() {

    }

    public void addRow(String[] rowData) throws WriteException {
        WritableCellFormat rowStyle = getRowStyle(startRowGlobal, 0);

        for (int colIdx = 0; colIdx < rowData.length; colIdx++) {
            addCell(sheetGlobal, colIdx, startRowGlobal, rowData[colIdx], rowStyle);
        }
        startRowGlobal++;
    }

    public void close() throws IOException {
        workbookGlobal.write();
        closeWorkbook(workbookGlobal);
        clearStyles();
    }

    // 清理样式引用
    private void clearStyles() {
        headerStyle = null;
        evenRowStyle = null;
        oddRowStyle = null;
    }

    private void initStyles() {
        try {
            // 标题样式
            WritableFont headerFont = new WritableFont(WritableFont.ARIAL, 10, WritableFont.BOLD);
            headerStyle = new WritableCellFormat(headerFont);
            headerStyle.setBackground(Colour.GREY_25_PERCENT);
            headerStyle.setBorder(Border.ALL, BorderLineStyle.THIN);
            headerStyle.setAlignment(Alignment.CENTRE);
            // headerStyle.setWrap(true);  // 关键设置：允许自动换行

            // 偶数行样式（l底）
            WritableFont rowFont = new WritableFont(WritableFont.ARIAL, 10, WritableFont.NO_BOLD);
            evenRowStyle = new WritableCellFormat(rowFont);
            evenRowStyle.setBackground(Colour.LIGHT_GREEN);
            evenRowStyle.setBorder(Border.ALL, BorderLineStyle.THIN);

            // 奇数行样式（白底）
            oddRowStyle = new WritableCellFormat(rowFont);
            oddRowStyle.setBackground(Colour.WHITE);
            oddRowStyle.setBorder(Border.ALL, BorderLineStyle.THIN);

            // headerStyle.setBorder(Border.BOTTOM, BorderLineStyle.DOUBLE); // 底部双线边框
            // evenRowStyle.setFont(new WritableFont(WritableFont.TAHOMA));  // 修改字体
        } catch (WriteException e) {
            throw new RuntimeException("样式初始化失败", e);
        }
    }

    /**
     * 导出数据到Excel文件（带斑马纹效果）
     *
     * @param data       数据集合，每个String[]代表一行
     * @param outputPath 输出文件路径（.xls）
     * @param hasHeader  是否将第一行作为标题
     */
    public void exportToExcel(DList<String[]> data,
                              File outputPath,
                              boolean hasHeader) {
        if (data == null || data.isEmpty()) {
            throw new IllegalArgumentException("输入数据不能为空");
        }

        WritableWorkbook workbook = null;
        try {
            workbook = Workbook.createWorkbook(outputPath);
            WritableSheet sheet = workbook.createSheet("Sheet1", 0);
            initStyles();
            int startRow = 0;

            // 处理标题行
            if (hasHeader && !data.isEmpty()) {
                addHeaderRow(sheet, data.get(0));
                startRow = 1;
            }
            boolean aborted = false;
            // 处理数据行
            for (int rowIdx = startRow; rowIdx < data.size(); rowIdx++) {
                String[] rowData = data.get(rowIdx);
                WritableCellFormat rowStyle = getRowStyle(rowIdx, startRow);
                if (rowIdx >= 65535) {
                    aborted = true;
                    break;
                }
                for (int colIdx = 0; colIdx < rowData.length; colIdx++) {
                    addCell(sheet, colIdx, rowIdx - startRow, rowData[colIdx], rowStyle);
                }

                // 自动调整列宽
                // adjustColumnWidth(sheet, rowData.length);
            }
            if (aborted) {
                System.out.println("Warning: Data rows exceeded the 65,535 limit. Subsequent rows have been truncated.");
            }
            workbook.write();
        } catch (Exception e) {
            throw new RuntimeException("导出Excel失败", e);
        } finally {
            closeWorkbook(workbook);
            clearStyles();
        }
    }

    public void exportToExcel(File inputPath, File outputPath) throws IOException {
        if (!inputPath.exists()) {
            throw new IllegalArgumentException("输入数据不能为空");
        }

        TextRecordReader reader = TextRecordReader.setInput(inputPath)
                .setHeaderParser(IHeaderParser.FIRST_LINE)
                .setMetadataParser(IMetadataParser.NO_METADATA)
                // chrom pos "xxx xxx"
                .setSeparator(Separator.TAB)
                //.setSeparator(separator)
                .instance();
        WritableWorkbook workbook = null;
        try {
            TextRecord input;
            IndexableSet<String> head = reader.getFields();
            int size = head.size();

            workbook = Workbook.createWorkbook(outputPath);
            WritableSheet sheet = workbook.createSheet("Sheet1", 0);
            initStyles();
            int startRow = 0;
            addHeaderRow(sheet, head.toArray(new String[0]));
            int rowIdx = 0;
            boolean aborted = false;
            while ((input = reader.read()) != null) {
                WritableCellFormat rowStyle = getRowStyle(rowIdx, startRow);
                for (int colIdx = 0; colIdx < size; colIdx++) {
                    addCell(sheet, colIdx, rowIdx - startRow, input.get(colIdx).toString(), rowStyle);
                }
                rowIdx++;
                if (rowIdx > 65535) {
                    aborted = true;
                    break;
                }
            }

            if (aborted) {
                System.out.println("Warning: Data rows exceeded the 65,535 limit. Subsequent rows have been truncated.");
            }
            reader.close();
            workbook.write();
        } catch (Exception e) {
            throw new RuntimeException("导出Excel失败", e);
        } finally {
            closeWorkbook(workbook);
            clearStyles();
        }
    }

    private void addHeaderRow(WritableSheet sheet, String[] headers) throws WriteException {
        for (int col = 0; col < headers.length; col++) {
            sheet.addCell(new Label(col, 0, headers[col], headerStyle));
        }
        sheet.setRowView(0, 350);

    }

    private static void addCell(WritableSheet sheet,
                                int col,
                                int row,
                                String value,
                                WritableCellFormat style) throws WriteException {
        try {
            // 尝试解析为数字
            double numberValue = Double.parseDouble(value);
            sheet.addCell(new jxl.write.Number(col, row + 1, numberValue, style));
        } catch (NumberFormatException e) {
            // 作为文本处理
            sheet.addCell(new Label(col, row + 1, value, style));
        }
    }

    private WritableCellFormat getRowStyle(int absoluteRow, int startRow) {
        // 根据数据行的相对位置判断奇偶
        int relativeRow = absoluteRow - startRow;
        return (relativeRow % 2 == 0) ? evenRowStyle : oddRowStyle;
    }

    private void adjustColumnWidth(WritableSheet sheet, int columnCount) throws WriteException {
        for (int i = 0; i < columnCount; i++) {
            sheet.setColumnView(i, 20); // 固定列宽为20字符
        }
    }

    private static void closeWorkbook(WritableWorkbook workbook) {
        try {
            if (workbook != null) {
                workbook.close();
            }
        } catch (Exception e) {
            System.err.println("关闭工作簿时出错: " + e.getMessage());
        }
    }

    // 使用示例
    public static void main(String[] args) {
        DList<String[]> data = DList.init();
        data.add(new String[]{"姓名", "年龄", "成绩"}); // 标题行
        data.add(new String[]{"张三", "22", "89.5"});
        data.add(new String[]{"李四", "25", "92.0"});
        data.add(new String[]{"王五", "24", "78.5"});

        try {
            // exportToExcel(data, new File("students.xls"), true);
            ZebraExcelExporter excelExporter = new ZebraExcelExporter();
            String path = "/home/lmx/MyJava/idea/kggsum2/test/smk_cad_gbmr/commonmind.gene.eqtl.hg19.tsv.gz/GeneBasedCausationTask/";
            excelExporter.exportToExcel(new File(path + "genes.hg38.emic.tsv"), new File(path + "genes.hg38.emic.xls"));

            System.out.println("导出成功！");
        } catch (Exception e) {
            e.printStackTrace();
        }
    }
}