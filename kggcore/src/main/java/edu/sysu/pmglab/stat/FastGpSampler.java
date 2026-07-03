package edu.sysu.pmglab.stat;
import org.apache.commons.math3.complex.Complex;
import org.apache.commons.math3.random.RandomGenerator;
import org.apache.commons.math3.transform.DftNormalization;
import org.apache.commons.math3.transform.FastFourierTransformer;
import org.apache.commons.math3.transform.TransformType;

/**
 * 使用FFT为在2D规则网格上的高斯过程提供快速采样。
 *
 * 重要实现说明:
 * Apache Commons Math 库 (包括3.6.1版本) 的 FastFourierTransformer 只提供一维FFT。
 * 因此，二维FFT必须通过手动对矩阵的行和列分别进行一维FFT来组合实现。
 */
public class FastGpSampler {

    private final int nx, ny;
    private final int N, M; // 扩展后的网格大小
    private final Complex[] sqrtEigenvalues;
    private final FastFourierTransformer fft;
    public FastGpSampler(int nx, int ny, double sigma2, double l) {
        // --- 健壮性与边界情况处理 (最终修正版) ---

        if (nx <= 0 || ny <= 0) {
            throw new IllegalArgumentException("Grid dimensions (nx, ny) must be positive. Got: nx=" + nx + ", ny=" + ny);
        }

        this.nx = nx;
        this.ny = ny;

        // 当维度为1时，不需要扩展，FFT的大小就是1
        if (nx == 1) {
            this.N = 1;
        } else {
            // 对于大于1的维度，填充到下一个2的幂次方
            this.N = Integer.highestOneBit(2 * nx - 2) << 1;
        }

        if (ny == 1) {
            this.M = 1;
        } else {
            this.M = Integer.highestOneBit(2 * ny - 2) << 1;
        }
        // --- 修正结束 ---

        this.fft = new FastFourierTransformer(DftNormalization.STANDARD);

        // 1. 构建循环协方差核的第一行/列
        Complex[][] C = buildCirculantCovariance(nx, ny, N, M, sigma2, l);

        // 2. 使用手动实现的 2D FFT 计算特征值
        Complex[][] eigenvalues2D = fft2d(C, N, M, TransformType.FORWARD);

        // 3. 计算特征值的平方根并存储，用于后续采样
        this.sqrtEigenvalues = new Complex[N * M];
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < M; j++) {
                double realEigen = Math.max(0, eigenvalues2D[i][j].getReal());
                sqrtEigenvalues[i * M + j] = new Complex(Math.sqrt(realEigen));
            }
        }
    }
    private Complex[][] buildCirculantCovariance(int nx, int ny, int N, int M, double sigma2, double l) {
        Complex[][] C = new Complex[N][M];
        for (int i = 0; i < N; i++) {
            int x_dist = Math.min(i, N - i); // 循环距离
            for (int j = 0; j < M; j++) {
                int y_dist = Math.min(j, M - j); // 循环距离
                double dist2 = (double)x_dist * x_dist + (double)y_dist * y_dist;
                double cov = sigma2 * Math.exp(-dist2 / (2 * l * l));
                C[i][j] = new Complex(cov, 0);
            }
        }
        return C;
    }

    public double[] sample(RandomGenerator random) {
        // 4. 在频率域生成复高斯白噪声
        Complex[] noiseFreq = new Complex[N * M];
        // FFT的归一化因子由 DftNormalization.STANDARD 处理，所以我们不需要手动缩放
        // 每个标准复高斯随机变量的实部和虚部都是 N(0, 1)
        double invSqrt2 = 1.0 / Math.sqrt(2.0);
        for (int i = 0; i < noiseFreq.length; i++) {
            noiseFreq[i] = new Complex(random.nextGaussian() * invSqrt2, random.nextGaussian() * invSqrt2);
        }

        // 5. 在频率域进行采样: sqrt(eigenvalues) * noise
        Complex[] sampleFreq = new Complex[N * M];
        for (int i = 0; i < sampleFreq.length; i++) {
            sampleFreq[i] = sqrtEigenvalues[i].multiply(noiseFreq[i]);
        }

        // 将一维向量重塑为二维矩阵以进行 IFFT
        Complex[][] sampleFreq2D = new Complex[N][M];
        for (int i = 0; i < N; i++) {
            System.arraycopy(sampleFreq, i * M, sampleFreq2D[i], 0, M);
        }

        // 6. 使用手动实现的 2D IFFT 将采样转换回空间域
        Complex[][] sampleSpatial2D = fft2d(sampleFreq2D, N, M, TransformType.INVERSE);

        // 7. 提取原始网格大小的结果并返回实部
        double[] result = new double[nx * ny];
        for (int i = 0; i < nx; i++) {
            for (int j = 0; j < ny; j++) {
                // IFFT后的结果需要除以N*M来进行归一化
                result[i * ny + j] = sampleSpatial2D[i][j].getReal() / (N * M);
            }
        }

        // 加上一个小的 "jitter" 来确保数值稳定性
        double jitter = 1e-6;
        for(int i = 0; i < result.length; i++){
            result[i] += random.nextGaussian() * jitter;
        }

        return result;
    }

    /**
     * 手动实现的2D FFT，通过组合一维FFT来完成。
     * @param data 要变换的二维复数数组
     * @param rows 数组的行数
     * @param cols 数组的列数
     * @param type 变换类型 (FORWARD 或 INVERSE)
     * @return 变换后的二维复数数组
     */
    private Complex[][] fft2d(Complex[][] data, int rows, int cols, TransformType type) {
        // 步骤1: 对每一行进行一维FFT
        Complex[][] rowTransformed = new Complex[rows][cols];
        for (int i = 0; i < rows; i++) {
            rowTransformed[i] = fft.transform(data[i], type);
        }

        // 步骤2: 对变换后结果的每一列进行一维FFT
        Complex[][] colTransformed = new Complex[rows][cols];
        Complex[] column = new Complex[rows]; // 临时存储列数据

        for (int j = 0; j < cols; j++) {
            // 从行变换结果中提取第j列
            for (int i = 0; i < rows; i++) {
                column[i] = rowTransformed[i][j];
            }

            // 对这一列进行变换
            Complex[] transformedColumn = fft.transform(column, type);

            // 将变换后的列数据写回到最终结果矩阵
            for (int i = 0; i < rows; i++) {
                colTransformed[i][j] = transformedColumn[i];
            }
        }

        return colTransformed;
    }
}
