package edu.sysu.pmglab.simulation;

import edu.sysu.pmglab.container.list.DList;
import org.apache.commons.math3.random.MersenneTwister;
import org.apache.commons.math3.random.RandomGenerator;

import java.io.BufferedWriter;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.*;
import java.util.concurrent.*;

/**
 * SpatialTranscriptomicsSimulatorMaternKernel
 * <p>
 * - Matern kernel precomputed via Gauss-Legendre 64 integration (high precision)
 * - Sparse kernel patches with dynamic radius determined by kernelCutoff
 * - User-specified hotspots per gene; output Poisson counts
 * - Parallel streaming accumulation; final spot mean written as TSV matrix with row/col indices
 * <p>
 * Save as SpatialTranscriptomicsSimulatorMaternKernel.java
 */
public class SpatialTranscriptomicsSimulatorMaternKernel {

    // grid (W cols, H rows)
    private final int W, H;
    // baseline & dropout probability
    private final double baseline;
    private final double dropoutProb;
    // ell & nu candidate lists (pixel units for ell)
    private final double[] ellCands;
    private final double[] nuCands;
    // threads & RNG seed
    private final int threads;
    private final long masterSeed;
    // kernel cutoff for truncation (values below are treated as zero)
    private final double kernelCutoff;

    // cached sparse kernel patches
    private final ConcurrentMap<String, KernelPatch> kernelCache = new ConcurrentHashMap<>();

    // GL nodes & weights
    private final double[] glX;
    private final double[] glW;

    // KernelPatch: sparse representation
    static class KernelPatch {
        final int radius;
        final int[] dx, dy;
        final float[] val;

        KernelPatch(int radius, int[] dx, int[] dy, float[] val) {
            this.radius = radius;
            this.dx = dx;
            this.dy = dy;
            this.val = val;
        }
    }

    /**
     * Constructor
     *
     * @param W            width (num columns)
     * @param H            height (num rows)
     * @param baseline     baseline mean
     * @param dropoutProb  zero-inflation probability in [0,1)
     * @param ellCands     candidate ell values (in pixel units)
     * @param nuCands      candidate nu values
     * @param threads      number of threads to use
     * @param masterSeed   RNG seed
     * @param kernelCutoff cutoff below which kernel values considered zero when building patches
     */
    public SpatialTranscriptomicsSimulatorMaternKernel(int W, int H,
                                                       double baseline, double dropoutProb,
                                                       double[] ellCands, double[] nuCands,
                                                       int threads, long masterSeed,
                                                       double kernelCutoff) {
        if (W < 1 || H < 1) throw new IllegalArgumentException("W,H must be >=1");
        this.W = W;
        this.H = H;
        this.baseline = baseline;
        this.dropoutProb = dropoutProb;
        this.ellCands = Arrays.copyOf(ellCands, ellCands.length);
        Arrays.sort(this.ellCands);
        this.nuCands = Arrays.copyOf(nuCands, nuCands.length);
        Arrays.sort(this.nuCands);
        this.threads = Math.max(1, threads);
        this.masterSeed = masterSeed;
        this.kernelCutoff = kernelCutoff;

        // compute Gauss-Legendre nodes & weights (n=64)
        int nGL = 64;
        double[][] gl = computeGaussLegendre(nGL);
        this.glX = gl[0];
        this.glW = gl[1];

        // precompute patches for all (ell,nu) pairs and print their radii
        precomputeAllPatchesAndReport();
    }

    private String key(double ell, double nu) {
        return String.format(Locale.ROOT, "e%.6f_n%.6f", ell, nu);
    }

    // Precompute and print radius report
    private void precomputeAllPatchesAndReport() {
        //System.out.println("Precomputing kernel patches (dynamic radius based on kernelCutoff=" + kernelCutoff + ")...");
        for (double ell : ellCands) {
            for (double nu : nuCands) {
                String k = key(ell, nu);
                KernelPatch p = buildPatchDynamicRadius(ell, nu, kernelCutoff);
                kernelCache.put(k, p);
//                System.out.printf("  (ell=%.4f, nu=%.4f) -> patch radius = %d, nonzero entries = %d%n",
//                        ell, nu, p.radius, p.val.length);
            }
        }
       // System.out.println("Precompute finished.");
    }

    /**
     * Build a sparse kernel patch for (ell,nu) using dynamic radius determined by kernelCutoff.
     * radius is smallest integer r >= 1 such that k(r) < kernelCutoff (or capped by maxPossible).
     */
    private KernelPatch buildPatchDynamicRadius(double ell, double nu, double cutoff) {
        int maxPossible = Math.max(W, H);
        int radius = 1;
        // find radius: first integer r where kernel at distance r < cutoff
        for (int r = 1; r <= maxPossible; r++) {
            double kv = maternRadial_GL(r, ell, nu); // r in pixels
            if (kv < cutoff) {
                radius = r;
                break;
            }
            radius = r;
        }
        radius = Math.max(1, Math.min(radius, maxPossible));

        List<Integer> dxs = DList.init();
        List<Integer> dys = DList.init();
        List<Float> vals = DList.init();
        for (int dy = -radius; dy <= radius; dy++) {
            for (int dx = -radius; dx <= radius; dx++) {
                double dist = Math.hypot(dx, dy);
                double kv = maternRadial_GL(dist, ell, nu);
                if (kv <= cutoff) continue;
                dxs.add(dx);
                dys.add(dy);
                vals.add((float) kv);
            }
        }
        int n = dxs.size();
        int[] dxA = new int[n], dyA = new int[n];
        float[] vA = new float[n];
        for (int i = 0; i < n; i++) {
            dxA[i] = dxs.get(i);
            dyA[i] = dys.get(i);
            vA[i] = vals.get(i);
        }
        return new KernelPatch(radius, dxA, dyA, vA);
    }

    // ---------------- Mat�rn radial evaluation using GL64 for Bessel K ----------------
    // We use K_nu(z) = +_0^ e^{-z cosh t} cosh(nu t) dt representation.
    private double maternRadial_GL(double r, double ell, double nu) {
        if (r <= 0.0) return 1.0;
        double z = Math.sqrt(2.0 * nu) * r / ell;
        // closed-form special cases
        if (Math.abs(nu - 0.5) < 1e-12) return Math.exp(-z);
        if (Math.abs(nu - 1.5) < 1e-12) {
            double a = Math.sqrt(3.0) * r / ell;
            return (1.0 + a) * Math.exp(-a);
        }
        if (Math.abs(nu - 2.5) < 1e-12) {
            double a = Math.sqrt(5.0) * r / ell;
            double rr = r / ell;
            return (1.0 + a + 5.0 * rr * rr / 3.0) * Math.exp(-a);
        }
        double K = besselK_GL64(nu, z);
        double pref = Math.pow(2.0, 1.0 - nu) / gammaLanczos(nu);
        double val = pref * Math.pow(z, nu) * K;
        if (Double.isNaN(val) || val < 0) return 0.0;
        return val;
    }

    // Compute K_nu(z) using GL64 on transformed integral
    private double besselK_GL64(double nu, double z) {
        if (z <= 0.0) return Double.POSITIVE_INFINITY;
        if (z < 1e-12) return 0.5 * gammaLanczos(nu) * Math.pow(z / 2.0, -nu);
        if (z > 80.0) return Math.sqrt(Math.PI / (2.0 * z)) * Math.exp(-z);

        double tol = 1e-14;
        double target = Math.log(1.0 / tol) / Math.max(z, 1e-300);
        double T;
        if (target <= 1.0) T = 7.0;
        else {
            T = Math.log(target + Math.sqrt(target * target - 1.0));
            T = Math.max(T, 7.0);
        }

        double halfT = T / 2.0;
        double mid = T / 2.0;
        double sum = 0.0;
        for (int i = 0; i < glX.length; i++) {
            double u = glX[i];
            double t = mid + halfT * u;
            double cosh_t = coshSafe(t);
            double e = -z * cosh_t;
            if (e < -700) continue;
            double f = Math.exp(e) * coshSafe(nu * t);
            sum += glW[i] * f;
        }
        return sum * halfT;
    }

    private double coshSafe(double t) {
        double a = Math.abs(t);
        if (a < 20) return 0.5 * (Math.exp(t) + Math.exp(-t));
        return Math.exp(a) / 2.0;
    }

    // Lanczos gamma (single, robust implementation)
    private double gammaLanczos(double z) {
        double[] p = {676.5203681218851, -1259.1392167224028, 771.32342877765313,
                -176.61502916214059, 12.507343278686905, -0.13857109526572012,
                9.9843695780195716e-6, 1.5056327351493116e-7};
        if (z < 0.5) return Math.PI / (Math.sin(Math.PI * z) * gammaLanczos(1 - z));
        z -= 1.0;
        double x = 0.99999999999980993;
        for (int i = 0; i < p.length; i++) x += p[i] / (z + i + 1.0);
        double t = z + p.length - 0.5;
        return Math.sqrt(2.0 * Math.PI) * Math.pow(t, z + 0.5) * Math.exp(-t) * x;
    }

    // ---------------- Compute Gauss-Legendre nodes & weights ----------------
    // Returns [nodesArray, weightsArray] (nodes in [-1,1])
    private double[][] computeGaussLegendre(int n) {
        double[] x = new double[n];
        double[] w = new double[n];
        int m = (n + 1) / 2;
        for (int i = 0; i < m; i++) {
            double theta = Math.PI * (i + 0.75) / (n + 0.5);
            double xi = Math.cos(theta);
            double xi1 = xi;
            for (int iter = 0; iter < 100; iter++) {
                double[] pw = legendrePandPderiv(n, xi1);
                double pn = pw[0];
                double pd = pw[1];
                double delta = pn / pd;
                xi1 = xi1 - delta;
                if (Math.abs(delta) < 1e-15) break;
            }
            double[] pwFinal = legendrePandPderiv(n, xi1);
            x[i] = -xi1;
            x[n - 1 - i] = xi1;
            double pd = pwFinal[1];
            double wi = 2.0 / ((1.0 - xi1 * xi1) * pd * pd);
            w[i] = wi;
            w[n - 1 - i] = wi;
        }
        return new double[][]{x, w};
    }

    // returns [P_n(x), P'_n(x)]
    private double[] legendrePandPderiv(int n, double x) {
        double p0 = 1.0;
        double p1 = x;
        if (n == 0) return new double[]{p0, 0.0};
        if (n == 1) return new double[]{p1, 1.0};
        double pn = 0;
        for (int k = 2; k <= n; k++) {
            pn = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
            p0 = p1;
            p1 = pn;
        }
        double pnm1 = p0;
        double pd = n * (x * pn - pnm1) / (x * x - 1.0);
        return new double[]{pn, pd};
    }

    // ---------------- Generate single gene with hotspots -> Poisson counts ----------------

    /**
     * Generate Poisson counts for one gene with user-specified hotspots.
     *
     * @param hotspotPositions list of int[]{x,y} coordinates (can be null/empty => no hotspots)
     * @param hotspotAmplitude amplitude multiplier
     * @param ell              chosen ell (pixel units)
     * @param nu               chosen nu
     * @param rng              Random instance for sampling
     * @return counts int[H][W] (row-major by y then x)
     */
    public int[][] generateSingleGeneExpression(List<int[]> hotspotPositions,
                                                double hotspotAmplitude,
                                                double ell, double nu,
                                                RandomGenerator rng) {
        double[][] mean = new double[H][W];
        if (baseline != 0.0) {
            for (int y = 0; y < H; y++) Arrays.fill(mean[y], baseline);
        }

        if (hotspotPositions != null && !hotspotPositions.isEmpty()) {
            KernelPatch patch = kernelCache.get(key(ell, nu));
            if (patch == null) {
                patch = buildPatchDynamicRadius(ell, nu, kernelCutoff);
                kernelCache.put(key(ell, nu), patch);
                System.out.printf("Built patch on-the-fly for (ell=%.4f,nu=%.4f): radius=%d entries=%d%n",
                        ell, nu, patch.radius, patch.val.length);
            }
            int pn = patch.val.length;
            int[] dx = patch.dx;
            int[] dy = patch.dy;
            float[] vals = patch.val;
            for (int[] pos : hotspotPositions) {
                int cx = pos[0], cy = pos[1];
                double amp = hotspotAmplitude;
                for (int k = 0; k < pn; k++) {
                    int xx = cx + dx[k], yy = cy + dy[k];
                    if (xx < 0 || xx >= W || yy < 0 || yy >= H) continue;
                    mean[yy][xx] += amp * vals[k];
                }
            }
        }

        int[][] counts = new int[H][W];
        for (int y = 0; y < H; y++) {
            for (int x = 0; x < W; x++) {
                double mu = mean[y][x];
                if (rng.nextDouble() < dropoutProb) counts[y][x] = 0;
                else counts[y][x] = samplePoisson(mu, rng);
            }
        }
        return counts;
    }

    // Knuth Poisson sampler (suitable for moderate lambda)
    private int samplePoisson(double lambda, RandomGenerator rng) {
        if (lambda <= 0) return 0;
        if (lambda > 1e6) {
            double val = rng.nextGaussian() * Math.sqrt(lambda) + lambda;
            return (int) Math.max(0, Math.round(val));
        }
        double L = Math.exp(-lambda);
        int k = 0;
        double p = 1.0;
        do {
            k++;
            p *= rng.nextDouble();
        } while (p > L);
        return k - 1;
    }

    // ---------------- Streaming accumulation of many genes into sumExpr[H][W] ----------------

    /**
     * Accumulate numGenes gene counts into sumExpr (row-major [H][W]).
     * You can supply per-gene hotspots and per-gene ell/nu lists (or pass null to randomize).
     */
    public void accumulateGenesToSum(int numGenes,
                                     List<List<int[]>> hotspotsPerGene,
                                     double hotspotAmplitude,
                                     List<Double> ellsPerGene,
                                     List<Double> nusPerGene,
                                     double[][] sumExpr) throws InterruptedException {
        ExecutorService poolExec = Executors.newFixedThreadPool(threads);
        int perThread = Math.max(1, numGenes / threads);
        int rem = numGenes % threads;
        List<Callable<Void>> tasks = DList.init();

        for (int t = 0; t < threads; t++) {
            final int startIndex = t * perThread + Math.min(t, rem);
            final int count = perThread + (t < rem ? 1 : 0);
            final long seed = masterSeed + t * 1315423911L;
            tasks.add(() -> {

                RandomGenerator rng = new MersenneTwister(seed);
                double[][] localSum = new double[H][W];
                for (int i = 0; i < count; i++) {
                    int gi = startIndex + i;
                    List<int[]> hotspots = (hotspotsPerGene != null) ? hotspotsPerGene.get(gi) : Collections.emptyList();
                    double ell = (ellsPerGene != null) ? ellsPerGene.get(gi) : ellCands[rng.nextInt(ellCands.length)];
                    double nu = (nusPerGene != null) ? nusPerGene.get(gi) : nuCands[rng.nextInt(nuCands.length)];
                    int[][] cnt = generateSingleGeneExpression(hotspots, hotspotAmplitude, ell, nu, rng);
                    // accumulate counts into localSum
                    for (int y = 0; y < H; y++) {
                        int[] crow = cnt[y];
                        double[] lrow = localSum[y];
                        for (int x = 0; x < W; x++) lrow[x] += crow[x];
                    }
                }
                // merge localSum into global sumExpr
                synchronized (sumExpr) {
                    for (int y = 0; y < H; y++) {
                        double[] srow = sumExpr[y];
                        double[] lrow = localSum[y];
                        for (int x = 0; x < W; x++) srow[x] += lrow[x];
                    }
                }
                return null;
            });
        }

        poolExec.invokeAll(tasks);
        poolExec.shutdown();
        poolExec.awaitTermination(1, TimeUnit.HOURS);
    }

    // ---------------- Demo main ----------------
    public static void main(String[] args) throws Exception {
        int maxHotspots = 2;
        int threads = Math.max(1, Runtime.getRuntime().availableProcessors() - 1);
        // parameters (adjust as needed)
        int W = 100, H = 100;
        double baseline = 2;
        double dropout = 0.7;
        //usually, it doubles the preset value.
        double[] ellCands = new double[]{1.5};
        //在空间转录组里，\nu = 1.5 或 \nu = 2.5 很常见，因为它们能反映细胞组织结构的中等平滑度。 越大，核越平滑
        double[] nuCands = new double[]{2.5};

        long seed = 1234567L;
        int numGenes = 50000;     // demo small; change to 50000 for full run

        double hotspotAmp = 4.0;
        double kernelCutoff = 1e-3; // default, can tune

        System.out.printf("W=%d H=%d genes=%d threads=%d baseline=%.3f dropout=%.3f cutoff=%g%n",
                W, H, numGenes, threads, baseline, dropout, kernelCutoff);

        SpatialTranscriptomicsSimulatorMaternKernel sim = new SpatialTranscriptomicsSimulatorMaternKernel(
                W, H, baseline, dropout, ellCands, nuCands, threads, seed, kernelCutoff
        );

        // Build hotspotsPerGene (example: random hotspots per gene)
        List<List<int[]>> hotspotsPerGene = new ArrayList<>(numGenes);
        Random rg = new Random(2025);
        for (int g = 0; g < numGenes; g++) {
            int nh = 1;
            List<int[]> hs = new ArrayList<>(nh);
            for (int k = 0; k < nh; k++) {
                hs.add(new int[]{10, 10});
                hs.add(new int[]{10, 13});
                hs.add(new int[]{13, 10});
                hs.add(new int[]{13, 13});
            }
            hotspotsPerGene.add(hs);
        }

        // Optionally supply per-gene ell/nu, else null
        List<Double> ells = null, nus = null;

        double[][] sumExpr = new double[H][W];
        long t0 = System.currentTimeMillis();

        sim.accumulateGenesToSum(numGenes, hotspotsPerGene, hotspotAmp, ells, nus, sumExpr);

        long t1 = System.currentTimeMillis();
        System.out.printf("Accumulation done in %.1f s%n", (t1 - t0) / 1000.0);

        // Compute mean per spot and write TSV matrix
        String out = "spot_mean_expression.tsv";
        try (BufferedWriter writer = Files.newBufferedWriter(Paths.get(out))) {
            // header with column indices
            writer.write("row/col");
            for (int x = 0; x < W; x++) writer.write("\t" + x);
            writer.newLine();
            // rows
            for (int y = 0; y < H; y++) {
                writer.write(String.valueOf(y));
                for (int x = 0; x < W; x++) {
                    double mean = sumExpr[y][x] / (double) numGenes;
                    writer.write("\t" + String.format(Locale.ROOT, "%.6f", mean));
                }
                writer.newLine();
            }
        }

        long t2 = System.currentTimeMillis();
        System.out.printf("Wrote %s. Total time %.1f s%n", out, (t2 - t0) / 1000.0);
    }
}