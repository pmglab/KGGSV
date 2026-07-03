package edu.sysu.pmglab.stat;

import org.apache.commons.math3.distribution.GammaDistribution;
import org.apache.commons.math3.distribution.NormalDistribution;
import org.apache.commons.math3.random.MersenneTwister;
import org.apache.commons.math3.stat.StatUtils;
import org.ejml.data.DMatrixRMaj;
import org.ejml.dense.row.factory.DecompositionFactory_DDRM;
import org.ejml.interfaces.decomposition.CholeskyDecomposition_F64;
import org.ejml.simple.SimpleMatrix;

import java.util.Arrays;
import java.util.Comparator;
import java.util.stream.IntStream;

public class MCMCEstimationContinuous {

    private static final MersenneTwister random = new MersenneTwister();
    private static final NormalDistribution normal = new NormalDistribution(random, 0, 1);

    public static void main(String[] args) {
        // Data generation parameters
        double h2 = 0.01;
        double c_true = 0.1;
        double A_true = 1;
        double k_true = 1;
        double b_true = 2;
        double z_true = 0;
        int populationSize = 1000000;
        int sampleSize = 2000;

        // Generate population data
        double[] X = new double[populationSize];
        double[] Z = new double[populationSize];
        double[] Y = new double[populationSize];
        for (int i = 0; i < populationSize; i++) {
            X[i] = random.nextDouble();
            Z[i] = normal.sample();
            Y[i] = (X[i] < c_true ? A_true : k_true * X[i] + b_true);
        }
        double varX = StatUtils.variance(Y);
        for (int i = 0; i < populationSize; i++) {
            Y[i] += Z[i] * z_true;
        }
        double varZ = StatUtils.variance(Y) - varX;
        double varE = (varX * (1 - h2) - varZ * h2) / h2;

        // Generate sample data
        double[] X1 = new double[sampleSize];
        double[] Z1 = new double[sampleSize];
        double[] Y1 = new double[sampleSize];
        for (int i = 0; i < sampleSize; i++) {
            X1[i] = random.nextDouble();
            Z1[i] = normal.sample();
            double epsilon = normal.sample() * Math.sqrt(varE);
            Y1[i] = (X1[i] < c_true ? A_true : k_true * X1[i] + b_true) + Z1[i] * z_true + epsilon;
        }

        long startTime = System.nanoTime(); // Start time
        // Run MCMC
        MCMCEstimationContinuous mcmc = new MCMCEstimationContinuous();
        double[] estimates = mcmc.mcmcEstimation(X1, Y1, Z1, 50000, 10000);
        long endTime = System.nanoTime(); // End time
        double duration = (endTime - startTime) / 1e9; // Convert nanoseconds to seconds

        // Print results
        System.out.println("Runtime: " + duration + " seconds");

        // Print results
        System.out.println("Estimated c_true: " + estimates[0] + " True value: " + c_true);
        System.out.println("Estimated A_true: " + estimates[1] + " True value: " + A_true);
        System.out.println("Estimated k_true: " + estimates[2] + " True value: " + k_true);
        System.out.println("Estimated b_true: " + estimates[3] + " True value: " + b_true);
        System.out.println("Estimated z_true: " + estimates[4] + " True value: " + z_true);
    }

    public double[] mcmcEstimation(double[] X1, double[] Y1, double[] Z1, int n_iter, int burn_in) {
        int n = Y1.length;

        // Initialize c by detecting approximate change point
        Integer[] sortedIdx = IntStream.range(0, n).boxed().sorted(Comparator.comparingDouble(i -> X1[i])).toArray(Integer[]::new);
        double[] X1_sorted = Arrays.stream(sortedIdx).mapToDouble(i -> X1[i]).toArray();
        double[] Y1_sorted = Arrays.stream(sortedIdx).mapToDouble(i -> Y1[i]).toArray();
        double[] diff_Y = new double[n - 1];
        for (int i = 0; i < n - 1; i++) {
            diff_Y[i] = (Y1_sorted[i + 1] - Y1_sorted[i]) / (X1_sorted[i + 1] - X1_sorted[i]);
        }
        int maxIdx = IntStream.range(0, diff_Y.length).boxed().max(Comparator.comparingDouble(i -> Math.abs(diff_Y[i]))).get();
        double c_init = X1_sorted[maxIdx];
        double c = Math.max(Math.min(c_init, 0.9), 0.05);
        double finalC = c;
        double A = Arrays.stream(Y1).filter(y -> X1[Arrays.asList(sortedIdx).indexOf(Arrays.stream(sortedIdx).filter(i -> Y1[i] == y).findFirst().get())] < finalC).average().orElse(0);
        double k = 0;
        double finalC1 = c;
        double b = Arrays.stream(Y1).filter(y -> X1[Arrays.asList(sortedIdx).indexOf(Arrays.stream(sortedIdx).filter(i -> Y1[i] == y).findFirst().get())] >= finalC1).average().orElse(0);
        double z = 0;
        double sigma2 = StatUtils.variance(Y1);

        // Storage for chains
        double[] c_chain = new double[n_iter];
        double[] A_chain = new double[n_iter];
        double[] k_chain = new double[n_iter];
        double[] b_chain = new double[n_iter];
        double[] z_chain = new double[n_iter];
        double[] sigma2_chain = new double[n_iter];

        // Prior parameters
        double mu_A = 0, sigma_A2 = 100;
        double mu_k = 0, sigma_k2 = 100;
        double mu_b = 0, sigma_b2 = 100;
        double mu_z = 0, sigma_z2 = 100;
        double a_sigma = 2, b_sigma = 1;

        // Proposal standard deviation for c
        double c_sd_proposal = 0.005;
        int accept_count = 0;

        for (int i = 0; i < n_iter; i++) {
            double[] mu_current = new double[n];
            for (int j = 0; j < n; j++) {
                mu_current[j] = (X1[j] < c ? A : k * X1[j] + b) + z * Z1[j];
            }

            // Update sigma2 (Gibbs)
            double[] resid = new double[n];
            for (int j = 0; j < n; j++) {
                resid[j] = Y1[j] - mu_current[j];
            }
            double sum_resid2 = Arrays.stream(resid).map(r -> r * r).sum();
            GammaDistribution gamma = new GammaDistribution(random, a_sigma + n / 2.0, 1 / (b_sigma + sum_resid2 / 2.0));
            sigma2 = 1 / gamma.sample();

            // Update A (Gibbs)
            boolean[] idx_A = new boolean[n];
            int n_A = 0;
            for (int j = 0; j < n; j++) {
                idx_A[j] = X1[j] < c;
                if (idx_A[j]) n_A++;
            }
            if (n_A > 0) {
                double[] Y_adj = new double[n_A];
                int idx = 0;
                for (int j = 0; j < n; j++) {
                    if (idx_A[j]) {
                        Y_adj[idx++] = Y1[j] - z * Z1[j];
                    }
                }
                double prec = n_A / sigma2 + 1 / sigma_A2;
                double mean_A = (StatUtils.sum(Y_adj) / sigma2 + mu_A / sigma_A2) / prec;
                A = normal.sample() * Math.sqrt(1 / prec) + mean_A;
            } else {
                A = normal.sample() * Math.sqrt(sigma_A2) + mu_A;
            }

            // Update b and k (Gibbs)
            boolean[] idx_kb = new boolean[n];
            int n_kb = 0;
            for (int j = 0; j < n; j++) {
                idx_kb[j] = X1[j] >= c;
                if (idx_kb[j]) n_kb++;
            }
            if (n_kb > 1) {
                double[] Y_adj = new double[n_kb];
                double[][] X_mat = new double[n_kb][2];
                int idx = 0;
                for (int j = 0; j < n; j++) {
                    if (idx_kb[j]) {
                        Y_adj[idx] = Y1[j] - z * Z1[j];
                        X_mat[idx][0] = 1;
                        X_mat[idx][1] = X1[j];
                        idx++;
                    }
                }
                SimpleMatrix X = new SimpleMatrix(X_mat);
                SimpleMatrix Sigma_prior_inv = SimpleMatrix.diag(1 / sigma_b2, 1 / sigma_k2);
                SimpleMatrix mu_prior = new SimpleMatrix(2, 1, false, new double[]{mu_b, mu_k});
                SimpleMatrix XtX = X.transpose().mult(X).scale(1 / sigma2);
                SimpleMatrix V_inv = XtX.plus(Sigma_prior_inv);
                SimpleMatrix V = V_inv.invert();
                SimpleMatrix mean_kb = V.mult(X.transpose().scale(1 / sigma2).mult(new SimpleMatrix(n_kb, 1, false, Y_adj)).plus(Sigma_prior_inv.mult(mu_prior)));
                double[] kb = multivariateNormalSample(mean_kb.getDDRM().getData(), V);
                b = kb[0];
                k = kb[1];
            } else {
                b = normal.sample() * Math.sqrt(sigma_b2) + mu_b;
                k = normal.sample() * Math.sqrt(sigma_k2) + mu_k;
            }

            // Update z (Gibbs)
            double[] mu_adj = new double[n];
            for (int j = 0; j < n; j++) {
                mu_adj[j] = (X1[j] < c ? A : k * X1[j] + b);
            }
            double[] Y_adj = new double[n];
            for (int j = 0; j < n; j++) {
                Y_adj[j] = Y1[j] - mu_adj[j];
            }
            double sum_Z2 = Arrays.stream(Z1).map(z1 -> z1 * z1).sum();
            double prec_z = sum_Z2 / sigma2 + 1 / sigma_z2;
            double sum_YZ = 0;
            for (int j = 0; j < n; j++) {
                sum_YZ += Y_adj[j] * Z1[j];
            }
            double mean_z = (sum_YZ / sigma2 + mu_z / sigma_z2) / prec_z;
            z = normal.sample() * Math.sqrt(1 / prec_z) + mean_z;

            // Update c (Metropolis-Hastings)
            double c_current = c;
            double c_new = normal.sample() * c_sd_proposal + c_current;
            if (c_new > 0 && c_new < 1) {
                double loglik_current = calcLikelihood(Y1, X1, Z1, c_current, A, k, b, z, sigma2);
                double loglik_new = calcLikelihood(Y1, X1, Z1, c_new, A, k, b, z, sigma2);
                double log_alpha = loglik_new - loglik_current;
                if (Math.log(random.nextDouble()) < log_alpha) {
                    c = c_new;
                    if (i > burn_in) accept_count++;
                }
            }

            // Store parameters
            c_chain[i] = c;
            A_chain[i] = A;
            k_chain[i] = k;
            b_chain[i] = b;
            z_chain[i] = z;
            sigma2_chain[i] = sigma2;

            // Adaptive proposal adjustment during burn-in
            if (i % 100 == 0 && i <= burn_in) {
                double accept_rate = (double) accept_count / 100;
                if (accept_rate < 0.2) c_sd_proposal *= 0.9;
                if (accept_rate > 0.4) c_sd_proposal *= 1.1;
                accept_count = 0;
            }
        }

        // Calculate posterior means after burn-in
        int start = burn_in;
        double c_est = Arrays.stream(c_chain, start, n_iter).average().orElse(0);
        double A_est = Arrays.stream(A_chain, start, n_iter).average().orElse(0);
        double k_est = Arrays.stream(k_chain, start, n_iter).average().orElse(0);
        double b_est = Arrays.stream(b_chain, start, n_iter).average().orElse(0);
        double z_est = Arrays.stream(z_chain, start, n_iter).average().orElse(0);

        return new double[]{c_est, A_est, k_est, b_est, z_est};
    }

    private double calcLikelihood(double[] Y1, double[] X1, double[] Z1, double c, double A, double k, double b, double z, double sigma2) {
        double sumLogLik = 0;
        for (int i = 0; i < Y1.length; i++) {
            double mu = (X1[i] < c ? A : k * X1[i] + b) + z * Z1[i];
            sumLogLik += normalDensity(Y1[i], mu, Math.sqrt(sigma2));
        }
        return sumLogLik;
    }

    private double normalDensity(double x, double mean, double sd) {
        return -0.5 * Math.log(2 * Math.PI * sd * sd) - 0.5 * Math.pow((x - mean) / sd, 2);
    }

    private double[] multivariateNormalSample(double[] mean, SimpleMatrix cov) {
        int dim = mean.length;
        double[] normalSamples = new double[dim];
        for (int i = 0; i < dim; i++) {
            normalSamples[i] = normal.sample();
        }
        // Perform Cholesky decomposition
        CholeskyDecomposition_F64<DMatrixRMaj> cholesky = DecompositionFactory_DDRM.chol(dim, true);
        if (!cholesky.decompose(cov.getDDRM())) {
            throw new RuntimeException("Cholesky decomposition failed");
        }

        SimpleMatrix L = new SimpleMatrix(cholesky.getT(null));
        SimpleMatrix result = L.mult(new SimpleMatrix(dim, 1, false, normalSamples)).plus(new SimpleMatrix(dim, 1, false, mean));
        return result.getDDRM().getData();
    }
}
