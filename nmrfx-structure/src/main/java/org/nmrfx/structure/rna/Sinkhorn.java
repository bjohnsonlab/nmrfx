package org.nmrfx.structure.rna;

import org.nmrfx.structure.rna.thermo.RnaPartition;

import java.util.Arrays;

/**
 * Log-domain Sinkhorn normalization as done by the network's SinkhornMatchingLayer (unet_sink_pt12.py),
 * with an optional experimental bias (e.g. from SHAPE or NMR) added to the logits first.
 * <p>
 * The input is an n x n score matrix (logits) whose entry (i, j), i != j, scores bases i and j pairing
 * and whose diagonal entry (i, i) scores base i being unpaired. After symmetrizing it, adding the
 * diagonal bias and excluding the short-range pairs 1 <= |i - j| <= excludeSuperdiagonals, the
 * iterations scale rows and columns until every base's row sums to 1 over {partners, unpaired}.
 * The result holds the pair probabilities (diagonal zeroed) and the unpaired probabilities separately,
 * as {@link RnaPartition} does, so it can go straight to the decoders.
 * <p>
 * A bias B adds to the logits, which multiplies each entry's weight by exp(B) before normalization:
 * B = -dG / RT for a pseudo-energy dG in kcal/mol. Positive values favour the pair (or, on the
 * diagonal, being unpaired); large negative values effectively forbid it. Two ways to use it:
 * <ul>
 *     <li>{@link #normalize(double[][], double[][], double[])}: on the network's raw logits (the ONNX
 *     model exported up to the Sinkhorn input), with {@link #forModel(double)} reproducing the layer;</li>
 *     <li>{@link #reweight}: on any probability matrix (the network's, RnaPartition's or the blend of
 *     both). Sinkhorn of log P gives back P, so Sinkhorn of log P + B is P updated with the data.</li>
 * </ul>
 * Adding a constant to all of row i and column i does not change the result, so a per-base term can
 * be given either on the diagonal or on the pairs: an unpaired bias b_i is the same as subtracting
 * (b_i + b_j) / 2 from every pair logit (i, j). See {@link #unpairedBias(double[], double)}.
 */
public final class Sinkhorn {

    /** The layer's settings in unet_sink_pt12.py: sinkhorn_iters (config, default 50), exclude_superdiagonals=3. */
    public static final int DEFAULT_ITERATIONS = 50;
    public static final int DEFAULT_EXCLUDE_SUPERDIAGONALS = 3;

    /**
     * Normalized probabilities.
     *
     * @param probabilities n x n symmetric pair probabilities, zero on the diagonal and at excluded pairs
     * @param unpaired      probability that each base is unpaired
     * @param iterations    iterations run
     * @param marginalError largest |row sum - 1| over the bases, unpaired included
     */
    public record Result(double[][] probabilities, double[] unpaired, int iterations, double marginalError) {
    }

    private final int iterations;
    private final int excludeSuperdiagonals;
    private final double diagonalBias;
    private final double tolerance;

    /**
     * @param iterations            maximum number of iterations
     * @param excludeSuperdiagonals pairs with 1 <= |i - j| <= this are excluded
     * @param diagonalBias          added to the diagonal logits (the layer's diagonal_bias)
     * @param tolerance             stop when the largest row-sum error is below this; 0 runs all
     *                              iterations, as the layer does
     */
    public Sinkhorn(int iterations, int excludeSuperdiagonals, double diagonalBias, double tolerance) {
        if (iterations < 1 || excludeSuperdiagonals < 0 || tolerance < 0.0) {
            throw new IllegalArgumentException("need iterations >= 1, excludeSuperdiagonals >= 0, tolerance >= 0");
        }
        this.iterations = iterations;
        this.excludeSuperdiagonals = excludeSuperdiagonals;
        this.diagonalBias = diagonalBias;
        this.tolerance = tolerance;
    }

    /** The trained layer: 50 fixed iterations, |i - j| <= 3 excluded, the given diagonal_bias (config, default 0). */
    public static Sinkhorn forModel(double diagonalBias) {
        return new Sinkhorn(DEFAULT_ITERATIONS, DEFAULT_EXCLUDE_SUPERDIAGONALS, diagonalBias, 0.0);
    }

    /**
     * Settings for {@link #reweight}: run to convergence (a strong bias, such as an NMR constraint,
     * can need more than 50 iterations), no diagonal bias.
     */
    public static Sinkhorn forReweighting() {
        return new Sinkhorn(2000, DEFAULT_EXCLUDE_SUPERDIAGONALS, 0.0, 1e-8);
    }

    /** {@link #normalize(double[][], double[][], double[])} without a bias. */
    public Result normalize(double[][] logits) {
        return normalize(logits, null, null);
    }

    /**
     * Normalizes logits plus an experimental bias.
     *
     * @param logits       n x n scores (need not be symmetric; it is symmetrized as in the layer)
     * @param pairBias     n x n bias added to the logits, same convention (diagonal = unpaired); null for none
     * @param unpairedBias per-base bias added to the diagonal; null for none
     */
    public Result normalize(double[][] logits, double[][] pairBias, double[] unpairedBias) {
        int n = logits.length;
        checkSquare(logits, n, "logits");
        if (pairBias != null) {
            checkSquare(pairBias, n, "pairBias");
        }
        if (unpairedBias != null && unpairedBias.length != n) {
            throw new IllegalArgumentException("unpairedBias has length " + unpairedBias.length + ", expected " + n);
        }
        double[][] s = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double value;
                if (i == j) {
                    value = logits[i][i] + diagonalBias;
                    if (pairBias != null) {
                        value += pairBias[i][i];
                    }
                    if (unpairedBias != null) {
                        value += unpairedBias[i];
                    }
                } else if (Math.abs(i - j) <= excludeSuperdiagonals) {
                    value = Double.NEGATIVE_INFINITY;
                } else {
                    value = 0.5 * (logits[i][j] + logits[j][i]);
                    if (pairBias != null) {
                        value += 0.5 * (pairBias[i][j] + pairBias[j][i]);
                    }
                }
                if (Double.isNaN(value)) {
                    throw new IllegalArgumentException("NaN score at (" + i + ", " + j + ")");
                }
                s[i][j] = value;
            }
        }
        return iterate(s);
    }

    /**
     * Updates probabilities with an experimental bias: Sinkhorn of log P + bias, with P's diagonal
     * taken from unpaired. With no bias (and P consistent, every base summing to 1) it returns P.
     * Use {@link #forReweighting()}; a diagonal bias set on this instance is applied too.
     *
     * @param probabilities n x n pair probabilities (diagonal ignored)
     * @param unpaired      per-base unpaired probability; null for max(0, 1 - row sum)
     * @param pairBias      as in {@link #normalize(double[][], double[][], double[])}; null for none
     * @param unpairedBias  as there; null for none
     * @param floor         probabilities below this are raised to it before the log, so a bias can bring
     *                      back pairs P gives (almost) no chance; 0 keeps P's zeros as impossible
     */
    public Result reweight(double[][] probabilities, double[] unpaired, double[][] pairBias, double[] unpairedBias,
                           double floor) {
        int n = probabilities.length;
        checkSquare(probabilities, n, "probabilities");
        double[] u = unpaired != null ? unpaired : unpairedFromRows(probabilities);
        if (u.length != n) {
            throw new IllegalArgumentException("unpaired has length " + u.length + ", expected " + n);
        }
        double[][] logits = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double p = i == j ? u[i] : probabilities[i][j];
                logits[i][j] = Math.log(Math.max(p, floor));
            }
        }
        return normalize(logits, pairBias, unpairedBias);
    }

    /**
     * Per-nucleotide SHAPE pseudo-energies (Deigan et al. 2009): dG_i = slope * ln(reactivity_i + 1) + intercept
     * kcal/mol, the cost of base i being paired. Negative reactivities count as 0; NaN marks missing data
     * and gives 0. RNAstructure's defaults are slope 2.6, intercept -0.8.
     */
    public static double[] shapePseudoEnergy(double[] reactivity, double slope, double intercept) {
        double[] dg = new double[reactivity.length];
        for (int i = 0; i < dg.length; i++) {
            double r = reactivity[i];
            dg[i] = Double.isNaN(r) ? 0.0 : slope * Math.log(Math.max(r, 0.0) + 1.0) + intercept;
        }
        return dg;
    }

    /**
     * Unpaired bias for per-base pairing costs: b_i = scale * dG_i / RT. This is the same as lowering the
     * logits of every pair (i, j) by scale * (dG_i + dG_j) / (2 RT); since the symmetric matrix holds each
     * pair twice, a pair's weight changes by exp(-scale * (dG_i + dG_j) / RT), as for pseudo-energies
     * dG_i and dG_j. The network was not trained with such data, so tune scale on RNAs with known
     * structures (1 treats the logits as being in units of RT).
     */
    public static double[] unpairedBias(double[] pairingCost, double scale) {
        double[] b = new double[pairingCost.length];
        for (int i = 0; i < b.length; i++) {
            b[i] = scale * pairingCost[i] / RnaPartition.KT;
        }
        return b;
    }

    /**
     * Sets the bias of pair (i, j) in both triangles, e.g. +10 for a pair seen by NMR (an imino-imino
     * NOE) or -10 to rule one out.
     */
    public static void setPairBias(double[][] pairBias, int i, int j, double value) {
        pairBias[i][j] = value;
        pairBias[j][i] = value;
    }

    private Result iterate(double[][] s) {
        int n = s.length;
        double[] u = new double[n];
        double[] v = new double[n];
        double[] colMax = new double[n];
        double[] colSum = new double[n];
        int done = 0;
        for (int it = 0; it < iterations; it++) {
            for (int i = 0; i < n; i++) {
                u[i] = -logSumExp(s[i], v);
            }
            // columns: logsumexp over i of s[i][j] + u[i], in row-major order
            Arrays.fill(colMax, Double.NEGATIVE_INFINITY);
            Arrays.fill(colSum, 0.0);
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    colMax[j] = Math.max(colMax[j], s[i][j] + u[i]);
                }
            }
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    if (colMax[j] != Double.NEGATIVE_INFINITY) {
                        colSum[j] += Math.exp(s[i][j] + u[i] - colMax[j]);
                    }
                }
            }
            for (int j = 0; j < n; j++) {
                v[j] = colMax[j] == Double.NEGATIVE_INFINITY ? 0.0 : -(colMax[j] + Math.log(colSum[j]));
            }
            done = it + 1;
            if (tolerance > 0.0 && rowError(s, u, v) < tolerance) {
                break;
            }
        }

        // probabilities, symmetrized as in the layer; the diagonal becomes the unpaired probability
        double[][] p = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                p[i][j] = Math.exp(s[i][j] + u[i] + v[j]);
            }
        }
        double[] unpaired = new double[n];
        double error = 0.0;
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double sym = 0.5 * (p[i][j] + p[j][i]);
                p[i][j] = sym;
                p[j][i] = sym;
            }
        }
        for (int i = 0; i < n; i++) {
            double sum = 0.0;
            for (int j = 0; j < n; j++) {
                sum += p[i][j];
            }
            error = Math.max(error, Math.abs(sum - 1.0));
            unpaired[i] = p[i][i];
            p[i][i] = 0.0;
        }
        return new Result(p, unpaired, done, error);
    }

    /** Largest |row sum - 1| of exp(s + u + v) (the columns are exact right after the v update). */
    private static double rowError(double[][] s, double[] u, double[] v) {
        double error = 0.0;
        for (int i = 0; i < s.length; i++) {
            double sum = 0.0;
            for (int j = 0; j < s.length; j++) {
                sum += Math.exp(s[i][j] + u[i] + v[j]);
            }
            error = Math.max(error, Math.abs(sum - 1.0));
        }
        return error;
    }

    /** -u_i: logsumexp over j of row[j] + v[j]; 0 for a row with no allowed entry. */
    private static double logSumExp(double[] row, double[] v) {
        double max = Double.NEGATIVE_INFINITY;
        for (int j = 0; j < row.length; j++) {
            max = Math.max(max, row[j] + v[j]);
        }
        if (max == Double.NEGATIVE_INFINITY) {
            return 0.0;
        }
        double sum = 0.0;
        for (int j = 0; j < row.length; j++) {
            sum += Math.exp(row[j] + v[j] - max);
        }
        return max + Math.log(sum);
    }

    private static double[] unpairedFromRows(double[][] probabilities) {
        int n = probabilities.length;
        double[] unpaired = new double[n];
        for (int i = 0; i < n; i++) {
            double sum = 0.0;
            for (int j = 0; j < n; j++) {
                if (j != i) {
                    sum += probabilities[i][j];
                }
            }
            unpaired[i] = Math.max(0.0, 1.0 - sum);
        }
        return unpaired;
    }

    private static void checkSquare(double[][] m, int n, String name) {
        for (double[] row : m) {
            if (row.length != n) {
                throw new IllegalArgumentException(name + " must be " + n + " x " + n);
            }
        }
    }
}
