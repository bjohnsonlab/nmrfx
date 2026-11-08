package org.nmrfx.structure.rna.thermo;

import org.nmrfx.structure.rna.BasePairProbability;

import java.util.ArrayList;
import java.util.List;

import static org.nmrfx.structure.rna.thermo.TurnerParams.*;

/**
 * Base-pair probabilities of an RNA sequence from McCaskill's partition-function algorithm with the
 * Turner 2004 nearest-neighbour energy model at 37 C. Parameters are read from the Nearest Neighbor
 * Database text files (see {@link TurnerParams} and RNATurnerParser2004). The loop model follows the
 * conventions of ViennaRNA's default ({@code RNAfold -p}: dangles = 2, special hairpins on, no
 * pseudoknots, no lonely-pair restriction); with the NNDB values it differs slightly from ViennaRNA's
 * own parameter file (AU/GU end penalty 0.45 instead of 0.5, and a few internal-loop mismatch bonuses).
 *
 *
 * <p>Probabilities are exact for this energy model. Boltzmann weights are scaled per nucleotide to
 * stay within double-precision range for long sequences.
 *
 * <p>Usage: {@code Result r = RnaPartition.fold("GGGAAACCC"); double p = r.probability(0, 8);}
 */
public final class RnaPartition {
    private static final int[][] PAIR_TYPE = new int[5][5];
    private static final String LETTERS = "NACGU";

    static {
        PAIR_TYPE[2][3] = 1; // CG
        PAIR_TYPE[3][2] = 2; // GC
        PAIR_TYPE[3][4] = 3; // GU
        PAIR_TYPE[4][3] = 4; // UG
        PAIR_TYPE[1][4] = 5; // AU
        PAIR_TYPE[4][1] = 6; // UA
    }

    /**
     * Minimum number of unpaired bases in a hairpin loop.
     */
    public static final int MIN_HAIRPIN = 3;
    /**
     * Maximum number of unpaired bases in a bulge or interior loop.
     */
    public static final int MAX_LOOP = 30;
    /**
     * RT at 37 C in kcal/mol (gas constant 1.98717 cal/(mol K)).
     */
    public static final double KT = (37.0 + 273.15) * 1.98717 / 1000.0;

    /**
     * Result of a partition-function calculation.
     *
     * @param sequence       the sequence as given
     * @param probabilities  symmetric n x n matrix, probabilities[r][c] = P(r pairs with c) (0-based);
     *                       the diagonal is 0
     * @param ensembleEnergy ensemble free energy -RT ln Z in kcal/mol
     */
    public record PairEnergyResult(String sequence, double[][] probabilities, double ensembleEnergy) {

        public int length() {
            return probabilities.length;
        }

        public double probability(int i, int j) {
            return probabilities[i][j];
        }

        /**
         * Probability that base r is unpaired.
         */
        public double unpaired(int i) {
            double sum = 0.0;
            for (double p : probabilities[i]) {
                sum += p;
            }
            return Math.max(0.0, 1.0 - sum);
        }

        /**
         * Pairs (r < c) with probability at least cutoff.
         */
        public List<BasePairProbability> pairs(double cutoff) {
            List<BasePairProbability> list = new ArrayList<>();
            int n = probabilities.length;
            for (int i = 0; i < n; i++) {
                for (int j = i + 1; j < n; j++) {
                    if (probabilities[i][j] >= cutoff) {
                        list.add(new BasePairProbability(i, j, probabilities[i][j]));
                    }
                }
            }
            return list;
        }
    }

    public static int baseCode(char c) {
        return switch (Character.toUpperCase(c)) {
            case 'A' -> 1;
            case 'C' -> 2;
            case 'G' -> 3;
            case 'U', 'T' -> 4;
            default -> 0;
        };
    }

    static int[] encode(String sequence) {
        int[] s = new int[sequence.length()];
        for (int i = 0; i < s.length; i++) {
            s[i] = baseCode(sequence.charAt(i));
        }
        return s;
    }


    public static int pairType(int a, int b) {
        return PAIR_TYPE[a][b];
    }

    public static int pairType(char a, char b) {
        return PAIR_TYPE[baseCode(a)][baseCode(b)];
    }

    /**
     * AU/GU closure penalty for a pair type (applies to AU, UA, GU, UG).
     */
    static int terminalPenalty(int type) {
        return type > 2 ? TERMINAL_AU : 0;
    }

    // ------------------------------------------------------------------------------------------
    // Loop energies in dcal/mol (also used by the self-test)

    /**
     * Hairpin closed by (r, c).
     */
    static int hairpinEnergy(int[] s, int i, int j) {
        int type = pairType(s[i], s[j]);
        int u = j - i - 1;
        int e = loopInitiation(HAIRPIN, u);
        if (u == 3 || u == 4 || u == 6) {
            Integer special = (u == 3 ? TRILOOPS : u == 4 ? TETRALOOPS : HEXALOOPS).get(letters(s, i, j));
            if (special != null) {
                return special;
            }
        }
        if (u == 3) {
            return e + terminalPenalty(type);
        }
        return e + MISMATCH_H[type][s[i + 1]][s[j - 1]];
    }

    private static String letters(int[] s, int i, int j) {
        char[] c = new char[j - i + 1];
        for (int k = i; k <= j; k++) {
            c[k - i] = LETTERS.charAt(s[k]);
        }
        return new String(c);
    }

    /**
     * Stack, bulge or interior loop closed by outer pair (r, c) and inner pair (k, l), r < k < l < c.
     */
    static int interiorEnergy(int[] s, int i, int j, int k, int l) {
        int t1 = pairType(s[i], s[j]);
        int t2 = pairType(s[l], s[k]); // inner pair read from inside the loop
        int n1 = k - i - 1;
        int n2 = j - l - 1;
        int nl = Math.max(n1, n2);
        int ns = Math.min(n1, n2);
        if (nl == 0) {
            return STACK[t1][t2];
        }
        if (ns == 0) { // bulge
            int e = loopInitiation(BULGE, nl);
            if (nl == 1) {
                return e + STACK[t1][t2];
            }
            return e + terminalPenalty(t1) + terminalPenalty(t2);
        }
        int si = s[i + 1];
        int sj = s[j - 1];
        int sp = s[k - 1];
        int sq = s[l + 1];
        if (ns == 1) {
            if (nl == 1) {
                return INT11[t1][t2][si][sj];
            }
            if (nl == 2) {
                return n1 == 1 ? INT21[t1][t2][si][sq][sj] : INT21[t2][t1][sq][si][sp];
            }
            return loopInitiation(INTERNAL, nl + 1) + Math.min(MAX_NINIO, (nl - ns) * NINIO)
                    + MISMATCH_1NI[t1][si][sj] + MISMATCH_1NI[t2][sq][sp];
        }
        if (ns == 2) {
            if (nl == 2 && si != 0 && sp != 0 && sq != 0 && sj != 0) {
                return INT22[t1][t2][si][sp][sq][sj];
            }
            if (nl == 3) {
                return INTERNAL[5] + NINIO + MISMATCH_23I[t1][si][sj] + MISMATCH_23I[t2][sq][sp];
            }
        }
        return loopInitiation(INTERNAL, n1 + n2) + Math.min(MAX_NINIO, (nl - ns) * NINIO)
                + MISMATCH_I[t1][si][sj] + MISMATCH_I[t2][sq][sp];
    }

    /**
     * Loop initiation for n unpaired bases; beyond 30, E(30) + LXC ln(n/30) (rounded down as in
     * ViennaRNA's energy evaluation). The partition function never uses bulges or interior loops
     * longer than 30; given structures can contain them.
     */
    static int loopInitiation(int[] table, int n) {
        return n <= 30 ? table[n] : table[30] + (int) (LXC * Math.log(n / 30.0));
    }

    /**
     * Dangle / mismatch contribution of a helix end with neighbours n5 (5' side) and n3 (3' side), -1 if none.
     */
    private static int dangles(int type, int n5, int n3) {
        if (n5 >= 0 && n3 >= 0) {
            return TurnerParams.MISMATCH_EXT[type][n5][n3];
        }
        if (n5 >= 0) {
            return DANGLE5[type][n5];
        }
        if (n3 >= 0) {
            return DANGLE3[type][n3];
        }
        return 0;
    }

    /**
     * Stem (k, l) in the exterior loop.
     */
    static int exteriorStemEnergy(int[] s, int k, int l) {
        int type = pairType(s[k], s[l]);
        int n5 = k > 0 ? s[k - 1] : -1;
        int n3 = l < s.length - 1 ? s[l + 1] : -1;
        return terminalPenalty(type) + dangles(type, n5, n3);
    }

    /**
     * Stem (k, l) inside a multi-branch loop (its neighbours k-1 and l+1 always exist).
     */
    static int multiloopStemEnergy(int[] s, int k, int l) {
        int type = pairType(s[k], s[l]);
        return ML_INTERN + terminalPenalty(type) + MISMATCH_M[type][s[k - 1]][s[l + 1]];
    }

    /**
     * Pair (r, c) closing a multi-branch loop, seen from inside the loop.
     */
    static int multiloopClosingEnergy(int[] s, int i, int j) {
        int type = pairType(s[j], s[i]);
        return ML_CLOSING + ML_INTERN + terminalPenalty(type) + MISMATCH_M[type][s[j - 1]][s[i + 1]];
    }

    // ------------------------------------------------------------------------------------------
    // Decoding probabilities into a structure

    /**
     *
     * @param probabilities symmetric n x n pair probabilities (diagonal ignored), e.g. {@link PairEnergyResult#probabilities()}
     * @param minProb       minimum pair probability (0 for none)
     * @param iterative     repeat on the still-unpaired bases
     * @return pairs {r, c} with r < c, 0-based, sorted by r
     */
    public static List<int[]> decodeStructure(double[][] probabilities, double minProb, boolean iterative) {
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
        List<int[]> pairs = new ArrayList<>();
        for (BasePairProbability bp : decodePartners(probabilities, unpaired, minProb, iterative)) {
            pairs.add(new int[]{bp.r(), bp.c()});
        }
        return pairs;
    }

    /**
     * {@link #decodeStructure(double[][], double, boolean)} applied to a partition-function result.
     */
    public static List<BasePairProbability> decodeStructureToBasePairs(double[][] probabilities, double minProb, boolean iterative) {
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
        return decodePartners(probabilities, unpaired, minProb, iterative);
    }


    /**
     * The decoding rule with explicitly given unpaired probabilities (e.g. for a blend of two models,
     * where unpaired = w * U_model + (1 - w) * U_thermo).
     *
     * @return the pairs (r &lt; c, 0-based) with their probabilities P(r, c), sorted by r
     */
    public static List<BasePairProbability> decodePartners(double[][] probabilities, double[] unpaired, double minProb, boolean iterative) {
        int n = probabilities.length;
        int[] partner = new int[n];
        java.util.Arrays.fill(partner, -1);
        int[] best = new int[n];
        double[] bestProb = new double[n];
        while (true) {
            // each free base's most probable free partner (first one on ties)
            for (int i = 0; i < n; i++) {
                best[i] = -1;
                bestProb[i] = 0.0;
                if (partner[i] >= 0) {
                    continue;
                }
                double[] row = probabilities[i];
                for (int j = 0; j < n; j++) {
                    if (j != i && partner[j] < 0 && row[j] > bestProb[i]) {
                        bestProb[i] = row[j];
                        best[i] = j;
                    }
                }
            }
            boolean added = false;
            for (int i = 0; i < n; i++) {
                int j = best[i];
                if (j < 0 || best[j] != i) {
                    continue; // no candidate, or not each other's top choice
                }
                double p = bestProb[i];
                if (p > minProb && p > unpaired[i] && p > unpaired[j]) {
                    partner[i] = j;
                    added = true;
                }
            }
            if (!added || !iterative) {
                return BasePairProbability.fromPartners(probabilities, partner);
            }
        }
    }

    // ------------------------------------------------------------------------------------------
    // Free energy of a given structure

    /**
     * Default penalty (kcal/mol) per helix that crosses the nested structure: the H-type pseudoknot
     * initiation term of Dirks and Pierce (2003, J Comput Chem 24:1664). Pseudoknot energies are not
     * part of the Turner model, so this is an approximation.
     */
    public static final double DEFAULT_PSEUDOKNOT_PENALTY = 9.6;

    /**
     * Free energy (kcal/mol) of one given secondary structure.
     *
     * @param nested             Turner 2004 energy of the largest pseudoknot-free subset of the scorable
     *                           pairs (exact for that subset)
     * @param crossingHelices    stacking energy of the remaining (pseudoknotted) pairs, grouped into helices,
     *                           including AU/GU end penalties
     * @param pseudoknotPenalty  penalty per crossing helix times their number
     * @param nestedPairs        pairs in the nested subset
     * @param crossingPairs      pairs left out of the nested subset (pseudoknotted)
     * @param crossingHelixCount number of helices formed by the crossing pairs
     * @param unscoredPairs      pairs the model cannot score: non-canonical, fewer than 3 unpaired bases
     *                           between them, or a base already in another pair; ignored
     */
    public record StructureEnergy(double nested, double crossingHelices, double pseudoknotPenalty,
                                  int nestedPairs, int crossingPairs, int crossingHelixCount, int unscoredPairs) {
        /**
         * Total: exact for pseudoknot-free structures, approximate otherwise.
         */
        public double total() {
            return nested + crossingHelices + pseudoknotPenalty;
        }
    }

    /**
     * {@link #structureEnergy(String, int[][], double)} with the default pseudoknot penalty.
     */
    public static StructureEnergy structureEnergy(String sequence, int[][] pairs) {
        return structureEnergy(sequence, pairs, DEFAULT_PSEUDOKNOT_PENALTY);
    }

    /**
     * Free energy of a structure given as 0-based pairs {r, c} (either order; duplicates ignored).
     * Pseudoknot-free structures get the exact Turner 2004 energy of this model. For pseudoknotted
     * structures, the largest pseudoknot-free subset is scored exactly and the remaining pairs are
     * scored as separate helices (stacking + AU/GU end penalties) plus pseudoknotPenalty per helix.
     */
    public static StructureEnergy structureEnergy(String sequence, int[][] pairs, double pseudoknotPenalty) {
        int[] s = encode(sequence);
        int n = s.length;
        int[] partner = new int[n];
        java.util.Arrays.fill(partner, -1);
        int unscored = 0;
        for (int[] pair : pairs) {
            int i = Math.min(pair[0], pair[1]);
            int j = Math.max(pair[0], pair[1]);
            if (i < 0 || j >= n || i == j) {
                throw new IllegalArgumentException("pair (" + pair[0] + ", " + pair[1] + ") out of range for length " + n);
            }
            if (partner[i] == j) {
                continue; // listed twice
            }
            if (partner[i] >= 0 || partner[j] >= 0 || pairType(s[i], s[j]) == 0 || j - i - 1 < MIN_HAIRPIN) {
                unscored++;
                continue;
            }
            partner[i] = j;
            partner[j] = i;
        }
        int[] nested = largestNestedSubset(partner);
        // crossing pairs: scorable pairs not in the nested subset, grouped into stacked helices
        List<int[]> crossing = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            if (partner[i] > i && nested[i] != partner[i]) {
                crossing.add(new int[]{i, partner[i]});
            }
        }
        int crossingEnergy = 0;
        int helices = 0;
        for (int c = 0; c < crossing.size(); c++) {
            int[] pr = crossing.get(c);
            boolean continues = c > 0 && crossing.get(c - 1)[0] == pr[0] - 1 && crossing.get(c - 1)[1] == pr[1] + 1;
            if (continues) {
                int[] prev = crossing.get(c - 1);
                crossingEnergy += STACK[pairType(s[prev[0]], s[prev[1]])][pairType(s[pr[1]], s[pr[0]])];
            } else {
                helices++;
                crossingEnergy += terminalPenalty(pairType(s[pr[0]], s[pr[1]])); // outer end of a new helix
            }
            boolean last = c == crossing.size() - 1 || crossing.get(c + 1)[0] != pr[0] + 1 || crossing.get(c + 1)[1] != pr[1] - 1;
            if (last) {
                crossingEnergy += terminalPenalty(pairType(s[pr[1]], s[pr[0]])); // inner end
            }
        }
        int nestedCount = 0;
        for (int i = 0; i < n; i++) {
            if (nested[i] > i) {
                nestedCount++;
            }
        }
        return new StructureEnergy(nestedStructureEnergy(s, nested) / 100.0, crossingEnergy / 100.0,
                helices * pseudoknotPenalty, nestedCount, crossing.size(), helices, unscored);
    }

    /**
     * Largest pseudoknot-free subset of a pair table (most pairs; ties keep the outer pair), as a new
     * partner table. O(n^2) dynamic programming over intervals.
     */
    static int[] largestNestedSubset(int[] partner) {
        int n = partner.length;
        int[][] best = new int[n + 1][n + 1]; // best[r][c+1]: most pairs within r..c
        for (int i = n - 1; i >= 0; i--) {
            for (int j = i; j < n; j++) {
                int v = best[i + 1][j + 1]; // r unpaired
                int p = partner[i];
                if (p > i && p <= j) {
                    v = Math.max(v, 1 + best[i + 1][p] + best[p + 1][j + 1]);
                }
                best[i][j + 1] = v;
            }
        }
        int[] out = new int[n];
        java.util.Arrays.fill(out, -1);
        java.util.ArrayDeque<int[]> stack = new java.util.ArrayDeque<>();
        stack.push(new int[]{0, n - 1});
        while (!stack.isEmpty()) {
            int[] seg = stack.pop();
            int i = seg[0];
            int j = seg[1];
            if (i > j) {
                continue;
            }
            int p = partner[i];
            if (p > i && p <= j && best[i][j + 1] == 1 + best[i + 1][p] + best[p + 1][j + 1]) {
                out[i] = p;
                out[p] = i;
                stack.push(new int[]{i + 1, p - 1});
                stack.push(new int[]{p + 1, j});
            } else {
                stack.push(new int[]{i + 1, j});
            }
        }
        return out;
    }

    /**
     * Free energy (dcal/mol) of a pseudoknot-free structure given as a partner table (-1 = unpaired).
     */
    static int nestedStructureEnergy(int[] s, int[] pt) {
        int e = 0;
        int i = 0;
        while (i < s.length) {
            if (pt[i] > i) {
                e += exteriorStemEnergy(s, i, pt[i]);
                e += loopEnergy(s, pt, i, pt[i]);
                i = pt[i] + 1;
            } else {
                i++;
            }
        }
        return e;
    }

    /**
     * Energy of the loop closed by (r, c) plus everything nested inside it.
     */
    private static int loopEnergy(int[] s, int[] pt, int i, int j) {
        int branches = 0;
        int unpaired = 0;
        int firstK = -1;
        int inner = 0;
        int k = i + 1;
        while (k < j) {
            if (pt[k] > k) {
                branches++;
                if (firstK < 0) {
                    firstK = k;
                }
                inner += loopEnergy(s, pt, k, pt[k]);
                k = pt[k] + 1;
            } else {
                unpaired++;
                k++;
            }
        }
        if (branches == 0) {
            return hairpinEnergy(s, i, j);
        }
        if (branches == 1) {
            return interiorEnergy(s, i, j, firstK, pt[firstK]) + inner;
        }
        int e = multiloopClosingEnergy(s, i, j) + unpaired * ML_BASE;
        k = i + 1;
        while (k < j) {
            if (pt[k] > k) {
                e += multiloopStemEnergy(s, k, pt[k]);
                k = pt[k] + 1;
            } else {
                k++;
            }
        }
        return e + inner;
    }

    // ------------------------------------------------------------------------------------------
    // Boltzmann factors of integer energies (dcal/mol), tabulated

    private static final int BOLTZ_MIN = -10000;
    private static final int BOLTZ_MAX = 20000;
    private static final double[] BOLTZ = new double[BOLTZ_MAX - BOLTZ_MIN + 1];

    static {
        for (int e = BOLTZ_MIN; e <= BOLTZ_MAX; e++) {
            BOLTZ[e - BOLTZ_MIN] = Math.exp(-e / 100.0 / KT);
        }
    }

    static double boltzmann(int dcal) {
        if (dcal >= INF) {
            return 0.0;
        }
        if (dcal >= BOLTZ_MIN && dcal <= BOLTZ_MAX) {
            return BOLTZ[dcal - BOLTZ_MIN];
        }
        return Math.exp(-dcal / 100.0 / KT);
    }

    // ------------------------------------------------------------------------------------------

    /**
     * Compute base-pair probabilities for a sequence (A, C, G, U/T; other letters never pair).
     */
    public static PairEnergyResult fold(String sequence) {
        int n = sequence.length();
        int[] s = encode(sequence);
        // Per-nucleotide scaling keeps the partition functions within double range; start from a
        // typical free energy per nucleotide and re-scale from the measured value if needed.
        double energyPerNt = -0.35;
        for (int attempt = 0; attempt < 8; attempt++) {
            RnaPartition pf = new RnaPartition(sequence, s, energyPerNt);
            double logZ = Math.log(pf.z);
            if (Double.isFinite(logZ) && Math.abs(logZ) < 400.0) {
                return pf.result();
            }
            if (Double.isFinite(logZ) && n > 0) {
                energyPerNt = -KT * (logZ + n * Math.log(pf.scalePerNt)) / n;
            } else {
                energyPerNt = logZ > 0 || Double.isNaN(logZ) ? energyPerNt - 1.0 : energyPerNt + 1.0;
            }
        }
        throw new ArithmeticException("partition function out of range for sequence of length " + n);
    }

    private final String sequence;
    private final int n;
    private final int[] s;
    private final double scalePerNt;
    private final double[] scale;      // scale[k] = scalePerNt^-k
    private final double[] mlBase;     // weight of k unpaired bases inside a multi-branch loop, scaled

    // Inside partition functions for the subsequence r..c (scaled by scale[c - r + 1]):
    private final double[][] qb;   // r and c pair with each other
    private final double[][] qm1;  // exactly one stem in a multi-branch loop, starting at r, ending at or before c
    private final double[][] qm;   // at least one stem in a multi-branch loop
    private final double[] q5;     // q5[c]: exterior loop of the prefix of length c
    private double z;

    private RnaPartition(String sequence, int[] s, double energyPerNt) {
        this.sequence = sequence;
        this.s = s;
        this.n = s.length;
        this.scalePerNt = Math.exp(-energyPerNt / KT);
        scale = new double[n + 2];
        mlBase = new double[n + 2];
        double expMlBase = boltzmann(ML_BASE);
        scale[0] = 1.0;
        mlBase[0] = 1.0;
        for (int k = 1; k < scale.length; k++) {
            scale[k] = scale[k - 1] / scalePerNt;
            mlBase[k] = mlBase[k - 1] * expMlBase / scalePerNt;
        }
        qb = new double[n][n];
        qm1 = new double[n][n];
        qm = new double[n][n];
        q5 = new double[n + 1];
        inside();
    }

    private int type(int i, int j) {
        return PAIR_TYPE[s[i]][s[j]];
    }

    /**
     * Boltzmann factor of the hairpin closed by (r, c), unscaled (loops over 30 extrapolated without rounding).
     */
    private double hairpinWeight(int i, int j) {
        int u = j - i - 1;
        if (u <= 30) {
            return boltzmann(hairpinEnergy(s, i, j));
        }
        double e = HAIRPIN[30] + LXC * Math.log(u / 30.0) + MISMATCH_H[type(i, j)][s[i + 1]][s[j - 1]];
        return Math.exp(-e / 100.0 / KT);
    }

    // ------------------------------------------------------------------------------------------
    // Inside pass

    private void inside() {
        for (int d = MIN_HAIRPIN + 1; d < n; d++) {
            for (int i = 0; i + d < n; i++) {
                int j = i + d;
                if (type(i, j) != 0) {
                    double v = hairpinWeight(i, j) * scale[d + 1];
                    // stacks, bulges and interior loops with inner pair (k, l)
                    int kMax = Math.min(i + MAX_LOOP + 1, j - MIN_HAIRPIN - 2);
                    for (int k = i + 1; k <= kMax; k++) {
                        int l1 = k - i - 1;
                        int lMin = Math.max(k + MIN_HAIRPIN + 1, j - 1 - (MAX_LOOP - l1));
                        for (int l = j - 1; l >= lMin; l--) {
                            if (qb[k][l] == 0.0) {
                                continue;
                            }
                            v += boltzmann(interiorEnergy(s, i, j, k, l)) * qb[k][l] * scale[(k - i) + (j - l)];
                        }
                    }
                    // multi-branch loop closed by (r, c): at least two stems inside
                    double ml = 0.0;
                    for (int u = i + MIN_HAIRPIN + 3; u <= j - MIN_HAIRPIN - 2; u++) {
                        ml += qm[i + 1][u - 1] * qm1[u][j - 1];
                    }
                    if (ml != 0.0) {
                        v += ml * boltzmann(multiloopClosingEnergy(s, i, j)) * scale[2];
                    }
                    qb[i][j] = v;
                }
                // Multi-branch loop pieces only ever lie strictly inside a closing pair.
                if (i == 0 || j == n - 1) {
                    continue;
                }
                // one stem starting at r, with unpaired bases after it up to c
                double v1 = 0.0;
                for (int l = i + MIN_HAIRPIN + 1; l <= j; l++) {
                    if (qb[i][l] != 0.0) {
                        v1 += qb[i][l] * boltzmann(multiloopStemEnergy(s, i, l)) * mlBase[j - l];
                    }
                }
                qm1[i][j] = v1;
                // one or more stems: unpaired prefix or more stems before the last stem (starting at u)
                double vm = 0.0;
                for (int u = i; u <= j - MIN_HAIRPIN - 1; u++) {
                    double before = mlBase[u - i] + (u > i ? qm[i][u - 1] : 0.0);
                    vm += before * qm1[u][j];
                }
                qm[i][j] = vm;
            }
        }
        // exterior loop
        q5[0] = 1.0;
        for (int j = 1; j <= n; j++) {
            double v = q5[j - 1] * scale[1];
            int e = j - 1;
            for (int k = 0; k <= e - MIN_HAIRPIN - 1; k++) {
                if (qb[k][e] != 0.0) {
                    v += q5[k] * qb[k][e] * boltzmann(exteriorStemEnergy(s, k, e));
                }
            }
            q5[j] = v;
        }
        z = q5[n];
    }

    // ------------------------------------------------------------------------------------------
    // Outside pass: the derivative of Z with respect to every inside quantity, obtained by
    // running each inside recursion in reverse. P(r, c) = qb[r][c] * qbHat[r][c] / Z.

    private PairEnergyResult result() {
        double[][] qbHat = new double[n][n];
        double[][] qm1Hat = new double[n][n];
        double[][] qmHat = new double[n][n];
        double[] q5Hat = new double[n + 1];

        q5Hat[n] = 1.0;
        for (int j = n; j >= 1; j--) {
            double h = q5Hat[j];
            q5Hat[j - 1] += h * scale[1];
            int e = j - 1;
            for (int k = 0; k <= e - MIN_HAIRPIN - 1; k++) {
                if (qb[k][e] != 0.0) {
                    double w = boltzmann(exteriorStemEnergy(s, k, e));
                    q5Hat[k] += h * qb[k][e] * w;
                    qbHat[k][e] += h * q5[k] * w;
                }
            }
        }

        double[][] p = new double[n][n];
        for (int d = n - 1; d >= MIN_HAIRPIN + 1; d--) {
            for (int i = 0; i + d < n; i++) {
                int j = i + d;
                // qm[r][c]
                double h = qmHat[i][j];
                if (h != 0.0) {
                    for (int u = i; u <= j - MIN_HAIRPIN - 1; u++) {
                        double before = mlBase[u - i] + (u > i ? qm[i][u - 1] : 0.0);
                        qm1Hat[u][j] += h * before;
                        if (u > i) {
                            qmHat[i][u - 1] += h * qm1[u][j];
                        }
                    }
                }
                // qm1[r][c]
                h = qm1Hat[i][j];
                if (h != 0.0) {
                    for (int l = i + MIN_HAIRPIN + 1; l <= j; l++) {
                        if (qb[i][l] != 0.0) {
                            qbHat[i][l] += h * boltzmann(multiloopStemEnergy(s, i, l)) * mlBase[j - l];
                        }
                    }
                }
                // qb[r][c]
                h = qbHat[i][j];
                if (h == 0.0 || qb[i][j] == 0.0) {
                    continue;
                }
                p[i][j] = p[j][i] = qb[i][j] * h / z;
                int kMax = Math.min(i + MAX_LOOP + 1, j - MIN_HAIRPIN - 2);
                for (int k = i + 1; k <= kMax; k++) {
                    int l1 = k - i - 1;
                    int lMin = Math.max(k + MIN_HAIRPIN + 1, j - 1 - (MAX_LOOP - l1));
                    for (int l = j - 1; l >= lMin; l--) {
                        if (qb[k][l] == 0.0) {
                            continue;
                        }
                        qbHat[k][l] += h * boltzmann(interiorEnergy(s, i, j, k, l)) * scale[(k - i) + (j - l)];
                    }
                }
                double c = h * boltzmann(multiloopClosingEnergy(s, i, j)) * scale[2];
                for (int u = i + MIN_HAIRPIN + 3; u <= j - MIN_HAIRPIN - 2; u++) {
                    qmHat[i + 1][u - 1] += c * qm1[u][j - 1];
                    qm1Hat[u][j - 1] += c * qm[i + 1][u - 1];
                }
            }
        }
        double ensembleEnergy = -KT * (Math.log(z) + n * Math.log(scalePerNt));
        return new PairEnergyResult(sequence, p, ensembleEnergy);
    }
}
