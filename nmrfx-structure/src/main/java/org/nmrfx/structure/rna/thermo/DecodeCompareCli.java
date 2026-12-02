package org.nmrfx.structure.rna.thermo;

import org.nmrfx.structure.rna.BasePairProbability;
import org.nmrfx.structure.rna.MatchingDecoder;

import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Random;
import java.util.Set;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;

/**
 * Compares the mutual-best, iterative and maximum-weight-matching decoders.
 * <pre>
 *   java -cp java/build:jgrapht-core-1.5.2.jar:jheaps-0.14.jar rnapartition.DecodeCompareCli \
 *       -test datasets/bpRNAnew.txt [-bpp datasets/bpRNAnew.txt.bpp] [-min_prob 0] [-weights log] [-gammas 1] \
 *       [-split all|half1|half2] [-max_length 512] [-threads 8] [-out compare.tsv]
 *       Per-sequence precision, recall and F1 against the known structure for each decoder (test
 *       file: SEQUENCE;r,c,r,c,...). Probabilities come from the -bpp file (as written by
 *       RnaPartitionCli or any model) or, without one, from folding each sequence.
 *       -weights takes one or more comma-separated edge weightings for the matching decoder (log,
 *       mea, centroid; see MatchingDecoder.Weighting) and -gammas one or more gamma values; every
 *       combination is run and the best by mean F1 is marked. Choose on one half, report on the other:
 *           ... -split half1 -weights log,mea,centroid -gammas 0.5,1,1.5,2,3,4,6   (pick)
 *           ... -split half2 -weights <best> -gammas <best>                       (report)
 *       Useful gamma ranges differ: log about 0.8-3, mea about 1-8, centroid about 0.5-8.
 *       The halves are the same sequences as evaluate_structures.py -split (alternate usable
 *       sequences, after the same filtering). The log-likelihood gain is always the plain one
 *       (gamma = 1), so the decoders stay comparable.
 *   java ... rnapartition.DecodeCompareCli selftest [count] [maxLength]
 *       Random probability matrices: checks the matching against brute-force enumeration of every
 *       structure and that it never scores below the mutual or iterative decoders, for the
 *       log-likelihood weighting with gamma = 1 and for every weighting with a random gamma.
 * </pre>
 * Mean precision, recall and F1 follow evaluate_structures.py (no true and no predicted pairs
 * scores 1), but all true pairs are counted, including any closer than 4 positions; pooled F1
 * uses the summed counts.
 */
public final class DecodeCompareCli {

    private DecodeCompareCli() {
    }

    public static void main(String[] args) throws Exception {
        if (args.length > 0 && args[0].equals("selftest")) {
            selfTest(args.length > 1 ? Integer.parseInt(args[1]) : 2000, args.length > 2 ? Integer.parseInt(args[2]) : 12);
            return;
        }
        String test = null, bpp = null, out = null, split = "all";
        double minProb = 0.0;
        double[] gammas = {1.0};
        List<MatchingDecoder.Weighting> weightings = List.of(MatchingDecoder.Weighting.LOG_LIKELIHOOD);
        int maxLength = 512;
        int threads = Runtime.getRuntime().availableProcessors();
        for (int k = 0; k < args.length; k++) {
            switch (args[k]) {
                case "-test" -> test = args[++k];
                case "-bpp" -> bpp = args[++k];
                case "-out" -> out = args[++k];
                case "-min_prob" -> minProb = Double.parseDouble(args[++k]);
                case "-gamma", "-gammas" -> gammas = java.util.Arrays.stream(args[++k].split(","))
                        .map(String::strip).filter(v -> !v.isEmpty()).mapToDouble(Double::parseDouble).toArray();
                case "-weights", "-weighting" -> weightings = java.util.Arrays.stream(args[++k].split(","))
                        .filter(v -> !v.isBlank()).map(MatchingDecoder.Weighting::parse).distinct().toList();
                case "-split" -> split = args[++k];
                case "-max_length" -> maxLength = Integer.parseInt(args[++k]);
                case "-threads" -> threads = Integer.parseInt(args[++k]);
                default -> throw new IllegalArgumentException("unknown option " + args[k]);
            }
        }
        if (test == null || !List.of("all", "half1", "half2").contains(split) || gammas.length == 0 || weightings.isEmpty()) {
            System.err.println("usage: -test FILE [-bpp FILE] [-min_prob P] [-weights log,mea,centroid] [-gammas G1,G2,...]"
                    + " [-split all|half1|half2]"
                    + " [-max_length N] [-threads N] [-out FILE] | selftest [count] [maxLength]");
            System.exit(2);
        }
        for (double g : gammas) {
            if (!(g > 0.0)) {
                throw new IllegalArgumentException("gamma must be positive: " + g);
            }
        }
        List<Variant> variants = new ArrayList<>();
        for (MatchingDecoder.Weighting w : weightings) {
            for (double g : gammas) {
                variants.add(new Variant(w, g));
            }
        }
        compare(test, bpp, minProb, variants, split, maxLength, threads, out);
    }

    // ------------------------------------------------------------------------------------------

    record Entry(int line, String sequence, Set<Long> truePairs) {
    }

    /** One matching decoder setting. */
    record Variant(MatchingDecoder.Weighting weighting, double gamma) {
        String name() {
            return String.format(Locale.ROOT, "%s g=%.3g", weighting.label(), gamma);
        }

        String column() {
            return String.format(Locale.ROOT, "%s_g%.3g", weighting.label(), gamma);
        }
    }

    /** Per decoder (mutual, iterative, then the matching variants). */
    record Outcome(int length, int truePairs, int[] predicted, int[] tp, double[] weight, long[] nanos) {
        double f1(int d) {
            int fp = predicted[d] - tp[d], fn = truePairs - tp[d];
            return tp[d] + fp + fn == 0 ? 1.0 : 2.0 * tp[d] / (2.0 * tp[d] + fp + fn);
        }

        double precision(int d) {
            if (predicted[d] == 0) {
                return truePairs == 0 ? 1.0 : 0.0;
            }
            return (double) tp[d] / predicted[d];
        }

        double recall(int d) {
            if (truePairs == 0) {
                return predicted[d] == 0 ? 1.0 : 0.0;
            }
            return (double) tp[d] / truePairs;
        }
    }

    /**
     * Reads the test file with the same rules as read_test_file in evaluate_structures.py (lines
     * without ';', longer than maxLength, or with malformed pairs are skipped), so -split selects the
     * same sequences: half1 = 1st, 3rd, ... usable sequence; half2 = 2nd, 4th, ...
     */
    static List<Entry> readTestFile(String test, int maxLength, String split) throws IOException {
        List<Entry> entries = new ArrayList<>();
        List<String> lines = Files.readAllLines(Path.of(test));
        for (int lineNo = 1; lineNo <= lines.size(); lineNo++) {
            String line = lines.get(lineNo - 1).strip();
            if (line.isEmpty() || line.startsWith("#") || !line.contains(";")) {
                continue;
            }
            String seq = normalize(line.substring(0, line.indexOf(';')));
            if (seq.length() > maxLength) {
                continue;
            }
            List<Integer> values = new ArrayList<>();
            boolean bad = false;
            for (String v : line.substring(line.indexOf(';') + 1).replace(" ", "").split(",")) {
                if (!v.isEmpty()) {
                    try {
                        values.add(Integer.parseInt(v));
                    } catch (NumberFormatException e) {
                        bad = true;
                        break;
                    }
                }
            }
            if (bad || values.size() % 2 != 0) {
                continue;
            }
            Set<Long> pairs = new HashSet<>();
            for (int k = 0; k < values.size(); k += 2) {
                int i = values.get(k), j = values.get(k + 1);
                if (i < 0 || j < 0 || i >= seq.length() || j >= seq.length() || i == j) {
                    bad = true;
                    break;
                }
                pairs.add(key(Math.min(i, j), Math.max(i, j)));
            }
            if (!bad) {
                entries.add(new Entry(lineNo, seq, pairs));
            }
        }
        if (split.equals("all")) {
            return entries;
        }
        int keep = split.equals("half1") ? 0 : 1;
        List<Entry> half = new ArrayList<>();
        for (int k = keep; k < entries.size(); k += 2) {
            half.add(entries.get(k));
        }
        return half;
    }

    static void compare(String test, String bpp, double minProb, List<Variant> variants, String split, int maxLength,
                        int threads, String out) throws Exception {
        List<Entry> entries = readTestFile(test, maxLength, split);
        java.util.Map<String, double[][]> table = bpp == null ? null : readBpp(Path.of(bpp));
        if (table != null) {
            long missing = entries.stream().filter(e -> !table.containsKey(e.sequence())).count();
            if (missing > 0) {
                throw new IllegalStateException(missing + " sequences of " + test + " are missing from " + bpp);
            }
        }
        String[] names = new String[2 + variants.size()];
        String[] columns = new String[names.length];
        names[0] = columns[0] = "mutual";
        names[1] = columns[1] = "iterative";
        for (int v = 0; v < variants.size(); v++) {
            names[2 + v] = "matching " + variants.get(v).name();
            columns[2 + v] = variants.get(v).column();
        }
        Outcome[] results = new Outcome[entries.size()];
        try (ForkJoinPool pool = new ForkJoinPool(threads)) {
            pool.submit(() -> IntStream.range(0, entries.size()).parallel().forEach(k -> {
                Entry e = entries.get(k);
                double[][] p = table != null ? table.get(e.sequence()) : RnaPartition.fold(e.sequence()).probabilities();
                results[k] = evaluate(p, e.truePairs(), minProb, variants);
            })).get();
        }

        int n = results.length;
        int nd = names.length;
        double[] meanF1 = new double[nd], meanP = new double[nd], meanR = new double[nd];
        double[] meanWeight = new double[nd], meanPairs = new double[nd];
        long[] tpSum = new long[nd], predSum = new long[nd], nanos = new long[nd];
        long trueSum = 0;
        for (Outcome r : results) {
            trueSum += r.truePairs();
            for (int d = 0; d < nd; d++) {
                meanF1[d] += r.f1(d) / n;
                meanP[d] += r.precision(d) / n;
                meanR[d] += r.recall(d) / n;
                meanWeight[d] += r.weight()[d] / n;
                meanPairs[d] += (double) r.predicted()[d] / n;
                tpSum[d] += r.tp()[d];
                predSum[d] += r.predicted()[d];
                nanos[d] += r.nanos()[d];
            }
        }
        int best = 2;
        for (int d = 3; d < nd; d++) {
            if (meanF1[d] > meanF1[best] + 1e-12) {
                best = d;
            }
        }
        System.out.printf(Locale.ROOT, "%s: %d sequences (%s), probabilities from %s, min_prob %.3g%n",
                test, n, split.equals("all") ? "all usable" : split + " of the usable sequences",
                bpp == null ? "folding (RnaPartition)" : bpp, minProb);
        System.out.println("  decoder                     precision  recall  mean F1  pooled F1  pairs/seq  log-lik gain/seq  time (ms)");
        for (int d = 0; d < nd; d++) {
            double pooled = trueSum + predSum[d] == 0 ? 1.0 : 2.0 * tpSum[d] / (trueSum + predSum[d]);
            System.out.printf(Locale.ROOT, "  %-26s  %9.4f  %6.4f  %7.4f  %9.4f  %9.2f  %16.3f  %9.1f%s%n",
                    names[d], meanP[d], meanR[d], meanF1[d], pooled, meanPairs[d], meanWeight[d], nanos[d] / 1e6,
                    variants.size() > 1 && d == best ? "  <- best" : "");
        }
        for (int d = 0; d < 2; d++) {
            int wins = 0, losses = 0;
            for (Outcome r : results) {
                if (r.f1(best) > r.f1(d) + 1e-9) {
                    wins++;
                } else if (r.f1(best) < r.f1(d) - 1e-9) {
                    losses++;
                }
            }
            System.out.printf(Locale.ROOT, "  %s vs %-9s: F1 higher on %d, lower on %d, equal on %d sequences%n",
                    names[best], names[d], wins, losses, n - wins - losses);
        }
        if (variants.size() > 1) {
            Variant v = variants.get(best - 2);
            System.out.printf(Locale.ROOT, "  to report on held-out data: -split half2 -weights %s -gammas %.3g%n",
                    v.weighting().label(), v.gamma());
        }
        if (out != null) {
            try (PrintWriter w = new PrintWriter(Files.newBufferedWriter(Path.of(out)))) {
                StringBuilder header = new StringBuilder("index\tline\tlength\ttrue_pairs");
                for (String col : columns) {
                    header.append("\tpairs_").append(col).append("\tf1_").append(col).append("\tgain_").append(col);
                }
                w.println(header.append("\tsequence"));
                for (int k = 0; k < n; k++) {
                    Outcome r = results[k];
                    StringBuilder row = new StringBuilder();
                    row.append(k).append('\t').append(entries.get(k).line()).append('\t').append(r.length())
                            .append('\t').append(r.truePairs());
                    for (int d = 0; d < nd; d++) {
                        row.append(String.format(Locale.ROOT, "\t%d\t%.4f\t%.4f", r.predicted()[d], r.f1(d), r.weight()[d]));
                    }
                    w.println(row.append('\t').append(entries.get(k).sequence()));
                }
            }
            System.out.println("  per-sequence results written to " + out);
        }
    }

    static Outcome evaluate(double[][] p, Set<Long> truePairs, double minProb, List<Variant> variants) {
        double[] unpaired = MatchingDecoder.unpairedFromRows(p);
        int nd = 2 + variants.size();
        int[] count = new int[nd], tp = new int[nd];
        double[] weight = new double[nd];
        long[] nanos = new long[nd];
        for (int d = 0; d < nd; d++) {
            long t0 = System.nanoTime();
            List<BasePairProbability> pairs = d < 2
                    ? RnaPartition.decodePartners(p, unpaired, minProb, d == 1)
                    : MatchingDecoder.decodePartners(p, unpaired, minProb, 1, variants.get(d - 2).gamma(),
                            variants.get(d - 2).weighting());
            nanos[d] = System.nanoTime() - t0;
            count[d] = pairs.size();
            for (BasePairProbability bp : pairs) {
                if (truePairs.contains(key(bp.r(), bp.c()))) {
                    tp[d]++;
                }
            }
            weight[d] = MatchingDecoder.totalWeight(pairs, unpaired);
        }
        return new Outcome(p.length, truePairs.size(), count, tp, weight, nanos);
    }

    static java.util.Map<String, double[][]> readBpp(Path path) throws IOException {
        java.util.Map<String, double[][]> table = new java.util.HashMap<>();
        for (String line : Files.readAllLines(path)) {
            line = line.strip();
            if (line.isEmpty() || line.startsWith("#")) {
                continue;
            }
            int semi = line.indexOf(';');
            String seq = normalize(semi < 0 ? line : line.substring(0, semi));
            double[][] p = new double[seq.length()][seq.length()];
            if (semi >= 0 && semi + 1 < line.length()) {
                String[] v = line.substring(semi + 1).split(",");
                for (int k = 0; k + 2 < v.length; k += 3) {
                    int i = Integer.parseInt(v[k].strip());
                    int j = Integer.parseInt(v[k + 1].strip());
                    double q = Double.parseDouble(v[k + 2].strip());
                    p[i][j] = q;
                    p[j][i] = q;
                }
            }
            table.put(seq, p);
        }
        return table;
    }

    static String normalize(String seq) {
        return seq.strip().toUpperCase(Locale.ROOT).replace('T', 'U');
    }

    static long key(int i, int j) {
        return ((long) i << 32) | j;
    }

    // ------------------------------------------------------------------------------------------
    // Self-test against brute force

    static void selfTest(int count, int maxLength) {
        Random random = new Random(1);
        int failures = 0, better = 0;
        for (int t = 0; t < count; t++) {
            int n = 2 + random.nextInt(maxLength - 1);
            double[][] p = randomProbabilities(n, random);
            double[] unpaired = MatchingDecoder.unpairedFromRows(p);
            List<BasePairProbability> matching = MatchingDecoder.decodePartners(p, unpaired, 0.0, 1, 1.0);
            double wMatching = MatchingDecoder.totalWeight(matching, unpaired);
            double wBrute = bruteForce(p, unpaired, MatchingDecoder.Weighting.LOG_LIKELIHOOD, 1.0, new int[n], 0);
            double wMutual = MatchingDecoder.totalWeight(RnaPartition.decodePartners(p, unpaired, 0.0, false), unpaired);
            double wIter = MatchingDecoder.totalWeight(RnaPartition.decodePartners(p, unpaired, 0.0, true), unpaired);
            boolean ok = isMatching(matching, p) && Math.abs(wMatching - wBrute) < 1e-6 * (1 + Math.abs(wBrute))
                    && wMatching >= wIter - 1e-9 && wIter >= wMutual - 1e-9;
            if (wMatching > wIter + 1e-9) {
                better++;
            }
            if (!ok) {
                failures++;
                if (failures <= 5) {
                    System.out.printf(Locale.ROOT, "mismatch n=%d: matching %.6f brute %.6f iterative %.6f mutual %.6f%n",
                            n, wMatching, wBrute, wIter, wMutual);
                }
            }

            // every weighting with a random gamma (log-uniform in [0.25, 8]): compare its own objective
            List<BasePairProbability> iter = RnaPartition.decodePartners(p, unpaired, 0.0, true);
            for (MatchingDecoder.Weighting weighting : MatchingDecoder.Weighting.values()) {
                double gamma = Math.exp(Math.log(0.25) + random.nextDouble() * Math.log(32.0));
                List<BasePairProbability> decoded = MatchingDecoder.decodePartners(p, unpaired, 0.0, 1, gamma, weighting);
                double wDecoded = MatchingDecoder.objective(decoded, unpaired, gamma, weighting);
                double wBest = bruteForce(p, unpaired, weighting, gamma, new int[n], 0);
                double wIterObjective = MatchingDecoder.objective(iter, unpaired, gamma, weighting);
                if (!isMatching(decoded, p) || Math.abs(wDecoded - wBest) > 1e-6 * (1 + Math.abs(wBest))
                        || wDecoded < wIterObjective - 1e-9) {
                    failures++;
                    if (failures <= 5) {
                        System.out.printf(Locale.ROOT, "mismatch n=%d %s gamma=%.3f: matching %.6f brute %.6f iterative %.6f%n",
                                n, weighting.label(), gamma, wDecoded, wBest, wIterObjective);
                    }
                }
            }
        }
        System.out.printf("%d random matrices (n <= %d), each with log gamma = 1 and every weighting at a random gamma: %d failures; matching beat iterative on %d (gamma = 1)%n",
                count, maxLength, failures, better);
        if (failures > 0) {
            System.exit(1);
        }
    }

    /** Symmetric, non-negative, row sums below 1, with a few strong entries per row. */
    static double[][] randomProbabilities(int n, Random random) {
        double[][] a = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double v = random.nextDouble() < 0.4 ? Math.pow(random.nextDouble(), 3) : 0.0;
                a[i][j] = v;
                a[j][i] = v;
            }
        }
        double maxRow = 1e-12;
        for (double[] row : a) {
            double s = 0;
            for (double v : row) {
                s += v;
            }
            maxRow = Math.max(maxRow, s);
        }
        double scale = 1.0 / (maxRow * (1.0 + 0.3 * random.nextDouble()));
        for (double[] row : a) {
            for (int j = 0; j < n; j++) {
                row[j] *= scale;
            }
        }
        return a;
    }

    /**
     * Best objective of the weighting over all matchings of the bases from index r on
     * (state: 1 = already used).
     */
    static double bruteForce(double[][] p, double[] unpaired, MatchingDecoder.Weighting weighting, double gamma,
                             int[] used, int i) {
        int n = p.length;
        while (i < n && used[i] != 0) {
            i++;
        }
        if (i >= n) {
            return 0.0;
        }
        used[i] = 1;
        double best = bruteForce(p, unpaired, weighting, gamma, used, i + 1); // r unpaired
        for (int j = i + 1; j < n; j++) {
            if (used[j] == 0 && p[i][j] > 0) {
                double w = weighting.weight(p[i][j], unpaired[i], unpaired[j], gamma);
                if (w > 0) {
                    used[j] = 1;
                    best = Math.max(best, w + bruteForce(p, unpaired, weighting, gamma, used, i + 1));
                    used[j] = 0;
                }
            }
        }
        used[i] = 0;
        return best;
    }

    /** Every base in at most one pair, r &lt; c, and each probability is P(r, c). */
    static boolean isMatching(List<BasePairProbability> pairs, double[][] p) {
        boolean[] used = new boolean[p.length];
        for (BasePairProbability bp : pairs) {
            if (bp.r() >= bp.c() || used[bp.r()] || used[bp.c()] || bp.probability() != p[bp.r()][bp.c()]) {
                return false;
            }
            used[bp.r()] = true;
            used[bp.c()] = true;
        }
        return true;
    }
}
