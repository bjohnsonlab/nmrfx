package org.nmrfx.structure.rna.thermo;

import org.nmrfx.structure.rna.BasePairProbability;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicInteger;

/**
 * Batch base-pair probabilities for model training.
 *
 * <pre>
 * java -cp build rnapartition.RnaPartitionCli -in bpRNA_TR0.test -out bpRNA_TR0.bpp [-cutoff 0.001] [-threads N] [-nndb NNDB/turner04]
 * </pre>
 *
 * Input: one sequence per line, optionally followed by ';' and anything else (so the training
 * files "SEQUENCE;r,c,..." can be used directly). Blank lines and lines starting with '#' are skipped.
 *
 * <p>Output: one line per input sequence, in the same order:
 * {@code SEQUENCE;r,c,p,r,c,p,...} with 0-based r < c and every pair whose probability is at
 * least the cutoff (default 0.001). The probability that a base is unpaired is 1 minus the sum of
 * its pair probabilities.
 *
 * <p>-nndb gives the directory of the NNDB Turner 2004 text files (default: see TurnerParams).
 */
public final class RnaPartitionCli {

    private RnaPartitionCli() {
    }

    public static void main(String[] args) throws Exception {
        Path in = null;
        Path out = null;
        double cutoff = 1e-3;
        int threads = Runtime.getRuntime().availableProcessors();
        for (int a = 0; a < args.length; a++) {
            switch (args[a]) {
                case "-in" -> in = Path.of(args[++a]);
                case "-out" -> out = Path.of(args[++a]);
                case "-cutoff" -> cutoff = Double.parseDouble(args[++a]);
                case "-threads" -> threads = Integer.parseInt(args[++a]);
                case "-nndb" -> System.setProperty("rnapartition.nndb", args[++a]);
                default -> usage("unknown option " + args[a]);
            }
        }
        if (in == null || out == null) {
            usage("-in and -out are required");
        }

        List<String> sequences = new ArrayList<>();
        for (String line : Files.readAllLines(in)) {
            line = line.strip();
            if (line.isEmpty() || line.startsWith("#")) {
                continue;
            }
            int semicolon = line.indexOf(';');
            sequences.add(semicolon >= 0 ? line.substring(0, semicolon).strip() : line);
        }

        long start = System.nanoTime();
        AtomicInteger done = new AtomicInteger();
        final double minP = cutoff;
        final int total = sequences.size();
        List<Future<String>> results = new ArrayList<>(total);
        try (ExecutorService pool = Executors.newFixedThreadPool(threads)) {
            for (String seq : sequences) {
                results.add(pool.submit(() -> {
                    String line = format(seq, RnaPartition.fold(seq), minP);
                    int k = done.incrementAndGet();
                    if (k % 500 == 0 || k == total) {
                        System.err.printf("%d / %d sequences%n", k, total);
                    }
                    return line;
                }));
            }
            try (BufferedWriter w = Files.newBufferedWriter(out)) {
                for (Future<String> f : results) {
                    w.write(f.get());
                    w.newLine();
                }
            }
        }
        System.err.printf("wrote %s (%d sequences, %.1f s)%n", out, total, (System.nanoTime() - start) / 1e9);
    }

    static String format(String seq, RnaPartition.PairEnergyResult r, double cutoff) {
        StringBuilder sb = new StringBuilder(seq.length() + 64).append(seq).append(';');
        boolean first = true;
        for (BasePairProbability p : r.pairs(cutoff)) {
            if (!first) {
                sb.append(',');
            }
            first = false;
            sb.append(p.r()).append(',').append(p.c()).append(',')
                    .append(String.format(Locale.ROOT, "%.4g", p.probability()));
        }
        return sb.toString();
    }

    private static void usage(String message) throws IOException {
        System.err.println(message);
        System.err.println("usage: -in FILE -out FILE [-cutoff 0.001] [-threads N] [-nndb NNDB/turner04]");
        System.exit(2);
    }
}
