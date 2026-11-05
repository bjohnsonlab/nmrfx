package org.nmrfx.structure.rna.thermo;

import java.io.BufferedWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

/**
 * Free energies of given structures.
 *
 * <pre>
 * java -cp build rnapartition.StructureEnergyCli -in structures.txt -out energies.tsv [-ensemble]
 *      [-pk_penalty 9.6] [-threads N] [-nndb NNDB/turner04]
 * </pre>
 *
 * Input: one structure per line, {@code SEQUENCE;r,c,r,c,...} with 0-based pairs (each pair once or in
 * both orientations; an empty list is the unfolded chain). Blank lines and lines starting with '#'
 * are skipped.
 *
 * <p>Output (tab-separated, one row per input structure, same order): pair counts, the exact energy of
 * the largest pseudoknot-free subset, the approximate energy of the remaining (pseudoknotted) helices
 * and their penalty, and the total, in kcal/mol. With -ensemble, also the ensemble free energy
 * G = -RT ln Z and ddG = total - G; exp(-ddG / RT) is the structure's probability in the
 * thermodynamic ensemble (meaningful for pseudoknot-free structures).
 */
public final class StructureEnergyCli {

    private StructureEnergyCli() {
    }

    private record Input(String sequence, int[][] pairs) {
    }

    public static void main(String[] args) throws Exception {
        Path in = null;
        Path out = null;
        boolean ensemble = false;
        double pkPenalty = RnaPartition.DEFAULT_PSEUDOKNOT_PENALTY;
        int threads = Runtime.getRuntime().availableProcessors();
        for (int a = 0; a < args.length; a++) {
            switch (args[a]) {
                case "-in" -> in = Path.of(args[++a]);
                case "-out" -> out = Path.of(args[++a]);
                case "-ensemble" -> ensemble = true;
                case "-pk_penalty" -> pkPenalty = Double.parseDouble(args[++a]);
                case "-threads" -> threads = Integer.parseInt(args[++a]);
                case "-nndb" -> System.setProperty("rnapartition.nndb", args[++a]);
                default -> usage("unknown option " + args[a]);
            }
        }
        if (in == null || out == null) {
            usage("-in and -out are required");
        }

        List<Input> inputs = new ArrayList<>();
        int lineNo = 0;
        for (String line : Files.readAllLines(in)) {
            lineNo++;
            line = line.strip();
            if (line.isEmpty() || line.startsWith("#")) {
                continue;
            }
            int semicolon = line.indexOf(';');
            String seq = (semicolon >= 0 ? line.substring(0, semicolon) : line).strip();
            String rest = semicolon >= 0 ? line.substring(semicolon + 1).strip() : "";
            List<int[]> pairs = new ArrayList<>();
            if (!rest.isEmpty()) {
                String[] v = rest.split("\\s*,\\s*");
                if (v.length % 2 != 0) {
                    throw new IllegalArgumentException(in + " line " + lineNo + ": odd number of pair indices");
                }
                for (int k = 0; k < v.length; k += 2) {
                    pairs.add(new int[]{Integer.parseInt(v[k]), Integer.parseInt(v[k + 1])});
                }
            }
            inputs.add(new Input(seq, pairs.toArray(new int[0][])));
        }

        final double penalty = pkPenalty;
        final boolean withEnsemble = ensemble;
        List<Future<String>> results = new ArrayList<>(inputs.size());
        try (ExecutorService pool = Executors.newFixedThreadPool(threads)) {
            for (int k = 0; k < inputs.size(); k++) {
                final int index = k;
                final Input input = inputs.get(k);
                results.add(pool.submit(() -> {
                    RnaPartition.StructureEnergy e = RnaPartition.structureEnergy(input.sequence(), input.pairs(), penalty);
                    StringBuilder row = new StringBuilder();
                    row.append(String.format(Locale.ROOT, "%d\t%d\t%d\t%d\t%d\t%d\t%.2f\t%.2f\t%.2f\t%.2f",
                            index, input.sequence().length(), e.nestedPairs(), e.crossingPairs(), e.crossingHelixCount(),
                            e.unscoredPairs(), e.nested(), e.crossingHelices(), e.pseudoknotPenalty(), e.total()));
                    if (withEnsemble) {
                        double g = RnaPartition.fold(input.sequence()).ensembleEnergy();
                        row.append(String.format(Locale.ROOT, "\t%.2f\t%.2f", g, e.total() - g));
                    }
                    return row.toString();
                }));
            }
            try (BufferedWriter w = Files.newBufferedWriter(out)) {
                w.write("index\tlength\tnested_pairs\tcrossing_pairs\tcrossing_helices\tunscored_pairs"
                        + "\te_nested\te_crossing\tpk_penalty\te_total" + (withEnsemble ? "\tg_ensemble\tddg" : ""));
                w.newLine();
                for (Future<String> f : results) {
                    w.write(f.get());
                    w.newLine();
                }
            }
        }
        System.err.printf("wrote %s (%d structures)%n", out, inputs.size());
    }

    private static void usage(String message) {
        System.err.println(message);
        System.err.println("usage: -in FILE -out FILE [-ensemble] [-pk_penalty 9.6] [-threads N] [-nndb DIR]");
        System.exit(2);
    }
}
