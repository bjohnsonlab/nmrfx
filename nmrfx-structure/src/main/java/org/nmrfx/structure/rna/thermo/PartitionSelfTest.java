package org.nmrfx.structure.rna.thermo;

import org.nmrfx.structure.rna.BasePairProbability;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Random;

/**
 * Checks for {@link RnaPartition}.
 *
 * <pre>
 *   java rnapartition.PartitionSelfTest exhaustive [count] [maxLength]
 *       Enumerates every secondary structure of random short sequences, evaluates each one loop by
 *       loop with the same energy rules, and compares the exact pair probabilities and ensemble
 *       energy with the dynamic-programming result.
 *   java rnapartition.PartitionSelfTest loops SEQUENCE
 *       Prints every hairpin ("H r c dcal") and stack/bulge/interior loop ("I r c k l dcal"), 0-based,
 *       for comparison with another implementation.
 *   java rnapartition.PartitionSelfTest energy SEQUENCE DOTBRACKET
 *       Prints the free energy (kcal/mol) of one structure.
 *   java rnapartition.PartitionSelfTest energyfile FILE
 *       Same for every line "SEQUENCE DOTBRACKET" of FILE.
 *   java rnapartition.PartitionSelfTest decode FILE [iterative] [minProb]
 *       Folds every sequence of FILE (text before any ';') and prints the decoded structure as
 *       "SEQUENCE;r,c,r,c,..." (0-based, r < c).
 * </pre>
 */
public final class PartitionSelfTest {

    private PartitionSelfTest() {
    }

    public static void main(String[] args) throws IOException {
        if (args.length == 0) {
            System.err.println("usage: exhaustive [count] [maxLength] | loops SEQUENCE | energy SEQUENCE DOTBRACKET");
            System.exit(2);
        }
        switch (args[0]) {
            case "exhaustive" -> exhaustive(args.length > 1 ? Integer.parseInt(args[1]) : 300,
                    args.length > 2 ? Integer.parseInt(args[2]) : 16);
            case "loops" -> printLoops(args[1]);
            case "energy" -> System.out.printf("%.2f%n",
                    structureEnergy(encode(args[1]), parseDotBracket(args[2])) / 100.0);
            case "energyfile" -> {
                StringBuilder out = new StringBuilder();
                for (String line : Files.readAllLines(Path.of(args[1]))) {
                    String[] f = line.strip().split("\\s+");
                    if (f.length == 2) {
                        out.append(String.format("%.2f%n", structureEnergy(encode(f[0]), parseDotBracket(f[1])) / 100.0));
                    }
                }
                System.out.print(out);
            }
            case "decode" -> {
                boolean iterative = args.length > 2 && args[2].equals("iterative");
                double minProb = args.length > 3 ? Double.parseDouble(args[3]) : 0.0;
                StringBuilder out = new StringBuilder();
                for (String line : Files.readAllLines(Path.of(args[1]))) {
                    line = line.strip();
                    if (line.isEmpty() || line.startsWith("#")) {
                        continue;
                    }
                    String seq = line.contains(";") ? line.substring(0, line.indexOf(';')) : line;
                    StringBuilder pairs = new StringBuilder();
                    for (BasePairProbability pr : RnaPartition.decodeStructure(RnaPartition.fold(seq).probabilities(), minProb, iterative)) {
                        pairs.append(!pairs.isEmpty() ? "," : "").append(pr.r()).append(',').append(pr.c());
                    }
                    out.append(seq).append(';').append(pairs).append('\n');
                }
                System.out.print(out);
            }
            default -> throw new IllegalArgumentException(args[0]);
        }
    }

    static int[] encode(String seq) {
        return RnaPartition.encode(seq);
    }

    static int[] parseDotBracket(String db) {
        int[] pt = new int[db.length()];
        Arrays.fill(pt, -1);
        int[] stack = new int[db.length()];
        int top = 0;
        for (int i = 0; i < db.length(); i++) {
            char c = db.charAt(i);
            if (c == '(') {
                stack[top++] = i;
            } else if (c == ')') {
                int k = stack[--top];
                pt[k] = i;
                pt[i] = k;
            }
        }
        return pt;
    }

    /** Free energy (dcal/mol) of a structure given as a partner table (-1 = unpaired). */
    static int structureEnergy(int[] s, int[] pt) {
        return RnaPartition.nestedStructureEnergy(s, pt);
    }

    // ------------------------------------------------------------------------------------------

    private static void exhaustive(int count, int maxLength) {
        Random random = new Random(1);
        String alphabet = "GGCCAUGCAU"; // GC-rich so that most sequences have many structures
        double worstP = 0.0;
        double worstG = 0.0;
        long structures = 0;
        for (int t = 0; t < count; t++) {
            int n = 6 + random.nextInt(maxLength - 5);
            StringBuilder sb = new StringBuilder();
            for (int i = 0; i < n; i++) {
                sb.append(alphabet.charAt(random.nextInt(alphabet.length())));
            }
            String seq = sb.toString();
            int[] s = encode(seq);
            Enumeration en = new Enumeration(s);
            en.run(0);
            structures += en.count;
            double expectedG = -RnaPartition.KT * Math.log(en.z);
            RnaPartition.PairEnergyResult r = RnaPartition.fold(seq);
            worstG = Math.max(worstG, Math.abs(expectedG - r.ensembleEnergy()));
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    worstP = Math.max(worstP, Math.abs(en.pairWeight[i][j] / en.z - r.probability(i, j)));
                }
            }
        }
        System.out.printf("%d sequences, %d structures enumerated: max |P difference| = %.2e, "
                + "max |ensemble energy difference| = %.2e kcal/mol%n", count, structures, worstP, worstG);
        if (worstP > 1e-9 || worstG > 1e-9) {
            System.out.println("FAILED");
            System.exit(1);
        }
        System.out.println("PASSED");
    }

    /** Enumerates all nested structures (canonical pairs, hairpins of at least 3 nt). */
    private static final class Enumeration {
        final int[] s;
        final int n;
        final int[] pt;
        final double[][] pairWeight;
        double z;
        long count;

        Enumeration(int[] s) {
            this.s = s;
            this.n = s.length;
            pt = new int[n];
            Arrays.fill(pt, -1);
            pairWeight = new double[n][n];
        }

        void run(int i) {
            if (i == n) {
                double w = Math.exp(-structureEnergy(s, pt) / 100.0 / RnaPartition.KT);
                z += w;
                count++;
                for (int a = 0; a < n; a++) {
                    if (pt[a] >= 0) {
                        pairWeight[a][pt[a]] += w;
                    }
                }
                return;
            }
            if (pt[i] >= 0) { // closing base of an earlier pair
                run(i + 1);
                return;
            }
            // innermost enclosing pair limits where r may pair without crossing
            int bound = n;
            for (int k = 0; k < i; k++) {
                if (pt[k] > i && pt[k] < bound) {
                    bound = pt[k];
                }
            }
            run(i + 1); // r unpaired
            for (int j = i + RnaPartition.MIN_HAIRPIN + 1; j < bound; j++) {
                if (RnaPartition.pairType(s[i], s[j]) != 0) {
                    pt[i] = j;
                    pt[j] = i;
                    run(i + 1);
                    pt[i] = -1;
                    pt[j] = -1;
                }
            }
        }
    }

    // ------------------------------------------------------------------------------------------

    private static void printLoops(String seq) {
        int[] s = encode(seq);
        int n = s.length;
        StringBuilder out = new StringBuilder();
        for (int i = 0; i < n; i++) {
            for (int j = i + RnaPartition.MIN_HAIRPIN + 1; j < n; j++) {
                if (RnaPartition.pairType(s[i], s[j]) == 0) {
                    continue;
                }
                out.append("H ").append(i).append(' ').append(j).append(' ')
                        .append(RnaPartition.hairpinEnergy(s, i, j)).append('\n');
                for (int k = i + 1; k < j; k++) {
                    for (int l = k + RnaPartition.MIN_HAIRPIN + 1; l < j; l++) {
                        if (RnaPartition.pairType(s[k], s[l]) == 0
                                || (k - i - 1) + (j - l - 1) > RnaPartition.MAX_LOOP) {
                            continue;
                        }
                        out.append("I ").append(i).append(' ').append(j).append(' ').append(k).append(' ')
                                .append(l).append(' ').append(RnaPartition.interiorEnergy(s, i, j, k, l)).append('\n');
                    }
                }
            }
        }
        System.out.print(out);
    }
}
