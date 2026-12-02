package org.nmrfx.structure.rna;

import org.jgrapht.Graph;
import org.jgrapht.alg.interfaces.MatchingAlgorithm;
import org.jgrapht.alg.matching.blossom.v5.KolmogorovWeightedMatching;
import org.jgrapht.alg.matching.blossom.v5.ObjectiveSense;
import org.jgrapht.graph.DefaultWeightedEdge;
import org.jgrapht.graph.SimpleWeightedGraph;
import org.jgrapht.util.SupplierUtil;
import org.nmrfx.structure.rna.thermo.RnaPartition;

import java.util.Arrays;
import java.util.List;

/**
 * Decodes pair probabilities into a structure by maximum-weight matching (JGraphT's blossom V
 * implementation, which handles general, non-bipartite graphs).
 * <p>
 * Each base r is treated as choosing one outcome from its row: partner c with probability P(r,c),
 * or unpaired with probability U(r). The structure maximizing the product of every base's
 * probability of its outcome is the one maximizing the sum, over its pairs, of
 * <pre>
 *     w(r,c) = 2 ln P(r,c) - ln U(r) - ln U(c)
 * </pre>
 */
public final class MatchingDecoder {

    /** Probabilities below this are treated as this, so ln stays finite. */
    public static final double MIN_LOG_ARGUMENT = 1e-12;

    /** The edge weight: the gain of pairing r and c over leaving both unpaired (see the class description). */
    public enum Weighting {
        LOG_LIKELIHOOD {
            @Override
            public double weight(double p, double unpairedI, double unpairedJ, double gamma) {
                return pairWeight(p, unpairedI, unpairedJ) + 2.0 * Math.log(gamma);
            }
        },
        MEA {
            @Override
            public double weight(double p, double unpairedI, double unpairedJ, double gamma) {
                return 2.0 * gamma * p - unpairedI - unpairedJ;
            }
        },
        CENTROID {
            @Override
            public double weight(double p, double unpairedI, double unpairedJ, double gamma) {
                return (gamma + 1.0) * p - 1.0;
            }
        };

        public abstract double weight(double p, double unpairedI, double unpairedJ, double gamma);

        /** LOG_LIKELIHOOD, MEA or CENTROID from "log", "mea" or "centroid" (or the constant's name), any case. */
        public static Weighting parse(String name) {
            return switch (name.strip().toLowerCase(java.util.Locale.ROOT)) {
                case "log", "loglik", "log_likelihood" -> LOG_LIKELIHOOD;
                case "mea" -> MEA;
                case "centroid", "gamma_centroid" -> CENTROID;
                default -> throw new IllegalArgumentException("unknown weighting " + name + " (log, mea or centroid)");
            };
        }

        /** Short name: log, mea or centroid. */
        public String label() {
            return this == LOG_LIKELIHOOD ? "log" : name().toLowerCase(java.util.Locale.ROOT);
        }
    }

    private MatchingDecoder() {
    }



    /**
     * Maximum-weight matching with unpaired = max(0, 1 - row sum excluding the diagonal), as
     * {@link RnaPartition#decodeStructure(double[][], double, boolean)}.
     *
     * @return pairs {r, c} with r &lt; c, 0-based, sorted by r
     */
    public static List<BasePairProbability> decodeStructureToBasePairs(double[][] probabilities, double minProb, double gamma) {
        return decodePartners(probabilities, unpairedFromRows(probabilities), minProb, 1, gamma);
    }


    /**
     * Maximum-weight matching with explicitly given unpaired probabilities (e.g. for a blend of two
     * models).
     *
     * @param minDistance smallest allowed |r - c| (1 allows any pair; 4 matches the minimum hairpin)
     * @return the pairs (r &lt; c, 0-based) with their probabilities P(r, c), sorted by r
     */
    public static List<BasePairProbability> decodePartners(double[][] probabilities, double[] unpaired, double minProb, int minDistance, double gamma) {
        return decodePartners(probabilities, unpaired, minProb, minDistance, gamma, Weighting.LOG_LIKELIHOOD);
    }


    /**
     * {@link #decodePartners(double[][], double[], double, int, double)} with a chosen weighting
     * (see the class description).
     */
    public static List<BasePairProbability> decodePartners(double[][] probabilities, double[] unpaired, double minProb,
                                                           int minDistance, double gamma, Weighting weighting) {
        if (gamma <= 0.0) {
            throw new IllegalArgumentException("gamma must be positive: " + gamma);
        }
        int n = probabilities.length;
        int[] partner = new int[n];
        Arrays.fill(partner, -1);
        // the blossom algorithm adds helper vertices, so new ids must come from a supplier (n, n+1, ...)
        int[] nextVertex = {n};
        Graph<Integer, DefaultWeightedEdge> graph = new SimpleWeightedGraph<>(
                () -> nextVertex[0]++, SupplierUtil.createDefaultWeightedEdgeSupplier());
        for (int i = 0; i < n; i++) {
            for (int j = i + Math.max(1, minDistance); j < n; j++) {
                double p = probabilities[i][j];
                if (p <= minProb || p <= 0.0) {
                    continue;
                }
                double w = weighting.weight(p, unpaired[i], unpaired[j], gamma);
                if (w > 0.0) {
                    graph.addVertex(i);
                    graph.addVertex(j);
                    graph.setEdgeWeight(graph.addEdge(i, j), w);
                }
            }
        }
        if (graph.edgeSet().isEmpty()) {
            return List.of();
        }
        MatchingAlgorithm.Matching<Integer, DefaultWeightedEdge> matching =
                new KolmogorovWeightedMatching<>(graph, ObjectiveSense.MAXIMIZE).getMatching();
        for (DefaultWeightedEdge e : matching.getEdges()) {
            int i = graph.getEdgeSource(e);
            int j = graph.getEdgeTarget(e);
            partner[i] = j;
            partner[j] = i;
        }
        return BasePairProbability.fromPartners(probabilities, partner);
    }

    /** w(r,c) = 2 ln P(r,c) - ln U(r) - ln U(c). */
    public static double pairWeight(double p, double unpairedI, double unpairedJ) {
        return 2.0 * Math.log(Math.max(p, MIN_LOG_ARGUMENT))
                - Math.log(Math.max(unpairedI, MIN_LOG_ARGUMENT))
                - Math.log(Math.max(unpairedJ, MIN_LOG_ARGUMENT));
    }

    /** Sum of {@link #pairWeight} over the pairs of a structure (its log-likelihood gain over no pairs). */
    public static double totalWeight(List<BasePairProbability> pairs, double[] unpaired) {
        double sum = 0.0;
        for (BasePairProbability bp : pairs) {
            sum += pairWeight(bp.probability(), unpaired[bp.r()], unpaired[bp.c()]);
        }
        return sum;
    }

    /** Sum of the chosen weighting's edge weights over the pairs: the objective the matching maximizes. */
    public static double objective(List<BasePairProbability> pairs, double[] unpaired, double gamma, Weighting weighting) {
        double sum = 0.0;
        for (BasePairProbability bp : pairs) {
            sum += weighting.weight(bp.probability(), unpaired[bp.r()], unpaired[bp.c()], gamma);
        }
        return sum;
    }

    public static double[] unpairedFromRows(double[][] probabilities) {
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
}
