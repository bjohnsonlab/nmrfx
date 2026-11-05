package org.nmrfx.structure.rna;

import java.util.ArrayList;
import java.util.List;

/**
 * A decoded base pair: 0-based positions r &lt; c and the pair probability P(r, c) it was decoded from.
 */
public record BasePairProbability(int r, int c, double probability) {

    /** The pairs of a partner array (partner[r] = c, or -1 if unpaired), sorted by r. */
    public static List<BasePairProbability> fromPartners(double[][] probabilities, int[] partner) {
        List<BasePairProbability> pairs = new ArrayList<>();
        for (int i = 0; i < partner.length; i++) {
            int j = partner[i];
            if (j > i) {
                pairs.add(new BasePairProbability(i, j, probabilities[i][j]));
            }
        }
        return pairs;
    }

    SSPredictor.BPKey bpKey() {
        return new SSPredictor.BPKey(r, c);
    }


    @Override
    public int hashCode() {
        int result;
        if (r < c) {
            result = r;
            result = 31 * result + c;
        } else {
            result = c;
            result = 31 * result + r;
        }
        return result;
    }

}
