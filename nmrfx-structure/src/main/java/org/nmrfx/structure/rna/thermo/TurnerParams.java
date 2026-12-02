package org.nmrfx.structure.rna.thermo;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;

/**
 * Turner 2004 parameters (dcal/mol) for {@link RnaPartition}, read from the Nearest Neighbor
 * Database text files by {@link RNATurnerParser2004}. Table layouts are documented there.
 *
 * <p>The NNDB turner04 directory is found from, in order: the system property
 * {@code rnapartition.nndb}, the environment variable {@code RNAPARTITION_NNDB}, the directory
 * {@code NNDB/turner04} under the working directory, or the classpath resources
 * {@code /NNDB/turner04/*.txt}.
 */
final class TurnerParams {
    private TurnerParams() {
    }

    static final int INF = RNATurnerParser2004.INF;

    static final int[][] STACK;
    static final int[][][] MISMATCH_H;
    static final int[][][] MISMATCH_I;
    static final int[][][] MISMATCH_1NI;
    static final int[][][] MISMATCH_23I;
    static final int[][][] MISMATCH_M;
    static final int[][][] MISMATCH_EXT;
    static final int[][] DANGLE5;
    static final int[][] DANGLE3;
    static final int[][][][] INT11;
    static final int[][][][][] INT21;
    static final int[][][][][][] INT22;
    static final int[] HAIRPIN;
    static final int[] BULGE;
    static final int[] INTERNAL;
    static final Map<String, Integer> TETRALOOPS;
    static final Map<String, Integer> TRILOOPS;
    static final Map<String, Integer> HEXALOOPS;

    static final int TERMINAL_AU = RNATurnerParser2004.TERMINAL_AU_GU;
    static final int ML_CLOSING = RNATurnerParser2004.ML_CLOSING;
    static final int ML_INTERN = RNATurnerParser2004.ML_INTERN;
    static final int ML_BASE = RNATurnerParser2004.ML_BASE;
    static final int MAX_NINIO = RNATurnerParser2004.MAX_NINIO;
    static final double LXC = RNATurnerParser2004.LXC;
    static final int NINIO;

    static {
        RNATurnerParser2004 p = load();
        STACK = p.stack;
        MISMATCH_H = p.mismatchHairpin;
        MISMATCH_I = p.mismatchInterior;
        MISMATCH_1NI = p.mismatchInterior1n;
        MISMATCH_23I = p.mismatchInterior23;
        MISMATCH_M = p.mismatchMulti;
        MISMATCH_EXT = p.mismatchExterior;
        DANGLE5 = p.dangle5;
        DANGLE3 = p.dangle3;
        INT11 = p.int11;
        INT21 = p.int21;
        INT22 = p.int22;
        HAIRPIN = p.hairpin;
        BULGE = p.bulge;
        INTERNAL = p.internal;
        TETRALOOPS = p.tetraloops;
        TRILOOPS = p.triloops;
        HEXALOOPS = p.hexaloops;
        NINIO = p.ninio;
    }

    private static RNATurnerParser2004 load() {
        String dir = System.getProperty("rnapartition.nndb", System.getenv("RNAPARTITION_NNDB"));
        try {
            if (dir != null) {
                return RNATurnerParser2004.load(Path.of(dir));
            }
            Path local = Path.of("NNDB", "turner04");
            if (Files.isDirectory(local)) {
                return RNATurnerParser2004.load(local);
            }
            return RNATurnerParser2004.loadResources("/NNDB/turner04");
        } catch (IOException e) {
            throw new UncheckedIOException("cannot read the NNDB Turner 2004 files; set -Drnapartition.nndb="
                    + "<path to NNDB/turner04> (or RNAPARTITION_NNDB), or put them on the classpath under /NNDB/turner04", e);
        }
    }
}
