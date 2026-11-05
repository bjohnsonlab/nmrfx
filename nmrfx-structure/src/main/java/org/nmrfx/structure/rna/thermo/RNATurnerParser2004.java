package org.nmrfx.structure.rna.thermo;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Reads the Turner 2004 RNA nearest-neighbour free-energy parameters (37 C) from the Nearest
 * Neighbor Database (NNDB, https://rna.urmc.rochester.edu/NNDB/) text files and assembles the
 * tables used by a McCaskill / Zuker-style loop-decomposition energy model.
 *
 * <p>All energies are integers in dcal/mol (0.01 kcal/mol). Tables use base codes
 * 0 = unknown, 1 = A, 2 = C, 3 = G, 4 = U and pair types 0 = no pair, 1 = CG, 2 = GC, 3 = GU,
 * 4 = UG, 5 = AU, 6 = UA (first letter = 5' base). For loops closed by an outer pair (r, c) and
 * an inner pair (k, l), the inner pair type is read from inside the loop, type(l, k).
 *
 * <p>Files read (from one directory, e.g. NNDB/turner04, or the same names on the classpath):
 * <ul>
 *   <li>stack.txt - Watson-Crick and GU stacking -> {@link #stack}</li>
 *   <li>tstack.txt - terminal mismatches -> {@link #mismatchExterior}, {@link #mismatchMulti},
 *       and the base of {@link #mismatchHairpin}</li>
 *   <li>dangle.txt - 3' and 5' dangling ends -> {@link #dangle3}, {@link #dangle5}</li>
 *   <li>int11.txt, int21.txt, int22.txt - 1x1, 1x2, 2x2 internal loops (AU/GU closure included)</li>
 *   <li>int.txt - internal-loop asymmetry, AU/GU closure and first-mismatch bonuses ->
 *       {@link #mismatchInterior}, {@link #mismatchInterior1n}, {@link #mismatchInterior23}</li>
 *   <li>loop.txt - hairpin, bulge and internal loop initiation by size (up to 30)</li>
 *   <li>tloop.txt, triloop.txt, hexaloop.txt - special hairpin loops (total loop energies)</li>
 * </ul>
 *
 * <p>Parameters given only on NNDB web pages (not in the text files) are constants here:
 * the AU/GU helix-end penalty (+0.45, wc-parameters / gu-parameters; also applied to the pair
 * closing a hairpin, as in the NNDB hairpin examples), the hairpin first-mismatch bonuses
 * (UU or GA -0.9, GG -0.8; hairpin-mismatch-parameters) and the extrapolation for loops longer
 * than 30 (1.75 RT ln(n/30), bulge page). Two constants are not part of the NNDB: the linear
 * multibranch-loop parameters used in dynamic programming (a = 9.3, b = 0, c = -0.9 per branch;
 * Mathews et al. 2004, PNAS 101:7287, as used by RNAstructure and ViennaRNA) and the cap of
 * 3.0 kcal/mol on the internal-loop asymmetry penalty.
 *
 * <p>Not included (rules of the full Turner 2004 model that a standard partition-function
 * recursion does not use): special GU closure and all-C hairpin penalties, special C bulges and
 * bulge degeneracy, multibranch asymmetry / strain, coaxial stacking, GGUC stacking context.
 *
 * <p>Usage: {@code RNATurnerParser2004 p = RNATurnerParser2004.load(Path.of("NNDB/turner04"));}
 * or {@code RNATurnerParser2004.loadResources("/NNDB/turner04")}. {@code main} prints all tables.
 */
public final class RNATurnerParser2004 {

    /** Marks an impossible entry (e.g. a non-canonical pair in the stacking table). */
    public static final int INF = 10000000;
    /** RT at 37 C in kcal/mol. */
    public static final double RT = 1.98717e-3 * 310.15;
    private static final String BASES = "ACGU";

    // ---- parameters not in the NNDB text files (see class documentation), dcal/mol
    /** AU or GU helix-end penalty (NNDB wc-parameters: "Per AU end +0.45"). */
    public static final int TERMINAL_AU_GU = 45;
    /** Hairpin first-mismatch bonuses (NNDB hairpin-mismatch-parameters). */
    public static final int HAIRPIN_UU_GA_BONUS = -90;
    public static final int HAIRPIN_GG_BONUS = -80;
    /** Linear multibranch loop parameters for dynamic programming (Mathews et al. 2004). */
    public static final int ML_CLOSING = 930;
    public static final int ML_BASE = 0;
    public static final int ML_INTERN = -90;
    /** Maximum internal-loop asymmetry penalty. */
    public static final int MAX_NINIO = 300;
    /** Loops longer than 30: E(n) = E(30) + LXC ln(n/30), LXC = 1.75 RT (dcal/mol). */
    public static final double LXC = 1.75 * RT * 100.0;

    // ---- tables
    /** stack[type(r,c)][type(l,k)] for a stacked pair (r,c), (k=r+1, l=c-1). */
    public final int[][] stack = new int[7][7];
    /** Terminal mismatch in hairpins (> 3 unpaired): [type(r,c)][base r+1][base c-1], bonuses and AU/GU end penalty included. */
    public final int[][][] mismatchHairpin = new int[7][5][5];
    /** Terminal mismatch in generic internal loops: [type][5' side base][3' side base], AU/GU closure included. */
    public final int[][][] mismatchInterior = new int[7][5][5];
    /** Same for 1 x (n-1) internal loops (mismatch 0, AU/GU closure only). */
    public final int[][][] mismatchInterior1n = new int[7][5][5];
    /** Same for 2 x 3 internal loops. */
    public final int[][][] mismatchInterior23 = new int[7][5][5];
    /** Terminal mismatch on a helix end in a multibranch loop: [type(r,c)][base r-1][base c+1]. */
    public final int[][][] mismatchMulti = new int[7][5][5];
    /** Terminal mismatch on a helix end in the exterior loop: [type(r,c)][base r-1][base c+1]. */
    public final int[][][] mismatchExterior = new int[7][5][5];
    /** Dangling base 5' of r on helix end (r, c): [type(r,c)][base r-1]. */
    public final int[][] dangle5 = new int[7][5];
    /** Dangling base 3' of c on helix end (r, c): [type(r,c)][base c+1]. */
    public final int[][] dangle3 = new int[7][5];
    /** 1x1 internal loops: [type(r,c)][type(l,k)][r+1][c-1]. */
    public final int[][][][] int11 = new int[7][7][5][5];
    /** 1x2 internal loops, one unpaired base 5' side: [type(r,c)][type(l,k)][r+1][l+1][c-1]. */
    public final int[][][][][] int21 = new int[7][7][5][5][5];
    /** 2x2 internal loops: [type(r,c)][type(l,k)][r+1][k-1][l+1][c-1] (unknown bases not tabulated). */
    public final int[][][][][][] int22 = new int[7][7][5][5][5][5];
    /** Initiation by number of unpaired bases, index 0..30 (INF where undefined). */
    public final int[] hairpin = new int[31];
    public final int[] bulge = new int[31];
    public final int[] internal = new int[31];
    /** Internal-loop asymmetry per unpaired base of difference. */
    public int ninio;
    /** Special hairpins: sequence including the closing pair -> total loop energy. */
    public final Map<String, Integer> tetraloops = new LinkedHashMap<>();
    public final Map<String, Integer> triloops = new LinkedHashMap<>();
    public final Map<String, Integer> hexaloops = new LinkedHashMap<>();

    // ------------------------------------------------------------------------------------------

    @FunctionalInterface
    private interface Source {
        List<String> lines(String name) throws IOException;
    }

    private RNATurnerParser2004() {
    }

    /** Read the NNDB Turner 2004 text files from a directory. */
    public static RNATurnerParser2004 load(Path directory) throws IOException {
        return build(name -> Files.readAllLines(directory.resolve(name), StandardCharsets.ISO_8859_1));
    }

    /** Read the same files from the classpath, e.g. {@code loadResources("/NNDB/turner04")}. */
    public static RNATurnerParser2004 loadResources(String resourceDirectory) throws IOException {
        return build(name -> {
            String path = resourceDirectory.endsWith("/") ? resourceDirectory + name : resourceDirectory + "/" + name;
            try (InputStream in = RNATurnerParser2004.class.getResourceAsStream(path)) {
                if (in == null) {
                    throw new IOException("resource " + path + " not found");
                }
                BufferedReader reader = new BufferedReader(new InputStreamReader(in, StandardCharsets.ISO_8859_1));
                List<String> lines = new ArrayList<>();
                for (String line; (line = reader.readLine()) != null; ) {
                    lines.add(line);
                }
                return lines;
            }
        });
    }

    private static RNATurnerParser2004 build(Source source) throws IOException {
        RNATurnerParser2004 p = new RNATurnerParser2004();
        p.readStack(source.lines("stack.txt"));
        int[][][][] tstack = readFourByFour(source.lines("tstack.txt"), "tstack.txt");
        p.readInternalRules(source.lines("int.txt"));
        p.fillMismatches(tstack);
        p.readDangles(source.lines("dangle.txt"));
        p.readInt11(source.lines("int11.txt"));
        p.readInt21(source.lines("int21.txt"));
        p.readInt22(source.lines("int22.txt"));
        p.readLoops(source.lines("loop.txt"));
        readSpecial(source.lines("tloop.txt"), p.tetraloops, 6);
        readSpecial(source.lines("triloop.txt"), p.triloops, 5);
        readSpecial(source.lines("hexaloop.txt"), p.hexaloops, 8);
        return p;
    }

    // ------------------------------------------------------------------------------------------
    // Helpers

    private static final Pattern NUMBER = Pattern.compile("[+-]?\\d+(\\.\\d+)?|\\.");

    private static String[] tokens(String line) {
        String t = line.strip();
        return t.isEmpty() ? new String[0] : t.split("\\s+");
    }

    private static boolean isData(String[] t, int count) {
        if (t.length != count) {
            return false;
        }
        for (String x : t) {
            if (!NUMBER.matcher(x).matches()) {
                return false;
            }
        }
        return true;
    }

    /** kcal/mol text -> dcal/mol; "." (no value) -> INF. */
    private static int value(String token) {
        return token.equals(".") ? INF : (int) Math.round(Double.parseDouble(token) * 100.0);
    }

    private static int code(char base) {
        return BASES.indexOf(base) + 1;
    }

    private static boolean allBases(String[] t) {
        for (String x : t) {
            if (x.length() != 1 || BASES.indexOf(x.charAt(0)) < 0) {
                return false;
            }
        }
        return true;
    }

    private static final int[][] PAIR = new int[5][5];

    static {
        PAIR[2][3] = 1;
        PAIR[3][2] = 2;
        PAIR[3][4] = 3;
        PAIR[4][3] = 4;
        PAIR[1][4] = 5;
        PAIR[4][1] = 6;
    }

    /** Pair type of base codes (5' base, 3' base), 0 if they cannot pair. */
    public static int pairType(int a, int b) {
        return PAIR[a][b];
    }

    private static int pairType(char a, char b) {
        return PAIR[code(a)][code(b)];
    }

    /** Base codes (5', 3') of a pair type. */
    private static int[] pairBases(int type) {
        for (int a = 1; a <= 4; a++) {
            for (int b = 1; b <= 4; b++) {
                if (PAIR[a][b] == type) {
                    return new int[]{a, b};
                }
            }
        }
        throw new IllegalArgumentException("pair type " + type);
    }

    private static boolean isAuGu(int type) {
        return type > 2;
    }

    private static IOException format(String file, String message) {
        return new IOException(file + ": " + message);
    }

    // ------------------------------------------------------------------------------------------
    // stack.txt, tstack.txt: 4 pages (first top base W) x 4 rows (second top base X) x
    // 16 columns (4 blocks: first bottom base Z, x 4: second bottom base Y), r.e. 5'WX3'/3'ZY5'.

    private static int[][][][] readFourByFour(List<String> lines, String file) throws IOException {
        List<String[]> rows = new ArrayList<>();
        for (String line : lines) {
            String[] t = tokens(line);
            if (isData(t, 16)) {
                rows.add(t);
            }
        }
        if (rows.size() != 16) {
            throw format(file, "expected 16 rows of 16 values, found " + rows.size());
        }
        int[][][][] v = new int[5][5][5][5]; // [W][X][Z][Y], base codes
        for (int w = 0; w < 4; w++) {
            for (int x = 0; x < 4; x++) {
                String[] row = rows.get(w * 4 + x);
                for (int z = 0; z < 4; z++) {
                    for (int y = 0; y < 4; y++) {
                        v[w + 1][x + 1][z + 1][y + 1] = value(row[z * 4 + y]);
                    }
                }
            }
        }
        return v;
    }

    private void readStack(List<String> lines) throws IOException {
        int[][][][] v = readFourByFour(lines, "stack.txt");
        for (int[] row : stack) {
            java.util.Arrays.fill(row, INF);
        }
        // outer pair (r, c) = (W, Z), inner pair (k, l) = (X, Y), stored as [type(W,Z)][type(Y,X)]
        for (int w = 1; w <= 4; w++) {
            for (int x = 1; x <= 4; x++) {
                for (int z = 1; z <= 4; z++) {
                    for (int y = 1; y <= 4; y++) {
                        int t1 = PAIR[w][z];
                        int t2 = PAIR[y][x];
                        if (t1 != 0 && t2 != 0) {
                            if (v[w][x][z][y] == INF) {
                                throw format("stack.txt", "missing stack " + BASES.charAt(w - 1) + BASES.charAt(x - 1)
                                        + "/" + BASES.charAt(z - 1) + BASES.charAt(y - 1));
                            }
                            stack[t1][t2] = v[w][x][z][y];
                        }
                    }
                }
            }
        }
    }

    // ------------------------------------------------------------------------------------------
    // int.txt: asymmetry, AU/GU closure, 2x3 and other first-mismatch bonuses

    private int auGuClosure;
    /** [5' pair base is purine ? 1 : 0][x][y] for 2x3 loops; [x][y] for other loops. */
    private final int[][][] bonus23 = new int[2][5][5];
    private final int[][] bonusOther = new int[5][5];

    private void readInternalRules(List<String> lines) throws IOException {
        String section = "";
        Pattern classRule = Pattern.compile("([RY])([RY])/([ACGU])([ACGU])");
        Pattern plainRule = Pattern.compile("([ACGU])([ACGU])");
        boolean haveAsymmetry = false;
        boolean haveClosure = false;
        for (String raw : lines) {
            String line = raw.strip();
            if (line.isEmpty()) {
                continue;
            }
            String lower = line.toLowerCase();
            if (lower.startsWith("asymmetry")) {
                section = "asymmetry";
                continue;
            } else if (lower.startsWith("au/gu closure")) {
                section = "closure";
                continue;
            } else if (lower.startsWith("2x3")) {
                section = "2x3";
                continue;
            } else if (lower.startsWith("other")) {
                section = "other";
                continue;
            } else if (lower.startsWith("initiation") || lower.startsWith("internal")) {
                section = "skip";
                continue;
            }
            String[] t = tokens(line);
            switch (section) {
                case "asymmetry" -> {
                    ninio = value(t[0]);
                    haveAsymmetry = true;
                }
                case "closure" -> {
                    auGuClosure = value(t[0]);
                    haveClosure = true;
                }
                case "2x3", "other" -> {
                    if (t.length != 2) {
                        throw format("int.txt", "unexpected line " + line);
                    }
                    int e = value(t[1]);
                    Matcher m = classRule.matcher(t[0]);
                    Matcher plain = plainRule.matcher(t[0]);
                    if (m.matches()) {
                        // e.g. YR/AG: closing pair (5' base Y, 3' base R), mismatch 5'-side A, 3'-side G
                        if (!section.equals("2x3") || m.group(1).equals(m.group(2))) {
                            throw format("int.txt", "unexpected rule " + line);
                        }
                        int purine = m.group(1).equals("R") ? 1 : 0;
                        bonus23[purine][code(m.group(3).charAt(0))][code(m.group(4).charAt(0))] = e;
                    } else if (plain.matches()) {
                        int x = code(t[0].charAt(0));
                        int y = code(t[0].charAt(1));
                        if (section.equals("2x3")) {
                            bonus23[0][x][y] = e;
                            bonus23[1][x][y] = e;
                        } else {
                            bonusOther[x][y] = e;
                        }
                    } else {
                        throw format("int.txt", "unexpected rule " + line);
                    }
                }
                default -> {
                }
            }
        }
        if (!haveAsymmetry || !haveClosure) {
            throw format("int.txt", "asymmetry or AU/GU closure not found");
        }
    }

    private void fillMismatches(int[][][][] tstack) {
        for (int type = 1; type <= 6; type++) {
            int[] b = pairBases(type);
            int bi = b[0];
            int bj = b[1];
            boolean purine5 = bi == 1 || bi == 3;
            int closure = isAuGu(type) ? auGuClosure : 0;
            int end = isAuGu(type) ? TERMINAL_AU_GU : 0;
            for (int x = 1; x <= 4; x++) {
                for (int y = 1; y <= 4; y++) {
                    // inside a loop closed by (r, c): 5'WX3'/3'ZY5' with W = r, X = r+1, Z = c, Y = c-1
                    int tm = tstack[bi][x][bj][y];
                    int hp = 0;
                    if ((x == 4 && y == 4) || (x == 3 && y == 1)) { // UU or GA first mismatch
                        hp = HAIRPIN_UU_GA_BONUS;
                    } else if (x == 3 && y == 3) {
                        hp = HAIRPIN_GG_BONUS;
                    }
                    mismatchHairpin[type][x][y] = tm + hp + end;
                    mismatchInterior[type][x][y] = closure + bonusOther[x][y];
                    mismatchInterior1n[type][x][y] = closure;
                    mismatchInterior23[type][x][y] = closure + bonus23[purine5 ? 1 : 0][x][y];
                    // helix end seen from outside: 5'WX3'/3'ZY5' with W = c, X = c+1, Z = r, Y = r-1
                    int outside = tstack[bj][y][bi][x]; // here x = base r-1, y = base c+1
                    mismatchExterior[type][x][y] = outside;
                    mismatchMulti[type][x][y] = outside;
                }
            }
            for (int[][][] table : new int[][][][]{mismatchHairpin, mismatchInterior, mismatchInterior1n,
                    mismatchInterior23, mismatchExterior, mismatchMulti}) {
                fillUnknownBases(table[type]);
            }
        }
    }

    /** Entries for an unknown base (code 0) = least favourable (maximum) over A, C, G, U. */
    private static void fillUnknownBases(int[][] t) {
        for (int x = 1; x <= 4; x++) {
            t[x][0] = Math.max(Math.max(t[x][1], t[x][2]), Math.max(t[x][3], t[x][4]));
        }
        for (int y = 0; y <= 4; y++) {
            t[0][y] = Math.max(Math.max(t[1][y], t[2][y]), Math.max(t[3][y], t[4][y]));
        }
    }

    private static void fillUnknownBases(int[] t) {
        t[0] = Math.max(Math.max(t[1], t[2]), Math.max(t[3], t[4]));
    }

    // ------------------------------------------------------------------------------------------
    // dangle.txt: 8 rows of 16 values; rows 1-4 = 3' dangles 5'WX3'/3'Z5' (page W, block Z,
    // column X), rows 5-8 = 5' dangles 5'W3'/3'ZX5' (page W, block Z, column X).

    private void readDangles(List<String> lines) throws IOException {
        List<String[]> rows = new ArrayList<>();
        for (String line : lines) {
            String[] t = tokens(line);
            if (isData(t, 16)) {
                rows.add(t);
            }
        }
        if (rows.size() != 8) {
            throw format("dangle.txt", "expected 8 rows of 16 values, found " + rows.size());
        }
        for (int type = 1; type <= 6; type++) {
            int[] b = pairBases(type);
            // helix end (r, c) seen from outside: 3' dangle on c (W = c, Z = r), 5' dangle on r (Z = r, W = c)
            int w = b[1] - 1;
            int z = b[0] - 1;
            for (int x = 1; x <= 4; x++) {
                dangle3[type][x] = value(rows.get(w)[z * 4 + x - 1]);
                dangle5[type][x] = value(rows.get(4 + w)[z * 4 + x - 1]);
                if (dangle3[type][x] == INF || dangle5[type][x] == INF) {
                    throw format("dangle.txt", "missing dangle for pair type " + type);
                }
            }
            fillUnknownBases(dangle3[type]);
            fillUnknownBases(dangle5[type]);
        }
    }

    // ------------------------------------------------------------------------------------------
    // int11.txt / int21.txt: groups of 6 blocks; two header lines give each block's top strand
    // (outer, inner base) and bottom strand (outer, inner base); then rows X (A..U) of 24 values
    // (6 blocks x columns Y). int21 has an extra header line "YN" giving the second unpaired base
    // on the bottom strand.

    private record Block(char topOuter, char topInner, char bottomOuter, char bottomInner) {
        int outerType() {
            return pairType(topOuter, bottomOuter);
        }

        int innerType() { // read from inside the loop: (bottom inner, top inner)
            return pairType(bottomInner, topInner);
        }
    }

    private static List<Block> blockHeader(List<String> lines, int k) {
        if (k + 1 >= lines.size()) {
            return null;
        }
        String[] top = tokens(lines.get(k));
        String[] bottom = tokens(lines.get(k + 1));
        if (top.length != 12 || bottom.length != 12 || !allBases(top) || !allBases(bottom)) {
            return null;
        }
        List<Block> blocks = new ArrayList<>();
        for (int b = 0; b < 6; b++) {
            blocks.add(new Block(top[2 * b].charAt(0), top[2 * b + 1].charAt(0),
                    bottom[2 * b].charAt(0), bottom[2 * b + 1].charAt(0)));
        }
        return blocks;
    }

    private void readInt11(List<String> lines) throws IOException {
        List<Block> blocks = null;
        int row = 0;
        int count = 0;
        for (int k = 0; k < lines.size(); k++) {
            List<Block> header = blockHeader(lines, k);
            if (header != null) {
                blocks = header;
                row = 0;
                k++;
                continue;
            }
            String[] t = tokens(lines.get(k));
            if (blocks != null && isData(t, 24)) {
                if (row > 3) {
                    throw format("int11.txt", "too many rows after a header");
                }
                for (int b = 0; b < 6; b++) {
                    Block bl = blocks.get(b);
                    for (int y = 0; y < 4; y++) {
                        setInt11(bl.outerType(), bl.innerType(), row + 1, y + 1, value(t[b * 4 + y]));
                        count++;
                    }
                }
                row++;
            }
        }
        if (count != 6 * 6 * 16) {
            throw format("int11.txt", "expected 576 entries, read " + count);
        }
        for (int t1 = 1; t1 <= 6; t1++) {
            for (int t2 = 1; t2 <= 6; t2++) {
                fillUnknownBases(int11[t1][t2]);
            }
        }
    }

    private void setInt11(int t1, int t2, int x, int y, int e) throws IOException {
        if (t1 == 0 || t2 == 0 || e == INF) {
            throw format("int11.txt", "unexpected entry");
        }
        int11[t1][t2][x][y] = e;
    }

    private void readInt21(List<String> lines) throws IOException {
        List<Block> blocks = null;
        int second = 0;
        int row = 0;
        int count = 0;
        for (int k = 0; k < lines.size(); k++) {
            List<Block> header = blockHeader(lines, k);
            if (header != null) {
                String[] t = k + 2 < lines.size() ? tokens(lines.get(k + 2)) : new String[0];
                if (t.length != 6 || t[0].length() != 2 || t[0].charAt(0) != 'Y' || code(t[0].charAt(1)) == 0) {
                    throw format("int21.txt", "expected a line of six \"YN\" labels after the block header");
                }
                blocks = header;
                second = code(t[0].charAt(1));
                row = 0;
                k += 2;
                continue;
            }
            String[] t = tokens(lines.get(k));
            if (blocks != null && isData(t, 24)) {
                if (row > 3) {
                    throw format("int21.txt", "too many rows after a header");
                }
                for (int b = 0; b < 6; b++) {
                    Block bl = blocks.get(b);
                    for (int y = 0; y < 4; y++) {
                        // top 5' r X k 3', bottom 3' c Y N l 5': [r+1 = X][l+1 = N][c-1 = Y]
                        int e = value(t[b * 4 + y]);
                        if (bl.outerType() == 0 || bl.innerType() == 0 || e == INF) {
                            throw format("int21.txt", "unexpected entry");
                        }
                        int21[bl.outerType()][bl.innerType()][row + 1][second][y + 1] = e;
                        count++;
                    }
                }
                row++;
            }
        }
        if (count != 6 * 6 * 64) {
            throw format("int21.txt", "expected 2304 entries, read " + count);
        }
        for (int t1 = 1; t1 <= 6; t1++) {
            for (int t2 = 1; t2 <= 6; t2++) {
                int[][][] a = int21[t1][t2];
                for (int x = 0; x <= 4; x++) {
                    for (int z = 0; z <= 4; z++) {
                        for (int y = 0; y <= 4; y++) {
                            if (x == 0 || z == 0 || y == 0) {
                                int max = Integer.MIN_VALUE;
                                for (int xx = x == 0 ? 1 : x; xx <= (x == 0 ? 4 : x); xx++) {
                                    for (int zz = z == 0 ? 1 : z; zz <= (z == 0 ? 4 : z); zz++) {
                                        for (int yy = y == 0 ? 1 : y; yy <= (y == 0 ? 4 : y); yy++) {
                                            max = Math.max(max, a[xx][zz][yy]);
                                        }
                                    }
                                }
                                a[x][z][y] = max;
                            }
                        }
                    }
                }
            }
        }
    }

    // int22.txt: block header "L \/ \_/ R" over "L /\  |  R" (top / bottom strand, outer and inner
    // base), then 16 rows labelled by (r+1, c-1) and 16 columns by (k-1, l+1).
    private void readInt22(List<String> lines) throws IOException {
        Block block = null;
        int row = 0;
        int count = 0;
        for (int k = 0; k < lines.size(); k++) {
            String line = lines.get(k);
            if (line.contains("\\/") && k + 1 < lines.size() && lines.get(k + 1).contains("/\\")) {
                List<Character> top = new ArrayList<>();
                List<Character> bottom = new ArrayList<>();
                for (String x : tokens(line)) {
                    if (x.length() == 1 && code(x.charAt(0)) > 0) {
                        top.add(x.charAt(0));
                    }
                }
                for (String x : tokens(lines.get(k + 1))) {
                    if (x.length() == 1 && code(x.charAt(0)) > 0) {
                        bottom.add(x.charAt(0));
                    }
                }
                if (top.size() == 2 && bottom.size() == 2) {
                    block = new Block(top.get(0), top.get(1), bottom.get(0), bottom.get(1));
                    row = 0;
                }
                k++;
                continue;
            }
            String[] t = tokens(line);
            if (block == null || !isData(t, 16)) {
                continue;
            }
            boolean empty = true;
            for (String x : t) {
                empty &= x.equals(".");
            }
            if (empty) { // the "data arrangement" example at the top of the file
                continue;
            }
            if (row > 15) {
                throw format("int22.txt", "too many rows after a header");
            }
            int si = row / 4 + 1;  // r+1
            int sj = row % 4 + 1;  // c-1
            for (int c = 0; c < 16; c++) {
                int sp = c / 4 + 1;  // k-1
                int sq = c % 4 + 1;  // l+1
                int e = value(t[c]);
                if (block.outerType() == 0 || block.innerType() == 0 || e == INF) {
                    throw format("int22.txt", "unexpected entry");
                }
                int22[block.outerType()][block.innerType()][si][sp][sq][sj] = e;
                count++;
            }
            row++;
        }
        if (count != 6 * 6 * 256) {
            throw format("int22.txt", "expected 9216 entries, read " + count);
        }
    }

    // ------------------------------------------------------------------------------------------
    // loop.txt: SIZE INTERNAL BULGE HAIRPIN, sizes 1..30, "." = undefined

    private void readLoops(List<String> lines) throws IOException {
        java.util.Arrays.fill(hairpin, INF);
        java.util.Arrays.fill(bulge, INF);
        java.util.Arrays.fill(internal, INF);
        int found = 0;
        for (String line : lines) {
            String[] t = tokens(line);
            if (t.length == 4 && t[0].matches("\\d+") && isData(new String[]{t[1], t[2], t[3]}, 3)) {
                int n = Integer.parseInt(t[0]);
                if (n <= 30) {
                    internal[n] = value(t[1]);
                    bulge[n] = value(t[2]);
                    hairpin[n] = value(t[3]);
                    found++;
                }
            }
        }
        if (found != 30 || hairpin[30] == INF || bulge[30] == INF || internal[30] == INF) {
            throw format("loop.txt", "expected loop sizes 1..30");
        }
    }

    private static void readSpecial(List<String> lines, Map<String, Integer> into, int length) throws IOException {
        for (String line : lines) {
            String[] t = tokens(line);
            if (t.length == 2 && t[0].length() == length && t[0].chars().allMatch(c -> BASES.indexOf(c) >= 0)) {
                into.put(t[0], value(t[1]));
            }
        }
        if (into.isEmpty()) {
            throw new IOException("no special hairpins of length " + length + " found");
        }
    }

    // ------------------------------------------------------------------------------------------
    // Printing (for checking)

    /** Prints every table, in the layout of the arrays (index 0 = unknown base / no pair). */
    public void print(PrintStream out) {
        out.println("# Turner 2004 parameters from the NNDB, dcal/mol");
        out.printf("SCALAR TERMINAL_AU %d%nSCALAR ML_CLOSING %d%nSCALAR ML_INTERN %d%nSCALAR ML_BASE %d%n",
                TERMINAL_AU_GU, ML_CLOSING, ML_INTERN, ML_BASE);
        out.printf("SCALAR NINIO %d%nSCALAR MAX_NINIO %d%nSCALAR LXC %.3f%n", ninio, MAX_NINIO, LXC);
        printTable(out, "STACK", stack, 7, 7);
        printTable(out, "MISMATCH_H", mismatchHairpin, 7, 5, 5);
        printTable(out, "MISMATCH_I", mismatchInterior, 7, 5, 5);
        printTable(out, "MISMATCH_1NI", mismatchInterior1n, 7, 5, 5);
        printTable(out, "MISMATCH_23I", mismatchInterior23, 7, 5, 5);
        printTable(out, "MISMATCH_M", mismatchMulti, 7, 5, 5);
        printTable(out, "MISMATCH_EXT", mismatchExterior, 7, 5, 5);
        printTable(out, "DANGLE5", dangle5, 7, 5);
        printTable(out, "DANGLE3", dangle3, 7, 5);
        printTable(out, "INT11", int11, 7, 7, 5, 5);
        printTable(out, "INT21", int21, 7, 7, 5, 5, 5);
        printTable(out, "INT22", int22, 7, 7, 5, 5, 5, 5);
        printTable(out, "HAIRPIN", hairpin, 31);
        printTable(out, "BULGE", bulge, 31);
        printTable(out, "INTERNAL", internal, 31);
        for (var e : Map.of("TETRALOOP", tetraloops, "TRILOOP", triloops, "HEXALOOP", hexaloops).entrySet()) {
            for (var loop : e.getValue().entrySet()) {
                out.println(e.getKey() + " " + loop.getKey() + " " + loop.getValue());
            }
        }
    }

    private static void printTable(PrintStream out, String name, Object array, int... dims) {
        StringBuilder sb = new StringBuilder("TABLE ").append(name);
        for (int d : dims) {
            sb.append(' ').append(d);
        }
        out.println(sb);
        List<Integer> flat = new ArrayList<>();
        flatten(array, flat);
        for (int k = 0; k < flat.size(); k += 25) {
            List<Integer> part = flat.subList(k, Math.min(flat.size(), k + 25));
            out.println(String.join(" ", part.stream().map(String::valueOf).toList()));
        }
    }

    private static void flatten(Object array, List<Integer> into) {
        if (array instanceof int[] a) {
            for (int v : a) {
                into.add(v);
            }
        } else {
            for (Object o : (Object[]) array) {
                flatten(o, into);
            }
        }
    }

    /** Print all tables: {@code java RNATurnerParser2004 NNDB/turner04}. */
    public static void main(String[] args) throws IOException {
        if (args.length != 1) {
            System.err.println("usage: java org.nmrfx.structure.rna.thermo.RNATurnerParser2004 <NNDB turner04 directory>");
            System.exit(2);
        }
        load(Path.of(args[0])).print(System.out);
    }
}
