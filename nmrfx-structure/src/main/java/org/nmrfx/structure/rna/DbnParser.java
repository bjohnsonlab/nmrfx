package org.nmrfx.structure.rna;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Deque;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.OptionalDouble;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

public class DbnParser {

    // Matches the structure string and an optional trailing energy like "(-3.20)" or "[-3.20]"
    private static final Pattern STRUCTURE_LINE_PATTERN = Pattern.compile(
            "^\\s*([^\\s]+)(?:\\s+[\\(\\[]\\s*([+-]?\\d+(?:\\.\\d+)?)\\s*[\\)\\]])?\\s*$"
    );

    // Valid RNA/DNA bases including standard IUPAC ambiguity codes
    private static final Pattern SEQUENCE_PATTERN = Pattern.compile("^[ACGUTNRYSWKMBDHV]+$");

    // Bracket pair definitions: opening char -> closing char
    private static final Map<Character, Character> BRACKET_PAIRS = createBracketMap();

    private static Map<Character, Character> createBracketMap() {
        Map<Character, Character> map = new HashMap<>();
        map.put('(', ')');
        map.put('[', ']');
        map.put('{', '}');
        map.put('<', '>');
        for (char c = 'A'; c <= 'Z'; c++) {
            map.put(c, Character.toLowerCase(c));
        }
        return Collections.unmodifiableMap(map);
    }

    public record DbnEntry(
            String name,
            Optional<String> description,
            String sequence,
            String dotBracket,
            OptionalDouble energy,
            int[] pairMap // 0-based index array: pairMap[i] = j (or -1 if unpaired)
    ) {
        public int length() {
            return sequence.length();
        }

        public boolean isPaired(int zeroBasedIndex) {
            return pairMap[zeroBasedIndex] != -1;
        }
    }

    /**
     * Parses all entries in a single- or multi-sequence .dbn / .vienna file.
     */
    public static List<DbnEntry> parseFile(Path filePath) throws IOException {
        try (BufferedReader reader = Files.newBufferedReader(filePath)) {
            return parseReader(reader);
        }
    }

    /**
     * Parses all DBN entries from a BufferedReader.
     */
    public static List<DbnEntry> parseReader(BufferedReader reader) throws IOException {
        List<DbnEntry> entries = new ArrayList<>();
        String line;
        String currentHeader = null;
        StringBuilder seqBuilder = new StringBuilder();
        String structureLine = null;

        while ((line = reader.readLine()) != null) {
            String trimmed = line.trim();
            if (trimmed.isEmpty()) {
                continue;
            }

            if (trimmed.startsWith(">")) {
                if (currentHeader != null) {
                    entries.add(buildAndValidateEntry(currentHeader, seqBuilder.toString(), structureLine));
                }
                currentHeader = trimmed.substring(1).trim();
                seqBuilder.setLength(0);
                structureLine = null;
            } else {
                if (currentHeader == null) {
                    throw new IllegalArgumentException("DBN content found before '>' header line: " + trimmed);
                }
                if (structureLine != null) {
                    throw new IllegalArgumentException("Unexpected extra line after structure for entry: " + currentHeader);
                }
                if (isSequenceLine(trimmed)) {
                    seqBuilder.append(trimmed.toUpperCase());
                } else {
                    structureLine = trimmed;
                }
            }
        }

        if (currentHeader != null) {
            entries.add(buildAndValidateEntry(currentHeader, seqBuilder.toString(), structureLine));
        }

        if (entries.isEmpty()) {
            throw new IllegalArgumentException("DBN input contains no valid entries.");
        }

        return Collections.unmodifiableList(entries);
    }

    /**
     * Gatekeeper method to check whether a file is a valid DBN file without throwing exceptions.
     */
    public static boolean isValidDbnFile(Path filePath) {
        if (filePath == null || !Files.isRegularFile(filePath) || !Files.isReadable(filePath)) {
            return false;
        }
        try (BufferedReader reader = Files.newBufferedReader(filePath)) {
            return isValidDbnReader(reader);
        } catch (IOException | IllegalArgumentException e) {
            return false;
        }
    }

    public static boolean isValidDbnReader(BufferedReader reader) {
        if (reader == null) {
            return false;
        }
        try {
            List<DbnEntry> entries = parseReader(reader);
            return !entries.isEmpty();
        } catch (IOException | IllegalArgumentException e) {
            return false;
        }
    }

    private static boolean isSequenceLine(String line) {
        return SEQUENCE_PATTERN.matcher(line.toUpperCase()).matches();
    }

    private static DbnEntry buildAndValidateEntry(String rawHeader, String sequence, String rawStructureLine) {
        if (rawHeader.isEmpty()) {
            throw new IllegalArgumentException("Empty header name after '>'.");
        }
        if (sequence.isEmpty()) {
            throw new IllegalArgumentException("Missing sequence for entry: " + rawHeader);
        }
        if (rawStructureLine == null || rawStructureLine.isEmpty()) {
            throw new IllegalArgumentException("Missing dot-bracket structure for entry: " + rawHeader);
        }

        // Split header into ID and optional description
        String[] headerParts = rawHeader.split("\\s+", 2);
        String name = headerParts[0];
        Optional<String> description = headerParts.length > 1
                ? Optional.of(headerParts[1])
                : Optional.empty();

        // Extract dot-bracket string and optional Vienna energy annotation
        Matcher matcher = STRUCTURE_LINE_PATTERN.matcher(rawStructureLine);
        if (!matcher.matches()) {
            throw new IllegalArgumentException("Malformed structure line for " + name + ": " + rawStructureLine);
        }

        String dotBracket = matcher.group(1);
        String energyStr = matcher.group(2);
        OptionalDouble energy = (energyStr != null && !energyStr.isEmpty())
                ? OptionalDouble.of(Double.parseDouble(energyStr))
                : OptionalDouble.empty();

        if (sequence.length() != dotBracket.length()) {
            throw new IllegalArgumentException(String.format(
                    "Length mismatch in '%s': sequence has %d bases, but structure has %d symbols.",
                    name, sequence.length(), dotBracket.length()
            ));
        }

        int[] pairMap = parseAndValidateBrackets(dotBracket, name);
        return new DbnEntry(name, description, sequence, dotBracket, energy, pairMap);
    }

    /**
     * Validates balanced brackets independently per bracket type (allowing crossing pseudoknots)
     * and returns a 0-based pairing array (-1 indicates unpaired).
     */
    public static int[] parseAndValidateBrackets(String dotBracket, String entryName) {
        int n = dotBracket.length();
        int[] pairMap = new int[n];
        for (int i = 0; i < n; i++) {
            pairMap[i] = -1;
        }

        // Maintain a separate LIFO stack for each opening bracket character
        Map<Character, Deque<Integer>> stacks = new HashMap<>();
        Map<Character, Character> closingToOpening = new HashMap<>();
        for (Map.Entry<Character, Character> entry : BRACKET_PAIRS.entrySet()) {
            stacks.put(entry.getKey(), new ArrayDeque<>());
            closingToOpening.put(entry.getValue(), entry.getKey());
        }

        for (int i = 0; i < n; i++) {
            char ch = dotBracket.charAt(i);

            if (ch == '.') {
                continue;
            } else if (BRACKET_PAIRS.containsKey(ch)) {
                stacks.get(ch).push(i);
            } else if (closingToOpening.containsKey(ch)) {
                char openChar = closingToOpening.get(ch);
                Deque<Integer> stack = stacks.get(openChar);
                if (stack.isEmpty()) {
                    throw new IllegalArgumentException(String.format(
                            "Unmatched closing bracket '%c' at position %d in '%s'.", ch, i + 1, entryName
                    ));
                }
                int partnerIdx = stack.pop();
                pairMap[partnerIdx] = i;
                pairMap[i] = partnerIdx;
            } else {
                throw new IllegalArgumentException(String.format(
                        "Invalid dot-bracket character '%c' at position %d in '%s'.", ch, i + 1, entryName
                ));
            }
        }

        // Check for any unclosed opening brackets
        for (Map.Entry<Character, Deque<Integer>> entry : stacks.entrySet()) {
            if (!entry.getValue().isEmpty()) {
                int unclosedPos = entry.getValue().peek() + 1;
                throw new IllegalArgumentException(String.format(
                        "Unclosed opening bracket '%c' at position %d in '%s'.",
                        entry.getKey(), unclosedPos, entryName
                ));
            }
        }

        return pairMap;
    }

    // Ordered bracket tiers from standard nested stems to higher-order pseudoknots
    private static final char[][] ORDERED_TIERS = createOrderedTiers();

    private static char[][] createOrderedTiers() {
        char[][] tiers = new char[30][2];
        tiers[0] = new char[]{'(', ')'};
        tiers[1] = new char[]{'[', ']'};
        tiers[2] = new char[]{'{', '}'};
        tiers[3] = new char[]{'<', '>'};
        for (int i = 0; i < 26; i++) {
            char upper = (char) ('A' + i);
            tiers[4 + i] = new char[]{upper, Character.toLowerCase(upper)};
        }
        return tiers;
    }

    /**
     * Converts a 0-based symmetric pairMap (pairMap[i] = j, or -1 if unpaired)
     * into a valid dot-bracket string, automatically assigning pseudoknot tiers.
     *
     * @param pairMap 0-based array of base-pair partner indices (-1 for unpaired)
     * @return Valid dot-bracket representation
     * @throws IllegalArgumentException if pairMap is asymmetric, out of bounds, or exceeds 30 pseudoknot tiers
     */
    public static String toDotBracket(int[] pairMap) {
        if (pairMap == null) {
            throw new IllegalArgumentException("pairMap cannot be null.");
        }

        int n = pairMap.length;
        char[] result = new char[n];
        for (int i = 0; i < n; i++) {
            result[i] = '.';
        }

        // Track assigned pairs (i, j) per tier to detect crossings
        List<List<int[]>> tierPairs = new ArrayList<>();

        for (int i = 0; i < n; i++) {
            int j = pairMap[i];
            if (j == -1) {
                continue;
            }

            // Validate bounds, self-pairing, and symmetry
            if (j < 0 || j >= n || j == i) {
                throw new IllegalArgumentException(
                        "Invalid pair index " + j + " at position " + i
                );
            }
            if (pairMap[j] != i) {
                throw new IllegalArgumentException(
                        String.format("Asymmetric pairMap: %d -> %d, but %d -> %d", i, j, j, pairMap[j])
                );
            }

            // Process each base pair once from its 5' side (i < j)
            if (i < j) {
                int assignedTier = -1;

                for (int t = 0; t < tierPairs.size(); t++) {
                    if (!crossesAny(i, j, tierPairs.get(t))) {
                        assignedTier = t;
                        break;
                    }
                }

                if (assignedTier == -1) {
                    if (tierPairs.size() >= ORDERED_TIERS.length) {
                        throw new IllegalArgumentException(
                                "Structure exceeds maximum supported pseudoknot depth (" + ORDERED_TIERS.length + " tiers)."
                        );
                    }
                    assignedTier = tierPairs.size();
                    tierPairs.add(new ArrayList<>());
                }

                tierPairs.get(assignedTier).add(new int[]{i, j});
                result[i] = ORDERED_TIERS[assignedTier][0];
                result[j] = ORDERED_TIERS[assignedTier][1];
            }
        }

        return new String(result);
    }

    /**
     * Checks if pair (i, j) with i < j crosses any existing pair (a, b) with a < b.
     * Since we iterate i in ascending order, a <= i is guaranteed; crossing occurs iff a < i < b < j.
     */
    private static boolean crossesAny(int i, int j, List<int[]> existingPairs) {
        for (int[] pair : existingPairs) {
            int a = pair[0];
            int b = pair[1];
            if (a < i && i < b && b < j) {
                return true;
            }
        }
        return false;
    }


}
