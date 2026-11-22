package org.nmrfx.structure.rna;

import org.nmrfx.chemistry.io.MoleculeIOException;
import org.nmrfx.chemistry.io.Sequence;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

public class RNAConnectionTable {

    /**
     * Regex breakdown:
     * ^\s*(\d+)                                      -> Group 1: Required residue count
     * (?:                                            -> Start optional non-capturing block
     * \s+                                          -> Required whitespace separator
     * (?:(?:ENERGY|dG)\s*=\s*([+-]?\d+(?:\.\d+)?))? -> Group 2: Optional energy value (supports ENERGY= or dG=)
     * \s*                                          -> Optional whitespace before name
     * (.*?)                                        -> Group 3: Optional sequence name/description
     * )?\s*$                                         -> End optional block and trailing whitespace
     */
    private static final Pattern HEADER_PATTERN = Pattern.compile(
            "^\\s*(\\d+)(?:\\s+(?:(?:ENERGY|dG)\\s*=\\s*([+-]?\\d+(?:\\.\\d+)?))?\\s*(.*?))?\\s*$",
            Pattern.CASE_INSENSITIVE
    );

    private static final Pattern ROW_PATTERN = Pattern.compile(
            "^\\s*(\\d+)\\s+([A-Za-z])\\s+(\\d+)\\s+(\\d+)\\s+(\\d+)\\s+(\\d+)\\s*$"
    );

    public record CtStructure(
            CtHeader header,
            List<CtRow> rows
    ) {
    }


    public record CtHeader(
            int residueCount,
            OptionalDouble energy,
            Optional<String> name
    ) {
    }

    public record CtRow(
            int index,
            char base,
            int prevIndex,
            int nextIndex,
            int pairIndex,
            int historicalIndex
    ) {
        public boolean isPaired() {
            return pairIndex > 0;
        }
    }

    public static CtHeader parse(String headerLine) {
        if (headerLine == null || headerLine.isBlank()) {
            throw new IllegalArgumentException("Header line cannot be null or empty.");
        }

        Matcher matcher = HEADER_PATTERN.matcher(headerLine);
        if (!matcher.matches()) {
            throw new IllegalArgumentException("Invalid CT header format: " + headerLine);
        }

        int residueCount = Integer.parseInt(matcher.group(1));

        String energyStr = matcher.group(2);
        OptionalDouble energy = (energyStr != null && !energyStr.isEmpty())
                ? OptionalDouble.of(Double.parseDouble(energyStr))
                : OptionalDouble.empty();

        String nameStr = matcher.group(3);
        Optional<String> name = (nameStr != null && !nameStr.isBlank())
                ? Optional.of(nameStr.trim())
                : Optional.empty();

        return new CtHeader(residueCount, energy, name);
    }

    public static CtRow parseRow(String rowLine, int maxResidues) {
        if (rowLine == null || rowLine.isBlank()) {
            throw new IllegalArgumentException("Row line cannot be null or empty.");
        }

        Matcher matcher = ROW_PATTERN.matcher(rowLine);
        if (!matcher.matches()) {
            throw new IllegalArgumentException("Invalid CT row format: " + rowLine);
        }

        int index = Integer.parseInt(matcher.group(1));
        char base = Character.toUpperCase(matcher.group(2).charAt(0));
        int prevIndex = Integer.parseInt(matcher.group(3));
        int nextIndex = Integer.parseInt(matcher.group(4));
        int pairIndex = Integer.parseInt(matcher.group(5));
        int historicalIndex = Integer.parseInt(matcher.group(6));

        if (index < 1 || index > maxResidues) {
            throw new IllegalArgumentException(
                    "Row index " + index + " out of bounds [1, " + maxResidues + "]: " + rowLine
            );
        }
        if (pairIndex < 0 || pairIndex > maxResidues || pairIndex == index) {
            throw new IllegalArgumentException(
                    "Invalid pair index " + pairIndex + " at position " + index + ": " + rowLine
            );
        }

        return new CtRow(index, base, prevIndex, nextIndex, pairIndex, historicalIndex);
    }

    public static Optional<CtStructure> getCtStructure(Path path) throws IOException, MoleculeIOException {
        List<String> lines = Files.readAllLines(path);
        CtStructure ctStructure = null;
        if (lines.size() > 2) {
            CtHeader header = parse(lines.getFirst());
            int nResidues = header.residueCount;

            List<CtRow> rows = new ArrayList<>(nResidues);
            for (String line : lines.subList(1, lines.size())) {
                if (line.isBlank()) {
                    continue;
                }
                CtRow row = parseRow(line, nResidues);
                int expectedIndex = rows.size() + 1;
                if (row.index() != expectedIndex) {
                    throw new IllegalArgumentException(
                            "Expected row index " + expectedIndex + " but found " + row.index()
                    );
                }
                rows.add(row);
            }
            ctStructure = new CtStructure(header, Collections.unmodifiableList(rows));
        }
        return Optional.ofNullable(ctStructure);

    }

    public static Optional<DbnParser.DbnEntry> parseFile(Path path) throws IOException, MoleculeIOException {
        DbnParser.DbnEntry dbnEntry = null;
        var ctOpt = getCtStructure(path);

        if (ctOpt.isPresent()) {
            CtStructure ctStructure = ctOpt.get();
            StringBuilder stringBuilder = new StringBuilder();
            int[] pairMap = new int[ctStructure.header().residueCount];
            int i = 0;
            for (CtRow ctRow : ctStructure.rows) {
                stringBuilder.append(ctRow.base);
                pairMap[i] = ctRow.pairIndex - 1;
            }
            String dotBracket = DbnParser.toDotBracket(pairMap);
            Sequence sequence = new Sequence();
            List<String> seq = Sequence.getSequence(stringBuilder.toString());
            String name = path.getFileName().toString();
            int dot = name.indexOf(".");
            if (dot != -1) {
                name = name.substring(0, dot);
            }
            dbnEntry = new DbnParser.DbnEntry(name, Optional.empty(), stringBuilder.toString(), dotBracket, ctStructure.header.energy, pairMap);
        }
        return Optional.of(dbnEntry);
    }


    public static boolean isValidCtFile(Path filePath) {
        if (filePath == null || !Files.isRegularFile(filePath) || !Files.isReadable(filePath)) {
            return false;
        }

        try {
            Optional<CtStructure> ctOpt = getCtStructure(filePath);
            if (ctOpt.isPresent()) {
                return ctOpt.get().header.residueCount > 0;
            } else {
                return false;
            }
        } catch (IOException | IllegalArgumentException | MoleculeIOException e) {
            return false;
        }
    }

    public static Optional<int[]> getPairMap(String pairString, int seqLen) {
        String[] pairFields = pairString.split(",");
        int[] pairMap = new int[seqLen];
        Arrays.fill(pairMap, -1);
        try {
            for (int i = 0; i < pairFields.length; i += 2) {
                int iPos = Integer.parseInt(pairFields[i]);
                int jPos = Integer.parseInt(pairFields[i + 1]);
                if (jPos > iPos) {
                    pairMap[iPos] = jPos;
                    pairMap[jPos] = iPos;
                }
            }
        } catch (NumberFormatException numberFormatException) {
            pairMap = null;
        }
        return Optional.ofNullable(pairMap);
    }

    public static List<DbnParser.DbnEntry> parseTrainFile(Path path) throws IOException, MoleculeIOException {
        List<String> lines = Files.readAllLines(path);
        List<DbnParser.DbnEntry> dbnEntries = new ArrayList<>();
        int iLine = 0;
        for (String line : lines) {
            String[] fields = line.trim().split(";");
            if (fields.length > 1) {
                String seq = fields[0];
                String pairs = fields[1];
                var pairMapOpt = getPairMap(pairs, seq.length());
                if (pairMapOpt.isPresent()) {
                    String name;
                    if (fields.length > 2) {
                        name = fields[2];
                    } else {
                        name = "RNA" + (iLine + 1);
                    }
                    String dotBracket = DbnParser.toDotBracket(pairMapOpt.get());
                    DbnParser.DbnEntry dbnEntry = new DbnParser.DbnEntry(name, Optional.empty(), seq, dotBracket, OptionalDouble.empty(), pairMapOpt.get());
                    dbnEntries.add(dbnEntry);
                    iLine++;
                }
            }
        }

        return dbnEntries;
    }


    public static boolean isValidTrainFile(Path filePath) {
        if (filePath == null || !Files.isRegularFile(filePath) || !Files.isReadable(filePath)) {
            return false;
        }
        String line = null;
        try (BufferedReader reader = Files.newBufferedReader(filePath, StandardCharsets.UTF_8)) {
            line = reader.readLine(); // Returns null if the file is empty
        } catch (IOException ioException) {
            return false;
        }
        boolean ok = false;
        if (line != null) {
            String[] fields = line.trim().split(";");
            if (fields.length > 1) {
                if (DbnParser.isSequenceLine(fields[0]) && getPairMap(fields[1], fields[0].length()).isPresent()) {
                    ok = true;
                }
            }
        }
        return ok;
    }
}