/*
 * Copyright (c) 2004-2014 One Moon Scientific, Inc., Westfield, N.J., USA
 *
 */
package org.nmrfx.structure.rna;

import org.apache.commons.math3.analysis.MultivariateFunction;
import org.apache.commons.math3.optim.*;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;
import org.apache.commons.math3.optim.nonlinear.scalar.ObjectiveFunction;
import org.apache.commons.math3.optim.nonlinear.scalar.noderiv.CMAESOptimizer;
import org.apache.commons.math3.random.MersenneTwister;
import org.apache.commons.math3.random.RandomGenerator;
import org.apache.commons.math3.util.Precision;
import org.nmrfx.chemistry.Polymer;
import org.nmrfx.chemistry.Residue;
import org.nmrfx.structure.chemistry.Molecule;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import java.util.*;

public class SSLayout implements MultivariateFunction {

    private static final Logger log = LoggerFactory.getLogger(SSLayout.class);
    private final BasePairRecord[] basePairRecords;
    private final double[] baseBondLength;
    StructureType[] structureTypes;
    public SSGen.SSTypes[] ssClass;
    private final double[] values;
    private final double[][] coords;
    private final boolean[] coordsSet;
    private final double targetSeqDistance = 1.0;
    private final double targetPairDistance = 1.0;
    private final int nNuc;
    private int nSet;
    private final int[] nucChain;
    int limit = 10;
    int nLoops = 0;
    int[] hingeList = null;
    List<List<String>> sequences;
    List<List<Residue>> residues;
    public static final RandomGenerator DEFAULT_RANDOMGENERATOR = new MersenneTwister(1);
    double overlapWeight = 20.0;
    double linearWeight = 1.0;
    double rgWeight = 0.0;
    double initAngle = 0.0;
    double bulgeAngle = 0.1;
    double terminalAngle;
    List<HelixBounds> helixBoundsList = new ArrayList<>();
    List<Loop> loopList = new ArrayList<>();
    int valueBaseStart = 0;
    int valueBaseEnd = Integer.MAX_VALUE;

    public enum NodeAdjusterType {
        OFF,
        HINGE,
        BASE_LENGTH,
        NONPAIR_ANGLE,
        BULGE_ANGLE,
        LOOP_FRACTION;
    }

    private Map<Integer, Double> hingeAngles = new HashMap<>();
    private Map<Integer, Double> baseLengths = new HashMap<>();
    private Map<Integer, Double> bulgeAngles = new HashMap<>();
    private Map<Integer, Double> nonPairedAngles = new HashMap<>();
    private Map<Integer, Double> loopFractions = new HashMap<>();
    List<OverlapCircle> overlapCircles = new ArrayList<>();

    record OverlapCircle(double x, double y, double r) {
        double overlap(OverlapCircle overlapCircle) {
            double dX = x - overlapCircle.x;
            double dY = y - overlapCircle.y;
            double distance = Math.sqrt(dX * dX + dY * dY);
            double overlap = 0.0;
            double sumRadii = (r + overlapCircle.r) * 1.5;
            if (distance < sumRadii) {
                overlap = sumRadii - distance;
            }
            return overlap * overlap;
        }
    }

    public record BasePairRecord(int start, int end, int level) {
        public boolean isPaired() {
            return end >= 0 && level == 0;
        }

        public boolean isPaired(int target) {
            return end == target;
        }

        public boolean isPairedAnyLevel() {
            return end >= 0;
        }

    }

    public SSLayout(int... nValues) {
        int n = 0;
        for (int nValue : nValues) {
            n += nValue;
        }
        nucChain = new int[n];
        int k = 0;
        for (int i = 0; i < nValues.length; i++) {
            for (int j = 0; j < nValues[i]; j++) {
                nucChain[k++] = i;
            }
        }
        nNuc = n;
        basePairRecords = new BasePairRecord[n];
        baseBondLength = new double[n];
        values = new double[nNuc * 2];
        coords = new double[2][nNuc];
        coordsSet = new boolean[nNuc];
        structureTypes = new StructureType[nNuc];

        ssClass = new SSGen.SSTypes[nNuc];

        for (int i = 0; i < n; i++) {
            basePairRecords[i] = new BasePairRecord(i, -1, 0);
            baseBondLength[i] = targetSeqDistance;
        }
    }


    public static SSLayout createLayout(Molecule mol) {
        List<List<String>> sequences = setupSequence(mol);
        int[] seqLens = new int[sequences.size()];
        int i = 0;
        for (List<String> sequence : sequences) {
            seqLens[i++] = sequence.size();
        }
        SSLayout ssLayout = new SSLayout(seqLens);
        ssLayout.sequences = sequences;
        ssLayout.residues = setupResidues(mol);
        return ssLayout;
    }

    interface StructureType {

        int getID();

    }

    class Loop implements StructureType {

        final List<Integer> bases;
        final List<HelixBounds> helices;
        final List<Integer> helixLoopPos;
        final int id;
        HelixBounds startHelix = null;
        OverlapCircle overlapCircle;

        Loop(List<Integer> bases, List<HelixBounds> helices, List<Integer> helixLoopPos, int iLoop) {
            this.bases = new ArrayList<>(bases);
            this.helices = new ArrayList<>(helices);
            this.helixLoopPos = new ArrayList<>(helixLoopPos);
            id = iLoop;
            loopList.add(this);
        }

        void setOverlapCircle(OverlapCircle overlapCircle) {
            this.overlapCircle = overlapCircle;
        }

        public int getID() {
            return id;
        }

        public void startHelix(HelixBounds helixBounds) {
            this.startHelix = helixBounds;
        }

        public HelixBounds startHelix() {
            return startHelix;
        }

        public boolean isBulge3() {
            boolean ok = false;
            if (helices.size() == 1) {
                int i0 = bases.get(0);
                int i1 = bases.get(1);
                if (basePairRecords[i0].isPaired() && basePairRecords[i1].isPaired()) {
                    ok = true;
                }
            }
            return ok;
        }

        public boolean isBulge5() {
            boolean ok = false;
            if (helices.size() == 1) {
                int i0 = bases.getLast();
                int i1 = bases.get(bases.size() - 2);
                if (basePairRecords[i0].isPaired() && basePairRecords[i1].isPaired()) {
                    ok = true;
                }
            }
            return ok;
        }

        public int getMaxHelix() {
            int maxSize = 0;
            int maxI = -1;
            for (int i = 0; i < helices.size(); i++) {
                HelixBounds helixBounds = helices.get(i);
                int helixSize = helixBounds.size();
                if (helixSize > maxSize) {
                    maxSize = helixSize;
                    maxI = i;
                }
            }
            return maxI;
        }

        public int[] getNSideHelices() {
            int iMax = getMaxHelix();
            int nHelicies = getNHelices();
            if (nHelicies <= 1) {
                return new int[]{0, 0};
            } else {
                int nLeft = iMax;
                int nRight = nHelicies - 1 - iMax;
                return new int[]{nLeft, nRight};
            }
        }

        public int[] getNSideSegments() {
            int iMax = getMaxHelix();
            int iBPMax = helixLoopPos.get(iMax);
            int nHelicies = getNHelices();

            if (nHelicies == 0) {
                return new int[]{0, 0};
            } else {
                int nLeft = iBPMax;
                int nRight = bases.size() - 1 - (iBPMax + 1);
                return new int[]{nLeft, nRight};
            }
        }

        public int getNHelices() {
            return helices.size();
        }
    }

    public static List<List<Residue>> setupResidues(Molecule mol) {
        List<List<Residue>> residuesList = new ArrayList<>();
        for (Polymer polymer : mol.getPolymers()) {
            if (polymer.isRNA() || polymer.isDNA()) {
                List<Residue> residues = new ArrayList<>();
                residuesList.add(residues);
                residues.addAll(polymer.getResidues());
            }
        }
        return residuesList;

    }

    public static List<List<String>> setupSequence(Molecule mol) {
        List<List<String>> sequences = new ArrayList<>();
        List<List<Residue>> residuesList = new ArrayList<>();
        for (Polymer polymer : mol.getPolymers()) {
            if (polymer.isRNA() || polymer.isDNA()) {
                List<String> sequence = new ArrayList<>();
                List<Residue> residues = new ArrayList<>();
                sequences.add(sequence);
                residuesList.add(residues);
                residues.addAll(polymer.getResidues());
                for (Residue residue : polymer.getResidues()) {
                    String resName = residue.getName();
                    if (resName.length() > 1) {
                        resName = resName.substring(1, 2);
                    } else {
                        resName = resName.substring(0, 1);
                    }
                    sequence.add(resName + residue.getNumber());
                }
            }
        }
        return sequences;

    }

    public List<List<String>> getSequences() {
        return sequences;
    }

    public List<List<Residue>> getResidues() {
        return residues;
    }

    public void addPair(int i, int j, int level) {
        basePairRecords[i] = new BasePairRecord(i, j, level);
        basePairRecords[j] = new BasePairRecord(j, i, level);
    }

    public void dumpPairs() {
        if (log.isDebugEnabled()) {
            StringBuilder pairStr = new StringBuilder();
            for (int i = 0; i < basePairRecords.length; i++) {
                pairStr.append(String.format("%4d %4d%n", i, basePairRecords[i].end()));
            }
            log.debug(pairStr.toString());
        }
    }

    private void doNoBasePairs() {
        double a = nNuc / 2.0;
        double b = a / 1.5;
        double angle = Math.PI - Math.PI / 4;
        double deltaAngle = (2.0 * Math.PI - Math.PI / 2.0) / nNuc;
        for (int i = 0; i < nNuc; i++) {
            double x = a * Math.cos(angle);
            double y = b * Math.sin(angle);
            setXY(i, x, y);
            angle -= deltaAngle;
        }
        for (int i = 0; i < nNuc; i++) {
            values[i * 2] = coords[0][i];
            values[i * 2 + 1] = coords[1][i];
        }
    }

    public double[] getDXY(double x0, double y0, double x1, double y1, double len) {
        double dX = x1 - x0;
        double dY = y1 - y0;
        double len0 = Math.sqrt(dX * dX + dY * dY);
        dX = dX * len / len0;
        dY = dY * len / len0;
        return new double[]{dX, dY};

    }

    public void fillPairsNew() {
        int nBP = 0;
        for (int i = 0; i < nNuc; i++) {
            if (basePairRecords[i].isPaired()) {
                nBP++;
            }
        }
        if (nBP == 0) {
            Arrays.fill(coordsSet, false);
            Arrays.fill(structureTypes, null);
            Arrays.fill(ssClass, SSGen.SSTypes.NONLOOP);
            doNoBasePairs();
            return;
        }
        nSet = 0;
        Arrays.fill(coordsSet, false);
        Arrays.fill(structureTypes, null);
        Arrays.fill(ssClass, SSGen.SSTypes.NONLOOP);
        overlapCircles.clear();
        helixBoundsList.clear();
        loopList.clear();
        try {
            HelixBounds startSearch = new HelixBounds(0, nNuc - 1);
            var hStart = findStart(startSearch);
            if (hStart.isPresent()) {
                setXY(hStart.get().startI, 0.0, 0.0);
                double dX1 = targetPairDistance;
                double dY1 = 0;
                Double hingeAngle = hingeAngles.get(hStart.get().startI + 1);
                double angle = initAngle;
                if (hingeAngle != null) {
                    //angle -= hingeAngle;
                }
                double angleR = Math.toRadians(angle);
                double x1 = dX1 * Math.cos(angleR) - dY1 * Math.sin(angleR);
                double y1 = dX1 * Math.sin(angleR) + dY1 * Math.cos(angleR);
                setXY(hStart.get().startJ, x1, y1);

                doHelix(hStart.get());
                int lastFill = 0;
                int start = hStart.get().startI;
                while (true) {
                    lastFill = fillPrevious(start);
                    if (lastFill > 0) {
                        var hStart2 = findPreviousHelix(lastFill);
                        if (hStart2.isPresent()) {
                            double lastX = coords[0][lastFill];
                            double lastY = coords[1][lastFill];
                            double dxy[] = getDXY(lastX, lastY, coords[0][lastFill + 1], coords[1][lastFill + 1], targetSeqDistance);
                            setXY(hStart2.get().startI, lastX - dxy[0], lastY - dxy[1]);
                            doHelix(hStart2.get());
                            start = hStart2.get().startI;
                        }
                    } else {
                        break;
                    }
                }
                start = hStart.get().startJ;
                while (true) {
                    lastFill = fillNext(start);
                    if (lastFill < nNuc - 1) {
                        var hStart2 = findNextHelix(lastFill);
                        if (hStart2.isPresent()) {
                            double lastX = coords[0][lastFill];
                            double lastY = coords[1][lastFill];
                            double dxy[] = getDXY(coords[0][lastFill - 1], coords[1][lastFill - 1], lastX, lastY, targetSeqDistance);
                            setXY(hStart2.get().startJ, lastX + dxy[0], lastY + dxy[1]);
                            doHelix(hStart2.get());
                            start = hStart2.get().startJ;
                        }
                    } else {
                        break;
                    }
                }
            }
            fillEnds();

            for (int i = 0; i < nNuc; i++) {
                values[i * 2] = coords[0][i];
                values[i * 2 + 1] = coords[1][i];
            }
        } catch (ArrayIndexOutOfBoundsException aiE) {
            log.warn(aiE.getMessage(), aiE);
        }
    }

    final class HelixBounds {
        private final int startI;
        private final int startJ;
        private final int id;
        private Loop startLoop = null;
        private Loop endLoop = null;
        private int endI;
        private int endJ;
        private final List<OverlapCircle> overlapCircles = new ArrayList<>();

        HelixBounds(int startI, int startJ) {
            this.startI = startI;
            this.startJ = startJ;
            this.id = helixBoundsList.size();
            this.startLoop = startLoop;
            helixBoundsList.add(this);
        }

        void startLoop(Loop startLoop) {
            this.startLoop = startLoop;
        }

        Loop startLoop() {
            return startLoop;
        }

        void endLoop(Loop endLoop) {
            this.endLoop = endLoop;
        }

        Loop endLoop() {
            return endLoop;
        }


        int size() {
            return Math.abs(startJ - startI);
        }

        public int startI() {
            return startI;
        }

        public int startJ() {
            return startJ;
        }

        public void end(int i, int j) {
            endI = i;
            endJ = j;
        }

        @Override
        public boolean equals(Object obj) {
            if (obj == this) return true;
            if (obj == null || obj.getClass() != this.getClass()) return false;
            var that = (HelixBounds) obj;
            return this.startI == that.startI &&
                    this.startJ == that.startJ;
        }

        @Override
        public int hashCode() {
            return Objects.hash(startI, startJ);
        }

        @Override
        public String toString() {
            return "HelixBounds[" +
                    "startI=" + startI + ", " +
                    "startJ=" + startJ + ']';
        }

        void addOverlapCircle(OverlapCircle overlapCircle) {
            overlapCircles.add(overlapCircle);
        }
    }

    Optional<HelixBounds> findPreviousHelix(int start) {
        int startI = -1;
        int startJ = -1;
        for (int j = start; j >= 0; j--) {
            if (basePairRecords[j].isPaired()) {
                startJ = j;
                startI = basePairRecords[j].end;
                break;
            }
        }
        if (startI != -1) {
            return Optional.of(new HelixBounds(startI, startJ));
        } else {
            return Optional.empty();
        }
    }

    Optional<HelixBounds> findNextHelix(int start) {
        int startI = -1;
        int startJ = -1;
        for (int j = start; j < nNuc; j++) {
            if (basePairRecords[j].isPaired()) {
                startI = j;
                startJ = basePairRecords[j].end();
                break;
            }
        }
        if (startI != -1) {
            return Optional.of(new HelixBounds(startI, startJ));
        } else {
            return Optional.empty();
        }
    }

    Optional<HelixBounds> findStart(HelixBounds lastStart) {
        int startI = -1;
        int startJ = -1;
        int maxDelta = 0;
        for (int i = lastStart.startI; i <= lastStart.startJ; i++) {
            if (basePairRecords[i].isPaired()) {
                int j = basePairRecords[i].end();
                int delta = j - i;
                if (delta > maxDelta) {
                    maxDelta = delta;
                    startI = i;
                    startJ = j;
                }
            }
        }
        if (startI != -1) {
            return Optional.of(new HelixBounds(startI, startJ));
        } else {
            return Optional.empty();
        }
    }

    void doHelix(HelixBounds helixBounds) {
        List<HelixBounds> helixStarts = new ArrayList<>();
        helixStarts.add(helixBounds);

        ssClass[helixBounds.startI] = SSGen.SSTypes.HELIX;
        ssClass[helixBounds.startJ] = SSGen.SSTypes.HELIX;

        Loop startLoop = null;
        while (!helixStarts.isEmpty()) {
            HelixBounds hB = helixStarts.get(0);
            Optional<Loop> optLoop = analyzeHelix(hB, startLoop);
            helixStarts.remove(0);
            if (optLoop.isPresent()) {
                Loop loop = optLoop.get();
                helixStarts.addAll(loop.helices);
                startLoop = loop;
            }
        }
    }

    record HelixPos(int i, int j) {
    }

    void setXY(int i, double x, double y) {
        coords[0][i] = x;
        coords[1][i] = y;
        nSet++;
        coordsSet[i] = true;
    }

    Optional<Loop> analyzeHelix(HelixBounds helixBounds, Loop startLoop) {
        int startI = helixBounds.startI;
        int startJ = helixBounds.startJ;
        helixBounds.startLoop(startLoop);
        int j = startJ;
        double deltaAngle = hingeAngles.computeIfAbsent(startI + 1, k -> new Double(0.0));
        int nPos = 0;
        Loop loop = null;

        for (int i = startI; i <= startJ; i++) {
            if (nSet >= nNuc) {
                break;
            }
            if ((basePairRecords[i + 1].isPaired()) && (basePairRecords[j - 1].isPaired()) && (basePairRecords[i + 1].end == (j - 1))) {
                helixBounds.end(i + 1, j - 1);
                if (coordsSet[i + 1]) {
                    break;
                }

                double useAngle = i == startI ? 0.0 : deltaAngle;
                setHelixCoords(i + 1, j - 1, (i != 0) && (i == startI), !basePairRecords[i + 2].isPaired() || !basePairRecords[j - 2].isPaired(), useAngle);
                if ((nPos % 2) == 0) {
                    double x1 = coords[0][i + 1];
                    double y1 = coords[1][i + 1];
                    double x2 = coords[0][j - 1];
                    double y2 = coords[1][j - 1];
                    double xCenter = (x1 + x2) / 2.0;
                    double yCenter = (y1 + y2) / 2.0;
                    double dX = x1 - x2;
                    double dY = y1 - y2;
                    double radius = Math.sqrt(dX * dX + dY * dY);
                    OverlapCircle overlapCircle = new OverlapCircle(xCenter, yCenter, radius);
                    helixBounds.addOverlapCircle(overlapCircle);
                }
                nPos++;
                j--;
            } else {
                loop = findLoop(i);
                loop.startHelix(helixBounds);
                helixBounds.endLoop(loop);
                if (loop.isBulge3()) {
                    setBulgeCoords(loop, false);
                } else if (loop.isBulge5()) {
                    setBulgeCoords(loop, true);
                } else {
                    setLoopCoords(loop);
                }
                break;
            }
        }


        return Optional.ofNullable(loop);
    }

    Loop findLoop(int i) {
        List<Integer> bases = new ArrayList<>();
        List<HelixBounds> loopBPList = new ArrayList<>();
        bases.add(i);
        int k = i + 1;
        List<Integer> helixLoopPos = new ArrayList<>();
        while (basePairRecords[k].end() != i) {
            bases.add(k);
            if (basePairRecords[k].isPaired()) {
                helixLoopPos.add(bases.size() - 1);
                HelixBounds helixBounds = new HelixBounds(k, basePairRecords[k].end());
                loopBPList.add(helixBounds);
                bases.add(basePairRecords[k].end());
                k = basePairRecords[k].end();
            }
            k++;
        }
        bases.add(k);
        Loop loop = new Loop(bases, loopBPList, helixLoopPos, nLoops);
        nLoops++;
        return loop;
    }

    public NodeAdjusterType getNodeAdjusterType(int i) {
        if (getHingeAngle(i) != null) {
            return NodeAdjusterType.HINGE;
        } else if (getBaseLength(i) != null) {
            return NodeAdjusterType.BASE_LENGTH;
        } else if (getLoopFraction(i) != null) {
            return NodeAdjusterType.LOOP_FRACTION;
        } else if (getBulgeAngle(i) != null) {
            return NodeAdjusterType.BULGE_ANGLE;
        } else if (getNonPairAngle(i) != null) {
            return NodeAdjusterType.NONPAIR_ANGLE;
        } else {
            return NodeAdjusterType.OFF;
        }
    }

    public void clearAllNodeTypes() {
        hingeAngles.clear();
        baseLengths.clear();
        bulgeAngles.clear();
        nonPairedAngles.clear();
        loopFractions.clear();
    }

    public void clearHingeAngles() {
        for (var entry : hingeAngles.entrySet()) {
            hingeAngles.put(entry.getKey(), 0.0);
        }
    }

    public Double getHingeAngle(int i) {
        return hingeAngles.get(i);
    }

    public void setHingeAngle(int i, double newValue) {
        if (hingeAngles.containsKey(i)) {
            hingeAngles.put(i, newValue);
        }
    }

    public Double getBaseLength(int i) {
        return baseLengths.get(i);
    }

    public void setBaseLength(int i, double newValue) {
        if (baseLengths.containsKey(i)) {
            baseLengths.put(i, newValue);
        }
    }

    public Double getBulgeAngle(int i) {
        return bulgeAngles.get(i);
    }

    public void setBulgeAngle(int i, double newValue) {
        if (bulgeAngles.containsKey(i)) {
            bulgeAngles.put(i, newValue);
        }
    }

    public Double getNonPairAngle(int i) {
        return nonPairedAngles.get(i);
    }

    public void setNonPairedAngle(int i, double newValue) {
        if (nonPairedAngles.containsKey(i)) {
            nonPairedAngles.put(i, newValue);
        }
    }

    public Double getLoopFraction(int i) {
        return loopFractions.get(i);
    }

    public void setLoopFraction(int i, double newValue) {
        if (loopFractions.containsKey(i)) {
            loopFractions.put(i, newValue);
        }
    }


    void setHelixCoords(int i, int j, boolean first, boolean last, double deltaAngle) {
        double ix1 = coords[0][i - 1];
        double iy1 = coords[1][i - 1];
        double jx1 = coords[0][j + 1];
        double jy1 = coords[1][j + 1];
        double dX = ix1 - jx1;
        double dY = iy1 - jy1;
        double len = Math.sqrt(dX * dX + dY * dY);
        dX = dX * targetSeqDistance / len;
        dY = dY * targetSeqDistance / len;
        final double deltaX1;
        final double deltaY1;
        final double deltaX2;
        final double deltaY2;
        final double angle1;
        final double angle2;
        //double deltaAngle = 0.0;
        if (true || first || last) {
            angle1 = Math.toRadians(-90 + deltaAngle);
            angle2 = Math.toRadians(deltaAngle);
        } else {
            angle1 = Math.toRadians(-90.0);
            angle2 = Math.toRadians(0.0);
        }
        deltaX1 = dX * Math.cos(angle1) - dY * Math.sin(angle1);
        deltaY1 = dX * Math.sin(angle1) + dY * Math.cos(angle1);
        deltaX2 = dX * Math.cos(angle2) - dY * Math.sin(angle2);
        deltaY2 = dX * Math.sin(angle2) + dY * Math.cos(angle2);

        if (!coordsSet[i]) {
            ssClass[i] = SSGen.SSTypes.HELIX;
            if (deltaAngle > 0.0) {
                setXY(i, ix1 + deltaX1, iy1 + deltaY1);
            } else {
                setXY(i, jx1 + deltaX1 + deltaX2, jy1 + deltaY1 + deltaY2);
            }
        }
        if (!coordsSet[j]) {
            ssClass[j] = SSGen.SSTypes.HELIX;
            if (deltaAngle > 0.0) {
                setXY(j, ix1 + deltaX1 - deltaX2, iy1 + deltaY1 - deltaY2);
            } else {
                setXY(j, jx1 + deltaX1, jy1 + deltaY1);
            }
        }
    }

    public SSGen.SSTypes getSSType(int i) {
        return ssClass[i];
    }

    public static double[][] arcPoints(double x1, double y1, double x2, double y2,
                                       int numPoints, double multiplier) {
        if (numPoints < 1) {
            throw new IllegalArgumentException("numPoints must be at least 1");
        }
        if (multiplier < 0) {
            throw new IllegalArgumentException("multiplier must not be negative");
        }

        double dx = x2 - x1;
        double dy = y2 - y1;
        double chord = Math.hypot(dx, dy);
        if (chord == 0) {
            throw new IllegalArgumentException("The two points must be distinct");
        }

        double[][] pts = new double[numPoints][2];
        int segments = numPoints + 1;

        // Degenerate case: zero bulge is a straight line
        if (multiplier == 0) {
            for (int i = 1; i <= numPoints; i++) {
                double t = (double) i / segments;
                pts[i - 1][0] = x1 + t * dx;
                pts[i - 1][1] = y1 + t * dy;
            }
            return pts;
        }

        // Midpoint of the chord and unit normal pointing left of P1 -> P2,
        // which is the side a clockwise arc from P1 to P2 bulges toward
        double mx = (x1 + x2) / 2.0;
        double my = (y1 + y2) / 2.0;
        double nx = -dy / chord;
        double ny = dx / chord;

        // Sagitta (height of apex above chord) and radius
        double h = multiplier * chord;
        double r = (chord * chord / 4.0 + h * h) / (2.0 * h);

        // Centre lies on the bisector, (h - r) from the midpoint toward the apex
        double cx = mx + nx * (h - r);
        double cy = my + ny * (h - r);

        // Total angle swept; negative = clockwise
        double sweep = -4.0 * Math.atan(2.0 * h / chord);
        double startAngle = Math.atan2(y1 - cy, x1 - cx);

        for (int i = 1; i <= numPoints; i++) {
            double a = startAngle + sweep * i / segments;
            pts[i - 1][0] = cx + r * Math.cos(a);
            pts[i - 1][1] = cy + r * Math.sin(a);
        }
        return pts;
    }

    void setBulgeCoords(Loop loop, boolean fivePrimeSide) {
        int i1;
        int i2;
        int i3;
        int i4;
        double useAngle;
        if (fivePrimeSide) {
            int nBase = loop.bases.size();
            i1 = loop.bases.get(nBase - 1);
            i2 = loop.bases.get(nBase - 2);
            i3 = loop.bases.get(nBase - 3);
            i4 = loop.bases.getFirst();
            useAngle = bulgeAngles.computeIfAbsent(i3, k -> new Double(Double.POSITIVE_INFINITY));
        } else {
            i1 = loop.bases.get(0);
            i2 = loop.bases.get(1);
            i3 = loop.bases.get(2);
            i4 = loop.bases.getLast();
            useAngle = bulgeAngles.computeIfAbsent(i2, k -> new Double(Double.POSITIVE_INFINITY));
        }

        if (Double.isInfinite(useAngle)) {
            useAngle = bulgeAngle;
        }

        double ix1 = coords[0][i1];
        double iy1 = coords[1][i1];
        double jx1 = coords[0][i4];
        double jy1 = coords[1][i4];

        double dX = ix1 - jx1;
        double dY = iy1 - jy1;
        final double deltaX1;
        final double deltaY1;
        final double deltaX2;
        final double deltaY2;
        final double angle1;
        final double angle2;
        int nSides = loop.bases.size();
        useAngle = Math.clamp(useAngle, 0.0, 1.0);
        double maxAngle = (nSides - 2) * 180.0 / nSides - 90.0;
        double deltaAngle = maxAngle * useAngle;
        int nLeft = loop.bases.size() - 4;
        double scale = 1.0 + ((nSides - 5.0) / 24) * (1.0 - useAngle);
        if (fivePrimeSide) {
            angle1 = Math.toRadians(90 - deltaAngle);
            angle2 = Math.toRadians(-deltaAngle) * 2.0;
        } else {
            angle1 = Math.toRadians(-90 + deltaAngle);
            angle2 = Math.toRadians(deltaAngle) * 2.0;
        }

        deltaX1 = dX * Math.cos(angle1) - dY * Math.sin(angle1);
        deltaY1 = dX * Math.sin(angle1) + dY * Math.cos(angle1);
        deltaX2 = dX * Math.cos(angle2) - dY * Math.sin(angle2);
        deltaY2 = dX * Math.sin(angle2) + dY * Math.cos(angle2);

        if (!coordsSet[i2]) {
            if (deltaAngle > 0.0) {
                setXY(i2, ix1 + deltaX1 * scale, iy1 + deltaY1 * scale);
            } else {
                setXY(i2, jx1 + deltaX1 * scale + deltaX2, jy1 + deltaY1 * scale + deltaY2);
            }
        }

        if (!coordsSet[i3]) {
            if (deltaAngle > 0.0) {
                setXY(i3, ix1 + deltaX1 * scale - deltaX2, iy1 + deltaY1 * scale - deltaY2);
            } else {
                setXY(i3, jx1 + deltaX1 * scale, jy1 + deltaY1 * scale);
            }
        }
        double x3 = coords[0][i3];
        double y3 = coords[1][i3];
        double x4 = coords[0][i4];
        double y4 = coords[1][i4];

        double arcScale = nLeft == 1 ? 0.5 : scale * 0.8;
        if (fivePrimeSide) {
            double[][] xy = arcPoints(x4, y4, x3, y3, nLeft, arcScale);
            for (int k = 0; k < nLeft; k++) {
                int i = loop.bases.get(k + 1);
                if (!coordsSet[i]) {
                    setXY(i, xy[k][0], xy[k][1]);
                }
            }
        } else {
            double[][] xy = arcPoints(x3, y3, x4, y4, nLeft, arcScale);
            for (int k = 0; k < nLeft; k++) {
                int i = loop.bases.get(k + 3);
                if (!coordsSet[i]) {
                    setXY(i, xy[k][0], xy[k][1]);
                }
            }

        }
        for (int i : loop.bases) {
            if (!basePairRecords[i].isPaired()) {
                ssClass[i] = SSGen.SSTypes.BULGE;
            } else {
                ssClass[i] = SSGen.SSTypes.HELIX;
            }
        }
        OverlapCircle overlapCircle = new OverlapCircle(ix1, iy1, 2.0);
        loop.setOverlapCircle(overlapCircle);
    }

    void setLoopCoords(Loop loop) {
        int helixMaxPos = loop.getMaxHelix();
        if (helixMaxPos >= 0) {
            setLoopWithHelixCoords(loop);
        } else {
            setLoopNoHelixCoords(loop);
        }
    }

    public static double[] findCircleCenter(double x1, double y1, double x2, double y2, double radius) {
        // 1. Calculate the midpoint of the chord
        double xm = (x1 + x2) / 2.0;
        double ym = (y1 + y2) / 2.0;

        // 2. Calculate vector differences and chord length (d)
        double dx = x2 - x1;
        double dy = y2 - y1;
        double d = Math.hypot(dx, dy);

        // Validate that the radius is large enough to span the chord
        double halfChord = d / 2.0;
        if (radius < halfChord) {
            throw new IllegalArgumentException("Radius cannot be smaller than half the chord length.");
        }
        if (d == 0) {
            throw new IllegalArgumentException("The two points must be distinct.");
        }

        // 3. Calculate the apothem (distance from midpoint to center)
        // Math.max prevents NaN from tiny floating-point inaccuracies when radius == halfChord
        double apothem = Math.sqrt(Math.max(0.0, (radius * radius) - (halfChord * halfChord)));

        // 4. Unit vector rotated 90 degrees clockwise in standard Cartesian coordinates: (dy, -dx) / d
        double ux = dy / d;
        double uy = -dx / d;

        // 5. Move from the midpoint along the clockwise perpendicular by the apothem distance
        double cx = xm + (apothem * ux);
        double cy = ym + (apothem * uy);

        return new double[]{cx, cy};
    }

    public static double[] rotatePointClockwise(double cx, double cy, double startX, double startY, double degrees) {
        // 1. Convert degrees to radians (negated for clockwise rotation in standard Cartesian coordinates)
        double radians = Math.toRadians(-degrees);
        double cos = Math.cos(radians);
        double sin = Math.sin(radians);

        // 2. Translate the starting point so the center becomes the origin (0, 0)
        double dx = startX - cx;
        double dy = startY - cy;

        // 3. Apply the 2D rotation matrix and translate back to the center
        double newX = cx + (dx * cos - dy * sin);
        double newY = cy + (dx * sin + dy * cos);

        return new double[]{newX, newY};
    }

    public static double getClockwiseAngleToOppositeB(
            double cx, double cy,
            double ax, double ay,
            double bx, double by) {

        // 1. Find the standard polar angles (in radians) of A and B relative to the center
        double angleA = Math.atan2(ay - cy, ax - cx);
        double angleB = Math.atan2(by - cy, bx - cx);

        // 2. Find the angle of the point 180 degrees (PI radians) away from B
        double angleOppositeB = angleB + Math.PI;

        // 3. Calculate the clockwise difference (angleA - angleOppositeB) in degrees
        double cwDegrees = Math.toDegrees(angleA - angleOppositeB);

        // 4. Normalize the result to a positive angle between 0 and 360 degrees
        cwDegrees = ((cwDegrees % 360.0) + 360.0) % 360.0;

        return cwDegrees;
    }

    public static double getCentralAngleDegrees(
            double cx, double cy,
            double ax, double ay,
            double bx, double by) {

        // 1. Find the polar angles (in radians) from the center to A and B
        double angleA = Math.atan2(ay - cy, ax - cx);
        double angleB = Math.atan2(by - cy, bx - cx);

        // 2. Compute the absolute angular difference in degrees
        double diffDegrees = Math.abs(Math.toDegrees(angleA - angleB));

        // 3. Return the smaller interior angle (0 to 180 degrees)
        return (diffDegrees > 180.0) ? (360.0 - diffDegrees) : diffDegrees;
    }


    void setLoopWithHelixCoords(Loop loop) {
        List<Integer> bases = loop.bases;
        int[] nSideHelices = loop.getNSideHelices();
        int[] nSideSegments = loop.getNSideSegments();
        int nLeftSeg = nSideSegments[0] - nSideHelices[0];
        int nRightSeg = nSideSegments[1] - nSideHelices[1];
        double segmentSize = loop.getNHelices() < 6 ? 1.0 : 0.75;

        double nLeft = (nSideSegments[0] - nSideHelices[0]) * segmentSize + nSideHelices[0];
        double nRight = (nSideSegments[1] - nSideHelices[1]) * segmentSize + nSideHelices[1];
        int nHelices = loop.getNHelices();

        SSGen.SSTypes ssType = switch (nHelices) {
            case 0 -> SSGen.SSTypes.LOOP;
            case 1 -> SSGen.SSTypes.INTERNALLOOP;
            default -> SSGen.SSTypes.JUNCTION;
        };


        double deltaLeft = 180.0 / nLeft;
        double deltaRight = 180.0 / nRight;

        double deltaMin = Math.min(deltaLeft, deltaRight);

        double radius = targetPairDistance / (2.0 * Math.sin(Math.toRadians(deltaMin) / 2.0));

        int b0 = bases.getLast();
        int b1 = bases.getFirst();

        double bx0 = coords[0][b0];
        double by0 = coords[1][b0];
        double bx1 = coords[0][b1];
        double by1 = coords[1][b1];


        double[] center = findCircleCenter(bx0, by0, bx1, by1, radius);
        double aAngLeft = getClockwiseAngleToOppositeB(center[0], center[1], bx1, by1, bx0, by0);
        double centralAngle = getCentralAngleDegrees(center[0], center[1], bx1, by1, bx0, by0);
        double leftRange = (aAngLeft - nSideHelices[0] * centralAngle) / nLeftSeg;
        double bothRange = (2.0 * aAngLeft - nSideHelices[0] * centralAngle - nSideHelices[1] * centralAngle) / (nLeftSeg + nRightSeg);

        double f = loopFractions.computeIfAbsent(b1 + 1, k -> new Double(0.0));

        leftRange = leftRange * (1.0 - f) + bothRange * f;
        double angleLeft = leftRange * nLeftSeg + nSideHelices[0] * centralAngle;
        double angleRight = 360.0 - 2.0 * centralAngle - angleLeft;
        double rightRange = (angleRight - nSideHelices[1] * centralAngle) / nRightSeg;

        double angle = 0.0;
        for (int i = 0, iL = bases.size() - 1; i < iL; i++) {
            double deltaDegrees = i < nSideSegments[0] ? leftRange : rightRange;
            int b2 = bases.get(i + 1);
            if (basePairRecords[b2].end == bases.get(i)) {
                angle += centralAngle;
            } else {
                angle += deltaDegrees;
            }
            double[] xy = rotatePointClockwise(center[0], center[1], bx1, by1, angle);
            if (!coordsSet[b2]) {
                setXY(b2, xy[0], xy[1]);
            }
        }
        OverlapCircle overlapCircle = new OverlapCircle(center[0], center[1], radius);
        loop.setOverlapCircle(overlapCircle);
        for (int i : loop.bases) {
            if (!basePairRecords[i].isPaired()) {
                ssClass[i] = ssType;
            } else {
                ssClass[i] = SSGen.SSTypes.HELIX;
            }
        }

    }

    void setLoopNoHelixCoords(Loop loop) {
        List<Integer> bases = loop.bases;
        int loopSize = bases.size();
        double xSum = 0.0;
        double ySum = 0.0;
        int n = 0;
        int b = 0;
        for (int i = 0, iL = bases.size() - 1; i < iL; i++) {
            int b0 = i == 0 ? bases.get(loopSize - 1) : bases.get(i - 1);
            int b1 = bases.get(i);
            int b2 = bases.get(i + 1);

            double bx0 = coords[0][b0];
            double by0 = coords[1][b0];
            double bx1 = coords[0][b1];
            double by1 = coords[1][b1];

            double dX = bx0 - bx1;
            double dY = by0 - by1;
            double curAngle = Math.atan2(dY, dX);
            double interiorAngle = Math.PI * (loopSize - 2) / loopSize;
            double angle = interiorAngle + curAngle;
            double sin = Math.sin(angle);
            double cos = Math.cos(angle);
            dX = cos * targetSeqDistance;
            dY = sin * targetSeqDistance;
            coords[0][b2] = bx1 + dX;
            coords[1][b2] = by1 + dY;

            if (!coordsSet[b2]) {
                setXY(b2, bx1 + dX, by1 + dY);
            }
            xSum += coords[0][b2];
            ySum += coords[1][b2];
            n++;
            b = b2;
        }
        double xCenter = xSum / n;
        double yCenter = ySum / n;
        double dX = coords[0][b] - xCenter;
        double dY = coords[1][b] - yCenter;
        double radius = Math.sqrt(dX * dX + dY * dY);
        OverlapCircle overlapCircle = new OverlapCircle(xCenter, yCenter, radius);
        loop.setOverlapCircle(overlapCircle);
        for (int i : loop.bases) {
            if (!basePairRecords[i].isPaired()) {
                ssClass[i] = SSGen.SSTypes.LOOP;
            } else {
                ssClass[i] = SSGen.SSTypes.HELIX;
            }

        }

    }

    int fillPrevious(int firstSet) {

        int lastFill = 0;
        if ((nSet < nNuc)) {
            double baseMul = baseLengths.computeIfAbsent(firstSet - 1, k -> new Double(1.0));
            double nonPairAngle = nonPairedAngles.computeIfAbsent(firstSet - 2, k -> new Double(0.0));

            for (int j = firstSet - 1; j >= 0; j--) {
                double x1 = coords[0][j + 1];
                double y1 = coords[1][j + 1];
                double[] dxy = getDXY(coords[0][j + 2], coords[1][j + 2], x1, y1, baseMul);
                double dX = dxy[0];
                double dY = dxy[1];

                double deltaX1;
                double deltaY1;
                if (j == (firstSet - 1)) {
                    double angle = Math.toRadians(-terminalAngle);
                    deltaX1 = dX * Math.cos(angle) - dY * Math.sin(angle);
                    deltaY1 = dX * Math.sin(angle) + dY * Math.cos(angle);
                } else {
                    double angle = Math.toRadians(-nonPairAngle);

                    deltaX1 = dX * Math.cos(angle) - dY * Math.sin(angle);
                    deltaY1 = dX * Math.sin(angle) + dY * Math.cos(angle);
                }
                double x2 = x1 + deltaX1;
                double y2 = y1 + deltaY1;
                if (!coordsSet[j]) {
                    setXY(j, x2, y2);
                }
                if (basePairRecords[j].isPaired()) {
                    lastFill = j;
                    break;
                }
            }
        }
        return lastFill;
    }

    int fillNext(int lastSet) {
        int lastFill = nNuc - 1;
        if ((nSet < nNuc)) {
            int ii = 0;
            double baseMul = baseLengths.computeIfAbsent(lastSet + 1, k -> new Double(1.0));
            double nonPairAngle = nonPairedAngles.computeIfAbsent(lastSet + 2, k -> new Double(0.0));

            Double scale = 1.0;

            for (int j = lastSet + 1; j < nNuc; j++) {
                double x0 = coords[0][j - 2];
                double x1 = coords[0][j - 1];
                double dX = (x1 - x0) * baseMul;
                double y0 = coords[1][j - 2];
                double y1 = coords[1][j - 1];
                double dY = (y1 - y0) * baseMul;

                double len = Math.sqrt(dX * dX + dY * dY);
                if (scale == null) {
                    scale = len;
                }
                dX = dX * scale / len * baseMul;
                dY = dY * scale / len * baseMul;


                double deltaX1;
                double deltaY1;
                if (j == (lastSet + 1)) {
                    double angle = Math.toRadians(terminalAngle);
                    deltaX1 = dX * Math.cos(angle) - dY * Math.sin(angle);
                    deltaY1 = dX * Math.sin(angle) + dY * Math.cos(angle);
                } else {
                    double angle = Math.toRadians(nonPairAngle);
                    deltaX1 = dX * Math.cos(angle) - dY * Math.sin(angle);
                    deltaY1 = dX * Math.sin(angle) + dY * Math.cos(angle);
                }
                double x2 = x1 + deltaX1;
                double y2 = y1 + deltaY1;


                if (!coordsSet[j]) {
                    setXY(j, x2, y2);
                }
                if ((ii % 2) == 1) {
                    double r = Math.sqrt(dX * dX + dY * dY);
                    OverlapCircle overlapCircle = new OverlapCircle(x2, y2, r);
                    overlapCircles.add(overlapCircle);
                }
                ii++;

                if (basePairRecords[j].isPaired()) {
                    lastFill = j;
                    break;
                }

            }
        }
        return lastFill;
    }

    void fillEnds() {
        if ((nSet < nNuc)) {
            int firstSet = 0;
            for (int i = 0; i < nNuc - 1; i++) {
                if (coordsSet[i]) {
                    firstSet = i;
                    break;
                }
            }
            int ii = 0;
            for (int j = firstSet - 1; j >= 0; j--) {
                double x0 = coords[0][j + 2];
                double x1 = coords[0][j + 1];
                double dX = x1 - x0;
                double x2 = x1 + dX;
                double y0 = coords[1][j + 2];
                double y1 = coords[1][j + 1];
                double dY = y1 - y0;
                double y2 = y1 + dY;
                setXY(j, x2, y2);
                if ((ii % 2) == 1) {
                    double r = Math.sqrt(dX * dX + dY * dY);
                    OverlapCircle overlapCircle = new OverlapCircle(x2, y2, r);
                    overlapCircles.add(overlapCircle);
                }
                ii++;

            }
            int lastSet = nNuc - 1;
            for (int i = nNuc - 1; i > 0; i--) {
                if (coordsSet[i]) {
                    lastSet = i;
                    break;
                }
            }
            ii = 0;
            for (int j = lastSet + 1; j < nNuc; j++) {
                double x0 = coords[0][j - 2];
                double x1 = coords[0][j - 1];
                double dX = x1 - x0;
                double x2 = x1 + dX;
                double y0 = coords[1][j - 2];
                double y1 = coords[1][j - 1];
                double dY = y1 - y0;
                double y2 = y1 + dY;
                setXY(j, x2, y2);
                if ((ii % 2) == 1) {
                    double r = Math.sqrt(dX * dX + dY * dY);
                    OverlapCircle overlapCircle = new OverlapCircle(x2, y2, r);
                    overlapCircles.add(overlapCircle);
                }
                ii++;
            }
        }
    }

    private boolean outOfRange(int i, int j) {
        return (j < valueBaseStart) || (i > valueBaseEnd);
    }

    private double calcOverlap(boolean report) {
        double sum = 0.0;
        for (int i = 0; i < helixBoundsList.size(); i++) {
            HelixBounds iHelix = helixBoundsList.get(i);
            if (outOfRange(iHelix.startI, iHelix.startJ)) {
                continue;
            }
            for (int j = i + 1; j < helixBoundsList.size(); j++) {
                HelixBounds jHelix = helixBoundsList.get(j);
                if (iHelix.endLoop == jHelix.startLoop) {
                    continue;
                }
                if (outOfRange(jHelix.startI, jHelix.startJ)) {
                    continue;
                }
                for (OverlapCircle overlapCircle : iHelix.overlapCircles) {
                    for (OverlapCircle overlapCircle1 : jHelix.overlapCircles) {
                        double overlap = overlapCircle.overlap(overlapCircle1);
                        sum += overlap;
                        if (report && (overlap > 0.1)) {
                            System.out.println(iHelix.startI + " HH " + jHelix.startI + " " + overlap);
                        }
                    }

                }
            }
            for (OverlapCircle overlapCircle : iHelix.overlapCircles) {
                for (int j = 0; j < overlapCircles.size(); j++) {
                    OverlapCircle overlapCircle2 = overlapCircles.get(j);
                    sum += overlapCircle.overlap(overlapCircle2);
                }
            }
        }

        for (int i = 0; i < loopList.size(); i++) {
            Loop iLoop = loopList.get(i);
            if (outOfRange(iLoop.bases.getFirst(), iLoop.bases.getLast())) {
                continue;
            }
            for (int j = i + 1; j < loopList.size(); j++) {
                Loop jLoop = loopList.get(j);
                if (outOfRange(jLoop.bases.getFirst(), jLoop.bases.getLast())) {
                    continue;
                }
                if (iLoop.helices.contains(jLoop.startHelix)) {
                    continue;
                }
                OverlapCircle overlapCircle = iLoop.overlapCircle;
                OverlapCircle overlapCircle1 = jLoop.overlapCircle;
                double overlap = overlapCircle.overlap(overlapCircle1);
                sum += overlap;
                if (report && (overlap > 0.1)) {
                    System.out.println(iLoop.bases.getFirst() + " LL " + jLoop.bases.getFirst() + " " + overlap);
                }

            }
            for (int j = 0; j < overlapCircles.size(); j++) {
                OverlapCircle overlapCircle2 = overlapCircles.get(j);
                sum += iLoop.overlapCircle.overlap(overlapCircle2);
            }

        }
        for (int i = 0; i < helixBoundsList.size(); i++) {
            HelixBounds iHelix = helixBoundsList.get(i);
            if (outOfRange(iHelix.startI, iHelix.startJ)) {
                continue;
            }
            for (int j = 0; j < loopList.size(); j++) {
                Loop jLoop = loopList.get(j);
                if (outOfRange(jLoop.bases.getFirst(), jLoop.bases.getLast())) {
                    continue;
                }
                if ((iHelix.endLoop != null) && iHelix.endLoop.helices.contains(jLoop.startHelix)) {
                    continue;
                }
                if ((iHelix.startLoop != jLoop) && (iHelix.endLoop != jLoop)) {
                    for (OverlapCircle overlapCircle : iHelix.overlapCircles) {
                        OverlapCircle overlapCircle1 = jLoop.overlapCircle;
                        double overlap = overlapCircle.overlap(overlapCircle1);
                        sum += overlap;
                        if (report && (overlap > 0.1)) {
                            System.out.println(iHelix.startI + " HL " + jLoop.bases.getFirst() + " " + overlap);
                        }
                    }
                }
            }
        }

        return sum;
    }

    private double calcRG() {
        double sumX = 0.0;
        double sumY = 0.0;
        int n = coords[0].length;
        for (int i = 0; i < n; i++) {
            sumX += coords[0][i];
            sumY += coords[1][i];
        }
        double centerX = sumX / n;
        double centerY = sumY / n;
        double sumR2 = 0.0;
        int last = Math.min(n - 1, valueBaseEnd);
        for (int i = valueBaseStart; i <= last; i++) {
            double dX = coords[0][i] - centerX;
            double dY = coords[1][i] - centerY;
            sumR2 += dX * dX + dY * dY;
        }
        return Math.sqrt(sumR2 / n);
    }

    @Override
    public double value(final double[] pars) {
        return value(pars, false);
    }

    public double value(final double[] pars, boolean report) {
        for (int i = 0; i < pars.length; i++) {
            hingeAngles.put(hingeList[i], pars[i]);
        }
        fillPairsNew();
        double overlap = calcOverlap(false);
        double rG = calcRG();
        double sumPars = 0.0;
        for (double p : pars) {
            sumPars += p * p;
        }
        double rmsPars = Math.sqrt(sumPars);
        double value = overlapWeight * overlap + rgWeight * rG + linearWeight * rmsPars;
        if (report) {
            System.out.printf("%.3f %.3f %.3f %.3f\n", overlap, rG, rmsPars, value);
        }
        return value;
    }

    List<OverlapCircle> getOverlapCircles(int first, int last) {
        List<OverlapCircle> circles = new ArrayList<>();
        for (HelixBounds iHelix : helixBoundsList) {
            if ((iHelix.startI >= first) && (iHelix.startJ <= last)) {
                circles.addAll(iHelix.overlapCircles);
            }
        }
        for (Loop loop : loopList) {
            if ((loop.bases.getFirst() >= first) && (loop.bases.getLast() <= last)) {
                circles.add(loop.overlapCircle);
            }
        }
        return circles;
    }

    private double calcGroupOverlap(List<Integer> helixBounds, int group, int iMul, double bpMul) {
        baseLengths.put(iMul, bpMul);
        fillPairsNew();
        int prevGroup = group - 1;
        List<OverlapCircle> circles1 = getOverlapCircles(helixBounds.get(prevGroup * 2), helixBounds.get(prevGroup * 2 + 1));
        List<OverlapCircle> circles2 = getOverlapCircles(helixBounds.get(group * 2), helixBounds.get(group * 2 + 1));
        double sum = 0.0;
        for (OverlapCircle circle1 : circles1) {
            for (OverlapCircle circle2 : circles2) {
                sum += circle1.overlap(circle2);
            }
        }
        return sum;
    }

    private List<Integer> getHelixBounds() {
        List<Integer> bounds = new ArrayList<>();
        boolean inHelix = false;
        for (int i = 0; i < ssClass.length; i++) {
            if (!inHelix && ssClass[i] != SSGen.SSTypes.NONLOOP) {
                bounds.add(i);
                inHelix = true;
            } else if (inHelix && ssClass[i] == SSGen.SSTypes.NONLOOP) {
                bounds.add(i - 1);
                inHelix = false;
            } else if (inHelix && (i == ssClass.length - 1)) {
                bounds.add(i);
            }
        }
        return bounds;
    }

    public void calcGroupOverlaps() {
        List<Integer> bounds = getHelixBounds();
        for (int i = 2; i < bounds.size(); i += 2) {
            int start = bounds.get(i - 1);
            int end = bounds.get(i);
            for (var entry : baseLengths.entrySet()) {
                int pos = entry.getKey();
                if ((pos > start) && (pos < end)) {
                    double f0 = 0.5;
                    double f2 = 20.0;
                    double overlap0 = calcGroupOverlap(bounds, i / 2, pos, f0);
                    if (overlap0 > 0.1) {
                        double f1 = (f0 + f2) / 2.0;
                        for (int j = 0; j < 20; j++) {
                            double overlap1 = calcGroupOverlap(bounds, i / 2, pos, f1);
                            if (overlap1 < 0.01) {
                                f2 = f1;
                                f1 = (f0 + f1) / 2.0;

                            }  else {
                                f0 = f1;
                                f1 = (f1 + f2) / 2.0;
                            }
                        }
                    }
                }
            }
        }
    }

    public void autoRefine() {
        double[] rg = {-5.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double[] linWeight = {0.1, 0.1, 0.2, 0.5, 1.0, 1.0, 1.0};
        double[] maxAng = {20.0, 10.0, 10.0, 5.0, 5.0, 5.0, 2.0};
        setOverlapWeight(2.0);
        for (int i = 0; i < rg.length; i++) {
            rgWeight = rg[i];
            linearWeight = linWeight[i];
            refineGroups(maxAng[i]);
        }
        calcGroupOverlaps();
    }

    public void refineGroups() {
        refineGroups(null);
    }

    public void refineGroups(Double angleMax) {
        List<Integer> bounds = getHelixBounds();
        for (int i = 0; i < bounds.size(); i += 2) {
            valueBaseStart = bounds.get(i);
            valueBaseEnd = bounds.get(i + 1);
            double overlap = calcOverlap(false);
            if (overlap > 0.5) {
                refineCMAES(angleMax);
            }
        }
    }

    public PointValuePair refineCMAES(Double angleMax) {
        int nSteps = 2000;
        double lambdaMul = 5.0;
        int diagOnly = 0;
        int i = 0;
        boolean preset = false;
        int nFree = 0;
        for (var entry : hingeAngles.entrySet()) {
            if (outOfRange(entry.getKey(), entry.getKey())) {
                continue;
            }
            if (Math.abs(entry.getValue()) > 1.0e-3) {
                preset = true;
            }
            nFree++;
        }
        double[] start = new double[nFree];
        double[] lower = new double[nFree];
        double[] upper = new double[nFree];
        double[] lSigma = new double[nFree];
        hingeList = new int[nFree];
        final double maxAngle;
        if (angleMax != null) {
            maxAngle = angleMax;
        } else {
            maxAngle = preset ? 5.0 : 20.0;
        }

        for (var entry : hingeAngles.entrySet()) {
            if (outOfRange(entry.getKey(), entry.getKey())) {
                continue;
            }

            start[i] = entry.getValue();
            if (preset) {
                lower[i] = start[i] - maxAngle;
                upper[i] = start[i] + maxAngle;
            } else {
                lower[i] = -maxAngle;
                upper[i] = maxAngle;
            }
            lSigma[i] = maxAngle / 2.0;
            hingeList[i] = entry.getKey();
            i++;
        }

        double value = value(start, false);
        PointValuePair result = null;
        if (nFree > 0) {
            DEFAULT_RANDOMGENERATOR.setSeed(1);


            //suggested default value for population size represented by variable 'lambda'
            int lambda = (int) (lambdaMul * Math.round(4 + 3 * Math.log(start.length)));

            CMAESOptimizer optimizer = new CMAESOptimizer(nSteps, -100.0, true, diagOnly, 5,
                    DEFAULT_RANDOMGENERATOR, true,
                    new SimpleValueChecker(100 * Precision.EPSILON, 100 * Precision.SAFE_MIN));

            result = optimizer.optimize(
                    new CMAESOptimizer.PopulationSize(lambda),
                    new CMAESOptimizer.Sigma(lSigma), new MaxEval(2000000),
                    new ObjectiveFunction(this), GoalType.MINIMIZE,
                    new SimpleBounds(lower, upper),
                    new InitialGuess(start));
            System.arraycopy(result.getPoint(), 0, start, 0, result.getPoint().length);

            value = result.getValue();
            value(result.getPoint(), false);
        }


        return result != null ? result : new PointValuePair(start, value);
    }

    public void interpVienna(String vienna) {
        interpVienna(vienna, null);
    }

    public void interpVienna(String vienna, List<Residue> res) {
        String leftBrackets = "([{<";
        String rightBrackets = ")]}>";
        int[][] levelMap = new int[vienna.length()][leftBrackets.length()];
        int[] levels = new int[leftBrackets.length()];
        for (int i = 0; i < vienna.length(); i++) {
            char curChar = vienna.charAt(i);
            try {
                boolean dot = (curChar == '.') || (Character.isLetter(curChar));
                if (!dot) {
                    int leftIndex = leftBrackets.indexOf(curChar);
                    int rightIndex = rightBrackets.indexOf(curChar);
                    if (leftIndex != -1) {
                        levelMap[levels[leftIndex]][leftIndex] = i;
                        levels[leftIndex]++;
                    } else if (rightIndex != -1) {
                        levels[rightIndex]--;
                        int start = levelMap[levels[rightIndex]][rightIndex];
                        addPair(start, i, rightIndex);
                        if (res != null) {
                            res.get(start).pairedTo = res.get(i);
                            res.get(i).pairedTo = res.get(start);
                        }

                    }
                }
            } catch (ArrayIndexOutOfBoundsException aiE) {
                log.warn(aiE.getMessage(), aiE);
                break;
            }
        }
    }

    public static int[] viennaToPairs(String vienna) {
        String leftBrackets = "([{<";
        String rightBrackets = ")]}>";
        int[][] levelMap = new int[vienna.length()][leftBrackets.length()];
        int[] levels = new int[leftBrackets.length()];
        int[] pairs = new int[vienna.length()];
        Arrays.fill(pairs, -1);
        for (int i = 0; i < vienna.length(); i++) {
            char curChar = vienna.charAt(i);
            try {
                boolean dot = (curChar == '.') || (Character.isLetter(curChar));
                if (!dot) {
                    int leftIndex = leftBrackets.indexOf(curChar);
                    int rightIndex = rightBrackets.indexOf(curChar);
                    if (leftIndex != -1) {
                        levelMap[levels[leftIndex]][leftIndex] = i;
                        levels[leftIndex]++;
                    } else if (rightIndex != -1) {
                        levels[rightIndex]--;
                        int start = levelMap[levels[rightIndex]][rightIndex];
                        pairs[start] = i;
                        pairs[i] = start;
                    }
                }
            } catch (ArrayIndexOutOfBoundsException aiE) {
                log.warn(aiE.getMessage(), aiE);
                break;
            }
        }
        return pairs;
    }

    public double[] getValues() {
        return values.clone();
    }

    public BasePairRecord[] getBasePairs() {
        return basePairRecords.clone();
    }

    public void setOverlapWeight(double v) {
        overlapWeight = v;
    }

    public void setLinearWeight(double v) {
        linearWeight = v;
    }

    public void setRgWeight(double v) {
        rgWeight = v;
    }

    public void setInitAngle(double v) {
        initAngle = v;
    }

    public void setBulgeAngle(double v) {
        bulgeAngle = v;
    }

    public void setTerminalAngle(double v) {
        terminalAngle = v;
    }
}
