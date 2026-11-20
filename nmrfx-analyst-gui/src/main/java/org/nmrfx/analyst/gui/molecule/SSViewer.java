package org.nmrfx.analyst.gui.molecule;

import javafx.beans.property.SimpleBooleanProperty;
import javafx.beans.property.SimpleDoubleProperty;
import javafx.beans.property.SimpleStringProperty;
import javafx.event.Event;
import javafx.geometry.Point2D;
import javafx.geometry.Pos;
import javafx.print.PageLayout;
import javafx.print.PrinterJob;
import javafx.scene.Group;
import javafx.scene.Node;
import javafx.scene.control.ContextMenu;
import javafx.scene.control.MenuItem;
import javafx.scene.control.ScrollPane;
import javafx.scene.input.MouseEvent;
import javafx.scene.input.ZoomEvent;
import javafx.scene.layout.Background;
import javafx.scene.layout.HBox;
import javafx.scene.layout.Pane;
import javafx.scene.layout.StackPane;
import javafx.scene.paint.Color;
import javafx.scene.shape.Circle;
import javafx.scene.shape.Line;
import javafx.scene.shape.QuadCurve;
import javafx.scene.shape.Rectangle;
import javafx.scene.text.Font;
import javafx.scene.text.FontWeight;
import javafx.scene.text.Text;
import javafx.scene.text.TextBoundsType;
import javafx.scene.transform.Scale;
import javafx.stage.FileChooser;
import org.nmrfx.analyst.gui.molecule3D.RNASSViewController;
import org.nmrfx.chemistry.Atom;
import org.nmrfx.chemistry.AtomSpecifier;
import org.nmrfx.chemistry.MoleculeBase;
import org.nmrfx.chemistry.Residue;
import org.nmrfx.graphicsio.GroupExporter;
import org.nmrfx.graphicsio.SVGGraphicsContext;
import org.nmrfx.structure.chemistry.predict.RNAAttributes;
import org.nmrfx.structure.chemistry.predict.RNAStats;
import org.nmrfx.structure.rna.BasePairProbability;
import org.nmrfx.structure.rna.SSGen;
import org.nmrfx.structure.rna.SSLayout;
import org.nmrfx.structure.rna.SSPredictor;
import org.nmrfx.structure.rna.thermo.RnaPartition;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import java.io.File;
import java.util.*;

public class SSViewer extends Pane {

    private static final Logger log = LoggerFactory.getLogger(SSViewer.class);
    private static final int N_ATOMS = 7;

    private static final Color[] ACTIVE_COLORS = {Color.LIGHTGRAY, Color.YELLOW, Color.ORANGE, Color.LIGHTGREEN};

    record AtomCoord(double x, double y) {
    }

    Group drawingGroup;
    Group mapDrawingGroup;
    Text probabilityText;
    Group infoGroup;
    HBox hBox;
    Pane pane;
    ScrollPane scrollPane;
    Pane mapPane;
    SSLayout ssLayout;
    int selRes = -1;
    int selRes2 = -1;

    ArrayList<Point2D> points = new ArrayList<>();
    int[] basePairs = null;
    int[] basePairAtoms = null;
    ArrayList<String> sequence = new ArrayList<>();
    List<Residue> residues = new ArrayList<>();
    ArrayList<Integer> chainList = new ArrayList<>();
    ArrayList<String> constraintPairs = new ArrayList<>();
    Map<String, AtomCoord> atomMap = new HashMap<>();
    AtomCoord[] deltaCoords = null;
    SSPredictor ssPredictor = null;

    // if true, draw lines connecting bases in sequence
    boolean seqState = true;
    boolean basePairState = true;
    boolean constraintPairState = true;
    private final SimpleBooleanProperty drawNumbersProp = new SimpleBooleanProperty(false);
    private final SimpleBooleanProperty drawProbabilitiesProp = new SimpleBooleanProperty(false);
    private final SimpleBooleanProperty drawHingesProp = new SimpleBooleanProperty(false);
    private final SimpleBooleanProperty drawBaseLengthProp = new SimpleBooleanProperty(false);
    private final SimpleBooleanProperty showActiveProp = new SimpleBooleanProperty(true);
    private final SimpleStringProperty constraintTypeProp = new SimpleStringProperty("All");
    private final List<String> displayAtomTypes = new ArrayList<>();
    private final SimpleBooleanProperty hydrogenPredictionProp = new SimpleBooleanProperty(true);

    private final SimpleBooleanProperty drawMapProp = new SimpleBooleanProperty(false);
    private final SimpleBooleanProperty drawSSProp = new SimpleBooleanProperty(true);
    public final SimpleDoubleProperty linearityProp = new SimpleDoubleProperty(1.0);
    public final SimpleDoubleProperty initAngleProp = new SimpleDoubleProperty(0.0);
    public final SimpleDoubleProperty atomScaleProp = new SimpleDoubleProperty(0.3);
    public final SimpleDoubleProperty bulgeProp = new SimpleDoubleProperty(0.1);
    public final SimpleDoubleProperty terminalProp = new SimpleDoubleProperty(90.0);
    private final double linearityScale = 20.0;


    double centerX;
    double centerY;
    double paneCenterX;
    double paneCenterY;
    double paneWidth;
    double paneHeight;
    double scrollPaneWidth;
    double scrollPaneHeight;
    double scale = 10.0;
    double mouseStartX = 0.0;
    double mouseStartY = 0.0;
    int mouseStartRes = 0;
    Double hingeStart = null;
    Point2D pointA = null;
    Point2D pointB = null;
    double superScale = 1.0;
    HashMap<Integer, NodeRecord> nodeRecordHashMap = new HashMap<>();
    RNASSViewController controller;

    Map<String, Color> colorMap;
    ContextMenu contextMenu = new ContextMenu();

    public enum ColorMode {
        BASE,
        VALUE,
        PROBABILITY,
        RESIDUE,
        SSTYPE
    }

    ColorMode colorMode = ColorMode.VALUE;

    public SSViewer(RNASSViewController controller) {
        this.controller = controller;
        initScene();
    }

    void updatePaneSizes() {
        double scrollWidth = drawSSProp.get() ? this.getWidth() : 0.0;
        double mapWidth = drawMapProp.get() ? this.getWidth() : 0.0;
        if (drawMapProp.get()) {
            scrollWidth /= 2.0;
            mapPane.setVisible(true);
        } else {
            mapPane.setVisible(false);
        }
        if (drawSSProp.get()) {
            mapWidth /= 2.0;
            scrollPane.setVisible(true);
        } else {
            scrollPane.setVisible(false);
        }
        scrollPane.setPrefWidth(scrollWidth);
        scrollPane.setPrefHeight(this.getHeight());
        mapPane.setPrefWidth(mapWidth);
        mapPane.setPrefHeight(this.getHeight());
    }

    @Override
    public void layoutChildren() {
        updatePaneSizes();
        super.layoutChildren();
    }

    public SimpleBooleanProperty getDrawNumbersProp() {
        return drawNumbersProp;
    }

    public SimpleBooleanProperty getDrawMapProp() {
        return drawMapProp;
    }

    public SimpleBooleanProperty getDrawSSProp() {
        return drawSSProp;
    }

    public SimpleBooleanProperty getDrawProbabilitiesProp() {
        return drawProbabilitiesProp;
    }

    public SimpleBooleanProperty getDrawAdjustersCheckBox() {
        return drawHingesProp;
    }

    public SimpleBooleanProperty getDrawBaseLengthProp() {
        return drawBaseLengthProp;
    }

    public SimpleBooleanProperty getShowActiveProp() {
        return showActiveProp;
    }

    public SimpleStringProperty getConstraintTypeProp() {
        return constraintTypeProp;
    }

    public SimpleBooleanProperty getHydrogenPredictionProp() {
        return hydrogenPredictionProp;
    }

    public void updateAtoms(List<String> atomNames) {
        displayAtomTypes.clear();
        displayAtomTypes.addAll(atomNames);
        layoutChildren();
        drawSS();
    }

    public final void initScene() {
        hBox = new HBox();
        scrollPane = new ScrollPane();
        mapPane = new Pane();
        mapDrawingGroup = new Group();
        mapPane.setPrefSize(400, 400);
        mapPane.getChildren().add(mapDrawingGroup);

        pane = new Pane();
        drawingGroup = new Group();
        infoGroup = new Group();
        double boxDim = 600.0;
        pane.setPrefSize(boxDim, boxDim);
        pane.getChildren().add(drawingGroup);
        pane.getChildren().add(infoGroup);
        pane.setOnMousePressed(e -> revertToOriginal(true));
        pane.setBackground(Background.fill(Color.WHITE));
        pane.setOnMouseDragged(this::dragHinge);
        pane.setOnMouseReleased(e -> mouseStartRes = -1);

        scrollPane.setContent(pane);
        hBox.getChildren().addAll(mapPane, scrollPane);
        this.getChildren().add(hBox);
        drawNumbersProp.addListener(e -> drawSS());
        showActiveProp.addListener(e -> drawSS());
        constraintTypeProp.addListener(e -> drawSS());
        drawSS();
        scrollPane.widthProperty().addListener(e -> resizeWindow());
        scrollPane.heightProperty().addListener(e -> resizeWindow());
        pane.setOnZoom((Event event) -> {
            ZoomEvent rEvent = (ZoomEvent) event;
            double zoom = rEvent.getZoomFactor();
            zoom(zoom);
        });


        MenuItem breakPairItem = new MenuItem("Break Pair");
        breakPairItem.setOnAction(e -> {
            controller.toggleChar(selRes, selRes2, false);
            selRes = -1;
            selRes2 = -1;
        });
        MenuItem addPairItem = new MenuItem("Add Pair");
        addPairItem.setOnAction(e -> {
            controller.toggleChar(selRes, selRes2, true);
            selRes = -1;
            selRes2 = -1;
        });

        contextMenu.getItems().addAll(breakPairItem, addPairItem);


    }


    public void clearAllNodeTypes() {
        if (ssLayout != null) {
            ssLayout.clearAllNodeTypes();
        }
    }

    public void clear() {
        points.clear();
        if (drawingGroup != null) {
            drawingGroup.getChildren().clear();
            infoGroup.getChildren().clear();
        }
    }

    public void exportSVG() {
        FileChooser fileChooser = new FileChooser();
        File file = fileChooser.showSaveDialog(null);
        if (file != null) {
            SVGGraphicsContext svgGC = new SVGGraphicsContext();
            svgGC.create(pane.getWidth(), pane.getHeight(), file.getPath());
            GroupExporter groupExporter = new GroupExporter(svgGC);
            groupExporter.export(drawingGroup);
            svgGC.saveFile();
        }
    }

    public void print() {
        PrinterJob job = PrinterJob.createPrinterJob();
        if (job != null && job.showPrintDialog(drawingGroup.getScene().getWindow())) {
            Node node;
            if (drawMapProp.get()) {
                node = mapPane;
            } else {
                node = pane;
            }
            PageLayout pageLayout = job.getJobSettings().getPageLayout();
            double printableWidth = pageLayout.getPrintableWidth();
            double printableHeight = pageLayout.getPrintableHeight();

            // Get node's current bounds
            double nodeWidth = node.getBoundsInParent().getWidth();
            double nodeHeight = node.getBoundsInParent().getHeight();

            // Calculate scale factor
            double scaleX = printableWidth / nodeWidth;
            double scaleY = printableHeight / nodeHeight;
            double scaleXY = Math.min(scaleX, scaleY);  // keep aspect ratio

            // Apply scale transform
            Scale transform = new Scale(scaleXY, scaleXY);
            node.getTransforms().add(transform);
            try {
                boolean success = job.printPage(pageLayout, node);
                if (success) {
                    job.endJob();
                }
            } finally {
                node.getTransforms().remove(transform);  // Always clean up
            }
        }
    }

    public void drawSS() {
        drawingGroup.getChildren().clear();
        colorMap = controller.getColors();
        if (drawMapProp.get()) {
            drawMapLines();
            double[][] predictions = ssPredictor != null ? ssPredictor.getPredictions() : null;
            if ((ssPredictor != null)) {
                drawProbMap();
            }
            drawBPRectangles(predictions);
        }
        try {
            if (drawSSProp.get()) {
                layoutStructure(drawingGroup);
            }
        } catch (Exception e) {
            log.warn(e.getMessage(), e);
        }

    }


    private void drawMapLines() {
        int n = sequence.size();
        double mapPaneWidth = mapPane.getWidth();
        double mapPaneHeight = mapPane.getHeight();
        double border = 20.0;
        double deltaX = (mapPaneWidth - 2.0 * border) / n;
        double deltaY = (mapPaneHeight - 2 * border) / n;
        double delta = Math.min(deltaX, deltaY);
        double deltaHalf = delta / 2.0;
        double deltaSmall = delta / 5.0;
        mapDrawingGroup.getChildren().clear();
        double rightX = border + (n - 1) * delta + delta;
        double bottomY = border + (n - 1) * delta + delta;
        Line line = new Line(border, border, bottomY, bottomY);
        line.setStrokeWidth(0.2);
        line.setStroke(Color.BLUE);
        mapDrawingGroup.getChildren().add(line);
        Line lineTop = new Line(border, border, rightX, border);
        lineTop.setStrokeWidth(0.2);
        lineTop.setStroke(Color.BLUE);
        mapDrawingGroup.getChildren().add(lineTop);
        Line lineRight = new Line(rightX, border, rightX, bottomY);
        lineRight.setStrokeWidth(0.2);
        lineRight.setStroke(Color.BLUE);
        mapDrawingGroup.getChildren().add(lineRight);
        for (int r = 0; r < n; r++) {
            Rectangle rectangle = new Rectangle();
            rectangle.setX(border + r * delta + deltaHalf - deltaSmall);
            rectangle.setY(border + r * delta + deltaHalf - deltaSmall);
            rectangle.setWidth(deltaSmall * 2);
            rectangle.setHeight(deltaSmall * 2);
            rectangle.setFill(Color.GRAY);
            mapDrawingGroup.getChildren().add(rectangle);
        }
    }

    void drawProbMap() {
        int n = sequence.size();
        double mapPaneWidth = mapPane.getWidth();
        double mapPaneHeight = mapPane.getHeight();
        double border = 20.0;
        double deltaX = (mapPaneWidth - 2.0 * border) / n;
        double deltaY = (mapPaneHeight - 2 * border) / n;
        double delta = Math.min(deltaX, deltaY);
        double deltaHalf = delta / 2.0;
        double deltaSmall = delta / 5.0;
        double[][] predictions = ssPredictor.getPredictions();
        double threshold = ssPredictor.getGraphThreshold();
        for (int r = 0; r < n; r++) {
            for (int c = 0; c < n; c++) {
                double value = predictions[r][c];
                if (value > threshold) {
                    Rectangle rectangle = new Rectangle();
                    rectangle.setX(border + c * delta);
                    rectangle.setY(border + r * delta);
                    rectangle.setWidth(delta);
                    rectangle.setHeight(delta);
                    rectangle.setFill(Color.LIGHTGREEN);
                    SSPredictor.BPRegion bpRegion = ssPredictor.getBPRegion(r, c);
                    String resPairText = String.format("%s:%s", sequence.get(r), sequence.get(c));
                    rectangle.setOnMouseEntered(e -> showProbability(e, rectangle, value, bpRegion, resPairText));
                    rectangle.setOnMouseExited(e -> removeProbabilityText());
                    mapDrawingGroup.getChildren().add(rectangle);
                }
            }
        }
    }

    void showProbability(MouseEvent event, Rectangle rectangle, double probability, SSPredictor.BPRegion bpRegion, String resPairText) {
        double x = rectangle.getX() + 15;
        double y = rectangle.getY() + rectangle.getHeight();

        if (probabilityText == null) {
            probabilityText = new Text(String.format("%.2f", probability));
            probabilityText.setFill(Color.MAGENTA);
            probabilityText.setFont(Font.font(null, FontWeight.BOLD, 16));
        }
        int iRegion = bpRegion == null ? -1 : bpRegion.getIndex();
        probabilityText.setText(String.format("%s %.2f %d", resPairText, probability, iRegion));
        if (x > (mapPane.getWidth() / 2.0)) {
            double width = probabilityText.getBoundsInLocal().getWidth();
            x -= (width + 20);
        }
        probabilityText.setX(x);
        probabilityText.setY(y);
        mapDrawingGroup.getChildren().add(probabilityText);
    }

    void removeProbabilityText() {
        if (probabilityText != null) {
            mapDrawingGroup.getChildren().remove(probabilityText);
        }
    }

    void drawBPRectangles(double[][] predictions) {
        int n = sequence.size();
        double mapPaneWidth = mapPane.getWidth();
        double mapPaneHeight = mapPane.getHeight();
        double border = 20.0;
        double deltaX = (mapPaneWidth - 2.0 * border) / n;
        double deltaY = (mapPaneHeight - 2 * border) / n;
        double delta = Math.min(deltaX, deltaY);
        double deltaHalf = delta / 2.0;
        double deltaSmall = delta / 5.0;
        for (int i = 0; i < basePairs.length; i += 2) {
            int r = basePairs[i];
            int c = basePairs[i + 1];
            double value = predictions != null ? predictions[r][c] : 0.0;
            double x1 = border + c * delta + deltaHalf;
            double y1 = border + r * delta + deltaHalf;
            Line line2 = new Line(x1, y1, y1, y1);
            line2.setStrokeWidth(0.2);
            mapDrawingGroup.getChildren().add(line2);
            Line line3 = new Line(x1, y1, x1, x1);
            line3.setStrokeWidth(0.2);
            mapDrawingGroup.getChildren().add(line3);
            Rectangle rectangle = new Rectangle();
            rectangle.setX(border + c * delta);
            rectangle.setY(border + r * delta);
            rectangle.setWidth(delta);
            rectangle.setHeight(delta);
            rectangle.setFill(Color.BLACK);
            SSPredictor.BPRegion bpRegion = ssPredictor == null ? null : ssPredictor.getBPRegion(r, c);
            String resPairText = String.format("%s:%s", sequence.get(r), sequence.get(c));
            rectangle.setOnMouseEntered(e -> showProbability(e, rectangle, value, bpRegion, resPairText));
            rectangle.setOnMouseExited(e -> removeProbabilityText());
            mapDrawingGroup.getChildren().add(rectangle);
        }
    }

    void updateScale() {
        scrollPaneWidth = scrollPane.getWidth();
        scrollPaneHeight = scrollPane.getHeight();
        paneWidth = scrollPaneWidth * superScale;
        paneHeight = scrollPaneHeight * superScale;
        pane.setPrefWidth(paneWidth);
        pane.setPrefHeight(paneHeight);
        paneCenterX = paneWidth / 2.0;
        paneCenterY = paneHeight / 2.0;
        double minX = Double.MAX_VALUE;
        double minY = Double.MAX_VALUE;
        double maxX = Double.NEGATIVE_INFINITY;
        double maxY = Double.NEGATIVE_INFINITY;
        for (Point2D point : points) {
            double x = point.getX();
            double y = point.getY();
            minX = Math.min(x, minX);
            minY = Math.min(y, minY);
            maxX = Math.max(x, maxX);
            maxY = Math.max(y, maxY);
        }
        centerX = (maxX + minX) / 2.0;
        centerY = (maxY + minY) / 2.0;
        double widthX = maxX - minX;
        double widthY = maxY - minY;
        double scaleX = paneWidth / widthX;
        double scaleY = paneHeight / widthY;
        scale = Math.min(scaleX, scaleY);
        scale *= (0.85 - N_ATOMS * 0.02);
    }

    public void resizeWindow() {
        updatePaneSizes();
        updateScale();
        layoutChildren();
        drawSS();
    }

    public void zoom(double factor) {
        double h = scrollPane.getHvalue();
        double v = scrollPane.getVvalue();
        superScale *= factor;
        superScale = Math.max(0.9, superScale);
        updateScale();
        layoutChildren();
        scrollPane.setHvalue(h);
        scrollPane.setVvalue(v);
        drawSS();
    }


    NodeRecord drawLabelledCircle(double width, String text, int fontSize, Color color, double x, double y, int iRes) {
        StackPane stack = new StackPane();

        double radius = width / 2.0;
        Circle circle = new Circle(radius, color);

        Text textItem = new Text(text);
        textItem.setFill(Color.BLACK);
        textItem.setFont(Font.font(fontSize));
        textItem.setBoundsType(TextBoundsType.VISUAL);

        stack.getChildren().addAll(circle, textItem);
        stack.setAlignment(Pos.CENTER);

        stack.setTranslateX(x - radius);
        stack.setTranslateY(y - radius);

        return new NodeRecord(circle, textItem, stack, text, color, fontSize, iRes);

    }

    record NodeRecord(Circle circle, Text text, Node node, String label, Color color, int fontSize, int iRes) {
    }

    public void selectResidue(int selectedResidue) {
        revertToOriginal(false);
        if (drawProbabilitiesProp.get()) {
            selRes = selectedResidue;
            for (var entry : nodeRecordHashMap.entrySet()) {
                NodeRecord nodeRecord = entry.getValue();
                int iRes = entry.getKey();
                Circle circle = nodeRecord.circle;
                Text text = nodeRecord.text;
                if (iRes != selectedResidue) {
                    circle.setFill(colorMap.get("Off"));
                }

                if (ssPredictor != null) {
                    double pLimit = 0.1;
                    for (BasePairProbability bp : ssPredictor.getAllBasePairs(pLimit)) {
                        int res1 = bp.r();
                        int res2 = bp.c();
                        if (selectedResidue > iRes) {
                            res2 = bp.r();
                            res1 = bp.c();
                        }
                        if (res1 == selectedResidue && res2 == iRes) {
                            String label = String.format("%.2f", bp.probability());
                            circle.setFill(Color.YELLOW);
                            double fontSize = text.getFont().getSize();
                            if (!drawNumbersProp.get()) {
                                fontSize /= 2;
                            }
                            text.setText(label);
                            text.setFont(Font.font(fontSize));
                        }
                    }
                }
            }
        } else {
            selRes = selectedResidue;
            selRes2 = -1;
            nodeRecordHashMap.get(selectedResidue).circle.setFill(colorMap.get("Off"));
        }
    }

    public void revertToOriginal(boolean clearSel) {
        if (drawHingesProp.get()) {
            showHinges();
        } else {
            for (var entry : nodeRecordHashMap.entrySet()) {
                NodeRecord nodeRecord = entry.getValue();
                Circle circle = nodeRecord.circle;
                Text text = nodeRecord.text;
                circle.setFill(nodeRecord.color);
                text.setText(nodeRecord.label);
                text.setFont(Font.font(nodeRecord.fontSize));
            }
            if (clearSel) {
                selRes = -1;
                selRes2 = -1;
            }
        }
    }

    Color getSSTypeColor(SSGen.SSTypes iType) {
        return switch(iType) {
            case SSGen.SSTypes.HELIX -> Color.GREEN;
            case SSGen.SSTypes.JUNCTION -> Color.YELLOW;
            case SSGen.SSTypes.BULGE -> Color.ORANGE;
            case SSGen.SSTypes.INTERNALLOOP -> Color.ORANGERED;
            case SSGen.SSTypes.LOOP -> Color.RED;
            case SSGen.SSTypes.NONLOOP -> Color.GRAY;
            case null -> Color.DARKGRAY;
        };
    }

    void showHinges() {
        for (var entry : nodeRecordHashMap.entrySet()) {
            NodeRecord nodeRecord = entry.getValue();
            Circle circle = nodeRecord.circle;
            Text text = nodeRecord.text;
            SSLayout.NodeAdjusterType type = ssLayout.getNodeAdjusterType(nodeRecord.iRes);
            Color color = switch (type) {
                case OFF -> Color.LIGHTGRAY;
                case HINGE -> Color.GREEN;
                case BASE_LENGTH -> Color.MAGENTA;
                case LOOP_FRACTION -> Color.YELLOW;
                case BULGE_ANGLE -> Color.ORANGE;
                case NONPAIR_ANGLE -> Color.BLUE;
            };
            circle.setFill(color);
            text.setText(nodeRecord.label);
            text.setFont(Font.font(nodeRecord.fontSize));
        }
    }

    NodeRecord drawLabelledNode(int iRes, String resName, String text, double x, double y) {
        double width = scale * 0.5;
        if (width < 12) {
            width = 12.0;
        }

        int fontSize = (int) Math.round(width);

        colorMode = controller.getColorMode();
        Color color;
        if (colorMode == ColorMode.PROBABILITY) {
            color = colorMap.get("Off");
        } else if (colorMode == ColorMode.VALUE) {
            Residue residue = residues.get(iRes);
            Object valueObj = residue.getPropertyObject("value");
            if (valueObj instanceof Double value) {
                if (value > 0.5) {
                    color = Color.RED;
                } else {
                    color = Color.GREEN;
                }
            } else {
                color = colorMap.get("Off");
            }
        } else if (colorMode == ColorMode.SSTYPE) {
            color =  getSSTypeColor(ssLayout.getSSType(iRes));
        } else if (colorMode == ColorMode.RESIDUE) {
            Residue residue = residues.get(iRes);
            Object colorObject = residue.getPropertyObject("color");
            if (colorObject instanceof Color colorValue) {
                color = colorValue;
            } else {
                color = colorMap.get("Off");
            }
        } else {
            color = colorMap.get(text);
            if (color == null) {
                color = Color.WHITE;
            }
        }
        String label = text;
        if (drawNumbersProp.get()) {
            label = resName.substring(1);
            fontSize /= 2;
        }

        atomMap.put(iRes + "", new AtomCoord(x, y));
        return drawLabelledCircle(width, label, fontSize, color, x, y, iRes);
    }

    Color colorCodeAtom(String resNum, String aName) {
        String aType = hydrogenPredictionProp.get() ? ".H" : ".C";
        String atomSpec = resNum + aType + aName;
        Atom atom = MoleculeBase.getAtomByName(atomSpec);
        Color color = colorMap.get("Off");
        if (atom != null) {
            Double ppm = atom.getPPM();
            Double refPPM = atom.getRefPPM();
            Double stdDev = atom.getSDevRefPPM();
            if (ppm != null && refPPM != null) {
                double delta = Math.abs(ppm - refPPM) / stdDev;
                if (delta <= 1.0) {
                    color = Color.FORESTGREEN;
                } else if (delta <= 3.0) {
                    color = Color.YELLOWGREEN;
                } else {
                    color = Color.ORANGERED;
                }
            }
        }
        return color;
    }

    Node drawAtom(String resNum, String text, double x, double y, boolean colorByActive, int active, int iRes) {
        double width = scale * atomScaleProp.get() * 0.5;
        if (width < 4) {
            width = 4.0;
        }

        int fontSize = (int) Math.round(width);
        final Color color;
        if (colorByActive) {
            color = ACTIVE_COLORS[active];
        } else {
            color = colorCodeAtom(resNum, text);
        }
        NodeRecord nodeRecord = drawLabelledCircle(width, text, fontSize, color, x, y, iRes);
        nodeRecord.node().setOnMousePressed(e -> showInfo(e, resNum, text));
        atomMap.put(resNum + "." + "H" + text, new AtomCoord(x, y));

        return nodeRecord.node;
    }

    void setupHingeStart(MouseEvent e, int finalIRes) {
        mouseStartX = e.getSceneX();
        mouseStartY = e.getSceneY();
        mouseStartRes = finalIRes;
        int bp = basePairAtoms[mouseStartRes];
        hingeStart = null;
        Point2D pointB1;
        if (drawHingesProp.get()) {
            SSLayout.NodeAdjusterType type = ssLayout.getNodeAdjusterType(mouseStartRes);
            Point2D pointA1 = toXY(points.get(mouseStartRes));
            switch (type) {
                case HINGE: {
                    hingeStart = ssLayout.getHingeAngle(mouseStartRes);
                    pointB1 = toXY(points.get(bp));
                    break;
                }
                case BASE_LENGTH: {
                    hingeStart = ssLayout.getBaseLength(mouseStartRes);
                    pointB1 = isPaired(mouseStartRes - 1) ? toXY(points.get(mouseStartRes - 1)) : toXY(points.get(mouseStartRes + 1));
                    break;
                }
                case LOOP_FRACTION: {
                    hingeStart = ssLayout.getLoopFraction(mouseStartRes);
                    pointB1 = toXY(points.get(mouseStartRes - 1));
                    break;
                }
                case NONPAIR_ANGLE: {
                    hingeStart = ssLayout.getNonPairAngle(mouseStartRes);
                    int iDelta;
                    if ((mouseStartRes > 1) && (isPaired(mouseStartRes - 2))) {
                        iDelta = -1;
                    } else if ((mouseStartRes < basePairs.length - 2) && (isPaired(mouseStartRes + 2))) {
                        iDelta = 1;
                    } else {
                        return;
                    }
                    pointB1 = toXY(points.get(mouseStartRes + iDelta));
                    break;
                }
                case BULGE_ANGLE: {
                    hingeStart = ssLayout.getBulgeAngle(mouseStartRes);
                    if (Double.isInfinite(hingeStart)) {
                        hingeStart = bulgeProp.get();
                    }
                    pointB1 = toXY(points.get(bp));
                    break;
                }
                default:
                    return;
            }
            double dX = mouseStartX - pointA1.getX();
            double dY = mouseStartY - pointA1.getY();
            pointB = new Point2D(mouseStartX, mouseStartY);
            pointA = pointB1.add(dX, dY);
        }
    }

    public static double distanceToProjectionFromB(Point2D A, Point2D B, Point2D C) {
        // 1. Create vectors BA (direction of line) and BC (vector to point C)
        Point2D vectorBA = A.subtract(B);
        Point2D vectorBC = C.subtract(B);

        // 2. Calculate the magnitude (length) of vector BA
        double magnitudeBA = vectorBA.magnitude();

        // Edge case: prevent division by zero if A and B are the same point
        if (magnitudeBA == 0) {
            throw new IllegalArgumentException("Points A and B cannot be identical; line is undefined.");
        }

        // 3. Distance = |BA · BC| / ||BA||
        double dotProduct = vectorBA.dotProduct(vectorBC);
        return dotProduct / magnitudeBA;
    }


    void dragHinge(MouseEvent mouseEvent) {
        System.out.println(drawHingesProp.get() + " " + drawBaseLengthProp.get() + " " + mouseStartRes + " " + hingeStart);
        if (drawHingesProp.get() && (mouseStartRes >= 0) && (hingeStart != null)) {
            SSLayout.NodeAdjusterType type = ssLayout.getNodeAdjusterType(mouseStartRes);
            switch (type) {
                case SSLayout.NodeAdjusterType.HINGE: {
                    Point2D pointC = new Point2D(mouseEvent.getSceneX(), mouseEvent.getSceneY());
                    double delta = distanceToProjectionFromB(pointA, pointB, pointC);

                    double newAngle = Math.clamp(hingeStart - delta / 2.0, -30.0, 30.0);
                    newAngle = Math.round(newAngle / 2.0) * 2.0;
                    ssLayout.setHingeAngle(mouseStartRes, newAngle);
                    break;
                }
                case SSLayout.NodeAdjusterType.BASE_LENGTH: {
                    Point2D pointC = new Point2D(mouseEvent.getSceneX(), mouseEvent.getSceneY());
                    double delta = distanceToProjectionFromB(pointA, pointB, pointC) / 50.0;
                    double newLength = Math.clamp(hingeStart - delta / 2.0, 0.5, 3.0);
                    System.out.println(delta + " " + newLength);
                    ssLayout.setBaseLength(mouseStartRes, newLength);
                    break;
                }
                case SSLayout.NodeAdjusterType.LOOP_FRACTION: {
                    Point2D pointC = new Point2D(mouseEvent.getSceneX(), mouseEvent.getSceneY());
                    double delta = distanceToProjectionFromB(pointA, pointB, pointC) / 50.0;
                    double newLength = Math.clamp(hingeStart - delta / 2.0, 0.0, 1.0);
                    System.out.println(delta + " " + newLength);
                    ssLayout.setLoopFraction(mouseStartRes, newLength);
                    break;
                }
                case SSLayout.NodeAdjusterType.NONPAIR_ANGLE: {
                    Point2D pointC = new Point2D(mouseEvent.getSceneX(), mouseEvent.getSceneY());
                    Point2D v1 = pointC.subtract(pointA);
                    Point2D v2 = pointB.subtract(pointA);

                    // Calculate 2D cross product (determinant) and dot product
                    double cross = (v1.getX() * v2.getY()) - (v1.getY() * v2.getX());
                    double dot = v1.dotProduct(v2);

                    // Compute angle in radians (-PI to PI) and convert to degrees
                    double angle = Math.toDegrees(Math.atan2(cross, dot));
                    if (angle > 90.0) {
                        angle = (angle -180);
                    } else if (angle < -90.0) {
                        angle = (angle + 180.0);
                    }
                    double newLength = Math.clamp(hingeStart + angle, -20.0, 20.0);
                    System.out.println(angle + " " + newLength);
                    ssLayout.setNonPairedAngle(mouseStartRes, newLength);
                    break;
                }
                case SSLayout.NodeAdjusterType.BULGE_ANGLE: {
                    Point2D pointC = new Point2D(mouseEvent.getSceneX(), mouseEvent.getSceneY());
                    double delta = distanceToProjectionFromB(pointA, pointB, pointC) / 15.0;
                    double newBulgeAngle = Math.clamp(hingeStart - delta / 2.0, 0.0, 1.0);
                    System.out.println(delta + " " + newBulgeAngle);
                    ssLayout.setBulgeAngle(mouseStartRes, newBulgeAngle);
                    break;
                }
            }
            ssLayout.fillPairsNew();
            loadCoordinates(ssLayout);
            drawSS();
            showHinges();
        }
    }


    void hideInfo() {
        infoGroup.getChildren().clear();
    }

    void showInfo(MouseEvent e, String resNum, String aName) {
        String aType = hydrogenPredictionProp.get() ? ".H" : ".C";
        String atomSpec = resNum + aType + aName;
        Node node = (Node) e.getSource();
        double x = node.getBoundsInParent().getMinX();
        double y = node.getBoundsInParent().getMinY();
        Atom atom = MoleculeBase.getAtomByName(atomSpec);
        if (atom != null) {
            Double ppm = atom.getPPM();
            Double refPPM = atom.getRefPPM();
            String ppmStr = ppm == null ? "      " : String.format("%6.2f", ppm);
            String refppmStr = refPPM == null ? "      " : String.format("%6.2f", refPPM);
            String attributes = RNAAttributes.get(atom);
            RNAStats stats = RNAAttributes.getStats(atom);
            String statString = stats != null ? stats.toString() : "0";
            String result = atomSpec + " Meas: " + ppmStr + " Pred: " + refppmStr + "\n" + attributes + "\n" + statString;
            infoGroup.getChildren().clear();
            StackPane stack;
            Text textItem;
            double fontSize = 11;
            double height = 4 * fontSize;
            double width = 250;

            if (infoGroup.getChildren().isEmpty()) {
                textItem = new Text();
                Rectangle rect = new Rectangle(width, height, Color.WHITE);
                rect.setStroke(Color.BLACK);
                textItem.setFill(Color.BLACK);
                textItem.setFont(Font.font(fontSize));
                textItem.setMouseTransparent(true);
                stack = new StackPane();
                stack.getChildren().addAll(rect, textItem);
                stack.setAlignment(Pos.CENTER);     // Right-justify nodes in stack
                infoGroup.getChildren().add(stack);
                rect.setOnMousePressed(mE -> hideInfo());
            } else {
                stack = (StackPane) infoGroup.getChildren().getFirst();
                textItem = (Text) stack.getChildren().get(1);
            }
            textItem.setText(result);
            double fx = x / paneWidth;
            double px = x - width * fx;
            stack.setTranslateX(px);
            double py;
            if (y < (paneHeight / 2)) {
                py = y + 20;
            } else {
                py = y - 10 - height;
            }
            stack.setTranslateY(py);
        }
    }

    Circle getGUCircle(int i, int j) {
        Point2D iPoint = points.get(i);
        Point2D jPoint = points.get(j);
        double iX = iPoint.getX();
        double iY = iPoint.getY();
        double jX = jPoint.getX();
        double jY = jPoint.getY();
        iX = (iX - centerX) * scale + paneCenterX;
        iY = (centerY - iY) * scale + paneCenterY;
        jX = (jX - centerX) * scale + paneCenterX;
        jY = (centerY - jY) * scale + paneCenterY;
        double cX = (iX + jX) / 2.0;
        double cY = (iY + jY) / 2.0;
        double r = scale / 12.0;
        return new Circle(cX, cY, r);
    }

    Line getLine(int i, int j) {
        Point2D iPoint = points.get(i);
        Point2D jPoint = points.get(j);
        double iX = iPoint.getX();
        double iY = iPoint.getY();
        double jX = jPoint.getX();
        double jY = jPoint.getY();
        iX = (iX - centerX) * scale + paneCenterX;
        iY = (centerY - iY) * scale + paneCenterY;
        jX = (jX - centerX) * scale + paneCenterX;
        jY = (centerY - jY) * scale + paneCenterY;
        return new Line(iX, iY, jX, jY);
    }

    Line[] getLines(int i, int j) {
        Point2D iPoint = points.get(i);
        Point2D jPoint = points.get(j);
        double iX = iPoint.getX();
        double iY = iPoint.getY();
        double jX = jPoint.getX();
        double jY = jPoint.getY();
        double x1 = (iX - centerX) * scale + paneCenterX;
        double y1 = (centerY - iY) * scale + paneCenterY;
        double x2 = (jX - centerX) * scale + paneCenterX;
        double y2 = (centerY - jY) * scale + paneCenterY;
        double distance = scale / 16.0;

        double dx = x2 - x1;
        double dy = y2 - y1;

        double length = Math.sqrt(dx * dx + dy * dy);

        double nx = -dy / length;
        double ny = dx / length;

        Line line1 = new Line(
                x1 + nx * distance, y1 + ny * distance,
                x2 + nx * distance, y2 + ny * distance
        );

        Line line2 = new Line(
                x1 - nx * distance, y1 - ny * distance,
                x2 - nx * distance, y2 - ny * distance
        );
        return new Line[]{line1, line2};
    }


    void addLines(Group group, int[] lineConnections) {
        if (lineConnections != null) {
            for (int i = 0; i < lineConnections.length; i += 2) {
                int source = lineConnections[i];
                int target = lineConnections[i + 1];
                String resName1 = sequence.get(source);
                String resName2 = sequence.get(target);
                char resChar1 = resName1.charAt(0);
                char resChar2 = resName2.charAt(0);
                int pairType = RnaPartition.pairType(resChar1, resChar2);
                if ((pairType == 1) || (pairType == 2)) {
                    Line[] lines = getLines(source, target);
                    for (Line line : lines) {
                        line.setStrokeWidth(1.0);
                        line.setStroke(Color.BLACK);
                        group.getChildren().add(line);
                    }
                } else if ((pairType == 3) || (pairType == 4)) {
                    Line line = getLine(source, target);
                    line.setStrokeWidth(1.0);
                    group.getChildren().add(line);
                    Circle circle = getGUCircle(source, target);
                    circle.setStrokeWidth(1.0);
                    circle.setStroke(Color.BLACK);
                    group.getChildren().add(circle);
                } else {
                    Line line = getLine(source, target);
                    line.setStrokeWidth(1.0);
                    line.setStroke(Color.BLACK);
                    group.getChildren().add(line);

                }
            }
        }
    }

    double toX(double x) {
        x = (x - centerX) * scale + paneCenterX;
        return x;
    }

    double toY(double y) {
        y = (centerY - y) * scale + paneCenterY;
        return y;
    }

    Point2D toXY(Point2D point) {
        return new Point2D(toX(point.getX()), toY(point.getY()));
    }

    void fillOval() {
        int nRes = points.size();
        double sumX = 0.0;
        double sumY = 0.0;
        for (Point2D point1 : points) {
            sumX += point1.getX();
            sumY += point1.getY();
        }
        double x1 = sumX / nRes;
        double y1 = sumY / nRes;
        for (int j = 0; j < nRes; j++) {
            Point2D point1 = points.get(j);
            double x2 = point1.getX();
            double y2 = point1.getY();
            double deltaX = x2 - x1;
            double deltaY = y2 - y1;
            double len1 = Math.sqrt(deltaX * deltaX + deltaY * deltaY);
            double len2 = 1.0;
            deltaX = deltaX * len2 / len1;
            deltaY = deltaY * len2 / len1;
            deltaCoords[j] = new AtomCoord(deltaX, -deltaY);
        }
    }

    int getFirstBP() {
        int nRes = points.size();

        int firstSet = 0;
        for (int i = 0; i < nRes - 1; i++) {
            if (ssLayout.ssClass[i] == SSGen.SSTypes.HELIX) {
                firstSet = i;
                break;
            }
        }
        return firstSet;
    }

    int getLastBP() {
        int nRes = points.size();
        int lastSet = nRes - 1;
        for (int i = nRes - 1; i > 0; i--) {
            if (ssLayout.ssClass[i] == SSGen.SSTypes.HELIX) {
                lastSet = i;
                break;
            }
        }
        return lastSet;
    }

    void fillEnds() {
        int nRes = points.size();

        int firstSet = getFirstBP();
        int lastSet = getLastBP();

        if (firstSet != 0) {
            Point2D point1 = points.get(firstSet);
            Point2D point4 = points.get(basePairAtoms[firstSet]);
            double x2 = point1.getX();
            double y2 = point1.getY();
            double x4 = point4.getX();
            double y4 = point4.getY();
            double deltaX = x2 - x4;
            double deltaY = y2 - y4;
            double len1 = Math.sqrt(deltaX * deltaX + deltaY * deltaY);
            if (len1 > 0.01) {
                double len2 = 1.0;
                deltaX = deltaX * len2 / len1;
                deltaY = deltaY * len2 / len1;
            }
            for (int j = firstSet - 1; j >= 0; j--) {
                deltaCoords[j] = new AtomCoord(deltaX, -deltaY);
            }
        }

        if (lastSet != (nRes - 1)) {
            Point2D point1 = points.get(lastSet);
            Point2D point4 = points.get(basePairAtoms[lastSet]);
            double x2 = point1.getX();
            double y2 = point1.getY();
            double x4 = point4.getX();
            double y4 = point4.getY();
            double deltaX = x2 - x4;
            double deltaY = y2 - y4;
            double len1 = Math.sqrt(deltaX * deltaX + deltaY * deltaY);
            if (len1 > 0.01) {
                double len2 = 1.0;
                deltaX = deltaX * len2 / len1;
                deltaY = deltaY * len2 / len1;
            }

            for (int j = lastSet + 1; j < nRes; j++) {
                deltaCoords[j] = new AtomCoord(deltaX, -deltaY);
            }
        }
    }

    boolean isPaired(int i) {
        return basePairAtoms[i] != -1;
    }

    void getVectors() {
        if (points.isEmpty()) {
            return;
        }
        double lastX = 0.0;
        double lastY = 0.0;
        int n = points.size();
        deltaCoords = new AtomCoord[n];
        boolean gotBP = false;
        int firstSet = getFirstBP();
        int lastSet = getLastBP();

        for (int iRes = firstSet; iRes <= lastSet; iRes++) {
            gotBP = true;
            Point2D point2 = points.get(iRes);
            double x2 = point2.getX();
            double y2 = point2.getY();
            double deltaX;
            double deltaY;
            boolean ok = false;
            int mode = 0;
            if ((iRes != 0) && (iRes != (n - 1))) {
                Point2D point1 = points.get(iRes - 1);
                double x1 = point1.getX();
                double y1 = point1.getY();
                Point2D point3 = points.get(iRes + 1);
                double x3 = point3.getX();
                double y3 = point3.getY();
                double lmx = (x1 + x3) / 2;
                double lmy = (y1 + y3) / 2;
                if (isPaired(iRes)) {
                    Point2D point4 = points.get(basePairAtoms[iRes]);
                    int bpRes = basePairAtoms[iRes];
                    double x4 = point4.getX();
                    double y4 = point4.getY();
                    deltaX = (x2 - lmx);
                    deltaY = (y2 - lmy);
                    double deltaX24 = (x2 - x4);
                    double deltaY24 = (y2 - y4);
                    double deltaXm4 = (x4 - lmx);
                    double deltaYm4 = (y4 - lmy);
                    double len1 = Math.sqrt(deltaX * deltaX + deltaY * deltaY);
                    double len24 = Math.sqrt(deltaX24 * deltaX24 + deltaY24 * deltaY24);
                    double lenm4 = Math.sqrt(deltaXm4 * deltaXm4 + deltaYm4 * deltaYm4);
                    if (len1 < 0.1) {
                        deltaX = deltaX24;
                        deltaY = deltaY24;
                    } else {
                        if (len24 < lenm4) {
                            deltaX = lmx - x2;
                            deltaY = lmy - y2;
                        } else {
                            deltaX = x2 - lmx;
                            deltaY = y2 - lmy;
                        }
                    }
                } else {
                    deltaX = (x2 - lmx);
                    deltaY = (y2 - lmy);
                    mode = 0;
                }
                lastX = deltaX;
                lastY = deltaY;

            } else if (iRes == 0) {
                Point2D point3 = points.get(iRes + 1);
                double x3 = point3.getX();
                double y3 = point3.getY();
                Point2D point4 = points.get(iRes + 2);
                double x4 = point4.getX();
                double y4 = point4.getY();
                double lmx = (x2 + x4) / 2;
                double lmy = (y2 + y4) / 2;
                deltaX = (lmx - x3);
                deltaY = (lmy - y3);
                mode = 1;
            } else {
                Point2D point0 = points.get(iRes - 2);
                double x0 = point0.getX();
                double y0 = point0.getY();
                Point2D point1 = points.get(iRes - 1);
                double x1 = point1.getX();
                double y1 = point1.getY();
                double lmx = (x2 + x0) / 2;
                double lmy = (y2 + y0) / 2;
                deltaX = (x1 - lmx);
                deltaY = (y1 - lmy);
                mode = 2;
            }
            double len1 = Math.sqrt(deltaX * deltaX + deltaY * deltaY);
            if (len1 > 0.01) {
                ok = true;
                double len2 = 1.0;
                deltaX = deltaX * len2 / len1;
                deltaY = deltaY * len2 / len1;
            }
            if (ok) {
                if ((mode != 0) && ((lastX != 0.0) || (lastY != 0.0))) {
                    double d1 = (deltaX - lastX) * (deltaX - lastX) + (deltaY - lastY) * (deltaY - lastY);
                    double d2 = (deltaX + lastX) * (deltaX + lastX) + (deltaY + lastY) * (deltaY + lastY);
                    if (d2 < d1) {
                        deltaX = -deltaX;
                        deltaY = -deltaY;
                    }
                }
                deltaCoords[iRes] = new AtomCoord(deltaX, -deltaY);
                lastX = deltaX;
                lastY = deltaY;
            } else {
                deltaCoords[iRes] = new AtomCoord(lastX, -lastY);
            }
        }
        deltaCoords[firstSet] = deltaCoords[firstSet + 1];
        deltaCoords[lastSet] = deltaCoords[lastSet - 1];
        if (gotBP) {
            fillEnds();
        } else {
            fillOval();
        }
    }

    void drawVectors(Group group) {
        int n = points.size();
        double atomScale = atomScaleProp.get() * 0.5;
        for (int iRes = 0; iRes < n; iRes++) {
            String resName = sequence.get(iRes);
            String resNum = residues.get(iRes).getNumber();
            char resChar = resName.charAt(0);
            Point2D point = points.get(iRes);
            double x1 = point.getX();
            double y1 = point.getY();
            AtomCoord aCoord = deltaCoords[iRes];
            if (aCoord == null) {
                continue;
            }
            int startAtom = -2;
            int iDrawn = 0;
            Double farX = null;
            Double farY = null;
            for (int j = startAtom; j < N_ATOMS; j++) {
                if ((j == -2) && (resChar != 'G')) {
                    continue;
                }
                double x;
                double y;
                if (j > 1) {
                    String text = "H" + (j - 1) + "'";
                    if (!displayAtomTypes.contains(text)) {
                        continue;
                    }
                }
                String text = "";
                if (j > 1) {
                    text = (j - 1) + "'";
                } else if (j == 0) {
                    if (resChar == 'A') {
                        text = "2";
                    } else if (resChar == 'C') {
                        text = "5";
                    } else if (resChar == 'U') {
                        text = "5";
                    }
                } else if (j == 1) {
                    if (resChar == 'A') {
                        text = "8";
                    } else if (resChar == 'G') {
                        text = "8";
                    } else {
                        text = "6";
                    }
                } else if (j == -1) {
                    if (resChar == 'U') {
                        text = "3";
                    } else if (resChar == 'C') {
                        text = "41";
                    } else if (resChar == 'A') {
                        text = "62";
                    } else if (resChar == 'G') {
                        text = "21";
                    }
                } else {
                    text = "1";
                }
                if (!displayAtomTypes.contains("H" + text)) {
                    continue;
                }
                if (j >= 0) {
                    x = x1 + aCoord.x * atomScale * (iDrawn + 1.5);
                    y = y1 - aCoord.y * atomScale * (iDrawn + 1.5);
                    iDrawn++;
                } else {
                    x = x1 + (aCoord.y * atomScale * (j + 1.5)) + aCoord.x * atomScale * (-1 - 0.5);
                    y = y1 + (aCoord.x * atomScale * (j + 1.5)) - aCoord.y * atomScale * (-1 - 0.5);
                }


                if (!text.isEmpty()) {
                    int active = 3;
                    if (showActiveProp.get()) {
                        active = 0;
                        String atomSpec = resName + ".H" + text;
                        Atom atom = MoleculeBase.getAtomByName(atomSpec);
                        if (atom != null) {
                            if (atom.isActive()) {
                                active += 2;
                            }
                            Atom parent = atom.getParent();
                            if (parent != null) {
                                if (parent.isActive()) {
                                    active += 1;
                                }
                            }
                        }
                    }

                    Node node = drawAtom(resNum, text, toX(x), toY(y), showActiveProp.get(), active, iRes);
                    group.getChildren().add(node);
                    farX = x;
                    farY = y;
                }
            }
            if (farX != null) {
                Line line = new Line(toX(x1), toY(y1), toX(farX), toY(farY));
                line.setStroke(Color.BLACK);
                group.getChildren().add(line);
                line.toBack();
            }
        }

    }

    void markBasePairAtoms(int[] basePairs) {
        if (basePairs != null) {
            basePairAtoms = new int[sequence.size()];
            Arrays.fill(basePairAtoms, -1);
            for (int i = 0; i < basePairs.length; i += 2) {
                basePairAtoms[basePairs[i]] = basePairs[i + 1];
                basePairAtoms[basePairs[i + 1]] = basePairs[i];
            }
        }
    }

    void layoutStructure(Group group) {
        if (points.isEmpty()) {
            return;
        }
        if (sequence.isEmpty()) {
            return;
        }
        updateScale();
        atomMap.clear();
        if (basePairState) {
            addLines(group, basePairs);
        }
        markBasePairAtoms(basePairs);

        if (seqState) {
            double lastX = 0.0;
            double lastY = 0.0;
            int i = 0;
            for (Point2D point : points) {
                double x = point.getX();
                double y = point.getY();
                x = (x - centerX) * scale + paneCenterX;
                y = (centerY - y) * scale + paneCenterY;
                if ((i != 0) && chainList.get(i - 1).equals(chainList.get(i))) {
                    Line line = new Line(lastX, lastY, x, y);
                    line.setStrokeWidth(3.0);
                    line.setStroke(Color.BLACK);
                    group.getChildren().add(line);
                }
                lastX = x;
                lastY = y;
                i++;
            }
        }
        int iRes = 0;

        if (controller.showBases()) {
            for (Point2D point : points) {
                String resName = sequence.get(iRes);
                char resChar = resName.charAt(0);
                double x = point.getX();
                double y = point.getY();
                x = toX(x);
                y = toY(y);
                NodeRecord nodeRecord = drawLabelledNode(iRes, resName, String.valueOf(resChar), x, y);
                int finalIRes = iRes;
                group.getChildren().add(nodeRecord.node);
                nodeRecord.node.setOnMousePressed(e -> {
                    setupHingeStart(e, finalIRes);
                    if (e.isPopupTrigger() || e.isControlDown() || e.isSecondaryButtonDown() && (selRes != -1)) {
                        showNodeMenu(e, nodeRecord, finalIRes);
                    } else if (e.isPrimaryButtonDown()) {
                        selectResidue(finalIRes);
                    }
                    e.consume();
                });

                nodeRecordHashMap.put(iRes, nodeRecord);
                iRes++;
            }
        }
        getVectors();
        drawVectors(group);
        if (constraintPairState) {
            drawConstraints(group);
        }
    }

    void showNodeMenu(MouseEvent e, NodeRecord nodeRecord, int iRes) {
        selRes2 = iRes;
        contextMenu.show(nodeRecord.node, e.getScreenX(), e.getScreenY());
    }

    void drawConstraints(Group group) {
        for (int i = 0; i < constraintPairs.size(); i += 3) {
            connect(group, constraintPairs.get(i),
                    constraintPairs.get(i + 1),
                    constraintPairs.get(i + 2));
        }
    }

    int getAtomIndex(String aName) {
        char c1 = aName.charAt(1);
        if ((aName.length() == 3) && (aName.charAt(2) == '\'')) {
            return c1 - '1' + 2;
        } else if (aName.length() == 3) {
            return -1;
        } else if ((c1 == '2') || (c1 == '5')) {
            return 0;
        } else if ((c1 == '1') || (c1 == '3')) {
            return -1;
        } else {
            return 1;
        }
    }

    void connect(Group group, String a1, String a2, String intMode) {
        double width = scale * 0.2;
        if (width < 4) {
            width = 4.0;
        }
        AtomSpecifier atomSpecifier1 = AtomSpecifier.parseString(a1);
        AtomSpecifier atomSpecifier2 = AtomSpecifier.parseString(a2);
        int r1Num = atomSpecifier1.getResNum();
        int r2Num = atomSpecifier2.getResNum();
        String aName1 = atomSpecifier1.getAtomName();
        String aName2 = atomSpecifier2.getAtomName();
        String resAtom1 = atomSpecifier1.getResNumString() + "." + aName1;
        String resAtom2 = atomSpecifier2.getResNumString() + "." + aName2;


        boolean allOK = constraintTypeProp.getValue().equals("All");
        boolean intraOK = constraintTypeProp.getValue().equals("Intraresidue") && (r1Num == r2Num);
        boolean interOK = constraintTypeProp.getValue().equals("Interresidue") && (r1Num != r2Num);

        if (!allOK && !intraOK && !interOK) {
            return;
        }
        if ((getAtomIndex(aName1) >= N_ATOMS) || (getAtomIndex(aName2) >= N_ATOMS)) {
            return;
        }
        if ((r1Num > r2Num) || (aName1.compareTo(aName2) > 0)) {
            String hold = resAtom2;
            resAtom2 = resAtom1;
            resAtom1 = hold;
        }
        width *= 0.4;
        AtomCoord c1 = atomMap.get(resAtom1);
        AtomCoord c2 = atomMap.get(resAtom2);
        if ((c1 != null) && (c2 != null)) {
            double div = 5.0;
            if (r1Num == r2Num) {
                div = 1.0;
            }
            double dX = c2.x - c1.x;
            double dY = c2.y - c1.y;
            double cmx = (c1.x + c2.x) / 2 - dY / div;
            double cmy = (c1.y + c2.y) / 2 + dX / div;
            double ddX = c1.x - cmx;
            double ddY = c1.y - cmy;
            double len = Math.sqrt(ddX * ddX + ddY * ddY);
            double x1 = c1.x - ddX * width / len;
            double y1 = c1.y - ddY * width / len;

            ddX = c2.x - cmx;
            ddY = c2.y - cmy;
            len = Math.sqrt(ddX * ddX + ddY * ddY);
            double x2 = c2.x - ddX * width / len;
            double y2 = c2.y - ddY * width / len;

            QuadCurve curve = new QuadCurve(x1, y1, cmx, cmy, x2, y2);

            curve.setFill(null);
            Color color = switch (intMode) {
                case "s" -> Color.RED;
                case "m" -> Color.ORANGE;
                case "w" -> Color.BLUE;
                default -> Color.DARKGRAY;
            };
            curve.setStroke(color);
            group.getChildren().add(curve);
        }
    }

    public void loadCoordinates(SSLayout ssLayout) {
        List<List<String>> sequences = ssLayout.getSequences();
        List<List<Residue>> residueList = ssLayout.getResidues();
        this.sequence.clear();
        this.chainList.clear();
        this.ssLayout = ssLayout;
        int k = 0;
        for (List<String> seq : sequences) {
            this.sequence.addAll(seq);
            for (int j = 0; j < seq.size(); j++) {
                chainList.add(k);
            }
            k++;
        }
        for (var res : residueList) {
            residues.addAll(res);
        }

        points.clear();
        double[] coords = ssLayout.getValues();
        for (int i = 0; i < coords.length; i += 2) {
            Point2D point = new Point2D(coords[i], coords[i + 1]);
            points.add(point);
        }
        setBasePairs(ssLayout.getBasePairs());
    }

    void setBasePairs(SSLayout.BasePairRecord[] basePairRecords) {
        List<Integer> bpList = new ArrayList<>();
        for (int i = 0; i < basePairRecords.length; i++) {
            int target = basePairRecords[i].end();
            if ((target >= 0) && (i < target)) {
                bpList.add(i);
                bpList.add(target);
            }
        }
        this.basePairs = new int[bpList.size()];
        for (int i = 0; i < bpList.size(); i++) {
            this.basePairs[i] = bpList.get(i);
        }
    }

    public void setConstraintPairs(List<String> constraintPairs) {
        this.constraintPairs.clear();
        this.constraintPairs.addAll(constraintPairs);
        constraintPairState = true;
    }

    public void setSSPredictor(SSPredictor ssPredictor) {
        this.ssPredictor = ssPredictor;
    }

    public void compact() {
        ssLayout.setRgWeight(2.0);
        ssLayout.setLinearWeight(linearityProp.get() / linearityScale);
        ssLayout.setOverlapWeight(2.0);
        ssLayout.refineGroups();
        loadCoordinates(ssLayout);
        drawSS();
    }

    public void expand() {
        ssLayout.setRgWeight(-5.0);
        ssLayout.setLinearWeight(linearityProp.get() / linearityScale);
        ssLayout.setOverlapWeight(2.0);
        ssLayout.refineGroups();
        loadCoordinates(ssLayout);
        drawSS();
    }

    public void autoRefine() {
        ssLayout.autoRefine();
        loadCoordinates(ssLayout);
        drawSS();
    }

    public void linear() {
        ssLayout.setRgWeight(0.0);
        ssLayout.setLinearWeight(linearityProp.get() / linearityScale);
        ssLayout.setOverlapWeight(2.0);
        ssLayout.refineGroups();
        loadCoordinates(ssLayout);
        drawSS();
    }

    public void setLinearityWeight() {
        ssLayout.setLinearWeight(linearityProp.get() / linearityScale);
        ssLayout.refineGroups();
        loadCoordinates(ssLayout);
        drawSS();
    }
    public void resetHInges() {
        ssLayout.clearHingeAngles();
        ssLayout.fillPairsNew();
        loadCoordinates(ssLayout);
        drawSS();
    }

    public void setInitAngle() {
        ssLayout.setInitAngle(initAngleProp.get());
        ssLayout.fillPairsNew();
        loadCoordinates(ssLayout);
        drawSS();
    }

    public void setAtomScale() {
        ssLayout.fillPairsNew();
        loadCoordinates(ssLayout);
        drawSS();
    }

    public void setBulgeAngle() {
        if (ssLayout != null) {
            ssLayout.setBulgeAngle(bulgeProp.get());
            ssLayout.setTerminalAngle(terminalProp.get());
            ssLayout.fillPairsNew();
            loadCoordinates(ssLayout);
            drawSS();
        }
    }
}
