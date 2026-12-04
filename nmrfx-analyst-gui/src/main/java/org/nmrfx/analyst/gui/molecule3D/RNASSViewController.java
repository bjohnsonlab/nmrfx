package org.nmrfx.analyst.gui.molecule3D;

import ai.onnxruntime.OrtException;
import atlantafx.base.theme.Styles;
import javafx.collections.FXCollections;
import javafx.collections.ObservableList;
import javafx.event.ActionEvent;
import javafx.fxml.FXML;
import javafx.fxml.Initializable;
import javafx.geometry.Insets;
import javafx.scene.control.*;
import javafx.scene.control.Button;
import javafx.scene.control.Label;
import javafx.scene.control.Menu;
import javafx.scene.control.MenuItem;
import javafx.scene.control.TextField;
import javafx.scene.layout.*;
import javafx.scene.paint.Color;
import javafx.scene.text.Font;
import javafx.stage.DirectoryChooser;
import javafx.stage.FileChooser;
import javafx.stage.Stage;
import org.controlsfx.dialog.ExceptionDialog;
import org.nmrfx.analyst.gui.molecule.MoleculeMenuActions;
import org.nmrfx.analyst.gui.molecule.SSViewer;
import org.nmrfx.analyst.models.ModelFetcher;
import org.nmrfx.analyst.peaks.PeakGenerator;
import org.nmrfx.chemistry.*;
import org.nmrfx.chemistry.io.MoleculeIOException;
import org.nmrfx.chemistry.io.Sequence;
import org.nmrfx.fxutil.Fx;
import org.nmrfx.fxutil.Fxml;
import org.nmrfx.fxutil.StageBasedController;
import org.nmrfx.peaks.Peak;
import org.nmrfx.peaks.PeakList;
import org.nmrfx.peaks.events.FreezeListener;
import org.nmrfx.processor.datasets.Dataset;
import org.nmrfx.processor.gui.PreferencesController;
import org.nmrfx.processor.gui.utils.AtomUpdater;
import org.nmrfx.processor.gui.utils.ToolBarUtils;
import org.nmrfx.processor.tools.RNAMatcher;
import org.nmrfx.project.ProjectBase;
import org.nmrfx.structure.chemistry.Molecule;
import org.nmrfx.structure.rna.*;
import org.nmrfx.utils.GUIUtils;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import java.io.File;
import java.io.IOException;
import java.net.URL;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.List;

import static org.nmrfx.analyst.gui.molecule3D.StructureCalculator.StructureMode.NUCLEIC_ACID;

public class RNASSViewController implements Initializable, StageBasedController, MolSelectionListener, FreezeListener, MoleculeListener {
    private static final Logger log = LoggerFactory.getLogger(RNASSViewController.class);
    public static final String MODEL_VERSION = "v2";
    private static final Background ERROR_BACKGROUND = new Background(new BackgroundFill(Color.ORANGE, CornerRadii.EMPTY, Insets.EMPTY));
    private Stage stage;
    SSViewer ssViewer;
    MolSceneController molSceneController;

    @FXML
    GridPane dotBracketControls;

    @FXML
    GridPane dotBracketPane;
    @FXML
    Spinner<DbnParser.DbnEntry> seqSpinner;
    @FXML
    Spinner<SecondaryStructureEntry> ssSpinner;
    @FXML
    BorderPane ssBorderPane;
    @FXML
    CheckBox ssDisplayCheckBox;
    @FXML
    Slider gammaSlider;
    @FXML
    Slider blendSlider;
    @FXML
    TextField thresholdField;
    @FXML
    Slider linearitySlider;
    @FXML
    TextField linerarityField;
    @FXML
    Slider angleSlider;
    @FXML
    TextField initAngleField;
    @FXML
    public Slider bulgeSlider;
    @FXML
    public Slider terminalSlider;
    @FXML
    public TextField bulgeField;
    @FXML
    public TextField terminalField;

    @FXML
    Slider atomScaleSlider;
    @FXML
    TextField atomScaleField;
    @FXML
    CheckMenuItem pseudoKnotCheckBox;
    @FXML
    CheckMenuItem canonicalCheckBox;
    @FXML
    CheckBox mapDisplayCheckBox;
    @FXML
    CheckBox adjustersCheckBox;
    CheckMenuItem frozenCheckBox = new CheckMenuItem("Frozen");
    CheckMenuItem activeCheckBox = new CheckMenuItem("Active");
    CheckMenuItem numbersCheckBox = new CheckMenuItem("Numbers");
    CheckMenuItem probabilitiesCheckBox = new CheckMenuItem("Probabilities");
    ToggleGroup predictionTypeGroup = new ToggleGroup();
    @FXML
    ChoiceBox<String> constraintTypeChoiceBox;
    @FXML
    MenuButton peakListMenuButton;
    @FXML
    MenuButton modeMenuButton;
    @FXML
    Label rnaSecStructureScoreLabel;

    @FXML
    ColorPicker gColorPicker;
    @FXML
    ColorPicker cColorPicker;
    @FXML
    ColorPicker aColorPicker;
    @FXML
    ColorPicker uColorPicker;
    @FXML
    ColorPicker offColorPicker;

    @FXML
    CheckBox basesOnCheckBox;
    Map<String, ColorPicker> colorPickers;
    SSPredictor ssPredictor = null;
    PeakList peakList = null;


    @FXML
    ToolBar colorBar;

    @FXML
    ToolBar atomBar;

    ToggleGroup colorGroup = new ToggleGroup();

    Map<String, Double> rnaStructureScores = new HashMap<>();
    Map<String, List<CheckBox>> atomCheckItems = new HashMap<>();
    List<CheckMenuItem> peakClassCheckItems = new ArrayList<>();
    Background defaultBackground = new Background(new BackgroundFill(Color.WHITE, CornerRadii.EMPTY, Insets.EMPTY));


    List<String> fileSecondaryStructures = new ArrayList<>();
    ObservableList<SecondaryStructureEntry> ssList = FXCollections.observableArrayList();
    ObservableList<DbnParser.DbnEntry> dbnEntries = FXCollections.observableArrayList();

    public void autoRefine(ActionEvent event) {
        ssViewer.autoRefine();
    }

    public void expand(ActionEvent event) {
        ssViewer.expand();
    }

    public void compact(ActionEvent event) {
        ssViewer.compact();
    }

    public void linear(ActionEvent event) {
        ssViewer.linear();
    }

    public void resetHinges(ActionEvent event) {
        ssViewer.resetHInges();
    }


    enum SSOrigin {
        PRED,
        FILE,
        BOTH
    }

    record SecondaryStructureEntry(String dotBracket, SSOrigin type, int pIindex, int fIndex) {
        @Override
        public String toString() {
            return switch (type) {
                case PRED -> type + ":" + pIindex;
                case FILE -> type + ":" + fIndex;
                case BOTH -> SSOrigin.PRED + ":" + pIindex + " " + SSOrigin.FILE + ":" + fIndex;
            };
        }
    }

    @Override
    public void setStage(Stage stage) {
        this.stage = stage;
    }

    public Stage getStage() {
        return stage;
    }

    public static RNASSViewController create(MolSceneController molSceneController) {
        RNASSViewController controller = Fxml.load(RNASSViewController.class, "RNASSScene.fxml")
                .withNewStage("Nucleic Acid Viewer")
                .getController();
        controller.molSceneController = molSceneController;
        controller.stage.show();
        if (Molecule.getActive() != null) {
            try {
                controller.layoutSS();
            } catch (InvalidMoleculeException e) {
                // catch exception if initial creation fails
            }
        }
        return controller;
    }

    @Override
    public void initialize(URL url, ResourceBundle rb) {
        ssViewer = new SSViewer(this);
        ssBorderPane.setCenter(ssViewer);
        ssViewer.getDrawNumbersProp().bind(numbersCheckBox.selectedProperty());
        ssViewer.getDrawProbabilitiesProp().bind(probabilitiesCheckBox.selectedProperty());
        ssViewer.getDrawAdjustersCheckBox().bind(adjustersCheckBox.selectedProperty());
        ssViewer.getShowActiveProp().bind(activeCheckBox.selectedProperty());
        constraintTypeChoiceBox.getItems().addAll("All", "Intraresidue", "Interresidue");
        constraintTypeChoiceBox.setValue("All");
        ssViewer.getConstraintTypeProp().bind(constraintTypeChoiceBox.valueProperty());


        ssViewer.getDrawMapProp().bindBidirectional(mapDisplayCheckBox.selectedProperty());
        ssViewer.getDrawSSProp().bindBidirectional(ssDisplayCheckBox.selectedProperty());
        mapDisplayCheckBox.setSelected(false);
        ssDisplayCheckBox.setSelected(true);
        ssDisplayCheckBox.setOnAction(e -> ssViewer.resizeWindow());
        mapDisplayCheckBox.setOnAction(e -> ssViewer.resizeWindow());
        GUIUtils.bindSliderField(gammaSlider, thresholdField, "#.##");
        gammaSlider.setValue(0.5);

        GUIUtils.bindSliderField(linearitySlider, linerarityField, "#.#");
        linearitySlider.setValue(1.0);
        linearitySlider.valueProperty().bindBidirectional(ssViewer.linearityProp);

        GUIUtils.bindSliderField(angleSlider, initAngleField, "#");
        angleSlider.setValue(0.0);
        angleSlider.valueProperty().bindBidirectional(ssViewer.initAngleProp);

        GUIUtils.bindSliderField(bulgeSlider, bulgeField, "#.##");
        bulgeSlider.setValue(0.1);
        bulgeSlider.valueProperty().bindBidirectional(ssViewer.bulgeProp);

        GUIUtils.bindSliderField(terminalSlider, terminalField, "#.#");
        terminalSlider.setValue(5.0);
        terminalSlider.valueProperty().bindBidirectional(ssViewer.terminalProp);

        GUIUtils.bindSliderField(atomScaleSlider, atomScaleField, "#.##");
        atomScaleSlider.setValue(0.25);
        atomScaleSlider.valueProperty().bindBidirectional(ssViewer.atomScaleProp);


        peakListMenuButton.showingProperty().addListener((a, b, c) -> {
            if (c) {
                updatePeakListMenu();
            }
        });

        updatePeakListMenu();
        modeMenuButton.getItems().add(numbersCheckBox);
        modeMenuButton.getItems().add(probabilitiesCheckBox);
        modeMenuButton.getItems().add(activeCheckBox);
        modeMenuButton.getItems().add(frozenCheckBox);
        adjustersCheckBox.setOnAction(e -> ssViewer.revertToOriginal(false));
        Menu predictionMenu = new Menu("Predictions");
        modeMenuButton.getItems().add(predictionMenu);
        RadioMenuItem hydrogenMenuItem = new RadioMenuItem("Show H-predictions");
        RadioMenuItem carbonMenuItem = new RadioMenuItem("Show C-predictions");
        hydrogenMenuItem.setToggleGroup(predictionTypeGroup);
        carbonMenuItem.setToggleGroup(predictionTypeGroup);
        hydrogenMenuItem.setSelected(true);
        carbonMenuItem.setSelected(false);
        predictionMenu.getItems().addAll(hydrogenMenuItem, carbonMenuItem);
        hydrogenMenuItem.selectedProperty().bindBidirectional(ssViewer.getHydrogenPredictionProp());

        frozenCheckBox.selectedProperty().addListener(e -> updatePeaks());

        Menu peakClassMenu = new Menu("Peak Intensities");
        modeMenuButton.getItems().add(peakClassMenu);
        String[] peakClasses = {"s", "m", "w", "vw"};
        for (String name : peakClasses) {
            CheckMenuItem menuItem = new CheckMenuItem(name);
            menuItem.setSelected(true);
            peakClassCheckItems.add(menuItem);
            peakClassMenu.getItems().add(menuItem);
            menuItem.selectedProperty().addListener(
                    (a, b, c) -> updatePeaks());
        }
        seqSpinner.setDisable(true);
        ssSpinner.setDisable(true);
        gammaSlider.valueChangingProperty().addListener((obs, wasChanging, isChanging) -> {
            if (!isChanging) {
                updateThreshold();
            }
        });
        blendSlider.valueChangingProperty().addListener((obs, wasChanging, isChanging) -> {
            if (!isChanging) {
                updateBlend();
            }
        });

        linearitySlider.valueChangingProperty().addListener((obs, wasChanging, isChanging) -> {
            if (!isChanging) {
                updateLinearity();
            }
        });
        angleSlider.valueProperty().addListener((obs, wasChanging, isChanging) -> {
            updateInitAngle();
        });
        atomScaleSlider.valueProperty().addListener((obs, wasChanging, isChanging) -> {
            updateInitAngle();
        });
        bulgeSlider.valueProperty().addListener((obs, wasChanging, isChanging) -> {
            ssViewer.setBulgeAngle();
        });
        terminalSlider.valueProperty().addListener((obs, wasChanging, isChanging) -> {
            ssViewer.setBulgeAngle();
        });
        pseudoKnotCheckBox.setOnAction(e -> updateThreshold());
        canonicalCheckBox.setOnAction(e -> updateThreshold());

        SpinnerValueFactory.ListSpinnerValueFactory<SecondaryStructureEntry> factory = new SpinnerValueFactory.ListSpinnerValueFactory<>(ssList);
        ssSpinner.setValueFactory(factory);
        ContextMenu menu = new ContextMenu();
        ssSpinner.getEditor().setContextMenu(menu);

        SpinnerValueFactory.ListSpinnerValueFactory<DbnParser.DbnEntry> seqFactory = new SpinnerValueFactory.ListSpinnerValueFactory<>(dbnEntries);
        seqSpinner.setValueFactory(seqFactory);
        ContextMenu seqMenu = new ContextMenu();
        seqSpinner.getEditor().setContextMenu(seqMenu);

        ToggleButton colorByBaseButton = new ToggleButton("Base");
        colorByBaseButton.setUserData(SSViewer.ColorMode.BASE);
        colorByBaseButton.getStyleClass().add(Styles.LEFT_PILL);

        ToggleButton colorByValueButton = new ToggleButton("Value");
        colorByValueButton.setUserData(SSViewer.ColorMode.VALUE);
        colorByValueButton.getStyleClass().add(Styles.CENTER_PILL);

        ToggleButton colorBySSType = new ToggleButton("SSType");
        colorBySSType.setUserData(SSViewer.ColorMode.SSTYPE);
        colorBySSType.getStyleClass().add(Styles.CENTER_PILL);

        ToggleButton colorByResidueButton = new ToggleButton("Residue");
        colorByResidueButton.setUserData(SSViewer.ColorMode.RESIDUE);
        colorByResidueButton.getStyleClass().add(Styles.RIGHT_PILL);
        colorGroup.selectedToggleProperty().addListener(e -> ssViewer.drawSS());

        colorGroup.getToggles().addAll(colorByBaseButton, colorBySSType, colorByValueButton, colorByResidueButton);
        colorBar.getItems().addAll(new Label("Mode:"), colorByBaseButton, colorBySSType, colorByValueButton, colorByResidueButton);
        colorGroup.selectToggle(colorByBaseButton);
        Button loadValueButton = new Button("Load Values");
        loadValueButton.setOnAction(_ -> loadColorValues(false));
        colorBar.getItems().addAll(ToolBarUtils.makeFiller(10, 10), loadValueButton);
        Button loadColorButton = new Button("Load Residue Colors");
        loadColorButton.setOnAction(_ -> loadColorValues(true));
        colorBar.getItems().addAll(ToolBarUtils.makeFiller(10, 10), loadColorButton);


        String[] atomMenuNames = {"Ribose", "Base", "Exchangeable"};
        Map<String, String[]> atomNames = new HashMap<>();
        String[] riboseAtoms = {"H1'", "H2'", "H3'", "H4'", "H5'"};
        String[] baseAtoms = {"H5", "H6", "H2", "H8"};
        String[] exchangeAtoms = {"H1", "H21", "H3", "H41", "H62"};
        atomNames.put("Ribose", riboseAtoms);
        atomNames.put("Base", baseAtoms);
        atomNames.put("Exchange", exchangeAtoms);
        for (var entry : atomNames.entrySet()) {
            String groupName = entry.getKey();
            Button atomButton = new Button(groupName);
            atomBar.getItems().add(atomButton);
            atomButton.setOnAction(e -> updateAtoms(groupName));
            atomCheckItems.put(entry.getKey(), new ArrayList<>());
            for (String name : entry.getValue()) {
                CheckBox checkBox = new CheckBox(name);
                atomCheckItems.get(entry.getKey()).add(checkBox);
                atomBar.getItems().add(checkBox);
                checkBox.selectedProperty().addListener(
                        (a, b, c) -> updateAtoms());
            }
            ToolBarUtils.makeFiller(10, 10);
        }

        colorPickers = Map.of("G", gColorPicker, "C", cColorPicker, "A", aColorPicker, "U", uColorPicker, "Off", offColorPicker);
        gColorPicker.setValue(Color.LIGHTGREEN);
        cColorPicker.setValue(Color.CYAN);
        aColorPicker.setValue(Color.ORANGE);
        uColorPicker.setValue(Color.MAGENTA);
        offColorPicker.setValue(Color.GRAY);

        for (ColorPicker colorPicker : colorPickers.values()) {
            colorPicker.setOnAction(e -> ssViewer.drawSS());
        }

        basesOnCheckBox.selectedProperty().addListener(e -> ssViewer.drawSS());
        Button pasteSeqButton = GUIUtils.pasteItemButton();
        Button openSeqButton = GUIUtils.folderOpenButton();
        dotBracketControls.add(pasteSeqButton, 1, 0);
        dotBracketControls.add(openSeqButton, 2, 0);
        Button pasteDBButton = GUIUtils.pasteItemButton();
        Button openDBButton = GUIUtils.folderOpenButton();
        dotBracketControls.add(pasteDBButton, 1, 1);
        dotBracketControls.add(openDBButton, 2, 1);
        pasteSeqButton.setOnAction(e -> handlePasteSeq());
        pasteDBButton.setOnAction(e -> handlePasteDB());
        openDBButton.setOnAction(e -> handleOpenDB());
        openSeqButton.setOnAction(e -> handleOpenSeq());
    }

    private void handlePasteSeq() {
        GUIUtils.getClipBoardText().ifPresent(text -> {
            MoleculeMenuActions.addEntity("RNA", text, "A", "A");
            try {
                layoutSS();
            } catch (InvalidMoleculeException e) {
                GUIUtils.warn("paste error", e.getMessage());
            }
        });
    }

    private void handlePasteDB() {
        GUIUtils.getClipBoardText().ifPresent(text -> {
            setDB(text);
        });
    }

    private void setDB(String text) {
        try {
            text = text.trim();
            boolean ok = updateDotBracket(text);
            if (ok) {
                Molecule mol = Molecule.getActive();
                if (mol != null) {
                    mol.setDotBracket(text);
                    layoutSS();
                }
            }

        } catch (InvalidMoleculeException e) {
            GUIUtils.warn("paste error", e.getMessage());
        }

    }

    private void handleOpenDB() {
        FileChooser fileChooser = new FileChooser();
        File file = fileChooser.showOpenDialog(null);
        if (file != null) {
            try {
                List<String> lines = Files.readAllLines(file.toPath());
                if (lines.size() > 0) {
                    setDB(lines.getFirst());
                }
            } catch (IOException e) {
                GUIUtils.warn("load error", e.getMessage());
            }
        }
    }

    private void handleOpenSeq() {
        FileChooser fileChooser = new FileChooser();
        File file = fileChooser.showOpenDialog(null);
        if (file != null) {
            Path path = file.toPath();
            Sequence seq = new Sequence();
            try {
                if (RNAConnectionTable.isValidTrainFile(path)) {
                    dbnEntries.clear();
                    dbnEntries.addAll(RNAConnectionTable.parseTrainFile(path));
                    DbnParser.DbnEntry dbnEntry = dbnEntries.getFirst();
                    MoleculeMenuActions.addEntity("RNA", dbnEntry.sequence(), dbnEntry.name(), "A");
                    setDB(dbnEntry.dotBracket());
                    setupSeqSpinner();

                } else if (RNAConnectionTable.isValidCtFile(path)) {
                    var dbnOpt = RNAConnectionTable.parseFile(path);
                    if (dbnOpt.isPresent()) {
                        DbnParser.DbnEntry dbnEntry = dbnOpt.get();
                        MoleculeMenuActions.addEntity("RNA", dbnEntry.sequence(), dbnEntry.name(), "A");
                        setDB(dbnEntry.dotBracket());
                        dbnEntries.clear();
                        dbnEntries.add(dbnEntry);
                        setupSeqSpinner();
                    }
                } else if (DbnParser.isValidDbnFile(path)) {
                    List<DbnParser.DbnEntry> fileEntries = DbnParser.parseFile(path);
                    if (!fileEntries.isEmpty()) {
                        dbnEntries.clear();
                        dbnEntries.addAll(fileEntries);
                        DbnParser.DbnEntry dbnEntry = dbnEntries.getFirst();
                        MoleculeMenuActions.addEntity("RNA", dbnEntry.sequence(), dbnEntry.name(), "A");
                        setDB(dbnEntry.dotBracket());
                        setupSeqSpinner();
                    }
                } else {
                    seq.read(file.toString());
                }
                layoutSS();
            } catch (MoleculeIOException | InvalidMoleculeException | IOException e) {
                GUIUtils.warn("load error", e.getMessage());
            }
        }
    }

    public boolean showBases() {
        return basesOnCheckBox.isSelected();
    }

    public Map<String, Color> getColors() {
        Map<String, Color> colorMap = new HashMap<>();
        if (colorPickers != null) {
            for (var entry : colorPickers.entrySet()) {
                colorMap.put(entry.getKey(), entry.getValue().getValue());
            }
            colorMap.put("T", colorMap.get("U"));
        }
        return colorMap;
    }

    public SSViewer.ColorMode getColorMode() {
        Toggle toggle = colorGroup.getSelectedToggle();
        return toggle == null ? SSViewer.ColorMode.BASE : (SSViewer.ColorMode) toggle.getUserData();
    }

    public void setColorMode(SSViewer.ColorMode colorMode) {
        for (Toggle toggleButton : colorGroup.getToggles()) {
            if (toggleButton.getUserData() == colorMode) {
                colorGroup.selectToggle(toggleButton);
                ssViewer.drawSS();
                break;
            }
        }
    }

    public void moleculeChanged(MoleculeEvent e) {
        Fx.runOnFxThread(ssViewer::drawSS);
    }

    public void scoreSecStructures(ActionEvent event) {
        RNAMatcher rnaMatcher = new RNAMatcher();
        Molecule molecule = Molecule.getActive();
        String currentDotBracket = molecule.getDotBracket();
        rnaStructureScores.clear();
        ssList.forEach(ss -> {
            molecule.setDotBracket(ss.dotBracket);
            rnaMatcher.predict();
            rnaMatcher.genPeaks();
            double score = rnaMatcher.score();
            rnaStructureScores.put(ss.dotBracket, score);
        });
        molecule.setDotBracket(currentDotBracket);
        showRNAPeakScore(currentDotBracket);
    }

    @FXML
    void loadFromFile() {
        FileChooser fileChooser = new FileChooser();
        File file = fileChooser.showOpenDialog(null);
        if (file != null) {
            try {
                List<String> lines = Files.readAllLines(file.toPath());
                storeSecondaryStructures(lines);
                updateSSChoiceBox();
            } catch (IOException e) {
                GUIUtils.warn("Error reading Secondary Structure File", e.getMessage());
            }
        }
    }

    void storeSecondaryStructures(List<String> lines) {
        fileSecondaryStructures.clear();
        for (String line : lines) {
            if (!line.isBlank()) {
                fileSecondaryStructures.add(line.trim());
            }
        }
    }

    public void selectSecStructure() {
        Molecule molecule = Molecule.getActive();
        molecule.setDotBracket(ssSpinner.getValue().dotBracket);
        RNAMatcher rnaMatcher = new RNAMatcher();
        rnaMatcher.predict();
        rnaMatcher.genPeaks();
    }

    private void updateAtoms(String name) {
        boolean anyOn = false;
        for (var menuItem : atomCheckItems.get(name)) {
            if (menuItem.isSelected()) {
                anyOn = true;
                break;

            }
        }
        for (var menuItem : atomCheckItems.get(name)) {
            menuItem.setSelected(!anyOn);
        }
    }


    private void updateAtoms() {
        List<String> atomNames = new ArrayList<>();
        for (var entry : atomCheckItems.entrySet()) {
            for (var menuItem : entry.getValue()) {
                if (menuItem.isSelected()) {
                    atomNames.add(menuItem.getText());
                }
            }
            ssViewer.updateAtoms(atomNames);
        }
    }

    @FXML
    void exportSVG() {
        ssViewer.exportSVG();
    }

    @FXML
    void layoutSS() throws InvalidMoleculeException {
        Molecule molecule = Molecule.getActive();
        if (molecule == null) {
            Alert alert = new Alert(Alert.AlertType.ERROR, "No molecule present", ButtonType.CLOSE);
            alert.showAndWait();
        } else {

            if (molecule.getDotBracket().isEmpty()) {
                initWithAllDots(molecule);
            }
            String dotBracket = molecule.getDotBracket();
            ssViewer.clearAllNodeTypes();
            if (dotBracket.isEmpty()) {
                Alert alert = new Alert(Alert.AlertType.ERROR, "No RNA present", ButtonType.CLOSE);
                alert.showAndWait();
            } else {
                updateDotBracket(dotBracket);
                SSLayout ssLayout = SSLayout.createLayout(molecule);
                ssLayout.interpVienna(molecule.getDotBracket());
                ssLayout.setBulgeAngle(ssViewer.bulgeProp.get());
                ssLayout.setTerminalAngle(ssViewer.terminalProp.get());
                ssLayout.fillPairsNew();
                ssViewer.loadCoordinates(ssLayout);
                ssViewer.drawSS();
            }
            AtomUpdater atomUpdater = new AtomUpdater(Molecule.getActive());
            Molecule.getActive().registerUpdater(atomUpdater);
            Molecule.getActive().registerAtomChangeListener(this);
        }
    }

    void initWithAllDots(Molecule molecule) {
        if (molecule != null) {
            List<List<String>> seqs = SSLayout.setupSequence(molecule);
            int nChars = 0;
            for (List<String> seq : seqs) {
                nChars += seq.size();
            }
            molecule.setDotBracket(".".repeat(Math.max(0, nChars)));
        }
    }

    public boolean updateDotBracket(String dotBracket) throws InvalidMoleculeException {
        dotBracketPane.getChildren().clear();
        Molecule molecule = Molecule.getActive();
        boolean ok = false;

        if (molecule != null) {
            List<List<String>> seqs = SSLayout.setupSequence(molecule);
            int nChars = 0;
            for (List<String> seq : seqs) {
                nChars += seq.size();
            }

            int fontSize = 12;
            Font font = Font.font(fontSize);
            int iChar = 0;
            for (List<String> seq : seqs) {
                for (String seqChar : seq) {
                    Label textItem = new Label(seqChar.substring(0, 1));
                    textItem.setFont(font);
                    dotBracketPane.add(textItem, iChar, 0);
                    iChar++;
                }
            }
            int nLeft = 0;
            int nRight = 0;
            for (int i = 0; i < dotBracket.length(); i++) {
                String dotChar = dotBracket.substring(i, i + 1);
                Label textItem = new Label(dotChar);
                textItem.setFont(font);
                final int dPos = i;
                textItem.setOnMouseClicked(e -> {
                    try {
                        toggleChar(dotBracket, dPos);
                    } catch (InvalidMoleculeException ex) {
                        log.error(ex.getMessage(), ex);
                    }
                });
                dotBracketPane.add(textItem, i, 1);
                if (dotChar.equals(")")) {
                    nRight++;
                } else if (dotChar.equals("(")) {
                    nLeft++;
                }
            }
            ok = (dotBracket.length() == nChars) && (nLeft == nRight);
            if ((dotBracket.length() == nChars) && (nLeft == nRight)) {
                dotBracketPane.setBackground(defaultBackground);
            } else {
                dotBracketPane.setBackground(ERROR_BACKGROUND);
            }

        }
        return ok;
    }

    void dotBracketFieldChanged() {
        if (true) {
            return;
        }
        try {
            String dotBracket = "";//dotBracketField.getText().trim();
            if (!dotBracket.isEmpty()) {
                boolean ok = updateDotBracket(dotBracket);
                if (ok) {
                    Molecule mol = Molecule.getActive();
                    if (mol != null) {
                        mol.setDotBracket(dotBracket);
                        layoutSS();
                    }
                }
            }
        } catch (InvalidMoleculeException ex) {
            log.error(ex.getMessage(), ex);
        }

    }

    public void toggleChar(int iPos, int jPos, boolean addPair) {
        if ((iPos < 0) || (jPos < 0) || (iPos == jPos)) {
            return;
        }
        String dotBracket = "";//dotBracketField.getText();
        if (dotBracket.isBlank()) {
            Molecule molecule = Molecule.getActive();
            dotBracket = molecule.getDotBracket();
            if (dotBracket.isBlank()) {
                initWithAllDots(molecule);
                dotBracket = Molecule.getActive().getDotBracket();
            }
        }

        int[] pairs = SSLayout.viennaToPairs(dotBracket);
        int currentI = pairs[iPos];
        if (currentI != -1) {
            pairs[currentI] = -1;
            pairs[iPos] = -1;
        }
        int currentJ = pairs[jPos];
        if (currentJ != -1) {
            pairs[currentJ] = -1;
            pairs[jPos] = -1;
        }
        if (addPair) {
            pairs[iPos] = jPos;
            pairs[jPos] = iPos;
        }
        String newDotBracket = RNADotBracketCalculator.fcfs(pairs);

        try {
            boolean ok = updateDotBracket(newDotBracket);
            if (ok) {
                Molecule mol = Molecule.getActive();
                if (mol != null) {
                    mol.setDotBracket(newDotBracket);
                    layoutSS();
                }
            }
        } catch (InvalidMoleculeException ignored) {
        }
    }

    void toggleChar(String dotBracket, int iChar) throws InvalidMoleculeException {
        int nChar = dotBracket.length();
        char leftChar = iChar > 0 ? dotBracket.charAt(iChar - 1) : '(';
        char rightChar = iChar < nChar - 1 ? dotBracket.charAt(iChar + 1) : '_';
        char dChar = dotBracket.charAt(iChar);
        char newChar;
        switch (dChar) {
            case '(':
                newChar = ')';
                break;
            case ')':
                newChar = '.';
                break;
            case '.':
                if (leftChar == '(') {
                    newChar = '(';
                } else if (rightChar == ')') {
                    newChar = ')';
                } else if (iChar < (nChar / 2)) {
                    newChar = '(';
                } else {
                    newChar = ')';
                }
                break;
            default:
                newChar = '.';
        }
        setDotBracketChar(dotBracket, iChar, newChar);
    }

    void setDotBracketChar(String dotBracket, int iChar, char newChar) throws InvalidMoleculeException {
        StringBuilder newDotBracket = new StringBuilder(dotBracket);
        newDotBracket.setCharAt(iChar, newChar);
        boolean ok = updateDotBracket(newDotBracket.toString());
        if (ok) {
            Molecule mol = Molecule.getActive();
            if (mol != null) {
                mol.setDotBracket(newDotBracket.toString());
                layoutSS();
            }
        }

    }

    @FXML
    void ssFrom3D() throws InvalidMoleculeException {
        Molecule molecule = Molecule.getActive();
        if (molecule == null) {
            Alert alert = new Alert(Alert.AlertType.ERROR, "No molecule present", ButtonType.CLOSE);
            alert.showAndWait();
        } else {
            char[] vienna = RNAAnalysis.getViennaSequence(molecule);
            String newDotBracket = new String(vienna);
            molecule.setDotBracket(newDotBracket);

            if (molecule.getDotBracket().isEmpty()) {
                initWithAllDots(molecule);
            }
            String dotBracket = molecule.getDotBracket();
            if (dotBracket.isEmpty()) {
                Alert alert = new Alert(Alert.AlertType.ERROR, "No RNA present", ButtonType.CLOSE);
                alert.showAndWait();
            } else {
                updateDotBracket(dotBracket);
                SSLayout ssLayout = SSLayout.createLayout(molecule);
                ssLayout.interpVienna(molecule.getDotBracket());
                ssLayout.fillPairsNew();

                ssViewer.loadCoordinates(ssLayout);
                ssViewer.drawSS();
            }
        }
    }

    public void clearSS() {
        dotBracketPane.getChildren().clear();
        ssViewer.clear();
        //  dotBracketField.clear();
    }

    @FXML
    private void ssTo3D() {
        molSceneController.structureCalculator.setMode(NUCLEIC_ACID);
        molSceneController.calcStructure();
    }


    boolean fetchSSModel() {
        try {
            DirectoryChooser directoryChooser = new DirectoryChooser();
            File outDirectory = directoryChooser.showDialog(null);
            if (outDirectory != null) {
                String modelName = "rna_bp_" + MODEL_VERSION;
                ModelFetcher.fetch(outDirectory.toPath(), modelName);
                Path path = outDirectory.toPath().resolve(modelName);
                PreferencesController.setRNAModelDirectory(path.toString());
                SSPredictor.setModelFile(path.toString());
                return true;
            }
        } catch (IOException e) {
            ExceptionDialog exceptionDialog = new ExceptionDialog(e);
            exceptionDialog.showAndWait();
        }
        return false;
    }

    boolean browseOrFetch(boolean noModelDir) {
        String message = noModelDir ? "No Model Set" : "Wrong Model Version";
        String[] choices = {"Browse", "Fetch"};
        int iChoice = GUIUtils.getResponse(message, choices);
        if (iChoice == 0) {
            return false;
        }
        if (iChoice == 1) {
            DirectoryChooser directoryChooser = new DirectoryChooser();
            directoryChooser.setTitle("Choose a model version: " + MODEL_VERSION);
            File file = directoryChooser.showDialog(null);
            if (file == null) {
                return false;
            } else {
                if (!file.toString().endsWith(MODEL_VERSION)) {
                    GUIUtils.warn("RNA Model", "Must be version: " + MODEL_VERSION);
                    return false;
                }
                PreferencesController.setRNAModelDirectory(file.toString());
                SSPredictor.setModelFile(file.toString());
            }
        } else {
            return fetchSSModel();
        }
        return true;
    }

    @FXML
    private void seqTo2D() {
        Molecule molecule = Molecule.getActive();
        if (molecule != null) {
            ssPredictor = new SSPredictor();
            String rnaModelDir = PreferencesController.getRNAModelDirectory();
            boolean noModelDir = rnaModelDir.isEmpty();
//            if (noModelDir || !rnaModelDir.endsWith(MODEL_VERSION)) {
//                if (!browseOrFetch(noModelDir)) {
//                    return;
//                }
//            } else {
//                SSPredictor.setModelFile(rnaModelDir);
//            }
//            if (!ssPredictor.hasValidModelFile() && !browseOrFetch(false)) {
//                return;
//            }
            StringBuilder seqBuilder = new StringBuilder();
            for (Polymer polymer : molecule.getPolymers()) {
                if (polymer.isRNA()) {
                    for (Residue residue : polymer.getResidues()) {
                        seqBuilder.append(residue.getName());
                    }
                }
            }
            String sequence = seqBuilder.toString();
            try {
                double gamma = gammaSlider.getValue();
                double threshold = 0.05;
                double blend = blendSlider.getValue();
                ssPredictor.predictTorch(sequence, threshold, blend);
                ssViewer.setSSPredictor(ssPredictor);
                ssPredictor.maximumMatch(0.05, gamma);

                updateSSChoiceBox();
                showSS(ssList.getFirst());
            } catch (IllegalArgumentException | InvalidMoleculeException e) {
                ExceptionDialog exceptionDialog = new ExceptionDialog(e);
                exceptionDialog.showAndWait();
            } catch (OrtException e) {
                throw new RuntimeException(e);
            }
        }
    }

    void updateThreshold() {
        if ((ssPredictor != null) && !gammaSlider.isValueChanging()) {
            double gamma = gammaSlider.getValue();
            if (true) {
                ssPredictor.maximumMatch(0.05, gamma);
            } else {
                double blend = blendSlider.getValue();
                ssPredictor.updateBasePairs(gamma, pseudoKnotCheckBox.isSelected(),
                        canonicalCheckBox.isSelected(), blend);
                ssPredictor.bipartiteMatch(gamma, 0.1, 20);

            }
            updateSSChoiceBox();
            try {
                showSS(ssList.getFirst());
            } catch (IllegalArgumentException | InvalidMoleculeException e) {
                ExceptionDialog exceptionDialog = new ExceptionDialog(e);
                exceptionDialog.showAndWait();
            }

        }
    }

    void updateBlend() {
        if ((ssPredictor != null) && !blendSlider.isValueChanging()) {
            double blend = blendSlider.getValue();
            double gamma = gammaSlider.getValue();
            ssPredictor.updateBasePairs(gamma, pseudoKnotCheckBox.isSelected(),
                    canonicalCheckBox.isSelected(), blend);
        }
        updateSSChoiceBox();
        try {
            showSS(ssList.getFirst());
        } catch (IllegalArgumentException | InvalidMoleculeException e) {
            ExceptionDialog exceptionDialog = new ExceptionDialog(e);
            exceptionDialog.showAndWait();
        }
    }

    void updateSSChoiceBox() {
        ssList.clear();
        Set<String> commonEntries = new HashSet<>();
        if (ssPredictor != null) {
            int n = ssPredictor.getNExtents();
            for (int i = 0; i < n; i++) {
                SSPredictor.BasePairsMatching basePairsMatching = ssPredictor.getExtentBasePairs(i);
                String dotBracket = ssPredictor.getDotBracket(basePairsMatching.basePairsSet());
                int fileIndex = fileSecondaryStructures.indexOf(dotBracket);
                SSOrigin origin = fileIndex != -1 ? SSOrigin.BOTH : SSOrigin.PRED;
                SecondaryStructureEntry secondaryStructureEntry = new SecondaryStructureEntry(dotBracket, origin, i, fileIndex);
                ssList.add(secondaryStructureEntry);
                if (fileIndex != -1) {
                    commonEntries.add(dotBracket);
                }
            }
        }
        int i = 0;
        for (String dotBracket : fileSecondaryStructures) {
            if (!commonEntries.contains(dotBracket)) {
                SecondaryStructureEntry secondaryStructureEntry = new SecondaryStructureEntry(dotBracket, SSOrigin.FILE, -1, i);
                ssList.add(secondaryStructureEntry);
            }
            i++;
        }
        ssSpinner.getEditor().getContextMenu().getItems().clear();
        for (SecondaryStructureEntry secondaryStructureEntry : ssList) {
            MenuItem item = new MenuItem(secondaryStructureEntry.toString());
            item.setOnAction(e -> ssSpinner.getValueFactory().setValue(secondaryStructureEntry));
            ssSpinner.getEditor().getContextMenu().getItems().add(item);
        }
        ssSpinner.getValueFactory().setValue(ssList.getFirst());
        ssSpinner.setDisable(false);
        ssSpinner.getValueFactory().valueProperty().addListener(e -> showSelectedSS());
    }

    void setupSeqSpinner() {
        seqSpinner.setDisable(true);
        seqSpinner.getEditor().getContextMenu().getItems().clear();
        seqSpinner.getEditor().setOnContextMenuRequested(e -> updateSeqContextMenu());
        seqSpinner.getValueFactory().setValue(dbnEntries.getFirst());
        seqSpinner.setDisable(false);
        seqSpinner.getValueFactory().valueProperty().addListener(e -> showSelectedSeq());

    }

    void updateSeqContextMenu() {
        seqSpinner.getEditor().getContextMenu().getItems().clear();
        for (DbnParser.DbnEntry dbnEntry : dbnEntries) {
            MenuItem item = new MenuItem(dbnEntry.name());
            item.setOnAction(e -> seqSpinner.getValueFactory().setValue(dbnEntry));
            seqSpinner.getEditor().getContextMenu().getItems().add(item);
        }
    }

    void showSelectedSeq() {
        DbnParser.DbnEntry dbnEntry = seqSpinner.getValue();
        MoleculeFactory.clearAllMolecules();
        MoleculeMenuActions.addEntity("RNA", dbnEntry.sequence(), dbnEntry.name(), "A");
        setDB(dbnEntry.dotBracket());
    }

    void showSelectedSS() {
        SecondaryStructureEntry secondaryStructureEntry = ssSpinner.getValue();
        if (secondaryStructureEntry != null) {
            try {
                showSS(secondaryStructureEntry);
                showRNAPeakScore(secondaryStructureEntry.dotBracket);
            } catch (InvalidMoleculeException ignored) {
            }
        }
    }

    void showRNAPeakScore(String dotBracket) {
        if (rnaStructureScores.containsKey(dotBracket)) {
            rnaSecStructureScoreLabel.setText(String.format("Peak Match Score: %.2f", rnaStructureScores.get(dotBracket)));
        }
    }

    void showSS(SecondaryStructureEntry secondaryStructureEntry) throws InvalidMoleculeException {
        Molecule molecule = Molecule.getActive();
        if (molecule != null) {
            final String dotBracket;
            if ((ssPredictor != null) && (secondaryStructureEntry.type == SSOrigin.PRED || secondaryStructureEntry.type == SSOrigin.BOTH)) {
                Set<BasePairProbability> basePairsExt = ssPredictor.getExtentBasePairs(secondaryStructureEntry.pIindex).basePairsSet();
                dotBracket = ssPredictor.getDotBracket(basePairsExt);
            } else {
                dotBracket = secondaryStructureEntry.dotBracket;
            }
            molecule.setDotBracket(dotBracket);
            layoutSS();
        }
    }

    @FXML
    private void zoomIn() {
        ssViewer.zoom(1.05);
    }

    @FXML
    private void zoomOut() {
        ssViewer.zoom(0.95);

    }

    public void updatePeakListMenu() {
        peakListMenuButton.getItems().clear();

        for (String peakListName : ProjectBase.getActive().getPeakListNames()) {
            MenuItem menuItem = new MenuItem(peakListName);
            menuItem.setOnAction(e -> {
                PeakList peakList1 = PeakList.get(peakListName);
                if (peakList1.getNDim() == 2) {
                    setPeakList(peakListName);
                }
            });
            peakListMenuButton.getItems().add(menuItem);
        }
    }

    void setPeakList(String peakListName) {
        peakList = PeakList.get(peakListName);
        PeakList.registerFreezeListener(this);
        updatePeaks();
    }

    void updatePeaks() {
        Set<String> peakClasses = new HashSet<>();
        for (var menuItem : peakClassCheckItems) {
            if (menuItem.isSelected()) {
                peakClasses.add(menuItem.getText());
            }
        }
        double exponent = PeakGenerator.EXPONENT;

        if (peakList != null) {
            List<String> constraintPairs = new ArrayList<>();
            boolean onlyFrozen = frozenCheckBox.isSelected();
            if (peakList.valid()) {
                double max = Double.NEGATIVE_INFINITY;
                for (Peak peak : peakList.peaks()) {
                    if (peak.getIntensity() > max) {
                        max = peak.getIntensity();
                    }
                }
                for (Peak peak : peakList.peaks()) {
                    boolean frozen1 = peak.getPeakDim(0).isFrozen();
                    boolean frozen2 = peak.getPeakDim(1).isFrozen();
                    if (!onlyFrozen || (frozen1 && frozen2)) {
                        String name1 = peak.getPeakDim(0).getLabel();
                        String name2 = peak.getPeakDim(1).getLabel();
                        if (!name1.isEmpty() && !name2.isEmpty()) {
                            String intMode = getIntensityMode(peak, exponent);
                            if (peakClasses.contains(intMode)) {
                                constraintPairs.add(name1);
                                constraintPairs.add(name2);
                                constraintPairs.add(intMode);
                            }
                        }
                    }
                }
                String datasetName = peakList.getDatasetName();
                if ((datasetName != null) && !datasetName.isEmpty() && (Molecule.getActive() != null)) {
                    Dataset dataset = Dataset.getDataset(datasetName);
                    if (dataset != null) {
                        String labelScheme = dataset.getProperty("labelScheme");
                        RNALabels rnaLabels = new RNALabels();
                        rnaLabels.parseSelGroups(Molecule.getActive(), labelScheme);
                    }
                }
            }
            ssViewer.setConstraintPairs(constraintPairs);
            ssViewer.drawSS();
        }
    }

    private String getIntensityMode(Peak peak, double exponent) {
        double intensity = peak.getIntensity();
        double normIntensity = intensity / peakList.getScale();
        double distance = Math.exp(-1.0 / exponent * Math.log(normIntensity));
        String intMode;
        if (distance < 2.8) {
            intMode = "s";
        } else if (distance < 3.8) {
            intMode = "m";
        } else if (distance < 5.0) {
            intMode = "w";
        } else {
            intMode = "vw";
        }
        return intMode;
    }

    @Override
    public void freezeHappened(Peak peak, boolean state) {
        if (frozenCheckBox.isSelected() && peak.getPeakList() == peakList) {
            updatePeaks();
        }
    }

    void updateLinearity() {
        if ((ssPredictor != null) && !linearitySlider.isValueChanging()) {
            ssViewer.setLinearityWeight();
        }
    }

    void updateInitAngle() {
        ssViewer.setInitAngle();
    }

    boolean parseValueLines(Molecule molecule, List<String> lines, boolean colorMode) {
        boolean header = false;
        String sepChar = " +";
        int resField = -1;
        int valueField = -1;
        int colorField = -1;
        for (String line : lines) {
            if (!header) {
                if (line.contains("\t")) {
                    sepChar = "\t";
                }
                String[] fields = line.split(sepChar);
                int i = 0;
                for (String field : fields) {
                    if (field.equalsIgnoreCase("residue")) {
                        resField = i;
                    } else if (field.equalsIgnoreCase("value")) {
                        valueField = i;
                    } else if (field.equalsIgnoreCase("color")) {
                        colorField = i;
                    }
                    i++;
                }
                if (resField == -1) {
                    GUIUtils.warn("Value/Color reader", "No residue field");
                    return false;
                }
                if ((valueField == -1) && !colorMode) {
                    GUIUtils.warn("Value reader", "No value field");
                    return false;
                }
                if ((colorField == -1) && colorMode) {
                    GUIUtils.warn("Color reader", "No color field");
                    return false;
                }
                header = true;
            } else {
                String[] fields = line.split(sepChar);
                String resNum = fields[resField];
                Residue residue = molecule.getPolymers().getFirst().getResidue(resNum);

                if (colorMode) {
                    Color color = Color.valueOf(fields[colorField]);
                    residue.setPropertyObject("color", color);
                } else {
                    double value = Double.parseDouble(fields[valueField]);
                    residue.setPropertyObject("value", value);
                }
            }
        }
        return true;
    }

    void loadColorValues(boolean colorMode) {
        Molecule molecule = Molecule.getActive();
        FileChooser fileChooser = new FileChooser();
        File file = fileChooser.showOpenDialog(null);
        if (file != null) {
            try {
                List<String> lines = Files.readAllLines(file.toPath());
                boolean ok = parseValueLines(molecule, lines, colorMode);
                if (ok) {
                    setColorMode(colorMode ? SSViewer.ColorMode.RESIDUE : SSViewer.ColorMode.VALUE);
                }
            } catch (IOException e) {
                ExceptionDialog exceptionDialog = new ExceptionDialog(e);
                exceptionDialog.showAndWait();
            }

        }
    }
}