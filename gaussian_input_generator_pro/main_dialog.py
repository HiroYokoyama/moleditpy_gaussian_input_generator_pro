import json
import logging
import math
import os
import re

from PySide6 import QtCore
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QFont, QKeySequence, QPalette, QShortcut
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QSpinBox,
    QTextEdit,
    QVBoxLayout,
    QWidget,
)
from rdkit import Chem  # noqa: F401 - input_loading takes it from here
from rdkit.Chem import rdMolTransforms

from . import PLUGIN_NAME, PLUGIN_VERSION, SETTINGS_FILE, cluster_link, oniom
from .constants import TAIL_TEMPLATES
from .highlighter import GaussianSyntaxHighlighter
from .input_loading import (
    InputLoadingMixin,
    checkpoint_geometry,
    coordinate_units,
    coordinates_for_route,
    write_input,
)
from .keyword_builder import GaussianRouteBuilderDialog, parse_modredundant_line
from .oniom_dialog import OniomLayerDialog

try:
    from .cell_model import structure_warnings
    from .elements import atomic_number
    from .structure_panel import (
        MOLECULE_CELLS,
        StructurePanel,
        find_cif_viewer_widget,
    )
except Exception as _exc:  # shared periodic modules not materialized
    logging.warning("Periodic structure panel unavailable: %s", _exc)
    StructurePanel = None
    find_cif_viewer_widget = None
from .wheel_guard import install_wheel_guard

# A Gaussian PBC job is a DFT calculation on every atom in the cell; past
# this many atoms the input is not a plausible job, only a runaway
# supercell. (The shared cell model's own 100,000-atom limit stays as the
# last-resort guard for the other periodic generators.)
_MAX_PBC_ATOMS = 10_000

# Every copy in a supercell counts, so neither number has a small limit.
_MAX_CHARGE = 99_999

# Priority order used for auto-suffix detection (first match wins).
_AUTO_SUFFIX_RULES = [
    ("-ts", lambda kw: "OPT=(TS" in kw or "OPT=TS" in kw),
    ("-irc", lambda kw: "IRC" in kw),
    ("-scan", lambda kw: "MODREDUNDANT" in kw),
    ("-opt", lambda kw: re.search(r"\bOPT\b", kw) is not None),
    ("-freq", lambda kw: re.search(r"\bFREQ\b", kw) is not None),
    ("-td", lambda kw: re.search(r"\bTD\b", kw) is not None or "TD=" in kw),
    ("-nmr", lambda kw: "NMR" in kw),
    ("-sp", lambda kw: True),
]


# Degrees from 0/180 within which a Z-matrix reference angle is treated as
# collinear. Below that the three atoms defining the dihedral's plane are on a
# line, so the dihedral carries no information.
# Pop=NBORead / NBO6Read / NBO7Read, alone or inside a Pop=(...) option list.
_NBO_READ_RE = re.compile(r"POP\s*=\s*\(?[^)\s]*\bNBO[67]?READ\b")

_ZM_LINEAR_TOL_DEG = 8.0

# What the Job Manager plugin's relay feature looks for and replaces with a
# resolved filename at submit time -- see that plugin's structure_relay.py.
# Editable and saveable per-user because the extension has to match whatever
# the source job actually wrote, which this plugin has no way to know.
DEFAULT_RELAY_TAG = "[prevfile:.chk]"


def _zm_well_conditioned(angle_deg: float) -> bool:
    """True when *angle_deg* defines a usable Z-matrix reference plane."""
    return _ZM_LINEAR_TOL_DEG < angle_deg < 180.0 - _ZM_LINEAR_TOL_DEG


def _is_ghost_symbol(symbol: str) -> bool:
    """Bq, El-Bq (Gaussian) and El: (ORCA) carry basis functions, no electrons."""
    s = symbol.strip()
    return s.endswith(":") or s.upper() == "BQ" or s.upper().endswith("-BQ")


def _atom_symbol(atom) -> str:
    """The symbol for a Gaussian coordinate line.

    The shared ``custom_symbol`` property may hold ORCA's ghost notation
    ("H:", written by XYZ Editor or NICS Placer's ORCA option); Gaussian
    spells the same ghost "H-Bq".
    """
    if atom.HasProp("custom_symbol"):
        symbol = atom.GetProp("custom_symbol").strip()
    elif atom.GetSymbol() == "*":
        # The host keeps the label of a ghost or dummy row of an XYZ file here.
        symbol = (
            atom.GetProp("xyz_original_symbol").strip()
            if atom.HasProp("xyz_original_symbol")
            else "*"
        )
        if not (_is_ghost_symbol(symbol) and symbol != ":") and symbol.upper() != "X":
            raise ValueError(
                f"Atom {atom.GetIdx() + 1} ({symbol}) is no element. Name it Bq, "
                "a ghost such as H-Bq, or X."
            )
    else:
        return atom.GetSymbol()
    if symbol.endswith(":") and len(symbol) > 1:
        return symbol[:-1] + "-Bq"
    return symbol


def _electron_count(mol, charge: int) -> int:
    """Electrons of the neutral-minus-charge system, ghosts excluded."""
    protons = 0
    for atom in mol.GetAtoms():
        if atom.HasProp("custom_symbol") and _is_ghost_symbol(
            atom.GetProp("custom_symbol")
        ):
            continue
        protons += atom.GetAtomicNum()
    return protons - charge


def _int_set(values):
    """Non-negative integers from a saved list, skipping bad entries."""
    result = set()
    for value in values or []:
        try:
            idx = int(value)
        except (TypeError, ValueError):
            continue
        if idx >= 0:
            result.add(idx)
    return result


# ModRedundant lines the builder has no row for: wildcards, other action codes
# (add, activate, remove, Hessian element), or no coordinate type.
_MODRED_OTHER_RE = re.compile(
    r"^\s*(?:[XBADL]\s+)?(?:\*|\d+)(?:\s+(?:\*|-?\d+)){0,3}(?:\s+[-+]?\d*\.\d*)?"
    r"\s+(?:[ABFKRD]|H\s+\S+|S\s+\d+\s+\S+)\s*$"
    r"|^\s*[XBADL](?:\s+(?:\*|\d+)){2,4}\s*$",
    re.IGNORECASE,
)


def _tail_sections(text):
    """The tail as [lines, number of blank lines after them] sections."""
    sections = []
    for line in text.splitlines():
        if not line.strip():
            if sections:
                sections[-1][1] += 1
        elif sections and not sections[-1][1]:
            sections[-1][0].append(line)
        else:
            sections.append([[line], 0])
    return sections


def _modredundant_misplaced(text):
    """True when constraint lines stand inside a basis set or $NBO section."""
    return any(
        any(parse_modredundant_line(line) for line in lines)
        and any(
            line.strip() == "****" or line.strip().startswith("$") for line in lines
        )
        for lines, _blanks in _tail_sections(text)
    )


def _tail_with_modredundant(text, new_lines, connectivity=False):
    """The tail with *new_lines* as its ModRedundant section.

    Gaussian reads that section after the connectivity and before the basis
    set and $NBO, each closed by a blank line.
    """
    block, rest = [], []
    for lines, blanks in _tail_sections(text):
        others = [line for line in lines if not parse_modredundant_line(line)]
        same_section = [
            line
            for line in others
            if _MODRED_OTHER_RE.match(line) or line.lstrip().startswith("!")
        ]
        if len(same_section) == len(others) and (
            len(others) < len(lines)
            or any(_MODRED_OTHER_RE.match(line) for line in others)
        ):
            block.extend(others)
        elif others:
            rest.append((others, blanks))
    block.extend(new_lines)
    if all(line.lstrip().startswith("!") for line in block):
        block = []
    if block:
        rest.insert(1 if connectivity and rest else 0, (block, 1))
    out = []
    for index, (lines, blanks) in enumerate(rest):
        out.extend(lines)
        if index < len(rest) - 1:
            out.extend([""] * max(1, blanks))
    return "\n".join(out) + "\n" if out else ""


class _CrystalAtom:
    """A crystal's atom for the charge and electron count: neutral, closed shell."""

    def __init__(self, element):
        self._number = atomic_number(element) or 0

    def GetAtomicNum(self):
        return self._number

    def GetFormalCharge(self):
        return 0

    def GetNumRadicalElectrons(self):
        return 0

    def HasProp(self, _name):
        return False


class _CellAtoms:
    """The atoms of a periodic cell, each copy counted, read like a molecule."""

    def __init__(self, atoms):
        self._atoms = atoms

    def GetAtoms(self):
        return self._atoms


def _charge_signature(mol):
    """What calc_initial_charge_mult reads; a change means recompute."""
    return tuple(
        (
            a.GetAtomicNum(),
            a.GetFormalCharge(),
            a.GetNumRadicalElectrons(),
            a.GetProp("custom_symbol") if a.HasProp("custom_symbol") else "",
        )
        for a in mol.GetAtoms()
    )


class GaussianSetupDialogPro(QDialog, InputLoadingMixin):
    INPUT_KIND = "gaussian"
    """
    Gaussian Input Generator Pro
    """

    def __init__(
        self,
        parent=None,
        mol=None,
        filename=None,
        persistent_settings=None,
        mark_modified=None,
        get_molecule=None,
        display_molecule=None,
        context=None,
    ):
        QDialog.__init__(self, parent)
        self.main_window = parent
        self.oniom_high = set()
        self.oniom_medium = set()
        # The atoms the layers were assigned on; None until the first use.
        self._oniom_elements = None
        self._oniom_shown_stale = False
        self.oniom_layer_dialog = None
        self._layer_colors_on = False
        self._colored_atoms = set()
        self.setWindowTitle(f"{PLUGIN_NAME} v{PLUGIN_VERSION}")
        self.resize(1240, 860)
        self.setMinimumSize(1080, 700)
        self.setWindowFlags(self.windowFlags() | Qt.WindowType.WindowMinMaxButtonsHint)
        self.setSizeGripEnabled(True)
        self.mol = mol
        self.filename = filename
        self.persistent_settings = persistent_settings
        self.mark_modified = mark_modified
        self.get_molecule = get_molecule
        self.display_molecule = display_molecule
        self.context = context
        saved_text = (persistent_settings or {}).get("input_text")
        saved_charge_mult = (persistent_settings or {}).get("generated_charge_mult")
        self._text_override = False
        self.current_inp_file = None  # path of the .gjf file last saved/opened
        self._saved_inp_content = None  # content at last save (for dirty detection)
        self._current_content = ""  # cached output of the most recent generate
        self.ui_ready = False
        self.setup_ui()
        ctrl_s = QShortcut(QKeySequence.StandardKey.Save, self)
        ctrl_s.activated.connect(self._on_ctrl_s)
        self.load_presets_from_file()
        self.load_persistent_settings()
        self.calc_initial_charge_mult()
        self._restore_generated_charge_mult(saved_charge_mult)
        self.ui_ready = True
        if isinstance(saved_text, str):
            self.restore_input_text(saved_text, restore_structure=False)
        else:
            self.update_preview()

    # ------------------------------------------------------------------
    # UI construction
    # ------------------------------------------------------------------

    def setup_ui(self):
        main_layout = QVBoxLayout()
        file_actions = QHBoxLayout()
        file_actions.addStretch()
        self.load_btn = QPushButton("Load Input File...")
        self.load_btn.clicked.connect(self.load_input_file)
        file_actions.addWidget(self.load_btn)
        main_layout.addLayout(file_actions)

        content_layout = QHBoxLayout()

        # --- Left Side: Settings (Scrollable) ---
        scroll_area = QScrollArea()
        scroll_area.setWidgetResizable(True)
        scroll_area.setMinimumWidth(580)
        scroll_area.setFrameShape(QScrollArea.Shape.NoFrame)

        settings_container = QWidget()
        self.input_settings_widget = settings_container
        settings_layout = QVBoxLayout(settings_container)

        # --- Preset Management ---
        preset_group = QGroupBox("Preset Management")
        preset_layout = QHBoxLayout()
        self.preset_combo = QComboBox()
        self.preset_combo.currentIndexChanged.connect(self.apply_selected_preset)
        preset_layout.addWidget(QLabel("Preset:"))
        preset_layout.addWidget(self.preset_combo, 1)
        self.btn_save_preset = QPushButton("Save New...")
        self.btn_save_preset.clicked.connect(self.save_preset_dialog)
        preset_layout.addWidget(self.btn_save_preset)
        self.btn_del_preset = QPushButton("Delete")
        self.btn_del_preset.clicked.connect(self.delete_preset)
        preset_layout.addWidget(self.btn_del_preset)
        preset_group.setLayout(preset_layout)
        settings_layout.addWidget(preset_group)

        # --- Title ---
        title_group = QGroupBox("Title")
        title_layout = QVBoxLayout()
        self.comment_edit = QLineEdit(
            "Generated by MoleditPy Gaussian Input Generator Pro Plugin"
        )
        self.comment_edit.textChanged.connect(self.update_preview)
        title_layout.addWidget(self.comment_edit)
        title_group.setLayout(title_layout)
        settings_layout.addWidget(title_group)

        # --- Link 0 ---
        link0_group = QGroupBox("Link 0 Commands")
        link0_layout = QFormLayout()

        res_h1 = QHBoxLayout()
        self.nproc_spin = QSpinBox()
        self.nproc_spin.setRange(1, 128)
        self.nproc_spin.setValue(4)
        self.nproc_spin.valueChanged.connect(self.update_preview)
        btn_auto_proc = QPushButton("Auto")
        btn_auto_proc.setFixedWidth(50)
        btn_auto_proc.clicked.connect(self.auto_detect_nproc)
        res_h1.addWidget(self.nproc_spin)
        res_h1.addWidget(btn_auto_proc)
        link0_layout.addRow("Processors (%nprocshared):", res_h1)

        res_h2 = QHBoxLayout()
        self.mem_spin = QSpinBox()
        self.mem_spin.setRange(1, 999999)
        self.mem_spin.setValue(4)
        self.mem_spin.valueChanged.connect(self.update_preview)
        self.mem_unit = QComboBox()
        self.mem_unit.addItems(["GB", "MB", "MW"])
        self.mem_unit.currentIndexChanged.connect(self.update_preview)
        btn_auto_mem = QPushButton("Auto")
        btn_auto_mem.setFixedWidth(50)
        btn_auto_mem.clicked.connect(self.auto_detect_mem)
        res_h2.addWidget(self.mem_spin)
        res_h2.addWidget(self.mem_unit)
        res_h2.addWidget(btn_auto_mem)
        link0_layout.addRow("Memory (%mem):", res_h2)

        self.chk_edit = QLineEdit()
        self.chk_edit.setPlaceholderText("auto-generated from filename")
        self.chk_edit.textChanged.connect(self.update_preview)
        link0_layout.addRow("Checkpoint (%chk):", self.chk_edit)

        self.oldchk_edit = QLineEdit()
        self.oldchk_edit.setPlaceholderText("optional %oldchk source")
        self.oldchk_edit.textChanged.connect(self.update_preview)
        link0_layout.addRow("Old Checkpoint (%oldchk):", self.oldchk_edit)

        # Job Manager relay tag: fills %oldchk above with a tag the Job
        # Manager plugin resolves to a filename at submit time, once the
        # source job you pick there has produced it, instead of a literal
        # name typed here that has to be guessed correct in advance.
        relay_outer = QVBoxLayout()
        self.relay_tag_cb = QCheckBox("Use Job Manager relay tag")
        self.relay_tag_cb.setToolTip(
            "This is a Job Manager plugin tag. Fill %oldchk above with it "
            "instead of a literal filename -- Job Manager replaces it with "
            "the resolved filename when this input is submitted through "
            "that plugin; pick the source job there, not here."
        )
        self.relay_tag_cb.toggled.connect(self._on_relay_tag_toggled)
        relay_outer.addWidget(self.relay_tag_cb)

        relay_settings_row = QHBoxLayout()
        self.relay_tag_edit = QLineEdit(DEFAULT_RELAY_TAG)
        self.relay_tag_edit.setToolTip(
            "This is a Job Manager plugin tag. The extension has to match "
            "whatever the source job actually writes -- this plugin has no "
            "way to know that."
        )
        self.relay_tag_edit.textChanged.connect(self._on_relay_tag_text_changed)
        relay_settings_row.addWidget(self.relay_tag_edit, 1)
        self.relay_tag_save_btn = QPushButton("Save as Default")
        self.relay_tag_save_btn.setToolTip(
            "Remember this Job Manager plugin tag for new documents."
        )
        self.relay_tag_save_btn.clicked.connect(self._save_relay_tag_default)
        relay_settings_row.addWidget(self.relay_tag_save_btn)
        self.relay_tag_settings_widget = QWidget()
        self.relay_tag_settings_widget.setLayout(relay_settings_row)
        self.relay_tag_settings_widget.setVisible(False)
        relay_outer.addWidget(self.relay_tag_settings_widget)

        relay_widget = QWidget()
        relay_widget.setLayout(relay_outer)
        link0_layout.addRow("Job Manager relay:", relay_widget)

        link0_group.setLayout(link0_layout)
        settings_layout.addWidget(link0_group)

        # --- Route ---
        kw_group = QGroupBox("Route Section (#)")
        kw_layout = QVBoxLayout()
        kw_h_layout = QHBoxLayout()
        self.keywords_edit = QTextEdit(
            "#P B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ Opt Freq"
        )
        self.keywords_edit.setFixedHeight(70)
        self.keywords_edit.textChanged.connect(self.update_preview)
        self.kw_highlighter = GaussianSyntaxHighlighter(self.keywords_edit.document())
        self.btn_route = QPushButton("Builder...")
        self.btn_route.clicked.connect(self.open_keyword_builder)
        kw_h_layout.addWidget(self.keywords_edit)
        kw_h_layout.addWidget(self.btn_route)
        kw_layout.addWidget(QLabel("Route:"))
        kw_layout.addLayout(kw_h_layout)
        kw_group.setLayout(kw_layout)
        settings_layout.addWidget(kw_group)

        # --- Molecular Specification ---
        mol_group = QGroupBox("Molecular Specification")
        mol_layout = QHBoxLayout()
        self.charge_spin = QSpinBox()
        self.charge_spin.setRange(-_MAX_CHARGE, _MAX_CHARGE)
        self.charge_spin.valueChanged.connect(self.validate_charge_mult)
        self.mult_spin = QSpinBox()
        self.mult_spin.setRange(1, _MAX_CHARGE)
        self.mult_spin.valueChanged.connect(self.validate_charge_mult)
        mol_layout.addWidget(QLabel("Charge:"))
        mol_layout.addWidget(self.charge_spin)
        mol_layout.addWidget(QLabel("Mult:"))
        mol_layout.addWidget(self.mult_spin)
        self.default_palette = self.charge_spin.palette()
        mol_group.setLayout(mol_layout)
        settings_layout.addWidget(mol_group)

        # --- Coordinate Format ---
        coord_group = QGroupBox("Coordinate Format")
        coord_layout = QVBoxLayout()
        self.coord_format_combo = QComboBox()
        self.coord_format_combo.addItems(
            [
                "Cartesian (XYZ)",
                "Z-Matrix",
                "Z-Matrix (variables)",
            ]
        )
        self.coord_format_combo.currentIndexChanged.connect(self.update_preview)
        coord_layout.addWidget(self.coord_format_combo)
        coord_group.setLayout(coord_layout)
        settings_layout.addWidget(coord_group)

        # --- Periodic Boundary Conditions ---
        pbc_group = QGroupBox("Periodic Boundary Conditions")
        pbc_layout = QVBoxLayout()
        self.pbc_enable = QCheckBox(
            "Periodic job (PBC keyword + translation vectors)"
        )
        self.pbc_enable.toggled.connect(self._sync_pbc_panel)
        self.pbc_enable.toggled.connect(self.update_preview)
        pbc_layout.addWidget(self.pbc_enable)
        self.structure_panel = None
        if StructurePanel is not None:
            self.structure_panel = StructurePanel(
                get_molecule=self._resolve_live_mol,
                get_cif_viewer=lambda: find_cif_viewer_widget(self.parent()),
                context=self.context,
            )
            self.structure_panel.changed.connect(self.update_preview)
            pbc_layout.addWidget(self.structure_panel)
        else:
            self.pbc_enable.setEnabled(False)
            self.pbc_enable.setToolTip(
                "The periodic structure panel is unavailable because the "
                "shared periodic modules are not installed."
            )
        self.pbc_note = QLabel("")
        self.pbc_note.setWordWrap(True)
        self.pbc_note.setVisible(False)
        pbc_layout.addWidget(self.pbc_note)
        pbc_group.setLayout(pbc_layout)
        settings_layout.addWidget(pbc_group)
        self._sync_pbc_panel()

        # --- ONIOM ---
        oniom_group = QGroupBox("ONIOM")
        oniom_layout = QVBoxLayout()
        self.oniom_enable = QCheckBox("ONIOM, two or three layers (main job only)")
        self.oniom_enable.toggled.connect(self._on_oniom_enable_toggled)
        self.oniom_enable.toggled.connect(self._sync_oniom_panel)
        self.oniom_enable.toggled.connect(self.update_preview)
        oniom_layout.addWidget(self.oniom_enable)
        oniom_body = QWidget()
        oniom_body_layout = QFormLayout(oniom_body)
        self.oniom_low_edit = QLineEdit("UFF")
        self.oniom_low_edit.setToolTip(
            "Model chemistry for the Low layer, e.g. UFF, PM6 or "
            "HF/STO-3G. The route's method/basis becomes the High "
            "layer's model chemistry. Gaussian assigns UFF and Dreiding "
            "atom types itself; Amber needs an atom type on every "
            "coordinate line, which this generator does not write."
        )
        self.oniom_low_edit.textChanged.connect(self.update_preview)
        self.oniom_low_edit.textChanged.connect(self._refresh_oniom_display)
        oniom_body_layout.addRow("Low layer:", self.oniom_low_edit)
        self.oniom_medium_edit = QLineEdit("")
        self.oniom_medium_edit.setPlaceholderText(
            "empty: two-layer job; e.g. PM6 or HF/3-21G for three layers"
        )
        self.oniom_medium_edit.setToolTip(
            "Model chemistry for the Medium layer. Leave it empty for a "
            "two-layer ONIOM(High:Low) job; filling it in writes "
            "ONIOM(High:Medium:Low) and lets you pick Medium-layer atoms."
        )
        self.oniom_medium_edit.textChanged.connect(self._sync_oniom_panel)
        self.oniom_medium_edit.textChanged.connect(self.update_preview)
        self.oniom_medium_edit.textChanged.connect(self._refresh_oniom_display)
        oniom_body_layout.addRow("Medium layer:", self.oniom_medium_edit)
        self.oniom_options_edit = QLineEdit("")
        self.oniom_options_edit.setPlaceholderText("optional, e.g. EmbedCharge")
        self.oniom_options_edit.setToolTip(
            "ONIOM keyword options, written as ONIOM(...)=<options>."
        )
        self.oniom_options_edit.textChanged.connect(self.update_preview)
        oniom_body_layout.addRow("ONIOM options:", self.oniom_options_edit)
        model_h = QHBoxLayout()
        self.oniom_model_charge_spin = QSpinBox()
        self.oniom_model_charge_spin.setRange(-_MAX_CHARGE, _MAX_CHARGE)
        self.oniom_model_charge_spin.valueChanged.connect(self.update_preview)
        self.oniom_model_mult_spin = QSpinBox()
        self.oniom_model_mult_spin.setRange(1, _MAX_CHARGE)
        self.oniom_model_mult_spin.valueChanged.connect(self.update_preview)
        model_h.addWidget(QLabel("Charge:"))
        model_h.addWidget(self.oniom_model_charge_spin)
        model_h.addWidget(QLabel("Mult:"))
        model_h.addWidget(self.oniom_model_mult_spin)
        model_widget = QWidget()
        model_widget.setLayout(model_h)
        model_widget.setToolTip(
            "Charge and multiplicity of the model system: the High-layer "
            "atoms plus their H link atoms. The Charge/Mult at the top are "
            "the real (whole) system's."
        )
        oniom_body_layout.addRow("Model system:", model_widget)
        int_h = QHBoxLayout()
        self.oniom_int_charge_spin = QSpinBox()
        self.oniom_int_charge_spin.setRange(-_MAX_CHARGE, _MAX_CHARGE)
        self.oniom_int_charge_spin.valueChanged.connect(self.update_preview)
        self.oniom_int_mult_spin = QSpinBox()
        self.oniom_int_mult_spin.setRange(1, _MAX_CHARGE)
        self.oniom_int_mult_spin.valueChanged.connect(self.update_preview)
        int_h.addWidget(QLabel("Charge:"))
        int_h.addWidget(self.oniom_int_charge_spin)
        int_h.addWidget(QLabel("Mult:"))
        int_h.addWidget(self.oniom_int_mult_spin)
        self.oniom_int_widget = QWidget()
        self.oniom_int_widget.setLayout(int_h)
        self.oniom_int_widget.setToolTip(
            "Charge and multiplicity of the intermediate system of a "
            "three-layer job: the High and Medium atoms plus the H link "
            "atoms on its boundary with the Low layer."
        )
        oniom_body_layout.addRow("Intermediate system:", self.oniom_int_widget)
        self.oniom_int_label = oniom_body_layout.labelForField(
            self.oniom_int_widget
        )
        pick_h = QHBoxLayout()
        self.oniom_assign_btn = QPushButton("Assign Layers...")
        self.oniom_assign_btn.setToolTip(
            "Open a dialog for picking the High (and Medium) layer atoms "
            "in the 3D view. Picking is active only while it is open."
        )
        self.oniom_assign_btn.clicked.connect(self.open_oniom_layer_dialog)
        pick_h.addWidget(self.oniom_assign_btn)
        self.oniom_clear_btn = QPushButton("Clear")
        self.oniom_clear_btn.setToolTip("Return every atom to the Low layer.")
        self.oniom_clear_btn.clicked.connect(self._on_oniom_clear)
        pick_h.addWidget(self.oniom_clear_btn)
        pick_widget = QWidget()
        pick_widget.setLayout(pick_h)
        oniom_body_layout.addRow("Layers:", pick_widget)
        color_h = QHBoxLayout()
        self.oniom_color_btn = QPushButton("Color by Layer")
        self.oniom_color_btn.setToolTip(
            "Color the atoms in the 3D view by layer: High red, Medium "
            "orange, Low blue. The colors follow later picks until Reset."
        )
        self.oniom_color_btn.clicked.connect(self.oniom_color_layers)
        color_h.addWidget(self.oniom_color_btn)
        self.oniom_reset_colors_btn = QPushButton("Reset Colors")
        self.oniom_reset_colors_btn.setToolTip(
            "Remove the layer colors from the 3D view."
        )
        self.oniom_reset_colors_btn.clicked.connect(self.oniom_reset_colors)
        color_h.addWidget(self.oniom_reset_colors_btn)
        color_widget = QWidget()
        color_widget.setLayout(color_h)
        oniom_body_layout.addRow("3D colors:", color_widget)
        self.oniom_status = QLabel("High layer: 0 atoms")
        self.oniom_status.setWordWrap(True)
        oniom_layout.addWidget(oniom_body)
        oniom_layout.addWidget(self.oniom_status)
        oniom_note = QLabel(
            "Assign Layers picks the High layer: the model system, computed "
            "at the route's method/basis (usually the QM region). It does "
            "not pick the MM region: every atom you do not pick stays in "
            "the Low layer (UFF by default). With a Medium model chemistry, "
            "Medium atoms can be picked as well. Unassigned atoms are "
            "the Low layer. A Low atom bonded to the High layer gets "
            "an H link atom on its coordinate line, as Gaussian "
            "requires link atoms to be specified explicitly."
        )
        oniom_note.setWordWrap(True)
        oniom_layout.addWidget(oniom_note)
        self.oniom_body = oniom_body
        oniom_group.setLayout(oniom_layout)
        # Added to the layout further down, just above the Link1 job.
        self.oniom_group = oniom_group
        self._sync_oniom_panel()

        # --- Tail / Additional Input ---
        tail_group = QGroupBox("Tail / Additional Input")
        tail_layout = QVBoxLayout()
        tail_h = QHBoxLayout()
        self.tail_template_combo = QComboBox()
        self.tail_template_combo.addItem("Select Example Template...")
        self.tail_template_combo.addItems(list(TAIL_TEMPLATES.keys()))
        tail_h.addWidget(self.tail_template_combo, 1)
        self.btn_insert_tail = QPushButton("Insert")
        self.btn_insert_tail.clicked.connect(self.insert_tail_template)
        tail_h.addWidget(self.btn_insert_tail)
        tail_layout.addLayout(tail_h)
        self.tail_edit = QTextEdit()
        self.tail_edit.setFixedHeight(100)
        self.tail_edit.setPlaceholderText(
            "ModRedundant, Gen/GenECP basis, $NBO, connectivity, etc."
        )
        self.tail_edit.textChanged.connect(self.update_preview)
        tail_layout.addWidget(self.tail_edit)
        tail_group.setLayout(tail_layout)
        settings_layout.addWidget(tail_group)

        # --- Additional Job (--Link1--) ---
        link1_group = QGroupBox("Additional Job (--Link1--)")
        link1_outer = QVBoxLayout()

        self.link1_enable = QCheckBox("Enable additional Link1 job")
        self.link1_enable.toggled.connect(self._update_link1_ui)
        self.link1_enable.toggled.connect(self.update_preview)
        link1_outer.addWidget(self.link1_enable)

        self.link1_container = QWidget()
        link1_inner = QVBoxLayout(self.link1_container)
        link1_inner.setContentsMargins(0, 4, 0, 0)

        link1_route_group = QGroupBox("Route Section (#)")
        link1_route_layout = QVBoxLayout()
        self.link1_route_edit = QTextEdit(
            "#P B3LYP/6-31G(d) Freq Geom=Check Guess=Read"
        )
        self.link1_route_edit.setFixedHeight(60)
        self.link1_route_edit.textChanged.connect(self.update_preview)
        self.link1_highlighter = GaussianSyntaxHighlighter(
            self.link1_route_edit.document()
        )
        link1_route_layout.addWidget(self.link1_route_edit)
        link1_route_group.setLayout(link1_route_layout)
        link1_inner.addWidget(link1_route_group)

        link1_form = QFormLayout()
        self.link1_title_edit = QLineEdit(
            "Generated by MoleditPy Gaussian Input Generator Pro Plugin"
        )
        self.link1_title_edit.textChanged.connect(self.update_preview)
        link1_form.addRow("Title:", self.link1_title_edit)

        self.link1_geom_src = QComboBox()
        self.link1_geom_src.addItems(
            ["Checkpoint (Geom=Check Guess=Read)", "Copy coordinates"]
        )
        self.link1_geom_src.currentIndexChanged.connect(self.update_preview)
        link1_form.addRow("Geometry source:", self.link1_geom_src)
        link1_inner.addLayout(link1_form)

        self.link1_geom_warning = QLabel()
        self.link1_geom_warning.setWordWrap(True)
        self.link1_geom_warning.setStyleSheet("color: #b35900;")
        self.link1_geom_warning.setVisible(False)
        link1_inner.addWidget(self.link1_geom_warning)

        link1_tail_group = QGroupBox("Tail (Job 2)")
        link1_tail_layout = QVBoxLayout()
        self.link1_tail_edit = QTextEdit()
        self.link1_tail_edit.setFixedHeight(60)
        self.link1_tail_edit.textChanged.connect(self.update_preview)
        link1_tail_layout.addWidget(self.link1_tail_edit)
        link1_tail_group.setLayout(link1_tail_layout)
        link1_inner.addWidget(link1_tail_group)

        self.link1_container.setVisible(False)
        link1_outer.addWidget(self.link1_container)
        link1_group.setLayout(link1_outer)
        settings_layout.addWidget(self.oniom_group)
        settings_layout.addWidget(link1_group)

        settings_layout.addStretch()
        scroll_area.setWidget(settings_container)
        install_wheel_guard(settings_container)
        content_layout.addWidget(scroll_area, 3)

        # --- Right Side: Preview ---
        preview_group = QGroupBox("Input Preview")
        preview_layout = QVBoxLayout()
        self.preview_text = QTextEdit()
        self.preview_text.textChanged.connect(self._input_text_edited)
        self.preview_text.setReadOnly(False)
        self.preview_text.setFont(QFont("Courier New", 10))
        self.preview_text.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding
        )
        self.highlighter = GaussianSyntaxHighlighter(self.preview_text.document())
        preview_layout.addWidget(self.preview_text)
        self.input_notice = QLabel(
            "Full input text is authoritative. Edit Preview directly; Reset/Refresh regenerates from settings."
        )
        self.input_notice.setWordWrap(True)
        self.input_notice.hide()
        preview_layout.addWidget(self.input_notice)
        recover_btn = QPushButton("Recover Conditions from Text")
        recover_btn.clicked.connect(self.recover_input_conditions)
        preview_layout.addWidget(recover_btn)
        btn_refresh = QPushButton("Reset/Refresh Preview")
        btn_refresh.clicked.connect(self.refresh_input_preview)
        preview_layout.addWidget(btn_refresh)
        preview_group.setLayout(preview_layout)
        content_layout.addWidget(preview_group, 4)

        main_layout.addLayout(content_layout)

        cb_layout = QHBoxLayout()
        cb_layout.addStretch()
        self.auto_suffix_cb = QCheckBox("Auto Suffix")
        self.auto_suffix_cb.setChecked(True)
        self.auto_suffix_cb.stateChanged.connect(self.update_preview)
        self.auto_suffix_cb.stateChanged.connect(self.save_global_settings)
        cb_layout.addWidget(self.auto_suffix_cb)
        main_layout.addLayout(cb_layout)

        btn_layout = QHBoxLayout()
        self.btn_close = QPushButton("Close")
        self.btn_close.clicked.connect(self.reject)
        self.btn_close.setStyleSheet("padding: 8px; font-size: 14px;")
        self.btn_close.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed
        )

        self.save_btn = QPushButton("Save Gaussian Input File...")
        self.save_btn.clicked.connect(self.save_file)
        self.save_btn.setStyleSheet("font-weight: bold; padding: 8px; font-size: 14px;")
        self.save_btn.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed
        )

        self.submit_btn = QPushButton("Submit to Cluster...")
        self.submit_btn.clicked.connect(self.submit_to_cluster)
        self.submit_btn.setStyleSheet("padding: 8px; font-size: 14px;")
        self.submit_btn.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed
        )
        self.submit_btn.setToolTip(
            "Save the input and hand it to the Job Manager plugin, which uploads "
            "and submits it to a remote cluster."
        )
        # Only meaningful with Job Manager installed; otherwise it is not shown.
        self.submit_btn.setVisible(cluster_link.is_available(self.parent()))

        btn_layout.addWidget(self.btn_close)
        btn_layout.addWidget(self.submit_btn)
        btn_layout.addWidget(self.save_btn)

        main_layout.addLayout(btn_layout)

        self.setLayout(main_layout)
        self.update_preview()

    # ------------------------------------------------------------------
    # Link1 helpers
    # ------------------------------------------------------------------

    def _update_link1_ui(self):
        self.link1_container.setVisible(self.link1_enable.isChecked())

    def _link1_geometry_warning(self):
        """Why the Link1 geometry source does not fit the routes, or ''."""
        if not self.link1_enable.isChecked():
            return ""
        job1 = self.keywords_edit.toPlainText().upper()
        job2 = self.link1_route_edit.toPlainText().upper()
        reads_chk = bool(checkpoint_geometry(job2))
        if "Copy coordinates" in self.link1_geom_src.currentText():
            if reads_chk:
                return (
                    "Job 2 reads its geometry from the checkpoint (Geom=Check), "
                    "so the copied coordinates would be read as the next input "
                    "section. Choose Checkpoint, or remove Geom=Check."
                )
            if re.search(r"\bOPT\b", job1):
                return (
                    "Job 1 optimizes, but the copied coordinates are the "
                    "starting geometry: Job 2 would not run on the optimized "
                    "structure (a Freq there is not at a stationary point). "
                    "Use Checkpoint (Geom=Check) to take the optimized one."
                )
        elif not reads_chk:
            return (
                "Geometry source is Checkpoint, but the Job 2 route has no "
                "Geom=Check / Geom=AllCheck, so Gaussian will expect "
                "coordinates that are not there."
            )
        return ""

    def _update_link1_warning(self):
        label = getattr(self, "link1_geom_warning", None)
        if label is None:
            return
        try:
            text = self._link1_geometry_warning()
        except Exception as _e:
            logging.warning("link1 geometry check failed: %s", _e)
            text = ""
        label.setText(text)
        label.setVisible(bool(text))

    def _on_relay_tag_toggled(self, checked: bool) -> None:
        self.relay_tag_settings_widget.setVisible(checked)
        if checked:
            self._oldchk_before_relay = self.oldchk_edit.text()
            self.oldchk_edit.setText(self.relay_tag_edit.text())
            self.oldchk_edit.setReadOnly(True)
        else:
            self.oldchk_edit.setReadOnly(False)
            self.oldchk_edit.setText(getattr(self, "_oldchk_before_relay", ""))
        self.update_preview()

    def _on_relay_tag_text_changed(self, text: str) -> None:
        if self.relay_tag_cb.isChecked():
            self.oldchk_edit.setText(text)

    def _save_relay_tag_default(self) -> None:
        if not hasattr(self, "presets_data"):
            self.presets_data = {}
        self.presets_data.setdefault("Global", {})["relay_tag"] = (
            self.relay_tag_edit.text().strip() or DEFAULT_RELAY_TAG
        )
        self.save_presets_to_file()

    def submit_to_cluster(self):
        """Hand the saved input to Job Manager. Saves first when needed."""
        self._follow_molecule()
        if self.current_inp_file is None or self._is_modified():
            self.save_file()
            if self._is_modified():
                return  # refused or cancelled: the file on disk is another input
        if not self.current_inp_file or not os.path.isfile(self.current_inp_file):
            return  # the user cancelled the save dialog
        name = os.path.splitext(os.path.basename(self.current_inp_file))[0]
        if not cluster_link.submit_to_cluster(
            self.parent(), self.current_inp_file, name=name
        ):
            QMessageBox.warning(
                self,
                PLUGIN_NAME,
                "Job Manager could not accept the file. Check that the plugin is "
                "installed and enabled.",
            )
        else:
            self.accept()

    def insert_tail_template(self):
        name = self.tail_template_combo.currentText()
        template = TAIL_TEMPLATES.get(name)
        if not template:
            return
        cursor = self.tail_edit.textCursor()
        cursor.insertText(template)
        self.tail_edit.setFocus()

    # ------------------------------------------------------------------
    # Molecule / coordinates
    # ------------------------------------------------------------------

    def _resolve_live_mol(self):
        """Prefer the currently active molecule via the context API callback."""
        if getattr(self, "_project_detached", False):
            return self.mol  # the host's molecule belongs to another project
        try:
            if self.get_molecule is not None:
                live = self.get_molecule()
            else:
                live = getattr(self.parent(), "current_mol", None)
            if live is not None:
                self.mol = live
        except Exception as _e:
            logging.warning("_resolve_live_mol failed: %s", _e)
        return self.mol

    def get_coords_lines(self):
        if not self._resolve_live_mol():
            return []
        lines = []
        try:
            conf = self.mol.GetConformer()
            for i in range(self.mol.GetNumAtoms()):
                pos = conf.GetAtomPosition(i)
                if not all(math.isfinite(v) for v in (pos.x, pos.y, pos.z)):
                    raise ValueError("Coordinates must be finite.")
                symbol = _atom_symbol(self.mol.GetAtomWithIdx(i))
                lines.append(
                    f"{symbol: <4} {pos.x: >12.6f} {pos.y: >12.6f} {pos.z: >12.6f}"
                )
        except Exception as e:
            return [f"# Error: {e}"]
        return lines

    def _build_zmatrix_data(self):
        """Build Z-matrix connectivity and internal-coordinate values.

        Returns a list of {"symbol", "refs" (0-based), "values"} dicts,
        one per atom, or None when no molecule is available.
        """
        if not self._resolve_live_mol():
            return None
        atoms = list(self.mol.GetAtoms())
        conf = self.mol.GetConformer()

        defined = []
        z_data = []

        for i, atom in enumerate(atoms):
            symbol = _atom_symbol(atom)

            if i == 0:
                z_data.append({"symbol": symbol, "refs": [], "values": []})
                defined.append(i)
                continue

            neighbors = [n.GetIdx() for n in atom.GetNeighbors()]
            candidates = [n for n in neighbors if n in defined]
            if not candidates:
                candidates = defined[:]

            refs = [candidates[-1] if candidates else 0]

            # A reference collinear with i-ref1 leaves the dihedral below
            # undefined, so prefer a bent one when one exists.
            candidates_2 = [x for x in defined if x != refs[0]]
            if candidates_2:
                pick = candidates_2[-1]
                if not _zm_well_conditioned(
                    rdMolTransforms.GetAngleDeg(conf, i, refs[0], pick)
                ):
                    for cand in reversed(candidates_2):
                        if _zm_well_conditioned(
                            rdMolTransforms.GetAngleDeg(conf, i, refs[0], cand)
                        ):
                            pick = cand
                            break
                refs.append(pick)

            # The reference plane also degenerates when ref3 is collinear
            # with ref1-ref2.
            candidates_3 = [x for x in defined if x not in refs]
            if candidates_3:
                pick = candidates_3[-1]
                if not _zm_well_conditioned(
                    rdMolTransforms.GetAngleDeg(conf, refs[0], refs[1], pick)
                ):
                    for cand in reversed(candidates_3):
                        if _zm_well_conditioned(
                            rdMolTransforms.GetAngleDeg(conf, refs[0], refs[1], cand)
                        ):
                            pick = cand
                            break
                refs.append(pick)

            row = {"symbol": symbol, "refs": [], "values": []}
            if len(refs) >= 1:
                row["refs"].append(refs[0])
                row["values"].append(rdMolTransforms.GetBondLength(conf, i, refs[0]))
            if len(refs) >= 2:
                row["refs"].append(refs[1])
                row["values"].append(
                    rdMolTransforms.GetAngleDeg(conf, i, refs[0], refs[1])
                )
            if len(refs) >= 3:
                row["refs"].append(refs[2])
                row["values"].append(
                    rdMolTransforms.GetDihedralDeg(conf, i, refs[0], refs[1], refs[2])
                )

            if not all(math.isfinite(value) for value in row["values"]):
                raise ValueError(
                    "A linear reference plane cannot define this Z-matrix."
                )
            z_data.append(row)
            defined.append(i)

        return z_data

    def get_zmatrix_lines(self, use_variables=False):
        """Generate Gaussian Z-matrix lines (1-based references).

        Plain:      H  1 1.089000  2 109.471000  3 120.000000
        Variables:  H  1 B3  2 A3  3 D3   ...   Variables: / B3=1.089000
        """
        try:
            data = self._build_zmatrix_data()
            if not data:
                return []

            lines = []
            var_lines = []
            for i, row in enumerate(data):
                line = f"{row['symbol']: <4}"
                refs = row["refs"]
                vals = row["values"]
                var_names = ("B", "A", "D")
                for k in range(min(3, len(refs))):
                    if use_variables:
                        name = f"{var_names[k]}{i + 1}"
                        line += f"  {refs[k] + 1: >3} {name}"
                        var_lines.append(f" {name}={vals[k]:.6f}")
                    else:
                        line += f"  {refs[k] + 1: >3} {vals[k]: >11.6f}"
                lines.append(line.rstrip())

            if use_variables and var_lines:
                lines.append("Variables:")
                lines.extend(var_lines)
            return lines
        except Exception as e:
            return [f"! Error generating Z-Matrix: {e}"]

    def _get_active_coord_lines(self):
        """Coordinate lines in the selected format (Cartesian fallback)."""
        combo = getattr(self, "coord_format_combo", None)
        style = combo.currentText() if combo is not None else "Cartesian (XYZ)"
        if "Z-Matrix" in style:
            zmat = self.get_zmatrix_lines(use_variables="variables" in style)
            if zmat and not any("Error" in line for line in zmat):
                return zmat
            # Fall back to Cartesian if Z-matrix generation failed
            return ["! Z-Matrix generation failed; using Cartesian"] + (
                self.get_coords_lines()
            )
        return self.get_coords_lines()

    # ------------------------------------------------------------------
    # Preview / generation
    # ------------------------------------------------------------------

    def _charge_molecule(self):
        """What the charge and multiplicity describe; None when there is nothing.

        In a periodic job these are the atoms of the cell: every copy in a
        supercell counts, and a crystal has nothing to do with the molecule
        open in the editor. The host's own molecule may be the 3D preview.
        """
        live = self._resolve_live_mol()
        toggle = getattr(self, "pbc_enable", None)
        panel = getattr(self, "structure_panel", None)
        if panel is None or toggle is None or not toggle.isChecked():
            return live
        try:
            cell = panel.build_cell()
            if len(cell.atoms) > _MAX_PBC_ATOMS:
                return None
            if cell.source not in MOLECULE_CELLS:
                return _CellAtoms([_CrystalAtom(atom.element) for atom in cell.atoms])
            source = panel.source_molecule()
            return _CellAtoms(
                [source.GetAtomWithIdx(atom.source_index) for atom in cell.atoms]
            )
        except Exception as _e:
            logging.debug("No cell to count the charge of: %s", _e)
            return None

    def _molecule_state(self):
        """What the input takes from the host's molecule, to notice an edit."""
        mol = self._resolve_live_mol()
        if not mol:
            return None
        try:
            conformer = mol.GetConformer()
            points = [
                conformer.GetAtomPosition(i) for i in range(mol.GetNumAtoms())
            ]
            return (
                [(p.x, p.y, p.z) for p in points],
                _charge_signature(mol),
                mol.GetProp("moleditpy_cell") if mol.HasProp("moleditpy_cell") else "",
            )
        except Exception as _e:
            logging.debug("Could not read the molecule's state: %s", _e)
            return None

    def _follow_molecule(self):
        """Rebuild when the molecule was edited: nothing tells the dialog."""
        if (
            not getattr(self, "ui_ready", False)
            or getattr(self, "_text_override", False)
            or getattr(self, "_project_detached", False)
        ):
            return
        state = self._molecule_state()
        if state is not None and state != getattr(self, "_built_state", None):
            self.update_preview()

    def event(self, event):
        """Coming back from the main window: show the molecule as it is now."""
        handled = super().event(event)
        # A closed dialog must not draw into the host.
        if event.type() == QtCore.QEvent.Type.WindowActivate and self.isVisible():
            self._follow_molecule()
        return handled

    def _refresh_charge_mult_if_molecule_changed(self):
        """Recompute charge/mult when the live molecule is no longer the one
        they were derived from.

        Coordinates are read live on every preview, so without this an edit
        made while the dialog is open (a proton removed, a charge added)
        would be written with the charge of the molecule as it was.
        """
        mol = self._charge_molecule()
        if not mol:
            return
        try:
            signature = _charge_signature(mol)
        except Exception as _e:
            logging.warning("charge signature failed: %s", _e)
            return
        if signature != getattr(self, "_charge_signature", None):
            self.calc_initial_charge_mult()

    def update_preview(self):
        if not getattr(self, "ui_ready", False):
            return
        if getattr(self, "_text_override", False):
            return

        self._refresh_charge_mult_if_molecule_changed()
        self._update_link1_warning()

        if self.persistent_settings is not None:
            p = self.persistent_settings
            self._store_generated_charge_mult()
            p["nproc"] = self.nproc_spin.value()
            p["mem_val"] = self.mem_spin.value()
            p["mem_unit"] = self.mem_unit.currentText()
            p["chk"] = self.chk_edit.text()
            p["oldchk"] = self.oldchk_edit.text()
            p["route"] = self.keywords_edit.toPlainText()
            p["comment"] = self.comment_edit.text()
            p["tail"] = self.tail_edit.toPlainText()
            p["link1_enabled"] = self.link1_enable.isChecked()
            p["link1_route"] = self.link1_route_edit.toPlainText()
            p["link1_title"] = self.link1_title_edit.text()
            p["link1_geom_src"] = self.link1_geom_src.currentText()
            p["link1_tail"] = self.link1_tail_edit.toPlainText()
            p["coord_format"] = self.coord_format_combo.currentText()
            p["pbc_enabled"] = self.pbc_enable.isChecked()
            p["oniom_enabled"] = self.oniom_enable.isChecked()
            p["oniom_low"] = self.oniom_low_edit.text()
            p["oniom_high_atoms"] = sorted(self.oniom_high)
            p["oniom_elements"] = self._oniom_elements
            p["oniom_medium"] = self.oniom_medium_edit.text()
            p["oniom_options"] = self.oniom_options_edit.text()
            p["oniom_medium_atoms"] = sorted(self.oniom_medium)
            p["oniom_int_charge"] = self.oniom_int_charge_spin.value()
            p["oniom_int_mult"] = self.oniom_int_mult_spin.value()
            p["oniom_model_charge"] = self.oniom_model_charge_spin.value()
            p["oniom_model_mult"] = self.oniom_model_mult_spin.value()
            if self.structure_panel is not None:
                p.update(self.structure_panel.read_settings())

        self._current_content = self.generate_input_content()
        self._update_pbc_note()
        stale = self.oniom_enable.isChecked() and self._oniom_layers_stale()
        if stale != self._oniom_shown_stale:
            self._oniom_shown_stale = stale
            self._refresh_oniom_display()
        self._built_state = self._molecule_state()
        if hasattr(self, "input_settings_widget"):
            self._write_generated_preview(self._current_content)
        else:
            self.preview_text.setText(self._current_content)
        self._update_title()

        if self.mark_modified is not None:
            try:
                self.mark_modified()
            except Exception as _e:
                logging.warning("mark_modified failed: %s", _e)

    def load_persistent_settings(self):
        if not self.persistent_settings:
            return
        self.blockSignals(True)
        try:
            p = self.persistent_settings
            if "nproc" in p:
                self._restore_spin_value(self.nproc_spin, p["nproc"])
            if "mem_val" in p:
                self._restore_spin_value(self.mem_spin, p["mem_val"])
            if "mem_unit" in p:
                if self.mem_unit.findText(p["mem_unit"]) < 0:
                    self.mem_unit.addItem(p["mem_unit"])
                self.mem_unit.setCurrentText(p["mem_unit"])
            if "chk" in p:
                self.chk_edit.setText(p["chk"])
            if "oldchk" in p:
                self.oldchk_edit.setText(p["oldchk"])
            if "route" in p:
                self.keywords_edit.setPlainText(p["route"])
            if "comment" in p:
                self.comment_edit.setText(p["comment"])
            if "tail" in p:
                self.tail_edit.setPlainText(p["tail"])
            if "link1_enabled" in p:
                self.link1_enable.setChecked(p["link1_enabled"])
            if "link1_route" in p:
                self.link1_route_edit.setPlainText(p["link1_route"])
            if "link1_title" in p:
                self.link1_title_edit.setText(p["link1_title"])
            if "link1_geom_src" in p:
                self.link1_geom_src.setCurrentText(p["link1_geom_src"])
            if "link1_tail" in p:
                self.link1_tail_edit.setPlainText(p["link1_tail"])
            if "coord_format" in p:
                self.coord_format_combo.setCurrentText(p["coord_format"])
            if "pbc_enabled" in p:
                self.pbc_enable.setChecked(p["pbc_enabled"])
            if "oniom_enabled" in p:
                self._restoring_oniom = True
                try:
                    self.oniom_enable.setChecked(bool(p["oniom_enabled"]))
                finally:
                    self._restoring_oniom = False
                if any(
                    key in p
                    for key in (
                        "oniom_model_charge",
                        "oniom_model_mult",
                        "oniom_int_charge",
                        "oniom_int_mult",
                    )
                ):
                    self._oniom_model_seeded = True
            if "oniom_low" in p:
                self.oniom_low_edit.setText(str(p["oniom_low"]))
            if "oniom_medium" in p:
                self.oniom_medium_edit.setText(str(p["oniom_medium"] or ""))
            if "oniom_options" in p:
                self.oniom_options_edit.setText(str(p["oniom_options"] or ""))
            if "oniom_high_atoms" in p:
                self.oniom_high = _int_set(p["oniom_high_atoms"])
                elements = p.get("oniom_elements")
                self._oniom_elements = elements if isinstance(elements, list) else None
            if "oniom_medium_atoms" in p:
                self.oniom_medium = _int_set(p["oniom_medium_atoms"]) - (
                    self.oniom_high
                )
            if "oniom_int_charge" in p:
                self._restore_spin_value(
                    self.oniom_int_charge_spin, p["oniom_int_charge"]
                )
            if "oniom_int_mult" in p:
                self._restore_spin_value(self.oniom_int_mult_spin, p["oniom_int_mult"])
            self._refresh_oniom_display()
            if "oniom_model_charge" in p:
                self._restore_spin_value(
                    self.oniom_model_charge_spin, p["oniom_model_charge"]
                )
            if "oniom_model_mult" in p:
                self._restore_spin_value(
                    self.oniom_model_mult_spin, p["oniom_model_mult"]
                )
            self._sync_oniom_panel()
            if self.structure_panel is not None:
                self.structure_panel.apply_settings(p)
            self._sync_pbc_panel()
            self._update_link1_ui()
        finally:
            self.blockSignals(False)

    def auto_detect_nproc(self):
        cpus = None
        try:
            import psutil

            cpus = psutil.cpu_count(logical=False)
        except Exception:
            pass
        if cpus is None:
            cpus = os.cpu_count()
        if cpus:
            self.nproc_spin.setValue(cpus)

    def auto_detect_mem(self):
        total_mb = 8000
        try:
            import psutil

            total_mb = psutil.virtual_memory().total // (1024 * 1024)
        except Exception as _e:
            logging.warning("auto_detect_mem failed: %s", _e)

        rec_mb = int(total_mb * 0.80)
        self.mem_unit.setCurrentText("MB")
        self.mem_spin.setValue(max(500, rec_mb))

    # ------------------------------------------------------------------
    # Input generation
    # ------------------------------------------------------------------

    def _mem_line(self):
        unit = self.mem_unit.currentText()
        # Gaussian's own unit, 8-byte words, is written by leaving it out.
        return f"%mem={self.mem_spin.value()}{'' if unit == 'words' else unit}"

    def _wfn_filename_hint(self):
        saved = getattr(self, "current_inp_file", None)
        if saved:
            return os.path.splitext(os.path.basename(saved))[0]
        generated = (getattr(self, "persistent_settings", None) or {}).get(
            "generated_chk"
        )
        if isinstance(generated, str) and generated.lower().endswith(".chk"):
            return generated[:-4]
        base = "job"
        if self.filename:
            raw = self.filename.replace("\\", "/").split("/")[-1]
            b = os.path.splitext(raw)[0].lstrip("_")
            if b:
                base = b
        return base

    # ------------------------------------------------------------------
    # Periodic boundary conditions
    # ------------------------------------------------------------------

    @staticmethod
    def _route_with_pbc(route_line):
        """The route line with the PBC keyword, added unless already present."""
        if re.search(r"\bPBC\b", route_line, re.IGNORECASE):
            return route_line
        return route_line + " PBC"

    @staticmethod
    def _pbc_coord_lines(cell):
        """Cartesian lines for the cell's atoms, in get_coords_lines() format."""
        return [
            f"{atom.element: <4} {atom.cart[0]: >12.6f} "
            f"{atom.cart[1]: >12.6f} {atom.cart[2]: >12.6f}"
            for atom in cell.atoms
        ]

    @staticmethod
    def _tv_lines(cell, route_line):
        """Translation-vector lines for the cell's lattice, in the length
        unit the route selects (Angstrom unless the route sets Units=Bohr)."""
        length, _angle = coordinate_units(route_line, "gaussian")
        return [
            f"TV   {row[0] / length: >12.6f} {row[1] / length: >12.6f} "
            f"{row[2] / length: >12.6f}"
            for row in cell.lattice
        ]

    def _sync_pbc_panel(self):
        panel = getattr(self, "structure_panel", None)
        if panel is not None:
            checked = self.pbc_enable.isChecked()
            panel.setEnabled(checked)
            # Hidden, not just disabled, while off: the panel is most of a
            # screenful, and leaving it visible squeezed every other group
            # in the settings column.
            panel.setVisible(checked)

    def _update_pbc_note(self):
        pbc = getattr(self, "pbc_enable", None)
        if pbc is None or not hasattr(self, "pbc_note"):
            return
        note = ""
        if pbc.isChecked() and getattr(self, "structure_panel", None) is not None:
            source = checkpoint_geometry(self.keywords_edit.toPlainText())
            if source == "check":
                note = (
                    "The geometry comes from the checkpoint file, so the "
                    "cell is read from the .chk file and no translation "
                    "vectors are written."
                )
            elif source == "allcheck":
                note = (
                    "The geometry comes from the checkpoint file, so "
                    "neither the PBC keyword nor translation vectors are "
                    "written."
                )
            note = "\n".join(
                filter(None, [note, *getattr(self, "_cell_warnings", [])])
            )
        self.pbc_note.setText(note)
        self.pbc_note.setVisible(bool(note))

    # ------------------------------------------------------------------
    # ONIOM
    # ------------------------------------------------------------------

    def _sync_oniom_panel(self):
        body = getattr(self, "oniom_body", None)
        if body is not None:
            body.setVisible(self.oniom_enable.isChecked())
        three = self._oniom_three_layer()
        for widget in ("oniom_int_widget", "oniom_int_label"):
            w = getattr(self, widget, None)
            if w is not None:
                w.setVisible(three)
        if not self.oniom_enable.isChecked():
            self._close_oniom_layer_dialog()
        dialog = getattr(self, "oniom_layer_dialog", None)
        if dialog is not None:
            dialog.refresh()

    def _on_oniom_enable_toggled(self, checked):
        """Seed the model-system charge/mult from the real-system spins the
        first time ONIOM is switched on, so a neutral closed-shell job is
        right without touching them."""
        if not checked or getattr(self, "_oniom_model_seeded", False):
            return
        if getattr(self, "_restoring_oniom", False):
            return
        self._oniom_model_seeded = True
        self.oniom_model_charge_spin.setValue(self.charge_spin.value())
        self.oniom_model_mult_spin.setValue(self.mult_spin.value())
        self.oniom_int_charge_spin.setValue(self.charge_spin.value())
        self.oniom_int_mult_spin.setValue(self.mult_spin.value())

    def _plugin_context(self):
        return getattr(self, "context", None)

    def open_oniom_layer_dialog(self):
        """Open (or raise) the non-modal layer-picking dialog."""
        self._resolve_live_mol()
        builder = getattr(self, "builder_dialog", None)
        if builder is not None and getattr(builder, "picking_enabled", False):
            # One picker per 3D view: the builder's ModRedundant picking
            # would act on the same clicks.
            builder.disable_picking()
        if self.oniom_layer_dialog is None:
            self.oniom_layer_dialog = OniomLayerDialog(self, self.main_window)
        self.oniom_layer_dialog.show()
        self.oniom_layer_dialog.raise_()
        self.oniom_layer_dialog.activateWindow()
        return self.oniom_layer_dialog

    def _close_oniom_layer_dialog(self):
        dialog = getattr(self, "oniom_layer_dialog", None)
        if dialog is not None:
            dialog.close()

    def _stop_oniom_picking(self):
        """Close the layer dialog (detaching its picker) and remove the
        layer colors this dialog put on the host's 3D view."""
        self._close_oniom_layer_dialog()
        self.oniom_reset_colors()

    def oniom_layer_labels(self):
        """(index, text) labels for the 3D view: "High"/"Med", since a
        bare "H" reads as hydrogen."""
        labels = [(idx, "High") for idx in sorted(self.oniom_high)]
        labels += [
            (idx, "Med") for idx in sorted(self.oniom_medium - self.oniom_high)
        ]
        return labels

    # --- 3D layer colors --------------------------------------------------

    LAYER_COLORS = {"H": "#E5484D", "M": "#F5A524", "L": "#4C8DF6"}

    def _apply_atom_colors(self, colors):
        if not colors:
            return
        context = self._plugin_context()
        set_colors = getattr(context, "set_atom_colors", None)
        try:
            if set_colors is not None:
                set_colors(colors)
                return
            v3d = getattr(self.main_window, "view_3d_manager", None)
            if v3d is not None:
                v3d.update_atom_color_overrides(colors)
                if getattr(v3d, "plotter", None) is not None:
                    v3d.plotter.render()
        except Exception as exc:
            logging.warning("ONIOM layer colors failed: %s", exc)

    def oniom_color_layers(self):
        """Color every atom by its layer and keep doing so as picks change."""
        if not self._resolve_live_mol():
            return
        if self._oniom_layers_stale():
            self._refresh_oniom_display()
            return
        n = self.mol.GetNumAtoms()
        colors = {}
        for idx in range(n):
            if idx in self.oniom_high:
                layer = "H"
            elif idx in self.oniom_medium:
                layer = "M"
            else:
                layer = "L"
            colors[idx] = self.LAYER_COLORS[layer]
        self._layer_colors_on = True
        self._colored_atoms = set(colors)
        self._apply_atom_colors(colors)

    def oniom_reset_colors(self):
        """Remove the layer colors (only the overrides this panel set)."""
        self._layer_colors_on = False
        colored, self._colored_atoms = self._colored_atoms, set()
        if colored:
            self._apply_atom_colors({idx: None for idx in colored})

    def oniom_assign_box(self, atoms, mode, target):
        """Box selection from the layer dialog: add the boxed atoms (in
        molecule mode, their whole molecules) to the target layer."""
        if not self.oniom_enable.isChecked() or not atoms:
            return
        if not self._resolve_live_mol():
            return
        self._drop_stale_oniom_layers()
        n = self.mol.GetNumAtoms()
        atoms = {i for i in atoms if 0 <= i < n}
        if mode == "molecule":
            adjacency = oniom.adjacency_from_mol(self.mol)
            grown = set()
            for idx in atoms:
                if idx not in grown:
                    grown |= oniom.connected_group(adjacency, idx)
            atoms = grown
        if target == oniom.LAYER_MEDIUM and not self._oniom_three_layer():
            target = oniom.LAYER_HIGH
        self.oniom_high, self.oniom_medium = oniom.assign_atoms_to_layer(
            self.oniom_high, self.oniom_medium, atoms, target
        )
        self._refresh_oniom_display()
        self.update_preview()

    def oniom_apply_pick(self, atom_idx, mode, target):
        """One pick from the layer dialog (mode "molecule"/"atom", target
        "H"/"M")."""
        if not self.oniom_enable.isChecked():
            return
        if not self._resolve_live_mol():
            return
        if target == oniom.LAYER_MEDIUM and not self._oniom_three_layer():
            target = oniom.LAYER_HIGH
        self._drop_stale_oniom_layers()
        self.oniom_high, self.oniom_medium = oniom.apply_layer_click(
            self.oniom_high,
            self.oniom_medium,
            atom_idx,
            mode,
            oniom.adjacency_from_mol(self.mol),
            target,
        )
        self._refresh_oniom_display()
        self.update_preview()

    def _oniom_three_layer(self):
        edit = getattr(self, "oniom_medium_edit", None)
        return edit is not None and bool(edit.text().strip())

    def _on_oniom_clear(self):
        self.oniom_high = set()
        self.oniom_medium = set()
        self._refresh_oniom_display()
        self.update_preview()

    def _oniom_layers_stale(self):
        """True when the atoms are no longer those the layers were assigned on."""
        if not (self.oniom_high or self.oniom_medium):
            self._oniom_elements = None
            return False
        if not self._resolve_live_mol():
            return False
        elements = [atom.GetAtomicNum() for atom in self.mol.GetAtoms()]
        if self._oniom_elements is None:
            self._oniom_elements = elements
        return self._oniom_elements != elements

    def _drop_stale_oniom_layers(self):
        """Start again before a pick: the old numbers mean other atoms now."""
        if self._oniom_layers_stale():
            self.oniom_high = set()
            self.oniom_medium = set()
        self._oniom_elements = None

    def _oniom_valid_high(self):
        """High-layer atoms that exist in the current molecule."""
        if not self._resolve_live_mol():
            return set()
        n = self.mol.GetNumAtoms()
        return {i for i in self.oniom_high if 0 <= i < n}

    def _oniom_valid_medium(self):
        """Medium-layer atoms that exist in the current molecule."""
        if not self._resolve_live_mol():
            return set()
        n = self.mol.GetNumAtoms()
        return {i for i in self.oniom_medium if 0 <= i < n} - self.oniom_high

    def _refresh_oniom_display(self):
        three = self._oniom_three_layer()
        high, medium = set(self.oniom_high), set(self.oniom_medium)
        text = f"High layer (model system, QM): {len(high)} atoms"
        if three or medium:
            text += f", Medium layer: {len(medium)} atoms"
        text += "; all other atoms are Low"
        stale = self._oniom_layers_stale()
        if stale:
            text += (
                ". The atoms changed since the layers were assigned: Clear "
                "and assign them again"
            )
        elif (high or medium) and self._resolve_live_mol():
            n = self.mol.GetNumAtoms()
            valid_h = {i for i in high if 0 <= i < n}
            valid_m = {i for i in medium if 0 <= i < n} - valid_h
            ignored = len(high) + len(medium) - len(valid_h) - len(valid_m)
            if ignored:
                text += f" ({ignored} beyond the molecule's {n} atoms are ignored)"
            layers = {i: oniom.LAYER_HIGH for i in valid_h}
            layers.update({i: oniom.LAYER_MEDIUM for i in valid_m})
            links, _conflicts = oniom.layered_link_specs(
                oniom.bonds_from_mol(self.mol), layers
            )
            if links:
                text += f", {len(links)} link atom(s)"
            text += (
                "; formal charge of the High atoms: "
                f"{oniom.region_formal_charge(self.mol, valid_h):+d}"
            )
            if three:
                text += (
                    ", of High + Medium: "
                    f"{oniom.region_formal_charge(self.mol, valid_h | valid_m):+d}"
                )
        if medium and not three:
            text += (
                ". Medium atoms are assigned but the Medium model chemistry "
                "is empty"
            )
        if "amber" in self.oniom_low_edit.text().lower():
            text += (
                ". Note: Amber needs atom types on every coordinate line, "
                "which are not written; add them by hand or use UFF"
            )
        self.oniom_status.setText(text)
        if getattr(self, "_layer_colors_on", False):
            if stale:
                self.oniom_reset_colors()
            else:
                self.oniom_color_layers()
        dialog = getattr(self, "oniom_layer_dialog", None)
        if dialog is not None:
            dialog.refresh()

    def generate_input_content(self):
        """Generates the full content of the input file as a string."""
        charge = self.charge_spin.value()
        mult = self.mult_spin.value()

        lines = []
        lines.append(f"%nprocshared={self.nproc_spin.value()}")
        lines.append(self._mem_line())

        oldchk = self.oldchk_edit.text().strip()
        if oldchk:
            lines.append(f"%oldchk={oldchk}")

        chk = self.chk_edit.text().strip()
        if not chk:
            chk = (getattr(self, "persistent_settings", None) or {}).get(
                "generated_chk"
            )
            if not isinstance(chk, str) or not chk:
                chk = f"{self._wfn_filename_hint()}.chk"
        if not chk.lower().endswith(".chk"):
            chk += ".chk"
        lines.append(f"%chk={chk}")

        route_line = self.keywords_edit.toPlainText().strip()
        if not route_line.startswith("#"):
            route_line = "# " + route_line
        geometry_source = checkpoint_geometry(route_line)

        cell = None
        self._cell_warnings = []
        pbc_toggle = getattr(self, "pbc_enable", None)
        pbc_on = (
            pbc_toggle is not None
            and pbc_toggle.isChecked()
            and getattr(self, "structure_panel", None) is not None
        )
        oniom_toggle = getattr(self, "oniom_enable", None)
        oniom_on = oniom_toggle is not None and oniom_toggle.isChecked()
        oniom_layers = None
        oniom_links = {}
        three_layer = False
        if oniom_on:
            if pbc_on:
                return (
                    "# Error generating coordinates: ONIOM and PBC "
                    "cannot be combined in one job."
                )
            if geometry_source:
                return (
                    "# Error generating coordinates: ONIOM needs "
                    "explicit coordinates, not a checkpoint geometry."
                )
            if self._oniom_layers_stale():
                return (
                    "# Error generating coordinates: the atoms changed since "
                    "the ONIOM layers were assigned, so the layers may now "
                    "hold other atoms. Undo the change, or Clear the layers "
                    "and assign them again."
                )
            if not self._oniom_valid_high():
                return (
                    "# Error generating coordinates: ONIOM is enabled "
                    "but no atoms are assigned to the High layer; use "
                    "Assign Layers... in the ONIOM panel."
                )
            low_spec = self.oniom_low_edit.text().strip()
            if not low_spec:
                return (
                    "# Error generating coordinates: the ONIOM Low "
                    "layer model chemistry is empty."
                )
            medium_spec = self.oniom_medium_edit.text().strip()
            three_layer = bool(medium_spec)
            medium = self._oniom_valid_medium()
            if three_layer and not medium:
                return (
                    "# Error generating coordinates: a Medium layer model "
                    "chemistry is given but no atoms are assigned to the "
                    "Medium layer; pick them with Assign Layers... "
                    "(Assign to: Medium), or "
                    "empty the Medium layer field for a two-layer job."
                )
            if medium and not three_layer:
                return (
                    "# Error generating coordinates: atoms are assigned to "
                    "the Medium layer but its model chemistry is empty; "
                    "fill it in, or Clear the layers and pick again."
                )
            oniom_route = oniom.build_oniom_route(
                route_line,
                low_spec,
                medium_spec or None,
                self.oniom_options_edit.text(),
            )
            if oniom_route is None:
                return (
                    "# Error generating coordinates: the route already "
                    "requests ONIOM, or no method/basis token was found "
                    "to use as the ONIOM High layer."
                )
            route_line = oniom_route
            if not self._resolve_live_mol():
                return (
                    "# Error generating coordinates: ONIOM needs a "
                    "molecule to assign layers to."
                )
            bonds = oniom.bonds_from_mol(self.mol)
            high = self._oniom_valid_high()
            oniom_layers = {}
            for i in range(self.mol.GetNumAtoms()):
                if i in high:
                    oniom_layers[i] = oniom.LAYER_HIGH
                elif i in medium:
                    oniom_layers[i] = oniom.LAYER_MEDIUM
                else:
                    oniom_layers[i] = oniom.LAYER_LOW
            oniom_links, conflicts = oniom.layered_link_specs(bonds, oniom_layers)
            if conflicts:
                names = ", ".join(str(i + 1) for i in conflicts)
                return (
                    f"# Error generating coordinates: atom(s) {names} are "
                    "bonded to more than one atom of higher layers, but a "
                    "coordinate line can carry only one link atom; adjust "
                    "the layer boundary."
                )
        # The cell is built only when a job step actually writes
        # coordinates from it: a Geom=Check/AllCheck main step reads its
        # geometry (and cell) from the checkpoint file, so building the
        # cell for it would only add a failure mode.
        needs_cell = not geometry_source
        if pbc_on and not needs_cell:
            needs_cell = (
                self.link1_enable.isChecked()
                and "Copy coordinates" in self.link1_geom_src.currentText()
                and not checkpoint_geometry(self.link1_route_edit.toPlainText())
            )
        if pbc_on and needs_cell:
            try:
                cell = self.structure_panel.build_cell()
            except Exception as exc:
                self.structure_panel.refresh_summary(error=str(exc))
                if not geometry_source:
                    return f"# Error generating coordinates: {exc}"
                cell = None
            else:
                if len(cell.atoms) > _MAX_PBC_ATOMS:
                    return (
                        "# Error generating coordinates: the cell expands to "
                        f"{len(cell.atoms)} atoms, over the {_MAX_PBC_ATOMS}-atom "
                        "limit for a Gaussian PBC input; reduce the supercell "
                        "repeats."
                    )
                self._cell_warnings = structure_warnings(cell)
                self.structure_panel.refresh_summary(cell)
        if pbc_on and geometry_source != "allcheck":
            route_line = self._route_with_pbc(route_line)
        lines.append(route_line)
        lines.append("")

        if geometry_source != "allcheck":
            title = self.comment_edit.text().strip() or "Gaussian Job"
            lines.append(title)
            lines.append("")
            model_pair = (
                self.oniom_model_charge_spin.value(),
                self.oniom_model_mult_spin.value(),
            ) if oniom_on else None
            if oniom_on and three_layer:
                lines.append(
                    oniom.format_charge_mult_line_3(
                        (charge, mult),
                        (
                            self.oniom_int_charge_spin.value(),
                            self.oniom_int_mult_spin.value(),
                        ),
                        model_pair,
                    )
                )
            elif oniom_on:
                lines.append(
                    oniom.format_charge_mult_line((charge, mult), model_pair)
                )
            else:
                lines.append(f"{charge} {mult}")

        if cell is not None and not geometry_source:
            coord_lines = self._pbc_coord_lines(cell)
        elif geometry_source:
            coord_lines = []
        else:
            coord_lines = self._get_active_coord_lines()
        if any("Error" in line for line in coord_lines):
            err = "\n".join(line for line in coord_lines if "Error" in line)
            return f"# Error generating coordinates: {err}"
        style = (
            self.coord_format_combo.currentText()
            if hasattr(self, "coord_format_combo")
            else "Cartesian"
        )
        if cell is not None:
            style = "Cartesian"
        if oniom_on and not geometry_source:
            if not style.startswith("Cartesian"):
                return (
                    "# Error generating coordinates: ONIOM layer "
                    "suffixes need Cartesian coordinates; switch the "
                    "Coordinate Format to Cartesian (XYZ)."
                )
            written_lines = oniom.decorate_coord_lines(
                coord_lines, oniom_layers, oniom_links
            )
        else:
            written_lines = coord_lines
        if not geometry_source:
            lines.extend(
                coordinates_for_route(written_lines, "gaussian", route_line, style)
            )
            if cell is not None:
                lines.extend(self._tv_lines(cell, route_line))
        if geometry_source != "allcheck":
            lines.append("")

        tail = self.tail_edit.toPlainText().strip()
        if tail:
            lines.append(tail)

        output = re.search(
            r"\boutput\s*=\s*\(?\s*(wfn|wfx)\b", route_line, re.IGNORECASE
        )
        named = re.search(r"(?m)^\s*\S+\.wf[nx]\s*\Z", tail, re.IGNORECASE)
        if output and not named:
            ext = output[1].lower()
            if tail:
                lines.append("")  # its own section, as in the Link1 step
            lines.append(f"{self._wfn_filename_hint()}.{ext}")

        # Trim trailing blanks, then require exactly two trailing newlines.
        while lines and lines[-1] == "":
            lines.pop()
        content = "\n".join(lines) + "\n"

        if self.link1_enable.isChecked():
            link1_route = self.link1_route_edit.toPlainText().strip()
            if not link1_route.startswith("#"):
                link1_route = "# " + link1_route
            link1_lines = [
                "--Link1--",
                f"%chk={chk}",
            ]
            link1_lines.append(f"%nprocshared={self.nproc_spin.value()}")
            link1_lines.append(self._mem_line())
            copy_coords = "Copy coordinates" in self.link1_geom_src.currentText()
            link1_source = checkpoint_geometry(link1_route)
            if not copy_coords and not link1_source:
                link1_route += " Geom=Check"
                link1_source = "check"
            if cell is not None and link1_source != "allcheck":
                link1_route = self._route_with_pbc(link1_route)
            link1_lines.append(link1_route)
            link1_lines.append("")
            if link1_source != "allcheck":
                link1_lines.append(
                    self.link1_title_edit.text().strip() or "Gaussian Job"
                )
                link1_lines.append("")
                link1_lines.append(f"{charge} {mult}")
            if copy_coords and not link1_source:
                if cell is not None:
                    link1_lines.extend(
                        coordinates_for_route(
                            self._pbc_coord_lines(cell),
                            "gaussian",
                            link1_route,
                            "Cartesian",
                        )
                    )
                    link1_lines.extend(self._tv_lines(cell, link1_route))
                else:
                    if not coord_lines:
                        coord_lines = self._get_active_coord_lines()
                    link1_lines.extend(
                        coordinates_for_route(
                            # Layers belong to an ONIOM step only.
                            written_lines
                            if "oniom(" in link1_route.lower()
                            else coord_lines,
                            "gaussian",
                            link1_route,
                            style,
                        )
                    )

            link1_tail = self.link1_tail_edit.toPlainText().strip()
            if link1_tail:
                if link1_source != "allcheck":
                    link1_lines.append("")
                link1_lines.append(link1_tail)
            output = re.search(
                r"\boutput\s*=\s*\(?\s*(wfn|wfx)\b", link1_route, re.IGNORECASE
            )
            if output:
                link1_lines.extend(
                    ["", f"{self._wfn_filename_hint()}-link1.{output[1].lower()}"]
                )

            while link1_lines and link1_lines[-1] == "":
                link1_lines.pop()

            content = content.rstrip("\n") + "\n\n" + "\n".join(link1_lines) + "\n"

        # Gaussian requires the file to end with a blank line.
        content = content.rstrip("\n") + "\n\n"
        return content

    # ------------------------------------------------------------------
    # Keyword builder
    # ------------------------------------------------------------------

    def open_keyword_builder(self):
        self._resolve_live_mol()
        # The builder picks atoms in the same 3D view (ModRedundant);
        # two pickers on one view would both act on every click.
        self._close_oniom_layer_dialog()
        if (
            getattr(self, "builder_dialog", None) is not None
            and self.builder_dialog is not None
        ):
            # The last job's scan rows would turn this route into a scan.
            self.builder_dialog.load_modredundant_lines([])
            self.builder_dialog.parse_route(self.keywords_edit.toPlainText())
            self.builder_dialog.mol = self.mol
            self._load_builder_constraints()
            self.builder_dialog.store_state()
            self.builder_dialog.show()
            self.builder_dialog.raise_()
            self.builder_dialog.activateWindow()
            return

        self.builder_dialog = GaussianRouteBuilderDialog(
            self,
            self.keywords_edit.toPlainText(),
            mol=self.mol,
            main_window=self.parent(),
        )
        self._load_builder_constraints()
        self.builder_dialog.store_state()
        self.builder_dialog.finished.connect(lambda r: self.on_builder_finished(r))
        self.builder_dialog.show()

    def _load_builder_constraints(self):
        """Sync tail ModRedundant lines into the builder's constraint table."""
        try:
            _, modred = self._split_tail_modredundant(self.tail_edit.toPlainText())
            self.builder_dialog.load_modredundant_lines(modred)
        except Exception as _e:
            logging.warning("_load_builder_constraints: %s", _e)

    def on_builder_finished(self, result):
        if result == QDialog.DialogCode.Accepted:
            if getattr(self, "builder_dialog", None) is not None:
                route = self.builder_dialog.get_route()
                self.keywords_edit.setPlainText(route)
                self._sync_modredundant_lines()
                self._auto_insert_tail_for_route(route)
        self.update_preview()

    def _auto_insert_tail_for_route(self, route):
        """Insert required tail sections implied by route keywords.

        Mirrors ORCA Pro's _auto_insert_blocks_for_route: Pop=NBORead (and the NBO 6 /
        NBO 7 forms NBO6Read / NBO7Read) is meaningless without a $NBO section
        after the coordinates.
        """
        route_upper = route.upper()
        current = self.tail_edit.toPlainText()
        current_upper = current.upper()

        additions = []
        if _NBO_READ_RE.search(route_upper) and "$NBO" not in current_upper:
            nbo = TAIL_TEMPLATES.get("NBO Analysis ($NBO)")
            if nbo:
                additions.append(nbo.rstrip("\n"))

        if not additions:
            return
        # A section of its own, after what is there.
        text = current.rstrip() + "\n\n" if current.strip() else ""
        self.tail_edit.setPlainText(text + "\n".join(additions) + "\n")

    @staticmethod
    def _split_tail_modredundant(text):
        """Split tail text into (other_lines, modredundant_lines)."""
        others = []
        modred = []
        for line in text.splitlines():
            if parse_modredundant_line(line):
                modred.append(line.strip())
            else:
                others.append(line)
        return others, modred

    def _sync_modredundant_lines(self):
        """Replace the tail's ModRedundant lines with the builder's table.

        Full sync, not append: rows removed or edited in the builder's
        Constraints/Scan tab disappear from / change in the tail too.
        Non-constraint tail content (Gen basis, $NBO, ...) is preserved.
        """
        builder = getattr(self, "builder_dialog", None)
        if builder is None:
            return
        try:
            new_lines = builder.get_modredundant_lines()
        except Exception as _e:
            logging.warning("_sync_modredundant_lines: %s", _e)
            return
        current = self.tail_edit.toPlainText()
        old_lines = self._split_tail_modredundant(current)[1]
        if old_lines == new_lines and not _modredundant_misplaced(current):
            return
        keywords = getattr(self, "keywords_edit", None)
        route = keywords.toPlainText() if keywords is not None else ""
        self.tail_edit.setPlainText(
            _tail_with_modredundant(
                current,
                new_lines,
                connectivity=re.search(r"\bgeom\b[^/]*connect", route, re.IGNORECASE)
                is not None,
            )
        )

    # ------------------------------------------------------------------
    # Save
    # ------------------------------------------------------------------

    def _refuse_failed_input(self):
        """True, with the reason shown, when the preview is an error and no input."""
        content = str(getattr(self, "_current_content", ""))
        if getattr(self, "_text_override", False) or not content.startswith(
            "# Error generating coordinates"
        ):
            return False
        QMessageBox.critical(self, "Error", content.lstrip("# "))
        return True

    def save_file(self):
        self._follow_molecule()
        if self._refuse_failed_input():
            return
        coordinate_free = bool(checkpoint_geometry(self.keywords_edit.toPlainText()))
        if (
            self.link1_enable.isChecked()
            and "Copy coordinates" in self.link1_geom_src.currentText()
            and not checkpoint_geometry(self.link1_route_edit.toPlainText())
        ):
            coordinate_free = False
        coord_lines = (
            []
            if getattr(self, "_text_override", False) or coordinate_free
            else self._get_active_coord_lines()
        )
        if any("Error" in line for line in coord_lines):
            err = "\n".join(line for line in coord_lines if "Error" in line)
            QMessageBox.critical(self, "Error", f"Coordinate Generation Failed:\n{err}")
            return

        default_dir = os.getcwd()
        default_base = "gaussian_job.gjf"

        if self.filename:
            if os.path.isabs(self.filename):
                default_dir = os.path.dirname(self.filename)
            norm_name = self.filename.replace("\\", "/")
            base_name = norm_name.split("/")[-1]
            if base_name:
                default_base = os.path.splitext(base_name)[0]

        default_base = re.sub(r'[\\/*?:"<>|]', "_", default_base).strip()
        default_base = default_base.lstrip("_")
        if not default_base:
            default_base = "gaussian_job"
        if default_base.lower().endswith((".gjf", ".com")):
            default_base = os.path.splitext(default_base)[0]

        if getattr(self, "auto_suffix_cb", None) and self.auto_suffix_cb.isChecked():
            suffix = self._auto_suffix()
            if suffix and not default_base.endswith(suffix):
                default_base += suffix

        default_base += ".gjf"
        default_full = os.path.join(default_dir, default_base)

        file_path, _ = QFileDialog.getSaveFileName(
            self,
            "Save Gaussian Input",
            default_full,
            "Gaussian Input (*.gjf *.com);;All Files (*)",
        )

        if file_path:
            try:
                content = self.preview_text.toPlainText()
                saved_base = os.path.splitext(os.path.basename(file_path))[0]
                if (
                    not getattr(self, "_text_override", False)
                    and not self.chk_edit.text().strip()
                ):
                    content = self._rewrite_chk(content, saved_base)
                if not getattr(self, "_text_override", False):
                    content = self._rewrite_wavefunction_name(
                        content, self._wfn_filename_hint(), saved_base
                    )

                write_input(file_path, content)
                if (
                    not getattr(self, "_text_override", False)
                    and not self.chk_edit.text().strip()
                ):
                    self._remember_generated_reference(
                        "generated_chk", f"{saved_base}.chk"
                    )

                if getattr(self, "_text_override", False):
                    self.preview_text.setPlainText(content)
                else:
                    self._write_generated_preview(content)
                self.current_inp_file = file_path
                self._saved_inp_content = content
                self._update_title()
            except Exception as e:
                QMessageBox.critical(self, "Error", f"Failed to save file:\n{e!s}")

    def _auto_suffix(self):
        kw = self.keywords_edit.toPlainText().upper()
        for suffix, matcher in _AUTO_SUFFIX_RULES:
            if matcher(kw):
                return suffix
        return ""

    @staticmethod
    def _rewrite_wavefunction_name(content, old_base, new_base):
        """Name the WFN/WFX files after the saved input, as the checkpoint is."""
        return re.sub(
            rf"^{re.escape(old_base)}((?:-link1)?\.wf[nx])$",
            lambda match: new_base + match[1],
            content,
            flags=re.MULTILINE,
        )

    @staticmethod
    def _rewrite_chk(content, base_name):
        """Rewrite every %chk= line to use the saved file's basename.

        The --Link1-- section repeats %chk so it can read Job 1's
        checkpoint; all occurrences must stay in sync with the filename.
        """
        chk_line = f"%chk={base_name}.chk"
        if re.search(r"^%chk=.*$", content, re.MULTILINE | re.IGNORECASE):
            content = re.sub(
                r"^%chk=.*$",
                chk_line,
                content,
                flags=re.MULTILINE | re.IGNORECASE,
            )
        return content

    # ------------------------------------------------------------------
    # Preset Management
    # ------------------------------------------------------------------

    def load_presets_from_file(self):
        self.presets_data = {}
        if os.path.exists(SETTINGS_FILE):
            try:
                with open(SETTINGS_FILE, "r", encoding="utf-8") as f:
                    self.presets_data = json.load(f)
            except Exception as e:
                logging.warning("Error loading presets: %s", e)

        if "Default" not in self.presets_data:
            self.presets_data["Default"] = {
                "nproc": 4,
                "mem_val": 4,
                "mem_unit": "GB",
                "chk": "",
                "oldchk": "",
                "route": "#P B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ Opt Freq",
                "tail": "",
                "link1_enabled": False,
                "link1_route": "#P B3LYP/6-31G(d) Freq Geom=Check Guess=Read",
                "link1_title": "Generated by MoleditPy Gaussian Input Generator Pro Plugin",
                "link1_geom_src": "Checkpoint (Geom=Check Guess=Read)",
                "link1_tail": "",
                "coord_format": "Cartesian (XYZ)",
            }

        if "Global" in self.presets_data:
            global_cfg = self.presets_data["Global"]
            if hasattr(self, "auto_suffix_cb") and "auto_suffix" in global_cfg:
                self.auto_suffix_cb.setChecked(global_cfg["auto_suffix"])
            if hasattr(self, "relay_tag_edit") and "relay_tag" in global_cfg:
                self.relay_tag_edit.setText(global_cfg["relay_tag"])

        self.update_preset_combo()

    def update_preset_combo(self):
        current = self.preset_combo.currentText()
        self.preset_combo.blockSignals(True)
        self.preset_combo.clear()

        keys = [k for k in self.presets_data.keys() if k != "Global"]
        self.preset_combo.addItems(sorted(keys))
        if current in self.presets_data:
            self.preset_combo.setCurrentText(current)
        elif "Default" in self.presets_data:
            self.preset_combo.setCurrentText("Default")
        self.preset_combo.blockSignals(False)
        self.apply_selected_preset()

    def apply_selected_preset(self):
        name = self.preset_combo.currentText()
        if name not in self.presets_data:
            return
        data = self.presets_data[name]
        self.nproc_spin.setValue(data.get("nproc", 4))
        self.mem_spin.setValue(data.get("mem_val", 4))
        self.mem_unit.setCurrentText(data.get("mem_unit", "GB"))
        self.chk_edit.setText(data.get("chk", ""))
        self.oldchk_edit.setText(data.get("oldchk", ""))
        self.keywords_edit.setText(
            data.get("route", "#P B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ Opt Freq")
        )
        self.tail_edit.setPlainText(data.get("tail", ""))
        self.link1_enable.setChecked(data.get("link1_enabled", False))
        self.link1_route_edit.setPlainText(
            data.get("link1_route", "#P B3LYP/6-31G(d) Freq Geom=Check Guess=Read")
        )
        self.link1_title_edit.setText(
            data.get(
                "link1_title",
                "Generated by MoleditPy Gaussian Input Generator Pro Plugin",
            )
        )
        src = data.get("link1_geom_src", "")
        if src:
            self.link1_geom_src.setCurrentText(src)
        self.link1_tail_edit.setPlainText(data.get("link1_tail", ""))
        self.coord_format_combo.setCurrentText(
            data.get("coord_format", "Cartesian (XYZ)")
        )
        self._update_link1_ui()
        self.update_preview()

    def save_preset_dialog(self):
        name, ok = QInputDialog.getText(self, "Save Preset", "Preset Name:")
        if ok and name:
            self.presets_data[name] = {
                "nproc": self.nproc_spin.value(),
                "mem_val": self.mem_spin.value(),
                "mem_unit": self.mem_unit.currentText(),
                "chk": self.chk_edit.text(),
                "oldchk": self.oldchk_edit.text(),
                "route": self.keywords_edit.toPlainText(),
                "tail": self.tail_edit.toPlainText(),
                "link1_enabled": self.link1_enable.isChecked(),
                "link1_route": self.link1_route_edit.toPlainText(),
                "link1_title": self.link1_title_edit.text(),
                "link1_geom_src": self.link1_geom_src.currentText(),
                "link1_tail": self.link1_tail_edit.toPlainText(),
                "coord_format": self.coord_format_combo.currentText(),
            }
            self.save_presets_to_file()
            self.update_preset_combo()
            self.preset_combo.setCurrentText(name)

    def delete_preset(self):
        name = self.preset_combo.currentText()
        if name == "Default":
            QMessageBox.warning(self, "Warning", "Cannot delete Default preset.")
            return
        confirm = QMessageBox.question(self, "Confirm", f"Delete preset '{name}'?")
        if confirm == QMessageBox.StandardButton.Yes:
            del self.presets_data[name]
            self.save_presets_to_file()
            self.update_preset_combo()

    def save_presets_to_file(self):
        try:
            with open(SETTINGS_FILE, "w", encoding="utf-8") as f:
                json.dump(self.presets_data, f, indent=4)
        except OSError as e:
            QMessageBox.warning(self, "Error", f"Failed to save presets: {e}")

    def save_global_settings(self):
        if not getattr(self, "ui_ready", False):
            return
        if not hasattr(self, "presets_data"):
            self.presets_data = {}
        if "Global" not in self.presets_data:
            self.presets_data["Global"] = {}
        if hasattr(self, "auto_suffix_cb"):
            self.presets_data["Global"]["auto_suffix"] = self.auto_suffix_cb.isChecked()
        self.save_presets_to_file()

    # ------------------------------------------------------------------
    # Charge/Mult Logic
    # ------------------------------------------------------------------

    def calc_initial_charge_mult(self):
        mol = self._charge_molecule()
        if not mol:
            return
        try:
            self._charge_signature = _charge_signature(mol)
            charge = sum(atom.GetFormalCharge() for atom in mol.GetAtoms())
            num_radical = sum(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms())
            self.charge_spin.setValue(int(charge))
            self.mult_spin.setValue(int(num_radical + 1))
            self.validate_charge_mult()
        except Exception as _e:
            logging.warning("calc_initial_charge_mult failed: %s", _e)

    def validate_charge_mult(self):
        mol = self._charge_molecule()
        if not mol:
            return
        try:
            charge = self.charge_spin.value()
            mult = self.mult_spin.value()
            total_electrons = _electron_count(mol, charge)
            is_valid = (
                0 <= mult - 1 <= total_electrons
                and (total_electrons - mult + 1) % 2 == 0
            )
            if is_valid:
                self.charge_spin.setPalette(self.default_palette)
                self.mult_spin.setPalette(self.default_palette)
            else:
                p = self.charge_spin.palette()
                p.setColor(QPalette.ColorRole.Base, QColor("#FFDDDD"))
                p.setColor(QPalette.ColorRole.Text, Qt.GlobalColor.red)
                self.charge_spin.setPalette(p)
                self.mult_spin.setPalette(p)
            self.update_preview()
        except Exception as _e:
            logging.warning("validate_charge_mult failed: %s", _e)

    # ------------------------------------------------------------------
    # Window lifecycle
    # ------------------------------------------------------------------

    def _confirm_discard(self):
        """True when it is safe to close: saved, unchanged, or the user said so."""
        if not (self.current_inp_file and self._is_modified()):
            return True
        name = os.path.basename(self.current_inp_file)
        reply = QMessageBox.question(
            self,
            "Unsaved Changes",
            f'Save changes to "{name}"?',
            QMessageBox.StandardButton.Save
            | QMessageBox.StandardButton.Discard
            | QMessageBox.StandardButton.Cancel,
        )
        if reply == QMessageBox.StandardButton.Save:
            self._save_current_file()
            return not self._is_modified()  # False when the save failed
        return reply != QMessageBox.StandardButton.Cancel

    def _close_builder(self):
        if getattr(self, "builder_dialog", None) is not None and self.builder_dialog:
            self.builder_dialog.close()

    def closeEvent(self, event):
        if not self._confirm_discard():
            event.ignore()
            return
        # After the question, not before: cancelling the close used to leave the
        # builder window already shut behind a dialog that stayed open.
        self._close_builder()
        self._stop_oniom_picking()
        # Accepted rather than delegated: QDialog's own closeEvent calls
        # reject(), which now asks the same question again.
        event.accept()

    def _is_modified(self):
        if self.current_inp_file is None or self._saved_inp_content is None:
            return False
        return self.preview_text.toPlainText() != self._saved_inp_content

    def _update_title(self):
        base = f"{PLUGIN_NAME} v{PLUGIN_VERSION}"
        if getattr(self, "_project_detached", False):
            base += " — Detached input"
        if self.current_inp_file:
            name = os.path.basename(self.current_inp_file)
            dirty = " *" if self._is_modified() else ""
            self.setWindowTitle(f"{name}{dirty} — {base}")
        else:
            self.setWindowTitle(f"{base} *")

    def _save_current_file(self):
        if not self.current_inp_file:
            return
        self._follow_molecule()
        if self._refuse_failed_input():
            return
        try:
            saved_base = os.path.splitext(os.path.basename(self.current_inp_file))[0]
            content = self.preview_text.toPlainText()
            if (
                not getattr(self, "_text_override", False)
                and not self.chk_edit.text().strip()
            ):
                content = self._rewrite_chk(content, saved_base)
            write_input(self.current_inp_file, content)
            if (
                not getattr(self, "_text_override", False)
                and not self.chk_edit.text().strip()
            ):
                self._remember_generated_reference("generated_chk", f"{saved_base}.chk")
            if getattr(self, "_text_override", False):
                self.preview_text.setPlainText(content)
            else:
                self._write_generated_preview(content)
            self._saved_inp_content = content
            self._current_content = content
            self._update_title()
        except Exception as e:
            QMessageBox.critical(self, "Save Error", f"Could not save file:\n{e}")

    def _on_ctrl_s(self):
        if self.current_inp_file:
            self._save_current_file()
        else:
            self.save_file()

    def accept(self):
        self._close_builder()
        self._stop_oniom_picking()
        super().accept()

    def reject(self):
        # Esc and the window's own Close both arrive here without a closeEvent,
        # so the unsaved-changes question has to be asked here too. It was not:
        # one press of Esc threw away an edited input file with no prompt at
        # all, while closing the same window with the X button asked.
        if not self._confirm_discard():
            return
        self._close_builder()
        self._stop_oniom_picking()
        super().reject()

    def keyPressEvent(self, event):
        if event.key() == Qt.Key.Key_Escape:
            focused = self.focusWidget()
            if isinstance(focused, (QLineEdit, QComboBox, QSpinBox, QTextEdit)):
                focused.clearFocus()
                return
        super().keyPressEvent(event)
