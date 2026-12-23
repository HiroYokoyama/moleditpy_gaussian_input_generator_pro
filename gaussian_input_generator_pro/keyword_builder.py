import logging
import math
import re

from PySide6 import QtCore
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QCompleter,
    QDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from .constants import (
    ALL_GAUSSIAN_BASIS_SETS,
    ALL_GAUSSIAN_METHODS,
    DEF2_BASIS_SETS,
    DFT_METHODS,
    DISPERSION_OPTIONS,
    DOUBLE_HYBRID_METHODS,
    DUNNING_BASIS_SETS,
    ECP_BASIS_SETS,
    GAUSSIAN_SEARCH_CATALOG,
    GAUSSIAN_SOLVENTS,
    GRID_OPTIONS,
    HF_METHODS,
    JOB_TYPES,
    POP_OPTIONS,
    POPLE_BASIS_SETS,
    SCF_GUESS_OPTIONS,
    SEMI_EMPIRICAL_METHODS,
    SOLVATION_MODELS,
    WAVEFUNCTION_METHODS,
)
from .mixins import Dialog3DPickingMixin
from .wheel_guard import install_wheel_guard

_MODRED_PREFIXES = {1: "X", 2: "B", 3: "A", 4: "D"}
_MODRED_PREFIX_COUNTS = {"X": 1, "B": 2, "A": 3, "D": 4}
_MODRED_LINE_RE = re.compile(
    r"^\s*([XBAD])((?:\s+\d+){1,4})\s+([FS])(?:\s+(\d+)\s+([0-9.eE+-]+))?\s*$",
    re.IGNORECASE,
)


_METHOD_NAMES = {name.upper() for name in ALL_GAUSSIAN_METHODS}


def format_step_size(value):
    """A scan step with at least two decimals and none of its digits rounded away."""
    text = f"{float(value):.6f}".rstrip("0")
    whole, _, decimals = text.partition(".")
    return f"{whole}.{decimals.ljust(2, '0')}"


def _positive_number(text):
    try:
        value = float(text)
    except ValueError:
        return False
    return math.isfinite(value) and value > 0


def format_modredundant_line(indices, is_scan=False, steps=10, step_size=0.1):
    """Format a Gaussian ModRedundant line from 1-based atom indices.

    Freeze:  ``B 1 2 F``   Scan: ``B 1 2 S 10 0.10``
    """
    prefix = _MODRED_PREFIXES.get(len(indices))
    if prefix is None:
        raise ValueError(f"ModRedundant needs 1-4 atoms, got {len(indices)}")
    idx_str = " ".join(str(i) for i in indices)
    if is_scan:
        return f"{prefix} {idx_str} S {int(steps)} {format_step_size(step_size)}"
    return f"{prefix} {idx_str} F"


def parse_modredundant_line(line):
    """Parse a builder-format ModRedundant line.

    Returns (indices_1based, is_scan, steps, step_size) or None when the
    line is not a constraint line (Gen basis, $NBO, comments, ...).
    """
    m = _MODRED_LINE_RE.match(line)
    if not m:
        return None
    prefix = m.group(1).upper()
    indices = [int(x) for x in m.group(2).split()]
    if _MODRED_PREFIX_COUNTS[prefix] != len(indices):
        return None
    is_scan = m.group(3).upper() == "S"
    if is_scan and not m.group(4):
        return None
    steps = int(m.group(4)) if m.group(4) else 10
    step_size = float(m.group(5)) if m.group(5) else 0.1
    return indices, is_scan, steps, step_size


def _split_route_tokens(route):
    """Split a route line on whitespace, but keep parenthesised groups intact."""
    tokens = []
    buf = ""
    depth = 0
    for ch in route:
        if ch == "(":
            depth += 1
            buf += ch
        elif ch == ")":
            depth = max(0, depth - 1)
            buf += ch
        elif ch.isspace() and depth == 0:
            if buf:
                tokens.append(buf)
                buf = ""
        else:
            buf += ch
    if buf:
        tokens.append(buf)
    return tokens


# Spellings Gaussian accepts for the same route keyword.
_ROUTE_KEY_ALIASES = {
    "INT": "INTEGRAL",
    "POPULATION": "POP",
    "SYMM": "SYMMETRY",
    # The same calculation with or without the Tamm-Dancoff approximation.
    "TDA": "TD",
}

# Options of one keyword that exclude each other, for each keyword the
# controls write. An option in none of the groups stands beside the others.
_OPTION_GROUPS = {
    "OPT": (
        {"TIGHT", "VERYTIGHT", "LOOSE", "EXPERT"},
        {"TS", "QST2", "QST3"},
        {"CALCFC", "CALCALL", "READFC", "RCFC", "READCARTESIANFC", "NEWESTMFC"},
        {"CARTESIAN", "REDUNDANT", "ZMATRIX", "Z-MATRIX"},
    ),
    "FREQ": ({"RAMAN", "NORAMAN", "NRAMAN", "NNRAMAN"},),
    "IRC": (
        {"CALCFC", "CALCALL", "RCFC", "READFC", "READCARTESIANFC"},
        {"FORWARD", "REVERSE", "DOWNHILL"},
    ),
    "SCF": (
        {"QC", "XQC", "YQC", "DM"},
        {"TIGHT", "VERYTIGHT", "SLEAZY", "CONVER"},
    ),
    "SCRF": ({"PCM", "IEFPCM", "CPCM", "SMD", "DIPOLE", "IPCM", "SCIPCM", "ONIOMPCM"},),
    "TD": ({"SINGLETS", "TRIPLETS", "50-50"},),
    "POP": (
        {"NBO", "NBOREAD", "NBO6", "NBO6READ", "NBO7", "NBO7READ"},
        {"MK", "CHELP", "CHELPG", "HLY", "HLYGAT"},
        {"NONE", "MINIMAL", "REG", "FULL"},
    ),
    "NMR": ({"GIAO", "CSGT", "IGAIM", "SINGLEORIGIN"},),
    "GUESS": ({"READ", "CHECK", "TCHECK", "HARRIS", "HUCKEL", "CORE", "INDO", "AM1"},),
    "OUTPUT": ({"WFN", "WFX"},),
    "POLAR": ({"OPTROT", "GAMMA", "DCSHG"},),
}
# One value only: a new choice replaces whatever was there.
_SINGLE_OPTION_KEYS = {"DENSITY", "SYMMETRY", "EMPIRICALDISPERSION"}
# Options kept when the last control of the keyword is switched off.
_STANDALONE_OPTION_KEYS = {"SCF", "INTEGRAL"}
_JOB_KEYS = {"OPT", "FREQ", "IRC", "STABLE", "SCAN"}
_IRC_FORCE_CONSTANTS = {
    "CALCFC",
    "CALCALL",
    "RCFC",
    "READFC",
    "READCARTESIANFC",
    "RESTART",
}


def _split_route_options(inner):
    """Split the inside of ``Kw=(a, b=c d)`` on commas/whitespace at depth 0."""
    opts = []
    buf = ""
    depth = 0
    for ch in inner:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth = max(0, depth - 1)
        if depth == 0 and (ch == "," or ch.isspace()):
            if buf:
                opts.append(buf)
            buf = ""
            continue
        buf += ch
    if buf:
        opts.append(buf)
    return _join_solvent_names(opts)


_SOLVENT_NAMES = {name.casefold(): name for name in GAUSSIAN_SOLVENTS}


def _join_solvent_names(opts):
    """Put a solvent such as N,N-DiMethylFormamide back into one option."""
    joined = []
    index = 0
    while index < len(opts):
        opt = opts[index]
        end = index + 1
        if opt.casefold().startswith("solvent="):
            for stop in range(len(opts), index + 1, -1):
                whole = ",".join(opts[index:stop])
                if whole.split("=", 1)[1].casefold() in _SOLVENT_NAMES:
                    opt, end = whole, stop
                    break
        joined.append(opt)
        index = end
    return joined


def _parse_route_token(token):
    """Split one route token into (name, key, options).

    ``Opt=(TS,CalcFC)`` -> ("Opt", "OPT", ["TS", "CalcFC"]); ``Opt=TS`` and
    ``Integral(UltraFine)`` take the same shape. Returns None for the ``#``
    print-level token and for the method/basis token, which have no options.
    """
    if not token or token.startswith("#"):
        return None
    m = re.match(r"^([^=(]+)(.*)$", token, re.DOTALL)
    if not m:
        return None
    name, rest = m.group(1), m.group(2).strip()
    if "/" in name:
        return None
    if rest.startswith("="):
        rest = rest[1:].strip()
    if rest.startswith("(") and rest.endswith(")"):
        opts = _split_route_options(rest[1:-1])
    elif rest:
        opts = [rest]
    else:
        opts = []
    key = name.upper()
    if key in ("NOSYMM", "NOSYMMETRY"):
        return "Symmetry", "SYMMETRY", ["None"]
    return name, _ROUTE_KEY_ALIASES.get(key, key), opts


def _route_keywords(route):
    """{key: (token, name, options)} for every option-bearing route keyword."""
    found = {}
    for token in _split_route_tokens(route or ""):
        parsed = _parse_route_token(token)
        if parsed is None:
            continue
        name, key, opts = parsed
        if key in found:
            prev_token, prev_name, prev_opts = found[key]
            found[key] = (prev_token + " " + token, prev_name, prev_opts + opts)
        else:
            found[key] = (token, name, opts)
    return found


def _option_key(opt):
    return opt.split("=", 1)[0].upper() if "=" in opt else None


def _canonical_option(key, opt):
    """One spelling for an option Gaussian accepts in several."""
    text = opt.upper()
    if key == "INTEGRAL":
        text = text.removeprefix("GRID=")
        return {"FINE": "FINEGRID"}.get(text, text)
    if key == "POP" and text == "REGULAR":
        return "REG"
    return text


def _options_conflict(key, new, old):
    """True when choosing *new* takes the place of *old*."""
    new, old = _canonical_option(key, new), _canonical_option(key, old)
    if new == old:
        return True
    if key == "INTEGRAL":
        grids = {grid.upper() for grid in GRID_OPTIONS} | {"COARSE", "COARSEGRID"}
        return new in grids and (old in grids or old.isdigit())
    if key in _SINGLE_OPTION_KEYS:
        return True
    if "=" in new and new.split("=", 1)[0] == old.split("=", 1)[0]:
        return True
    new, old = new.split("=", 1)[0], old.split("=", 1)[0]
    return any(new in group and old in group for group in _OPTION_GROUPS.get(key, ()))


def _merge_route_options(key, opts, extras, chosen=()):
    """Add *extras* to the options a control wrote.

    An ``x=`` extra replaces the control's ``x=``, which could not show it,
    but nothing in *chosen*, set after the route was read, gives way.
    """
    merged = list(opts)
    for extra in extras:
        if any(_options_conflict(key, new, extra) for new in chosen):
            continue
        option = _option_key(extra)
        if option is not None:
            same = [i for i, o in enumerate(merged) if _option_key(o) == option]
            if same:
                merged[same[0]] = extra
                continue
        if _canonical_option(key, extra) not in {
            _canonical_option(key, o) for o in merged
        }:
            merged.append(extra)
    return merged


def _route_token(name, opts):
    return f"{name}=({', '.join(opts)})" if opts else name


def _apply_route_residual(dialog, route_parts):
    """Put back what parse_route read but the controls cannot express."""
    extras = dict(getattr(dialog, "_route_extra_opts", {}) or {})
    as_read = getattr(dialog, "_route_as_read", {}) or {}
    passthrough = list(getattr(dialog, "_route_passthrough", []) or [])
    if passthrough and dialog.job_type.currentText() != getattr(
        dialog, "_route_job", dialog.job_type.currentText()
    ):
        # Another job was chosen: the old one's keywords go with it.
        passthrough = [
            token
            for token in passthrough
            if (_parse_route_token(token) or ("", ""))[1] not in _JOB_KEYS
        ]
    unwritten = []
    for token in passthrough:
        parsed = _parse_route_token(token)
        if parsed is None:
            unwritten.append((None, token))
        else:
            unwritten.append((parsed[1], token))
    out = []
    written = set()
    for part in route_parts:
        parsed = _parse_route_token(part)
        if parsed is not None:
            name, key, opts = parsed
            written.add(key)
            more = list(extras.get(key, []))
            for other, token in unwritten:
                if other == key:
                    more.extend(_parse_route_token(token)[2])
            if more:
                before = {o.upper() for o in as_read.get(key, [])}
                chosen = [o for o in opts if o.upper() not in before]
                merged = _merge_route_options(key, opts, more, chosen)
                if merged != opts:
                    part = _route_token(name, merged)
        out.append(part)
    for key in _STANDALONE_OPTION_KEYS:
        if extras.get(key) and key not in written:
            out.append(_route_token(key.title() if key != "SCF" else key, extras[key]))
    for key, token in unwritten:
        if key in written and key is not None:
            continue
        if token.casefold() not in {p.casefold() for p in out}:
            out.append(token)
    return out


def _compute_route_residual(dialog, route):
    """Record every option of *route* that the rebuilt route lost."""
    dialog._route_extra_opts = {}
    dialog._route_passthrough = []
    original = _route_keywords(route)
    rebuilt = _route_keywords(dialog.preview_str)
    dialog._route_as_read = {key: opts for key, (_t, _n, opts) in rebuilt.items()}
    dialog._route_job = dialog.job_type.currentText()
    for key, (token, _name, opts) in original.items():
        represented = {
            dialog.method_name.currentText().upper(),
            dialog.basis_set.currentText().upper(),
        }
        if not opts and key in represented:
            continue
        if key not in rebuilt:
            dialog._route_passthrough.extend(_split_route_tokens(token))
            continue
        kept = {_canonical_option(key, o) for o in rebuilt[key][2]}
        missing = [o for o in opts if _canonical_option(key, o) not in kept]
        if missing:
            dialog._route_extra_opts[key] = missing


def _route_with_keyword(route, keyword):
    """*route* with *keyword* chosen: what contradicts it gives way."""
    chosen = {
        parsed[1]: parsed
        for parsed in map(_parse_route_token, _split_route_tokens(keyword))
        if parsed is not None
    }
    drop = set()
    if _JOB_KEYS & set(chosen):
        drop = _JOB_KEYS - set(chosen)
        if "OPT" in chosen and "OPT" in _route_keywords(route):
            drop.discard("FREQ")  # Opt Freq stays a frequency job as well
    out = []
    for token in _split_route_tokens(route):
        parsed = _parse_route_token(token)
        if parsed is not None and parsed[1] in drop:
            continue
        if parsed is not None and parsed[1] in chosen:
            name, key, opts = chosen.pop(parsed[1])
            token = _route_token(name, _merge_route_options(key, opts, parsed[2], opts))
        out.append(token)
    out.extend(_route_token(name, opts) for name, _key, opts in chosen.values())
    return " ".join(out)


def _snapshot_controls(dialog):
    state = {}
    for name, widget in dialog.__dict__.items():
        if isinstance(widget, QComboBox):
            state[name] = widget.currentText()
        elif isinstance(widget, QCheckBox):
            state[name] = widget.isChecked()
        elif isinstance(widget, QSpinBox):
            state[name] = widget.value()
        elif isinstance(widget, QLineEdit):
            state[name] = widget.text()
    return state


def _apply_controls(dialog, state, skip=()):
    for name, val in state.items():
        widget = getattr(dialog, name, None)
        if widget is None or name in skip:
            continue
        if isinstance(widget, QComboBox):
            widget.setCurrentText(val)
        elif isinstance(widget, QCheckBox):
            widget.setChecked(val)
        elif isinstance(widget, QSpinBox):
            widget.setValue(val)
        elif isinstance(widget, QLineEdit):
            widget.setText(val)


def _restore_apply_button(button):
    try:
        button.setText("Apply")
    except RuntimeError:
        pass


class GaussianRouteBuilderDialog(Dialog3DPickingMixin, QDialog):
    """Dialog to construct the Gaussian route (#) line."""

    def __init__(self, parent=None, current_route="", mol=None, main_window=None):
        QDialog.__init__(self, parent)
        Dialog3DPickingMixin.__init__(self)
        self.setWindowTitle("Gaussian Route Builder")
        self.resize(750, 650)
        self.setModal(False)
        self.ui_ready = False
        self.current_route = current_route
        self.mol = mol
        self.main_window = main_window
        self.selected_atoms = []
        # Search results that do not have a dedicated control are retained in
        # the generated route instead of being acknowledged and discarded.
        self._search_extra_keywords = []
        # What parse_route read but no control can express: options to merge
        # into a keyword the builder still writes, and whole keywords to
        # carry through verbatim. Rebuilding a route must never drop them.
        self._route_extra_opts = {}
        self._route_passthrough = []
        self.setup_ui()
        self._default_state = _snapshot_controls(self)
        self.parse_route(current_route)

    # ------------------------------------------------------------------
    # UI construction
    # ------------------------------------------------------------------

    def setup_ui(self):
        layout = QVBoxLayout()

        self.tabs = QTabWidget()

        self.tab_job = QWidget()
        self.setup_job_tab()
        self.tabs.addTab(self.tab_job, "Job Type")

        self.tab_method = QWidget()
        self.setup_method_tab()
        self.tabs.addTab(self.tab_method, "Method/Basis")

        self.tab_solvation = QWidget()
        self.setup_solvation_tab()
        self.tabs.addTab(self.tab_solvation, "Solvation/Dispersion")

        self.tab_tddft = QWidget()
        self.setup_tddft_tab()
        self.tabs.addTab(self.tab_tddft, "TD-DFT")

        self.tab_props = QWidget()
        self.setup_props_tab()
        self.tabs.addTab(self.tab_props, "Properties")

        self.tab_constraints = QWidget()
        self.setup_constraints_tab()
        self.tabs.addTab(self.tab_constraints, "Constraints/Scan")

        self.tab_search = QWidget()
        self.setup_search_tab()
        self.tabs.addTab(self.tab_search, "Search")
        self.tabs.currentChanged.connect(self.on_tab_changed)

        layout.addWidget(self.tabs)

        preview_group = QGroupBox("Route Preview")
        preview_layout = QVBoxLayout()
        self.preview_label = QLabel()
        self.preview_label.setWordWrap(True)
        self.preview_label.setStyleSheet(
            "font-weight: bold; color: blue; font-size: 14px;"
        )
        preview_layout.addWidget(self.preview_label)
        preview_group.setLayout(preview_layout)
        layout.addWidget(preview_group)

        btn_layout = QHBoxLayout()
        self.btn_cancel = QPushButton("Close")
        self.btn_cancel.clicked.connect(self.reject)
        self.btn_cancel.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed
        )
        self.btn_ok = QPushButton("Apply")
        self.btn_ok.clicked.connect(self.accept)
        self.btn_ok.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed
        )
        btn_layout.addWidget(self.btn_cancel)
        btn_layout.addWidget(self.btn_ok)
        layout.addLayout(btn_layout)

        self.setLayout(layout)

        self.connect_signals()
        self.ui_ready = True
        self.update_ui_state()
        self.update_preview()

    def setup_method_tab(self):
        layout = QFormLayout()

        self.print_level = QComboBox()
        self.print_level.addItems(
            [
                "Additional Output (#P)",
                "Normal Output (#N)",
                "Normal Output (#)",
                "Terse Output (#T)",
            ]
        )
        self.print_level.setCurrentIndex(2)
        layout.addRow("Print Level:", self.print_level)

        self.method_type = QComboBox()
        self.method_type.addItems(
            [
                "DFT",
                "Double Hybrid",
                "Wavefunction (MP2/CC)",
                "Hartree-Fock",
                "Semi-Empirical",
                "All Methods",
            ]
        )
        self.method_type.currentIndexChanged.connect(self.update_method_list)
        layout.addRow("Method Type:", self.method_type)

        self.method_name = QComboBox()
        self.method_name.setEditable(True)
        m_completer = QCompleter(ALL_GAUSSIAN_METHODS, self)
        m_completer.setCaseSensitivity(QtCore.Qt.CaseSensitivity.CaseInsensitive)
        m_completer.setFilterMode(QtCore.Qt.MatchFlag.MatchContains)
        self.method_name.setCompleter(m_completer)
        self.update_method_list()
        layout.addRow("Method:", self.method_name)

        self.basis_set = QComboBox()
        self.basis_set.setEditable(True)
        basis_groups = (
            ["--- Pople ---"]
            + POPLE_BASIS_SETS
            + ["--- Dunning (cc-pV) ---"]
            + DUNNING_BASIS_SETS
            + ["--- Karlsruhe (def2) ---"]
            + DEF2_BASIS_SETS
            + ["--- ECP/Gen ---"]
            + ECP_BASIS_SETS
        )
        self.basis_set.addItems(basis_groups)
        b_completer = QCompleter(ALL_GAUSSIAN_BASIS_SETS, self)
        b_completer.setCaseSensitivity(QtCore.Qt.CaseSensitivity.CaseInsensitive)
        b_completer.setFilterMode(QtCore.Qt.MatchFlag.MatchContains)
        self.basis_set.setCompleter(b_completer)
        self.basis_set.setCurrentText("6-31G(d)")
        layout.addRow("Basis Set:", self.basis_set)

        self.second_basis = QLineEdit()
        self.second_basis.setPlaceholderText(
            "optional method/basis of the geometry, e.g. B3LYP/6-31G(d)"
        )
        self.second_basis.setToolTip(
            "What follows // in the route: the level the geometry was optimized "
            "at. A basis set alone means the same method as above."
        )
        layout.addRow("Geometry level (//):", self.second_basis)

        self.tab_method.setLayout(layout)

    def update_method_list(self):
        mtype = self.method_type.currentText()
        current_text = self.method_name.currentText()

        self.method_name.blockSignals(True)
        self.method_name.clear()

        if mtype == "DFT":
            self.method_name.addItems(DFT_METHODS)
        elif mtype == "Double Hybrid":
            self.method_name.addItems(DOUBLE_HYBRID_METHODS)
        elif "Wavefunction" in mtype:
            self.method_name.addItems(WAVEFUNCTION_METHODS)
        elif mtype == "Hartree-Fock":
            self.method_name.addItems(HF_METHODS)
        elif mtype == "Semi-Empirical":
            self.method_name.addItems(SEMI_EMPIRICAL_METHODS)
        else:
            self.method_name.addItems(ALL_GAUSSIAN_METHODS)

        if mtype == "All Methods" and current_text:
            self.method_name.setCurrentText(current_text)
        elif self.method_name.count() > 0:
            self.method_name.setCurrentIndex(0)

        self.method_name.blockSignals(False)
        self.update_ui_state()
        self.update_preview()

    def setup_job_tab(self):
        layout = QVBoxLayout()

        self.job_type = QComboBox()
        self.job_type.addItems(JOB_TYPES)
        layout.addWidget(QLabel("Job Task:"))
        layout.addWidget(self.job_type)
        self.job_type.currentIndexChanged.connect(self.update_ui_state)

        self.opt_group = QGroupBox("Optimization Options")
        opt_layout = QHBoxLayout()
        self.opt_tight = QCheckBox("Tight")
        self.opt_verytight = QCheckBox("VeryTight")
        self.opt_calcfc = QCheckBox("CalcFC")
        self.opt_calcall = QCheckBox("CalcAll")
        self.opt_maxcycles = QSpinBox()
        self.opt_maxcycles.setRange(0, 9999)
        self.opt_maxcycles.setSpecialValueText("(default)")
        self.opt_maxcycles.setPrefix("MaxCycles=")
        opt_layout.addWidget(self.opt_tight)
        opt_layout.addWidget(self.opt_verytight)
        opt_layout.addWidget(self.opt_calcfc)
        opt_layout.addWidget(self.opt_calcall)
        opt_layout.addWidget(self.opt_maxcycles)
        self.opt_group.setLayout(opt_layout)
        layout.addWidget(self.opt_group)

        self.freq_group = QGroupBox("Freq Options")
        freq_layout = QHBoxLayout()
        self.freq_raman = QCheckBox("Raman")
        self.freq_noraman = QCheckBox("NoRaman")
        self.freq_vcd = QCheckBox("VCD")
        self.freq_anharm = QCheckBox("Anharmonic")
        freq_layout.addWidget(self.freq_raman)
        freq_layout.addWidget(self.freq_noraman)
        freq_layout.addWidget(self.freq_vcd)
        freq_layout.addWidget(self.freq_anharm)
        self.freq_group.setLayout(freq_layout)
        layout.addWidget(self.freq_group)

        self.irc_group = QGroupBox("IRC Options")
        irc_layout = QHBoxLayout()
        self.irc_calcfc = QCheckBox("CalcFC")
        self.irc_calcfc.setToolTip(
            "An IRC needs initial force constants. Without CalcFC the route has "
            "to say where they come from, e.g. RCFC."
        )
        self.irc_calcfc.setChecked(True)
        self.irc_maxpoints = QSpinBox()
        self.irc_maxpoints.setRange(0, 999)
        self.irc_maxpoints.setSpecialValueText("(default)")
        self.irc_maxpoints.setPrefix("MaxPoints=")
        irc_layout.addWidget(self.irc_calcfc)
        irc_layout.addWidget(self.irc_maxpoints)
        self.irc_group.setLayout(irc_layout)
        layout.addWidget(self.irc_group)

        layout.addStretch()
        self.tab_job.setLayout(layout)

    def setup_solvation_tab(self):
        layout = QFormLayout()

        self.solv_model = QComboBox()
        self.solv_model.addItems(SOLVATION_MODELS)
        self.solv_model.currentIndexChanged.connect(self.update_ui_state)
        layout.addRow("Solvation Model:", self.solv_model)

        self.solvent = QComboBox()
        self.solvent.setEditable(True)
        self.solvent.addItems(GAUSSIAN_SOLVENTS)
        layout.addRow("Solvent:", self.solvent)

        self.dipole_radius = QLineEdit()
        self.dipole_radius.setPlaceholderText("cavity radius in Angstrom")
        self.dipole_radius.setToolTip(
            "The Dipole (Onsager) model needs the radius of the solute; a "
            "Volume job gives an estimate."
        )
        layout.addRow("Radius a0 (Dipole only):", self.dipole_radius)
        self.dipole_note = QLabel(
            "Dipole needs a radius: give a number above, or a line with the "
            "radius and the dielectric constant in Additional Input."
        )
        self.dipole_note.setWordWrap(True)
        self.dipole_note.setStyleSheet("color: #b35900;")
        self.dipole_note.setVisible(False)
        layout.addRow(self.dipole_note)

        self.dispersion = QComboBox()
        self.dispersion.addItems(DISPERSION_OPTIONS)
        layout.addRow("Dispersion (EmpiricalDispersion):", self.dispersion)

        self.tab_solvation.setLayout(layout)

    def setup_props_tab(self):
        inner = QWidget()
        layout = QFormLayout()

        self.pop_combo = QComboBox()
        self.pop_combo.addItems(POP_OPTIONS)
        layout.addRow("Population Analysis (Pop):", self.pop_combo)

        self.density_chk = QCheckBox("Density=Current")
        layout.addRow(self.density_chk)

        self.symmetry_combo = QComboBox()
        self.symmetry_combo.addItems(
            ["Default", "Loose (Symmetry=Loose)", "None (NoSymm)"]
        )
        layout.addRow("Symmetry:", self.symmetry_combo)

        self.grid_combo = QComboBox()
        self.grid_combo.addItems(GRID_OPTIONS)
        layout.addRow("Integration Grid:", self.grid_combo)

        layout.addRow(QLabel("— NMR / Polarizability —"))
        self.nmr_chk = QCheckBox("NMR (GIAO)")
        layout.addRow(self.nmr_chk)
        self.polar_chk = QCheckBox("Polar")
        layout.addRow(self.polar_chk)

        layout.addRow(QLabel("— Output —"))
        self.output_combo = QComboBox()
        self.output_combo.addItems(["None", "WFN", "WFX"])
        layout.addRow("Output=:", self.output_combo)
        self.gfinput_chk = QCheckBox("GFInput")
        layout.addRow(self.gfinput_chk)

        layout.addRow(QLabel("— SCF —"))
        self.scf_xqc = QCheckBox("XQC")
        layout.addRow(self.scf_xqc)
        self.scf_tight = QCheckBox("Tight")
        layout.addRow(self.scf_tight)
        self.scf_guess = QComboBox()
        self.scf_guess.addItems(SCF_GUESS_OPTIONS)
        layout.addRow("Guess=:", self.scf_guess)

        inner.setLayout(layout)

        scroll = QScrollArea()
        scroll.setWidget(inner)
        install_wheel_guard(inner)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.Shape.NoFrame)

        tab_layout = QVBoxLayout()
        tab_layout.setContentsMargins(0, 0, 0, 0)
        tab_layout.addWidget(scroll)
        self.tab_props.setLayout(tab_layout)

    def setup_tddft_tab(self):
        layout = QFormLayout()

        self.td_method = QComboBox()
        self.td_method.addItems(["None", "TD", "TDA"])
        layout.addRow("Method:", self.td_method)

        self.td_nstates = QSpinBox()
        self.td_nstates.setRange(1, 500)
        self.td_nstates.setValue(6)
        layout.addRow("NStates:", self.td_nstates)

        self.td_states_type = QComboBox()
        self.td_states_type.addItems(["Default", "Singlets", "Triplets", "50-50"])
        layout.addRow("States:", self.td_states_type)

        self.td_root = QSpinBox()
        self.td_root.setRange(0, 500)
        self.td_root.setSpecialValueText("(default)")
        self.td_root.setPrefix("Root=")
        layout.addRow("State of Interest:", self.td_root)

        self.tab_tddft.setLayout(layout)

    def setup_constraints_tab(self):
        layout = QVBoxLayout()

        info_label = QLabel(
            "Select 1-4 atoms in the 3D view to add ModRedundant constraints "
            "or scans.\n1: Atom (X), 2: Distance (B), 3: Angle (A), 4: Dihedral (D)\n"
            "Lines are appended to Additional Input on Apply and require "
            "Opt=ModRedundant (added automatically)."
        )
        info_label.setWordWrap(True)
        layout.addWidget(info_label)

        self.selection_label = QLabel("Selected atoms: None")
        self.selection_label.setStyleSheet("font-weight: bold; color: #D32F2F;")
        layout.addWidget(self.selection_label)

        self.constraint_table = QTableWidget()
        self.constraint_table.setColumnCount(6)
        self.constraint_table.setHorizontalHeaderLabels(
            ["Type", "Atoms (1-based)", "Value", "Scan?", "Steps", "Step Size"]
        )
        self.constraint_table.itemSelectionChanged.connect(
            self.update_selection_display
        )
        self.constraint_table.itemChanged.connect(self.update_preview)
        layout.addWidget(self.constraint_table)

        btn_layout = QHBoxLayout()
        self.btn_add_const = QPushButton("Add Constraint")
        self.btn_add_const.setEnabled(False)
        self.btn_add_const.clicked.connect(self.add_constraint)
        btn_layout.addWidget(self.btn_add_const)

        self.btn_remove_const = QPushButton("Remove Selected")
        self.btn_remove_const.clicked.connect(self.remove_constraint)
        btn_layout.addWidget(self.btn_remove_const)

        self.btn_clear_const = QPushButton("Clear All")
        self.btn_clear_const.clicked.connect(self.clear_all_constraints)
        btn_layout.addWidget(self.btn_clear_const)

        layout.addLayout(btn_layout)
        self.tab_constraints.setLayout(layout)

    # ------------------------------------------------------------------
    # 3D picking (Dialog3DPickingMixin callbacks)
    # ------------------------------------------------------------------

    def on_tab_changed(self, index):
        if self.tabs.currentWidget() == self.tab_constraints:
            self.enable_picking()
        else:
            self.disable_picking()

    def on_atom_picked(self, atom_idx):
        if atom_idx in self.selected_atoms:
            self.selected_atoms.remove(atom_idx)
        else:
            if len(self.selected_atoms) >= 4:
                self.selected_atoms.pop(0)
            self.selected_atoms.append(atom_idx)
        self.update_selection_display()

    def clear_selection(self):
        self.selected_atoms = []
        self.update_selection_display()

    def update_selection_display(self):
        all_to_label = []  # list of (idx, label_text)
        for i, idx in enumerate(self.selected_atoms):
            all_to_label.append((idx, f"P{i + 1}"))

        selected_rows = set(
            index.row() for index in self.constraint_table.selectedIndexes()
        )
        for row in selected_rows:
            idx_item = self.constraint_table.item(row, 1)
            if idx_item:
                try:
                    # Table shows 1-based indices; labels need 0-based
                    row_indices = [int(i) - 1 for i in idx_item.text().split()]
                    for i, idx in enumerate(row_indices):
                        all_to_label.append((idx, f"C{row + 1}:A{i + 1}"))
                except Exception as _e:
                    logging.warning("update_selection_display: %s", _e)

        self.show_atom_labels_for(all_to_label, color="yellow")

        n = len(self.selected_atoms)
        txt = "None"
        can_add = False
        if n > 0:
            indices_txt = ", ".join(str(i + 1) for i in self.selected_atoms)
            types = {1: "Atom", 2: "Distance", 3: "Angle", 4: "Dihedral"}
            txt = f"[{indices_txt}] ({types.get(n, 'Unknown')})"
            can_add = True

        self.selection_label.setText(f"Selected atoms: {txt}")
        self.btn_add_const.setEnabled(can_add)

    def add_constraint(self):
        n = len(self.selected_atoms)
        if n == 0 or not self.mol:
            return
        indices_1based = [i + 1 for i in self.selected_atoms]
        self._insert_constraint_row(indices_1based)
        self.selected_atoms = []
        self.update_selection_display()
        self.update_preview()

    def _insert_constraint_row(
        self, indices_1based, is_scan=False, steps=10, step_size=None
    ):
        """Append a table row for the given 1-based atom indices."""
        n = len(indices_1based)
        c_type = {1: "Atom", 2: "Distance", 3: "Angle", 4: "Dihedral"}.get(n, "")

        val = 0.0
        try:
            from rdkit.Chem import rdMolTransforms

            conf = self.mol.GetConformer()
            zero = [i - 1 for i in indices_1based]
            if n == 2:
                val = rdMolTransforms.GetBondLength(conf, *zero)
            elif n == 3:
                val = rdMolTransforms.GetAngleDeg(conf, *zero)
            elif n == 4:
                val = rdMolTransforms.GetDihedralDeg(conf, *zero)
        except Exception as _e:
            logging.warning("constraint value calc failed: %s", _e)

        row = self.constraint_table.rowCount()
        self.constraint_table.insertRow(row)

        def create_centered_item(text):
            item = QTableWidgetItem(text)
            item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
            return item

        self.constraint_table.setItem(row, 0, create_centered_item(c_type))
        idx_str = " ".join(str(i) for i in indices_1based)
        self.constraint_table.setItem(row, 1, create_centered_item(idx_str))
        self.constraint_table.setItem(row, 2, create_centered_item(f"{val:.3f}"))

        chk_scan = QCheckBox()
        chk_scan.setChecked(is_scan)
        chk_widget = QWidget()
        chk_layout = QHBoxLayout(chk_widget)
        chk_layout.addWidget(chk_scan)
        chk_layout.setAlignment(Qt.AlignmentFlag.AlignCenter)
        chk_layout.setContentsMargins(0, 0, 0, 0)
        self.constraint_table.setCellWidget(row, 3, chk_widget)
        chk_scan.stateChanged.connect(self.update_preview)

        self.constraint_table.setItem(row, 4, create_centered_item(str(int(steps))))
        if step_size is None:
            step_size = 0.1 if n == 2 else 10.0  # Å for bonds, degrees otherwise
        self.constraint_table.setItem(
            row, 5, create_centered_item(format_step_size(step_size))
        )

    def load_modredundant_lines(self, lines):
        """Rebuild the constraint table from tail ModRedundant lines (sync in)."""
        parsed = [p for p in (parse_modredundant_line(line) for line in lines) if p]
        self.constraint_table.setRowCount(0)
        for indices, is_scan, steps, step_size in parsed:
            self._insert_constraint_row(indices, is_scan, steps, step_size)
        self.update_preview()

    def remove_constraint(self):
        rows = set(index.row() for index in self.constraint_table.selectedIndexes())
        for row in sorted(rows, reverse=True):
            self.constraint_table.removeRow(row)
        self.update_preview()

    def clear_all_constraints(self):
        self.constraint_table.setRowCount(0)
        self.update_preview()

    def get_modredundant_lines(self):
        """Return the ModRedundant tail lines for all table rows."""
        lines = []
        table = getattr(self, "constraint_table", None)
        if table is None:
            return lines
        for r in range(table.rowCount()):
            idx_item = table.item(r, 1)
            if not idx_item:
                continue
            try:
                indices = [int(i) for i in idx_item.text().split()]
            except ValueError:
                continue

            is_scan = False
            chk_widget = table.cellWidget(r, 3)
            if chk_widget:
                chk_scan = chk_widget.findChild(QCheckBox)
                if chk_scan:
                    is_scan = chk_scan.isChecked()

            steps_item = table.item(r, 4)
            step_item = table.item(r, 5)
            try:
                steps = int(steps_item.text()) if steps_item else 10
                step_size = float(step_item.text()) if step_item else 0.1
            except ValueError:
                steps, step_size = 10, 0.1  # preview only: Apply refuses the row

            try:
                lines.append(
                    format_modredundant_line(indices, is_scan, steps, step_size)
                )
            except ValueError as _e:
                logging.warning("get_modredundant_lines: %s", _e)
        return lines

    def _unreadable_constraint_cells(self):
        """(row, column) of every cell that is no atom list, count or step."""
        cells = []
        for row in range(self.constraint_table.rowCount()):
            text = {
                column: item.text().strip() if item is not None else ""
                for column in (1, 4, 5)
                for item in [self.constraint_table.item(row, column)]
            }
            atoms = text[1].split()
            if (
                not 1 <= len(atoms) <= 4
                or len(set(atoms)) != len(atoms)
                or not all(atom.isdecimal() and int(atom) >= 1 for atom in atoms)
            ):
                cells.append((row, 1))
            holder = self.constraint_table.cellWidget(row, 3)
            scan = holder.findChild(QCheckBox) if holder is not None else None
            if scan is None or not scan.isChecked():
                continue
            if not text[4].isdecimal() or int(text[4]) < 1:
                cells.append((row, 4))
            try:
                step = float(text[5])
                readable = math.isfinite(step) and float(format_step_size(step)) != 0
            except ValueError:
                readable = False
            if not readable:
                cells.append((row, 5))
        return cells

    def _constraints_are_readable(self):
        """Mark the cells Apply cannot use and say so; True when there are none."""
        from PySide6.QtGui import QBrush, QColor
        from PySide6.QtWidgets import QMessageBox

        cells = self._unreadable_constraint_cells()
        blocked = self.constraint_table.blockSignals(True)
        try:
            for row in range(self.constraint_table.rowCount()):
                for column in (1, 4, 5):
                    item = self.constraint_table.item(row, column)
                    if item is not None:
                        item.setBackground(
                            QBrush(QColor("#FFDDDD"))
                            if (row, column) in cells
                            else QBrush()
                        )
        finally:
            self.constraint_table.blockSignals(blocked)
        if not cells:
            return True
        self.tabs.setCurrentWidget(self.tab_constraints)
        names = {1: "Atoms", 4: "Steps", 5: "Step Size"}
        QMessageBox.warning(
            self,
            "Constraints/Scan",
            "These entries cannot be used:\n"
            + "\n".join(
                f"- row {row + 1}, {names[column]}: "
                f"{self.constraint_table.item(row, column).text()!r}"
                for row, column in cells
            )
            + "\n\nSteps is a whole number and Step Size a number with a decimal "
            "point, not zero. Atoms are 1 to 4 different atom numbers.",
        )
        return False

    # ------------------------------------------------------------------
    # State save/restore (for reopening the non-modal dialog in sync)
    # ------------------------------------------------------------------

    def store_state(self):
        self._saved_state = _snapshot_controls(self)

    def restore_state(self):
        if getattr(self, "_saved_state", None) is None:
            return
        self.ui_ready = False
        _apply_controls(self, self._saved_state)
        self.ui_ready = True
        self.update_preview()

    # ------------------------------------------------------------------
    # Signals / UI state
    # ------------------------------------------------------------------

    def connect_signals(self):
        widgets = [
            self.print_level,
            self.method_type,
            self.method_name,
            self.basis_set,
            self.second_basis,
            self.job_type,
            self.opt_tight,
            self.opt_verytight,
            self.opt_calcfc,
            self.opt_calcall,
            self.opt_maxcycles,
            self.freq_raman,
            self.freq_noraman,
            self.freq_vcd,
            self.freq_anharm,
            self.irc_calcfc,
            self.irc_maxpoints,
            self.solv_model,
            self.solvent,
            self.dipole_radius,
            self.dispersion,
            self.pop_combo,
            self.density_chk,
            self.symmetry_combo,
            self.grid_combo,
            self.td_method,
            self.td_nstates,
            self.td_states_type,
            self.td_root,
            self.nmr_chk,
            self.polar_chk,
            self.output_combo,
            self.gfinput_chk,
            self.scf_xqc,
            self.scf_tight,
            self.scf_guess,
        ]
        for w in widgets:
            if isinstance(w, QComboBox):
                w.currentIndexChanged.connect(self.update_preview)
                if w.isEditable():
                    w.currentTextChanged.connect(self.update_preview)
            elif isinstance(w, QCheckBox):
                w.toggled.connect(self.update_preview)
            elif isinstance(w, QSpinBox):
                w.valueChanged.connect(self.update_preview)
            elif isinstance(w, QLineEdit):
                w.textChanged.connect(self.update_preview)

    def update_ui_state(self):
        if not getattr(self, "ui_ready", False):
            return

        method_text = self.method_name.currentText().upper()
        is_semi = method_text in [m.upper() for m in SEMI_EMPIRICAL_METHODS]
        self.basis_set.setEnabled(not is_semi)
        self.second_basis.setEnabled(
            not is_semi or "/" in str(self.second_basis.text())
        )

        job_txt = self.job_type.currentText()
        is_opt = "Opt" in job_txt or "Scan" in job_txt
        is_freq = "Freq" in job_txt
        is_irc = "IRC" in job_txt
        self.opt_group.setVisible(is_opt)
        self.freq_group.setVisible(is_freq)
        self.irc_group.setVisible(is_irc)

        is_solvated = self.solv_model.currentText() != "None"
        self.solvent.setEnabled(is_solvated)
        if hasattr(self, "dipole_note"):
            is_dipole = self.solv_model.currentText() == "Dipole"
            self.dipole_radius.setEnabled(is_dipole)
            self.dipole_note.setVisible(
                is_dipole and not _positive_number(self.dipole_radius.text())
            )

    # ------------------------------------------------------------------
    # Route construction
    # ------------------------------------------------------------------

    def update_preview(self):
        if not getattr(self, "ui_ready", False):
            return

        # A relaxed PES scan (ModRedundant "S" row) is chemically incompatible
        # with a trailing Freq in the same job step (gaussian.com/opt scan
        # syntax: "B 1 2 S nsteps stepsize"). If any constraint row is a scan,
        # force the job onto the dedicated Scan (ModRedundant) job type before
        # update_ui_state()/the route branch below run, so the Freq Options
        # group and the emitted route both reflect it immediately -- even if
        # the previous job was "Opt Freq" or "Freq Only". Guarded so
        # SimpleNamespace test fakes without a constraint_table (or without
        # blockSignals) still work.
        try:
            has_scan_row = any(
                parse_modredundant_line(line) and parse_modredundant_line(line)[1]
                for line in self.get_modredundant_lines()
            )
        except Exception as _e:
            has_scan_row = False
            logging.warning("scan row detection failed: %s", _e)

        if has_scan_row:
            try:
                scan_job_txt = next(j for j in JOB_TYPES if j.startswith("Scan"))
                if self.job_type.currentText() != scan_job_txt:
                    has_block = hasattr(self.job_type, "blockSignals")
                    if has_block:
                        self.job_type.blockSignals(True)
                    try:
                        self.job_type.setCurrentText(scan_job_txt)
                    finally:
                        if has_block:
                            self.job_type.blockSignals(False)
            except Exception as _e:
                logging.warning("force scan job type failed: %s", _e)

        self.update_ui_state()

        lvl_map = {0: "#P", 1: "#N", 2: "#", 3: "#T"}
        route_parts = [lvl_map.get(self.print_level.currentIndex(), "#P")]

        method = self.method_name.currentText()
        method_upper = method.upper()
        is_semi = method_upper in [m.upper() for m in SEMI_EMPIRICAL_METHODS]

        second = self.second_basis.text().strip()
        if is_semi:
            route_parts.append(f"{method}//{second}" if "/" in second else method)
        else:
            basis = self.basis_set.currentText()
            mb = f"{method}/{basis}" if method and basis else method or basis
            if second.startswith("//"):
                mb += f"{second}"
            elif "/" in second or second.upper() in _METHOD_NAMES:
                mb += f"//{second}"
            elif second:
                mb += f"//{method}/{second}"
            route_parts.append(mb)

        # Job type
        job_txt = self.job_type.currentText()
        opt_opts = []

        if self.opt_tight.isChecked():
            opt_opts.append("Tight")
        if self.opt_verytight.isChecked():
            opt_opts.append("VeryTight")
        if self.opt_calcfc.isChecked():
            opt_opts.append("CalcFC")
        if self.opt_calcall.isChecked():
            opt_opts.append("CalcAll")
        if self.opt_maxcycles.value() > 0:
            opt_opts.append(f"MaxCycles={self.opt_maxcycles.value()}")
        # Constraint rows require Opt=ModRedundant (checked via getattr so
        # this also works when update_preview is bound to test fakes)
        _table = getattr(self, "constraint_table", None)
        if _table is not None:
            try:
                if _table.rowCount() > 0:
                    opt_opts.insert(0, "ModRedundant")
            except Exception as _e:
                logging.warning("constraint table check failed: %s", _e)

        freq_opts = []
        if self.freq_raman.isChecked():
            freq_opts.append("Raman")
        if self.freq_noraman.isChecked():
            freq_opts.append("NoRaman")
        if self.freq_vcd.isChecked():
            freq_opts.append("VCD")
        if self.freq_anharm.isChecked():
            freq_opts.append("Anharmonic")

        def _opt_token(extra=None):
            all_opts = list(opt_opts)
            if extra:
                all_opts = extra + all_opts
            seen = set()
            uniq = []
            for opt in all_opts:
                if opt.upper() not in seen:
                    uniq.append(opt)
                    seen.add(opt.upper())
            if uniq:
                return f"Opt=({', '.join(uniq)})"
            return "Opt"

        def _freq_token():
            if freq_opts:
                return f"Freq=({', '.join(freq_opts)})"
            return "Freq"

        if "Opt Freq" in job_txt:
            route_parts.append(_opt_token())
            route_parts.append(_freq_token())
        elif job_txt.startswith("Optimization Only"):
            route_parts.append(_opt_token())
        elif job_txt.startswith("Frequency Only"):
            route_parts.append(_freq_token())
        elif job_txt.startswith("Single Point"):
            pass
        elif "Opt=TS" in job_txt:
            route_parts.append(_opt_token(["TS"]))
        elif "Scan" in job_txt:
            route_parts.append(_opt_token(["ModRedundant"]))
        elif job_txt == "IRC" or job_txt.startswith("IRC"):
            irc_opts = []
            if self.irc_calcfc.isChecked():
                irc_opts.append("CalcFC")
            if self.irc_maxpoints.value() > 0:
                irc_opts.append(f"MaxPoints={self.irc_maxpoints.value()}")
            if irc_opts:
                route_parts.append(f"IRC=({', '.join(irc_opts)})")
            else:
                route_parts.append("IRC")
        elif "Stable" in job_txt:
            route_parts.append("Stable")

        # Solvation
        solv = self.solv_model.currentText()
        if solv != "None":
            scrf_opts = [solv]
            radius = getattr(self, "dipole_radius", None)
            if solv == "Dipole" and radius and _positive_number(radius.text()):
                scrf_opts.append(f"A0={radius.text().strip()}")
            if solv != "Dipole" or len(scrf_opts) > 1:
                scrf_opts.append(f"Solvent={self.solvent.currentText()}")
            route_parts.append(f"SCRF=({', '.join(scrf_opts)})")

        # Dispersion
        disp = self.dispersion.currentText()
        if disp != "None":
            route_parts.append(f"EmpiricalDispersion={disp}")

        # Properties
        pop = self.pop_combo.currentText()
        if pop != "None":
            route_parts.append(f"Pop={pop}")
        if self.density_chk.isChecked():
            route_parts.append("Density=Current")

        sym = self.symmetry_combo.currentText()
        if "Loose" in sym:
            route_parts.append("Symmetry=Loose")
        elif "NoSymm" in sym:
            route_parts.append("NoSymm")

        grid = self.grid_combo.currentText()
        if grid != "Default":
            route_parts.append(f"Integral({grid})")

        td_val = self.td_method.currentText()
        if td_val != "None":
            td_opts = [f"NStates={self.td_nstates.value()}"]
            states = self.td_states_type.currentText()
            if states == "Singlets":
                td_opts.append("Singlets")
            elif states == "Triplets":
                td_opts.append("Triplets")
            elif states == "50-50":
                td_opts.append("50-50")
            if self.td_root.value() > 0:
                td_opts.append(f"Root={self.td_root.value()}")
            route_parts.append(f"{td_val}=({', '.join(td_opts)})")

        if self.nmr_chk.isChecked():
            route_parts.append("NMR=GIAO")
        if self.polar_chk.isChecked():
            route_parts.append("Polar")

        out = self.output_combo.currentText()
        if out != "None":
            route_parts.append(f"Output={out}")
        if self.gfinput_chk.isChecked():
            route_parts.append("GFInput")

        scf_opts = []
        if self.scf_xqc.isChecked():
            scf_opts.append("XQC")
        if self.scf_tight.isChecked():
            scf_opts.append("Tight")
        if scf_opts:
            route_parts.append(f"SCF=({', '.join(scf_opts)})")
        guess = self.scf_guess.currentText()
        if guess != "Default":
            route_parts.append(f"Guess={guess}")

        route_parts = _apply_route_residual(self, route_parts)

        for keyword in getattr(self, "_search_extra_keywords", []):
            if keyword and not any(
                keyword.casefold() == part.casefold() for part in route_parts
            ):
                route_parts.append(keyword)
        self.preview_str = " ".join(route_parts)
        self.preview_label.setText(self.preview_str)

    def get_route(self):
        return self.preview_str

    def closeEvent(self, event):
        self.disable_picking()
        super().closeEvent(event)

    def accept(self):
        if not self._constraints_are_readable():
            return
        self.disable_picking()
        super().accept()

    def reject(self):
        self.disable_picking()
        super().reject()

    # ------------------------------------------------------------------
    # Best-effort round-trip parsing of an existing route string
    # ------------------------------------------------------------------

    def parse_route(self, route):
        # Everything the previous route carried is in *route* now; start clean
        # so a keyword the user deleted by hand is not resurrected.
        self._route_extra_opts = {}
        self._route_passthrough = []
        self._route_as_read = {}
        self._search_extra_keywords = []
        self.ui_ready = False
        try:
            self._parse_route_impl(route)
        finally:
            self.ui_ready = True
        self.update_ui_state()
        self.update_preview()
        if route and route.strip():
            _compute_route_residual(self, route)
            self.update_preview()

    def _parse_route_impl(self, route):
        if not route:
            return
        # Controls start from their defaults: a checkbox left on from the
        # previous route would otherwise re-add a keyword the user deleted.
        default_state = getattr(self, "_default_state", None)
        if default_state:
            _apply_controls(
                self,
                default_state,
                skip=("search_filter_input", "search_category_combo"),
            )
        tokens = _split_route_tokens(route)
        upper_tokens = [t.upper() for t in tokens]
        self.method_name.setCurrentText("")
        self.basis_set.setCurrentText("")

        # Print level
        if "#P" in upper_tokens or any(t.upper().startswith("#P") for t in tokens):
            self.print_level.setCurrentIndex(0)
        elif "#N" in upper_tokens or any(t.upper().startswith("#N") for t in tokens):
            self.print_level.setCurrentIndex(1)
        elif "#T" in upper_tokens or any(t.upper().startswith("#T") for t in tokens):
            self.print_level.setCurrentIndex(3)
        elif any(t.startswith("#") for t in tokens):
            self.print_level.setCurrentIndex(2)

        # Method/Basis: look for a token containing '/'
        for t in tokens:
            if t.startswith("#") or t.startswith("!"):
                continue
            if "/" in t and not t.upper().startswith(
                ("SCRF", "TD", "OPT", "FREQ", "IRC", "INTEGRAL")
            ):
                mb = t
                second = ""
                if "//" in mb:
                    mb, second = mb.split("//", 1)
                    if "/" not in second and second.upper() not in _METHOD_NAMES:
                        second = "//" + second  # no basis set: a method
                if "/" in mb:
                    method, basis = mb.split("/", 1)
                    self.method_name.setCurrentText(method)
                    self.basis_set.setCurrentText(basis)
                else:
                    self.method_name.setCurrentText(mb)
                if second:
                    self.second_basis.setText(second)
                break
        else:
            # No basis token found: maybe semi-empirical or bare method
            for t in tokens:
                if t.startswith("#") or t.startswith("!"):
                    continue
                if t.upper() in [m.upper() for m in ALL_GAUSSIAN_METHODS]:
                    self.method_name.setCurrentText(t)
                    break
            for token in tokens:
                if token.upper() in {
                    basis.upper() for basis in ALL_GAUSSIAN_BASIS_SETS
                }:
                    self.basis_set.setCurrentText(token)
                    break

        # Job type, from the parsed keywords rather than substrings: "TS"
        # also occurs inside "NStates", and "Opt=TS" has no parentheses.
        keywords = _route_keywords(route)
        opt_opts_upper = [o.upper() for o in keywords.get("OPT", (None, None, []))[2]]
        has_opt = "OPT" in keywords
        has_freq = "FREQ" in keywords
        is_ts = "TS" in opt_opts_upper
        is_scan = "MODREDUNDANT" in opt_opts_upper and not has_freq
        is_irc = "IRC" in keywords
        is_stable = "STABLE" in keywords

        if is_ts:
            self.job_type.setCurrentIndex(4)
        elif is_scan:
            self.job_type.setCurrentIndex(5)
        elif is_irc:
            self.job_type.setCurrentIndex(6)
        elif is_stable:
            self.job_type.setCurrentIndex(7)
        elif has_opt and has_freq:
            self.job_type.setCurrentIndex(0)
        elif has_opt:
            self.job_type.setCurrentIndex(1)
        elif has_freq:
            self.job_type.setCurrentIndex(2)
        else:
            # No job keyword means a single point. Leaving the default
            # (Opt Freq) would turn an NMR or Pop run into an optimization.
            self.job_type.setCurrentIndex(3)

        # Opt options
        if opt_opts_upper:
            opts = opt_opts_upper
            self.opt_tight.setChecked("TIGHT" in opts)
            self.opt_verytight.setChecked("VERYTIGHT" in opts)
            self.opt_calcfc.setChecked("CALCFC" in opts)
            self.opt_calcall.setChecked("CALCALL" in opts)
            for o in opts:
                mc = re.match(r"MAXCYCLES=(\d+)", o)
                if mc:
                    self.opt_maxcycles.setValue(int(mc.group(1)))

        def options(key):
            """The keyword's options in one spelling, or None without it."""
            if key not in keywords:
                return None
            return [_canonical_option(key, o) for o in keywords[key][2]]

        def number(opts, name):
            for o in opts:
                match = re.fullmatch(rf"{name}=(\d+)", o)
                if match:
                    return int(match.group(1))
            return None

        # Freq options
        opts = options("FREQ") or []
        self.freq_raman.setChecked("RAMAN" in opts)
        self.freq_noraman.setChecked("NORAMAN" in opts)
        self.freq_vcd.setChecked("VCD" in opts)
        self.freq_anharm.setChecked("ANHARMONIC" in opts)

        # IRC options. A route without a source of force constants cannot
        # run, so CalcFC, the default, stays on for it.
        opts = options("IRC")
        if opts is not None:
            self.irc_calcfc.setChecked(
                "CALCFC" in opts or not _IRC_FORCE_CONSTANTS & set(opts)
            )
            points = number(opts, "MAXPOINTS")
            if points is not None:
                self.irc_maxpoints.setValue(points)

        # Solvation. A model without a control (SCIPCM, ...) stays as text.
        opts = options("SCRF")
        if opts is not None:
            names = {o.split("=", 1)[0] for o in opts}
            for model in SOLVATION_MODELS:
                if model != "None" and model.upper() in opts:
                    self.solv_model.setCurrentText(model)
                    break
            else:
                if not names & _OPTION_GROUPS["SCRF"][0] and "CHECK" not in names:
                    self.solv_model.setCurrentText("IEFPCM")  # Gaussian's default
            self.solvent.setCurrentText("Water")  # and its default solvent
            for o in keywords["SCRF"][2]:
                name, _, value = o.partition("=")
                if name.upper() == "SOLVENT" and value:
                    self.solvent.setCurrentText(
                        _SOLVENT_NAMES.get(value.casefold(), value)
                    )
                elif name.upper() == "A0" and hasattr(self, "dipole_radius"):
                    self.dipole_radius.setText(value)

        # Dispersion
        opts = options("EMPIRICALDISPERSION") or []
        for opt in DISPERSION_OPTIONS:
            if opt != "None" and opt.upper() in opts:
                self.dispersion.setCurrentText(opt)
                break

        # Pop: the first option the list offers; others are kept beside it.
        opts = options("POP") or []
        for o in opts:
            for opt in POP_OPTIONS:
                if opt != "None" and opt.upper() == o:
                    self.pop_combo.setCurrentText(opt)
                    break
            else:
                continue
            break

        if options("DENSITY") in ([], ["CURRENT"]):
            self.density_chk.setChecked(True)

        opts = options("SYMMETRY") or []
        if "NONE" in opts:
            self.symmetry_combo.setCurrentIndex(2)
        elif "LOOSE" in opts:
            self.symmetry_combo.setCurrentIndex(1)

        # Int=UltraFine, Integral(UltraFine) and Int=(Grid=UltraFine) all name
        # the same grid.
        opts = options("INTEGRAL") or []
        for grid in GRID_OPTIONS:
            if grid != "Default" and grid.upper() in opts:
                self.grid_combo.setCurrentText(grid)
                break

        opts = options("TD")
        if opts is not None:
            self.td_method.setCurrentText(keywords["TD"][1].upper())
            # Three states is what Gaussian solves for when none are given.
            self.td_nstates.setValue(number(opts, "NSTATES") or 3)
            root = number(opts, "ROOT")
            if root is not None:
                self.td_root.setValue(root)
            for states in ("Singlets", "Triplets", "50-50"):
                if states.upper() in opts:
                    self.td_states_type.setCurrentText(states)
                    break

        # The checkbox writes NMR=GIAO, so only GIAO (the default) maps onto
        # it; NMR=CSGT etc. are carried through verbatim instead.
        opts = options("NMR")
        if opts is not None and set(opts) <= {"GIAO"}:
            self.nmr_chk.setChecked(True)
        if "POLAR" in keywords:
            self.polar_chk.setChecked(True)

        opts = options("OUTPUT") or []
        if "WFN" in opts:
            self.output_combo.setCurrentText("WFN")
        elif "WFX" in opts:
            self.output_combo.setCurrentText("WFX")
        if "GFINPUT" in keywords:
            self.gfinput_chk.setChecked(True)

        opts = options("SCF") or []
        self.scf_xqc.setChecked("XQC" in opts)
        self.scf_tight.setChecked("TIGHT" in opts)

        opts = options("GUESS") or []
        for opt in SCF_GUESS_OPTIONS:
            if opt.upper() in opts:
                self.scf_guess.setCurrentText(opt)
                break

    def setup_search_tab(self):
        layout = QVBoxLayout()

        filter_row = QHBoxLayout()
        self.search_filter_input = QLineEdit()
        self.search_filter_input.setPlaceholderText(
            "Type to search keywords, methods, basis sets, solvation, dispersion..."
        )
        self.search_filter_input.setClearButtonEnabled(True)
        self.search_filter_input.textChanged.connect(self._filter_search_table)

        self.search_category_combo = QComboBox()
        self.search_category_combo.addItems(
            [
                "All Categories",
                "Job Types",
                "Methods / Functionals",
                "Basis Sets",
                "Solvation (SCRF)",
                "Dispersion",
                "Convergence & SCF",
                "Population & Output",
                "Properties & Advanced",
            ]
        )
        self.search_category_combo.currentIndexChanged.connect(
            self._filter_search_table
        )

        filter_row.addWidget(QLabel("Search:"))
        filter_row.addWidget(self.search_filter_input, 1)
        filter_row.addWidget(QLabel("Category:"))
        filter_row.addWidget(self.search_category_combo)
        layout.addLayout(filter_row)

        self.search_table = QTableWidget(0, 4)
        self.search_table.setHorizontalHeaderLabels(
            ["Category", "Keyword", "Description", "Action"]
        )
        self.search_table.setSelectionBehavior(
            QTableWidget.SelectionBehavior.SelectRows
        )
        self.search_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.search_table.horizontalHeader().setStretchLastSection(False)
        self.search_table.cellDoubleClicked.connect(self._on_search_row_double_clicked)

        layout.addWidget(self.search_table)
        self.tab_search.setLayout(layout)
        self._populate_search_database()

    def _populate_search_database(self):
        catalog = list(GAUSSIAN_SEARCH_CATALOG)
        existing_keywords = {item[1] for item in catalog}
        for m in ALL_GAUSSIAN_METHODS:
            if m not in existing_keywords:
                catalog.append(("Methods / Functionals", m, f"Gaussian method {m}"))
                existing_keywords.add(m)
        for b in ALL_GAUSSIAN_BASIS_SETS:
            if b not in existing_keywords:
                catalog.append(("Basis Sets", b, f"Gaussian basis set {b}"))
                existing_keywords.add(b)

        self._search_catalog = catalog
        self._filter_search_table()

    def _filter_search_table(self, *_signal_args):
        query = (self.search_filter_input.text() or "").strip().lower()
        selected_cat = self.search_category_combo.currentText()

        filtered = []
        for cat, kw, desc in self._search_catalog:
            if selected_cat != "All Categories" and selected_cat != cat:
                continue
            if (
                query
                and query not in kw.lower()
                and query not in desc.lower()
                and query not in cat.lower()
            ):
                continue
            filtered.append((cat, kw, desc))

        self.search_table.setRowCount(len(filtered))
        for row, (cat, kw, desc) in enumerate(filtered):
            item_cat = QTableWidgetItem(cat)
            item_kw = QTableWidgetItem(kw)
            item_desc = QTableWidgetItem(desc)

            btn_apply = QPushButton("Apply")
            btn_apply.setMaximumWidth(70)
            btn_apply.clicked.connect(
                lambda _, k=kw, c=cat, b=btn_apply: self._apply_search_item(k, c, b)
            )

            self.search_table.setItem(row, 0, item_cat)
            self.search_table.setItem(row, 1, item_kw)
            self.search_table.setItem(row, 2, item_desc)
            self.search_table.setCellWidget(row, 3, btn_apply)

        self.search_table.resizeColumnsToContents()
        self.search_table.horizontalHeader().setStretchLastSection(False)
        self.search_table.horizontalHeader().setSectionResizeMode(
            2, self.search_table.horizontalHeader().ResizeMode.Stretch
        )

    def _on_search_row_double_clicked(self, row, column):
        item_kw = self.search_table.item(row, 1)
        item_cat = self.search_table.item(row, 0)
        btn = self.search_table.cellWidget(row, 3)
        if item_kw and item_cat:
            self._apply_search_item(item_kw.text(), item_cat.text(), btn)

    def _add_search_keyword(self, keyword):
        """Keep a catalog keyword that has no lossless widget mapping."""
        if not keyword:
            return
        if not hasattr(self, "_search_extra_keywords"):
            self._search_extra_keywords = []
        if keyword.casefold() not in {
            item.casefold() for item in self._search_extra_keywords
        }:
            self._search_extra_keywords.append(keyword)

    def _apply_search_item(self, keyword, category, btn=None):
        """Apply a search result without silently dropping unsupported terms."""
        applied_to_control = False
        job_types = {
            "opt": "Optimization Only (Opt)",
            "freq": "Frequency Only (Freq)",
            "opt freq": "Optimization + Freq (Opt Freq)",
            "sp": "Single Point Energy (SP)",
            "scan": "Scan (ModRedundant)",
            "irc": "IRC",
        }
        if category == "Job Types" and keyword.casefold() in job_types:
            self.job_type.setCurrentText(job_types[keyword.casefold()])
            applied_to_control = True
        elif category == "Methods / Functionals":
            self.method_name.setCurrentText(keyword)
            if self.method_name.isEditable():
                self.method_name.setEditText(keyword)
            applied_to_control = True
        elif category == "Basis Sets":
            self.basis_set.setCurrentText(keyword)
            if self.basis_set.isEditable():
                self.basis_set.setEditText(keyword)
            applied_to_control = True
        elif category == "Dispersion":
            value = keyword.split("=", 1)[-1]
            if self.dispersion.findText(value) >= 0:
                self.dispersion.setCurrentText(value)
                applied_to_control = True
        elif category == "Convergence & SCF":
            if keyword == "SCF=XQC":
                self.scf_xqc.setChecked(True)
                applied_to_control = True
            elif keyword == "SCF=Tight":
                self.scf_tight.setChecked(True)
                applied_to_control = True
            elif keyword.startswith("Integral(Grid="):
                value = keyword.removeprefix("Integral(Grid=").removesuffix(")")
                if self.grid_combo.findText(value) >= 0:
                    self.grid_combo.setCurrentText(value)
                    applied_to_control = True
            elif keyword in {"Guess=Read", "Guess=Mix"}:
                # Core/Alter have no combo entry (SCF_GUESS_OPTIONS is only
                # Default/Mix/Read) and fall through to the raw-text fallback
                # below on purpose.
                value = keyword.split("=", 1)[1]
                if self.scf_guess.findText(value) >= 0:
                    self.scf_guess.setCurrentText(value)
                    applied_to_control = True
            elif keyword == "NoSymm":
                self.symmetry_combo.setCurrentText("None (NoSymm)")
                applied_to_control = True
        elif category == "Population & Output":
            if keyword == "GFInput":
                self.gfinput_chk.setChecked(True)
                applied_to_control = True
            elif keyword == "Density=Current":
                self.density_chk.setChecked(True)
                applied_to_control = True
            elif keyword in {"Output=WFN", "Output=WFX"}:
                self.output_combo.setCurrentText(keyword.split("=", 1)[1])
                applied_to_control = True
            elif keyword.startswith("Pop="):
                # Every Pop= entry that the combo offers selects it there, so
                # the route never ends up with two Pop= keywords. The rest
                # (NaturalOrbitals, ...) fall through to the raw-text fallback.
                value = keyword.split("=", 1)[1]
                if value in POP_OPTIONS:
                    self.pop_combo.setCurrentText(value)
                    applied_to_control = True
        elif category == "Properties & Advanced":
            if keyword == "NMR=GIAO":
                self.nmr_chk.setChecked(True)
                applied_to_control = True
            elif keyword == "Polar":
                self.polar_chk.setChecked(True)
                applied_to_control = True

        if not applied_to_control:
            self._add_search_keyword(keyword)
            if getattr(self, "preview_str", ""):
                # Through the parser, so that the controls show the choice.
                self.parse_route(_route_with_keyword(self.preview_str, keyword))
        self.update_preview()
        if btn is not None and hasattr(btn, "setText"):
            btn.setText("Applied!")
            QtCore.QTimer.singleShot(1000, lambda: _restore_apply_button(btn))
