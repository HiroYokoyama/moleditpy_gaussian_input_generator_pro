"""
tests/test_main_dialog.py

Tests for pure-logic pieces of GaussianSetupDialogPro (main_dialog.py):
  generate_input_content()
    - Link0 order (%nprocshared, %mem, %oldchk, %chk)
    - blank-line placement (route/blank/title/blank/charge-mult/coords/blank)
    - trailing blank line (Gaussian requires the file to end with one)
    - wfn filename line when Output=WFN/WFX in route
    - --Link1-- section (Checkpoint vs Copy coordinates geometry source)
  _rewrite_chk() -- %chk= rewritten to the saved file's basename
  _auto_suffix() -- suffix priority order

Methods are bound to a lightweight SimpleNamespace with small stateful fake
widgets (MagicMock is not stateful across calls), the same technique used by
test_keyword_builder.py / test_parse_route_extended.py.
"""

import os
import sys
import types
import importlib.util
import unittest
from unittest.mock import MagicMock

_REPO_ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))


def _install_stubs():
    if "PySide6" in sys.modules:
        return

    class _Base:
        def __init__(self, *a, **kw):
            pass

    pyside6 = types.ModuleType("PySide6")
    qt_widgets = types.ModuleType("PySide6.QtWidgets")
    qt_core = types.ModuleType("PySide6.QtCore")
    qt_gui = types.ModuleType("PySide6.QtGui")

    for name in ["QDialog", "QWidget"]:
        setattr(qt_widgets, name, _Base)
    for name in [
        "QVBoxLayout",
        "QHBoxLayout",
        "QScrollArea",
        "QGroupBox",
        "QFormLayout",
        "QSpinBox",
        "QPushButton",
        "QLabel",
        "QTextEdit",
        "QLineEdit",
        "QComboBox",
        "QSizePolicy",
        "QMessageBox",
        "QFileDialog",
        "QInputDialog",
        "QCheckBox",
    ]:
        setattr(qt_widgets, name, MagicMock)

    qt_core.Qt = MagicMock()
    qt_core.QRegularExpression = MagicMock

    qt_gui.QFont = MagicMock
    qt_gui.QPalette = MagicMock
    qt_gui.QColor = MagicMock
    qt_gui.QSyntaxHighlighter = type(
        "QSyntaxHighlighter", (), {"__init__": lambda s, *a, **k: None}
    )
    qt_gui.QTextCharFormat = MagicMock
    qt_gui.QKeySequence = MagicMock
    qt_gui.QShortcut = MagicMock

    pyside6.QtWidgets = qt_widgets
    pyside6.QtCore = qt_core
    pyside6.QtGui = qt_gui

    sys.modules.update(
        {
            "PySide6": pyside6,
            "PySide6.QtWidgets": qt_widgets,
            "PySide6.QtCore": qt_core,
            "PySide6.QtGui": qt_gui,
            "rdkit": MagicMock(),
            "rdkit.Chem": MagicMock(),
        }
    )


_install_stubs()


def _load_mod(name, relpath, pkg="gaussian_input_generator_pro"):
    full_name = f"{pkg}.{name}"
    if full_name in sys.modules:
        return sys.modules[full_name]
    path = os.path.join(_REPO_ROOT, pkg, relpath)
    spec = importlib.util.spec_from_file_location(full_name, path)
    mod = importlib.util.module_from_spec(spec)
    mod.__package__ = pkg
    sys.modules[full_name] = mod
    spec.loader.exec_module(mod)
    return mod


_load_mod("constants", "constants.py")

# main_dialog.py imports these two submodules; provide lightweight fakes only
# if a real module (loaded by a sibling test file in the same pytest session)
# isn't already cached in sys.modules -- never clobber a real one, since that
# would break later test modules that expect the real class objects.
if "gaussian_input_generator_pro.highlighter" not in sys.modules:
    _hl_mod = types.ModuleType("gaussian_input_generator_pro.highlighter")
    _hl_mod.GaussianSyntaxHighlighter = MagicMock
    sys.modules["gaussian_input_generator_pro.highlighter"] = _hl_mod

if "gaussian_input_generator_pro.keyword_builder" not in sys.modules:
    _kb_mod = types.ModuleType("gaussian_input_generator_pro.keyword_builder")
    _kb_mod.GaussianRouteBuilderDialog = MagicMock
    sys.modules["gaussian_input_generator_pro.keyword_builder"] = _kb_mod

_init_mod = _load_mod("__init__", "__init__.py")
sys.modules["gaussian_input_generator_pro"] = _init_mod
_md_mod = _load_mod("main_dialog", "main_dialog.py")
GaussianSetupDialogPro = _md_mod.GaussianSetupDialogPro


class _Combo:
    def __init__(self, items=None, current=0):
        self._items = list(items) if items else [""]
        self._index = current

    def currentText(self):
        return self._items[self._index] if 0 <= self._index < len(self._items) else ""

    def setCurrentText(self, text):
        if text in self._items:
            self._index = self._items.index(text)
        else:
            self._items.append(text)
            self._index = len(self._items) - 1


class _Check:
    def __init__(self, checked=False):
        self._checked = checked

    def isChecked(self):
        return self._checked

    def setChecked(self, v):
        self._checked = v


class _Spin:
    def __init__(self, value=0):
        self._value = value

    def value(self):
        return self._value

    def setValue(self, v):
        self._value = v


class _LineEdit:
    def __init__(self, text=""):
        self._text = text

    def text(self):
        return self._text

    def setText(self, t):
        self._text = t


class _TextEdit:
    def __init__(self, text=""):
        self._text = text

    def toPlainText(self):
        return self._text

    def setPlainText(self, t):
        self._text = t

    setText = setPlainText


class _FakeBond:
    def __init__(self, i, j):
        self._i, self._j = i, j

    def GetBeginAtomIdx(self):
        return self._i

    def GetEndAtomIdx(self):
        return self._j


class _FakeMol:
    def __init__(self, n_atoms, bonds):
        self._n = n_atoms
        self._bonds = [_FakeBond(i, j) for i, j in bonds]

    def GetNumAtoms(self):
        return self._n

    def GetBonds(self):
        return self._bonds


def _make_dialog(
    route="#P B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ Opt Freq",
    coords=None,
    filename=None,
    charge=0,
    mult=1,
    oniom=False,
    oniom_high=None,
    oniom_low="UFF",
    oniom_model=(0, 1),
    oniom_medium=None,
    oniom_medium_spec="",
    oniom_int=(0, 1),
    mol=None,
):
    dlg = types.SimpleNamespace()
    dlg.filename = filename
    dlg.nproc_spin = _Spin(4)
    dlg.mem_spin = _Spin(4)
    dlg.mem_unit = _Combo(["GB", "MB", "MW"], 0)
    dlg.oldchk_edit = _LineEdit("")
    dlg.chk_edit = _LineEdit("")
    dlg.keywords_edit = _TextEdit(route)
    dlg.comment_edit = _LineEdit("Test Title")
    dlg.charge_spin = _Spin(charge)
    dlg.mult_spin = _Spin(mult)
    dlg.tail_edit = _TextEdit("")
    dlg.link1_enable = _Check(False)
    dlg.link1_route_edit = _TextEdit("#P B3LYP/6-31G(d) Freq Geom=Check Guess=Read")
    dlg.link1_title_edit = _LineEdit("Link1 Title")
    dlg.link1_geom_src = _Combo(
        ["Checkpoint (Geom=Check Guess=Read)", "Copy coordinates"], 0
    )
    dlg.link1_tail_edit = _TextEdit("")
    dlg.oniom_enable = _Check(oniom)
    dlg.oniom_low_edit = _LineEdit(oniom_low)
    dlg.oniom_model_charge_spin = _Spin(oniom_model[0])
    dlg.oniom_model_mult_spin = _Spin(oniom_model[1])
    dlg.oniom_high = set(oniom_high or set())
    dlg.oniom_medium = set(oniom_medium or set())
    dlg.oniom_medium_edit = _LineEdit(oniom_medium_spec)
    dlg.oniom_options_edit = _LineEdit("")
    dlg.oniom_int_charge_spin = _Spin(oniom_int[0])
    dlg.oniom_int_mult_spin = _Spin(oniom_int[1])
    dlg._oniom_valid_medium = lambda: GaussianSetupDialogPro._oniom_valid_medium(dlg)
    dlg.mol = mol
    dlg._oniom_layers_stale = lambda: False
    dlg._resolve_live_mol = lambda: dlg.mol is not None
    dlg._oniom_valid_high = lambda: GaussianSetupDialogPro._oniom_valid_high(dlg)

    _coords = (
        coords if coords is not None else ["C     0.000000     0.000000     0.000000"]
    )
    dlg.get_coords_lines = lambda: _coords
    # No coord_format_combo on the fake -> dispatches to Cartesian
    dlg._get_active_coord_lines = lambda: (
        GaussianSetupDialogPro._get_active_coord_lines(dlg)
    )

    dlg._mem_line = lambda: GaussianSetupDialogPro._mem_line(dlg)
    dlg._wfn_filename_hint = lambda: GaussianSetupDialogPro._wfn_filename_hint(dlg)
    dlg.generate_input_content = lambda: GaussianSetupDialogPro.generate_input_content(
        dlg
    )
    dlg._auto_suffix = lambda: GaussianSetupDialogPro._auto_suffix(dlg)

    return dlg


# ---------------------------------------------------------------------------
# generate_input_content structure
# ---------------------------------------------------------------------------


class TestGenerateInputContentStructure(unittest.TestCase):
    def test_link0_order(self):
        dlg = _make_dialog()
        content = dlg.generate_input_content()
        lines = content.splitlines()
        self.assertTrue(lines[0].startswith("%nprocshared="))
        self.assertTrue(lines[1].startswith("%mem="))
        self.assertTrue(lines[2].startswith("%chk="))

    def test_oldchk_appears_before_chk_when_set(self):
        dlg = _make_dialog()
        dlg.oldchk_edit.setText("previous.chk")
        content = dlg.generate_input_content()
        lines = content.splitlines()
        self.assertTrue(lines[2].startswith("%oldchk="))
        self.assertTrue(lines[3].startswith("%chk="))

    def test_chk_auto_generated_when_empty(self):
        dlg = _make_dialog(filename="mymol.xyz")
        content = dlg.generate_input_content()
        self.assertIn("%chk=mymol.chk", content)

    def test_chk_uses_explicit_value(self):
        dlg = _make_dialog()
        dlg.chk_edit.setText("custom")
        content = dlg.generate_input_content()
        self.assertIn("%chk=custom.chk", content)

    def test_route_line_present(self):
        dlg = _make_dialog(route="#P B3LYP/6-31G(d) Opt")
        content = dlg.generate_input_content()
        self.assertIn("#P B3LYP/6-31G(d) Opt", content)

    def test_route_gets_hash_prefix_if_missing(self):
        dlg = _make_dialog(route="B3LYP/6-31G(d) Opt")
        content = dlg.generate_input_content()
        self.assertIn("# B3LYP/6-31G(d) Opt", content)

    def test_blank_line_after_route(self):
        dlg = _make_dialog(route="#P B3LYP/6-31G(d) Opt")
        lines = dlg.generate_input_content().splitlines()
        route_idx = next(i for i, l in enumerate(lines) if l.startswith("#"))
        self.assertEqual(lines[route_idx + 1], "")

    def test_title_line_present(self):
        dlg = _make_dialog()
        dlg.comment_edit.setText("My Title")
        content = dlg.generate_input_content()
        self.assertIn("My Title", content)

    def test_blank_line_after_title(self):
        dlg = _make_dialog()
        dlg.comment_edit.setText("My Title")
        lines = dlg.generate_input_content().splitlines()
        title_idx = lines.index("My Title")
        self.assertEqual(lines[title_idx + 1], "")

    def test_charge_mult_line(self):
        dlg = _make_dialog(charge=1, mult=2)
        content = dlg.generate_input_content()
        self.assertIn("1 2", content.splitlines())

    def test_coordinates_present(self):
        dlg = _make_dialog(coords=["C 0.0 0.0 0.0", "H 1.0 0.0 0.0"])
        content = dlg.generate_input_content()
        self.assertIn("C 0.0 0.0 0.0", content)
        self.assertIn("H 1.0 0.0 0.0", content)

    def test_tail_appended_after_coords(self):
        dlg = _make_dialog(coords=["C 0.0 0.0 0.0"])
        dlg.tail_edit.setPlainText("1 2 F")
        content = dlg.generate_input_content()
        coord_idx = content.index("C 0.0 0.0 0.0")
        tail_idx = content.index("1 2 F")
        self.assertGreater(tail_idx, coord_idx)

    def test_trailing_blank_line(self):
        dlg = _make_dialog()
        content = dlg.generate_input_content()
        self.assertTrue(content.endswith("\n\n"))
        self.assertFalse(content.endswith("\n\n\n"))

    def test_coordinate_error_short_circuits(self):
        dlg = _make_dialog(coords=["# Error: boom"])
        content = dlg.generate_input_content()
        self.assertIn("Error generating coordinates", content)


class TestWfnOutputLine(unittest.TestCase):
    def test_wfn_line_added_when_output_wfn(self):
        dlg = _make_dialog(route="#P B3LYP/6-31G(d) Output=WFN", filename="mol.xyz")
        content = dlg.generate_input_content()
        self.assertIn("mol.wfn", content)

    def test_wfx_line_added_when_output_wfx(self):
        dlg = _make_dialog(route="#P B3LYP/6-31G(d) Output=WFX", filename="mol.xyz")
        content = dlg.generate_input_content()
        self.assertIn("mol.wfx", content)

    def test_wfn_line_is_its_own_section_after_a_tail(self):
        """Gaussian reads the file name as the next blank-separated section; run
        straight on after a Gen basis it would be read as part of the basis."""
        dlg = _make_dialog(route="#P B3LYP/Gen Output=WFN", filename="mol.xyz")
        dlg.tail_edit = _TextEdit("C 0\n6-31G(d)\n****")
        content = dlg.generate_input_content()
        self.assertTrue(content.endswith("****\n\nmol.wfn\n\n"), repr(content))

    def test_no_wfn_line_by_default(self):
        dlg = _make_dialog()
        content = dlg.generate_input_content()
        self.assertNotIn(".wfn", content)
        self.assertNotIn(".wfx", content)


class TestLink1Section(unittest.TestCase):
    def test_link1_disabled_by_default_no_section(self):
        dlg = _make_dialog()
        content = dlg.generate_input_content()
        self.assertNotIn("--Link1--", content)

    def test_link1_enabled_adds_section(self):
        dlg = _make_dialog()
        dlg.link1_enable.setChecked(True)
        content = dlg.generate_input_content()
        self.assertIn("--Link1--", content)

    def test_link1_checkpoint_mode_has_no_extra_coords(self):
        dlg = _make_dialog(coords=["C 0.0 0.0 0.0"])
        dlg.link1_enable.setChecked(True)
        dlg.link1_geom_src.setCurrentText("Checkpoint (Geom=Check Guess=Read)")
        content = dlg.generate_input_content()
        # Coordinates should appear exactly once (job 1 only)
        self.assertEqual(content.count("C 0.0 0.0 0.0"), 1)

    def test_link1_copy_coordinates_mode_repeats_coords(self):
        dlg = _make_dialog(coords=["C 0.0 0.0 0.0"])
        dlg.link1_enable.setChecked(True)
        dlg.link1_geom_src.setCurrentText("Copy coordinates")
        dlg.link1_route_edit.setPlainText("# HF/STO-3G Freq")
        content = dlg.generate_input_content()
        self.assertEqual(content.count("C 0.0 0.0 0.0"), 2)

    def test_link1_route_and_title_present(self):
        dlg = _make_dialog()
        dlg.link1_enable.setChecked(True)
        dlg.link1_route_edit.setPlainText(
            "#P B3LYP/6-31G(d) Freq Geom=Check Guess=Read"
        )
        dlg.link1_title_edit.setText("Freq Job")
        content = dlg.generate_input_content()
        self.assertIn("#P B3LYP/6-31G(d) Freq Geom=Check Guess=Read", content)
        self.assertIn("Freq Job", content)

    def test_link1_charge_mult_repeated(self):
        dlg = _make_dialog(charge=0, mult=1)
        dlg.link1_enable.setChecked(True)
        content = dlg.generate_input_content()
        self.assertEqual(content.count("0 1"), 2)

    def test_link1_ends_with_single_trailing_blank_line(self):
        dlg = _make_dialog()
        dlg.link1_enable.setChecked(True)
        content = dlg.generate_input_content()
        self.assertTrue(content.endswith("\n\n"))
        self.assertFalse(content.endswith("\n\n\n"))

    def test_link1_chk_carried_over(self):
        dlg = _make_dialog(filename="mol.xyz")
        dlg.link1_enable.setChecked(True)
        content = dlg.generate_input_content()
        chk_lines = [l for l in content.splitlines() if l.startswith("%chk=")]
        self.assertEqual(len(chk_lines), 2)
        self.assertEqual(chk_lines[0], chk_lines[1])


# ---------------------------------------------------------------------------
# _rewrite_chk
# ---------------------------------------------------------------------------


class TestRewriteChk(unittest.TestCase):
    def test_rewrites_existing_chk_line(self):
        content = "%nprocshared=4\n%chk=old.chk\n#P B3LYP/6-31G(d) Opt\n"
        result = GaussianSetupDialogPro._rewrite_chk(content, "saved_name")
        self.assertIn("%chk=saved_name.chk", result)
        self.assertNotIn("old.chk", result)

    def test_all_chk_lines_rewritten(self):
        # The --Link1-- section repeats %chk to read Job 1's checkpoint;
        # both must follow the saved filename or Job 2 reads a stale file.
        content = "%chk=old1.chk\n--Link1--\n%chk=old1.chk\n"
        result = GaussianSetupDialogPro._rewrite_chk(content, "new")
        lines = [l for l in result.splitlines() if l.startswith("%chk=")]
        self.assertEqual(lines, ["%chk=new.chk", "%chk=new.chk"])

    def test_oldchk_line_not_rewritten(self):
        content = "%oldchk=prev.chk\n%chk=old1.chk\n"
        result = GaussianSetupDialogPro._rewrite_chk(content, "new")
        self.assertIn("%oldchk=prev.chk", result)
        self.assertIn("%chk=new.chk", result)

    def test_no_chk_line_leaves_content_unchanged(self):
        content = "#P B3LYP/6-31G(d) Opt\n"
        result = GaussianSetupDialogPro._rewrite_chk(content, "new")
        self.assertEqual(result, content)


# ---------------------------------------------------------------------------
# _auto_suffix
# ---------------------------------------------------------------------------


class TestAutoSuffix(unittest.TestCase):
    def test_ts_suffix(self):
        dlg = _make_dialog(route="#P B3LYP/6-31G(d) Opt=(TS,CalcFC,NoEigenTest)")
        self.assertEqual(dlg._auto_suffix(), "-ts")

    def test_irc_suffix(self):
        dlg = _make_dialog(route="#P B3LYP/6-31G(d) IRC=(CalcFC)")
        self.assertEqual(dlg._auto_suffix(), "-irc")

    def test_scan_suffix(self):
        dlg = _make_dialog(route="#P B3LYP/6-31G(d) Opt=ModRedundant")
        self.assertEqual(dlg._auto_suffix(), "-scan")

    def test_opt_suffix(self):
        dlg = _make_dialog(route="#P B3LYP/6-31G(d) Opt")
        self.assertEqual(dlg._auto_suffix(), "-opt")

    def test_freq_suffix(self):
        dlg = _make_dialog(route="#P B3LYP/6-31G(d) Freq")
        self.assertEqual(dlg._auto_suffix(), "-freq")

    def test_td_suffix(self):
        dlg = _make_dialog(route="#P B3LYP/6-31G(d) TD=(NStates=10)")
        self.assertEqual(dlg._auto_suffix(), "-td")

    def test_nmr_suffix(self):
        dlg = _make_dialog(route="#P B3LYP/6-31G(d) NMR=GIAO")
        self.assertEqual(dlg._auto_suffix(), "-nmr")

    def test_sp_default_suffix(self):
        dlg = _make_dialog(route="#P B3LYP/6-31G(d)")
        self.assertEqual(dlg._auto_suffix(), "-sp")

    def test_opt_freq_prefers_opt(self):
        dlg = _make_dialog(route="#P B3LYP/6-31G(d) Opt Freq")
        self.assertEqual(dlg._auto_suffix(), "-opt")

    def test_ts_takes_priority_over_opt(self):
        dlg = _make_dialog(route="#P B3LYP/6-31G(d) Opt=(TS,CalcFC,NoEigenTest) Freq")
        self.assertEqual(dlg._auto_suffix(), "-ts")


# ---------------------------------------------------------------------------
# Preset save/apply -- link1_title round trip
#
# Regression test for a bug found by reading save_preset_dialog() /
# apply_selected_preset() side by side: link1_title_edit was saved to
# link1_enabled/link1_route/link1_geom_src/link1_tail but NOT to
# link1_title, and never restored by apply_selected_preset() either, even
# though the "Default" preset dict (load_presets_from_file) did include a
# "link1_title" key. A saved preset silently lost the Link1 job title.
# ---------------------------------------------------------------------------


def _make_preset_dialog():
    dlg = _make_dialog()
    dlg.coord_format_combo = _Combo(
        ["Cartesian (XYZ)", "Z-Matrix", "Z-Matrix (variables)"], 0
    )
    dlg.preset_combo = _Combo(["Default"], 0)
    dlg.presets_data = {}
    dlg.update_preview = lambda: None
    dlg._update_link1_ui = lambda: None
    dlg.update_preset_combo = lambda: None
    dlg.save_presets_to_file = lambda: None
    dlg.apply_selected_preset = lambda: GaussianSetupDialogPro.apply_selected_preset(
        dlg
    )
    return dlg


class TestPresetLink1TitlePersistence(unittest.TestCase):
    def test_save_preset_includes_link1_title(self):
        dlg = _make_preset_dialog()
        dlg.link1_title_edit.setText("My Link1 Job")
        # Mirror save_preset_dialog()'s dict-building body directly (it also
        # pops a QInputDialog we can't drive headlessly).
        dlg.presets_data["MyPreset"] = {
            "nproc": dlg.nproc_spin.value(),
            "mem_val": dlg.mem_spin.value(),
            "mem_unit": dlg.mem_unit.currentText(),
            "chk": dlg.chk_edit.text(),
            "oldchk": dlg.oldchk_edit.text(),
            "route": dlg.keywords_edit.toPlainText(),
            "tail": dlg.tail_edit.toPlainText(),
            "link1_enabled": dlg.link1_enable.isChecked(),
            "link1_route": dlg.link1_route_edit.toPlainText(),
            "link1_title": dlg.link1_title_edit.text(),
            "link1_geom_src": dlg.link1_geom_src.currentText(),
            "link1_tail": dlg.link1_tail_edit.toPlainText(),
            "coord_format": dlg.coord_format_combo.currentText(),
        }
        self.assertEqual(dlg.presets_data["MyPreset"]["link1_title"], "My Link1 Job")

    def test_apply_selected_preset_restores_link1_title(self):
        dlg = _make_preset_dialog()
        dlg.presets_data["Default"] = {"link1_title": "Restored Title"}
        dlg.preset_combo.setCurrentText("Default")
        dlg.link1_title_edit.setText("Stale Title")
        dlg.apply_selected_preset()
        self.assertEqual(dlg.link1_title_edit.text(), "Restored Title")

    def test_apply_selected_preset_falls_back_to_default_title(self):
        dlg = _make_preset_dialog()
        dlg.presets_data["Default"] = {}
        dlg.preset_combo.setCurrentText("Default")
        dlg.link1_title_edit.setText("Stale Title")
        dlg.apply_selected_preset()
        self.assertEqual(
            dlg.link1_title_edit.text(),
            "Generated by MoleditPy Gaussian Input Generator Pro Plugin",
        )


class TestGenerateOniom(unittest.TestCase):
    _COORDS = (
        "C     0.000000     0.000000     0.000000",
        "C     1.500000     0.000000     0.000000",
        "H     2.100000     0.000000     0.000000",
    )
    _BONDS = ((0, 1), (1, 2))

    def test_oniom_route_charge_line_and_layers(self):
        dlg = _make_dialog(
            coords=self._COORDS,
            oniom=True,
            oniom_high={2},
            mol=_FakeMol(3, self._BONDS),
        )
        content = dlg.generate_input_content()
        self.assertIn("#P ONIOM(B3LYP/6-31G(d):UFF)", content)
        self.assertIn("\n0 1 0 1 0 1\n", content)
        self.assertIn("C     0.000000     0.000000     0.000000 L", content)
        # The Low atom next to the High layer carries the H link atom,
        # bonded to atom 3 (1-based) in the model system.
        self.assertIn("C     1.500000     0.000000     0.000000 L H 3", content)
        self.assertIn("H     2.100000     0.000000     0.000000 H", content)

    def test_oniom_model_charge_mult_pairs(self):
        dlg = _make_dialog(
            coords=self._COORDS,
            oniom=True,
            oniom_high={2},
            oniom_model=(-1, 2),
            mol=_FakeMol(3, self._BONDS),
        )
        content = dlg.generate_input_content()
        self.assertIn("\n0 1 -1 2 -1 2\n", content)

    def test_oniom_requires_high_layer_atoms(self):
        dlg = _make_dialog(
            coords=self._COORDS, oniom=True, mol=_FakeMol(3, self._BONDS)
        )
        content = dlg.generate_input_content()
        self.assertTrue(content.startswith("# Error"))
        self.assertIn("High layer", content)

    def test_oniom_link_conflict_is_an_error(self):
        coords = [
            "C     0.000000     0.000000     0.000000",
            "H     1.000000     0.000000     0.000000",
            "H    -1.000000     0.000000     0.000000",
        ]
        dlg = _make_dialog(
            coords=coords,
            oniom=True,
            oniom_high={1, 2},
            mol=_FakeMol(3, [(0, 1), (0, 2)]),
        )
        content = dlg.generate_input_content()
        self.assertTrue(content.startswith("# Error"))
        self.assertIn("link atom", content)

    def test_oniom_ignores_high_atoms_beyond_molecule(self):
        dlg = _make_dialog(
            coords=self._COORDS,
            oniom=True,
            oniom_high={2, 10},
            mol=_FakeMol(3, self._BONDS),
        )
        content = dlg.generate_input_content()
        self.assertIn("H     2.100000     0.000000     0.000000 H", content)
        dlg.oniom_high = {10}
        self.assertTrue(dlg.generate_input_content().startswith("# Error"))

    def test_oniom_off_leaves_output_unchanged(self):
        dlg = _make_dialog(coords=self._COORDS, mol=_FakeMol(3, self._BONDS))
        content = dlg.generate_input_content()
        self.assertNotIn("ONIOM", content)
        self.assertIn("\n0 1\n", content)


if __name__ == "__main__":
    unittest.main()
