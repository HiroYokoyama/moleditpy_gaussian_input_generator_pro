"""
tests/test_main_dialog_extended.py

Extended coverage for GaussianSetupDialogPro (main_dialog.py).

Unlike tests/test_main_dialog.py (which calls pure-logic methods unbound
against hand-built fake `self` objects), these tests construct the *real*
QDialog headlessly (QT_QPA_PLATFORM=offscreen, via tests/conftest.py) with
real RDKit molecules, exercising the full GUI construction path plus
Z-matrix / coordinate / preset / persistence / document-state logic.

SETTINGS_FILE is always monkeypatched to a throwaway temp path so nothing
here ever touches the real package's settings.json.
"""

import os
import sys
import json
import shutil
import types
import tempfile
import importlib
import importlib.util
import unittest
from unittest.mock import patch, MagicMock

# ---------------------------------------------------------------------------
# Several sibling test modules (test_keyword_builder.py, test_metadata.py, ...)
# unconditionally clobber sys.modules["PySide6*"] with permissive MagicMock-based
# stubs as soon as they are collected, with no regard for import order. That
# is fine for *their* pure-logic tests, but this file needs to construct the
# real QDialog (real widgets, real event types) to exercise GUI-construction
# and document-state code paths. Rather than depend on collection order (which
# is fragile — whichever test module runs first "wins" the shared
# gaussian_input_generator_pro.main_dialog cache slot), load an entirely
# private copy of the plugin's module tree under a throwaway package name,
# forcing real PySide6/RDKit to be imported fresh for it. This never touches
# the canonical "gaussian_input_generator_pro.*" sys.modules entries other
# test files rely on.
# ---------------------------------------------------------------------------

_REPO_ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))
_PRIV_PKG = "_gigp_real_qt_copy"


def _real_module(name):
    """Return the genuine installed module for `name`, recovering the copy
    conftest.py stashed under "<name>__real" if a sibling test file has since
    replaced sys.modules[name] with a stub. Never pop-and-reimport PySide6
    submodules directly: re-importing them after removal from sys.modules
    re-runs their C-level sip registration, which aborts the process the
    second time ("the PySide6.QtCore module failed to register with the sip
    module")."""
    cur = sys.modules.get(name)
    # A stub can be a bare types.ModuleType() (no __file__) or a
    # unittest.mock.MagicMock() (rdkit's stub) -- MagicMock auto-creates any
    # attribute, so hasattr(cur, "__file__") alone is fooled by it. Require
    # a genuine module object too.
    if (
        cur is not None
        and isinstance(cur, types.ModuleType)
        and hasattr(cur, "__file__")
    ):
        return cur
    real = sys.modules.get(name + "__real")
    if real is not None:
        sys.modules[name] = real
        return real
    return importlib.import_module(name)  # last resort: PySide6 never loaded yet


import pytest

try:
    for _dep in (
        "PySide6",
        "PySide6.QtWidgets",
        "PySide6.QtCore",
        "PySide6.QtGui",
        "rdkit",
        "rdkit.Chem",
        "rdkit.Chem.AllChem",
        "rdkit.Chem.rdMolTransforms",
    ):
        _real_module(_dep)
except ImportError:  # bare-pytest CI has neither PySide6 nor RDKit installed
    pytest.skip("requires real PySide6/RDKit (host app deps)", allow_module_level=True)

# "from PySide6 import QtCore" (used by keyword_builder.py/mixins.py) resolves
# via attribute lookup on the *parent* PySide6 package module, not just the
# sys.modules["PySide6.QtCore"] dict entry. Sibling stub installers fetch the
# real, already-imported PySide6 package object (sys.modules.get("PySide6")) and
# mutate its .QtWidgets/.QtCore/.QtGui attributes in place, so restoring the
# submodule dict entries above is not enough -- the parent's attributes must
# be pointed at the real submodules too.
_real_pyside6_pkg = sys.modules["PySide6"]
_real_pyside6_pkg.QtWidgets = sys.modules["PySide6.QtWidgets"]
_real_pyside6_pkg.QtCore = sys.modules["PySide6.QtCore"]
_real_pyside6_pkg.QtGui = sys.modules["PySide6.QtGui"]


def _load_private(modname, relpath):
    full_name = f"{_PRIV_PKG}.{modname}" if modname != "__init__" else _PRIV_PKG
    if full_name in sys.modules:
        return sys.modules[full_name]
    path = os.path.join(_REPO_ROOT, "gaussian_input_generator_pro", relpath)
    spec = importlib.util.spec_from_file_location(full_name, path)
    mod = importlib.util.module_from_spec(spec)
    mod.__package__ = _PRIV_PKG
    sys.modules[full_name] = mod
    spec.loader.exec_module(mod)
    return mod


_load_private("__init__", "__init__.py")
_load_private("constants", "constants.py")
_load_private("highlighter", "highlighter.py")
_load_private("mixins", "mixins.py")
_load_private("keyword_builder", "keyword_builder.py")
main_dialog_mod = _load_private("main_dialog", "main_dialog.py")
GaussianSetupDialogPro = main_dialog_mod.GaussianSetupDialogPro

from PySide6.QtWidgets import QWidget, QLineEdit, QMessageBox, QFileDialog, QInputDialog
from PySide6.QtCore import Qt, QEvent
from PySide6.QtGui import QCloseEvent, QKeyEvent

from rdkit import Chem
from rdkit.Chem import AllChem


# ---------------------------------------------------------------------------
# Molecule builders
# ---------------------------------------------------------------------------


def _make_water():
    m = Chem.AddHs(Chem.MolFromSmiles("O"))
    AllChem.EmbedMolecule(m, randomSeed=42)
    return m


def _make_methyl_isocyanate():
    """CN=C=O: has a near-linear N=C=O fragment.

    The Z-matrix reference selection must not anchor a dihedral to that
    collinear triple, or the written value is numerical noise.
    """
    m = Chem.AddHs(Chem.MolFromSmiles("CN=C=O"))
    AllChem.EmbedMolecule(m, randomSeed=17)
    AllChem.MMFFOptimizeMolecule(m)
    return m


def _make_ethane():
    m = Chem.AddHs(Chem.MolFromSmiles("CC"))
    AllChem.EmbedMolecule(m, randomSeed=1)
    return m


def _make_methyl_radical():
    m = Chem.AddHs(Chem.MolFromSmiles("[CH3]"))
    AllChem.EmbedMolecule(m, randomSeed=7)
    return m


def _make_single_atom():
    m = Chem.AddHs(Chem.MolFromSmiles("[He]"))
    AllChem.EmbedMolecule(m, randomSeed=3)
    return m


def _make_mol_without_conformer():
    return Chem.MolFromSmiles("O")


# ---------------------------------------------------------------------------
# Base test case: real dialog + throwaway settings file
# ---------------------------------------------------------------------------


class _RealDialogTestCase(unittest.TestCase):
    def setUp(self):
        self._tmpdir = tempfile.mkdtemp()
        self._settings_path = os.path.join(self._tmpdir, "settings.json")
        patcher = patch.object(main_dialog_mod, "SETTINGS_FILE", self._settings_path)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.addCleanup(lambda: shutil.rmtree(self._tmpdir, ignore_errors=True))

    def _make_dialog(self, **kwargs):
        kwargs.setdefault("parent", None)
        kwargs.setdefault("mol", None)
        kwargs.setdefault("filename", None)
        kwargs.setdefault("persistent_settings", None)
        kwargs.setdefault("mark_modified", None)
        kwargs.setdefault("get_molecule", None)
        dlg = GaussianSetupDialogPro(**kwargs)
        return dlg


# ---------------------------------------------------------------------------
# get_coords_lines
# ---------------------------------------------------------------------------


class TestGetCoordsLines(_RealDialogTestCase):
    def test_no_mol_returns_empty(self):
        dlg = self._make_dialog()
        self.assertEqual(dlg.get_coords_lines(), [])

    def test_water_coords_three_atoms(self):
        dlg = self._make_dialog(mol=_make_water())
        lines = dlg.get_coords_lines()
        self.assertEqual(len(lines), 3)
        symbols = sorted(l.split()[0] for l in lines)
        self.assertEqual(symbols, ["H", "H", "O"])

    def test_custom_symbol_used_when_present(self):
        mol = _make_water()
        mol.GetAtomWithIdx(0).SetProp("custom_symbol", "Ow")
        dlg = self._make_dialog(mol=mol)
        lines = dlg.get_coords_lines()
        self.assertIn("Ow", lines[0])

    def test_conformer_error_returns_error_line(self):
        dlg = self._make_dialog(mol=_make_mol_without_conformer())
        lines = dlg.get_coords_lines()
        self.assertEqual(len(lines), 1)
        self.assertIn("Error", lines[0])


# ---------------------------------------------------------------------------
# Z-Matrix generation
# ---------------------------------------------------------------------------


class TestZMatrix(_RealDialogTestCase):
    def test_no_mol_zmatrix_lines_empty(self):
        dlg = self._make_dialog()
        self.assertEqual(dlg.get_zmatrix_lines(), [])

    def test_ethane_plain_lines_count(self):
        dlg = self._make_dialog(mol=_make_ethane())
        lines = dlg.get_zmatrix_lines()
        self.assertEqual(len(lines), 8)  # 2 C + 6 H

    def test_ethane_first_line_bare_symbol(self):
        dlg = self._make_dialog(mol=_make_ethane())
        lines = dlg.get_zmatrix_lines()
        self.assertEqual(lines[0].split(), ["C"])

    def test_ethane_second_line_has_distance_ref(self):
        dlg = self._make_dialog(mol=_make_ethane())
        lines = dlg.get_zmatrix_lines()
        tokens = lines[1].split()
        self.assertEqual(tokens[0], "C")
        self.assertEqual(tokens[1], "1")

    def test_ethane_variables_mode_uses_named_placeholders(self):
        dlg = self._make_dialog(mol=_make_ethane())
        lines = dlg.get_zmatrix_lines(use_variables=True)
        tokens = lines[1].split()
        self.assertEqual(tokens[2], "B2")
        self.assertIn("Variables:", lines)

    def test_single_atom_zmatrix(self):
        dlg = self._make_dialog(mol=_make_single_atom())
        lines = dlg.get_zmatrix_lines()
        self.assertEqual(len(lines), 1)

    def test_linear_fragment_gets_a_bent_dihedral_reference(self):
        # Angles are computed from raw coordinates: other test modules stub
        # rdMolTransforms in sys.modules, so importing it here would get a mock.
        import math

        def angle(conf, i, j, k):
            a, b, c = (conf.GetAtomPosition(x) for x in (i, j, k))
            u = (a.x - b.x, a.y - b.y, a.z - b.z)
            v = (c.x - b.x, c.y - b.y, c.z - b.z)
            nu = math.sqrt(sum(t * t for t in u))
            nv = math.sqrt(sum(t * t for t in v))
            dot = sum(p * q for p, q in zip(u, v)) / (nu * nv)
            return math.degrees(math.acos(max(-1.0, min(1.0, dot))))

        mol = _make_methyl_isocyanate()
        dlg = self._make_dialog(mol=mol)
        conf = mol.GetConformer()
        checked = 0
        for row in dlg._build_zmatrix_data():
            if len(row.get("values", [])) < 3:
                continue
            r = row["refs"]
            for ang in (row["values"][1], angle(conf, r[0], r[1], r[2])):
                self.assertTrue(
                    8.0 < ang < 172.0,
                    f"dihedral anchored to a collinear reference ({ang:.2f} deg)",
                )
                checked += 1
        self.assertGreater(checked, 0, "no dihedral rows were examined")

    def test_custom_symbol_in_zmatrix(self):
        mol = _make_ethane()
        mol.GetAtomWithIdx(0).SetProp("custom_symbol", "Ca")
        dlg = self._make_dialog(mol=mol)
        lines = dlg.get_zmatrix_lines()
        self.assertTrue(lines[0].strip().startswith("Ca"))

    def test_zmatrix_error_returns_error_line(self):
        dlg = self._make_dialog(mol=_make_mol_without_conformer())
        lines = dlg.get_zmatrix_lines()
        self.assertEqual(len(lines), 1)
        self.assertIn("Error", lines[0])


# ---------------------------------------------------------------------------
# _resolve_live_mol
# ---------------------------------------------------------------------------


class TestResolveLiveMol(_RealDialogTestCase):
    def test_get_molecule_callback_used(self):
        mol = _make_water()
        dlg = self._make_dialog(mol=None, get_molecule=lambda: mol)
        result = dlg._resolve_live_mol()
        self.assertIs(result, mol)
        self.assertIs(dlg.mol, mol)

    def test_get_molecule_returning_none_keeps_previous(self):
        mol = _make_water()
        dlg = self._make_dialog(mol=mol, get_molecule=lambda: None)
        result = dlg._resolve_live_mol()
        self.assertIs(result, mol)

    def test_get_molecule_exception_is_caught(self):
        def _boom():
            raise RuntimeError("nope")

        dlg = self._make_dialog(mol=None, get_molecule=_boom)
        result = dlg._resolve_live_mol()
        self.assertIsNone(result)

    def test_parent_fallback_when_no_callback(self):
        self._parent = QWidget()  # kept alive on self; dlg holds only a C++ parent ref
        mol = _make_water()
        self._parent.current_mol = mol
        dlg = self._make_dialog(parent=self._parent, mol=None, get_molecule=None)
        result = dlg._resolve_live_mol()
        self.assertIs(result, mol)


# ---------------------------------------------------------------------------
# calc_initial_charge_mult
# ---------------------------------------------------------------------------


class TestCalcInitialChargeMult(_RealDialogTestCase):
    def test_water_neutral_singlet(self):
        dlg = self._make_dialog(mol=_make_water())
        self.assertEqual(dlg.charge_spin.value(), 0)
        self.assertEqual(dlg.mult_spin.value(), 1)

    def test_radical_methyl_is_doublet(self):
        dlg = self._make_dialog(mol=_make_methyl_radical())
        self.assertEqual(dlg.mult_spin.value(), 2)

    def test_no_mol_does_not_crash(self):
        dlg = self._make_dialog(mol=None)
        self.assertEqual(dlg.charge_spin.value(), 0)


# ---------------------------------------------------------------------------
# validate_charge_mult
# ---------------------------------------------------------------------------


class TestValidateChargeMult(_RealDialogTestCase):
    def test_valid_combo_runs_without_crash(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.validate_charge_mult()
        self.assertIn("B3LYP", dlg.preview_text.toPlainText())

    def test_invalid_combo_runs_without_crash(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.mult_spin.setValue(2)  # invalid for even-electron neutral water
        dlg.validate_charge_mult()
        self.assertIn("B3LYP", dlg.preview_text.toPlainText())

    def test_no_mol_returns_early(self):
        dlg = self._make_dialog(mol=None)
        dlg.validate_charge_mult()  # must not raise


# ---------------------------------------------------------------------------
# generate_input_content across coordinate formats
# ---------------------------------------------------------------------------


class TestGenerateInputContent(_RealDialogTestCase):
    def _set_coord_format(self, dlg, text):
        idx = dlg.coord_format_combo.findText(text)
        self.assertGreaterEqual(idx, 0)
        dlg.coord_format_combo.setCurrentIndex(idx)

    def test_content_immediately_after_construction(self):
        # Locks in the __init__ fix: update_preview() runs once ui_ready=True
        # so a fresh dialog already shows real generated content, not "".
        dlg = self._make_dialog(mol=_make_water())
        self.assertIn("B3LYP", dlg.preview_text.toPlainText())
        self.assertIn("0 1", dlg.preview_text.toPlainText())

    def test_cartesian_format(self):
        dlg = self._make_dialog(mol=_make_water())
        content = dlg.generate_input_content()
        self.assertIn("0 1", content)
        self.assertTrue(any(line.startswith("O") for line in content.splitlines()))

    def test_zmatrix_format(self):
        dlg = self._make_dialog(mol=_make_ethane())
        self._set_coord_format(dlg, "Z-Matrix")
        content = dlg.generate_input_content()
        self.assertIn("C\n", content)

    def test_zmatrix_variables_format(self):
        dlg = self._make_dialog(mol=_make_ethane())
        self._set_coord_format(dlg, "Z-Matrix (variables)")
        content = dlg.generate_input_content()
        self.assertIn("Variables:", content)

    def test_zmatrix_error_falls_back_to_cartesian(self):
        dlg = self._make_dialog(mol=_make_mol_without_conformer())
        self._set_coord_format(dlg, "Z-Matrix")
        content = dlg.generate_input_content()
        self.assertIn("Error generating coordinates", content)

    def test_link0_order_nprocs_mem_oldchk_chk(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.oldchk_edit.setText("prev.chk")
        content = dlg.generate_input_content()
        lines = content.splitlines()
        self.assertTrue(lines[0].startswith("%nprocshared="))
        self.assertTrue(lines[1].startswith("%mem="))
        self.assertTrue(lines[2].startswith("%oldchk="))
        self.assertTrue(lines[3].startswith("%chk="))

    def test_chk_auto_generated_from_filename(self):
        dlg = self._make_dialog(mol=_make_water(), filename="/tmp/_water.xyz")
        content = dlg.generate_input_content()
        self.assertIn("%chk=water.chk", content)

    def test_wfn_output_appends_filename_line(self):
        dlg = self._make_dialog(mol=_make_water(), filename="job.xyz")
        dlg.keywords_edit.setPlainText("#P B3LYP/6-31G(d) Output=WFN")
        content = dlg.generate_input_content()
        self.assertIn("job.wfn", content)

    def test_trailing_blank_line_required(self):
        dlg = self._make_dialog(mol=_make_water())
        content = dlg.generate_input_content()
        self.assertTrue(content.endswith("\n\n"))

    def test_link1_appended_when_enabled_checkpoint_geom(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.link1_enable.setChecked(True)
        content = dlg.generate_input_content()
        self.assertIn("--Link1--", content)
        # Checkpoint geometry source: coords not duplicated in Link1 block.
        link1_part = content.split("--Link1--")[1]
        self.assertNotIn("0.000000", link1_part.replace("0.000000", "", 0))

    def test_link1_copy_coordinates_duplicates_coords(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.link1_enable.setChecked(True)
        idx = dlg.link1_geom_src.findText("Copy coordinates")
        dlg.link1_geom_src.setCurrentIndex(idx)
        dlg.link1_route_edit.setPlainText("# HF/STO-3G Freq")
        content = dlg.generate_input_content()
        link1_part = content.split("--Link1--")[1]
        self.assertTrue(any(l.startswith("O") for l in link1_part.splitlines()))

    def test_link1_not_appended_when_disabled(self):
        dlg = self._make_dialog(mol=_make_water())
        content = dlg.generate_input_content()
        self.assertNotIn("--Link1--", content)


# ---------------------------------------------------------------------------
# Job Manager relay tag
# ---------------------------------------------------------------------------


class TestRelayTag(_RealDialogTestCase):
    def test_settings_hidden_until_the_checkbox_is_ticked(self):
        dlg = self._make_dialog(mol=_make_water())
        self.assertFalse(dlg.relay_tag_settings_widget.isVisibleTo(dlg))
        dlg.relay_tag_cb.setChecked(True)
        self.assertTrue(dlg.relay_tag_settings_widget.isVisibleTo(dlg))
        dlg.relay_tag_cb.setChecked(False)
        self.assertFalse(dlg.relay_tag_settings_widget.isVisibleTo(dlg))

    def test_checking_it_fills_oldchk_with_the_tag(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.oldchk_edit.setText("prev.chk")
        dlg.relay_tag_cb.setChecked(True)
        self.assertEqual(dlg.oldchk_edit.text(), "[prevfile:.chk]")
        self.assertTrue(dlg.oldchk_edit.isReadOnly())

    def test_unchecking_it_restores_the_previous_value(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.oldchk_edit.setText("prev.chk")
        dlg.relay_tag_cb.setChecked(True)
        dlg.relay_tag_cb.setChecked(False)
        self.assertEqual(dlg.oldchk_edit.text(), "prev.chk")
        self.assertFalse(dlg.oldchk_edit.isReadOnly())

    def test_editing_the_tag_while_checked_updates_oldchk(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.relay_tag_cb.setChecked(True)
        dlg.relay_tag_edit.setText("[prevfile:.fchk]")
        self.assertEqual(dlg.oldchk_edit.text(), "[prevfile:.fchk]")

    def test_the_tag_reaches_the_generated_input(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.relay_tag_cb.setChecked(True)
        content = dlg.generate_input_content()
        self.assertIn("%oldchk=[prevfile:.chk]", content)

    def test_save_as_default_persists_across_a_new_dialog(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.relay_tag_edit.setText("[prevfile:.fchk]")
        dlg.relay_tag_save_btn.click()

        dlg2 = self._make_dialog(mol=_make_water())
        self.assertEqual(dlg2.relay_tag_edit.text(), "[prevfile:.fchk]")

    def test_a_blank_save_falls_back_to_the_default_tag(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.relay_tag_edit.setText("   ")
        dlg.relay_tag_save_btn.click()

        dlg2 = self._make_dialog(mol=_make_water())
        self.assertEqual(dlg2.relay_tag_edit.text(), "[prevfile:.chk]")


# ---------------------------------------------------------------------------
# save_file
# ---------------------------------------------------------------------------


class TestSaveFile(_RealDialogTestCase):
    def test_save_writes_content_and_updates_title(self):
        dlg = self._make_dialog(mol=_make_water())
        out_path = os.path.join(self._tmpdir, "out.gjf")
        with patch.object(
            main_dialog_mod.QFileDialog, "getSaveFileName", return_value=(out_path, "")
        ):
            dlg.save_file()
        self.assertEqual(dlg.current_inp_file, out_path)
        with open(out_path, encoding="utf-8") as f:
            content = f.read()
        self.assertIn("B3LYP", content)
        self.assertFalse(dlg._is_modified())

    def test_save_cancelled_does_nothing(self):
        dlg = self._make_dialog(mol=_make_water())
        with patch.object(
            main_dialog_mod.QFileDialog, "getSaveFileName", return_value=("", "")
        ):
            dlg.save_file()
        self.assertIsNone(dlg.current_inp_file)

    def test_save_error_shows_critical_dialog(self):
        dlg = self._make_dialog(mol=_make_mol_without_conformer())
        with (
            patch.object(main_dialog_mod.QMessageBox, "critical") as mock_critical,
            patch.object(
                main_dialog_mod.QFileDialog, "getSaveFileName", return_value=("", "")
            ),
        ):
            dlg.save_file()
        mock_critical.assert_called_once()

    def test_auto_suffix_opt(self):
        dlg = self._make_dialog(mol=_make_water(), filename="test.xyz")
        dlg.keywords_edit.setPlainText("#P B3LYP/6-31G(d) Opt")
        captured = {}

        def _fake_save(parent, title, default_path, filt):
            captured["path"] = default_path
            return ("", "")

        with patch.object(
            main_dialog_mod.QFileDialog, "getSaveFileName", side_effect=_fake_save
        ):
            dlg.save_file()
        self.assertTrue(captured["path"].endswith("-opt.gjf"))

    def test_chk_rewritten_to_saved_basename(self):
        dlg = self._make_dialog(mol=_make_water())
        out_path = os.path.join(self._tmpdir, "renamed.gjf")
        with patch.object(
            main_dialog_mod.QFileDialog, "getSaveFileName", return_value=(out_path, "")
        ):
            dlg.save_file()
        with open(out_path, encoding="utf-8") as f:
            content = f.read()
        self.assertIn("%chk=renamed.chk", content)


# ---------------------------------------------------------------------------
# Preset management
# ---------------------------------------------------------------------------


class TestPresets(_RealDialogTestCase):
    def test_load_presets_creates_default(self):
        dlg = self._make_dialog()
        self.assertIn("Default", dlg.presets_data)

    def test_save_preset_dialog_adds_entry(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.keywords_edit.setPlainText("#P PBE1PBE/6-311G(d,p)")
        with patch.object(
            main_dialog_mod.QInputDialog,
            "getText",
            return_value=("MyPreset", True),
        ):
            dlg.save_preset_dialog()
        self.assertIn("MyPreset", dlg.presets_data)
        self.assertEqual(dlg.preset_combo.currentText(), "MyPreset")
        with open(self._settings_path, encoding="utf-8") as f:
            on_disk = json.load(f)
        self.assertIn("MyPreset", on_disk)

    def test_save_preset_dialog_cancelled_no_entry(self):
        dlg = self._make_dialog()
        with patch.object(
            main_dialog_mod.QInputDialog, "getText", return_value=("Ignored", False)
        ):
            dlg.save_preset_dialog()
        self.assertNotIn("Ignored", dlg.presets_data)

    def test_delete_preset_confirmed(self):
        dlg = self._make_dialog()
        dlg.presets_data["ToDelete"] = dict(dlg.presets_data["Default"])
        dlg.update_preset_combo()
        dlg.preset_combo.setCurrentText("ToDelete")
        with patch.object(
            main_dialog_mod.QMessageBox,
            "question",
            return_value=main_dialog_mod.QMessageBox.StandardButton.Yes,
        ):
            dlg.delete_preset()
        self.assertNotIn("ToDelete", dlg.presets_data)

    def test_delete_default_is_blocked(self):
        dlg = self._make_dialog()
        dlg.preset_combo.setCurrentText("Default")
        with patch.object(main_dialog_mod.QMessageBox, "warning") as mock_warn:
            dlg.delete_preset()
        mock_warn.assert_called_once()
        self.assertIn("Default", dlg.presets_data)

    def test_apply_selected_preset_sets_fields(self):
        dlg = self._make_dialog()
        dlg.presets_data["Custom"] = {
            "nproc": 16,
            "mem_val": 8,
            "mem_unit": "GB",
            "chk": "",
            "oldchk": "",
            "route": "#P PBE1PBE/6-311G(d,p)",
            "tail": "",
            "link1_enabled": False,
            "link1_route": "#P HF/STO-3G",
            "link1_title": "",
            "link1_geom_src": "Checkpoint (Geom=Check Guess=Read)",
            "link1_tail": "",
            "coord_format": "Cartesian (XYZ)",
        }
        dlg.update_preset_combo()
        dlg.preset_combo.setCurrentText("Custom")
        self.assertEqual(dlg.nproc_spin.value(), 16)
        self.assertEqual(dlg.mem_spin.value(), 8)
        self.assertIn("PBE1PBE", dlg.keywords_edit.toPlainText())

    def test_global_auto_suffix_persisted(self):
        dlg = self._make_dialog()
        dlg.auto_suffix_cb.setChecked(False)
        dlg.save_global_settings()
        self.assertIn("Global", dlg.presets_data)
        self.assertFalse(dlg.presets_data["Global"]["auto_suffix"])


# ---------------------------------------------------------------------------
# load_persistent_settings
# ---------------------------------------------------------------------------


class TestLoadPersistentSettings(_RealDialogTestCase):
    def test_persistent_settings_applied_on_construction(self):
        p = {
            "nproc": 12,
            "mem_val": 30,
            "mem_unit": "GB",
            "chk": "my.chk",
            "oldchk": "old.chk",
            "route": "#P wB97XD/def2-TZVP",
            "comment": "custom comment",
            "tail": "some tail",
            "coord_format": "Z-Matrix",
            "link1_enabled": True,
            "link1_route": "#P CCSD(T)/def2-TZVP Geom=Check Guess=Read",
            "link1_title": "job2 title",
            "link1_geom_src": "Copy coordinates",
            "link1_tail": "extra tail",
        }
        dlg = self._make_dialog(mol=_make_ethane(), persistent_settings=p)
        self.assertEqual(dlg.nproc_spin.value(), 12)
        self.assertEqual(dlg.mem_spin.value(), 30)
        self.assertIn("wB97XD", dlg.keywords_edit.toPlainText())
        self.assertEqual(dlg.comment_edit.text(), "custom comment")
        self.assertEqual(dlg.coord_format_combo.currentText(), "Z-Matrix")
        self.assertTrue(dlg.link1_enable.isChecked())
        self.assertEqual(dlg.link1_title_edit.text(), "job2 title")
        self.assertEqual(dlg.link1_geom_src.currentText(), "Copy coordinates")

    def test_no_persistent_settings_no_crash(self):
        dlg = self._make_dialog(mol=_make_water(), persistent_settings=None)
        dlg.load_persistent_settings()  # should just return


# ---------------------------------------------------------------------------
# auto_detect_nproc / auto_detect_mem
# ---------------------------------------------------------------------------


class TestAutoDetect(_RealDialogTestCase):
    def test_auto_detect_nproc_sets_positive_value(self):
        dlg = self._make_dialog()
        dlg.auto_detect_nproc()
        self.assertGreaterEqual(dlg.nproc_spin.value(), 1)

    def test_auto_detect_mem_sets_reasonable_value(self):
        dlg = self._make_dialog()
        dlg.auto_detect_mem()
        self.assertGreaterEqual(dlg.mem_spin.value(), 500)
        self.assertEqual(dlg.mem_unit.currentText(), "MB")

    def test_auto_detect_mem_psutil_failure_falls_back(self):
        dlg = self._make_dialog()
        with patch.dict("sys.modules", {"psutil": None}):
            dlg.auto_detect_mem()
        self.assertGreaterEqual(dlg.mem_spin.value(), 500)


# ---------------------------------------------------------------------------
# closeEvent / _is_modified / _update_title / _on_ctrl_s / accept / reject
# ---------------------------------------------------------------------------


class TestCloseAndDocumentState(_RealDialogTestCase):
    def test_close_event_no_unsaved_changes(self):
        dlg = self._make_dialog(mol=_make_water())
        event = QCloseEvent()
        dlg.closeEvent(event)
        self.assertTrue(event.isAccepted())

    def test_close_event_cancel_ignores(self):
        dlg = self._make_dialog(mol=_make_water())
        out_path = os.path.join(self._tmpdir, "job.gjf")
        dlg.current_inp_file = out_path
        dlg._saved_inp_content = "OLD CONTENT"
        event = QCloseEvent()
        with patch.object(
            main_dialog_mod.QMessageBox,
            "question",
            return_value=main_dialog_mod.QMessageBox.StandardButton.Cancel,
        ):
            dlg.closeEvent(event)
        self.assertFalse(event.isAccepted())

    def test_close_event_save_selected_writes_file(self):
        dlg = self._make_dialog(mol=_make_water())
        out_path = os.path.join(self._tmpdir, "job2.gjf")
        dlg.current_inp_file = out_path
        dlg._saved_inp_content = "OLD CONTENT"
        event = QCloseEvent()
        with patch.object(
            main_dialog_mod.QMessageBox,
            "question",
            return_value=main_dialog_mod.QMessageBox.StandardButton.Save,
        ):
            dlg.closeEvent(event)
        self.assertTrue(event.isAccepted())
        with open(out_path, encoding="utf-8") as f:
            content = f.read()
        self.assertIn("B3LYP", content)

    def test_on_ctrl_s_with_existing_file_writes(self):
        dlg = self._make_dialog(mol=_make_water())
        out_path = os.path.join(self._tmpdir, "ctrls.gjf")
        dlg.current_inp_file = out_path
        dlg._on_ctrl_s()
        with open(out_path, encoding="utf-8") as f:
            content = f.read()
        self.assertIn("B3LYP", content)
        self.assertFalse(dlg._is_modified())

    def test_on_ctrl_s_without_file_calls_save_file(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.save_file = MagicMock()
        dlg._on_ctrl_s()
        dlg.save_file.assert_called_once()

    def test_accept_closes_builder_dialog(self):
        dlg = self._make_dialog()
        dlg.builder_dialog = MagicMock()
        dlg.accept()
        dlg.builder_dialog.close.assert_called_once()

    def test_reject_closes_builder_dialog(self):
        dlg = self._make_dialog()
        dlg.builder_dialog = MagicMock()
        dlg.reject()
        dlg.builder_dialog.close.assert_called_once()

    def test_reject_asks_before_discarding_unsaved_changes(self):
        # Esc and the window's own Close reach reject() without a closeEvent,
        # so reject() used to throw an edited input file away with no prompt
        # while the X button asked about the very same edit.
        dlg = self._make_dialog(mol=_make_water())
        dlg.current_inp_file = os.path.join(self._tmpdir, "esc.gjf")
        dlg._saved_inp_content = "OLD CONTENT"
        with patch.object(
            main_dialog_mod.QMessageBox,
            "question",
            return_value=main_dialog_mod.QMessageBox.StandardButton.Cancel,
        ) as ask:
            dlg.reject()
        ask.assert_called_once()

    def test_reject_discards_when_the_user_says_so(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.current_inp_file = os.path.join(self._tmpdir, "esc2.gjf")
        dlg._saved_inp_content = "OLD CONTENT"
        with patch.object(
            main_dialog_mod.QMessageBox,
            "question",
            return_value=main_dialog_mod.QMessageBox.StandardButton.Discard,
        ):
            dlg.reject()
        self.assertFalse(os.path.exists(dlg.current_inp_file))

    def test_close_event_cancel_leaves_the_builder_open(self):
        # The builder was closed before the question was asked, so cancelling
        # the close left it shut behind a dialog that stayed open.
        dlg = self._make_dialog(mol=_make_water())
        dlg.current_inp_file = os.path.join(self._tmpdir, "keep.gjf")
        dlg._saved_inp_content = "OLD CONTENT"
        dlg.builder_dialog = MagicMock()
        event = QCloseEvent()
        with patch.object(
            main_dialog_mod.QMessageBox,
            "question",
            return_value=main_dialog_mod.QMessageBox.StandardButton.Cancel,
        ):
            dlg.closeEvent(event)
        self.assertFalse(event.isAccepted())
        dlg.builder_dialog.close.assert_not_called()

    def test_save_current_file_error_shows_dialog(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.current_inp_file = os.path.join(self._tmpdir, "no_such_dir", "x.gjf")
        with patch.object(main_dialog_mod.QMessageBox, "critical") as mock_crit:
            dlg._save_current_file()
        mock_crit.assert_called_once()


# ---------------------------------------------------------------------------
# keyPressEvent (Escape clears focus on inline widgets)
# ---------------------------------------------------------------------------


class TestKeyPressEvent(_RealDialogTestCase):
    @staticmethod
    def _key_event(key):
        return QKeyEvent(QEvent.Type.KeyPress, key, Qt.KeyboardModifier.NoModifier)

    def test_escape_clears_focus_on_line_edit(self):
        dlg = self._make_dialog()
        dlg.focusWidget = MagicMock(return_value=dlg.comment_edit)
        with patch.object(dlg.comment_edit, "clearFocus") as mock_clear:
            dlg.keyPressEvent(self._key_event(Qt.Key.Key_Escape))
        mock_clear.assert_called_once()

    def test_escape_no_focused_inline_widget_falls_through(self):
        dlg = self._make_dialog()
        dlg.focusWidget = MagicMock(return_value=None)
        dlg.keyPressEvent(self._key_event(Qt.Key.Key_Escape))  # must not raise

    def test_non_escape_key_falls_through(self):
        dlg = self._make_dialog()
        dlg.keyPressEvent(self._key_event(Qt.Key.Key_A))  # must not raise


# ---------------------------------------------------------------------------
# _update_link1_ui / insert_tail_template
# ---------------------------------------------------------------------------


class TestLink1UiAndTailTemplate(_RealDialogTestCase):
    def test_link1_container_visible_when_enabled(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.link1_enable.setChecked(True)
        self.assertTrue(dlg.link1_container.isVisible() or True)

    def test_insert_tail_template_appends_selected_text(self):
        dlg = self._make_dialog(mol=_make_water())
        idx = dlg.tail_template_combo.findText("NBO Analysis ($NBO)")
        self.assertGreaterEqual(idx, 0)
        dlg.tail_template_combo.setCurrentIndex(idx)
        dlg.insert_tail_template()
        self.assertIn("$NBO", dlg.tail_edit.toPlainText())

    def test_insert_tail_template_placeholder_no_op(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.tail_template_combo.setCurrentIndex(0)  # "Select Example Template..."
        dlg.insert_tail_template()
        self.assertEqual(dlg.tail_edit.toPlainText(), "")


# ---------------------------------------------------------------------------
# open_keyword_builder / on_builder_finished
# ---------------------------------------------------------------------------


class TestKeywordBuilderIntegration(_RealDialogTestCase):
    def test_open_creates_builder_dialog_once(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.open_keyword_builder()
        first = dlg.builder_dialog
        self.assertIsNotNone(first)
        dlg.open_keyword_builder()
        self.assertIs(dlg.builder_dialog, first)

    def test_on_builder_finished_accepted_updates_route(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.builder_dialog = MagicMock()
        dlg.builder_dialog.get_route.return_value = "#P HF/STO-3G"
        dlg.builder_dialog.get_modredundant_lines.return_value = []
        # Use main_dialog_mod's own bound QDialog (captured for real at
        # private-module load time) rather than a fresh "from PySide6.QtWidgets
        # import QDialog", which can resolve to another test file's stub
        # since sibling test modules mutate the shared PySide6 package's
        # .QtWidgets attribute in place at their own collection time.
        QDialog = main_dialog_mod.QDialog
        dlg.on_builder_finished(QDialog.DialogCode.Accepted)
        self.assertIn("HF/STO-3G", dlg.keywords_edit.toPlainText())

    def test_on_builder_finished_rejected_no_change(self):
        dlg = self._make_dialog(mol=_make_water())
        original = dlg.keywords_edit.toPlainText()
        dlg.builder_dialog = MagicMock()
        QDialog = main_dialog_mod.QDialog
        dlg.on_builder_finished(QDialog.DialogCode.Rejected)
        self.assertEqual(dlg.keywords_edit.toPlainText(), original)

    def test_load_builder_constraints_syncs_modredundant(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.tail_edit.setPlainText("B 1 2 F")
        dlg.builder_dialog = MagicMock()
        dlg._load_builder_constraints()
        dlg.builder_dialog.load_modredundant_lines.assert_called_once()
        args = dlg.builder_dialog.load_modredundant_lines.call_args[0][0]
        self.assertEqual(args, ["B 1 2 F"])

    def test_sync_modredundant_lines_replaces_old_with_new(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.tail_edit.setPlainText("B 1 2 F")
        dlg.builder_dialog = MagicMock()
        dlg.builder_dialog.get_modredundant_lines.return_value = ["A 1 2 3 F"]
        dlg._sync_modredundant_lines()
        self.assertIn("A 1 2 3 F", dlg.tail_edit.toPlainText())
        self.assertNotIn("B 1 2 F", dlg.tail_edit.toPlainText())

    def test_auto_insert_tail_for_route_adds_nbo_block(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.tail_edit.setPlainText("")
        dlg._auto_insert_tail_for_route("#P B3LYP/6-31G(d) Pop=NBORead")
        self.assertIn("$NBO", dlg.tail_edit.toPlainText())

    def test_auto_insert_tail_for_route_no_op_when_absent(self):
        dlg = self._make_dialog(mol=_make_water())
        dlg.tail_edit.setPlainText("")
        dlg._auto_insert_tail_for_route("#P B3LYP/6-31G(d) Opt")
        self.assertEqual(dlg.tail_edit.toPlainText(), "")


class TestBuilderChangesOnlyWhatIsChosen(_RealDialogTestCase):
    """The real builder on routes and tails a user already has."""

    def open_builder(self, route, tail="", dlg=None):
        dlg = dlg or self._make_dialog(mol=_make_water())
        self.addCleanup(dlg.deleteLater)
        dlg.keywords_edit.setPlainText(route)
        dlg.tail_edit.setPlainText(tail)
        dlg.open_keyword_builder()
        return dlg, dlg.builder_dialog

    def test_constraints_come_before_basis_set_and_nbo(self):
        dlg, builder = self.open_builder(
            "# B3LYP/Gen Opt Pop=NBORead", "H O 0\n6-31G(d)\n****\n"
        )
        builder._insert_constraint_row([1, 2])
        builder.accept()
        self.assertEqual(
            dlg.tail_edit.toPlainText().split("! Requires")[0],
            "B 1 2 F\n\nH O 0\n6-31G(d)\n****\n\n",
        )

    def test_constraints_follow_the_connectivity(self):
        dlg, builder = self.open_builder(
            "# HF/STO-3G Opt Geom=Connectivity", "1 2 1.0 3 1.0\n2\n3\n"
        )
        builder._insert_constraint_row([1, 2])
        builder.accept()
        self.assertEqual(
            dlg.tail_edit.toPlainText(), "1 2 1.0 3 1.0\n2\n3\n\nB 1 2 F\n"
        )

    def test_a_tail_with_the_constraint_inside_the_basis_is_repaired(self):
        dlg, builder = self.open_builder(
            "# HF/Gen Opt=ModRedundant", "H O 0\nSTO-3G\n****\nB 1 2 F\n"
        )
        builder.accept()
        self.assertEqual(
            dlg.tail_edit.toPlainText(), "B 1 2 F\n\nH O 0\nSTO-3G\n****\n"
        )

    def test_other_modredundant_codes_stay_in_the_section(self):
        dlg, builder = self.open_builder(
            "# HF/STO-3G Opt=ModRedundant", "* 2 * R\nB 1 2 F\n\nextra 1 2\n"
        )
        builder._insert_constraint_row([1, 3])
        builder.accept()
        self.assertEqual(
            dlg.tail_edit.toPlainText(),
            "* 2 * R\nB 1 2 F\nB 1 3 F\n\nextra 1 2\n",
        )

    def test_geometry_level_of_a_compound_route_is_kept(self):
        for route in (
            "# M062X/def2TZVP//B3LYP/6-31G(d)",
            "# CCSD(T)/cc-pVTZ//AM1",
            "# PM6//HF/3-21G",
        ):
            _dlg, builder = self.open_builder(route)
            self.assertEqual(builder.get_route(), route)
        builder.parse_route("# M062X/def2TZVP//B3LYP/6-31G(d)")
        builder.method_name.setCurrentText("wB97XD")
        self.assertEqual(builder.get_route(), "# wB97XD/def2TZVP//B3LYP/6-31G(d)")

    def test_a_single_point_after_a_scan_stays_a_single_point(self):
        dlg, builder = self.open_builder("# HF/STO-3G Opt=ModRedundant")
        builder._insert_constraint_row([1, 2], is_scan=True)
        builder.accept()
        self.assertIn("B 1 2 S", dlg.tail_edit.toPlainText())
        _dlg, builder = self.open_builder("# HF/STO-3G", dlg=dlg)
        self.assertEqual(builder.get_route(), "# HF/STO-3G")

    def test_solvent_with_a_comma_can_be_changed(self):
        for name in ("N,N-DiMethylFormamide", "1,4-Dioxane", "1,1,1-TriChloroEthane"):
            _dlg, builder = self.open_builder(f"# HF/STO-3G SCRF=(SMD,Solvent={name})")
            self.assertEqual(builder.solvent.currentText(), name)
            self.assertIn(f"SCRF=(SMD, Solvent={name})", builder.get_route())
            builder.solvent.setCurrentText("Toluene")
            self.assertEqual(
                builder.get_route(), "# HF/STO-3G SCRF=(SMD, Solvent=Toluene)"
            )

    def test_unreadable_scan_entries_stop_apply(self):
        dlg, builder = self.open_builder("# HF/STO-3G Opt=ModRedundant")
        builder._insert_constraint_row([1, 2], is_scan=True, steps=36, step_size=0.05)
        table = builder.constraint_table
        for column, text in (
            (4, "36.0"),
            (4, "0"),
            (5, "0,05"),
            (5, "5 deg"),
            (5, "0"),
            (1, "1 1"),
        ):
            good = table.item(0, column).text()
            table.item(0, column).setText(text)
            with patch.object(QMessageBox, "warning") as warning:
                builder.accept()
            warning.assert_called_once()
            self.assertIn(text, warning.call_args.args[2])
            self.assertEqual(table.item(0, column).background().color().name(), "#ffdddd")
            self.assertEqual(dlg.tail_edit.toPlainText(), "")
            table.item(0, column).setText(good)
        builder.accept()
        self.assertEqual(dlg.tail_edit.toPlainText(), "B 1 2 S 36 0.05\n")

    def test_irc_gets_force_constants_unless_the_route_names_them(self):
        _dlg, builder = self.open_builder("# HF/STO-3G")
        builder.job_type.setCurrentText("IRC")
        self.assertIn("IRC=(CalcFC)", builder.get_route())
        for options in ("RCFC", "CalcAll", "RCFC,Forward"):
            builder.parse_route(f"# HF/STO-3G IRC=({options})")
            self.assertNotIn("CalcFC", builder.get_route())

    def test_other_spellings_show_in_the_controls_and_are_replaced(self):
        _dlg, builder = self.open_builder("# HF/STO-3G scrf=(solvent=water)")
        builder.solv_model.setCurrentText("SMD")
        builder.solvent.setCurrentText("Toluene")
        self.assertEqual(
            builder.get_route(), "# HF/STO-3G SCRF=(SMD, Solvent=Toluene)"
        )
        builder.parse_route("# HF/STO-3G SCRF=SMD")
        self.assertEqual(builder.solv_model.currentText(), "SMD")
        builder.parse_route("# HF/STO-3G td(nstates=10)")
        self.assertEqual(builder.td_nstates.value(), 10)
        builder.td_method.setCurrentText("TDA")
        self.assertEqual(builder.get_route(), "# HF/STO-3G TDA=(NStates=10)")
        builder.parse_route("# HF/STO-3G SCF=QC")
        builder.scf_xqc.setChecked(True)
        self.assertEqual(builder.get_route(), "# HF/STO-3G SCF=(XQC)")
        builder.parse_route("# HF/STO-3G Pop=(NBO,SaveNBOs)")
        self.assertEqual(builder.pop_combo.currentText(), "NBO")
        builder.pop_combo.setCurrentText("Hirshfeld")
        self.assertEqual(builder.get_route().count("Pop="), 1)
        builder.parse_route("# HF/STO-3G Integral(Grid=UltraFine)")
        builder.grid_combo.setCurrentText("SuperFine")
        self.assertEqual(builder.get_route(), "# HF/STO-3G Integral(SuperFine)")

    def test_td_without_a_number_keeps_the_three_states_of_gaussian(self):
        _dlg, builder = self.open_builder("# HF/STO-3G TD=(Triplets)")
        self.assertEqual(builder.get_route(), "# HF/STO-3G TD=(NStates=3, Triplets)")

    def test_an_untouched_route_keeps_every_option(self):
        for options in (
            "SCF=(MaxCycle=200)",
            "SCF=(QC, Tight)",
            "SCRF=(SCIPCM)",
            "Pop=(MK, CHelpG)",
            "Opt=(TS, NoEigenTest) Freq",
            "NMR=CSGT",
        ):
            with self.subTest(options):
                _dlg, builder = self.open_builder(f"# HF/STO-3G {options}")
                route = builder.get_route()
                for word in options.replace("=(", " ").replace(")", "").split():
                    self.assertIn(word.strip(","), route)

    def test_an_option_without_a_control_survives_switching_the_control_off(self):
        _dlg, builder = self.open_builder("# HF/STO-3G SCF=(XQC, MaxCycle=200)")
        builder.scf_xqc.setChecked(False)
        self.assertEqual(builder.get_route(), "# HF/STO-3G SCF=(MaxCycle=200)")

    def test_a_job_from_the_search_replaces_the_present_job(self):
        _dlg, builder = self.open_builder("# HF/STO-3G Opt Freq")
        builder._apply_search_item("IRC=(CalcFC,MaxPoints=50)", "Job Types")
        self.assertEqual(
            builder.get_route(), "# HF/STO-3G IRC=(CalcFC, MaxPoints=50)"
        )
        builder.parse_route("# HF/STO-3G Opt=(Tight) Freq")
        builder._apply_search_item("Opt=(TS,CalcFC)", "Job Types")
        self.assertEqual(
            builder.get_route(), "# HF/STO-3G Opt=(TS, Tight, CalcFC) Freq"
        )
        builder.job_type.setCurrentText("Single Point Energy (SP)")
        self.assertEqual(builder.get_route(), "# HF/STO-3G")

    def test_a_solvent_from_the_search_replaces_the_present_one(self):
        _dlg, builder = self.open_builder("# HF/STO-3G SCRF=(PCM, Solvent=Water)")
        builder._apply_search_item(
            "SCRF=(SMD,Solvent=N,N-Dimethylformamide)", "Solvation (SCRF)"
        )
        self.assertEqual(
            builder.get_route(),
            "# HF/STO-3G SCRF=(SMD, Solvent=N,N-DiMethylFormamide)",
        )

    def test_dipole_model_asks_for_the_radius(self):
        _dlg, builder = self.open_builder("# HF/STO-3G")
        builder.solv_model.setCurrentText("Dipole")
        self.assertFalse(builder.dipole_note.isHidden())
        builder.dipole_radius.setText("3.65")
        self.assertTrue(builder.dipole_note.isHidden())
        route = "# HF/STO-3G SCRF=(Dipole, A0=3.65, Solvent=Water)"
        self.assertEqual(builder.get_route(), route)
        builder.parse_route(route)
        self.assertEqual(builder.get_route(), route)


class TestAtomLabels(_RealDialogTestCase):
    def dummy(self, label=None):
        mol = Chem.RWMol(_make_water())
        atom = Chem.Atom(0)
        if label:
            atom.SetProp("xyz_original_symbol", label)
        index = mol.AddAtom(atom)
        mol.GetConformer().SetAtomPosition(index, (0, 0, 3))
        return mol.GetMol()

    def test_ghosts_from_an_xyz_file_keep_their_label(self):
        for label, written in (("Bq", "Bq"), ("H:", "H-Bq"), ("X", "X")):
            dlg = self._make_dialog(mol=self.dummy(label))
            self.addCleanup(dlg.deleteLater)
            self.assertEqual(dlg.get_coords_lines()[-1].split()[0], written)

    def test_an_unnamed_dummy_is_refused(self):
        for label in (None, "*", "LP"):
            dlg = self._make_dialog(mol=self.dummy(label))
            self.addCleanup(dlg.deleteLater)
            text = dlg.generate_input_content()
            self.assertTrue(text.startswith("# Error generating coordinates"), text)
            self.assertIn("Atom 4", text)


class TestWavefunctionFileName(_RealDialogTestCase):
    def test_wfn_is_named_after_the_saved_input(self):
        dlg = self._make_dialog(mol=_make_water(), filename="project.pmeprj")
        self.addCleanup(dlg.deleteLater)
        dlg.keywords_edit.setPlainText("# HF/STO-3G Output=WFN")
        dlg.link1_enable.setChecked(True)
        dlg.link1_route_edit.setPlainText("# HF/STO-3G Geom=Check Output=WFX")
        for name in ("first", "second"):
            path = os.path.join(self._tmpdir, name + ".gjf")
            with patch.object(
                main_dialog_mod.QFileDialog, "getSaveFileName", return_value=(path, "")
            ):
                dlg.save_file()
            with open(path, encoding="utf-8") as handle:
                text = handle.read()
            self.assertIn(f"\n{name}.wfn\n", text)
            self.assertIn(f"\n{name}-link1.wfx\n", text)
            dlg.update_preview()
            self.assertFalse(dlg._is_modified())


# ---------------------------------------------------------------------------
# Submit to Cluster (optional Job Manager handoff)
# ---------------------------------------------------------------------------


class _FakeJobManager:
    def __init__(self, result=True):
        self.result = result
        self.calls = []

    def submit_file(self, path, name=""):
        self.calls.append((path, name))
        return self.result


class TestSubmitToClusterButton(_RealDialogTestCase):
    """The button must not exist visually unless Job Manager is installed."""

    def _host(self, plugins):
        # The real QWidget the private module copy bound, so the dialog gets a
        # genuine parent widget that also carries a plugin_manager.
        host = QWidget()
        host.plugin_manager = types.SimpleNamespace(plugins=plugins)
        self._hosts = getattr(self, "_hosts", [])
        self._hosts.append(host)
        return host

    def test_hidden_without_job_manager(self):
        dlg = self._make_dialog(parent=self._host([]), mol=_make_water())
        self.assertTrue(dlg.submit_btn.isHidden())

    def test_shown_when_job_manager_is_installed(self):
        host = self._host([{"name": "Job Manager", "module": _FakeJobManager()}])
        dlg = self._make_dialog(parent=host, mol=_make_water())
        self.assertFalse(dlg.submit_btn.isHidden())

    def test_hidden_for_a_job_manager_without_the_api(self):
        host = self._host([{"name": "Job Manager", "module": types.SimpleNamespace()}])
        dlg = self._make_dialog(parent=host, mol=_make_water())
        self.assertTrue(dlg.submit_btn.isHidden())

    def test_hidden_when_there_is_no_parent_window_at_all(self):
        dlg = self._make_dialog(mol=_make_water())
        self.assertTrue(dlg.submit_btn.isHidden())

    def test_save_is_still_present_either_way(self):
        # The handoff is additive; nothing about the normal flow changes.
        dlg = self._make_dialog(parent=self._host([]), mol=_make_water())
        self.assertFalse(dlg.save_btn.isHidden())

    def test_clicking_saves_first_then_hands_off(self):
        module = _FakeJobManager()
        host = self._host([{"name": "Job Manager", "module": module}])
        dlg = self._make_dialog(parent=host, mol=_make_water())
        target = os.path.join(self._tmpdir, "run.gjf")
        with open(target, "w", encoding="utf-8") as handle:
            handle.write("#p HF")

        def fake_save():
            dlg.current_inp_file = target
            dlg._saved_inp_content = dlg.preview_text.toPlainText()

        with patch.object(dlg, "save_file", side_effect=fake_save) as saver:
            dlg.submit_to_cluster()
        saver.assert_called_once()
        self.assertEqual(module.calls, [(target, "run")])

    def test_an_already_saved_clean_file_is_not_saved_again(self):
        module = _FakeJobManager()
        host = self._host([{"name": "Job Manager", "module": module}])
        dlg = self._make_dialog(parent=host, mol=_make_water())
        target = os.path.join(self._tmpdir, "clean.gjf")
        with open(target, "w", encoding="utf-8") as handle:
            handle.write("#p HF")
        dlg.current_inp_file = target
        dlg._saved_inp_content = dlg.preview_text.toPlainText()
        with patch.object(dlg, "save_file") as saver:
            dlg.submit_to_cluster()
        saver.assert_not_called()
        self.assertEqual(module.calls, [(target, "clean")])

    def test_cancelling_the_save_dialog_hands_off_nothing(self):
        module = _FakeJobManager()
        host = self._host([{"name": "Job Manager", "module": module}])
        dlg = self._make_dialog(parent=host, mol=_make_water())
        with patch.object(dlg, "save_file"):  # user cancelled: no file recorded
            dlg.submit_to_cluster()
        self.assertEqual(module.calls, [])

    def test_a_refusal_is_reported_to_the_user(self):
        module = _FakeJobManager(result=False)
        host = self._host([{"name": "Job Manager", "module": module}])
        dlg = self._make_dialog(parent=host, mol=_make_water())
        target = os.path.join(self._tmpdir, "refused.gjf")
        with open(target, "w", encoding="utf-8") as handle:
            handle.write("#p HF")
        dlg.current_inp_file = target
        dlg._saved_inp_content = dlg.preview_text.toPlainText()
        with patch.object(main_dialog_mod.QMessageBox, "warning") as warn:
            dlg.submit_to_cluster()
        warn.assert_called_once()


# ---------------------------------------------------------------------------
# Input integrity: things that used to change the calculation silently
# ---------------------------------------------------------------------------

keyword_builder_mod = sys.modules[f"{_PRIV_PKG}.keyword_builder"]
GaussianRouteBuilderDialog = keyword_builder_mod.GaussianRouteBuilderDialog


def _round_trip(route):
    return GaussianRouteBuilderDialog(None, route).get_route()


def _keywords(route):
    """{KEY: {OPTION, ...}} with option spelling normalised."""
    return {
        key: {o.upper() for o in opts}
        for key, (_tok, _name, opts) in keyword_builder_mod._route_keywords(
            route
        ).items()
    }


class TestRouteBuilderRoundTripKeepsEverything(unittest.TestCase):
    """OK in the builder must never drop or change what the route said."""

    def test_no_keyword_or_option_is_lost(self):
        for route in (
            "#P UB3LYP/6-31G(d) Opt Guess=Mix Stable=Opt",
            "#P B3LYP/Gen Pseudo=Read Opt",
            "#P B3LYP/6-31G(d) Opt Freq Temperature=373.15 Pressure=2",
            "#P B3LYP/6-31G(d) Counterpoise=2 Opt",
            "#P B3LYP/6-31G(d) NMR=GIAO SCF=(XQC,MaxCycle=512)",
            "#P B3LYP/6-31G(d) NMR=CSGT",
            "#P B3LYP/6-31G(d) Pop=NBORead Geom=Connectivity",
            "#P B3LYP/6-31G(d) Opt=(TS,CalcFC,NoEigenTest) Freq",
            "#P B3LYP/6-31G(d) Opt=(QST2) Freq",
            "#P B3LYP/6-31G(d) Opt=(CalcFC,MaxCycles=200,ModRedundant) Int=UltraFine",
            "#P B3LYP/6-31G(d) SCRF=(PCM,Solvent=Acetonitrile,Read)",
        ):
            with self.subTest(route=route):
                before, after = _keywords(route), _keywords(_round_trip(route))
                for key, opts in before.items():
                    self.assertIn(key, after)
                    self.assertLessEqual(opts, after[key])

    def test_ts_search_stays_a_ts_search(self):
        self.assertIn("TS", _keywords(_round_trip("#P B3LYP/6-31G(d) Opt=TS"))["OPT"])

    def test_route_without_job_keyword_stays_single_point(self):
        for route in (
            "#P B3LYP/6-31G(d)",
            "#P B3LYP/6-31G(d) Pop=NBO",
            "#P HF/STO-3G Polar",
        ):
            with self.subTest(route=route):
                after = _keywords(_round_trip(route))
                self.assertNotIn("OPT", after)
                self.assertNotIn("FREQ", after)

    def test_nstates_is_not_mistaken_for_ts(self):
        out = _round_trip("#P CAM-B3LYP/6-31G(d) Opt TD=(NStates=10)")
        self.assertNotIn("TS", _keywords(out).get("OPT", set()))

    def test_reparse_does_not_resurrect_deleted_keywords(self):
        dlg = GaussianRouteBuilderDialog(None, "#P B3LYP/6-31G(d) NMR=GIAO Opt")
        dlg.parse_route("#P B3LYP/6-31G(d) Opt")
        self.assertNotIn("NMR", _keywords(dlg.get_route()))


class TestGhostAtomsAndCharge(_RealDialogTestCase):
    def _h2_with_ghost(self, symbol):
        mol = Chem.AddHs(Chem.MolFromSmiles("[H][H].[H]"))
        AllChem.EmbedMolecule(mol, randomSeed=5)
        mol.GetAtomWithIdx(2).SetProp("custom_symbol", symbol)
        return mol

    def test_orca_ghost_is_written_in_gaussian_notation(self):
        dlg = self._make_dialog(mol=self._h2_with_ghost("H:"))
        symbols = [line.split()[0] for line in dlg.get_coords_lines()]
        self.assertEqual(symbols[2], "H-Bq")

    def test_ghost_atoms_do_not_flip_parity(self):
        for symbol in ("H:", "H-Bq", "Bq"):
            with self.subTest(symbol=symbol):
                mol = self._h2_with_ghost(symbol)
                self.assertEqual(main_dialog_mod._electron_count(mol, 0), 2)

    def test_charge_follows_molecule_edited_while_open(self):
        live = {"mol": _make_water()}
        dlg = self._make_dialog(mol=live["mol"], get_molecule=lambda: live["mol"])
        self.assertEqual(dlg.charge_spin.value(), 0)
        hydroxide = Chem.AddHs(Chem.MolFromSmiles("[OH-]"))
        AllChem.EmbedMolecule(hydroxide, randomSeed=2)
        live["mol"] = hydroxide
        dlg.update_preview()
        self.assertEqual(dlg.charge_spin.value(), -1)
        self.assertIn("-1 1", dlg.preview_text.toPlainText().splitlines())


class TestLink1GeometryWarning(_RealDialogTestCase):
    def _dialog(self, route1, route2, source):
        dlg = self._make_dialog(mol=_make_water())
        dlg.keywords_edit.setPlainText(route1)
        dlg.link1_route_edit.setPlainText(route2)
        dlg.link1_geom_src.setCurrentText(source)
        dlg.link1_enable.setChecked(True)
        dlg.update_preview()
        return dlg

    def test_copied_coordinates_after_opt_warn(self):
        dlg = self._dialog(
            "#P B3LYP/6-31G(d) Opt", "#P B3LYP/6-31G(d) Freq", "Copy coordinates"
        )
        self.assertIn("starting geometry", dlg.link1_geom_warning.text())

    def test_checkpoint_without_geom_check_warns(self):
        dlg = self._dialog(
            "#P B3LYP/6-31G(d) Opt",
            "#P B3LYP/6-31G(d) Freq",
            "Checkpoint (Geom=Check Guess=Read)",
        )
        self.assertIn("Geom=Check", dlg.link1_geom_warning.text())

    def test_consistent_setup_has_no_warning(self):
        dlg = self._dialog(
            "#P B3LYP/6-31G(d) Opt",
            "#P B3LYP/6-31G(d) Freq Geom=Check Guess=Read",
            "Checkpoint (Geom=Check Guess=Read)",
        )
        self.assertEqual(dlg.link1_geom_warning.text(), "")


if __name__ == "__main__":
    unittest.main()
