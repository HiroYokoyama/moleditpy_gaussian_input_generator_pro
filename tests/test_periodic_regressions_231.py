"""
tests/test_periodic_regressions_231.py

Regression tests for the 2.3.1 patch:

(a) Supercell builds are idempotent. The 3D preview assigns the cell's
    molecule to the host as ``current_molecule``; building the next cell
    from that preview copy multiplied an already-expanded cell again on
    every edit (water at 2x2x2 grew 24 -> 192 -> 1536 -> 12288 -> ...).
(b) Changing the supercell repeats does not fire the automatic 3D preview.
(c) The Periodic structure panel is hidden while PBC is unchecked and
    visible when it is checked (2.3.0 only disabled it, squeezing the
    whole settings column).
(d) A cell expanding past the Gaussian PBC atom limit is blocked with an
    error instead of generating a runaway input.

Like tests/test_periodic.py, these build the real QDialog headlessly from
a private copy of the package; the whole file skips without host deps.
"""

import importlib
import importlib.util
import os
import shutil
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

_REPO_ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))
_PRIV_PKG = "_gigp_periodic_copy"


def _real_module(name):
    cur = sys.modules.get(name)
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
    return importlib.import_module(name)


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
        "numpy",
    ):
        _real_module(_dep)
except ImportError:
    pytest.skip("requires real PySide6/RDKit (host app deps)", allow_module_level=True)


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
main_dialog_mod = _load_private("main_dialog", "main_dialog.py")
panel_mod = _load_private("structure_panel", "structure_panel.py")
cell_preview_mod = _load_private("cell_preview", "cell_preview.py")
GaussianSetupDialogPro = main_dialog_mod.GaussianSetupDialogPro

from rdkit import Chem
from rdkit.Chem import AllChem


def _make_water():
    m = Chem.AddHs(Chem.MolFromSmiles("O"))
    AllChem.EmbedMolecule(m, randomSeed=42)
    return m


class _FakePlotter:
    def add_lines(self, *args, **kwargs):
        pass

    def add_point_labels(self, *args, **kwargs):
        pass

    def remove_actor(self, *args, **kwargs):
        pass

    def render(self):
        pass


class _FakeContext:
    """Host stand-in: show_cell assigns ``current_molecule`` on it."""

    def __init__(self, mol):
        self.current_molecule = mol
        self.plotter = _FakePlotter()

    def enter_3d_viewer_mode(self):
        pass

    def reset_3d_camera(self):
        pass


_CUBIC_CIF = """
data_test
_cell_length_a 4.0
_cell_length_b 4.0
_cell_length_c 4.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
_symmetry_space_group_name_H-M 'I m -3 m'
loop_
_symmetry_equiv_pos_as_xyz
'x, y, z'
'x+1/2, y+1/2, z+1/2'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Fe1 Fe 0.0 0.0 0.0
"""


class _Regression231Case(unittest.TestCase):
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
        return GaussianSetupDialogPro(**kwargs)

    def _hosted_dialog(self, source_index=0):
        """A dialog wired like the real host: get_molecule reads the
        context's current molecule, which the 3D preview replaces."""
        water = _make_water()
        ctx = _FakeContext(water)
        dlg = self._make_dialog(
            mol=water,
            get_molecule=lambda: ctx.current_molecule,
            context=ctx,
        )
        dlg.structure_panel.source_combo.setCurrentIndex(source_index)
        dlg.pbc_enable.setChecked(True)
        return dlg, ctx, water


class TestSupercellIdempotent(_Regression231Case):
    def test_repeated_builds_stay_at_one_expansion(self):
        for source_index in (0, 3):  # Current molecule / Manual cell
            dlg, ctx, water = self._hosted_dialog(source_index)
            panel = dlg.structure_panel
            for spin in panel.repeat_spins:
                spin.setValue(2)
            counts = []
            for _ in range(4):
                cell = panel.build_cell()
                counts.append(len(cell.atoms))
                panel.refresh_summary(cell)  # the generate_input_content path
            self.assertEqual(counts, [24, 24, 24, 24])
            self.assertEqual(ctx.current_molecule.GetNumAtoms(), 3)

    def test_build_after_deliberate_3d_preview_uses_original(self):
        dlg, ctx, water = self._hosted_dialog(0)
        panel = dlg.structure_panel
        for spin in panel.repeat_spins:
            spin.setValue(2)
        panel.preview_in_3d()  # deliberately hand the expansion to the host
        self.assertEqual(ctx.current_molecule.GetNumAtoms(), 24)
        self.assertTrue(
            ctx.current_molecule.HasProp(cell_preview_mod.PREVIEW_MOLECULE_PROP)
        )
        self.assertEqual(len(panel.build_cell().atoms), 24)
        self.assertEqual(len(panel.build_cell().atoms), 24)

    def test_build_after_auto_preview_uses_original(self):
        dlg, ctx, water = self._hosted_dialog(0)
        panel = dlg.structure_panel
        dlg.generate_input_content()  # repeats 1x1x1: auto preview fires
        self.assertTrue(
            ctx.current_molecule.HasProp(cell_preview_mod.PREVIEW_MOLECULE_PROP)
        )
        self.assertEqual(len(panel.build_cell().atoms), 3)
        self.assertEqual(len(panel.build_cell().atoms), 3)


class TestSupercellNoAutoPreview(_Regression231Case):
    def test_supercell_change_does_not_call_show_cell(self):
        dlg, ctx, water = self._hosted_dialog(0)
        panel = dlg.structure_panel
        calls = []

        def counting_show_cell(*args, **kwargs):
            calls.append(1)
            return []

        with patch.object(cell_preview_mod, "show_cell", counting_show_cell):
            for spin in panel.repeat_spins:
                spin.setValue(2)
            dlg.generate_input_content()
            self.assertEqual(calls, [])
            self.assertIn("24 atoms", panel.summary_label.text())
            # Control: a genuinely new cell at 1x1x1 does auto-preview.
            for spin in panel.repeat_spins:
                spin.setValue(1)
            panel.padding_spin.setValue(7.5)
            dlg.generate_input_content()
            self.assertEqual(len(calls), 1)


class TestPbcPanelVisibility(_Regression231Case):
    def test_panel_hidden_when_unchecked_visible_when_checked(self):
        dlg = self._make_dialog(mol=_make_water())
        panel = dlg.structure_panel
        self.assertFalse(dlg.pbc_enable.isChecked())
        self.assertTrue(panel.isHidden())
        dlg.pbc_enable.setChecked(True)
        self.assertFalse(panel.isHidden())
        self.assertTrue(panel.isEnabled())
        dlg.pbc_enable.setChecked(False)
        self.assertTrue(panel.isHidden())

    def test_layout_minimums(self):
        dlg = self._make_dialog(mol=_make_water())
        self.assertGreaterEqual(dlg.minimumWidth(), 1000)
        self.assertGreaterEqual(dlg.width(), 1200)
        panel = dlg.structure_panel
        self.assertGreaterEqual(panel.repeat_spins[0].minimumWidth(), 72)
        self.assertGreaterEqual(panel.manual_length_spins[0].minimumWidth(), 100)


class TestGaussianAtomLimit(_Regression231Case):
    def test_runaway_supercell_is_blocked(self):
        cif_path = os.path.join(self._tmpdir, "fe.cif")
        with open(cif_path, "w", encoding="utf-8") as fh:
            fh.write(_CUBIC_CIF)
        dlg = self._make_dialog(mol=_make_water())
        dlg.structure_panel.load_cif_path(cif_path)
        for spin in dlg.structure_panel.repeat_spins:
            spin.setValue(20)  # 2 Fe x 20x20x20 = 16,000 atoms
        dlg.pbc_enable.setChecked(True)
        content = dlg.generate_input_content()
        self.assertIn("Error generating coordinates", content)
        self.assertIn("16000 atoms", content)
