"""
tests/test_periodic.py

Periodic boundary condition (PBC) support in GaussianSetupDialogPro:
the shared StructurePanel provides the cell (current molecule boxed in
vacuum, or a CIF), and generate_input_content() writes the PBC route
keyword plus TV translation-vector lines after the coordinates.

Like tests/test_main_dialog_extended.py, these tests construct the real
QDialog headlessly from a private copy of the package loaded with real
PySide6/RDKit, so sibling stub modules cannot interfere. The whole file
skips when the host app dependencies are unavailable (bare-pytest CI).
"""

import json
import os
import sys
import types
import shutil
import tempfile
import importlib
import importlib.util
import unittest
from unittest.mock import patch

_REPO_ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))
_PRIV_PKG = "_gigp_periodic_copy"


def _real_module(name):
    """Return the genuine installed module for `name`, recovering the copy
    conftest.py stashed under "<name>__real" if a sibling test file has
    since replaced sys.modules[name] with a stub."""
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
except ImportError:  # bare-pytest CI has neither PySide6 nor RDKit installed
    pytest.skip("requires real PySide6/RDKit (host app deps)", allow_module_level=True)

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
main_dialog_mod = _load_private("main_dialog", "main_dialog.py")
GaussianSetupDialogPro = main_dialog_mod.GaussianSetupDialogPro

from rdkit import Chem
from rdkit.Chem import AllChem


def _make_water():
    m = Chem.AddHs(Chem.MolFromSmiles("O"))
    AllChem.EmbedMolecule(m, randomSeed=42)
    return m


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


def _tv_lines(content):
    return [line for line in content.splitlines() if line.startswith("TV")]


def _route_line(content):
    for line in content.splitlines():
        if line.startswith("#"):
            return line
    raise AssertionError("no route line found")


class _PeriodicTestCase(unittest.TestCase):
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

    def _pbc_dialog(self, mol=None, padding=5.0):
        dlg = self._make_dialog(mol=mol if mol is not None else _make_water())
        dlg.structure_panel.padding_spin.setValue(padding)
        dlg.pbc_enable.setChecked(True)
        return dlg


class TestPbcOffByDefault(_PeriodicTestCase):
    def test_no_pbc_no_tv_lines(self):
        dlg = self._make_dialog(mol=_make_water())
        content = dlg.generate_input_content()
        self.assertNotIn("PBC", _route_line(content))
        self.assertEqual(_tv_lines(content), [])


class TestPbcMoleculeSource(_PeriodicTestCase):
    def test_keyword_and_translation_vectors(self):
        mol = _make_water()
        dlg = self._pbc_dialog(mol=mol, padding=5.0)
        content = dlg.generate_input_content()

        route = _route_line(content)
        self.assertEqual(route.split().count("PBC"), 1)

        tvs = _tv_lines(content)
        self.assertEqual(len(tvs), 3)
        conf = mol.GetConformer()
        positions = [
            (p.x, p.y, p.z)
            for p in (conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms()))
        ]
        for axis in range(3):
            extent = max(p[axis] for p in positions) - min(p[axis] for p in positions)
            expected = extent + 2 * 5.0
            values = [float(v) for v in tvs[axis].split()[1:]]
            for j, value in enumerate(values):
                self.assertAlmostEqual(value, expected if j == axis else 0.0, places=4)

    def test_coordinates_come_from_the_boxed_cell(self):
        mol = _make_water()
        dlg = self._pbc_dialog(mol=mol, padding=5.0)
        content = dlg.generate_input_content()
        lines = content.splitlines()
        tv_index = next(i for i, line in enumerate(lines) if line.startswith("TV"))
        atom_lines = [
            line
            for line in lines[:tv_index]
            if line.split() and line.split()[0] in ("O", "H")
        ]
        self.assertEqual(len(atom_lines), mol.GetNumAtoms())
        conf = mol.GetConformer()
        positions = [
            (p.x, p.y, p.z)
            for p in (conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms()))
        ]
        mins = [min(p[axis] for p in positions) for axis in range(3)]
        first = [float(v) for v in atom_lines[0].split()[1:]]
        for axis in range(3):
            self.assertAlmostEqual(
                first[axis], positions[0][axis] - mins[axis] + 5.0, places=4
            )

    def test_existing_pbc_keyword_not_duplicated(self):
        dlg = self._pbc_dialog()
        dlg.keywords_edit.setPlainText("#P B3LYP/6-31G(d) PBC Opt")
        content = dlg.generate_input_content()
        self.assertEqual(_route_line(content).split().count("PBC"), 1)
        self.assertEqual(len(_tv_lines(content)), 3)

    def test_bohr_units_scale_translation_vectors(self):
        mol = _make_water()
        dlg = self._pbc_dialog(mol=mol, padding=5.0)
        dlg.keywords_edit.setPlainText("#P B3LYP/6-31G(d) Units=Bohr")
        content = dlg.generate_input_content()
        tvs = _tv_lines(content)
        conf = mol.GetConformer()
        positions = [conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms())]
        extent_x = max(p.x for p in positions) - min(p.x for p in positions)
        expected_bohr = (extent_x + 10.0) / 0.529177210903
        self.assertAlmostEqual(float(tvs[0].split()[1]), expected_bohr, places=3)


class TestPbcInputLoadedAgain(_PeriodicTestCase):
    def test_own_periodic_output_is_read_with_its_cell(self):
        dlg = self._pbc_dialog(padding=4.0)
        dlg.structure_panel.repeat_spins[0].setValue(2)
        text = dlg.generate_input_content()
        other = self._pbc_dialog(padding=9.0)
        other.structure_panel.repeat_spins[1].setValue(3)
        other.restore_input_text(text)
        self.assertTrue(other.pbc_enable.isChecked())
        self.assertEqual(other.mol.GetNumAtoms(), 6)
        other.refresh_input_preview()
        again = other.preview_text.toPlainText()
        self.assertEqual(_tv_lines(again), _tv_lines(text))
        self.assertEqual(
            again.split("\n\n")[2].splitlines(), text.split("\n\n")[2].splitlines()
        )

    def test_a_molecular_file_ends_the_periodic_job(self):
        dlg = self._pbc_dialog()
        dlg.restore_input_text("# HF/STO-3G\n\nt\n\n0 1\nH 0 0 0\nH 0 0 1\n\n")
        dlg.refresh_input_preview()
        self.assertEqual(_tv_lines(dlg.preview_text.toPlainText()), [])


class TestPbcChargeOfLargeSupercell(_PeriodicTestCase):
    def test_charge_and_multiplicity_are_not_cut_off(self):
        mol = Chem.AddHs(Chem.MolFromSmiles("[NH4+].[CH3]"))
        AllChem.EmbedMolecule(mol, randomSeed=3)
        dlg = self._pbc_dialog(mol=mol)
        for spin, value in zip(dlg.structure_panel.repeat_spins, (3, 2, 2)):
            spin.setValue(value)
        dlg.structure_panel._commit_repeats()
        dlg.update_preview()
        self.assertEqual(dlg.charge_spin.value(), 12)
        self.assertEqual(dlg.mult_spin.value(), 13)
        self.assertIn("\n12 13\n", dlg.generate_input_content())


class TestPbcRecordedCellSource(_PeriodicTestCase):
    """A molecule carrying a moleditpy_cell record (written by the Cell
    Editor, an analyzer or the MD suite) supplies its own cell: the panel
    must not wrap it in a vacuum box."""

    def _recorded_water(self):
        mol = _make_water()
        record = {
            "lattice": [[7.0, 0.0, 0.0], [0.0, 8.0, 0.0], [0.0, 0.0, 9.0]],
            "origin": [0.0, 0.0, 0.0],
            "pbc": [True, True, True],
        }
        mol.SetProp("moleditpy_cell", json.dumps(record))
        return mol

    def test_panel_builds_the_recorded_cell_not_a_vacuum_box(self):
        dlg = self._pbc_dialog(mol=self._recorded_water())
        cell = dlg.structure_panel.build_cell()
        self.assertEqual(cell.source, "molecule_cell")
        self.assertEqual(cell.lengths, (7.0, 8.0, 9.0))
        self.assertEqual(len(cell.atoms), 3)

    def test_translation_vectors_match_the_record(self):
        dlg = self._pbc_dialog(mol=self._recorded_water())
        content = dlg.generate_input_content()
        self.assertEqual(_route_line(content).split().count("PBC"), 1)
        tvs = _tv_lines(content)
        self.assertEqual(len(tvs), 3)
        for axis, line in enumerate(tvs):
            values = [float(v) for v in line.split()[1:]]
            for j, value in enumerate(values):
                expected = (7.0, 8.0, 9.0)[axis] if j == axis else 0.0
                self.assertAlmostEqual(value, expected, places=4)


class TestPbcCifSource(_PeriodicTestCase):
    def test_cif_cell_becomes_translation_vectors(self):
        cif_path = os.path.join(self._tmpdir, "fe.cif")
        with open(cif_path, "w", encoding="utf-8") as fh:
            fh.write(_CUBIC_CIF)
        dlg = self._make_dialog(mol=_make_water())
        dlg.structure_panel.load_cif_path(cif_path)
        dlg.pbc_enable.setChecked(True)
        content = dlg.generate_input_content()

        tvs = _tv_lines(content)
        self.assertEqual(len(tvs), 3)
        for axis, line in enumerate(tvs):
            values = [float(v) for v in line.split()[1:]]
            for j, value in enumerate(values):
                self.assertAlmostEqual(value, 4.0 if j == axis else 0.0, places=4)
        fe_lines = [
            line for line in content.splitlines() if line.split()[:1] == ["Fe"]
        ]
        self.assertEqual(len(fe_lines), 2)  # (0,0,0) and (1/2,1/2,1/2)


class TestPbcCheckpointGeometry(_PeriodicTestCase):
    def test_geom_check_writes_keyword_but_no_vectors(self):
        dlg = self._pbc_dialog()
        dlg.keywords_edit.setPlainText("#P B3LYP/6-31G(d) Geom=Check Guess=Read")
        content = dlg.generate_input_content()
        self.assertEqual(_route_line(content).split().count("PBC"), 1)
        self.assertEqual(_tv_lines(content), [])
        dlg.update_preview()
        self.assertFalse(dlg.pbc_note.isHidden())
        self.assertIn("checkpoint", dlg.pbc_note.text())


class TestPbcMissingPanel(_PeriodicTestCase):
    def test_checkbox_disabled_and_generation_unaffected(self):
        with patch.object(main_dialog_mod, "StructurePanel", None):
            dlg = self._make_dialog(mol=_make_water())
        self.assertIsNone(dlg.structure_panel)
        self.assertFalse(dlg.pbc_enable.isEnabled())
        dlg.pbc_enable.setChecked(True)  # e.g. restored from settings
        content = dlg.generate_input_content()
        self.assertNotIn("Error", content)
        self.assertNotIn("PBC", _route_line(content))
        self.assertEqual(_tv_lines(content), [])


class TestPbcCheckpointCellBuild(_PeriodicTestCase):
    def test_geom_check_does_not_need_a_cell_source(self):
        dlg = self._make_dialog(mol=None)
        dlg.pbc_enable.setChecked(True)
        dlg.keywords_edit.setPlainText("#P B3LYP/6-31G(d) Geom=Check Guess=Read")
        content = dlg.generate_input_content()
        self.assertNotIn("Error", content)
        self.assertEqual(_route_line(content).split().count("PBC"), 1)
        self.assertEqual(_tv_lines(content), [])

    def test_geom_allcheck_writes_no_keyword(self):
        dlg = self._pbc_dialog()
        dlg.keywords_edit.setPlainText("#P B3LYP/6-31G(d) Geom=AllCheck Guess=Read")
        content = dlg.generate_input_content()
        self.assertNotIn("PBC", _route_line(content))
        self.assertEqual(_tv_lines(content), [])
        dlg.update_preview()
        self.assertFalse(dlg.pbc_note.isHidden())
        self.assertIn("neither the PBC keyword", dlg.pbc_note.text())


class TestPbcLink1(_PeriodicTestCase):
    def _link1_dialog(self, link1_route="#P B3LYP/6-31G(d)"):
        dlg = self._pbc_dialog()
        dlg.link1_enable.setChecked(True)
        dlg.link1_route_edit.setPlainText(link1_route)
        idx = dlg.link1_geom_src.findText("Copy coordinates")
        dlg.link1_geom_src.setCurrentIndex(idx)
        return dlg

    def test_copy_coordinates_link1_gets_cell_and_vectors(self):
        dlg = self._link1_dialog()
        content = dlg.generate_input_content()
        main_part, link1_part = content.split("--Link1--")
        self.assertEqual(len(_tv_lines(main_part)), 3)
        link1_route = _route_line(link1_part)
        self.assertEqual(link1_route.split().count("PBC"), 1)
        self.assertEqual(len(_tv_lines(link1_part)), 3)

    def test_link1_vectors_follow_the_link1_route_units(self):
        dlg = self._link1_dialog(link1_route="#P B3LYP/6-31G(d) Units=Bohr")
        content = dlg.generate_input_content()
        main_part, link1_part = content.split("--Link1--")
        main_tv = float(_tv_lines(main_part)[0].split()[1])
        link1_tv = float(_tv_lines(link1_part)[0].split()[1])
        self.assertAlmostEqual(link1_tv, main_tv / 0.529177210903, places=3)


class TestPbcPersistence(_PeriodicTestCase):
    def test_settings_round_trip(self):
        settings = {}
        dlg = self._make_dialog(mol=_make_water(), persistent_settings=settings)
        dlg.structure_panel.padding_spin.setValue(3.0)
        dlg.pbc_enable.setChecked(True)
        dlg.update_preview()
        self.assertTrue(settings["pbc_enabled"])
        self.assertEqual(settings["padding"], 3.0)

        dlg2 = self._make_dialog(mol=_make_water(), persistent_settings=settings)
        self.assertTrue(dlg2.pbc_enable.isChecked())
        self.assertAlmostEqual(dlg2.structure_panel.padding_spin.value(), 3.0)
        self.assertTrue(dlg2.structure_panel.isEnabled())


class _Plotter:
    def add_lines(self, *args, **kwargs):
        pass

    def add_point_labels(self, *args, **kwargs):
        pass

    def remove_actor(self, name):
        pass

    def render(self):
        pass


class _Host:
    """A context whose molecule the 3D previews replace, as in MoleditPy."""

    def __init__(self, molecule=None):
        self.current_molecule = molecule
        self.plotter = _Plotter()

    def get_main_window(self):
        return None


def _embedded(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    return mol


def _stretch(mol, by=0.5):
    """Lengthen the bond of atoms 0 and 1 in place; the new length."""
    from rdkit.Geometry import Point3D

    conf = mol.GetConformer()
    start, end = conf.GetAtomPosition(0), conf.GetAtomPosition(1)
    length = start.Distance(end)
    factor = (length + by) / length
    conf.SetAtomPosition(
        1,
        Point3D(
            start.x + factor * (end.x - start.x),
            start.y + factor * (end.y - start.y),
            start.z + factor * (end.z - start.z),
        ),
    )
    return length + by


def _bond_length(content):
    rows = [
        [float(v) for v in line.split()[1:]]
        for line in content.splitlines()
        if len(line.split()) == 4 and line.split()[0] in ("O", "N", "H")
    ]
    return sum((a - b) ** 2 for a, b in zip(rows[0], rows[1])) ** 0.5


class _HostTestCase(_PeriodicTestCase):
    def _hosted(self, host, **kwargs):
        dlg = self._make_dialog(
            mol=host.current_molecule,
            get_molecule=lambda: host.current_molecule,
            context=host,
            **kwargs,
        )
        dlg.show()
        self.addCleanup(dlg.deleteLater)
        self.addCleanup(dlg.hide)
        return dlg

    def _return_to(self, dlg):
        from PySide6.QtCore import QEvent
        from PySide6.QtWidgets import QApplication

        QApplication.sendEvent(dlg, QEvent(QEvent.Type.WindowActivate))

    def _cif(self, text):
        path = os.path.join(self._tmpdir, "crystal.cif")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(text)
        return path


class TestEditedMolecule(_HostTestCase):
    def test_the_preview_follows_an_edit_on_return(self):
        for periodic in (False, True):
            with self.subTest(periodic=periodic):
                host = _Host(_make_water())
                dlg = self._hosted(host)
                dlg.pbc_enable.setChecked(periodic)
                length = _stretch(host.current_molecule)
                self._return_to(dlg)
                self.assertAlmostEqual(
                    _bond_length(dlg.preview_text.toPlainText()), length, places=3
                )

    def test_saving_writes_the_edit(self):
        for periodic in (False, True):
            with self.subTest(periodic=periodic):
                host = _Host(_make_water())
                dlg = self._hosted(host)
                dlg.pbc_enable.setChecked(periodic)
                length = _stretch(host.current_molecule)
                path = os.path.join(self._tmpdir, "water.gjf")
                with patch.object(
                    main_dialog_mod.QFileDialog,
                    "getSaveFileName",
                    return_value=(path, ""),
                ):
                    dlg.save_file()
                with open(path, encoding="utf-8") as fh:
                    self.assertAlmostEqual(_bond_length(fh.read()), length, places=3)

    def test_returning_without_an_edit_leaves_the_project_unmodified(self):
        marks = []
        host = _Host(_make_water())
        dlg = self._hosted(host, mark_modified=lambda: marks.append(1))
        dlg.pbc_enable.setChecked(True)
        marks.clear()
        self._return_to(dlg)
        self.assertEqual(marks, [])

    def test_text_edited_by_hand_is_kept(self):
        host = _Host(_make_water())
        dlg = self._hosted(host, persistent_settings={})
        dlg.preview_text.setPlainText("my own input")
        _stretch(host.current_molecule)
        self._return_to(dlg)
        self.assertEqual(dlg.preview_text.toPlainText(), "my own input")


class TestPeriodicCharge(_HostTestCase):
    def test_a_supercell_shown_in_3d_has_the_charge_of_every_copy(self):
        dlg = self._hosted(_Host(_embedded("[NH4+]")))
        dlg.pbc_enable.setChecked(True)
        self.assertEqual(dlg.charge_spin.value(), 1)
        dlg.structure_panel.repeat_spins[0].setValue(2)
        dlg.update_preview()
        dlg.structure_panel.preview_in_3d()
        dlg.update_preview()
        self.assertEqual(dlg.charge_spin.value(), 2)

    def test_a_crystal_does_not_take_the_charge_of_the_molecule(self):
        dlg = self._hosted(_Host(_embedded("[NH4+]")))
        dlg.structure_panel.load_cif_path(self._cif(_CUBIC_CIF))
        dlg.pbc_enable.setChecked(True)
        self.assertEqual((dlg.charge_spin.value(), dlg.mult_spin.value()), (0, 1))
        self.assertIn("\n0 1\n", dlg.preview_text.toPlainText())

    def test_a_typed_charge_stays(self):
        dlg = self._hosted(_Host(_make_water()))
        dlg.pbc_enable.setChecked(True)
        dlg.charge_spin.setValue(2)
        dlg.structure_panel.padding_spin.setValue(7.0)
        self.assertEqual(dlg.charge_spin.value(), 2)


class TestCrystalInTheHost(_HostTestCase):
    def test_a_shown_crystal_is_taken_up_with_its_cell(self):
        host = _Host()
        first = self._hosted(host)
        first.structure_panel.load_cif_path(self._cif(_CUBIC_CIF))
        first.pbc_enable.setChecked(True)
        first.hide()
        second = self._hosted(host)
        second.pbc_enable.setChecked(True)
        cell = second.structure_panel.build_cell()
        self.assertEqual(cell.source, "molecule_cell")
        self.assertEqual(len(cell.atoms), 2)
        self.assertAlmostEqual(cell.lengths[0], 4.0, places=5)


class TestStructureWarnings(_HostTestCase):
    def _dialog(self, cif):
        dlg = self._hosted(_Host())
        dlg.structure_panel.load_cif_path(self._cif(cif))
        dlg.pbc_enable.setChecked(True)
        return dlg

    def test_an_incomplete_cif_is_reported(self):
        start = _CUBIC_CIF.index("loop_\n_symmetry")
        end = _CUBIC_CIF.index("loop_\n_atom_site")
        cif = (_CUBIC_CIF[:start] + _CUBIC_CIF[end:]).replace(
            "I m -3 m", "not a group"
        )
        dlg = self._dialog(cif)
        self.assertFalse(dlg.pbc_note.isHidden())
        self.assertIn("only the asymmetric unit", dlg.pbc_note.text())
        # Also in the next generator, which reads the crystal from the 3D view.
        dlg.hide()
        second = self._hosted(dlg.context)
        second.pbc_enable.setChecked(True)
        self.assertIn("only the asymmetric unit", second.pbc_note.text())

    def test_the_warning_goes_with_the_structure(self):
        dlg = self._dialog(_CUBIC_CIF.replace("Fe1 Fe", "D1 D"))
        self.assertIn("deuterium", dlg.pbc_note.text())
        dlg.structure_panel.load_cif_path(self._cif(_CUBIC_CIF))
        self.assertEqual(dlg.pbc_note.text(), "")

    def test_a_refused_file_is_explained_and_not_saved(self):
        dlg = self._dialog(_CUBIC_CIF.replace("z+1/2'", "q+1/2'"))
        self.assertIn("q+1/2", dlg.preview_text.toPlainText())
        self.assertIn("q+1/2", dlg.structure_panel.summary_label.text())
        with patch.object(main_dialog_mod.QMessageBox, "critical") as shown:
            with patch.object(main_dialog_mod.QFileDialog, "getSaveFileName") as asked:
                dlg.save_file()
        self.assertIn("q+1/2", shown.call_args.args[2])
        asked.assert_not_called()


class TestDetachedDialog(_HostTestCase):
    def test_it_keeps_its_molecule_and_draws_nothing_into_the_next_project(self):
        from PySide6.QtWidgets import QWidget

        host = _Host(_make_water())
        window = QWidget()
        self.addCleanup(window.deleteLater)
        dlg = self._hosted(host, parent=window)
        dlg.pbc_enable.setChecked(True)
        dlg.detach_project()
        window.current_mol = host.current_molecule = other = _embedded("N")
        dlg.structure_panel.padding_spin.setValue(7.0)
        self.assertIs(host.current_molecule, other)
        self.assertEqual(len(dlg.structure_panel.build_cell().atoms), 3)
