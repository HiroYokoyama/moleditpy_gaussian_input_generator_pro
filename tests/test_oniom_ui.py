"""Real-widget checks for the ONIOM panel in the main dialog."""

import importlib

# Importing the extended dialog tests first restores the genuine
# PySide6/RDKit modules that sibling test files replace with mocks.
from .test_main_dialog_extended import (
    AllChem,
    Chem,
    _RealDialogTestCase,
    main_dialog_mod,
)

oniom_mod = importlib.import_module(f"{main_dialog_mod.__package__}.oniom")


def _make_two_fragments():
    mol = Chem.AddHs(Chem.MolFromSmiles("CC.O"))
    AllChem.EmbedMolecule(mol, randomSeed=5)
    return mol


class TestOniomPanel(_RealDialogTestCase):
    def make_dialog(self, **kwargs):
        dialog = self._make_dialog(**kwargs)
        self.addCleanup(dialog.deleteLater)
        return dialog

    def test_picking_mixin_eventfilter_is_used(self):
        # QDialog must not shadow the mixin's eventFilter, or 3D clicks
        # never reach on_atom_picked.
        cls = type(self.make_dialog(mol=_make_two_fragments()))
        assert cls.eventFilter is main_dialog_mod.Dialog3DPickingMixin.eventFilter

    def test_picking_molecule_and_atom_modes(self):
        mol = _make_two_fragments()
        dialog = self.make_dialog(mol=mol)
        dialog.oniom_enable.setChecked(True)
        dialog.oniom_pick_btn.setChecked(True)
        adjacency = oniom_mod.adjacency_from_mol(mol)
        ethane = oniom_mod.connected_group(adjacency, 0)
        water = oniom_mod.connected_group(adjacency, 2)
        dialog.on_atom_picked(0)
        assert dialog.oniom_high == ethane
        dialog.on_atom_picked(2)
        assert dialog.oniom_high == ethane | water
        dialog.on_atom_picked(1)
        assert dialog.oniom_high == water
        dialog.oniom_mode_combo.setCurrentIndex(1)
        dialog.on_atom_picked(0)
        assert dialog.oniom_high == water | {0}
        dialog.on_atom_picked(0)
        assert dialog.oniom_high == water

    def test_empty_click_keeps_layer(self):
        dialog = self.make_dialog(mol=_make_two_fragments())
        dialog.oniom_enable.setChecked(True)
        dialog.oniom_high = {0, 1}
        dialog.clear_selection()
        assert dialog.oniom_high == {0, 1}

    def test_disabling_oniom_stops_picking(self):
        dialog = self.make_dialog(mol=_make_two_fragments())
        dialog.oniom_enable.setChecked(True)
        dialog.oniom_pick_btn.setChecked(True)
        dialog.oniom_enable.setChecked(False)
        assert not dialog.oniom_pick_btn.isChecked()

    def test_enable_seeds_model_charge_mult(self):
        dialog = self.make_dialog(mol=_make_two_fragments())
        dialog.charge_spin.setValue(-1)
        dialog.mult_spin.setValue(2)
        dialog.oniom_enable.setChecked(True)
        assert dialog.oniom_model_charge_spin.value() == -1
        assert dialog.oniom_model_mult_spin.value() == 2

    def test_generated_input_has_layers_and_links(self):
        mol = _make_two_fragments()
        dialog = self.make_dialog(mol=mol)
        dialog.keywords_edit.setPlainText("#P B3LYP/6-31G(d) Opt Freq")
        dialog.oniom_enable.setChecked(True)
        dialog.oniom_pick_btn.setChecked(True)
        dialog.oniom_mode_combo.setCurrentIndex(1)
        dialog.on_atom_picked(0)
        content = dialog.generate_input_content()
        assert "ONIOM(B3LYP/6-31G(d):UFF)" in content
        coord_lines = [
            line
            for line in content.splitlines()
            if line.rstrip().endswith(" 1")
            or " L" in line
            or line.rstrip().endswith(" H")
        ]
        # Atom 0 is High; its Low neighbours carry an H link to atom 1.
        assert any(line.split()[-3:] == ["L", "H", "1"] for line in coord_lines)
        assert "High layer: 1 atoms" in dialog.oniom_status.text()

    def _three_layer_dialog(self):
        mol = Chem.AddHs(Chem.MolFromSmiles("CCCO"))
        AllChem.EmbedMolecule(mol, randomSeed=7)
        dialog = self.make_dialog(mol=mol)
        dialog.keywords_edit.setPlainText("#P B3LYP/6-31G(d) Opt")
        dialog.oniom_enable.setChecked(True)
        dialog.oniom_medium_edit.setText("PM6")
        dialog.oniom_pick_btn.setChecked(True)
        dialog.oniom_mode_combo.setCurrentIndex(1)
        dialog.on_atom_picked(3)  # O -> High
        dialog.oniom_target_combo.setCurrentIndex(1)
        dialog.on_atom_picked(2)  # C3 -> Medium
        return dialog

    def test_three_layer_input(self):
        dialog = self._three_layer_dialog()
        assert dialog.oniom_high == {3}
        assert dialog.oniom_medium == {2}
        dialog.oniom_int_charge_spin.setValue(0)
        content = dialog.generate_input_content()
        assert "#P ONIOM(B3LYP/6-31G(d):PM6:UFF) Opt" in content
        assert "\n0 1 0 1 0 1 0 1 0 1 0 1\n" in content
        coords = content.split("0 1 0 1 0 1 0 1 0 1 0 1\n", 1)[1].splitlines()
        # C2 (Low) links to the Medium C3 (atom 3, 1-based); C3 (Medium)
        # links to the High O (atom 4).
        assert coords[1].split()[-3:] == ["L", "H", "3"]
        assert coords[2].split()[-3:] == ["M", "H", "4"]
        assert coords[3].split()[-1] == "H"
        assert "Medium layer: 1 atoms" in dialog.oniom_status.text()

    def test_medium_spec_without_atoms_is_an_error(self):
        dialog = self.make_dialog(mol=_make_two_fragments())
        dialog.oniom_enable.setChecked(True)
        dialog.oniom_medium_edit.setText("PM6")
        dialog.oniom_high = {0}
        content = dialog.generate_input_content()
        assert content.startswith("# Error") and "Medium" in content

    def test_target_hidden_and_reset_for_two_layers(self):
        dialog = self._three_layer_dialog()
        dialog.oniom_medium_edit.setText("")
        assert dialog.oniom_target_combo.currentIndex() == 0
        assert not dialog.oniom_target_combo.isVisibleTo(dialog)

    def test_three_layer_round_trip_through_loader(self):
        dialog = self._three_layer_dialog()
        dialog.oniom_options_edit.setText("EmbedCharge")
        dialog.oniom_int_charge_spin.setValue(-1)
        dialog.oniom_int_mult_spin.setValue(2)
        content = dialog.generate_input_content()
        loader = importlib.import_module(
            f"{main_dialog_mod.__package__}.input_loading"
        )
        settings, _rows, _notes = loader.parse_input(content, "gaussian")
        assert settings["route"].startswith("#P B3LYP/6-31G(d) Opt")
        assert settings["oniom_options"] == "EmbedCharge"
        assert settings["oniom_medium"] == "PM6"
        assert settings["oniom_high_atoms"] == [3]
        assert settings["oniom_medium_atoms"] == [2]
        assert (settings["oniom_int_charge"], settings["oniom_int_mult"]) == (-1, 2)
        # Reapplying the settings regenerates the same input.
        fresh = self.make_dialog(mol=dialog.mol)
        fresh.keywords_edit.setPlainText(settings["route"])
        fresh.oniom_enable.setChecked(True)
        fresh.oniom_medium_edit.setText(settings["oniom_medium"])
        fresh.oniom_options_edit.setText(settings["oniom_options"])
        fresh.oniom_high = set(settings["oniom_high_atoms"])
        fresh.oniom_medium = set(settings["oniom_medium_atoms"])
        fresh.oniom_int_charge_spin.setValue(settings["oniom_int_charge"])
        fresh.oniom_int_mult_spin.setValue(settings["oniom_int_mult"])
        fresh.oniom_model_charge_spin.setValue(settings["oniom_model_charge"])
        fresh.oniom_model_mult_spin.setValue(settings["oniom_model_mult"])
        assert fresh.generate_input_content() == content
