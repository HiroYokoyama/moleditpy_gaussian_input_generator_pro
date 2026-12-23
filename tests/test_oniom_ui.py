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

    def open_layers(self, dialog):
        layer_dialog = dialog.open_oniom_layer_dialog()
        self.addCleanup(layer_dialog.close)
        return layer_dialog

    def test_layer_dialog_picker_eventfilter_is_used(self):
        # QDialog must not shadow the mixin's eventFilter, or 3D clicks
        # never reach on_atom_picked.
        oniom_dialog_mod = importlib.import_module(
            f"{main_dialog_mod.__package__}.oniom_dialog"
        )
        mixins_mod = importlib.import_module(f"{main_dialog_mod.__package__}.mixins")
        assert (
            oniom_dialog_mod.OniomLayerDialog.eventFilter
            is mixins_mod.Dialog3DPickingMixin.eventFilter
        )

    def test_picking_molecule_and_atom_modes(self):
        mol = _make_two_fragments()
        dialog = self.make_dialog(mol=mol)
        dialog.oniom_enable.setChecked(True)
        layers = self.open_layers(dialog)
        adjacency = oniom_mod.adjacency_from_mol(mol)
        ethane = oniom_mod.connected_group(adjacency, 0)
        water = oniom_mod.connected_group(adjacency, 2)
        layers.on_atom_picked(0)
        assert dialog.oniom_high == ethane
        layers.on_atom_picked(2)
        assert dialog.oniom_high == ethane | water
        layers.on_atom_picked(1)
        assert dialog.oniom_high == water
        layers.mode_combo.setCurrentIndex(1)
        layers.on_atom_picked(0)
        assert dialog.oniom_high == water | {0}
        layers.on_atom_picked(0)
        assert dialog.oniom_high == water
        assert "High layer" in layers.status_label.text()

    def test_empty_click_keeps_layer(self):
        dialog = self.make_dialog(mol=_make_two_fragments())
        dialog.oniom_enable.setChecked(True)
        dialog.oniom_high = {0, 1}
        self.open_layers(dialog).clear_selection()
        assert dialog.oniom_high == {0, 1}

    def test_disabling_oniom_closes_layer_dialog(self):
        dialog = self.make_dialog(mol=_make_two_fragments())
        dialog.oniom_enable.setChecked(True)
        layers = self.open_layers(dialog)
        assert layers.isVisible()
        dialog.oniom_enable.setChecked(False)
        assert not layers.isVisible()

    def test_color_and_reset_use_batch_api(self):
        from unittest.mock import MagicMock

        mol = _make_two_fragments()
        context = MagicMock()
        dialog = self.make_dialog(mol=mol, context=context)
        dialog.oniom_enable.setChecked(True)
        dialog.oniom_high = {0}
        dialog.oniom_color_layers()
        colors = context.set_atom_colors.call_args[0][0]
        assert colors[0] == dialog.LAYER_COLORS["H"]
        assert colors[1] == dialog.LAYER_COLORS["L"]
        assert len(colors) == mol.GetNumAtoms()
        # Colors follow later picks until Reset.
        self.open_layers(dialog).on_atom_picked(1)
        assert context.set_atom_colors.call_args[0][0][1] == dialog.LAYER_COLORS["H"]
        dialog.oniom_reset_colors()
        reset = context.set_atom_colors.call_args[0][0]
        assert set(reset) == set(range(mol.GetNumAtoms()))
        assert all(value is None for value in reset.values())
        calls = context.set_atom_colors.call_count
        dialog.oniom_high = {0, 1, 2}
        dialog._refresh_oniom_display()
        assert context.set_atom_colors.call_count == calls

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
        layers = self.open_layers(dialog)
        layers.mode_combo.setCurrentIndex(1)
        layers.on_atom_picked(0)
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
        assert "High layer (model system, QM): 1 atoms" in dialog.oniom_status.text()

    def _three_layer_dialog(self):
        mol = Chem.AddHs(Chem.MolFromSmiles("CCCO"))
        AllChem.EmbedMolecule(mol, randomSeed=7)
        dialog = self.make_dialog(mol=mol)
        dialog.keywords_edit.setPlainText("#P B3LYP/6-31G(d) Opt")
        dialog.oniom_enable.setChecked(True)
        dialog.oniom_medium_edit.setText("PM6")
        layers = self.open_layers(dialog)
        layers.mode_combo.setCurrentIndex(1)
        layers.on_atom_picked(3)  # O -> High
        layers.target_combo.setCurrentIndex(1)
        layers.on_atom_picked(2)  # C3 -> Medium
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
        layers = dialog.oniom_layer_dialog
        dialog.oniom_medium_edit.setText("")
        assert layers.target_combo.currentIndex() == 0
        assert not layers.target_combo.isVisibleTo(layers)
        assert layers.target_layer() == "H"

    def test_three_layer_round_trip_through_loader(self):
        dialog = self._three_layer_dialog()
        dialog.oniom_options_edit.setText("EmbedCharge")
        dialog.oniom_int_charge_spin.setValue(-1)
        dialog.oniom_int_mult_spin.setValue(2)
        content = dialog.generate_input_content()
        loader = importlib.import_module(f"{main_dialog_mod.__package__}.input_loading")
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

    def _fake_view(self, positions):
        """A host 3D view stand-in whose display projection is (x, y)."""
        from unittest.mock import MagicMock

        main_window = MagicMock()
        v3d = main_window.view_3d_manager
        v3d.atom_positions_3d = positions
        renderer = v3d.plotter.renderer
        state = {}
        renderer.SetWorldPoint.side_effect = lambda x, y, z, w: state.update(p=(x, y))
        renderer.GetDisplayPoint.side_effect = lambda: (*state["p"], 0.0)
        return main_window

    def test_atoms_in_box(self):
        oniom_dialog_mod = importlib.import_module(
            f"{main_dialog_mod.__package__}.oniom_dialog"
        )
        positions = [(0, 0, 0), (50, 50, 0), (200, 10, 0)]
        project = lambda p: (p[0], p[1])  # noqa: E731
        assert oniom_dialog_mod.atoms_in_box(
            positions, project, (-10, -10, 60, 60)
        ) == [0, 1]
        assert oniom_dialog_mod.atoms_in_box(
            positions, project, (60, 60, -10, -10)
        ) == [0, 1]
        # A tiny drag is a click, not a box.
        assert oniom_dialog_mod.atoms_in_box(positions, project, (0, 0, 5, 5)) is None

    def test_box_selection_adds_to_target_layer(self):
        import types

        mol = Chem.AddHs(Chem.MolFromSmiles("CC.O"))
        AllChem.EmbedMolecule(mol, randomSeed=5)
        n = mol.GetNumAtoms()
        # Put atom 0 inside the box and everything else far away.
        positions = [(10, 10, 0)] + [(500 + i, 500, 0) for i in range(1, n)]
        main_window = self._fake_view(positions)
        dialog = self.make_dialog(mol=mol)
        dialog.main_window = main_window
        dialog.oniom_enable.setChecked(True)
        layers = self.open_layers(dialog)
        layers.mode_combo.setCurrentIndex(1)  # Atom mode: just atom 0
        box = types.SimpleNamespace(viewport=(0, 0, 40, 40))
        layers.on_rectangle_picked(box)
        assert dialog.oniom_high == {0}
        # Box selection only adds: boxing again keeps atom 0.
        layers.on_rectangle_picked(box)
        assert dialog.oniom_high == {0}
        # Molecule mode grows to the whole connected molecule.
        layers.mode_combo.setCurrentIndex(0)
        layers.on_rectangle_picked(box)
        adjacency = oniom_mod.adjacency_from_mol(mol)
        assert dialog.oniom_high == oniom_mod.connected_group(adjacency, 0)
        # Into Medium: moved out of High.
        dialog.oniom_medium_edit.setText("PM6")
        layers.target_combo.setCurrentIndex(1)
        layers.mode_combo.setCurrentIndex(1)
        layers.on_rectangle_picked(box)
        assert 0 in dialog.oniom_medium and 0 not in dialog.oniom_high
        # A tiny drag changes nothing.
        before = (set(dialog.oniom_high), set(dialog.oniom_medium))
        layers.on_rectangle_picked(types.SimpleNamespace(viewport=(0, 0, 3, 3)))
        assert (dialog.oniom_high, dialog.oniom_medium) == before

    def test_box_mode_swaps_picker_and_restores_style(self):
        mol = _make_two_fragments()
        main_window = self._fake_view([(0, 0, 0)] * mol.GetNumAtoms())
        dialog = self.make_dialog(mol=mol)
        dialog.main_window = main_window
        dialog.oniom_enable.setChecked(True)
        layers = self.open_layers(dialog)
        plotter = main_window.view_3d_manager.plotter
        interactor = plotter.interactor
        assert layers.picking_enabled
        original_style = interactor.GetInteractorStyle.return_value
        layers.box_btn.setChecked(True)
        interactor.removeEventFilter.assert_called_with(layers)
        plotter.enable_rectangle_picking.assert_called_once()
        assert layers.box_btn.text() == "Box Selection: ON"
        # Closing the dialog leaves box mode and restores the host's style.
        layers.close()
        assert not layers.box_btn.isChecked()
        plotter.disable_picking.assert_called()
        assert plotter.iren.style is original_style

    def test_layers_are_refused_after_the_atoms_changed(self):
        mol = _make_two_fragments()
        state = {}
        dialog = self.make_dialog(mol=mol, persistent_settings=state)
        dialog.oniom_enable.setChecked(True)
        dialog.oniom_apply_pick(0, "molecule", "H")
        before = dialog.generate_input_content()
        assert not before.startswith("# Error")
        edited = Chem.RWMol(mol)
        edited.RemoveAtom(3)
        dialog.mol = edited.GetMol()
        dialog.update_preview()
        assert "atoms changed" in dialog.preview_text.toPlainText()
        assert "atoms changed" in dialog.oniom_status.text()
        # Also in a project opened again, and the undone edit is accepted.
        again = self.make_dialog(mol=edited.GetMol(), persistent_settings=dict(state))
        assert "atoms changed" in again.preview_text.toPlainText()
        dialog.mol = mol
        dialog.update_preview()
        assert dialog.generate_input_content() == before
        assert "atoms changed" not in dialog.oniom_status.text()
        # A pick on the changed molecule starts from no layers.
        dialog.mol = edited.GetMol()
        dialog.oniom_apply_pick(1, "atom", "H")
        assert dialog.oniom_high == {1}
        assert not dialog.generate_input_content().startswith("# Error")

    def test_copied_coordinates_of_a_plain_second_job_have_no_layers(self):
        dialog = self.make_dialog(mol=_make_two_fragments())
        dialog.oniom_enable.setChecked(True)
        dialog.oniom_apply_pick(0, "molecule", "H")
        dialog.link1_enable.setChecked(True)
        dialog.link1_route_edit.setPlainText("# HF/STO-3G")
        dialog.link1_geom_src.setCurrentText("Copy coordinates")
        first, second = dialog.generate_input_content().split("--Link1--")
        assert " H\n" in first and " L\n" in first
        rows = [line.split() for line in second.splitlines() if "." in line]
        atoms = [row for row in rows if row[0] in ("C", "H", "O")]
        assert len(atoms) == 11 and all(len(row) == 4 for row in atoms)
