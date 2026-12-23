"""Tests for the Qt-free ONIOM core module."""

import importlib.util
import os

import pytest

_REPO_ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))
_MODULE_PATH = os.path.join(_REPO_ROOT, "gaussian_input_generator_pro", "oniom.py")
_spec = importlib.util.spec_from_file_location("_oniom_under_test", _MODULE_PATH)
oniom = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(oniom)


# Two fragments: water (atoms 0-2) and methane (atoms 3-7), plus a
# boundary case built from a single chain below.
BONDS = [(0, 1), (0, 2), (3, 4), (3, 5), (3, 6), (3, 7)]


def test_connected_group_selects_whole_molecule():
    adjacency = oniom.adjacency_from_bonds(8, BONDS)
    assert oniom.connected_group(adjacency, 1) == {0, 1, 2}
    assert oniom.connected_group(adjacency, 5) == {3, 4, 5, 6, 7}
    assert oniom.connected_group(adjacency, 99) == set()


def test_apply_click_molecule_mode_toggles_groups_like_move_group():
    adjacency = oniom.adjacency_from_bonds(8, BONDS)
    high = oniom.apply_click(set(), 0, "molecule", adjacency)
    assert high == {0, 1, 2}
    # A second molecule accumulates rather than replacing the first.
    high = oniom.apply_click(high, 4, "molecule", adjacency)
    assert high == {0, 1, 2, 3, 4, 5, 6, 7}
    # Clicking a fully selected molecule removes it again.
    high = oniom.apply_click(high, 1, "molecule", adjacency)
    assert high == {3, 4, 5, 6, 7}
    # A partly selected molecule is completed, not removed.
    assert oniom.apply_click({0}, 2, "molecule", adjacency) == {0, 1, 2}


def test_apply_click_atom_mode_toggles_single_atoms():
    adjacency = oniom.adjacency_from_bonds(8, BONDS)
    high = oniom.apply_click(set(), 3, "atom", adjacency)
    assert high == {3}
    high = oniom.apply_click(high, 4, "atom", adjacency)
    assert high == {3, 4}
    high = oniom.apply_click(high, 3, "atom", adjacency)
    assert high == {4}
    assert oniom.apply_click({4}, 99, "atom", adjacency) == {4}


def test_boundary_bonds_and_link_specs():
    bonds = [(0, 1), (1, 2), (2, 3), (3, 4)]
    high = {3, 4}
    assert oniom.boundary_bonds(bonds, high) == [(2, 3)]
    links, conflicts = oniom.link_specs(bonds, high)
    # The Low atom 2 (0-based) carries an H link bonded to atom 4
    # (1-based) in the model system.
    assert links == {2: 4}
    assert conflicts == []


def test_link_specs_reports_conflicts():
    bonds = [(0, 1), (0, 2), (0, 3)]
    links, conflicts = oniom.link_specs(bonds, {1, 2})
    assert links == {}
    assert conflicts == [0]


def test_build_oniom_route_replaces_method_token():
    route = "#P B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ Opt Freq"
    assert oniom.build_oniom_route(route, "UFF") == (
        "#P ONIOM(B3LYP/6-31G(d):UFF) EmpiricalDispersion=GD3BJ Opt Freq"
    )
    assert oniom.build_oniom_route("# HF/STO-3G SP", "PM6") == (
        "# ONIOM(HF/STO-3G:PM6) SP"
    )
    assert oniom.build_oniom_route("#P Opt Freq", "UFF") is None
    assert oniom.build_oniom_route("#P ONIOM(HF/6-31G(d):UFF) Opt", "UFF") is None


def test_parse_oniom_route_handles_basis_parentheses():
    assert oniom.parse_oniom_route("# ONIOM(B3LYP/6-31G(d,p):UFF) Opt") == (
        "B3LYP/6-31G(d,p)",
        None,
        "UFF",
    )
    assert oniom.parse_oniom_route("# ONIOM(HF/6-31G(d):PM6:UFF)") == (
        "HF/6-31G(d)",
        "PM6",
        "UFF",
    )
    assert oniom.parse_oniom_route("# B3LYP/6-31G(d) Opt") is None


def test_charge_mult_line_three_pairs():
    assert oniom.format_charge_mult_line((0, 1), (-1, 2)) == "0 1 -1 2 -1 2"
    assert oniom.format_charge_mult_line((0, 1), (0, 1), (1, 1)) == ("0 1 0 1 1 1")
    assert oniom.parse_charge_mult_pairs("0 1 0 1 0 1") == [
        (0, 1),
        (0, 1),
        (0, 1),
    ]
    assert oniom.parse_charge_mult_pairs("0 1 2") is None


def test_parse_coord_suffix_round_trip():
    base, layer, link = oniom.parse_coord_suffix(
        "C     0.000000    0.000000    0.000000 L H 4"
    )
    assert layer == "L"
    assert link == ("H", 4)
    assert base.startswith("C")
    base, layer, link = oniom.parse_coord_suffix(
        "H     0.000000    0.000000    1.100000 H"
    )
    assert (layer, link) == ("H", None)
    # A plain coordinate line has no suffix.
    base, layer, link = oniom.parse_coord_suffix(
        "H     0.000000    0.000000    1.100000"
    )
    assert layer is None


def test_parse_coord_suffix_with_freeze_code_and_atom_type():
    _base, layer, link = oniom.parse_coord_suffix(
        "C-CA--0.25   0   -3.331033   -1.841116   -0.779093 L H-HA-0.1  3"
    )
    assert layer == "L"
    assert link == ("H-HA-0.1", 3)


def test_decorate_coord_lines_defaults_to_low():
    lines = ["C 0.0 0.0 0.0", "H 0.0 0.0 1.1", "H 0.0 1.0 0.0"]
    decorated = oniom.decorate_coord_lines(lines, {0: "H", 1: "H"}, {2: 1})
    assert decorated == [
        "C 0.0 0.0 0.0 H",
        "H 0.0 0.0 1.1 H",
        "H 0.0 1.0 0.0 L H 1",
    ]


def test_generated_block_matches_gaussian_manual_example_shape():
    # Mirrors the two-layer example in the Gaussian ONIOM
    # documentation: three charge pairs, layer letters, and a link
    # atom on the Low atom next to the High layer.
    bonds = [(0, 1), (1, 2)]
    high = {2}
    links, conflicts = oniom.link_specs(bonds, high)
    assert conflicts == []
    lines = oniom.decorate_coord_lines(
        ["C 0.0 0.0 0.0", "C 1.5 0.0 0.0", "H 2.1 0.0 0.0"],
        {i: ("H" if i in high else "L") for i in range(3)},
        links,
    )
    assert lines[1].endswith("L H 3")
    assert lines[2].endswith("H")
    assert oniom.format_charge_mult_line((0, 1), (0, 1)) == "0 1 0 1 0 1"


def _load_input_loading():
    path = os.path.join(_REPO_ROOT, "gaussian_input_generator_pro", "input_loading.py")
    spec = importlib.util.spec_from_file_location("_input_loading_under_test", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


ONIOM_GJF = """%chk=oniom.chk
#P ONIOM(B3LYP/6-31G(d):UFF) Opt

2-layer ONIOM job

0 1 -1 2 -1 2
C     0.000000     0.000000     0.000000 L
C     1.500000     0.000000     0.000000 L H 3
H     2.100000     0.000000     0.000000 H

"""


def test_parse_input_recovers_oniom_settings():
    loader = _load_input_loading()
    settings, rows, notes = loader.parse_input(ONIOM_GJF, "gaussian")
    assert settings["charge"] == 0
    assert settings["mult"] == 1
    assert settings["oniom_enabled"] is True
    assert settings["oniom_low"] == "UFF"
    assert settings["oniom_model_charge"] == -1
    assert settings["oniom_model_mult"] == 2
    assert settings["oniom_high_atoms"] == [2]
    assert len(rows) == 3
    assert any("ONIOM" in note for note in notes)


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))


def test_apply_layer_click_moves_atoms_between_layers():
    adjacency = oniom.adjacency_from_bonds(8, BONDS)
    high, medium = oniom.apply_layer_click(set(), set(), 0, "molecule", adjacency, "H")
    assert (high, medium) == ({0, 1, 2}, set())
    high, medium = oniom.apply_layer_click(high, medium, 4, "molecule", adjacency, "M")
    assert (high, medium) == ({0, 1, 2}, {3, 4, 5, 6, 7})
    # Picking a High atom into Medium moves it; it is never in both.
    high, medium = oniom.apply_layer_click(high, medium, 2, "atom", adjacency, "M")
    assert (high, medium) == ({0, 1}, {2, 3, 4, 5, 6, 7})
    # Picking atoms already in the target layer returns them to Low.
    high, medium = oniom.apply_layer_click(high, medium, 2, "atom", adjacency, "M")
    assert (high, medium) == ({0, 1}, {3, 4, 5, 6, 7})


def test_layered_link_specs_puts_links_on_the_lower_layer():
    bonds = [(0, 1), (1, 2), (2, 3)]
    layers = {0: "H", 1: "M", 2: "L", 3: "L"}
    links, conflicts = oniom.layered_link_specs(bonds, layers)
    # M atom 1 links to H atom 0; L atom 2 links to M atom 1 (1-based).
    assert links == {1: 1, 2: 2}
    assert conflicts == []
    # Two-layer behaviour matches link_specs.
    two = {0: "H"}
    assert oniom.layered_link_specs(bonds, two) == oniom.link_specs(bonds, {0})


def test_layered_link_specs_reports_two_upward_bonds():
    # Low atom 2 is bonded to both the High atom 0 and the Medium atom 1.
    bonds = [(0, 2), (1, 2)]
    links, conflicts = oniom.layered_link_specs(bonds, {0: "H", 1: "M"})
    assert links == {}
    assert conflicts == [2]


def test_three_layer_charge_line_has_six_pairs():
    assert oniom.format_charge_mult_line_3((0, 1), (-1, 2), (1, 2)) == (
        "0 1 -1 2 -1 2 1 2 1 2 1 2"
    )


def test_split_oniom_route_restores_high_method_and_options():
    assert oniom.split_oniom_route(
        "#P ONIOM(B3LYP/6-31G(d):PM6:UFF)=EmbedCharge Opt"
    ) == (
        "#P B3LYP/6-31G(d) Opt",
        "EmbedCharge",
    )
    assert oniom.split_oniom_route("#P ONIOM(HF/3-21G:UFF) Opt") == (
        "#P HF/3-21G Opt",
        "",
    )
    assert oniom.split_oniom_route("#P B3LYP/6-31G(d)") == ("#P B3LYP/6-31G(d)", "")
    route = oniom.build_oniom_route(
        "#P B3LYP/6-31G(d) Opt", "UFF", "PM6", "EmbedCharge"
    )
    assert route == "#P ONIOM(B3LYP/6-31G(d):PM6:UFF)=EmbedCharge Opt"
    assert oniom.split_oniom_route(route) == ("#P B3LYP/6-31G(d) Opt", "EmbedCharge")


def test_assign_atoms_to_layer_only_adds_and_moves():
    high, medium = oniom.assign_atoms_to_layer({0, 1}, {2}, {1, 2, 3}, "H")
    assert (high, medium) == ({0, 1, 2, 3}, set())
    high, medium = oniom.assign_atoms_to_layer({0, 1}, {2}, {1, 4}, "M")
    assert (high, medium) == ({0}, {1, 2, 4})


def test_methods_with_parentheses_become_the_high_layer():
    for method in ("CCSD(T)/cc-pVTZ", "CASSCF(4,4)/6-31G(d)", "MP2(Full)/6-31G(d)"):
        assert oniom.build_oniom_route(f"# Opt {method}", "UFF") == (
            f"# Opt ONIOM({method}:UFF)"
        )
    route = "# TDA Integral(UltraFine) NewKeyword B3LYP/6-31G(d)"
    assert "ONIOM(B3LYP/6-31G(d):UFF)" in oniom.build_oniom_route(route, "UFF")


def test_charge_pairs_default_as_gaussian_documents():
    p = [(0, 1), (1, 2), (2, 1), (3, 2)]
    expand = oniom.expand_charge_mult_pairs
    assert expand(p[:1], False) == (p[0], p[0], p[0], True)
    assert expand(p[:2], False) == (p[0], p[1], p[1], True)
    assert expand(p[:3], False)[3] is False
    assert expand(p[:3], True) == (p[0], p[1], p[1], False)
    assert expand([p[0], p[1], p[1], p[3], p[3], p[3]], True) == (
        p[0],
        p[1],
        p[3],
        True,
    )
