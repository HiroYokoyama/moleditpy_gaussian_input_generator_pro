"""Input recovery uses no GUI or chemistry imports."""

import importlib.util
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location(
    "input_loading_parser",
    Path(__file__).parents[1] / "gaussian_input_generator_pro" / "input_loading.py",
)
loader = importlib.util.module_from_spec(spec)
spec.loader.exec_module(loader)

ORCA = """# water
%pal nprocs 16 end
%maxcore 3456
! PBE0 def2-TZVP Opt
%scf
  MaxIter 777
end
* xyz -1 2
O 0 0 0
H 0 0 1D0
*
%plots
  dim1 100
end
"""
GAUSSIAN = """%nprocshared=12
%mem=2048MB
%oldchk=previous.chk
%chk=custom.chk
#p PBE0/def2TZVP Opt
 SCF=(XQC,MaxCycle=777)

water
title line two

-1 2
O 0 0 0
H 0 0 1D0

additional input

"""


def test_orca_resources_keywords_and_pre_post_blocks():
    settings, rows, notes = loader.parse_input(ORCA, "orca")
    assert settings["nproc"] == 16
    assert settings["maxcore"] == 3456
    assert settings["charge"] == -1 and settings["mult"] == 2
    assert "MaxIter 777" in settings["adv"]
    assert "%plots" in settings["adv_post"]
    assert len(rows) == 2 and rows[-1][-1] == 1
    assert not notes


def test_gaussian_resources_multiline_route_and_tail():
    settings, rows, notes = loader.parse_input(GAUSSIAN, "gaussian")
    assert settings["nproc"] == 12
    assert settings["mem_val"] == 2048 and settings["mem_unit"] == "MB"
    assert settings["chk"] == "custom.chk"
    assert settings["oldchk"] == "previous.chk"
    assert "MaxCycle=777" in settings["route"]
    assert settings["tail"] == "additional input"
    assert settings["charge"] == -1 and settings["mult"] == 2
    assert len(rows) == 2 and not notes


def test_extra_jobs_are_not_mistaken_for_first_geometry():
    _, rows, notes = loader.parse_input(
        ORCA + "$new_job\n! Freq\n* xyzfile 0 1 next.xyz\n", "orca"
    )
    assert len(rows) == 2
    assert any("Additional jobs" in note for note in notes)


def test_external_xyz_uses_input_directory(tmp_path):
    (tmp_path / "coords file.xyz").write_text("2\nwater\nO 0 0 0\nH 0 0 1\n")
    text = '! HF\n* xyzfile 0 1 "coords file.xyz"\n'
    _, rows, notes = loader.parse_input(text, "orca", str(tmp_path / "input.inp"))
    assert len(rows) == 2 and not notes


def test_missing_external_xyz_is_reported_without_losing_conditions(tmp_path):
    settings, rows, notes = loader.parse_input(
        "! HF\n* xyzfile 0 1 absent.xyz\n", "orca", str(tmp_path / "job.inp")
    )
    assert settings["route"] == "! HF"
    assert not rows and notes


def test_internal_geometry_is_not_guessed_from_old_molecule():
    _, rows, notes = loader.parse_input(
        "! HF\n* gzmt 0 1\nO\nH 1 unresolved\n*\n", "orca"
    )
    assert not rows and notes


def test_internal_coordinates_and_gaussian_variables():
    rows = loader.internal_rows(["O", "H 1 R", "H 1 R 2 A"], "R=0.96\nA=104.5")
    assert len(rows) == 3
    assert rows[1][-1] == pytest.approx(0.96)
    assert sum(value * value for value in rows[2][1:]) == pytest.approx(0.96**2)
    text = "# HF/3-21G\n\nwater\n\n0 1\nO\nH 1 R\nH 1 R 2 A\n\nR=0.96\nA=104.5\n\n"
    settings, rows, notes = loader.parse_input(text, "gaussian")
    assert len(rows) == 3 and not notes
    assert settings["coord_format"] == "Z-Matrix (variables)"


def test_orca_internal_fixed_columns():
    text = "! HF\n* int 0 1\nO 0 0 0 0 0 0\nH 1 0 0 .96 0 0\nH 1 2 0 .96 104.5 0\n*\n"
    _, rows, notes = loader.parse_input(text, "orca")
    assert len(rows) == 3 and not notes


def test_zmatrix_reference_and_variable_errors_are_safe():
    for rows in (["O", "H 2 1.0"], ["O", "H 1 __import__('os')"], ["O", "H 1 -1.0"]):
        with pytest.raises(ValueError):
            loader.internal_rows(rows)


@pytest.mark.parametrize(
    "kind,text",
    [
        ("orca", "not input"),
        ("gaussian", "not input"),
        ("orca", "! HF\n* xyz 0 1\nH 0 0 0"),
    ],
)
def test_invalid_files_fail_before_modifying_dialog(kind, text):
    with pytest.raises(ValueError):
        loader.parse_input(text, kind)


def test_nonfinite_coordinates_are_rejected():
    with pytest.raises(ValueError):
        loader.cartesian_rows(["H nan 0 0"])


def test_bohr_coordinates_are_converted_for_the_viewer():
    for kind, text in (
        ("orca", "! HF Bohrs\n* xyz 0 1\nH 0 0 1\n*\n"),
        ("gaussian", "# HF Units=Bohr\n\ntitle\n\n0 1\nH 0 0 1\n\n"),
    ):
        _, rows, _ = loader.parse_input(text, kind)
        assert rows[0][-1] == pytest.approx(0.529177210903)


def test_utf16_bom_and_binary_rejection(tmp_path):
    path = tmp_path / "input.inp"
    path.write_text(ORCA, encoding="utf-16")
    assert loader.read_input(path).startswith("# water")
    path.write_bytes(b"binary\0content")
    with pytest.raises(ValueError):
        loader.read_input(path)


def test_input_encoding_failure_keeps_previous_file(tmp_path):
    destination = tmp_path / "existing.input"
    destination.write_text("previous input", encoding="utf-8")
    with pytest.raises(UnicodeEncodeError):
        loader.write_input(destination, "invalid \ud800")
    assert destination.read_text(encoding="utf-8") == "previous input"
    assert list(tmp_path.iterdir()) == [destination]


def gaussian(molecule, route="# HF/STO-3G", link0="", tail="", path=""):
    text = f"{link0}{route}\n\ntitle\n\n{molecule}\n\n{tail}"
    return loader.parse_input(text, "gaussian", path)


@pytest.mark.parametrize(
    "molecule,lost",
    [
        ("0,1\nO 0 0 0\nH 0 0 1", ""),
        ("0 1\nO1 0 0 0\nH2 0 0 1 ! end", ""),
        ("0 1\nO 0 0 0\nH(Iso=2) 0 0 1", "isotope"),
        ("0 1\nO -1 0 0 0\nH 0 0 0 1", "freeze"),
        ("0 1\nO-OW--0.8 0 0 0\nH-HW-0.4 0 0 1", "atom types"),
        ("0 1 0 1 0 1\nO(Fragment=1) 0 0 0\nH(Fragment=2) 0 0 1", "fragments"),
    ],
)
def test_gaussian_atom_lines_and_what_a_rewrite_would_lose(molecule, lost):
    settings, rows, _ = gaussian(molecule)
    assert rows == [("O", 0, 0, 0), ("H", 0, 0, 1)]
    assert (settings["charge"], settings["mult"]) == (0, 1)
    assert lost in " ".join(settings["input_losses"])
    assert bool(lost) == bool(settings["input_losses"])


def test_inline_variables_are_read():
    settings, rows, notes = gaussian(
        "0 1\nO\nH 1 B2\nH 1 B3 2 A3\nVariables:\nB2=0.96\nB3=0.96\nA3=104.5",
        tail="B 1 2 F\n\n",
    )
    assert len(rows) == 3 and not notes
    assert settings["coord_format"] == "Z-Matrix (variables)"
    assert settings["tail"] == "B 1 2 F"


def test_variable_sections_leave_the_tail():
    settings, rows, _ = gaussian(
        "0 1\nO\nH 1 R\nH 1 R 2 A", tail="R 0.96\n\nA 104.5\n\nH O 0\nSTO-3G\n****\n\n"
    )
    assert len(rows) == 3
    assert settings["tail"] == "H O 0\nSTO-3G\n****"
    settings, _, _ = gaussian("0 1\nO\nH 1 0.96", tail="H 0\nSTO-3G\n****\n\n")
    assert settings["tail"] == "H 0\nSTO-3G\n****"
    assert settings["coord_format"] == "Z-Matrix"


def test_translation_vectors_are_not_atoms():
    molecule = "0 1\nH 0 0 0\nTV 2 0 0\nTV 0 3 0\nTV 0 0 4"
    settings, rows, _ = gaussian(molecule, "# PBEPBE/STO-3G Units=Bohr")
    assert len(rows) == 1 and settings["pbc_enabled"]
    assert settings["translation_vectors"][2][2] == pytest.approx(4 * 0.529177210903)
    settings, rows, _ = gaussian("0 1\nH 0 0 0\nTV 2 0 0")
    assert len(rows) == 1 and "pbc_enabled" not in settings
    assert "translation vectors" in settings["input_losses"][0]


def test_oniom_with_one_charge_pair_and_freeze_codes():
    settings, rows, _ = gaussian(
        "0 1\nC 0 0.1 0.2 0.3 H\nC -1 1.1 0.2 0.3 L H 1\nH -1 2 0 0 L",
        "# ONIOM(HF/STO-3G:UFF)",
    )
    assert rows[0] == ("C", 0.1, 0.2, 0.3) and rows[1] == ("C", 1.1, 0.2, 0.3)
    assert settings["oniom_high_atoms"] == [0]
    assert (settings["oniom_model_charge"], settings["oniom_model_mult"]) == (0, 1)
    assert len(settings["input_losses"]) == 1 and "freeze" in settings["input_losses"][0]


def test_oniom_details_the_panel_cannot_hold_are_named():
    settings, rows, _ = gaussian(
        "0 1 0 1 1 2\nC 0 0 0\nC 1.5 0 0 L F 1 0.7",
        "# ONIOM(HF/STO-3G:UFF)",
    )
    assert len(rows) == 2 and settings["oniom_high_atoms"] == [0]
    lost = " ".join(settings["input_losses"])
    for word in ("different levels", "other than H", "scale factors"):
        assert word in lost


def test_memory_without_a_unit_and_cpu_lists():
    settings, _, _ = gaussian(
        "0 1\nH 0 0 0", link0="%mem=32000000\n%cpu=0,2,4-7\n%rwf=big.rwf\n"
    )
    assert (settings["mem_val"], settings["mem_unit"]) == (32000000, "words")
    assert settings["nproc"] == 6
    assert len(settings["input_losses"]) == 2 and "%rwf" in settings["input_losses"]
    settings, _, _ = gaussian("0 1\nH 0 0 0", link0="%mem=4294967296\n")
    assert (settings["mem_val"], settings["mem_unit"]) == (32768, "MB")


def test_the_wavefunction_name_of_the_file_itself_is_not_kept_as_tail():
    route = "# HF/Gen Output=WFN"
    tail = "H 0\nSTO-3G\n****\n\njob.wfn\n\n"
    settings, _, _ = gaussian("0 2\nH 0 0 0", route, tail=tail, path="/x/job.gjf")
    assert settings["tail"] == "H 0\nSTO-3G\n****"
    settings, _, _ = gaussian("0 2\nH 0 0 0", route, tail=tail, path="/x/new.gjf")
    assert settings["tail"].endswith("job.wfn")
