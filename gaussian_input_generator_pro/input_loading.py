"""Conservative input recovery; the complete source remains authoritative."""

import json
import logging
import math
import os
import re
import stat
import tempfile

MAX_INPUT_BYTES = 16 * 1024 * 1024
logger = logging.getLogger(__name__)
BOHR_ANGSTROM = 0.529177210903


def write_input(path, text):
    """Replace an input only after its complete UTF-8 text is staged."""
    path = os.path.realpath(path)
    mode = stat.S_IMODE(os.stat(path).st_mode) if os.path.exists(path) else None
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=os.path.dirname(path),
            prefix=".moleditpy-input-",
            delete=False,
        ) as handle:
            temporary = handle.name
            handle.write(text)
        if mode is not None:
            os.chmod(temporary, mode)
        os.replace(temporary, path)
    finally:
        if temporary is not None and os.path.exists(temporary):
            os.unlink(temporary)


_ONIOM_MODULE = None


def _oniom_module():
    """Load the sibling oniom.py by path.

    This module is also loaded standalone by tests, outside the
    package, so a relative import cannot be assumed.
    """
    global _ONIOM_MODULE
    if _ONIOM_MODULE is None:
        import importlib.util

        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "oniom.py")
        spec = importlib.util.spec_from_file_location("gaussian_oniom_core", path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        _ONIOM_MODULE = module
    return _ONIOM_MODULE


def coordinate_units(route, kind):
    """Length/angle factors from input units to Angstrom/degrees."""
    length, angle = 1.0, 1.0
    if kind == "orca":
        keywords = " ".join(
            line.split("#", 1)[0]
            for line in route.splitlines()
            if line.lstrip().startswith("!")
        )
        for token in keywords.split():
            if token.casefold() in ("bohrs", "angs"):
                length = BOHR_ANGSTROM if token.casefold() == "bohrs" else 1.0
    else:
        for match in re.finditer(
            r"\bunits\s*(?:=\s*)?(?:\(([^)]*)\)|([a-z]+))", route, re.IGNORECASE
        ):
            for token in re.split(r"[,\s]+", match[1] or match[2]):
                token = token.casefold()
                if token in ("au", "bohr", "bohrs"):
                    length = BOHR_ANGSTROM
                elif token in ("ang", "angs", "angstrom", "angstroms"):
                    length = 1.0
                elif token in ("rad", "radian", "radians"):
                    angle = 180.0 / math.pi
                elif token in ("deg", "degree", "degrees"):
                    angle = 1.0
    return length, angle


def checkpoint_geometry(route):
    """Gaussian geometry source, including parenthesized option lists."""
    for match in re.finditer(
        r"\bgeom\s*(?:=\s*)?(?:\(([^)]*)\)|([a-z]+))", route, re.IGNORECASE
    ):
        options = {
            part.casefold() for part in re.split(r"[,\s]+", match[1] or match[2])
        }
        if "allcheck" in options:
            return "allcheck"
        if options & {"check", "checkpoint"}:
            return "check"
    return ""


def coordinates_for_route(lines, kind, route, style="Cartesian"):
    """Express generated coordinates in the units selected by this job."""
    length, angle = coordinate_units(route, kind)
    if (length, angle) == (1.0, 1.0):
        return lines
    result = []
    internal = "Internal" in style or "Z-Matrix" in style
    standard = kind == "orca" and "int)" in style
    for line in lines:
        parts = line.split()
        if not parts or parts[0].startswith(("#", "!")):
            result.append(line)
            continue
        if internal:
            variable = re.fullmatch(r"\s*([BAD]\d+)\s*=\s*([-+\d.eE]+)\s*", line)
            if variable:
                factor = length if variable[1].startswith("B") else angle
                result.append(f" {variable[1]}={float(variable[2]) / factor:.10f}")
                continue
            positions = (
                ((4, length), (5, angle), (6, angle))
                if standard
                else ((2, length), (4, angle), (6, angle))
            )
        else:
            positions = ((1, length), (2, length), (3, length))
        # Replace only numeric fields; keep labels, references and basis suffixes.
        tokens = list(re.finditer(r"\S+", line))
        for index, factor in reversed(positions):
            if index < len(tokens):
                token = tokens[index]
                try:
                    number = _number(token[0]) / factor
                except ValueError:
                    continue
                line = line[: token.start()] + f"{number:.10f}" + line[token.end() :]
        result.append(line)
    return result


def read_input(path):
    with open(path, "rb") as handle:
        data = handle.read(MAX_INPUT_BYTES + 1)
    if len(data) > MAX_INPUT_BYTES:
        raise ValueError("Input exceeds the 16 MB limit.")
    if data.startswith((b"\xff\xfe", b"\xfe\xff")):
        text = data.decode("utf-16")
    else:
        text = data.decode("utf-8-sig")
    if "\0" in text:
        raise ValueError("The input appears to be binary.")
    return text.replace("\r\n", "\n").replace("\r", "\n")


def _number(value):
    value = float(value.replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise ValueError("Coordinates must be finite.")
    return value


def cartesian_rows(lines, gaussian=False):
    rows = []
    for line in lines:
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        parts = line.replace(",", " ").split()
        symbol = parts[0]
        if len(parts) > 1 and parts[1] == ":":
            symbol += ":"
            parts.pop(1)
        if gaussian:
            symbol = re.sub(r"(?<=[A-Za-z])\d+(?=$|-Bq$)", "", symbol)
        if len(parts) < 4 or not re.fullmatch(
            r"(?:[A-Za-z]{1,3}|\d+)(?::|-Bq)?", symbol
        ):
            raise ValueError("This coordinate format cannot be displayed yet.")
        rows.append((symbol, *(_number(value) for value in parts[1:4])))
    return rows


_VARIABLE_LINE = re.compile(r"\s*([A-Za-z]\w*)\s*(?:=|\s)\s*([-+\d.eEdD]+)\s*")


def plain_atom_line(line, lost):
    """A Gaussian atom line without the fields the generator cannot write.

    What is left out is named in *lost*, once.
    """

    def drop(what):
        if what not in lost:
            lost.append(what)

    line = line.split("!", 1)[0]
    properties = re.match(r"(\s*[^\s(,]+)\([^)]*\)", line)
    if properties:
        drop("atom properties in parentheses (isotope, fragment, ...)")
        line = properties[1] + " " + line[properties.end() :]
    parts = line.replace(",", " ").split()
    if not parts:
        return ""
    typed = re.fullmatch(r"([A-Za-z]{1,3}\d*|\d+)-(.+)", parts[0])
    if typed and typed[2].casefold() != "bq":
        drop("molecular mechanics atom types and charges")
        parts[0] = typed[1]
    if len(parts) >= 5 and re.fullmatch(r"0|-\d+", parts[1]):
        try:
            [_number(value) for value in parts[2:5]]
        except ValueError:
            pass  # the integer is a coordinate, not a freeze code
        else:
            if parts.pop(1) != "0":
                drop("freeze codes (every atom would be optimized)")
    return " ".join(parts)


def _split_variables(lines, lost):
    """Atom lines, and the text of an inline Variables:/Constants: part."""
    header = re.compile(r"\s*(variables|constants)\s*:?\s*", re.IGNORECASE)
    for index, line in enumerate(lines):
        if header.fullmatch(line):
            break
    else:
        return lines, ""
    values = []
    for line in lines[index:]:
        found = header.fullmatch(line)
        if found is None:
            values.append(line)
        elif found[1].casefold() == "constants":
            lost.append("Z-matrix constants (they would become variables)")
    return lines[:index], "\n".join(values)


def _take_variable_sections(tail, atom_lines, lost):
    """Split a tail into the Z-matrix's own variable sections and the rest."""
    names = set()
    for line in atom_lines:
        for token in line.split()[2:7:2]:
            token = token.lstrip("+-").casefold()
            if re.fullmatch(r"[a-z]\w*", token):
                names.add(token)
    taken = []
    while names and tail and len(taken) < 2:
        section, _, rest = re.sub(r"\n[ \t]*\n", "\n\n", tail).partition("\n\n")
        lines, inline = _split_variables(section.splitlines(), [])
        found = [
            _VARIABLE_LINE.fullmatch(line) for line in [*lines, *inline.splitlines()]
        ]
        if not all(m and m[1].casefold() in names for m in found):
            break
        taken.append("\n".join(m[0] for m in found))
        tail = rest.strip("\n")
    if len(taken) > 1:
        lost.append("Z-matrix constants (they would become variables)")
    return "\n".join(taken), tail


def _translation_vectors(lines):
    """Atom lines, and the rows of the TV lines among them."""
    atoms, vectors = [], []
    for line in lines:
        parts = line.replace(",", " ").split()
        if parts and parts[0].casefold() == "tv":
            values = [_number(value) for value in parts[1:]]
            if len(values) < 3:
                raise ValueError("Incomplete translation vector.")
            vectors.append(values[1:4] if len(values) > 3 else values[:3])
        else:
            atoms.append(line)
    return atoms, vectors


def _cpu_count(value):
    """The number of processors in a %cpu list such as 0,2,4-7."""
    count = 0
    for item in value.split(","):
        match = re.fullmatch(r"\s*(\d+)(?:-(\d+)(?:/(\d+))?)?\s*", item)
        if match is None:
            return 0
        last = int(match[2] or match[1])
        count += len(range(int(match[1]), last + 1, int(match[3] or 1) or 1))
    return count


def _read_link0(text, settings, lost):
    """Recover the % lines; name the ones the generator does not write."""
    cpu = ""
    for key, value in re.findall(
        r"(?im)^[ \t]*%([a-z0-9]+)[ \t]*=?[ \t]*([^\n]*)", text
    ):
        key, value = key.lower(), value.strip()
        if key in ("chk", "oldchk"):
            settings[key] = value
            continue
        if key in ("nproc", "nprocshared") and value.isdecimal():
            settings["nproc"] = int(value)
            continue
        if key == "cpu" and _cpu_count(value):
            cpu = value
            lost.append("the processor numbers of %cpu (only their count is kept)")
            continue
        if key == "mem":
            match = re.fullmatch(
                r"(\d+)\s*(KB|MB|GB|TB|KW|MW|GW|TW)?", value, re.IGNORECASE
            )
            if match:
                # Without a unit Gaussian counts 8-byte words.
                amount, unit = int(match[1]), (match[2] or "").upper() or "words"
                if unit == "words" and amount >= 2**31:
                    amount, unit = amount * 8 // 2**20, "MB"
                settings.update(mem_val=amount, mem_unit=unit)
                continue
        lost.append(f"%{key}")
    if cpu:
        settings["nproc"] = _cpu_count(cpu)


def _read_oniom(settings, specs, pairs, lines, lost):
    """Recover the ONIOM panel's settings; return the undecorated atom lines."""
    oniom_mod = _oniom_module()
    real, intermediate, model, exact = oniom_mod.expand_charge_mult_pairs(
        pairs, bool(specs[1])
    )
    if not exact:
        lost.append("the separate charges of one layer system at different levels")
    settings.update(charge=real[0], mult=real[1])
    settings["oniom_enabled"] = True
    settings["oniom_low"] = specs[2]
    settings["oniom_medium"] = specs[1] or ""
    # Undo the ONIOM(...) keyword: the panel rebuilds it from the High-layer
    # method/basis left in the route.
    plain, options = oniom_mod.split_oniom_route(settings["route"])
    settings["route"] = plain
    settings["oniom_options"] = options
    if specs[1]:
        settings["oniom_int_charge"], settings["oniom_int_mult"] = intermediate
    settings["oniom_model_charge"], settings["oniom_model_mult"] = model
    high_atoms, medium_atoms, cleaned = [], [], []
    for index, line in enumerate(line for line in lines if line.strip()):
        base, layer, link = oniom_mod.parse_coord_suffix(line)
        cleaned.append(base)
        if layer in (None, "H"):  # Gaussian's own default layer is High
            high_atoms.append(index)
        elif layer == "M":
            medium_atoms.append(index)
        if link and link[0].upper() != "H":
            what = "link atoms other than H, and their atom types"
            if what not in lost:
                lost.append(what)
        if link and len(line.split()) > len(base.split()) + 3:
            what = "link atom scale factors"
            if what not in lost:
                lost.append(what)
    settings["oniom_high_atoms"] = high_atoms
    settings["oniom_medium_atoms"] = medium_atoms
    settings["oniom_elements"] = None  # the atoms of this file
    return cleaned


def _read_molecule(settings, lines, lost, notes):
    """Rows of a Gaussian molecule specification; [] when it cannot be read."""
    oniom_mod = _oniom_module()
    pairs = oniom_mod.parse_charge_mult_pairs(lines[0].split("!", 1)[0])
    if not pairs:
        notes.append(
            "Molecular specification was retained as text; no structure was displayed."
        )
        return []
    atom_lines, variables = _split_variables(lines[1:], lost)
    atom_lines = [plain_atom_line(line, lost) for line in atom_lines]
    atom_lines, vectors = _translation_vectors(atom_lines)
    specs = oniom_mod.parse_oniom_route(settings["route"])
    if specs:
        atom_lines = _read_oniom(settings, specs, pairs, atom_lines, lost)
        notes.append("ONIOM layers were recovered into the ONIOM panel.")
    else:
        settings.update(charge=pairs[0][0], mult=pairs[0][1])
        if len(pairs) > 1:
            lost.append("the charges and multiplicities of the fragments")
    if len(vectors) == 3:
        length, _angle = coordinate_units(settings["route"], "gaussian")
        settings["pbc_enabled"] = True
        settings["translation_vectors"] = [
            [value * length for value in vector] for vector in vectors
        ]
    elif vectors:
        lost.append("translation vectors (only a cell with three can be written)")
    try:
        return cartesian_rows(atom_lines, gaussian=True)
    except ValueError:
        pass  # not Cartesian: read it as a Z-matrix below
    own, rest = _take_variable_sections(settings["tail"], atom_lines, lost)
    rows = internal_rows(
        atom_lines,
        variables + "\n" + own,
        angle_factor=coordinate_units(settings["route"], "gaussian")[1],
    )
    settings["tail"] = rest
    settings["coord_format"] = (
        "Z-Matrix (variables)" if variables or own else "Z-Matrix"
    )
    return rows


def _drop_own_wavefunction_name(settings, source_path):
    """Leave out the WFN/WFX name that is the file's own: it is written again."""
    output = re.search(
        r"\boutput\s*=\s*\(?\s*(wfn|wfx)\b", settings["route"], re.IGNORECASE
    )
    if output is None or not source_path:
        return
    own = os.path.splitext(os.path.basename(source_path))[0] + "." + output[1]
    head, _, last = settings["tail"].rpartition("\n")
    if last.strip().casefold() == own.casefold():
        settings["tail"] = head.strip()


def internal_rows(lines, variables="", orca_internal=False, angle_factor=1.0):
    """Display ordinary Z-matrices without evaluating input as Python code."""
    values = {}
    for line in variables.splitlines():
        match = _VARIABLE_LINE.fullmatch(line)
        if match:
            values[match[1].lower()] = _number(match[2])

    def value(token):
        try:
            return _number(token)
        except ValueError:
            sign = -1 if token.startswith("-") else 1
            key = token.lstrip("+-").lower()
            if key not in values:
                raise ValueError(
                    "Unresolved internal-coordinate variable: " + token
                ) from None
            return sign * values[key]

    def subtract(a, b):
        return tuple(x - y for x, y in zip(a, b))

    def cross(a, b):
        return (
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        )

    def unit(vector):
        length = math.sqrt(sum(component * component for component in vector))
        if length < 1e-10:
            raise ValueError("Degenerate internal-coordinate reference plane.")
        return tuple(component / length for component in vector)

    rows, labels = [], {}
    for line in lines:
        parts = line.split("#", 1)[0].replace(",", " ").split()
        if not parts:
            continue
        index = len(rows)
        label = parts[0]
        symbol = re.sub(r"(?<=[A-Za-z])\d+$", "", label)
        if orca_internal:
            if len(parts) != 7:
                raise ValueError("Unsupported ORCA internal-coordinate row.")
            parts = [label] + [
                item for pair in zip(parts[1:4], parts[4:7]) for item in pair
            ]
            parts = parts[: 1 + min(index, 3) * 2]
        if len(parts) != 1 + min(index, 3) * 2:
            raise ValueError("Unsupported Z-matrix row.")
        if index == 0:
            point = (0.0, 0.0, 0.0)
        else:
            refs = []
            for token in parts[1::2]:
                reference = (
                    int(token) - 1 if token.isdecimal() else labels.get(token, -1)
                )
                if reference < 0 or reference >= index or reference in refs:
                    raise ValueError("Invalid Z-matrix reference.")
                refs.append(reference)
            distance = value(parts[2])
            if distance < 0:
                raise ValueError("Negative bond distance.")
            origin = rows[refs[0]][1:]
            if index == 1:
                direction = (0.0, 0.0, 1.0)
            else:
                axis = unit(subtract(rows[refs[1]][1:], origin))
                if index == 2:
                    trial = (1.0, 0.0, 0.0) if abs(axis[0]) < 0.9 else (0.0, 1.0, 0.0)
                    normal = unit(cross(axis, trial))
                else:
                    normal = unit(
                        cross(axis, subtract(rows[refs[2]][1:], rows[refs[1]][1:]))
                    )
                tangent = cross(normal, axis)
                angle = math.radians(value(parts[4]) * angle_factor)
                dihedral = (
                    math.radians(value(parts[6]) * angle_factor) if index > 2 else 0.0
                )
                direction = tuple(
                    math.cos(angle) * a
                    + math.sin(angle)
                    * (math.cos(dihedral) * t - math.sin(dihedral) * n)
                    for a, t, n in zip(axis, tangent, normal)
                )
            point = tuple(o + distance * d for o, d in zip(origin, direction))
        labels[label] = index
        rows.append((symbol, *point))
    return rows


def parse_input(text, kind, source_path=""):
    """Recover supported settings and Cartesian geometry, without rewriting text.

    Unsupported coordinate syntax is reported, never replaced with the active
    molecule. Additional jobs and unrecognized instructions stay in source.
    """
    settings = {}
    rows = []
    notes = []
    if kind == "orca":
        jobs = re.split(r"(?im)^\s*\$new_job\s*$", text)
        first = jobs[0]
        route = re.findall(r"(?m)^\s*!\s*(.*)$", first)
        if not route and not re.search(
            r"(?im)^\s*(?:%[a-z]+\b|\*\s*(?:xyz|int|gzmt))", first
        ):
            raise ValueError("No ORCA keywords or coordinate/compound block found.")
        settings.update(
            route="! " + "\n! ".join(route), nproc=1, second_job_enabled=False
        )
        pal = re.search(r"(?is)%pal\b(.*?)\bend\b", first)
        nproc = re.search(r"(?i)\bnprocs\s+(\d+)", pal[1]) if pal else None
        if nproc:
            settings["nproc"] = int(nproc[1])
        mem = re.search(r"(?im)^\s*%maxcore\s+(\d+)", first)
        if mem:
            settings["maxcore"] = int(mem[1])
        comments = re.findall(r"(?m)^\s*#\s*(.*)$", first)
        settings["comment"] = " ".join(comments)
        geometry = re.search(
            r"(?im)^\s*\*\s*(xyzfile|xyz|int|internal|gzmt)\s+(-?\d+)\s+(\d+)([^\n]*)\n?",
            first,
        )
        pre, post = first, ""
        if geometry:
            settings.update(charge=int(geometry[2]), mult=int(geometry[3]))
            pre = first[: geometry.start()]
            if geometry[1].lower() == "xyzfile":
                settings["coord_format"] = "XYZ File (xyzfile)"
                filename = geometry[4].strip().strip("\"'")
                settings["xyzfile"] = filename
                post = first[geometry.end() :]
                if source_path and filename:
                    try:
                        xyz = read_input(
                            os.path.join(os.path.dirname(source_path), filename)
                        )
                        xyz_lines = xyz.splitlines()
                        count = int(xyz_lines[0])
                        if count < 1 or len(xyz_lines[2:]) < count:
                            raise ValueError("Incomplete XYZ file.")
                        rows = cartesian_rows(xyz_lines[2 : 2 + count])
                    except (OSError, ValueError, UnicodeError) as exc:
                        notes.append(f"External geometry was not displayed: {exc}")
            else:
                end = re.search(r"(?m)^\s*\*\s*(?:#.*)?$", first[geometry.end() :])
                if end is None:
                    raise ValueError("The coordinate block has no closing *.")
                body = first[geometry.end() : geometry.end() + end.start()]
                post = first[geometry.end() + end.end() :]
                if geometry[1].lower() == "xyz":
                    try:
                        rows = cartesian_rows(body.splitlines())
                    except ValueError as exc:
                        notes.append(str(exc))
                else:
                    settings["coord_format"] = (
                        "Internal (* gzmt)"
                        if geometry[1].lower() == "gzmt"
                        else "Internal (* int)"
                    )
                    try:
                        rows = internal_rows(
                            body.splitlines(),
                            orca_internal=geometry[1].lower() != "gzmt",
                        )
                    except ValueError as exc:
                        notes.append(f"Internal geometry was retained as text: {exc}")
        else:
            notes.append(
                "No explicit Cartesian geometry was found; the original text is retained."
            )
        pre = re.sub(r"(?is)%pal\b.*?\bend\b", "", pre)
        pre = re.sub(r"(?im)^\s*%maxcore\s+\d+[^\n]*", "", pre)
        pre = re.sub(r"(?m)^\s*[!#][^\n]*", "", pre)
        settings.update(adv=pre.strip(), adv_post=post.strip())
    else:
        jobs = re.split(r"(?im)^\s*--link1--\s*$", text)
        first = jobs[0]
        route = re.search(r"(?m)^\s*#", first)
        if route is None:
            raise ValueError("No Gaussian route section (#) found.")
        sections = re.split(r"\n[ \t]*\n", first[route.start() :].strip(), maxsplit=3)
        settings.update(
            route=sections[0].strip(), nproc=1, chk="", oldchk="", link1_enabled=False
        )
        allcheck = checkpoint_geometry(settings["route"]) == "allcheck"
        if allcheck:
            settings["comment"] = ""
            settings["tail"] = "\n\n".join(sections[1:]).strip()
            sections = sections[:1]
        if len(sections) > 1:
            settings["comment"] = " ".join(sections[1].splitlines())
        lost = []
        _read_link0(first[: route.start()], settings, lost)
        if not allcheck:
            settings["tail"] = sections[3].strip() if len(sections) > 3 else ""
        if len(sections) > 2:
            try:
                rows = _read_molecule(settings, sections[2].splitlines(), lost, notes)
            except ValueError as exc:
                notes.append(f"Internal geometry was retained as text: {exc}")
        _drop_own_wavefunction_name(settings, source_path)
        if len(jobs) > 1:
            lost.append("the additional jobs after --Link1--")
        settings["input_losses"] = lost
    if len(jobs) > 1:
        notes.append(
            "Additional jobs are preserved in the full text; recovered controls describe Job 1."
        )
    if rows:
        length, _angle = coordinate_units(settings.get("route", ""), kind)
        if length != 1.0:
            rows = [
                (symbol, *(coordinate * length for coordinate in point))
                for symbol, *point in rows
            ]
    if not rows and not notes:
        notes.append(
            "No Cartesian structure was found (for example, checkpoint-only input)."
        )
    return settings, rows, notes


def molecule_from_rows(rows, charge=0):
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds

    mol = Chem.RWMol()
    conf = Chem.Conformer(len(rows))
    table = Chem.GetPeriodicTable()
    for index, (label, x, y, z) in enumerate(rows):
        symbol = re.sub(r"(?i)(:|-Bq)$", "", label)
        if symbol.isdecimal():
            atomic_number = int(symbol)
            if not 0 <= atomic_number <= 118:
                raise ValueError(
                    "Unknown atomic number in the molecular specification."
                )
            symbol = table.GetElementSymbol(atomic_number)
        symbol = symbol.title()
        atom = Chem.Atom(0 if symbol in ("X", "Bq") else symbol)
        atom.SetNoImplicit(True)
        if label.endswith(":") or label.lower().endswith("-bq"):
            atom.SetProp("xyz_original_symbol", label)
            atom.SetProp("custom_symbol", label)
        elif symbol in ("X", "Bq"):
            atom.SetProp("custom_symbol", symbol)
        mol.AddAtom(atom)
        conf.SetAtomPosition(index, (x, y, z))
    mol.AddConformer(conf)
    mol = mol.GetMol()
    try:
        rdDetermineBonds.DetermineConnectivity(mol)
    except (RuntimeError, ValueError):
        pass  # Coordinates are still useful when bonding cannot be inferred.
    mol.SetIntProp("_xyz_charge", charge)
    mol.SetIntProp("_xyz_skip_checks", 1)  # the bond orders are unknown
    mol.UpdatePropertyCache(strict=False)
    return mol


class InputLoadingMixin:
    def detach_project(self):
        """Keep unsaved input without linking it to the host's next document."""
        self.persistent_settings = dict(self.persistent_settings or {})
        self.mark_modified = None
        self.get_molecule = None
        self.display_molecule = None
        self._project_detached = True
        # Its previews would replace the molecule of the next project.
        panel = getattr(self, "structure_panel", None)
        if panel is not None:
            panel.context = None
        self.input_notice.setText(
            "This input belongs to the previous project. Save it separately; "
            "it is no longer linked to the current project."
        )
        self.input_notice.show()
        self._update_title()

    @staticmethod
    def _restore_spin_value(widget, value, *, signed=False):
        # Project JSON may contain old, malformed or unusually large values.
        if type(value) is not int or not -(2**31) <= value < 2**31:
            return
        if not signed and value < 1:
            return
        widget.setMinimum(min(widget.minimum(), value))
        widget.setMaximum(max(widget.maximum(), value))
        widget.setValue(value)

    def _remember_generated_reference(self, key, value):
        if (
            self.persistent_settings is None
            or self.persistent_settings.get(key) == value
        ):
            return
        self.persistent_settings[key] = value
        if self.mark_modified is not None:
            try:
                self.mark_modified()
            except (RuntimeError, ValueError, AttributeError):
                logger.exception(
                    "Could not mark the project modified after input export"
                )

    def _store_generated_charge_mult(self):
        if self.persistent_settings is None:
            return
        signature = getattr(self, "_charge_signature", None)
        if signature is None:
            self.persistent_settings.pop("generated_charge_mult", None)
            return
        self.persistent_settings["generated_charge_mult"] = {
            "signature": [list(atom) for atom in signature],
            "charge": self.charge_spin.value(),
            "mult": self.mult_spin.value(),
        }

    def _restore_generated_charge_mult(self, saved):
        if not isinstance(saved, dict):
            return
        signature = getattr(self, "_charge_signature", None)
        if signature is None or saved.get("signature") != [list(a) for a in signature]:
            return
        for name, key in (("charge_spin", "charge"), ("mult_spin", "mult")):
            self._restore_spin_value(
                getattr(self, name), saved.get(key), signed=key == "charge"
            )

    def _input_text_edited(self):
        if not getattr(self, "ui_ready", False):
            return
        text = self.preview_text.toPlainText()
        override = text != getattr(self, "_generated_text", "") or getattr(
            self, "_input_text_required", False
        )
        self._text_override = override
        if self.persistent_settings is not None:
            if override:
                self.persistent_settings["input_text"] = text
            else:
                self.persistent_settings.pop("input_text", None)
        self.input_settings_widget.setEnabled(not override)
        self.input_notice.setVisible(override)
        self._current_content = text
        self._update_title()
        if self.mark_modified is not None:
            try:
                self.mark_modified()
            except (RuntimeError, ValueError, AttributeError):
                logger.exception(
                    "Could not mark the project modified after input editing"
                )

    def _write_generated_preview(self, text):
        from PySide6.QtCore import QSignalBlocker

        self._generated_text = text
        self._refresh_losses = []
        self._text_override = False
        self._input_text_required = False
        with QSignalBlocker(self.preview_text):
            self.preview_text.setPlainText(text)
        self.input_settings_widget.setEnabled(True)
        self.input_notice.hide()
        if self.persistent_settings is not None:
            self.persistent_settings.pop("input_text", None)

    def _confirm_regeneration(self):
        """Ask before settings replace a text they cannot reproduce."""
        from PySide6.QtWidgets import QMessageBox

        losses = getattr(self, "_refresh_losses", [])
        if not losses:
            return True
        reply = QMessageBox.question(
            self,
            "Reset/Refresh Preview",
            "The settings do not hold everything in this input. Writing it again "
            "would lose or replace:\n\n- "
            + "\n- ".join(losses)
            + "\n\nWrite it again from the settings?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No,
        )
        return reply == QMessageBox.StandardButton.Yes

    def refresh_input_preview(self):
        if not self._confirm_regeneration():
            return
        self._text_override = False
        self._input_text_required = False
        self.input_settings_widget.setEnabled(True)
        self.input_notice.setText(
            "Full input text is authoritative. Edit Preview directly; Reset/Refresh regenerates from settings."
        )
        self.input_notice.hide()
        self.update_preview()

    def recover_input_conditions(self):
        from PySide6.QtWidgets import QMessageBox

        text = self.preview_text.toPlainText()
        try:
            parsed = parse_input(text, self.INPUT_KIND, self.current_inp_file or "")
        except ValueError as exc:
            QMessageBox.warning(self, "Recover Conditions", str(exc))
            return
        self.restore_input_text(text, parsed)

    def load_input_file(self, path=None):
        from PySide6.QtWidgets import QFileDialog, QMessageBox

        if not isinstance(path, str) or not path:
            filters = (
                "ORCA input (*.inp)"
                if self.INPUT_KIND == "orca"
                else "Gaussian input (*.gjf *.com)"
            )
            path, _ = QFileDialog.getOpenFileName(
                self, "Load Input File", "", filters + ";;All files (*)"
            )
        if not path:
            return False
        try:
            text = read_input(path)
            parsed = parse_input(text, self.INPUT_KIND, path)
        except (OSError, ValueError, UnicodeError) as exc:
            QMessageBox.warning(self, "Load Input File", str(exc))
            return False
        if not self._confirm_discard():
            return False
        if self.current_inp_file is None and getattr(self, "_text_override", False):
            reply = QMessageBox.question(
                self,
                "Replace Input Text",
                "Replace the current input text with this file?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No,
            )
            if reply != QMessageBox.StandardButton.Yes:
                return False
        self.restore_input_text(text, parsed, path)
        self.current_inp_file = os.path.abspath(path)
        self.filename = path
        self._saved_inp_content = self.preview_text.toPlainText()
        self._update_title()
        return True

    def restore_input_text(self, text, parsed=None, path="", *, restore_structure=True):
        from PySide6.QtCore import QSignalBlocker

        if parsed is None:
            try:
                parsed = parse_input(text, self.INPUT_KIND, path)
            except ValueError:
                parsed = (
                    {},
                    [],
                    [
                        "Unfinished input restored verbatim. Use Preview to continue editing."
                    ],
                )
        settings, rows, notes = parsed
        settings = dict(settings)
        losses = list(settings.pop("input_losses", []))
        vectors = settings.pop("translation_vectors", None)
        unread = (
            not rows
            and "route" in settings
            and not checkpoint_geometry(settings["route"])
        )
        if restore_structure:
            # A file says itself whether it is periodic or ONIOM.
            settings.setdefault("pbc_enabled", False)
            settings.setdefault("oniom_enabled", False)
            if vectors and getattr(self, "structure_panel", None) is not None:
                from .structure_panel import SOURCE_MOLECULE

                settings["structure_source"] = SOURCE_MOLECULE
        else:
            settings.pop("pbc_enabled", None)
        self._close_builder()
        self._input_text_required = False
        self.ui_ready = False
        try:
            if rows and (restore_structure or self.mol is None):
                try:
                    mol = molecule_from_rows(rows, settings.get("charge", 0))
                    if vectors:
                        mol.SetProp(
                            "moleditpy_cell",
                            json.dumps(
                                {"version": 1, "lattice": vectors, "pbc": [True] * 3}
                            ),
                        )
                    if restore_structure and self.display_molecule is not None:
                        self.display_molecule(mol)
                    self.mol = mol
                    from .main_dialog import _charge_signature

                    self._charge_signature = _charge_signature(mol)
                except (RuntimeError, ValueError, OverflowError) as exc:
                    notes.append(f"Structure could not be displayed: {exc}")
                    unread = True
            if self.mol is not None:
                from .main_dialog import Chem

                # Even if source text matches generated text, its charge/spin
                # may differ from what the project molecule would regenerate.
                self._input_text_required = settings.get(
                    "charge", 0
                ) != Chem.GetFormalCharge(self.mol) or settings.get(
                    "mult", 1
                ) != 1 + sum(
                    atom.GetNumRadicalElectrons() for atom in self.mol.GetAtoms()
                )
            target = self.persistent_settings
            for name, key in (
                ("nproc_spin", "nproc"),
                ("mem_spin", "maxcore" if self.INPUT_KIND == "orca" else "mem_val"),
            ):
                if key in settings:
                    widget = getattr(self, name)
                    self._restore_spin_value(widget, settings[key])
            if (
                "mem_unit" in settings
                and self.mem_unit.findText(settings["mem_unit"]) < 0
            ):
                self.mem_unit.addItem(settings["mem_unit"])
            self.persistent_settings = dict(settings)
            try:
                self.load_persistent_settings()
            finally:
                self.persistent_settings = target
            if target is not None:
                target.update(
                    {
                        key: value
                        for key, value in settings.items()
                        if key not in ("charge", "mult")
                    }
                )
            for name, key in (("charge_spin", "charge"), ("mult_spin", "mult")):
                if key in settings:
                    widget = getattr(self, name)
                    self._restore_spin_value(
                        widget, settings[key], signed=key == "charge"
                    )
            if "xyzfile" in settings:
                self.xyzfile_name_edit.setText(settings["xyzfile"])
            if unread:
                losses.insert(
                    0,
                    "the coordinates: they could not be read, and the molecule in "
                    "the main window would be written instead",
                )
            self._refresh_losses = losses
            self._generated_text = self.generate_input_content()
            with QSignalBlocker(self.preview_text):
                self.preview_text.setPlainText(text)
            self.input_notice.setText(
                "Full input text is authoritative. Edit Preview directly; Reset/Refresh regenerates from settings."
                + ("\n" + "\n".join(notes) if notes else "")
            )
        finally:
            self.ui_ready = True
        self._input_text_edited()
