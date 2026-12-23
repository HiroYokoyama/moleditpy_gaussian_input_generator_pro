"""ONIOM layer assignment and Gaussian input formatting.

Qt-free and RDKit-free: everything here works on plain adjacency and
bond lists so it can be unit-tested headless and reused by both the
dialog and the input loader.

Gaussian ONIOM facts this module encodes (Gaussian 16 ONIOM keyword
documentation):
- The route keyword is ONIOM(High:Medium:Low) with the Medium entry
  omitted for two-layer jobs; the model chemistries are separated by
  colons and given in High, Medium, Low order.
- Each coordinate line ends with a layer letter (H, M or L). A layer
  letter may be followed by a link-atom specification: the link atom
  (element symbol, optionally with an atom type) and the 1-based index
  of the higher-layer atom it is bonded to in the model system.
- Link atoms are never invented by Gaussian; they must be specified
  by the user. This module follows the usual convention of placing an
  H link atom on the lower-layer atom of each boundary bond.
- The charge/multiplicity line of a two-layer job carries up to three
  pairs: real system at the low level, model system at the high
  level, model system at the low level. Omitted pairs default to the
  previous pair, so writing all three with the model-low pair equal
  to the model-high pair is explicit but equivalent.
- A three-layer job carries six pairs: real system at the low level,
  intermediate system (High + Medium) at the medium and at the low
  level, model system (High) at the high, medium and low level.
"""

import re

LAYER_HIGH = "H"
LAYER_MEDIUM = "M"
LAYER_LOW = "L"
LAYERS = (LAYER_HIGH, LAYER_MEDIUM, LAYER_LOW)

# Route tokens that are job keywords rather than a model chemistry.
# Used to locate the method[/basis] token that ONIOM(...) replaces.
_NON_METHOD_TOKENS = {
    "opt",
    "freq",
    "sp",
    "td",
    "tddft",
    "tda",
    "irc",
    "scan",
    "polar",
    "pbc",
    "nmr",
    "stable",
    "guess",
    "geom",
    "force",
    "optfreq",
    "cphf",
    "density",
    "population",
    "pop",
    "scrf",
    "int",
    "integral",
    "nosymm",
    "symmetry",
    "punch",
    "field",
    "charge",
    "cube",
    "prop",
    "ept",
    "ci",
    "cis",
    "volume",
    "giao",
    "freqchk",
    "readfc",
    "output",
    "units",
    "pseudo",
    "gen",
    "genecp",
    "ecp",
    "chkbasis",
    "extrabasis",
    "massage",
    "counterpoise",
    "fragment",
    "temperature",
    "pressure",
    "bomd",
    "admp",
    "external",
    "oniom",
    "embedcharge",
    "svalue",
    "micro",
    "maxstep",
    "gfinput",
    "gfprint",
    "test",
    "scf",
    "iop",
    "restart",
    "check",
    "allcheck",
    "sparse",
    "nosym",
    "transformation",
    "window",
}


def adjacency_from_bonds(n_atoms, bonds):
    """Build a symmetric adjacency list from (i, j) bond index pairs."""
    adjacency = [[] for _ in range(n_atoms)]
    for i, j in bonds:
        if i == j:
            continue
        adjacency[i].append(j)
        adjacency[j].append(i)
    return [sorted(set(neighbours)) for neighbours in adjacency]


def adjacency_from_mol(mol):
    """Build an adjacency list from an RDKit-like molecule object."""
    bonds = [(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in mol.GetBonds()]
    return adjacency_from_bonds(mol.GetNumAtoms(), bonds)


def bonds_from_mol(mol):
    """Return the molecule's bonds as sorted (i, j) index pairs, i < j."""
    bonds = set()
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        bonds.add((min(i, j), max(i, j)))
    return sorted(bonds)


def connected_group(adjacency, start):
    """Return the connected component containing *start* (BFS).

    This is the selection unit of the host's Move Group dialog: one
    click selects the whole molecule the atom belongs to.
    """
    if start < 0 or start >= len(adjacency):
        return set()
    visited = {start}
    stack = [start]
    while stack:
        current = stack.pop()
        for neighbour in adjacency[current]:
            if neighbour not in visited:
                visited.add(neighbour)
                stack.append(neighbour)
    return visited


def apply_click(high, atom_idx, mode, adjacency):
    """Update the High-layer atom set for one 3D pick.

    Mirrors the host's own 3D selection dialogs, so a click means the
    same thing here as there:

    - mode "molecule" (Move Group): the click toggles the clicked atom's
      whole connected component -- added when any of it is unselected,
      removed when all of it is already selected. Selections
      accumulate, so several molecules are built up click by click.
    - mode "atom" (Move Selected Atoms): the click toggles that atom.
    """
    if mode == "molecule":
        picked = connected_group(adjacency, atom_idx)
    elif 0 <= atom_idx < len(adjacency):
        picked = {atom_idx}
    else:
        picked = set()
    if not picked:
        return set(high)
    if picked <= set(high):
        return set(high) - picked
    return set(high) | picked


def region_formal_charge(mol, atoms):
    """Sum of the RDKit formal charges of *atoms* (a model-system hint)."""
    n = mol.GetNumAtoms()
    return sum(mol.GetAtomWithIdx(i).GetFormalCharge() for i in atoms if 0 <= i < n)


def apply_layer_click(high, medium, atom_idx, mode, adjacency, target):
    """Update the High and Medium sets for one 3D pick in a 3-layer job.

    The same toggle as apply_click, aimed at *target* ("H" or "M"): the
    picked atoms are removed from the target layer when all of them are
    already in it (they fall back to Low), otherwise they are moved
    into it -- taken out of the other layer, so an atom is never in
    two layers. Returns (high, medium) as new sets.
    """
    high, medium = set(high), set(medium)
    if target == LAYER_MEDIUM:
        own, other = medium, high
    else:
        own, other = high, medium
    if mode == "molecule":
        picked = connected_group(adjacency, atom_idx)
    elif 0 <= atom_idx < len(adjacency):
        picked = {atom_idx}
    else:
        picked = set()
    if picked:
        if picked <= own:
            own -= picked
        else:
            own |= picked
            other -= picked
    return high, medium


def assign_atoms_to_layer(high, medium, atoms, target):
    """Add *atoms* to the *target* layer ("H" or "M"), taking them out of
    the other one. Used by box selection, which only adds -- as the
    host's Move Selected Atoms box selection does. Returns (high, medium).
    """
    high, medium, atoms = set(high), set(medium), set(atoms)
    if target == LAYER_MEDIUM:
        return high - atoms, medium | atoms
    return high | atoms, medium - atoms


_LAYER_RANK = {LAYER_LOW: 0, LAYER_MEDIUM: 1, LAYER_HIGH: 2}


def layered_link_specs(bonds, layers):
    """Link-atom specifications for every layer boundary.

    layers maps atom index -> "H"/"M"/"L" (missing atoms are Low). Each
    bond between two different layers gets an H link atom on the atom
    of the lower layer, bonded to the 1-based index of the higher-layer
    atom: L-M and L-H bonds on the Low atom, M-H bonds on the Medium
    atom. A coordinate line carries one link specification, so an atom
    with more than one bond to higher layers is returned in conflicts.
    Returns (links, conflicts) like link_specs().
    """
    links = {}
    conflicts = []
    for i, j in sorted(bonds):
        ri = _LAYER_RANK[layers.get(i, LAYER_LOW)]
        rj = _LAYER_RANK[layers.get(j, LAYER_LOW)]
        if ri == rj:
            continue
        lower, upper = (i, j) if ri < rj else (j, i)
        if lower in links:
            if lower not in conflicts:
                conflicts.append(lower)
            continue
        links[lower] = upper + 1
    for idx in conflicts:
        del links[idx]
    return links, sorted(conflicts)


def boundary_bonds(bonds, high):
    """Bonds with exactly one end in the High layer.

    Returns a list of (low_idx, high_idx) pairs, sorted.
    """
    result = []
    for i, j in bonds:
        if (i in high) != (j in high):
            low, hi = (j, i) if i in high else (i, j)
            result.append((low, hi))
    return sorted(result)


def link_specs(bonds, high):
    """Link-atom specifications for boundary bonds.

    Returns (links, conflicts): links maps a Low-layer atom index to
    the 1-based index of the High-layer atom its link H is bonded to.
    A Low atom bonded to more than one High atom can carry only one
    link specification on its coordinate line; those atoms are
    reported in conflicts instead of silently dropping a bond.
    """
    links = {}
    conflicts = []
    for low, hi in boundary_bonds(bonds, high):
        if low in links:
            if low not in conflicts:
                conflicts.append(low)
            continue
        links[low] = hi + 1
    for low in conflicts:
        del links[low]
    return links, sorted(conflicts)


def split_route_tokens(route):
    """Split a route line on whitespace, keeping parenthesised groups."""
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


def _is_method_token(token):
    bare = token.split("=", 1)[0]
    if "=" in token:
        return False
    lowered = re.split(r"[(/]", bare, maxsplit=1)[0].lower()
    if lowered in _NON_METHOD_TOKENS:
        return False
    if lowered.startswith(("opt", "freq", "td=", "irc")):
        return False
    # A model chemistry is a method name, optionally with /basis:
    # letters, digits, hyphens, and options such as CCSD(T) or CASSCF(4,4).
    return bool(
        re.fullmatch(r"[A-Za-z][A-Za-z0-9+._\-]*(\([^()/]*\))?(/\S+)?", bare)
    )


def find_method_token(tokens):
    """Index of the model-chemistry token in a tokenised route.

    A method/basis token wins over a bare word, which may be a keyword this
    module does not know.
    """
    found = [
        idx
        for idx, token in enumerate(tokens)
        if not token.startswith("#") and _is_method_token(token)
    ]
    slashed = [idx for idx in found if "/" in re.sub(r"\([^()]*\)", "", tokens[idx])]
    return next(iter(slashed or found), None)


def build_oniom_route(route, low_spec, medium_spec=None, options=""):
    """Return *route* with its method token replaced by ONIOM(...).

    The existing method[/basis] token becomes the High layer's model
    chemistry. Returns None when the route already requests ONIOM or
    no method token can be identified.
    """
    if "oniom(" in route.lower():
        return None
    tokens = split_route_tokens(route.strip())
    idx = find_method_token(tokens)
    if idx is None:
        return None
    high_spec = tokens[idx]
    parts = [high_spec]
    if medium_spec:
        parts.append(medium_spec.strip())
    parts.append(low_spec.strip())
    tokens[idx] = "ONIOM({})".format(":".join(parts))
    options = (options or "").strip().lstrip("=").strip()
    if options:
        tokens[idx] += "=" + options
    return " ".join(tokens)


def parse_oniom_route(route):
    """Extract (high, medium, low) model chemistries from a route.

    medium is None for two-layer jobs. Returns None when the route
    has no ONIOM(...) keyword. Parentheses inside a model chemistry
    (e.g. 6-31G(d)) are handled by depth counting.
    """
    match = re.search(r"oniom\(", route, re.IGNORECASE)
    if not match:
        return None
    depth = 0
    start = match.end()
    end = None
    for pos in range(start - 1, len(route)):
        if route[pos] == "(":
            depth += 1
        elif route[pos] == ")":
            depth -= 1
            if depth == 0:
                end = pos
                break
    if end is None:
        return None
    inner = route[start:end]
    specs = []
    depth = 0
    buf = ""
    for ch in inner:
        if ch == "(":
            depth += 1
            buf += ch
        elif ch == ")":
            depth -= 1
            buf += ch
        elif ch == ":" and depth == 0:
            specs.append(buf.strip())
            buf = ""
        else:
            buf += ch
    specs.append(buf.strip())
    specs = [s for s in specs if s and s.lower() != "oniom"]
    # Trailing ONIOM options after '=' (e.g. ONIOM(...)=EmbedCharge)
    # are not part of the last model chemistry.
    if specs:
        specs[-1] = specs[-1].split("=", 1)[0].strip()
    if len(specs) == 2:
        return specs[0], None, specs[1]
    if len(specs) == 3:
        return specs[0], specs[1], specs[2]
    return None


def split_oniom_route(route):
    """Undo build_oniom_route on a loaded route.

    Returns (plain_route, options): the ONIOM(...) keyword is replaced
    by its High-layer model chemistry, and options is the text after
    "ONIOM(...)=" (e.g. "EmbedCharge"), or "" when there is none.
    Returns (route, "") unchanged when the route has no ONIOM keyword.
    """
    specs = parse_oniom_route(route)
    match = re.search(r"oniom\(", route, re.IGNORECASE)
    if not specs or not match:
        return route, ""
    depth = 0
    end = None
    for pos in range(match.end() - 1, len(route)):
        if route[pos] == "(":
            depth += 1
        elif route[pos] == ")":
            depth -= 1
            if depth == 0:
                end = pos + 1
                break
    if end is None:
        return route, ""
    options = ""
    if end < len(route) and route[end] == "=":
        depth = 0
        stop = end + 1
        while stop < len(route):
            ch = route[stop]
            if ch == "(":
                depth += 1
            elif ch == ")":
                depth -= 1
            elif ch.isspace() and depth <= 0:
                break
            stop += 1
        options = route[end + 1 : stop]
        end = stop
    plain = route[: match.start()] + specs[0] + route[end:]
    return plain, options


def format_charge_mult_line(real, model_high, model_low=None):
    """Format the three charge/multiplicity pairs of a two-layer job.

    real and model_high are (charge, multiplicity) pairs; model_low
    defaults to model_high, matching Gaussian's own defaulting rule.
    """
    if model_low is None:
        model_low = model_high
    pairs = (real, model_high, model_low)
    return " ".join(f"{int(c)} {int(m)}" for c, m in pairs)


def format_charge_mult_line_3(real, intermediate, model):
    """Format the six charge/multiplicity pairs of a three-layer job.

    real, intermediate (High + Medium) and model (High) are (charge,
    multiplicity) pairs. Each system is written at every level it is
    computed with: real-low, intermediate-medium, intermediate-low,
    model-high, model-medium, model-low.
    """
    pairs = (real, intermediate, intermediate, model, model, model)
    return " ".join(f"{int(c)} {int(m)}" for c, m in pairs)


def parse_charge_mult_pairs(line):
    """Parse a charge/multiplicity line into a list of (charge, mult)."""
    tokens = re.sub(r"[,/]", " ", line).split()
    if not tokens or len(tokens) % 2:
        return None
    try:
        values = [int(t) for t in tokens]
    except ValueError:
        return None
    return [(values[i], values[i + 1]) for i in range(0, len(values), 2)]


def expand_charge_mult_pairs(pairs, three_layer):
    """(real, intermediate, model, exact) from the pairs a file gives.

    Omitted pairs default as Gaussian documents. exact is False when one
    system has different pairs at different levels, or an S-value job gives
    more of them: the panel holds one pair per system.
    """
    real = pairs[0]
    first = pairs[1] if len(pairs) > 1 else real
    third = pairs[2] if len(pairs) > 2 else first
    if not three_layer:
        return real, first, first, third == first and len(pairs) <= 3
    model = pairs[3] if len(pairs) > 3 else first
    medium = pairs[4] if len(pairs) > 4 else model
    low = pairs[5] if len(pairs) > 5 else medium
    exact = third == first and model == medium == low and len(pairs) <= 6
    return real, first, model, exact


_LAYER_TOKEN_RE = re.compile(r"^(H|M|L|High|Medium|Low)$", re.IGNORECASE)
_LAYER_CANON = {"h": "H", "high": "H", "m": "M", "medium": "M", "l": "L", "low": "L"}


def parse_coord_suffix(line):
    """Split a coordinate line into (base_line, layer, link).

    layer is "H"/"M"/"L" or None when the line carries no layer
    suffix. link is (link_atom, bonded_to_1based) or None. Lines that
    do not look like Cartesian coordinates are returned unchanged.
    """
    parts = line.split()
    if len(parts) < 5:
        return line, None, None
    try:
        [float(v) for v in parts[1:4]]
    except ValueError:
        # A freeze code may sit between the symbol and the coordinates.
        if len(parts) >= 6:
            try:
                [float(v) for v in parts[2:5]]
            except ValueError:
                return line, None, None
        else:
            return line, None, None
    # Locate the layer token among the trailing fields.
    layer = None
    layer_pos = None
    for offset, token in enumerate(parts):
        if offset < 4:
            continue
        if _LAYER_TOKEN_RE.match(token):
            layer = _LAYER_CANON[token.lower()]
            layer_pos = offset
            break
    if layer is None:
        return line, None, None
    base = " ".join(parts[:layer_pos])
    link = None
    trailing = parts[layer_pos + 1 :]
    if len(trailing) >= 2 and trailing[1].isdigit():
        link = (trailing[0], int(trailing[1]))
    return base, layer, link


def decorate_coord_lines(coord_lines, layers, links):
    """Append ONIOM layer letters (and link specs) to coordinate lines.

    layers maps atom index -> "H"/"M"/"L" (atoms missing from the map
    default to "L"); links maps atom index -> 1-based bonded-to index
    for an H link atom, as produced by link_specs().
    """
    decorated = []
    for idx, line in enumerate(coord_lines):
        layer = layers.get(idx, LAYER_LOW)
        suffix = f" {layer}"
        if idx in links:
            suffix += f" H {links[idx]}"
        decorated.append(line + suffix)
    return decorated
