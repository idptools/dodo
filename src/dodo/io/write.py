"""PDB writing.

Why this module is treated as regression-critical
-------------------------------------------------
DODO's product is a picture. Everything it computes reaches the user through a written
file, so a defect here erases the value of everything upstream. Both previous writers
had defects of exactly that kind:

* Neither emitted ``CONECT`` records. The CA-CA virtual bond is 3.80 A
  (:data:`~dodo.constants.CA_CA_BOND_LENGTH`), which is beyond the automatic
  bond-detection cutoff in VMD and PyMOL, so a rebuilt CA-only IDR loaded as a cloud of
  disconnected dots. That is the entire deliverable, lost at the last step.
* Both got the atom-name columns wrong, in opposite directions. v1 right-justified the
  name from column 13 and wrote no element column, so ``CA`` landed in columns 13-14 and
  MDTraj read a 912-residue CA trace as 912 *calcium* atoms.
  ``tests/data/structures/testing_translation.pdb`` is v1 output and still shows it.
* The multi-model writer's entire body was ``pass``.
* ``os.path.dirname("out.pdb")`` is ``""``, which the v1 directory check rejected, so a
  bare relative filename could not be written at all.
* ``float(monomer.occupancy)`` crashed when occupancy was absent.

Each of those has a named test in ``tests/unit/test_io_write.py``.
"""

from __future__ import annotations

import contextlib
import gzip
import string
import zlib
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..constants import (
    BACKBONE_ATOMS,
    BETA_DISORDERED,
    BETA_FOLDED,
    C_N_PEPTIDE_BOND_LENGTH,
    CA_CA_BOND_LENGTH,
    MAX_PDB_ATOM_SERIAL,
    MAX_PDB_RESIDUE_NUMBER,
    ONE_TO_THREE,
    RESIDUES_PER_SEQRES_LINE,
    THREE_TO_ONE,
)
from ..exceptions import (
    EmptyStructureError,
    GeometryError,
    InvalidParameterError,
    InvalidRegionError,
    StructureFileError,
)
from ..structure import DomainKind, Structure

__all__ = [
    "structure_to_pdb_lines",
    "write_pdb",
]

# ---------------------------------------------------------------------------
# Format limits and local tuning knobs
#
# Nothing here duplicates constants.py: these are properties of the PDB record
# format itself, or values derived from constants.py.
# ---------------------------------------------------------------------------

#: Field widths, derived from the format limits declared in constants.py so the two
#: cannot drift apart.
_SERIAL_WIDTH: int = len(str(MAX_PDB_ATOM_SERIAL))
_RESSEQ_WIDTH: int = len(str(MAX_PDB_RESIDUE_NUMBER))

#: Range of the ``%8.3f`` coordinate fields. Outside this the field overflows into its
#: neighbour and every column after it shifts, which is how a writer produces a file
#: that loads without error and is wrong.
_COORD_MIN: float = -999.999
_COORD_MAX: float = 9999.999

#: Range of the ``%6.2f`` occupancy and B-factor fields.
_REAL_MIN: float = -99.99
_REAL_MAX: float = 999.99

#: Defaults for missing occupancy / B-factor, matching what every PDB-writing tool
#: emits for "no information".
_DEFAULT_OCCUPANCY: float = 1.00
_DEFAULT_B_FACTOR: float = 0.00

#: Largest CA(i)-CA(i+1) separation that still gets a CONECT record, in Angstroms.
#:
_MAX_BONDED_CA_CA_DISTANCE: float = 1.3 * CA_CA_BOND_LENGTH

#: Largest C(i)-N(i+1) separation that counts as a peptide bond, in Angstroms. Used only
#: at junctions where a CA is missing, so the CA test cannot be applied.
_MAX_BONDED_C_N_DISTANCE: float = 1.5 * C_N_PEPTIDE_BOND_LENGTH

#: Bonded partners per CONECT record, per the PDB specification.
_CONECT_PARTNERS_PER_LINE: int = 4

#: Chain identifiers available for the single character the PDB format allows, used when
#: a structure carries multi-character mmCIF-style ids that will not fit.
_CHAIN_ID_POOL: str = string.ascii_uppercase + string.ascii_lowercase + string.digits

_HYBRID36_DIGITS_UPPER: str = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
_HYBRID36_DIGITS_LOWER: str = _HYBRID36_DIGITS_UPPER.lower()

#: Names in :data:`~dodo.constants.THREE_TO_ONE` under which a force field writes a *standard*
#: residue in a particular protonation or bonding state. They are not modifications: Amber and
#: CHARMM put them in ATOM records and expect to read them back there. Kept here, not derived,
#: because the table cannot tell ``HIE`` (histidine, as Amber spells it) from ``NEP``
#: (phosphohistidine): both map to ``H``. ``test_io_write.py::TestResidueClassification`` fails
#: if the table gains a name this module would class wrongly.
_FORCE_FIELD_STANDARD_NAMES: frozenset[str] = frozenset(
    {"HID", "HIE", "HIP", "HSD", "HSE", "HSP", "CYX", "CYM", "ASH", "GLH", "LYN"}
)


def _is_standard_residue(name: str) -> bool:
    """Whether a residue is a standard one, under its own name or a force field's: an ATOM record.

    The format's rule is that ATOM is for the standard residues and HETATM for everything else,
    modified residues inside a chain included -- selenomethionine is HETATM in every deposited
    file. A name is standard when it is the name its one-letter code stands for (``ALA`` for
    ``A``; ``SEC``, ``PYL`` and ``UNK`` have no other), or a force field's name for one.

    The writers used to ask only whether the name was in the table, so every modified residue
    in it -- MSE, SEP, TPO -- went out as ATOM while one outside it went out as HETATM: the
    record type said which residues DODO happened to have a letter for.
    """
    letter = THREE_TO_ONE.get(name)
    if letter is None:
        return False
    return name in _FORCE_FIELD_STANDARD_NAMES or ONE_TO_THREE.get(letter, name) == name


def _standard_parent(name: str) -> str:
    """Return the standard residue a modified residue is a modification of, or ``""`` if unknown.

    ``MSE`` -> ``MET``, ``KCX`` -> ``LYS``: the residue its one-letter code stands for. A name
    DODO has no letter for has no parent DODO can state, and gets none.
    """
    letter = THREE_TO_ONE.get(name)
    return "" if letter is None else ONE_TO_THREE.get(letter, "")


# ---------------------------------------------------------------------------
# Field encoding
# ---------------------------------------------------------------------------


def _encode_pure(digits: str, value: int) -> str:
    """Encode a non-negative integer in the base implied by ``digits``."""
    if value == 0:
        return digits[0]
    base = len(digits)
    out: list[str] = []
    while value:
        value, remainder = divmod(value, base)
        out.append(digits[remainder])
    return "".join(reversed(out))


def _hybrid36(value: int, width: int, max_decimal: int) -> str:
    """Encode ``value`` in ``width`` columns, using hybrid-36 above ``max_decimal``.

    Hybrid-36 is the encoding real PDB files use once the decimal field is exhausted:
    the value stays decimal while it fits, then switches to upper-case base-36 and
    finally to lower-case base-36. It is what wwPDB tools, cctbx and MDTraj all read
    back, so it is the only honest way to write a structure larger than the format's
    nominal limit.

    Parameters
    ----------
    value
        The number to encode.
    width
        Field width in columns.
    max_decimal
        Largest value written in plain decimal, from :mod:`dodo.constants`.

    Returns
    -------
    str
        Exactly ``width`` characters.

    Raises
    ------
    StructureFileError
        If the value cannot be represented at all. Raising beats writing a field that
        overflows into its neighbour, which shifts every column after it.
    """
    if 1 - 10 ** (width - 1) <= value <= max_decimal:
        return f"{value:{width}d}"
    shifted = value - (max_decimal + 1)
    span = 26 * 36 ** (width - 1)
    offset = 10 * 36 ** (width - 1)
    if 0 <= shifted < span:
        return _encode_pure(_HYBRID36_DIGITS_UPPER, shifted + offset)
    shifted -= span
    if 0 <= shifted < span:
        return _encode_pure(_HYBRID36_DIGITS_LOWER, shifted + offset)
    raise StructureFileError(
        f"{value} cannot be written in a {width}-column PDB field, even with "
        f"hybrid-36 encoding. Refusing to write a corrupt file."
    )


def _format_atom_name(name: str, element: str) -> str:
    """Format an atom name into columns 13-16 (4 characters, no padding removed).

    The rule, and it is the one both previous writers got wrong in opposite directions:
    the *element symbol* is right-justified in columns 13-14 and the rest of the name
    follows. In practice that means a 1-3 character name on a one-letter element starts
    in column 14 (``" CA "``, ``" N  "``, ``" OD1"``), a 4-character name starts in
    column 13 (``"HD11"``), and a two-letter element starts in column 13 too
    (``"SE  "`` for selenomethionine, ``"ZN  "`` for a zinc ion -- both appear in the
    EM assemblies DODO passes through). Viewers infer the element from these columns,
    which is why v1's right-justified ``"CA"`` loaded as calcium.
    """
    name = name.strip()
    element = element.strip().upper()
    if len(name) >= 4:
        return name[:4]
    if len(element) == 2 and name.upper().startswith(element):
        return name.ljust(4)
    return " " + name.ljust(3)


def _format_real(value: float, default: float) -> tuple[str, bool]:
    """Format an occupancy or B-factor into a 6-column ``%6.2f`` field.

    Returns the formatted field and whether the value had to be substituted or clamped,
    so the caller can record that rather than let it pass unremarked.
    """
    substituted = False
    if not np.isfinite(value):
        # A Structure built from a file with no occupancy column carries NaN here.
        # v1 called float(None) and crashed; writing the conventional default is right,
        # but it is still a substitution and the caller says so.
        value = default
        substituted = True
    if value < _REAL_MIN or value > _REAL_MAX:
        value = min(max(value, _REAL_MIN), _REAL_MAX)
        substituted = True
    return f"{value:6.2f}", substituted


# ---------------------------------------------------------------------------
# Per-structure preparation
# ---------------------------------------------------------------------------


def _note(structure: Structure, message: str) -> None:
    """Record an anomaly on the structure, without duplicating it across frames."""
    if message not in structure.notes:
        structure.notes.append(message)


def _fits_the_chain_id_column(chain_id: str) -> bool:
    """Whether ``chain_id`` can be written in the PDB chain-id column as it stands.

    One printable ASCII character. A blank id is not one character and so does not fit,
    which is why an unset id gets a generated one.
    """
    return len(chain_id) == 1 and chain_id.isascii() and chain_id.isprintable()


def _chain_ids(structure: Structure) -> list[str]:
    """Return one single-character PDB chain id per chain index.

    mmCIF chain ids can be several characters (``"AAA"``); PDB has exactly one column.
    Rather than truncate and silently merge two chains, every id that does not fit is given
    a single character no other chain uses, and the mapping is recorded.

    Ids that already fit are left exactly as they are. Renumbering the whole set from ``A``
    -- which this used to do whenever any one id needed replacing -- renamed chains that
    needed nothing: with chains ``B``, ``A``, ``AA`` the output called the input's ``B``
    chain ``A`` and its ``A`` chain ``B``, so "chain A" in the file DODO wrote was not chain
    A of the file it read.

    The column also has to hold one *printable ASCII* character: PDB is an ASCII
    format, and an mmCIF ``label_asym_id`` is not guaranteed to be. A one-character
    non-ASCII id therefore gets remapped too, rather than travelling all the way down
    to the encoder and surfacing as a ``UnicodeEncodeError`` from a module whose
    contract is that everything it cannot represent raises
    :class:`~dodo.exceptions.StructureFileError`.
    """
    n_chains = int(structure.chain_index.max()) + 1 if structure.n_residues else 0
    raw = [
        structure.chains[i].chain_id if i < len(structure.chains) else "" for i in range(n_chains)
    ]
    if len(structure.chains) < n_chains:
        _note(
            structure,
            f"chain_index refers to {n_chains} chains but only {len(structure.chains)} "
            f"Chain views exist; the remaining chains were given generated ids.",
        )
    fits = [_fits_the_chain_id_column(chain_id) for chain_id in raw]
    if all(fits):
        return raw

    taken = {chain_id for chain_id, ok in zip(raw, fits, strict=True) if ok}
    free = [character for character in _CHAIN_ID_POOL if character not in taken]
    n_unfit = fits.count(False)
    if n_unfit > len(free):
        raise StructureFileError(
            f"This structure has {n_unfit} chains with ids that do not fit the PDB "
            f"format's single chain-id column, and only {len(free)} of the "
            f"{len(_CHAIN_ID_POOL)} single-character ids are not already in use. Write "
            f"mmCIF instead."
        )
    spare = iter(free)
    remapped = [chain_id if ok else next(spare) for chain_id, ok in zip(raw, fits, strict=True)]
    changed = ", ".join(
        f"{old or '(unset)'}->{new}" for old, new in zip(raw, remapped, strict=True) if old != new
    )
    _note(
        structure,
        f"Chain ids were remapped to the single printable ASCII character the PDB "
        f"chain-id column holds: {changed}.",
    )
    return remapped


def _residue_b_factors(structure: Structure, *, annotate_regions: bool) -> np.ndarray:
    """Return the per-residue B-factor column to write.

    With ``annotate_regions``, the column is replaced by the region annotation. Note
    the polarity, which is the one thing about this feature people get wrong: folded is
    :data:`~dodo.constants.BETA_FOLDED` (100) and disordered is
    :data:`~dodo.constants.BETA_DISORDERED` (0), so colouring by B-factor lights up the
    folded core. v1's docstrings claimed the reverse in three places; its code did this.

    Rebuildable loops inside a folded domain are annotated as disordered. They are
    rebuilt geometry, not folded core, and the point of the annotation is to show which
    coordinates DODO generated.
    """
    if not annotate_regions:
        return structure.b_factor

    domains = structure.domains
    if not domains:
        raise InvalidRegionError(
            "annotate_regions=True but this structure has no domains assigned, so "
            "there is nothing to annotate. Identify regions first."
        )
    values = np.full(structure.n_residues, np.nan, dtype=np.float64)
    for domain in domains:
        values[domain.span.slice] = (
            BETA_FOLDED if domain.kind is DomainKind.FOLDED else BETA_DISORDERED
        )
        for loop in domain.loops:
            values[loop.slice] = BETA_DISORDERED
    unassigned = np.flatnonzero(~np.isfinite(values))
    if unassigned.size:
        values[unassigned] = BETA_DISORDERED
        _note(
            structure,
            f"annotate_regions: {unassigned.size} residue(s) belong to no domain "
            f"(first is {structure.residue_label(int(unassigned[0]))}); they were "
            f"written as disordered.",
        )
    return values


def _elements(structure: Structure) -> np.ndarray:
    """Return the element symbol per atom, inferring any that are missing."""
    element = structure.element
    missing = np.flatnonzero(element == "")
    if missing.size == 0:
        return element
    filled: np.ndarray = element.copy()
    for index in missing:
        name = str(structure.atom_name[index]).strip()
        guess = next((char for char in name if char.isalpha()), "")
        filled[index] = guess.upper()
    _note(
        structure,
        f"{missing.size} atom(s) had no element symbol; it was inferred from the atom "
        f"name so viewers do not have to guess. Check the input file.",
    )
    return filled


def _selected_atom_indices(structure: Structure, *, ca_only: bool) -> np.ndarray:
    """Return the indices of the atoms to write, in file order.

    ``ca_only`` means *exactly one alpha carbon per residue*, and specifically the same
    atom :attr:`~dodo.structure.Structure.ca_indices` resolves to, so the file agrees
    with every geometric calculation DODO runs on the same structure. Two things follow,
    and both are recorded rather than passed over:

    * A residue with no CA -- a ligand, a water, an incomplete residue -- is omitted.
    * A residue carrying *more than one* CA contributes only one. This is reachable
      through DODO's own reader, which keeps a blank-altLoc CA alongside an altLoc-'A'
      CA. Writing both would emit an atom that no CONECT record can reach, i.e. exactly
      the disconnected dot this module exists to prevent.

    The accounting used to compute ``n_residues - n_selected`` and call the result
    "residues with no CA", which reported "omitted -1 residue(s)" for the duplicate case
    and never mentioned the duplicate at all.
    """
    if not ca_only:
        return np.arange(structure.n_atoms, dtype=np.int64)
    ca_atoms = np.flatnonzero(structure.atom_name == "CA").astype(np.int64)
    if ca_atoms.size == 0:
        raise EmptyStructureError(
            f"ca_only=True but this structure has no CA atoms (source: {structure.source!r})."
        )
    residue_of_ca = structure.residue_index[ca_atoms]
    # Last CA wins, which is what Structure.ca_indices does with the same assignment.
    chosen = np.full(structure.n_residues, -1, dtype=np.int64)
    chosen[residue_of_ca] = ca_atoms
    selected: np.ndarray = chosen[chosen >= 0]

    per_residue = np.bincount(residue_of_ca, minlength=structure.n_residues)
    missing = np.flatnonzero(per_residue == 0)
    if missing.size:
        _note(
            structure,
            f"ca_only=True omitted {missing.size} residue(s) that have no CA atom "
            f"(ligands, waters or incomplete residues); the first is "
            f"{structure.residue_label(int(missing[0]))}.",
        )
    crowded = np.flatnonzero(per_residue > 1)
    if crowded.size:
        extra = int(per_residue[crowded].sum()) - int(crowded.size)
        _note(
            structure,
            f"ca_only=True writes exactly one CA per residue, the one "
            f"Structure.ca_indices resolves to: {crowded.size} residue(s) carry more "
            f"than one CA atom (the first is "
            f"{structure.residue_label(int(crowded[0]))}), so {extra} CA atom(s) were "
            f"not written. This usually means unresolved alternate conformers.",
        )
    return selected


def _check_coordinates(structure: Structure, atom_indices: np.ndarray) -> None:
    """Reject coordinates the ``%8.3f`` fields cannot represent.

    Both failure modes here produce a file that loads without complaint and is wrong,
    so both raise. Non-finite coordinates in particular were a real v1 output: its
    samplers returned NaN on failure and the writer wrote it.
    """
    coords = structure.xyz[atom_indices]
    bad = np.flatnonzero(~np.isfinite(coords).all(axis=1))
    if bad.size:
        first = int(atom_indices[bad[0]])
        raise GeometryError(
            f"{bad.size} atom(s) have non-finite coordinates and cannot be written; "
            f"the first is atom {first} of residue "
            f"{structure.residue_label(int(structure.residue_index[first]))}."
        )
    out_of_range = np.flatnonzero(((coords < _COORD_MIN) | (coords > _COORD_MAX)).any(axis=1))
    if out_of_range.size:
        first = int(atom_indices[out_of_range[0]])
        raise StructureFileError(
            f"{out_of_range.size} atom(s) lie outside the range the PDB coordinate "
            f"fields can represent ({_COORD_MIN} to {_COORD_MAX} A); the first is atom "
            f"{first} of residue "
            f"{structure.residue_label(int(structure.residue_index[first]))}. "
            f"Translate the structure toward the origin, or write mmCIF."
        )


def _ter_line(serial: int, residue_field: str) -> str:
    """Render a TER record.

    TER consumes an atom serial number, per the specification, which is why CONECT
    reads serials out of :attr:`_Layout.serials` instead of recomputing them.
    """
    ter = f"TER   {_hybrid36(serial, _SERIAL_WIDTH, MAX_PDB_ATOM_SERIAL)}      {residue_field}"
    # The insertion-code column is the last one and is usually blank; do not leave it as
    # trailing whitespace.
    return ter.rstrip()


@dataclass(frozen=True, slots=True)
class _Layout:
    """The written atom block, plus what CONECT and SEQRES generation needs from it."""

    #: ATOM/HETATM/TER lines, in output order.
    atom_lines: list[str]
    #: Indices into the structure's atom arrays, one per written atom.
    atom_indices: np.ndarray
    #: PDB serial number actually written for each entry of ``atom_indices``. Not simply
    #: ``i + 1``: TER records consume a serial, so CONECT must read them from here.
    serials: np.ndarray
    #: Single-character chain id per chain index.
    chain_ids: list[str]
    #: Boolean mask over residues, ``True`` where the residue contributed at least one
    #: atom to ``atom_lines``. Everything derived from the atom block -- SEQRES, the
    #: range checks, the substitution accounting -- is restricted to these, so a residue
    #: that is not in the file cannot fail the write or be reported as written.
    written_residues: np.ndarray


def _layout(structure: Structure, *, ca_only: bool, annotate_regions: bool) -> _Layout:
    """Build the ATOM/TER block for one structure."""
    atom_indices = _selected_atom_indices(structure, ca_only=ca_only)
    _check_coordinates(structure, atom_indices)

    chain_ids = _chain_ids(structure)
    b_factor = _residue_b_factors(structure, annotate_regions=annotate_regions)
    element = _elements(structure)

    xyz = structure.xyz
    atom_name = structure.atom_name
    residue_index = structure.residue_index
    residue_name = structure.residue_name
    insertion_code = structure.insertion_code
    occupancy = structure.occupancy
    chain_index = structure.chain_index

    # Only the residues that actually reach the file are formatted or range-checked.
    # Doing this for every residue meant a ligand with an unrepresentable residue number
    # aborted a perfectly valid CA-trace write, and occupancy substitutions were counted
    # and reported for residues that never appeared in the output.
    written_residues = np.zeros(structure.n_residues, dtype=bool)
    written_residues[residue_index[atom_indices]] = True

    # Residue-level fields are formatted once per residue rather than once per atom;
    # on a 61,511-atom EM assembly that is the difference between comfortable and not.
    residue_fields: list[str] = []
    for i in range(structure.n_residues):
        if not written_residues[i]:
            residue_fields.append("")
            continue
        name = str(residue_name[i])
        chain_char = chain_ids[int(chain_index[i])]
        resseq = _hybrid36(int(structure.residue_number[i]), _RESSEQ_WIDTH, MAX_PDB_RESIDUE_NUMBER)
        icode = (str(insertion_code[i]) or " ")[:1]
        residue_fields.append(f"{name:>3} {chain_char}{resseq}{icode}")
    record_names = [
        "ATOM  " if _is_standard_residue(str(name)) else "HETATM" for name in structure.residue_name
    ]

    occupancy_fields: list[str] = []
    b_factor_fields: list[str] = []
    substitutions = 0
    for i in range(structure.n_residues):
        if not written_residues[i]:
            occupancy_fields.append("")
            b_factor_fields.append("")
            continue
        occ_field, occ_sub = _format_real(float(occupancy[i]), _DEFAULT_OCCUPANCY)
        b_field, b_sub = _format_real(float(b_factor[i]), _DEFAULT_B_FACTOR)
        occupancy_fields.append(occ_field)
        b_factor_fields.append(b_field)
        substitutions += int(occ_sub) + int(b_sub)
    if substitutions:
        _note(
            structure,
            f"{substitutions} occupancy/B-factor value(s) were missing or outside the "
            f"range the PDB {_REAL_MIN} to {_REAL_MAX} field can hold; defaults "
            f"({_DEFAULT_OCCUPANCY:.2f} / {_DEFAULT_B_FACTOR:.2f}) or clamped values "
            f"were written.",
        )

    lines: list[str] = []
    serials = np.zeros(atom_indices.size, dtype=np.int64)
    serial = 1
    previous_chain = -1
    previous_residue = -1
    for position, atom in enumerate(atom_indices):
        atom = int(atom)
        residue = int(residue_index[atom])
        chain = int(chain_index[residue])
        if previous_chain != -1 and chain != previous_chain:
            lines.append(_ter_line(serial, residue_fields[previous_residue]))
            serial += 1
        x, y, z = xyz[atom]
        lines.append(
            f"{record_names[residue]}"
            f"{_hybrid36(serial, _SERIAL_WIDTH, MAX_PDB_ATOM_SERIAL)} "
            f"{_format_atom_name(str(atom_name[atom]), str(element[atom]))} "
            f"{residue_fields[residue]}   "
            f"{x:8.3f}{y:8.3f}{z:8.3f}"
            f"{occupancy_fields[residue]}{b_factor_fields[residue]}"
            f"          {str(element[atom])[:2]:>2}"
        )
        serials[position] = serial
        serial += 1
        previous_chain = chain
        previous_residue = residue
    if previous_residue != -1:
        lines.append(_ter_line(serial, residue_fields[previous_residue]))

    return _Layout(
        atom_lines=lines,
        atom_indices=atom_indices,
        serials=serials,
        chain_ids=chain_ids,
        written_residues=written_residues,
    )


# ---------------------------------------------------------------------------
# CONECT
# ---------------------------------------------------------------------------


def _backbone_positions(structure: Structure, atom_indices: np.ndarray) -> dict[str, np.ndarray]:
    """Locate each residue's backbone atoms as positions within the written atoms.

    ``atom_indices`` are the structure atoms actually written, in output order (a
    :class:`_Layout`'s ``atom_indices``); a returned position indexes into *that* array.
    Taking the indices directly rather than a whole ``_Layout`` is what lets the mmCIF
    writer share this connectivity logic without first building a PDB atom block.

    ``-1`` means the residue does not have that atom, which is the normal case for a
    CA-only structure and for the incomplete terminal residues real files contain.

    A residue can also carry the *same* backbone name twice -- unresolved alternate
    conformers, which DODO's own reader preserves. Only one of them can hold the
    residue's backbone connectivity, so the others are written with no connectivity
    record at all and render as isolated dots. That is recorded, because an unbonded atom
    in the output is precisely the failure this module exists to prevent.
    """
    names = structure.atom_name[atom_indices]
    residues = structure.residue_index[atom_indices]
    positions: dict[str, np.ndarray] = {}
    repeated = 0
    first_repeat = -1
    for name in BACKBONE_ATOMS:
        found = np.full(structure.n_residues, -1, dtype=np.int64)
        selected = np.flatnonzero(names == name)
        found[residues[selected]] = selected
        positions[name] = found
        counts = np.bincount(residues[selected], minlength=structure.n_residues)
        crowded = np.flatnonzero(counts > 1)
        if crowded.size:
            repeated += int(counts[crowded].sum()) - int(crowded.size)
            first = int(crowded[0])
            first_repeat = first if first_repeat < 0 else min(first_repeat, first)
    if repeated:
        _note(
            structure,
            f"{repeated} atom(s) repeat a backbone atom name within their own residue "
            f"(the first such residue is {structure.residue_label(first_repeat)}). Only "
            f"one atom of each backbone name per residue can carry the backbone "
            f"connectivity, so the repeats were written with no CONECT record and will "
            f"render as isolated dots. Resolve the alternate conformers, or write with "
            f"ca_only=True.",
        )
    return positions


def _bonds(
    structure: Structure,
    atom_indices: np.ndarray,
    bonded_to_next: np.ndarray | Sequence[bool] | None = None,
) -> list[tuple[int, int]]:
    """List bonds as pairs of positions within the written atoms.

    ``atom_indices`` are the structure atoms actually written, in output order; each
    returned pair indexes into that array. The mmCIF writer reuses this so its
    connectivity records describe exactly the bonds the PDB writer's CONECT records do.

    Intra-residue N-CA, CA-C and C-O wherever both atoms are present, plus one bond per
    residue junction. Whether a junction is bonded is decided from the CA-CA separation
    where both alpha carbons exist, and from the C-N separation otherwise: the CA-CA
    virtual bond is the one distance every DODO structure has and the one the geometry
    engines constrain, so it is the more reliable test. What gets *written* is the
    peptide C-N bond when both atoms are present, and the CA-CA virtual bond when they
    are not -- the CA-only case, which is DODO's main output and the one where a missing
    CONECT record turns a rebuilt IDR into disconnected dots.

    A CA-CA record is deliberately *not* added on top of a real peptide bond: it would
    draw a spurious 3.8 A bond across every peptide unit in an all-atom model.

    ``bonded_to_next`` replaces the distance test with the caller's knowledge: ``n_residues - 1``
    booleans, true where a residue is bonded to the one after it. One set of coordinates is a
    poor witness for a file of many models -- a bond stretched past the cutoff in the first
    model alone used to go unrecorded for every model. Which atoms are joined, and the rule that
    nothing is bonded across chains, are as above.
    """
    known: np.ndarray | None = None
    if bonded_to_next is not None:
        known = np.asarray(bonded_to_next)
        if known.shape != (max(structure.n_residues - 1, 0),) or known.dtype != np.bool_:
            raise InvalidParameterError(
                f"bonded_to_next must be {max(structure.n_residues - 1, 0)} booleans, one for "
                f"each residue but the last of the {structure.n_residues} in the structure "
                f"(True where it is bonded to the next); got "
                f"{known.dtype} of shape {known.shape}."
            )
    positions = _backbone_positions(structure, atom_indices)
    xyz = structure.xyz[atom_indices]
    bonds: list[tuple[int, int]] = []

    for first, second in (("N", "CA"), ("CA", "C"), ("C", "O")):
        left, right = positions[first], positions[second]
        both = np.flatnonzero((left >= 0) & (right >= 0))
        bonds.extend((int(left[i]), int(right[i])) for i in both)

    chain_index = structure.chain_index
    ca, carbon, nitrogen = positions["CA"], positions["C"], positions["N"]
    for residue in range(structure.n_residues - 1):
        nxt = residue + 1
        if chain_index[residue] != chain_index[nxt]:
            continue  # never bond across a chain break
        has_peptide = carbon[residue] >= 0 and nitrogen[nxt] >= 0
        if known is not None:
            if not (has_peptide or (ca[residue] >= 0 and ca[nxt] >= 0)):
                continue  # nothing written for either residue that could carry the bond
            bonded = bool(known[residue])
        elif ca[residue] >= 0 and ca[nxt] >= 0:
            separation = float(np.linalg.norm(xyz[ca[residue]] - xyz[ca[nxt]]))
            bonded = separation <= _MAX_BONDED_CA_CA_DISTANCE
        elif has_peptide:
            separation = float(np.linalg.norm(xyz[carbon[residue]] - xyz[nitrogen[nxt]]))
            bonded = separation <= _MAX_BONDED_C_N_DISTANCE
        else:
            continue
        if not bonded:
            continue
        if has_peptide:
            bonds.append((int(carbon[residue]), int(nitrogen[nxt])))
        else:
            bonds.append((int(ca[residue]), int(ca[nxt])))
    return bonds


def _conect_lines(
    structure: Structure,
    layout: _Layout,
    bonded_to_next: np.ndarray | Sequence[bool] | None = None,
) -> list[str]:
    """Render CONECT records for one structure's written atoms.

    Each bond is listed once, from the lower serial, up to
    :data:`_CONECT_PARTNERS_PER_LINE` partners per record with continuation records
    beyond that. Every viewer DODO targets accepts single-direction CONECT.
    """
    serials = layout.serials
    partners: dict[int, list[int]] = {}
    for left, right in _bonds(structure, layout.atom_indices, bonded_to_next):
        low, high = sorted((int(serials[left]), int(serials[right])))
        partners.setdefault(low, []).append(high)

    lines: list[str] = []
    for serial in sorted(partners):
        bonded = sorted(partners[serial])
        origin = _hybrid36(serial, _SERIAL_WIDTH, MAX_PDB_ATOM_SERIAL)
        for start in range(0, len(bonded), _CONECT_PARTNERS_PER_LINE):
            chunk = bonded[start : start + _CONECT_PARTNERS_PER_LINE]
            fields = "".join(_hybrid36(p, _SERIAL_WIDTH, MAX_PDB_ATOM_SERIAL) for p in chunk)
            lines.append(f"CONECT{origin}{fields}")
    return lines


# ---------------------------------------------------------------------------
# Header records
# ---------------------------------------------------------------------------


def _cryst1_line(box: tuple[float, float, float]) -> str:
    """Render a CRYST1 record for an orthorhombic P 1 cell.

    DODO does not do periodic boundaries; this exists because some viewers want the
    record present, which is why the default is to write no CRYST1 at all. Callers who
    want the record but have no cell in mind pass
    :data:`~dodo.constants.DEFAULT_BOX_DIMENSIONS`.
    """
    a, b, c = box
    for length in (a, b, c):
        if not np.isfinite(length) or length <= 0:
            raise GeometryError(f"CRYST1 box dimensions must be positive and finite, got {box!r}.")
    return f"CRYST1{a:9.3f}{b:9.3f}{c:9.3f}{90.0:7.2f}{90.0:7.2f}{90.0:7.2f} {'P 1':<11}{1:>4}"


def _seqres_lines(structure: Structure, layout: _Layout) -> list[str]:
    """Render SEQRES records, :data:`~dodo.constants.RESIDUES_PER_SEQRES_LINE` per line.

    These describe the residues actually written to this file, not
    :attr:`~dodo.structure.Chain.full_sequence` and not the residues a ``ca_only`` pass
    left out. A SEQRES block listing residues the ATOM records do not contain would
    disagree with the coordinates in its own file, and readers that trust SEQRES would
    then report residues no reader of the coordinates can find.

    Grouping is by *written chain id*, not by run of ``chain_index``. Both DODO readers
    deliberately preserve interleaved records as separate chains, so one chain id can
    cover several runs of residues; a block per run emitted two ``serNum``-1 blocks with
    the same chainID, each declaring only its own run's ``numRes``, which is the same
    contradiction stated a different way. The PDB format cannot express one chain id
    twice, so the runs are concatenated in the order they are written and the merge is
    recorded.
    """
    chain_index = structure.chain_index
    order: list[str] = []
    names_by_chain: dict[str, list[str]] = {}
    runs_by_chain: dict[str, int] = {}
    previous: str | None = None
    for residue in range(structure.n_residues):
        if not layout.written_residues[residue]:
            continue
        chain = layout.chain_ids[int(chain_index[residue])]
        if chain not in names_by_chain:
            order.append(chain)
            names_by_chain[chain] = []
            runs_by_chain[chain] = 0
        if chain != previous:
            runs_by_chain[chain] += 1
        previous = chain
        names_by_chain[chain].append(str(structure.residue_name[residue]))

    interleaved = [chain for chain in order if runs_by_chain[chain] > 1]
    if interleaved:
        _note(
            structure,
            f"SEQRES: chain id(s) {', '.join(interleaved)} cover more than one run of "
            f"residues, which the single SEQRES chainID column cannot express. Each "
            f"chain's residues were listed in one block, in the order they are written. "
            f"The ATOM records are unchanged.",
        )

    lines: list[str] = []
    for chain in order:
        names = names_by_chain[chain]
        for serial, offset in enumerate(range(0, len(names), RESIDUES_PER_SEQRES_LINE), start=1):
            chunk = names[offset : offset + RESIDUES_PER_SEQRES_LINE]
            residues = " ".join(f"{name:>3}" for name in chunk)
            lines.append(f"SEQRES {serial:>3} {chain} {len(names):>4}  {residues}")
    return lines


def _modres_lines(structure: Structure, layout: _Layout) -> list[str]:
    """Render a MODRES record for each modified residue written as HETATM inside a chain.

    HETATM is the right record for a modified residue and is also the record for a ligand. The
    PDB format's own way of saying which one it is, is MODRES, and DODO's reader takes it at
    its word. Without the record, a modified residue DODO had read and kept could come back
    from DODO's own output as a ligand and be dropped -- a C-terminal one always did.

    Every residue that is not a standard one (:func:`_is_standard_residue`) and has an alpha
    carbon among the atoms written gets a record, whether or not DODO has a one-letter code
    for it: those are the ones the reader can keep. The standard-residue column names the
    residue it is a modification of where DODO knows it (``MSE`` -> ``MET``) and is left blank
    where it does not, because blank claims nothing.
    """
    residue_of_atom = structure.residue_index[layout.atom_indices]
    has_alpha = np.zeros(structure.n_residues, dtype=bool)
    has_alpha[residue_of_atom[structure.atom_name[layout.atom_indices] == "CA"]] = True
    lines: list[str] = []
    for residue in np.flatnonzero(layout.written_residues & has_alpha).tolist():
        name = str(structure.residue_name[residue])
        if _is_standard_residue(name):
            continue
        chain = layout.chain_ids[int(structure.chain_index[residue])]
        resseq = _hybrid36(
            int(structure.residue_number[residue]), _RESSEQ_WIDTH, MAX_PDB_RESIDUE_NUMBER
        )
        icode = (str(structure.insertion_code[residue]) or " ")[:1]
        parent = _standard_parent(name)
        lines.append(f"MODRES      {name:>3} {chain} {resseq}{icode} {parent:>3}  MODIFIED RESIDUE")
    return lines


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------


def structure_to_pdb_lines(
    structure: Structure,
    *,
    conect: bool = True,
    annotate_regions: bool = False,
    ca_only: bool = False,
    box: tuple[float, float, float] | None = None,
    seqres: bool = False,
    model_num: int | None = None,
    bonded_to_next: np.ndarray | Sequence[bool] | None = None,
) -> list[str]:
    """Render one structure as PDB records.

    Parameters
    ----------
    structure
        The structure to render.
    conect
        Emit CONECT records for backbone connectivity. On by default, and it matters:
        the CA-CA virtual bond is 3.80 A, past the automatic bond-detection cutoff in
        VMD and PyMOL, so a CA-only model without CONECT renders as disconnected dots.
    annotate_regions
        Replace the B-factor column with the region annotation: folded residues get
        :data:`~dodo.constants.BETA_FOLDED` (100) and disordered residues
        :data:`~dodo.constants.BETA_DISORDERED` (0), so colouring by B-factor
        highlights the folded core. Rebuildable loops count as disordered.
    ca_only
        Write exactly one alpha carbon per residue and nothing else -- the same atom
        :attr:`~dodo.structure.Structure.ca_indices` resolves to, so the file agrees with
        every geometric calculation DODO runs on the structure. Residues with no CA are
        omitted; residues carrying more than one contribute one. Both are recorded in
        ``structure.notes``.
    box
        Cell dimensions for a CRYST1 record, in Angstroms. ``None`` means no CRYST1.
        Pass :data:`~dodo.constants.DEFAULT_BOX_DIMENSIONS` for the generic box.
    seqres
        Emit SEQRES records for the residues written to this file.
    model_num
        When given, wrap the atom records in ``MODEL``/``ENDMDL``.
    bonded_to_next
        Which residues are bonded to the one after them, as ``n_residues - 1`` booleans, for a
        caller that knows -- :meth:`~dodo.construct.ca_trace.CATraceReport.write` passes the
        segments it built across. ``None``, the default, decides each junction from the
        coordinates, as described under ``conect``; for a multi-model file that means the
        coordinates of the first model. Residues in different chains are never bonded, whatever
        this says.

    Returns
    -------
    list[str]
        Records without trailing newlines. No ``END``: that terminates a *file*, and
        this function renders one structure, which may be one frame of many.

    Raises
    ------
    GeometryError
        If any coordinate is non-finite, or ``box`` is not positive and finite.
    StructureFileError
        If a coordinate, atom serial or residue number cannot be represented in the
        PDB format even with hybrid-36 encoding.
    InvalidRegionError
        If ``annotate_regions`` is requested for a structure with no domains.

    Notes
    -----
    Anomalies that do not prevent writing -- a substituted occupancy, a remapped chain
    id, a residue dropped by ``ca_only`` -- are appended to ``structure.notes`` rather
    than passed over in silence.

    Record order follows the specification: SEQRES and MODRES belong to the
    primary-structure section and CRYST1 to the crystallographic section that follows it, so
    they come first. The same reasoning puts CONECT after ``ENDMDL``. A MODRES record is
    written for each modified residue that goes out as HETATM (see :func:`_modres_lines`).
    """
    layout = _layout(structure, ca_only=ca_only, annotate_regions=annotate_regions)
    # Built before anything is emitted so an invalid box still fails early, emitted after
    # SEQRES so the records land in specification order.
    cryst1 = None if box is None else _cryst1_line(box)
    lines: list[str] = []
    if seqres:
        lines.extend(_seqres_lines(structure, layout))
    lines.extend(_modres_lines(structure, layout))
    if cryst1 is not None:
        lines.append(cryst1)
    if model_num is not None:
        lines.append(f"MODEL     {model_num:>4}")
    lines.extend(layout.atom_lines)
    if model_num is not None:
        lines.append("ENDMDL")
    if conect:
        lines.extend(_conect_lines(structure, layout, bonded_to_next))
    return lines


def write_pdb(
    structure: Structure | Sequence[Structure],
    path: str | Path,
    *,
    conect: bool = True,
    models_as_frames: bool = True,
    annotate_regions: bool = False,
    ca_only: bool = False,
    box: tuple[float, float, float] | None = None,
    seqres: bool = False,
    bonded_to_next: np.ndarray | Sequence[bool] | None = None,
) -> None:
    """Write one or more structures to a PDB file.

    Parameters
    ----------
    structure
        A single :class:`~dodo.structure.Structure`, or a sequence of them.
    path
        Destination file. A bare relative name such as ``"out.pdb"`` works; v1's
        writer rejected it, because ``os.path.dirname("out.pdb")`` is ``""`` and it
        passed that straight to a directory-exists check.
    conect
        Emit CONECT records. See :func:`structure_to_pdb_lines`.
    models_as_frames
        With a sequence of structures: ``True`` writes them as successive
        ``MODEL``/``ENDMDL`` frames of one file, which is what makes the
        pseudo-trajectory output work in a viewer, and requires every frame to have
        identical atom count and ordering. ``False`` writes one file per structure,
        named ``<stem>_1<suffix>``, ``<stem>_2<suffix>``, and so on, with no constraint
        between them.

        The behaviour depends on whether a sequence was passed, not on how long it is:
        a one-element sequence is still an ensemble, so it still gets a ``MODEL`` record
        or the ``_1`` suffix. A script that writes N conformers should not have its
        output silently renamed when N happens to be 1. A bare
        :class:`~dodo.structure.Structure` is written plainly, with no ``MODEL``
        records, whatever this flag says.
    annotate_regions, ca_only, box, seqres, bonded_to_next
        See :func:`structure_to_pdb_lines`.

    Raises
    ------
    EmptyStructureError
        If an empty sequence of structures is given.
    StructureFileError
        If ``path`` is not writable as a file -- its directory does not exist, or it is
        itself an existing directory -- if frames disagree on atom count, ordering or
        chain division while ``models_as_frames`` is set, or if some value cannot be
        represented in the PDB format, ASCII included.

    Notes
    -----
    In a multi-frame file the CONECT records are written once, after the last
    ``ENDMDL``, as the specification requires. That is sound precisely because the
    frames are required to share a topology -- atom order *and* chain division, since
    TER records consume atom serials -- so one set of serial numbers describes them all.
    """
    one_structure = isinstance(structure, Structure)
    frames = [structure] if isinstance(structure, Structure) else list(structure)
    if not frames:
        raise EmptyStructureError("No structures given to write.")
    target = Path(path)

    if one_structure:
        _write_lines(
            target,
            [
                *structure_to_pdb_lines(
                    frames[0],
                    conect=conect,
                    annotate_regions=annotate_regions,
                    ca_only=ca_only,
                    box=box,
                    seqres=seqres,
                    bonded_to_next=bonded_to_next,
                ),
                "END",
            ],
        )
        return

    if not models_as_frames:
        for index, frame in enumerate(frames, start=1):
            _write_lines(
                _indexed_path(target, index),
                [
                    *structure_to_pdb_lines(
                        frame,
                        conect=conect,
                        annotate_regions=annotate_regions,
                        ca_only=ca_only,
                        box=box,
                        seqres=seqres,
                        bonded_to_next=bonded_to_next,
                    ),
                    "END",
                ],
            )
        return

    _require_matching_topology(frames)
    cryst1 = None if box is None else _cryst1_line(box)
    first = frames[0]

    # Frame 1 is laid out in full, and the notes that doing so records are captured as it goes:
    # every later frame the fast path below handles is owed exactly the same ones.
    emitted: list[str] = []
    saved_notes = first.notes
    first.notes = emitted
    try:
        layout = _layout(first, ca_only=ca_only, annotate_regions=annotate_regions)
    finally:
        first.notes = saved_notes
        for message in emitted:
            _note(first, message)

    header: list[str] = _seqres_lines(first, layout) if seqres else []
    header.extend(_modres_lines(first, layout))
    conect_lines: list[str] = _conect_lines(first, layout, bonded_to_next) if conect else []
    if cryst1 is not None:
        header.append(cryst1)

    # A frame of one file differs from frame 1 in its coordinates and, at most, in the
    # annotations _layout reads: occupancy, B-factor, element. Everything else on an ATOM line
    # -- serial, atom name, residue name, chain, residue number, insertion code -- has just been
    # proved identical by _require_matching_topology. So when a frame's annotations equal frame
    # 1's, its lines are frame 1's lines with columns 31-54 replaced, and formatting the other
    # 56 columns again for every atom of every frame (MEASURED: 1.52 s of a 1.52 s write of
    # 200 frames of a 2,414-atom trace, against 0.29 s this way) buys nothing. Region
    # annotation reads each frame's own domains, so those frames are laid out in full.
    reference_lines = layout.atom_lines
    slots = [i for i, line in enumerate(reference_lines) if not line.startswith("TER")]
    prefixes = [reference_lines[i][:30] for i in slots]
    suffixes = [reference_lines[i][54:] for i in slots]
    atom_indices = layout.atom_indices

    # EVERYTHING THAT CAN REFUSE A LATER FRAME IS TRIED BEFORE A BYTE IS WRITTEN, so that a frame
    # the format cannot hold refuses the whole file rather than leaving the frames before it on
    # disk. A later frame shares frame 1's topology, so only what is its own can fail where
    # frame 1 passed: its coordinates, its domains when the regions are annotated, and its
    # element symbols if one is not ASCII. The last two are tried on a frame whose notes are
    # set aside for the moment, so that the frame's own turn records them in the usual order.
    for frame in frames[1:]:
        _check_coordinates(frame, atom_indices)
        plain = all(str(symbol).isascii() for symbol in np.unique(frame.element))
        if annotate_regions or not plain:
            kept_notes = frame.notes
            frame.notes = []
            try:
                if plain:
                    _residue_b_factors(frame, annotate_regions=True)
                else:
                    _ascii_records(
                        target,
                        _layout(
                            frame, ca_only=ca_only, annotate_regions=annotate_regions
                        ).atom_lines,
                    )
            finally:
                frame.notes = kept_notes

    def later_frames() -> Iterator[list[str]]:
        for index, frame in enumerate(frames[1:], start=2):
            same_annotations = (
                not annotate_regions
                and np.array_equal(frame.occupancy, first.occupancy, equal_nan=True)
                and np.array_equal(frame.b_factor, first.b_factor, equal_nan=True)
                and np.array_equal(frame.element, first.element)
            )
            if same_annotations:
                lines = list(reference_lines)
                for slot, prefix, suffix, (x, y, z) in zip(
                    slots, prefixes, suffixes, frame.xyz[atom_indices].tolist(), strict=True
                ):
                    lines[slot] = f"{prefix}{x:8.3f}{y:8.3f}{z:8.3f}{suffix}"
                # What laying this frame out in full would have recorded on it: the same
                # inputs, so the same notes, in the same order.
                for message in emitted:
                    _note(frame, message)
            else:
                lines = _layout(
                    frame, ca_only=ca_only, annotate_regions=annotate_regions
                ).atom_lines
            yield [f"MODEL     {index:>4}", *lines, "ENDMDL"]

    # WRITTEN A FRAME AT A TIME. Every line of every frame used to be gathered into one list,
    # joined into one string and encoded into one bytes object before any of it reached the
    # file, so the write held the file about four times over. MEASURED on 200 models of 9,656
    # atoms: 606 MB on top of the models to write a 153 MB file. The bytes are the same.
    _check_destination(target)
    opening = _ascii_records(target, [*header, f"MODEL     {1:>4}", *reference_lines, "ENDMDL"])
    with _open_output(target) as write:
        write(opening)
        for records in later_frames():
            write(_ascii_records(target, records))
        write(_ascii_records(target, [*conect_lines, "END"]))


def _indexed_path(target: Path, index: int) -> Path:
    """Name the ``index``-th file of a one-file-per-structure write.

    ``out.pdb`` becomes ``out_1.pdb``. The number goes before the extension that names the
    format, so ``out.pdb.gz`` becomes ``out_1.pdb.gz`` and not ``out.pdb_1.gz`` -- which no
    reader would recognise as PDB by name.
    """
    name = target.name
    packed = ""
    if name.lower().endswith(".gz"):
        name, packed = name[:-3], name[-3:]
    inner = Path(name)
    return target.with_name(f"{inner.stem}_{index}{inner.suffix}{packed}")


def _require_matching_topology(frames: Sequence[Structure]) -> None:
    """Reject frames that cannot share one set of atom records.

    A MODEL/ENDMDL series is one topology sampled repeatedly. Frames that disagree on
    atom count or ordering would produce a file whose CONECT records and residue
    identities apply to the first frame only -- readable, and wrong for every frame
    after it.

    ``chain_index`` is compared for a reason that is easy to miss: it is what decides
    where the TER records go, and a TER record consumes an atom serial. Two frames that
    agree on every other field but split their chains differently are written with
    *different serial numbering*, so frame 1's CONECT records -- the only ones in the
    file -- bond the wrong atoms in frame 2, including bonding to a serial that is a TER
    record, while a real atom is left with no bond at all. MDTraj loads such a file
    without complaint, which makes it the worst possible output.
    """
    reference = frames[0]
    for index, frame in enumerate(frames[1:], start=2):
        if frame.n_atoms != reference.n_atoms:
            raise StructureFileError(
                f"Cannot write these structures as frames of one file: frame {index} has "
                f"{frame.n_atoms} atoms but frame 1 has {reference.n_atoms}. Every frame of "
                f"one file must hold the same atoms in the same order, so these have to go "
                f"to a file each (from Python, models_as_frames=False does that)."
            )
        for label, left, right in _topology_fields(reference, frame):
            if not np.array_equal(left, right):
                raise StructureFileError(
                    f"Cannot write these structures as frames of one file: frame "
                    f"{index} disagrees with frame 1 on {label}. Every frame of one file "
                    f"must hold the same atoms in the same order, so these have to go to a "
                    f"file each (from Python, models_as_frames=False does that)."
                )
        if [chain.chain_id for chain in frame.chains] != [
            chain.chain_id for chain in reference.chains
        ]:
            raise StructureFileError(
                f"Cannot write these structures as frames of one file: frame {index} "
                f"disagrees with frame 1 on chain ids."
            )


def _topology_fields(
    reference: Structure, frame: Structure
) -> tuple[tuple[str, np.ndarray, np.ndarray], ...]:
    """List the per-atom record arrays two frames of one file must agree on, with labels."""
    return (
        ("atom names", reference.atom_name, frame.atom_name),
        ("residue names", reference.residue_name, frame.residue_name),
        ("residue numbers", reference.residue_number, frame.residue_number),
        ("insertion codes", reference.insertion_code, frame.insertion_code),
        ("residue indices", reference.residue_index, frame.residue_index),
        ("chain indices", reference.chain_index, frame.chain_index),
    )


def matching_topology(first: Structure, second: Structure) -> bool:
    """Return True if the two structures can be written as frames of one multi-model file.

    Exactly the comparison :func:`_require_matching_topology` enforces at write time -- one
    shared implementation (:func:`_topology_fields`), so a caller deciding WHAT to write
    cannot drift from what the writers accept.
    """
    if first.n_atoms != second.n_atoms:
        return False
    if any(not np.array_equal(left, right) for _, left, right in _topology_fields(first, second)):
        return False
    return [chain.chain_id for chain in first.chains] == [chain.chain_id for chain in second.chains]


def _check_destination(path: Path) -> None:
    """Refuse a destination that cannot be a file: no such directory, or a directory itself.

    The parent directory is checked but never created: silently creating directories
    turns a mistyped path into a file the user cannot find.
    """
    parent = path.parent
    # Path("out.pdb").parent is Path("."), which exists. The v1 writer used
    # os.path.dirname, got "", and raised on every bare relative filename.
    if not parent.is_dir():
        raise StructureFileError(
            f"Cannot write {str(path)!r}: the directory {str(parent)!r} does not exist."
        )
    if path.is_dir():
        raise StructureFileError(
            f"Cannot write {str(path)!r}: it is an existing directory, not a file."
        )


def _ascii_records(path: Path, lines: Sequence[str]) -> bytes:
    """Encode records for ``path``, one per line, refusing what the PDB format cannot hold."""
    text = "\n".join(lines) + "\n"
    try:
        return text.encode("ascii")
    except UnicodeEncodeError as error:
        offending = next((line for line in lines if not line.isascii()), "")
        raise StructureFileError(
            f"Cannot write {str(path)!r}: the PDB format is ASCII and this structure "
            f"contains the character {text[error.start : error.end]!r}, which has no "
            f"ASCII representation. The record is {offending!r}."
        ) from error


def _write_lines(path: Path, lines: list[str]) -> None:
    """Write records to ``path``, one per line.

    Every way this can fail raises :class:`~dodo.exceptions.StructureFileError`. That is
    the module's contract and it used to have two holes: an existing directory passed as
    ``path`` surfaced as ``IsADirectoryError``, because only the *parent* was checked,
    and a field holding a non-ASCII character surfaced as ``UnicodeEncodeError`` from
    inside :mod:`pathlib` -- while every other "cannot be represented in PDB" case
    raised.
    """
    _check_destination(path)
    _write_output_bytes(path, _ascii_records(path, lines))


@contextlib.contextmanager
def _open_output(path: Path) -> Iterator[Callable[[bytes], object]]:
    """Open ``path`` to be written a piece at a time, gzip-compressed when it is named ``.gz``.

    Yields the function to call with each piece. For a file too large to want in memory whole:
    a multi-model file is written model by model through this, where a single structure goes
    through :func:`_write_output_bytes` in one piece.

    The compressed stream is the one :func:`_write_output_bytes` produces for the same bytes --
    no timestamp, no file name -- so the output does not depend on which of the two wrote it.

    If the block fails part-way, what was written is removed: a multi-model file that stops in
    the middle of a model opens in a viewer as a shorter, plausible ensemble, which is worse
    than no file. (Only a regular file is removed; a device or a link is left alone.)

    Raises
    ------
    StructureFileError
        If the file cannot be opened or written.
    """
    # wbits=31 asks zlib for the gzip container, with the header gzip.compress(mtime=0) writes.
    packer = zlib.compressobj(6, zlib.DEFLATED, 31) if path.suffix.lower() == ".gz" else None
    opened = False
    try:
        with open(path, "wb") as handle:
            opened = True

            def write(data: bytes) -> None:
                handle.write(data if packer is None else packer.compress(data))

            yield write
            if packer is not None:
                handle.write(packer.flush())
    except BaseException as error:
        # Only what this call wrote is removed: a file that could not even be opened is
        # somebody's, and stays.
        if opened and path.is_file() and not path.is_symlink():
            with contextlib.suppress(OSError):
                path.unlink()
        if isinstance(error, OSError):
            raise StructureFileError(f"Cannot write {str(path)!r}: {error}.") from error
        raise


def _write_output_bytes(path: Path, data: bytes) -> None:
    """Write a finished file, gzip-compressed when its name ends in ``.gz``.

    A file called ``out.pdb.gz`` has to *be* gzip. Writing plain text under that name -- which
    both writers used to do -- produces a file ``gunzip`` rejects, a viewer cannot open, and
    DODO's own reader refused ("Not a gzipped file"), with nothing at write time to say so.

    The gzip header carries no timestamp and no file name, so the same structure written twice
    gives the same bytes: with a fixed seed DODO's output is reproducible, compressed or not.

    Raises
    ------
    StructureFileError
        If the file cannot be written.
    """
    if path.suffix.lower() == ".gz":
        data = gzip.compress(data, compresslevel=6, mtime=0)
    try:
        path.write_bytes(data)
    except OSError as error:
        raise StructureFileError(f"Cannot write {str(path)!r}: {error}.") from error
