"""mmCIF (PDBx) writing.

Why this module exists
----------------------
DODO's only structure writer used to be the PDB writer in :mod:`dodo.io.write`. Asking
for ``.cif`` output ran that writer and put PDB records -- ``MODEL``/``ATOM``/``ENDMDL``
-- into a file merely *named* ``.cif``. A viewer that trusts the extension then hands
those bytes to its mmCIF parser, which finds no ``_atom_site`` loop and refuses the file.
That is exactly what "the multi-model .cif does not open in VMD, but the .pdb does" was:
the ``.cif`` was never mmCIF at all.

This module writes real mmCIF, and in particular expresses multiple conformers the way
mmCIF does: one ``_atom_site`` loop whose rows carry a ``pdbx_PDB_model_num`` column,
*not* PDB's ``MODEL``/``ENDMDL`` bracketing. That single difference is the whole point of
writing mmCIF for an ensemble.

What it reuses from the PDB writer, and why
-------------------------------------------
Atom selection (``ca_only``), region annotation, element inference and -- most
importantly -- the backbone/CA-CA bond list are format-neutral facts about a structure,
so they are computed by the same functions the PDB writer uses (:mod:`dodo.io.write`).
Sharing :func:`dodo.io.write._bonds` in particular means the connectivity this module
emits (as ``_struct_conn``) describes exactly the bonds the PDB writer emits as
``CONECT`` -- there is one definition of what is bonded, not two that can drift.

A note on viewers, and on VMD in particular
--------------------------------------------
DODO's product is a picture, and a file that *parses* is not the same as a file that
*displays*. Two facts about this output were measured against VMD 1.9.4, PyMOL, ChimeraX
and biotite rather than assumed:

* Connectivity. The CA-CA virtual bond is 3.81 A, past the distance-based bond cutoff
  every common viewer uses, so a CA-only trace needs its connectivity stated or it renders
  as disconnected dots. The mmCIF vehicle for that is ``_struct_conn`` (PDB's is
  ``CONECT``). PyMOL, ChimeraX and biotite read ``_struct_conn``; VMD's mmCIF plugin does
  not -- it bonds by distance only -- so a CA-only *mmCIF* shows gaps in VMD however it is
  written. For a CA-only model in VMD, the PDB output is the one that draws the trace.

* Multiple models. mmCIF states several conformers with ``pdbx_PDB_model_num``, and PyMOL,
  ChimeraX and biotite read them as distinct models. VMD's mmCIF plugin does not separate
  them: it loads every ``_atom_site`` row into a single frame -- measured on both DODO
  output and RCSB's own NMR ensembles (1L2Y's 38 models load as one 11,552-atom frame) --
  so an ensemble drawn in VMD becomes a hairball of overlaid models. This is a VMD
  limitation, not a property of the file. For a browsable ensemble in VMD, write PDB, whose
  ``MODEL``/``ENDMDL`` frames VMD does read as a trajectory.
"""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from functools import lru_cache
from pathlib import Path
from typing import Final

import numpy as np

from ..constants import THREE_TO_ONE
from ..exceptions import EmptyStructureError, GeometryError, StructureFileError
from ..structure import Structure
from .write import (
    _bonds,
    _check_destination,
    _elements,
    _indexed_path,
    _is_standard_residue,
    _note,
    _open_output,
    _require_matching_topology,
    _residue_b_factors,
    _selected_atom_indices,
)

__all__ = [
    "structure_to_cif_text",
    "write_cif",
]

#: The ``data_`` block name. mmCIF requires exactly one block header per file.
_BLOCK_NAME: Final = "dodo"

#: Default occupancy / B-factor written when the stored value is not finite, matching the
#: PDB writer's substitutions so the two formats say the same thing about missing data.
_DEFAULT_OCCUPANCY: Final = 1.0
_DEFAULT_B_FACTOR: Final = 0.0

#: The ``.``/``?`` placeholders. ``.`` means "inapplicable", ``?`` means "unknown"; mmCIF
#: uses ``.`` for a residue that carries no alternate conformer and ``?`` for an absent
#: insertion code, and that is the convention RCSB writes, so it is the one round-tripped.
_INAPPLICABLE: Final = "."
_UNKNOWN: Final = "?"

#: ``_atom_site`` columns, in the order RCSB and AlphaFold write them. Both the ``label_``
#: and ``auth_`` identifiers are emitted with the same values: DODO's own reader and every
#: common viewer prefer ``auth_`` for display, while ``label_`` is what the mmCIF
#: dictionary marks mandatory, so writing both leaves nothing to fall back on or infer.
_ATOM_SITE_COLUMNS: Final = (
    "group_PDB",
    "id",
    "type_symbol",
    "label_atom_id",
    "label_alt_id",
    "label_comp_id",
    "label_asym_id",
    "label_entity_id",
    "label_seq_id",
    "pdbx_PDB_ins_code",
    "Cartn_x",
    "Cartn_y",
    "Cartn_z",
    "occupancy",
    "B_iso_or_equiv",
    "auth_seq_id",
    "auth_comp_id",
    "auth_asym_id",
    "auth_atom_id",
    "pdbx_PDB_model_num",
)

#: ``_struct_conn`` columns. Bonds are stated by label identifier (asym/comp/seq/atom plus
#: insertion code) rather than by atom serial, because a serial is per-model and this
#: connectivity describes every model at once -- exactly why it is written a single time.
_STRUCT_CONN_COLUMNS: Final = (
    "id",
    "conn_type_id",
    "ptnr1_label_asym_id",
    "ptnr1_label_comp_id",
    "ptnr1_label_seq_id",
    "ptnr1_label_atom_id",
    "pdbx_ptnr1_PDB_ins_code",
    "ptnr2_label_asym_id",
    "ptnr2_label_comp_id",
    "ptnr2_label_seq_id",
    "ptnr2_label_atom_id",
    "pdbx_ptnr2_PDB_ins_code",
)


# ---------------------------------------------------------------------------
# STAR value encoding
# ---------------------------------------------------------------------------

_WHITESPACE: Final = frozenset(" \t\n\r")
#: Characters that begin a STAR construct, so a value starting with one must be quoted.
_LEADING_SPECIALS: Final = frozenset("_#$'\";[]")
_RESERVED_PREFIXES: Final = ("data_", "save_")
_RESERVED_WORDS: Final = frozenset({"loop_", "stop_", "global_"})


def _needs_quoting(value: str) -> bool:
    """Whether a STAR value has to be quoted to survive a round trip through the reader.

    CIF 1.1 permits a bare value to contain an internal quote character (``O5'`` is
    legal, and DODO's own reader reads it), but strict parsers vary and RCSB quotes such
    a value anyway, so this errs the safe way and quotes anything holding a ``'`` or
    ``"``. A value is otherwise bare only if it contains no whitespace, does not begin
    with a character that starts another STAR construct, and is not a reserved word.
    """
    if not value:
        return True
    if value == "." or value == "?":
        # Bare, these are STAR's two placeholders -- "inapplicable" and "unknown" -- and not
        # the characters themselves. A chain whose id is "." would be written as a chain with
        # no id: DODO's reader refused its own output and gemmi read the id as empty.
        return True
    if any(ch in _WHITESPACE for ch in value):
        return True
    if "'" in value or '"' in value:
        return True
    if value[0] in _LEADING_SPECIALS:
        return True
    lowered = value.lower()
    return lowered in _RESERVED_WORDS or lowered.startswith(_RESERVED_PREFIXES)


def _encode_value(value: str) -> str:
    """Encode one STAR value: bare when it can be, quoted when it must be.

    Chooses the quote character the value does not itself contain, which is how an atom
    name like ``O5'`` becomes ``"O5'"``. A value carrying *both* quote characters cannot
    be single-line quoted at all; rather than emit something a reader would mis-split,
    this raises -- consistent with the PDB writer, which also refuses to write a field it
    cannot represent instead of writing a corrupt one. No atom, residue, chain or element
    name in a structure file contains both, so this is a guard, not a real limitation.
    """
    if not _needs_quoting(value):
        return value
    if "'" not in value:
        return f"'{value}'"
    if '"' not in value:
        return f'"{value}"'
    raise StructureFileError(
        f"Cannot write the mmCIF value {value!r}: it contains both a single and a double "
        f"quote, which STAR cannot represent on one line. Refusing to write a file a "
        f"reader would mis-split."
    )


#: :func:`_encode_value`, remembered. A structure has a few dozen distinct atom names, residue
#: names and chain ids and writes each tens of thousands of times; deciding afresh every time
#: whether ``CA`` needs quoting was a third of the time to write a file.
_encoded = lru_cache(maxsize=8192)(_encode_value)


def _loop(columns: Sequence[str], category: str, rows: Sequence[Sequence[str]]) -> list[str]:
    """Render a ``loop_`` for ``category`` with ``columns``, padding cells for legibility.

    Padding to a common width per column is what RCSB does and is purely cosmetic: the
    reader splits on whitespace, so any number of spaces between values is equivalent. It
    is worth the one extra pass because a column-aligned file is one a human can debug.

    Done a column at a time: the width of a column is a property of the column, and padding
    whole columns and zipping them back into rows avoids a generator per cell. The last
    column is left unpadded, which is the same as padding it and stripping the line.
    """
    lines = ["loop_", *(f"_{category}.{name}" for name in columns)]
    if not rows:
        return lines
    lines.extend(_padded_lines(rows, _column_widths(rows)))
    return lines


def _column_widths(rows: Sequence[Sequence[str]]) -> list[int]:
    """Return the width of the widest cell in each column of ``rows``."""
    return [len(max(column, key=len)) for column in zip(*rows, strict=True)]


def _padded_lines(rows: Sequence[Sequence[str]], widths: Sequence[int]) -> list[str]:
    """Join each row into a line, every column but the last padded to its width in ``widths``.

    The widths are passed in rather than measured so that a loop written a piece at a time --
    the ``_atom_site`` rows of one model after another -- is aligned as a whole, exactly as it
    would be had every row been in hand at once.
    """
    last = len(widths) - 1
    padded: list[Sequence[str]] = []
    for position, column in enumerate(zip(*rows, strict=True)):
        if position == last:
            padded.append(column)
        else:
            width = widths[position]
            padded.append([cell.ljust(width) for cell in column])
    return list(map(" ".join, zip(*padded, strict=True)))


# ---------------------------------------------------------------------------
# Per-model preparation
# ---------------------------------------------------------------------------


def _reject_non_finite(structure: Structure, atom_indices: np.ndarray) -> None:
    """Reject non-finite coordinates before they reach the file.

    mmCIF has no coordinate range limit -- that freedom is the reason DODO prefers it for
    large structures -- so unlike the PDB writer there is no over-range check here. A
    ``NaN`` still must not be written: DODO's samplers return ``NaN`` on failure, and a
    file full of ``NaN`` positions loads as a heap of atoms at nowhere.
    """
    coords = structure.xyz[atom_indices]
    bad = np.flatnonzero(~np.isfinite(coords).all(axis=1))
    if bad.size:
        first = int(atom_indices[bad[0]])
        raise GeometryError(
            f"{bad.size} atom(s) have non-finite coordinates and cannot be written; the "
            f"first is atom {first} of residue "
            f"{structure.residue_label(int(structure.residue_index[first]))}."
        )


def _real(value: float, default: float) -> tuple[str, bool]:
    """Format an occupancy or B-factor, substituting ``default`` for a non-finite value.

    Returns the text and whether a substitution happened, so the caller can record it the
    way the PDB writer records the same substitution rather than let it pass silently.
    """
    if not np.isfinite(value):
        return f"{default:.2f}", True
    return f"{value:.2f}", False


def _atom_rows(
    structure: Structure,
    atom_indices: np.ndarray,
    *,
    model_num: int,
    first_serial: int,
    label_seq: np.ndarray,
    annotate_regions: bool,
    chain_ids: Sequence[str],
) -> tuple[list[list[str]], int]:
    """Render one model's ``_atom_site`` rows and return them with the next free serial.

    Serials continue across models (RCSB numbers them globally), so ``first_serial`` is
    threaded in and the next free value is returned. ``label_seq`` supplies the
    ``label_seq_id`` column; the author number goes to ``auth_seq_id``. ``chain_ids`` is the
    id each chain index is written under (:func:`_written_chain_ids`).

    Eight of the twenty columns are the same for every atom of a residue, so they are
    formatted once per residue and reused, as the PDB writer does.
    """
    element = _elements(structure)
    # Occupancy and B-factor are both per residue on a Structure (taken from the alpha
    # carbon), so every atom of a residue is written with that residue's value -- the same
    # thing the PDB writer does. With annotate_regions the B-factor column is replaced by
    # the region annotation; reusing the PDB writer's function keeps the two formats
    # identical, BETA_FOLDED/BETA_DISORDERED polarity and "residue in no domain" note alike.
    b_source = (
        _residue_b_factors(structure, annotate_regions=True)
        if annotate_regions
        else structure.b_factor
    )

    residue_of_atom = structure.residue_index[atom_indices]
    residue_name = structure.residue_name.tolist()
    residue_number = structure.residue_number.tolist()
    insertion_code = structure.insertion_code.tolist()
    chain_index = structure.chain_index.tolist()
    label = label_seq.tolist()
    occupancy = structure.occupancy.tolist()
    b_factor = np.asarray(b_source, dtype=np.float64).tolist()

    #: Per written residue: group, component, chain, entity, label_seq, insertion code,
    #: occupancy, B-factor, author number -- everything a row shares with its residue.
    shared: dict[int, tuple[str, str, str, str, str, str, str, str, str]] = {}
    for residue in np.unique(residue_of_atom).tolist():
        name = residue_name[residue]
        chain = chain_index[residue]
        icode = insertion_code[residue]
        shared[residue] = (
            "ATOM" if _is_standard_residue(name) else "HETATM",
            _encoded(name),
            _encoded(chain_ids[chain]),
            str(chain + 1),
            str(label[residue]),
            _encoded(icode) if icode else _UNKNOWN,
            _real(occupancy[residue], _DEFAULT_OCCUPANCY)[0],
            _real(b_factor[residue], _DEFAULT_B_FACTOR)[0],
            str(residue_number[residue]),
        )

    model_field = str(model_num)
    rows: list[list[str]] = []
    serial = first_serial
    for name, symbol, residue, (x, y, z) in zip(
        structure.atom_name[atom_indices].tolist(),
        element[atom_indices].tolist(),
        residue_of_atom.tolist(),
        structure.xyz[atom_indices].tolist(),
        strict=True,
    ):
        group, comp, chain_id, entity, label_seq_field, icode, occ_field, b_field, auth_seq = (
            shared[residue]
        )
        atom_field = _encoded(name)
        rows.append(
            [
                group,
                str(serial),
                _encoded((symbol or _element_fallback(name)).upper()),
                atom_field,
                _INAPPLICABLE,
                comp,
                chain_id,
                entity,
                label_seq_field,
                icode,
                f"{x:.3f}",
                f"{y:.3f}",
                f"{z:.3f}",
                occ_field,
                b_field,
                auth_seq,
                comp,
                chain_id,
                atom_field,
                model_field,
            ]
        )
        serial += 1
    return rows, serial


def _element_fallback(atom_name: str) -> str:
    """First alphabetic character of an atom name, for the rare atom with no element."""
    return next((ch for ch in atom_name if ch.isalpha()), "").upper()


def _written_chain_ids(structure: Structure) -> list[str]:
    """Return the id each chain index is written under: the chain's own wherever possible.

    mmCIF keeps chain ids verbatim -- an id may be several characters, so unlike the PDB writer
    there is no remap onto single characters. Two things still force an id to be made up, and
    both are recorded:

    * A chain with no id, or a chain index with no :class:`~dodo.structure.Chain` view, gets a
      numeric one: its position among the chains, counted from 1. An mmCIF row belongs to a
      chain by its id and nothing else, so a chain cannot be written without one. (The note
      for this case was missing: a file read with blank chain ids came back with chains "1"
      and "2" and nothing anywhere said so.)
    * A chain whose id an earlier chain already uses gets that id with a copy number, ``A-2``,
      ``A-3`` -- the convention RCSB uses for the copies in a biological assembly. A PDB file
      keeps two chains ``A`` apart with a ``TER`` record; mmCIF has nothing of the kind. Its
      rows are tied to a chain by ``label_asym_id`` alone, and ``_struct_conn`` names atoms by
      it, so written under one id the two chains are one chain to every reader: gemmi merged
      their residues, biotite refused the file ("cannot be unambiguously assigned"), and DODO
      read back one chain where it had written two. The id goes to both ``label_asym_id`` and
      ``auth_asym_id``, because gemmi and most viewers group by the author id.
    """
    n_chains = int(structure.chain_index.max()) + 1 if structure.n_residues else 0
    own = [
        structure.chains[i].chain_id if i < len(structure.chains) else "" for i in range(n_chains)
    ]
    reserved = {chain_id for chain_id in own if chain_id}
    used: set[str] = set()
    written: list[str] = []
    renamed: list[str] = []
    unset: list[str] = []
    for index, chain_id in enumerate(own):
        if index >= len(structure.chains):
            _note(
                structure,
                f"chain_index refers to chain {index} but no Chain view exists for it; it was "
                f"given the generated mmCIF chain id {index + 1}.",
            )
        candidate = chain_id or str(index + 1)
        if candidate in used:
            copy = 2
            while f"{candidate}-{copy}" in used or f"{candidate}-{copy}" in reserved:
                copy += 1
            if chain_id:
                renamed.append(f"{candidate}->{candidate}-{copy}")
            candidate = f"{candidate}-{copy}"
        if not chain_id and index < len(structure.chains):
            unset.append(f"(unset)->{candidate}")
        used.add(candidate)
        written.append(candidate)
    if unset:
        _note(
            structure,
            f"{len(unset)} chain(s) have no chain id. An mmCIF row belongs to a chain by its id "
            f"alone, so each was written under a number (label_asym_id and auth_asym_id): "
            f"{', '.join(unset)}.",
        )
    if renamed:
        _note(
            structure,
            f"{len(renamed)} chain(s) share a chain id with an earlier chain. mmCIF has no TER "
            f"record to keep such chains apart, so each was written under a copy-numbered id "
            f"(label_asym_id and auth_asym_id): {', '.join(renamed)}.",
        )
    return written


def _label_seq_ids(structure: Structure, written: np.ndarray) -> np.ndarray:
    """Assign each written residue its ``label_seq_id``: a 1-based index within its chain.

    This is what ``label_seq_id`` *means* in mmCIF -- the monomer's position in its
    polymer entity, and a pointer into ``_entity_poly_seq.num`` -- and it is emphatically
    not the author residue number. Using the author number (which this writer first did)
    breaks in three ways that a lenient reader hides but a strict one does not:

    * two residues that share an author number but differ by insertion code (52 and 52A)
      would get the *same* ``label_seq_id``, so a reader keying ``_struct_conn`` on
      ``(asym, seq, atom)`` cannot tell them apart and drops the bonds around them -- the
      disconnected-dots failure this module exists to prevent (confirmed with gemmi);
    * an expression-tag numbering like ``-1, 0, 1`` would put ``label_seq_id`` outside its
      positive-integer domain;
    * it would disagree with ``_entity_poly_seq.num``, which is a plain 1-based counter,
      making the file internally inconsistent.

    Counting only *written* residues keeps the ids contiguous and in step with
    ``_entity_poly_seq``, which also lists only what was written. Unwritten residues get 0,
    which nothing reads. The author number is preserved, in ``auth_seq_id``.
    """
    label_seq = np.zeros(structure.n_residues, dtype=np.int64)
    counters: dict[int, int] = {}
    for residue in range(structure.n_residues):
        if not written[residue]:
            continue
        chain = int(structure.chain_index[residue])
        counters[chain] = counters.get(chain, 0) + 1
        label_seq[residue] = counters[chain]
    return label_seq


def _count_substitutions(
    structure: Structure, written: np.ndarray, *, annotate_regions: bool
) -> int:
    """Count occupancy/B-factor values that would be substituted, once per residue.

    Matches the PDB writer's accounting: occupancy and B-factor are per-residue, and a
    residue missing both counts twice. Computed once on the reference frame -- the ensemble
    shares these per-residue values -- so the note does not multiply by atoms-per-residue
    or by model count the way a per-atom, per-frame tally would.
    """
    b = (
        _residue_b_factors(structure, annotate_regions=True)
        if annotate_regions
        else structure.b_factor
    )
    occupancy = structure.occupancy
    count = 0
    for residue in np.flatnonzero(written):
        count += int(not np.isfinite(occupancy[residue])) + int(not np.isfinite(b[residue]))
    return count


def _struct_conn_rows(
    structure: Structure,
    atom_indices: np.ndarray,
    label_seq: np.ndarray,
    chain_ids: Sequence[str],
    bonded_to_next: np.ndarray | Sequence[bool] | None = None,
) -> list[list[str]]:
    """Render ``_struct_conn`` rows for the backbone/CA-CA bonds of one topology.

    The bonds are :func:`dodo.io.write._bonds`, so this connectivity is identical to the
    PDB writer's ``CONECT`` set. Written once for all models, keyed by label identifier --
    ``label_seq`` (from :func:`_label_seq_ids`), so a partner resolves to exactly one
    residue even when author numbers repeat across insertion codes, and ``chain_ids`` (from
    :func:`_written_chain_ids`), which are unique, so it resolves to exactly one chain.
    """
    residue_of = structure.residue_index[atom_indices].tolist()
    atom_names = structure.atom_name[atom_indices].tolist()
    residue_name = structure.residue_name.tolist()
    insertion_code = structure.insertion_code.tolist()
    chain_index = structure.chain_index.tolist()
    label = label_seq.tolist()

    def partner(position: int) -> list[str]:
        residue = residue_of[position]
        icode = insertion_code[residue]
        return [
            _encoded(chain_ids[chain_index[residue]]),
            _encoded(residue_name[residue]),
            str(label[residue]),
            _encoded(atom_names[position]),
            _encoded(icode) if icode else _UNKNOWN,
        ]

    rows: list[list[str]] = []
    bonds = _bonds(structure, atom_indices, bonded_to_next)
    for index, (left, right) in enumerate(bonds, start=1):
        rows.append([f"covale{index}", "covale", *partner(left), *partner(right)])
    return rows


def _entity_rows(
    structure: Structure, written: np.ndarray, chain_ids: Sequence[str]
) -> tuple[list[list[str]], list[list[str]]]:
    """Render ``_entity`` and ``_entity_poly`` rows: one polymer entity per chain written.

    These two small tables are what tell a reader that the ``_atom_site`` rows are polymer at
    all. ``label_entity_id`` on each row is only a pointer; without ``_entity`` it points at
    nothing, and a reader is left to guess from residue names which HETATM rows belong to a
    chain -- which is how a modified residue DODO had kept came back from its own output
    deleted. They are also what makes ``_entity_poly_seq`` usable: gemmi attaches a sequence to
    an entity only if the entity is declared.

    Each chain is its own entity, as ``label_entity_id`` has always said here. Its type is
    ``polypeptide(L)`` when any residue written for it is an amino acid DODO knows, and
    ``other`` when none is.
    """
    protein: dict[int, bool] = {}
    names = structure.residue_name
    for residue in np.flatnonzero(written).tolist():
        chain = int(structure.chain_index[residue])
        protein[chain] = protein.get(chain, False) or str(names[residue]) in THREE_TO_ONE
    entity_rows = [[str(chain + 1), "polymer"] for chain in protein]
    poly_rows = [
        [
            str(chain + 1),
            "polypeptide(L)" if is_protein else "other",
            _encoded(chain_ids[chain]),
        ]
        for chain, is_protein in protein.items()
    ]
    return entity_rows, poly_rows


def _entity_poly_seq_rows(
    structure: Structure, written: np.ndarray, label_seq: np.ndarray
) -> list[list[str]]:
    """Render ``_entity_poly_seq`` rows -- the mmCIF equivalent of SEQRES.

    Describes the residues actually written, grouped by chain (its entity id) and numbered
    by ``label_seq`` so ``num`` is exactly the ``label_seq_id`` the ``_atom_site`` rows
    carry -- the two are the same key and must agree. The sequence block therefore cannot
    claim residues the coordinates do not contain. Like the PDB writer's SEQRES this lists
    every written residue of a chain, so a non-standard residue kept in a protein chain is
    reported as part of that chain's sequence; DODO's output is protein, so this is the
    common and correct case.
    """
    chain_index = structure.chain_index
    residue_name = structure.residue_name
    rows: list[list[str]] = []
    for residue in range(structure.n_residues):
        if not written[residue]:
            continue
        entity = int(chain_index[residue]) + 1
        rows.append(
            [
                str(entity),
                str(int(label_seq[residue])),
                _encode_value(str(residue_name[residue])),
                "n",
            ]
        )
    return rows


def _cell_lines(box: tuple[float, float, float]) -> list[str]:
    """Render ``_cell`` and ``_symmetry`` for an orthorhombic P 1 cell.

    The mmCIF counterpart of the PDB writer's CRYST1: written only when a caller asks for
    a box, since DODO does no periodic boundaries and most viewers do not want a cell.
    """
    a, b, c = box
    for length in (a, b, c):
        if not np.isfinite(length) or length <= 0:
            raise GeometryError(f"cell dimensions must be positive and finite, got {box!r}.")
    return [
        f"_cell.length_a {a:.3f}",
        f"_cell.length_b {b:.3f}",
        f"_cell.length_c {c:.3f}",
        "_cell.angle_alpha 90.00",
        "_cell.angle_beta 90.00",
        "_cell.angle_gamma 90.00",
        "_symmetry.space_group_name_H-M 'P 1'",
    ]


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------


def structure_to_cif_text(
    structure: Structure | Sequence[Structure],
    *,
    conect: bool = True,
    annotate_regions: bool = False,
    ca_only: bool = False,
    box: tuple[float, float, float] | None = None,
    seqres: bool = False,
    bonded_to_next: np.ndarray | Sequence[bool] | None = None,
) -> str:
    """Render one structure, or an ensemble, as a single mmCIF document.

    A sequence of structures becomes one ``_atom_site`` loop whose rows carry
    ``pdbx_PDB_model_num`` -- the mmCIF way to hold several conformers of one topology.
    The frames must therefore share that topology, checked exactly as the PDB writer
    checks it. A single :class:`~dodo.structure.Structure` is written as model 1.

    Parameters
    ----------
    structure
        One structure or a sequence of same-topology structures.
    conect
        Emit ``_struct_conn`` connectivity. On by default; see the module docstring for
        why a CA-only trace needs it and which viewers honour it.
    annotate_regions
        Replace the B-factor column with the region annotation (folded
        :data:`~dodo.constants.BETA_FOLDED`, disordered
        :data:`~dodo.constants.BETA_DISORDERED`), identically to the PDB writer.
    ca_only
        Write exactly one alpha carbon per residue -- the atom
        :attr:`~dodo.structure.Structure.ca_indices` resolves to.
    box
        Cell dimensions for a ``_cell``/``_symmetry`` block, or ``None`` for neither.
    seqres
        Emit an ``_entity_poly_seq`` block for the residues written.
    bonded_to_next
        Which residues are bonded to the one after them, as ``n_residues - 1`` booleans, for a
        caller that knows -- :meth:`~dodo.construct.ca_trace.CATraceReport.write` passes the
        segments it built across. ``None``, the default, decides each junction from the
        coordinates, exactly as the PDB writer does; for a multi-model file that means the
        coordinates of the first model. Residues in different chains are never bonded, whatever
        this says.

    Returns
    -------
    str
        Complete mmCIF text, ending in a newline.

    Raises
    ------
    EmptyStructureError
        If an empty sequence is given.
    GeometryError
        If any coordinate is non-finite, or ``box`` is not positive and finite.
    StructureFileError
        If a value cannot be represented as a STAR token (see :func:`_encode_value`).
    """
    return "".join(
        _cif_pieces(
            structure,
            conect=conect,
            annotate_regions=annotate_regions,
            ca_only=ca_only,
            box=box,
            seqres=seqres,
            bonded_to_next=bonded_to_next,
        )
    )


#: Positions, in :data:`_ATOM_SITE_COLUMNS`, of the columns that differ from one model to the
#: next when nothing but the coordinates does: the serial, the three coordinates, the model.
_ID_COLUMN: Final = _ATOM_SITE_COLUMNS.index("id")
_X_COLUMN: Final = _ATOM_SITE_COLUMNS.index("Cartn_x")
_Z_COLUMN: Final = _ATOM_SITE_COLUMNS.index("Cartn_z")


def _coordinate_widths(frames: Sequence[Structure], atom_indices: np.ndarray) -> list[int]:
    """Return the width of the widest ``%.3f`` x, y and z over every frame, without formatting them.

    The width of a formatted coordinate grows with its magnitude, separately for the values that
    print with a minus sign and for those that do not, so the widest of each kind is the one of
    largest magnitude: two numbers per axis per frame, found by numpy, and two formats per axis
    at the end. "Prints with a minus sign" is the sign BIT, not ``< 0``: ``-0.0004`` prints as
    ``-0.000``, six characters, and so does a negative zero.
    """
    most_negative = np.full(3, np.inf)
    largest = np.full(3, -np.inf)
    for frame in frames:
        coords = frame.xyz[atom_indices]
        signed = np.signbit(coords)
        if signed.any():
            most_negative = np.minimum(most_negative, np.where(signed, coords, np.inf).min(axis=0))
        if not signed.all():
            largest = np.maximum(largest, np.where(signed, -np.inf, coords).max(axis=0))
    widths = []
    for axis in range(3):
        candidates = [float(most_negative[axis]), float(largest[axis])]
        widths.append(max(len(f"{value:.3f}") for value in candidates if np.isfinite(value)))
    return widths


def _cif_pieces(
    structure: Structure | Sequence[Structure],
    *,
    conect: bool,
    annotate_regions: bool,
    ca_only: bool,
    box: tuple[float, float, float] | None,
    seqres: bool,
    bonded_to_next: np.ndarray | Sequence[bool] | None = None,
) -> Iterator[str]:
    """Yield the text of an mmCIF document a piece at a time; joined, the pieces are the file.

    The header tables come first, then the ``_atom_site`` rows of one model per piece, then the
    connectivity. :func:`structure_to_cif_text` joins them; :func:`write_cif` writes each as it
    comes, so that a file of many models is never held whole.

    WHY, AND WHAT IT COSTS TO GET THE SAME BYTES. Every row of every model used to be built as
    a list of twenty strings before any was written, then padded column by column into a second
    copy. MEASURED: 2.3 GB on top of the models to write a 169 MB file of 200 models of 9,656
    atoms. Padding a column needs its widest cell, which is why all the rows were wanted at
    once -- but the width can be had without them. Seventeen of the twenty columns say the same
    thing in every model that shares model 1's elements, occupancies and B-factors, so model
    1's rows give their widths; the serial's width follows from the number of rows; and the
    coordinates' from their extremes (:func:`_coordinate_widths`). A model that does differ from
    model 1 in those annotations is laid out in full, once to measure it and once to write it.

    Everything that can refuse the document is done before the first piece is yielded, model 1
    included, so a caller that opens its file on the first piece does not open it for a
    document that cannot be written.
    """
    frames = [structure] if isinstance(structure, Structure) else list(structure)
    if not frames:
        raise EmptyStructureError("No structures given to write.")
    if len(frames) > 1:
        _require_matching_topology(frames)

    reference = frames[0]
    atom_indices = _selected_atom_indices(reference, ca_only=ca_only)
    for frame in frames:
        _reject_non_finite(frame, atom_indices)

    written = np.zeros(reference.n_residues, dtype=bool)
    written[reference.residue_index[atom_indices]] = True
    label_seq = _label_seq_ids(reference, written)
    chain_ids = _written_chain_ids(reference)

    def rows_of(frame: Structure, model_num: int, first_serial: int) -> list[list[str]]:
        # ca_only selection depends only on atom names and residue grouping, which the
        # topology check has already proved identical across frames, so the reference
        # selection (and its label_seq) applies to every frame. The chain ids are identical
        # too; they are worked out per frame only so that a note about a made-up id lands on
        # every frame it applies to.
        rows, _ = _atom_rows(
            frame,
            atom_indices,
            model_num=model_num,
            first_serial=first_serial,
            label_seq=label_seq,
            annotate_regions=annotate_regions,
            chain_ids=chain_ids if frame is reference else _written_chain_ids(frame),
        )
        return rows

    # Model 1 in full, with the notes laying it out records captured as it goes: every later
    # model that shares its annotations is owed the same ones (see `shares` below).
    emitted: list[str] = []
    saved_notes = reference.notes
    reference.notes = emitted
    try:
        first_rows = rows_of(reference, 1, 1)
    finally:
        reference.notes = saved_notes
        for message in emitted:
            _note(reference, message)
    n_rows = len(first_rows)
    substitutions = _count_substitutions(reference, written, annotate_regions=annotate_regions)
    if substitutions:
        _note(
            reference,
            f"{substitutions} occupancy/B-factor value(s) were missing and the "
            f"conventional defaults ({_DEFAULT_OCCUPANCY:.2f} / {_DEFAULT_B_FACTOR:.2f}) "
            f"were written.",
        )

    # WHICH LATER MODELS SHARE MODEL 1'S ANNOTATIONS, and how wide each column has to be. A
    # model's rows differ from model 1's in the serial, the coordinates and the model number
    # and in nothing else exactly when it has the same elements, occupancies and B-factors --
    # the three things a row takes from its own frame besides the coordinates.
    reference_b = (
        _residue_b_factors(reference, annotate_regions=True)
        if annotate_regions
        else reference.b_factor
    )
    widths = _column_widths(first_rows) if first_rows else [0] * len(_ATOM_SITE_COLUMNS)
    shares: list[bool] = []
    for position, frame in enumerate(frames[1:], start=2):
        same = np.array_equal(frame.element, reference.element) and np.array_equal(
            frame.occupancy, reference.occupancy, equal_nan=True
        )
        if same:
            # The notes laying this frame out would record, in the order it would record them:
            # its chain ids', then the ones model 1's layout produced from the same inputs.
            _written_chain_ids(frame)
            for message in emitted:
                _note(frame, message)
            frame_b = (
                _residue_b_factors(frame, annotate_regions=True)
                if annotate_regions
                else frame.b_factor
            )
            same = np.array_equal(frame_b, reference_b, equal_nan=True)
        if not same and n_rows:
            own = _column_widths(rows_of(frame, position, 1 + (position - 1) * n_rows))
            widths = [max(pair) for pair in zip(widths, own, strict=True)]
        shares.append(same)
    if len(frames) > 1 and n_rows:
        widths[_ID_COLUMN] = len(str(len(frames) * n_rows))
        widths[_X_COLUMN : _Z_COLUMN + 1] = _coordinate_widths(frames, atom_indices)

    lines = [f"data_{_BLOCK_NAME}", "#"]
    if box is not None:
        lines.extend(_cell_lines(box))
        lines.append("#")
    entity_rows, entity_poly_rows = _entity_rows(reference, written, chain_ids)
    lines.extend(_loop(("id", "type"), "entity", entity_rows))
    lines.append("#")
    lines.extend(_loop(("entity_id", "type", "pdbx_strand_id"), "entity_poly", entity_poly_rows))
    lines.append("#")
    if seqres:
        lines.extend(
            _loop(
                ("entity_id", "num", "mon_id", "hetero"),
                "entity_poly_seq",
                _entity_poly_seq_rows(reference, written, label_seq),
            )
        )
        lines.append("#")
    lines.extend(_loop(_ATOM_SITE_COLUMNS, "atom_site", ()))
    tail = ["#"]
    if conect:
        conn_rows = _struct_conn_rows(reference, atom_indices, label_seq, chain_ids, bonded_to_next)
        if conn_rows:
            tail.extend(_loop(_STRUCT_CONN_COLUMNS, "struct_conn", conn_rows))
            tail.append("#")

    if not n_rows:
        yield "\n".join([*lines, *tail]) + "\n"
        return
    lines.extend(_padded_lines(first_rows, widths))
    yield "\n".join(lines) + "\n"

    if any(shares):
        # A row of a model that shares model 1's annotations is model 1's row with five cells
        # replaced, so the fifteen that stay are joined once, here, and reused for every such
        # model: what is formatted per atom per model is a serial and three coordinates.
        cells = [
            [cell.ljust(width) for cell, width in zip(row[:-1], widths, strict=False)]
            for row in first_rows
        ]
        group = [row[0] for row in cells]
        middle = [" ".join(row[_ID_COLUMN + 1 : _X_COLUMN]) for row in cells]
        rest = [" ".join(row[_Z_COLUMN + 1 :]) for row in cells]
        id_width = widths[_ID_COLUMN]
        x_width, y_width, z_width = widths[_X_COLUMN : _Z_COLUMN + 1]
    del first_rows

    for position, (frame, same) in enumerate(zip(frames[1:], shares, strict=True), start=2):
        first_serial = 1 + (position - 1) * n_rows
        if same:
            model_lines = [
                f"{g} {serial:<{id_width}} {m} {x:<{x_width}.3f} {y:<{y_width}.3f} "
                f"{z:<{z_width}.3f} {r} {position}"
                for g, m, r, serial, (x, y, z) in zip(
                    group,
                    middle,
                    rest,
                    range(first_serial, first_serial + n_rows),
                    frame.xyz[atom_indices].tolist(),
                    strict=True,
                )
            ]
        else:
            model_lines = _padded_lines(rows_of(frame, position, first_serial), widths)
        yield "\n".join(model_lines) + "\n"
    yield "\n".join(tail) + "\n"


def write_cif(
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
    """Write one or more structures to an mmCIF file.

    The parameters mirror :func:`dodo.io.write.write_pdb`. The one behavioural difference
    is how an ensemble is stored: ``models_as_frames=True`` (the default) writes the
    frames as one file whose ``_atom_site`` rows carry ``pdbx_PDB_model_num``, which is
    the mmCIF equivalent of PDB's ``MODEL``/``ENDMDL`` frames; ``False`` writes one file
    per structure, named ``<stem>_1<suffix>``, ``<stem>_2<suffix>``, and so on.

    As with the PDB writer, whether an ensemble is written depends on being *given* a
    sequence, not on its length: a one-element sequence is still an ensemble and still
    gets the ``_1`` suffix under ``models_as_frames=False``, while a bare
    :class:`~dodo.structure.Structure` is always written as a single model.

    Parameters
    ----------
    structure
        A single structure or a sequence of same-topology structures.
    path
        Destination file. A bare relative name works.
    conect, annotate_regions, ca_only, box, seqres, bonded_to_next
        See :func:`structure_to_cif_text`.
    models_as_frames
        See above.

    Raises
    ------
    EmptyStructureError
        If an empty sequence is given.
    StructureFileError
        If ``path`` is not writable, or a value cannot be represented; plus everything
        :func:`structure_to_cif_text` raises.
    """
    if isinstance(structure, Structure):
        one_structure = True
        frames = [structure]
    else:
        one_structure = False
        frames = list(structure)
    if not frames:
        raise EmptyStructureError("No structures given to write.")
    target = Path(path)

    if one_structure or models_as_frames:
        _write_pieces(
            target,
            _cif_pieces(
                structure,
                conect=conect,
                annotate_regions=annotate_regions,
                ca_only=ca_only,
                box=box,
                seqres=seqres,
                bonded_to_next=bonded_to_next,
            ),
        )
        return

    for index, frame in enumerate(frames, start=1):
        _write_pieces(
            _indexed_path(target, index),
            _cif_pieces(
                frame,
                conect=conect,
                annotate_regions=annotate_regions,
                ca_only=ca_only,
                box=box,
                seqres=seqres,
                bonded_to_next=bonded_to_next,
            ),
        )


def _write_pieces(path: Path, pieces: Iterator[str]) -> None:
    """Write an mmCIF document to ``path`` as its pieces are produced.

    The first piece is asked for before the destination is so much as looked at: producing it
    is what validates the document (:func:`_cif_pieces`), and a document that cannot be written
    should say so whatever the path is, and leave whatever is at the path alone.

    The parent directory is checked but never created -- silently creating directories
    turns a mistyped path into a file the user cannot find -- and an existing directory
    passed as ``path`` is reported as such rather than surfacing as ``IsADirectoryError``.
    This mirrors the PDB writer's contract, minus its ASCII check: mmCIF is UTF-8, so a
    multi-character or non-ASCII chain id (which the PDB writer must remap or reject) is
    written verbatim. A name ending in ``.gz`` is written gzip-compressed, as for PDB.
    """
    first = next(pieces)
    _check_destination(path)
    with _open_output(path) as write:
        write(first.encode("utf-8"))
        for piece in pieces:
            write(piece.encode("utf-8"))
