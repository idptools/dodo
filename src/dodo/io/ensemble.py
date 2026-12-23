"""Every model of a multi-model PDB or mmCIF file, read once, as one topology plus coordinates.

Why this exists
---------------
:func:`~dodo.io.read_structure` reads ONE model of a file, deliberately: merging models would put
several atoms at every position. That is the right default for a structure, and the wrong shape
for an ensemble -- a STARLING or NMR-style multi-model file, or DODO's own multi-model output --
where the models share one topology and differ only in coordinates, exactly like the frames of a
trajectory. This module reads such a file the way :mod:`dodo.io.xtc` reads an XTC: one
:class:`~dodo.structure.Structure` for the atoms, and an ``(n_models, n_atoms, 3)`` array for
where they are in each model.

Why it is not a loop over ``read_structure(path, model=k)``
-----------------------------------------------------------
Both readers scan the whole file for every model they are asked for, so reading K models that
way costs K whole-file passes. MEASURED on a 200-model, 28,740-line PDB written by DODO: 2.9 ms
per model for the whole-file scan against 0.27 ms for parsing that model's own block. Re-measured
2026-12-22, after the mmCIF tokenizer was made faster, on the same 200-model ensemble: reading the
models one at a time through the public readers takes 0.81 s as PDB and 2.3 s as mmCIF, against
0.013 s and 0.062 s here. (Before the tokenizer change the mmCIF figures were 46 s and 0.25 s.) So:

* **PDB.** The lines are classified once (0.8 ms for 28,740 lines) into frames by the reader's
  own rule -- ``MODEL`` opens, ``ENDMDL`` closes, a coordinate record with nothing open opens
  implicitly -- plus one rule the reader lacks: a bare ``END`` closes a frame too, which is how
  VMD and other tools write multi-frame PDB files (MEASURED on a 768-frame VMD file: the reader
  sees one model of 1,466,112 residues). The first model kept is parsed in full by the public
  :func:`~dodo.io.parse_pdb_lines`, together with the file's header and trailer records so the
  metadata is identical. Every other model is compared to it column by column -- same identity
  columns on every coordinate record, same other records in the same places -- and when it
  matches, its coordinates are read straight from columns 31-54 (0.35 s for 1.47 million records
  against 15 s of record-by-record parsing); when it does not, it is parsed in full and must
  match the topology. What is compared is each model's *own* records, from the record that
  opens it to the one that closes it. Records sitting between two models -- the ``TITLE``,
  ``REMARK`` and ``CRYST1`` lines GROMACS and VMD repeat before every frame -- belong to no
  model's atoms, and counting them as part of the model that follows made every such frame look
  different from the first and sent the whole file down the slow path.
* **mmCIF.** The text is tokenised once by the reader's own tokenizer, the ``_atom_site`` rows are
  partitioned by ``pdbx_PDB_model_num``, and each model's rows go through the reader's own
  filtering. The orchestration around that mirrors :func:`~dodo.io.parse_cif_text` step for
  step, using the reader's private helpers, and a test pins each model's result to what the
  public parser returns for ``model=N``.

Either way the parsing is the reader's, so what counts as an atom, a hydrogen, a solvent record
or an alternate location is decided exactly as it is for a single structure.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np

from ..exceptions import (
    InvalidParameterError,
    MalformedRecordError,
    StructureFileError,
    UnsupportedFormatError,
)
from ..structure import Structure
from .cif import (
    _DATA_BLOCK,
    _READ_CATEGORIES,
    _attach_block_metadata,
    _decode_cif_bytes,
    _extract_atoms,
    _gc_paused,
    _parse_blocks,
    _polymer_entities,
    _require_storable_insertion_codes,
    _select_block,
    _structure_from_table,
    parse_cif_text,
)
from .pdb import _read_file_bytes, _split_lines, parse_pdb_lines
from .write import matching_topology
from .xtc import (
    XTC_MAGIC,
    XTC_SUFFIXES,
    FrameSelection,
    check_frame_selection,
    describe_frame_selection,
    resolve_frame_selection,
)

__all__ = [
    "Ensemble",
    "read_ensemble",
]


@dataclass(frozen=True, slots=True)
class Ensemble:
    """The models of a file that were read: one topology, one coordinate set per model.

    Attributes
    ----------
    topology
        The first model read, fully parsed -- chains, deposited sequences, experimental method,
        the reader's notes -- and the structure every model's coordinates are laid over.
    xyz
        ``(n_selected, n_atoms, 3)`` float64 coordinates in Angstroms, one row per model kept, in
        the topology's atom order.
    model_numbers
        The file's own number for each model kept: positional from 1 for PDB, the
        ``pdbx_PDB_model_num`` value for mmCIF.
    frame_indices
        0-based position of each model kept among all the models in the file.
    n_models
        How many models the file holds.
    source
        The file.
    notes
        What was inferred along the way, beyond the topology's own reader notes.
    """

    topology: Structure
    xyz: np.ndarray
    model_numbers: tuple[int, ...]
    frame_indices: tuple[int, ...]
    n_models: int
    source: str
    notes: tuple[str, ...] = ()

    @property
    def n_frames(self) -> int:
        """Models kept."""
        return int(self.xyz.shape[0])

    def __repr__(self) -> str:
        return (
            f"Ensemble({self.n_frames} of {self.n_models} model(s), "
            f"{self.topology.n_atoms} atoms, from {self.source!r})"
        )


def _selected_models(frames: FrameSelection, n_models: int, source: str) -> list[int]:
    """Return the models a selection keeps of the ``n_models`` in ``source``; refuse none at all.

    Refusals speak of the models of this file, not of the frames of a trajectory, and show the
    selection as it is typed (``3:1``) rather than as Python prints it (``slice(3, 1, None)``).
    """
    selected = resolve_frame_selection(frames, n_models, models_of=Path(source).name)
    if not selected:
        raise InvalidParameterError(
            f"Frame selection {describe_frame_selection(check_frame_selection(frames))} keeps "
            f"no model of {source}, which holds {n_models}."
        )
    return selected


def _require_same_topology(reference: Structure, other: Structure, *, model: int) -> None:
    """Every model of an ensemble describes the same atoms in the same order, or it is not one."""
    if other.n_atoms != reference.n_atoms or not matching_topology(reference, other):
        raise StructureFileError(
            f"Model {model} of {reference.source} has {other.n_atoms} atoms and does not match the "
            f"first model read ({reference.n_atoms} atoms) in atom names, residues or chains. A "
            f"multi-model file has to describe one system; read the models separately with "
            f"read_structure(path, model=N) if they are different systems."
        )


def _stack(structures: list[Structure]) -> np.ndarray:
    return np.stack([structure.xyz for structure in structures])


# ---------------------------------------------------------------------------
# PDB
# ---------------------------------------------------------------------------

#: Width of a PDB record. Lines are padded (or cut) to this so a block of records is a
#: rectangular byte grid that numpy can slice by column.
_RECORD_WIDTH = 80

#: Columns that decide whether the reader keeps a coordinate record and what atom it becomes:
#: everything except the serial (7-11), the coordinates (31-54) and the occupancy and B-factor
#: (55-66). Two records equal on these columns are the same atom to the reader; only where they
#: sit differs.
_IDENTITY_COLUMNS = np.ones(_RECORD_WIDTH, dtype=bool)
_IDENTITY_COLUMNS[6:12] = False
_IDENTITY_COLUMNS[30:66] = False

_ATOM = np.frombuffer(b"ATOM", dtype=np.uint8)
_HETATM = np.frombuffer(b"HETATM", dtype=np.uint8)
_MODEL = np.frombuffer(b"MODEL", dtype=np.uint8)
_SPACE = np.uint8(32)


def _frame_ranges(lines: list[str]) -> tuple[list[tuple[int, int]], bool]:
    """Delimit the frames of a PDB, as ``[start, stop)`` line ranges, by the reader's rule.

    A ``MODEL`` record opens a frame (closing any left open), ``ENDMDL`` closes one, and a
    coordinate record with no frame open opens one implicitly -- exactly how
    :func:`~dodo.io.parse_pdb_lines` counts models, so frame ``k`` here is model ``k+1`` there.

    Plus one rule the reader does not have: a bare ``END`` record closes a frame too. VMD and
    other tools write multi-frame PDB files as coordinate blocks separated by ``END``, with no
    ``MODEL`` records at all; the reader, which follows the specification (``END`` ends the file),
    reads such a file as one model holding every frame's atoms. Here that file is what it is
    meant to be: one frame per block. The second value says whether that rule was needed.
    """
    ranges: list[tuple[int, int]] = []
    start: int | None = None
    end_delimited = False
    saw_model = False
    for index, line in enumerate(lines):
        record = line[:6]
        if record.startswith(("ATOM", "HETATM")):
            if start is None:
                start = index
        elif record.startswith("MODEL"):
            saw_model = True
            if start is not None:
                ranges.append((start, index))
            start = index
        elif record.startswith("ENDMDL"):
            if start is not None:
                ranges.append((start, index + 1))
                start = None
        elif record.rstrip() == "END" and start is not None:
            ranges.append((start, index + 1))
            start = None
            end_delimited = True
    if start is not None:
        ranges.append((start, len(lines)))
    return ranges, end_delimited and not saw_model and len(ranges) > 1


def _grid(block: list[str]) -> np.ndarray:
    """Return the records of a block as a ``(n_lines, 80)`` byte grid."""
    buffer = b"".join(line[:_RECORD_WIDTH].ljust(_RECORD_WIDTH).encode("latin-1") for line in block)
    grid: np.ndarray = np.frombuffer(buffer, dtype=np.uint8).reshape(len(block), _RECORD_WIDTH)
    return grid


def _coordinate_rows(grid: np.ndarray) -> np.ndarray:
    """Which rows of a grid are ATOM or HETATM records."""
    is_atom: np.ndarray = np.all(grid[:, :4] == _ATOM, axis=1)
    is_hetatm: np.ndarray = np.all(grid[:, :6] == _HETATM, axis=1)
    rows: np.ndarray = is_atom | is_hetatm
    return rows


def _identity_view(grid: np.ndarray, coordinate_rows: np.ndarray) -> np.ndarray:
    """Return a copy of the grid with everything that may differ between frames blanked out.

    Non-coordinate records (``TER`` above all, which splits chains) are kept whole, because
    their position and content shape the topology -- except a ``MODEL`` record's serial, which
    differs by construction and which the reader never reads.
    """
    view = grid.copy()
    view[np.ix_(coordinate_rows, ~_IDENTITY_COLUMNS)] = _SPACE
    model_rows = np.all(grid[:, :5] == _MODEL, axis=1)
    view[model_rows, 5:] = _SPACE
    return view


def _coordinates_by_column(grid: np.ndarray, rows: np.ndarray) -> np.ndarray:
    """Parse columns 31-54 of the given rows as x, y, z.

    numpy's conversion of an 8-character byte field to float64 is bit-identical to Python's
    ``float()`` on the same text (checked over 20,010 fields, including the sign-run-together
    forms the format permits), so these are the coordinates the reader would have produced.
    """
    fields = []
    for column in (30, 38, 46):
        field = np.ascontiguousarray(grid[rows, column : column + 8]).view("S8").ravel()
        fields.append(field.astype(np.float64))
    return np.column_stack(fields)


def _kept_coordinate_ordinals(
    header: list[str], block: list[str], trailer: list[str], *, keep_hydrogens: bool
) -> np.ndarray:
    """Which coordinate records of a block the reader keeps, as ordinals among them, in kept order.

    The reader drops hydrogens, solvent and alternate locations by rules that look only at a
    record's identity columns, never at its coordinates. So the block is parsed once more with
    each coordinate record's x replaced by its own ordinal, and the x column of the result says
    which records survived and in what order. One extra block parse, and no second copy of the
    reader's rules to drift from the first.
    """
    probe: list[str] = []
    ordinal = 0
    for line in block:
        if line[:6].startswith(("ATOM", "HETATM")):
            line = f"{line[:30]:<30}{ordinal:8d}{0.0:8.3f}{0.0:8.3f}{line[54:]}"
            ordinal += 1
        probe.append(line)
    probed = parse_pdb_lines([*header, *probe, *trailer], keep_hydrogens=keep_hydrogens)
    ordinals: np.ndarray = np.rint(probed.xyz[:, 0]).astype(np.int64)
    return ordinals


def _pdb_ensemble(
    lines: list[str],
    *,
    source: str,
    keep_hydrogens: bool,
    frames: FrameSelection,
    on_progress: Callable[[int], None] | None,
) -> Ensemble:
    ranges, end_delimited = _frame_ranges(lines)
    notes: list[str] = []
    if len(ranges) <= 1:
        # One model (or none, in which case the reader says so): exactly the single-model read.
        topology = parse_pdb_lines(
            lines, source=source, keep_hydrogens=keep_hydrogens, on_progress=on_progress
        )
        selected = _selected_models(frames, 1, source)
        return Ensemble(
            topology=topology,
            xyz=np.stack([topology.xyz for _ in selected]),
            model_numbers=tuple(1 for _ in selected),
            frame_indices=tuple(selected),
            n_models=1,
            source=source,
        )

    n_models = len(ranges)
    if end_delimited:
        notes.append(
            f"{n_models} frames separated by END records rather than MODEL/ENDMDL, as VMD writes "
            f"them; each was read as a model. DODO's single-model reader follows the PDB "
            f"specification instead and would read this file as one model holding every frame."
        )
    selected = _selected_models(frames, n_models, source)

    # Header records before the first frame and trailer records after the last go with every
    # block, so SEQRES, DBREF and EXPDTA reach each model's structure exactly as they reach a
    # single-model read. Records between frames go with the frame that follows them.
    header = lines[: ranges[0][0]]
    trailer = lines[ranges[-1][1] :]

    def block_start(position: int) -> int:
        return ranges[position - 1][1] if position else ranges[0][0]

    def parse_in_full(position: int) -> Structure:
        """Parse one model with the reader, reporting any bad record at its line in the file."""
        begin = block_start(position)
        block = lines[begin : ranges[position][1]]
        try:
            return parse_pdb_lines(
                [*header, *block, *trailer],
                source=source,
                keep_hydrogens=keep_hydrogens,
                on_progress=on_progress,
            )
        except MalformedRecordError as error:
            # The reader numbered the lines it was handed: header, this block, trailer. The
            # user needs the line in the file, which for every model but the first is not that.
            local = error.line_number
            if local is None or local <= len(header):
                raise
            if local <= len(header) + len(block):
                actual = begin + (local - len(header))
            else:
                actual = ranges[-1][1] + (local - len(header) - len(block))
            if actual == local:
                raise
            message = str(error)
            cut = message.rfind(f" (line {local})")
            raise MalformedRecordError(
                message[:cut] if cut >= 0 else message, actual, error.line
            ) from error

    # The first model kept is parsed in full by the reader and stands for the topology. Every
    # other model is checked against it column by column: a record that is the same atom to the
    # reader -- same identity columns, same TER records in the same places -- differs only in
    # where it is, and its coordinates are read straight from the columns. A block that differs
    # in anything else goes through the reader in full and must then match the topology.
    #
    # What is compared is each model's own records, ranges[k], and not the block handed to the
    # reader, which also carries whatever sits between the previous model and this one. Those
    # in-between records hold no atoms and cannot change which atoms the reader keeps: a TER
    # outside any model is ignored by it, and a coordinate record there would have opened a
    # model of its own.
    first = selected[0]
    topology = parse_in_full(first)
    reference_body = lines[ranges[first][0] : ranges[first][1]]
    reference_grid = _grid(reference_body)
    reference_rows = _coordinate_rows(reference_grid)
    reference_view = _identity_view(reference_grid, reference_rows)
    n_coordinate_records = int(np.count_nonzero(reference_rows))
    if topology.n_atoms == n_coordinate_records:
        kept = np.arange(n_coordinate_records, dtype=np.int64)
    else:
        kept = _kept_coordinate_ordinals(
            header,
            lines[block_start(first) : ranges[first][1]],
            trailer,
            keep_hydrogens=keep_hydrogens,
        )

    coordinates: list[np.ndarray] = [topology.xyz]
    parsed_in_full = 0
    for position in selected[1:]:
        body = lines[ranges[position][0] : ranges[position][1]]
        fast: np.ndarray | None = None
        if len(body) == len(reference_body):
            grid = _grid(body)
            if np.array_equal(_identity_view(grid, reference_rows), reference_view):
                try:
                    fast = _coordinates_by_column(grid, reference_rows)[kept]
                except ValueError:
                    fast = None  # a coordinate field the reader will describe better
                else:
                    if not np.isfinite(fast).all():
                        # "nan", "inf", "1e999": numpy reads them as the reader's float() does.
                        # The reader refuses them and names the atom and the line.
                        fast = None
        if fast is None:
            structure = parse_in_full(position)
            _require_same_topology(topology, structure, model=position + 1)
            coordinates.append(structure.xyz)
            parsed_in_full += 1
        else:
            coordinates.append(fast)
            if on_progress is not None:
                on_progress(int(fast.shape[0]))
    if parsed_in_full:
        notes.append(
            f"{parsed_in_full} model(s) differ from the first in something other than "
            f"coordinates, serials or B-factors -- an extra record, a renamed atom -- and were "
            f"parsed in full; they describe the same atoms, so the ensemble stands."
        )
    return Ensemble(
        topology=topology,
        xyz=np.stack(coordinates),
        model_numbers=tuple(position + 1 for position in selected),
        frame_indices=tuple(selected),
        n_models=n_models,
        source=source,
        notes=tuple(notes),
    )


# ---------------------------------------------------------------------------
# mmCIF
# ---------------------------------------------------------------------------


def _cif_ensemble(
    text: str,
    *,
    source: str,
    keep_hydrogens: bool,
    frames: FrameSelection,
    on_progress: Callable[[int], None] | None,
) -> Ensemble:
    # The collector is held off for the whole read, as in parse_cif_text and for the same
    # measured reason: every model's rows are small containers that hold no cycles.
    with _gc_paused():
        return _cif_ensemble_unpaused(
            text,
            source=source,
            keep_hydrogens=keep_hydrogens,
            frames=frames,
            on_progress=on_progress,
        )


def _cif_ensemble_unpaused(
    text: str,
    *,
    source: str,
    keep_hydrogens: bool,
    frames: FrameSelection,
    on_progress: Callable[[int], None] | None,
) -> Ensemble:
    # Format errors (no data_ block, PDB text under a .cif name) have exact messages in the public
    # parser; let it raise them rather than restate them here. It only runs when something is
    # wrong, and then only until it fails.
    if _DATA_BLOCK.search(text) is None:
        parse_cif_text(text, source=source)
    blocks = _parse_blocks(text, categories=_READ_CATEGORIES, on_progress_rows=on_progress)
    if not blocks:
        parse_cif_text(text, source=source)
        raise StructureFileError(f"{source}: no data block could be read.")  # pragma: no cover
    block, atom_site, notes = _select_block(blocks, source)

    # Partition the _atom_site rows by model, in order of first appearance, keeping each row's
    # line number with it so a malformed row is still reported at its line. Rows with a
    # placeholder model number belong to no model; the reader skips them for any model, and so
    # do we, saying how many.
    model_col = atom_site.column("pdbx_pdb_model_num")
    order: list[str] = []
    rows_of: dict[str, list[list[str | None]]] = {}
    lines_of: dict[str, list[int]] = {}
    unnumbered = 0
    if model_col < 0:
        order = ["1"]
        rows_of["1"] = atom_site.rows
        lines_of["1"] = atom_site.row_lines
    else:
        for row, line in zip(atom_site.rows, atom_site.row_lines, strict=True):
            label = row[model_col]
            if label is None:
                unnumbered += 1
                continue
            bucket = rows_of.get(label)
            if bucket is None:
                order.append(label)
                rows_of[label] = bucket = []
                lines_of[label] = []
            bucket.append(row)
            lines_of[label].append(line)
    if not order:
        raise StructureFileError(
            f"{source}: every _atom_site row has a placeholder pdbx_PDB_model_num, so no model "
            f"can be read."
        )
    model_numbers: list[int] = []
    for label in order:
        try:
            model_numbers.append(int(label))
        except ValueError:
            raise StructureFileError(
                f"{source}: pdbx_PDB_model_num {label!r} is not an integer; DODO cannot order "
                f"the models of this file."
            ) from None
    if unnumbered:
        notes.append(
            f"{unnumbered} _atom_site row(s) carry a placeholder pdbx_PDB_model_num and belong "
            f"to no model; they were skipped."
        )
    n_models = len(order)
    selected = _selected_models(frames, n_models, source)

    # Per model: the reader's own filtering over that model's rows alone, then the same structure
    # assembly the public parser performs. Handing the rows to _extract_atoms as a loop of their
    # own (rather than the whole loop with model=N) is what keeps this linear: the reader visits
    # each row exactly once over the whole ensemble.
    entities = _polymer_entities(block)
    structures: list[Structure] = []
    first_table = None
    first_notes: list[str] = []
    for position in selected:
        label = order[position]
        sub_loop = replace(atom_site, rows=rows_of[label], row_lines=lines_of[label])
        table, atom_notes = _extract_atoms(
            sub_loop,
            model=None,
            keep_hydrogens=keep_hydrogens,
            source=source,
            entities=entities,
        )
        if first_table is None:
            # Before any structure is built, as in parse_cif_text: an over-long insertion code
            # would otherwise merge two residues without a trace.
            _require_storable_insertion_codes(table, source)
            first_table = table
            first_notes = atom_notes
        structures.append(_structure_from_table(table, source))

    topology = structures[0]
    assert first_table is not None
    for position, structure in zip(selected[1:], structures[1:], strict=True):
        _require_same_topology(topology, structure, model=model_numbers[position])

    # Metadata and provenance for the topology, as parse_cif_text attaches them: block-level
    # notes, the atom pass's notes, and then everything the data block says about the structure
    # -- through the very function the public parser uses. Identical for every model of one
    # file, so done once, on the model that stands for all of them.
    topology_notes = [*notes, *first_notes]
    topology_notes.extend(_attach_block_metadata(topology, first_table, block))
    topology.notes[:0] = topology_notes

    return Ensemble(
        topology=topology,
        xyz=_stack(structures),
        model_numbers=tuple(model_numbers[position] for position in selected),
        frame_indices=tuple(selected),
        n_models=n_models,
        source=source,
    )


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------


def refuse_a_trajectory(path: Path, raw: bytes) -> None:
    """Refuse an XTC trajectory given where a structure file belongs, and say where it goes.

    A trajectory holds coordinates and no atom names, so the structure readers found nothing in
    one and said so in their own terms -- "No polymer atoms found in model 1 of run.xtc", or
    that it was "neither PDB nor mmCIF". True, and no help to someone who has simply put the
    trajectory where the structure goes. Recognised by its name or by the four bytes every XTC
    frame starts with, which no PDB or mmCIF file can start with.

    Raises
    ------
    ~dodo.exceptions.UnsupportedFormatError
    """
    if path.suffix.lower() not in XTC_SUFFIXES and raw[:4] != XTC_MAGIC:
        return
    raise UnsupportedFormatError(
        f"{path} is an XTC trajectory: it holds coordinates and no atom names, so it cannot be "
        f"read as a structure. A trajectory goes beside the structure it was written over: "
        f"rebuild_backbone(STRUCTURE, trajectory={str(path)!r}) from Python, `dodo add-backbone "
        f"STRUCTURE.pdb -t {path} -o OUT.pdb` on the command line. To read its coordinates "
        f"alone, use dodo.io.read_xtc."
    )


def read_ensemble(
    path: str | Path,
    *,
    frames: FrameSelection = None,
    keep_hydrogens: bool = False,
    on_progress: Callable[[int], None] | None = None,
) -> Ensemble:
    """Read the models of a PDB or mmCIF file as one topology plus per-model coordinates.

    Parameters
    ----------
    path
        A PDB or mmCIF file, gzipped or not. The format is decided from the extension and, for
        ``.pdb`` names, from the content, exactly as :func:`~dodo.io.read_structure` decides it.
    frames
        Which models to keep, as 0-based positions among the file's models; see
        :data:`~dodo.io.xtc.FrameSelection`. Defaults to every model. Only the models kept are
        parsed.
    keep_hydrogens
        Keep hydrogens, as for :func:`~dodo.io.read_structure`.
    on_progress
        Called with the number of atom records read since the last call.

    Returns
    -------
    Ensemble
        The first model kept as a fully parsed :class:`~dodo.structure.Structure`, and the
        coordinates of every model kept, stacked. A single-model file is an ensemble of one.

    Raises
    ------
    ~dodo.exceptions.StructureFileError
        If the file cannot be read, if two of its models describe different atoms, or if an
        mmCIF model number is not an integer.
    ~dodo.exceptions.InvalidParameterError
        If ``frames`` names a model the file does not have, or keeps none.
    """
    from . import _CIF_SUFFIXES, _content_looks_like_cif, _format_suffix

    file_path = Path(path)
    source = str(file_path)
    # Refused before the file is read: a selection of the wrong kind is wrong whatever it holds.
    frames = check_frame_selection(frames)
    raw = _read_file_bytes(file_path)
    refuse_a_trajectory(file_path, raw)

    if _format_suffix(file_path) in _CIF_SUFFIXES or _content_looks_like_cif(raw):
        # The same decoding rule as read_cif: mmCIF is meant to be ASCII, depositor fields
        # occasionally are not, and those fields are never coordinates.
        text, decode_note = _decode_cif_bytes(raw, source)
        if text[:1] == "\ufeff":
            text = text[1:]
        ensemble = _cif_ensemble(
            text,
            source=source,
            keep_hydrogens=keep_hydrogens,
            frames=frames,
            on_progress=on_progress,
        )
        if decode_note is not None:
            ensemble.topology.notes.insert(0, decode_note)
        return ensemble

    # latin-1 for PDB, as read_pdb: one character per byte, so a stray byte in a TITLE record
    # cannot shift the fixed columns of every line after it.
    return _pdb_ensemble(
        _split_lines(raw.decode("latin-1")),
        source=source,
        keep_hydrogens=keep_hydrogens,
        frames=frames,
        on_progress=on_progress,
    )
