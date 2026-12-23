"""Structure file reading and writing, and remote structure retrieval.

Format dispatch
---------------
:func:`read_structure` is the entry point most callers want: it picks the reader from the
file's extension and content, so nothing upstream has to care whether a structure arrived
as PDB or mmCIF.

GROMACS XTC trajectories are the exception, deliberately: an XTC holds coordinates and no
topology, so it cannot be read into a structure on its own. :mod:`dodo.io.xtc` reads and
writes them as coordinate arrays against a structure the caller already has, and
:func:`~dodo.io.ensemble.read_ensemble` reads every model of a multi-model PDB or mmCIF the same
way -- one topology, one coordinate set per model -- where :func:`read_structure` reads one.

Why the parsers are hand-rolled
-------------------------------
DODO parses PDB and mmCIF itself rather than depending on biotite, gemmi or MDAnalysis.
That is a deliberate choice to keep the runtime dependency set at numpy plus scipy, which
is what makes the base install light enough for a visualization tool. The cost is that
every format edge case is ours to handle, so the readers are written defensively and every
inference or omission is recorded in :attr:`~dodo.structure.Structure.notes` rather than
applied silently.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from pathlib import Path
from typing import TYPE_CHECKING

from ..exceptions import StructureFileError, UnsupportedFormatError
from ..structure import Structure
from .cif import _parse_cif_bytes, parse_cif_text, read_cif, read_unobserved_residues
from .cif_write import structure_to_cif_text, write_cif
from .ensemble import Ensemble, read_ensemble, refuse_a_trajectory
from .fetch import (
    AlphaFoldModel,
    default_cache_dir,
    fetch_alphafold,
    fetch_alphafold_model,
    fetch_pdb,
    fetch_uniprot_sequence,
    resolve_uniprot_accession,
)
from .pdb import (
    _parse_pdb_bytes,
    _read_file_bytes,
    _split_lines,
    decode_hybrid36,
    parse_pdb_lines,
    read_pdb,
)
from .write import structure_to_pdb_lines, write_pdb
from .xtc import (
    XTCFrame,
    XTCTrajectory,
    iter_xtc_frames,
    parse_frame_selection,
    read_xtc,
    resolve_frame_selection,
    write_xtc,
)

__all__ = [
    "AlphaFoldModel",
    "Ensemble",
    "XTCFrame",
    "XTCTrajectory",
    "decode_hybrid36",
    "default_cache_dir",
    "fetch_alphafold",
    "fetch_alphafold_model",
    "fetch_pdb",
    "fetch_uniprot_sequence",
    "iter_xtc_frames",
    "looks_like_mmcif",
    "parse_cif_text",
    "parse_frame_selection",
    "parse_pdb_lines",
    "read_cif",
    "read_ensemble",
    "read_file_lines",
    "read_pdb",
    "read_structure",
    "read_unobserved_residues",
    "read_xtc",
    "resolve_frame_selection",
    "resolve_uniprot_accession",
    "structure_to_cif_text",
    "structure_to_pdb_lines",
    "write_cif",
    "write_pdb",
    "write_structure",
    "write_xtc",
]

if TYPE_CHECKING:  # pragma: no cover
    import numpy as np

#: Extensions handled by the PDB reader, lowercased, with any ``.gz`` already stripped.
_PDB_SUFFIXES = frozenset({".pdb", ".ent"})
#: Extensions handled by the mmCIF reader.
_CIF_SUFFIXES = frozenset({".cif", ".mmcif"})
#: How many lines to inspect when sniffing a file's format, and how many bytes to take them from.
_SNIFF_LINES = 200
_SNIFF_BYTES = 1 << 16

#: Record names that begin a PDB file's coordinate or primary-structure sections.
_PDB_RECORD_NAMES = ("ATOM  ", "HETATM", "MODEL ", "CRYST1", "SEQRES")


def _sniff_lines(lines: Sequence[str]) -> str | None:
    """Return ``"cif"`` or ``"pdb"`` from the first lines of a file, or ``None`` if unclear.

    Keyed on STAR constructs (``data_``, ``loop_``, ``_atom_site.``) rather than on what
    the atom records look like, because a column-aligned mmCIF ``_atom_site`` row begins
    with the literal text ``ATOM  `` and so is indistinguishable from a PDB ATOM record by
    prefix alone. Getting that backwards is how a legal mmCIF ends up reported as "this is
    a PDB file".
    """
    for line in lines[:_SNIFF_LINES]:
        stripped = line.lstrip()
        if stripped.startswith(("data_", "loop_", "_atom_site.")):
            return "cif"
        if stripped.startswith(_PDB_RECORD_NAMES):
            # Reached PDB coordinate or primary-structure records without seeing a
            # STAR construct, so this is PDB.
            return "pdb"
    return None


def _sniff(raw: bytes) -> str | None:
    """Sniff the format of a file from its *decompressed* bytes.

    Takes the bytes :func:`~dodo.io.pdb._read_file_bytes` returns, so the answer does not
    depend on what the file is called: this used to open the file again, through gzip or not
    according to its suffix, and so could not read plain text under a ``.gz`` name or gzip
    under any other -- both of which every reader in this package accepts.
    """
    return _sniff_lines(_split_lines(raw[:_SNIFF_BYTES].decode("latin-1")))


def _content_looks_like_cif(raw: bytes) -> bool:
    """Return True if a file's decompressed content appears to be mmCIF.

    Extension dispatch alone is not enough: files arrive named ``.pdb`` that are really
    mmCIF often enough to be worth one cheap look.
    """
    return _sniff(raw) == "cif"


def read_file_lines(path: str | Path, *, encoding: str = "latin-1") -> list[str]:
    r"""Read a structure-related text file as lines, the way every reader in this package does.

    For code outside :mod:`dodo.io` that needs the *records* of a PDB or mmCIF file rather
    than a :class:`~dodo.structure.Structure` -- checking a file's ``CONECT`` records, say --
    so that it accepts exactly the files the readers accept and need not restate their rules:

    * gzip is recognised from the file's first two bytes, never from its name, so
      ``out.pdb.gz`` reads whether or not it is really compressed, and so does a compressed
      file that lost its ``.gz``;
    * a leading UTF-8 byte-order mark is dropped;
    * lines end at ``\n``, ``\r\n`` and bare ``\r`` and nowhere else. ``str.splitlines``
      also breaks at form feed, ``\x85`` and several separators that occur inside REMARK text
      and quoted mmCIF values, which cuts a record in two.

    Pair it with :func:`looks_like_mmcif` to learn which format the lines are in.

    Parameters
    ----------
    path
        The file.
    encoding
        How to decode it. The default, ``"latin-1"``, is the right one for PDB: one character
        per byte, so no byte can shift the fixed columns. Pass ``"utf-8"`` for mmCIF whose
        text values matter.

    Returns
    -------
    list of str
        The lines, without their terminators. ``"\n".join(lines)`` is the file's text.

    Raises
    ------
    StructureFileError
        If the file cannot be read, starts with the gzip magic number and does not decompress,
        or does not decode.
    """
    file_path = Path(path)
    raw = _read_file_bytes(file_path)
    try:
        return _split_lines(raw.decode(encoding))
    except UnicodeDecodeError as error:
        raise StructureFileError(f"Could not decode {file_path} as {encoding}: {error}") from error


def looks_like_mmcif(lines: Sequence[str]) -> bool:
    """Report whether the lines of a file are mmCIF rather than PDB, judging by their content.

    The check :func:`read_structure` makes when a file's name does not settle its format --
    mmCIF arrives named ``.pdb`` often enough to be worth one cheap look. It reads at most the
    first 200 lines and answers True when a STAR construct (``data_``, ``loop_``,
    ``_atom_site.``) appears before any PDB coordinate or primary-structure record.

    Parameters
    ----------
    lines
        The file's lines, as :func:`read_file_lines` returns them.
    """
    return _sniff_lines(lines) == "cif"


def _format_suffix(path: Path) -> str:
    """Return the lowercased extension that names a file's format, with any ``.gz`` peeled off."""
    suffixes = [s.lower() for s in path.suffixes]
    # Peel a trailing .gz so "x.pdb.gz" dispatches on ".pdb".
    if suffixes and suffixes[-1] == ".gz":
        suffixes = suffixes[:-1]
    suffix = suffixes[-1] if suffixes else ""
    # A numbered biological assembly is ".pdb1", ".pdb2", and so on.
    if suffix.startswith(".pdb") and suffix[4:].isdigit():
        suffix = ".pdb"
    return suffix


def read_structure(
    path: str | Path,
    *,
    model: int | None = None,
    keep_hydrogens: bool = False,
    on_progress: Callable[[int], None] | None = None,
) -> Structure:
    """Read a structure file, choosing the reader from its extension and content.

    Parameters
    ----------
    path
        Path to a PDB or mmCIF file, optionally gzipped. Whether it is gzipped is decided
        from its first bytes, not from its name, so a compressed file that lost its ``.gz``
        and a plain one that kept it both read.
    model
        Which model to read from a multi-model file, 1-based. Defaults to the first.
        Reading only one is deliberate: merging frames yields several atoms per position,
        which is geometrically meaningless.
    keep_hydrogens
        Keep hydrogens. DODO's geometry is heavy-atom based, so they are dropped by default.
    on_progress
        Called with the number of atom records read since the last call, for a caller that wants
        to show progress. Worth passing only for a file large enough that reading it is itself a
        wait: a 597 MB biological assembly takes over two minutes, and nothing else can report
        anything until it finishes.

    Returns
    -------
    Structure
        The parsed structure. Check :attr:`~dodo.structure.Structure.notes` for anything
        the reader inferred, skipped or deduplicated.

    Raises
    ------
    UnsupportedFormatError
        If the file is neither PDB nor mmCIF -- an XTC trajectory among them, which is named as
        what it is, with where it goes instead.
    StructureFileError
        If the file cannot be read.
    """
    path = Path(path)
    suffix = _format_suffix(path)
    # Read once, here. The format decision below and the parser both work from these bytes.
    raw = _read_file_bytes(path)
    refuse_a_trajectory(path, raw)
    source = str(path)

    def as_cif() -> Structure:
        return _parse_cif_bytes(
            raw, source=source, model=model, keep_hydrogens=keep_hydrogens, on_progress=on_progress
        )

    def as_pdb() -> Structure:
        return _parse_pdb_bytes(
            raw, source=source, model=model, keep_hydrogens=keep_hydrogens, on_progress=on_progress
        )

    if suffix in _CIF_SUFFIXES:
        return as_cif()

    content = _sniff(raw)
    if suffix in _PDB_SUFFIXES:
        # Trust content over extension: mmCIF misnamed .pdb is common enough that
        # dispatching on the name alone produces a baffling parse error.
        return as_cif() if content == "cif" else as_pdb()

    # Unknown extension, or none: sniff rather than refuse, since structures are routinely
    # downloaded with no extension at all. The content decides, and PDB content is parsed
    # directly -- read_pdb would turn it away for its name.
    if content == "cif":
        return as_cif()
    if content == "pdb":
        return as_pdb()
    try:
        return as_pdb()
    except StructureFileError as exc:
        raise UnsupportedFormatError(
            f"{path} is neither PDB nor mmCIF, as far as DODO can tell. Reading it as PDB "
            f"failed with: {exc}"
        ) from exc


def write_structure(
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
    """Write a structure, choosing the format from the output path's extension.

    The write-side counterpart to :func:`read_structure`: ``.cif``/``.mmcif`` routes to
    :func:`~dodo.io.write_cif` and everything else to :func:`~dodo.io.write_pdb`, so a
    caller that has a destination path does not have to know which writer it wants. This
    is what makes ``dodo ... -o out.cif`` produce real mmCIF rather than PDB records in a
    ``.cif``-named file.

    The two writers take the same keyword arguments and this function forwards them
    unchanged; see :func:`~dodo.io.write_pdb` and :func:`~dodo.io.write_cif` for what each
    means and for how ``models_as_frames`` differs between the formats.

    Parameters
    ----------
    structure
        A single :class:`~dodo.structure.Structure` or a sequence of them.
    path
        Destination file. The extension selects the format; a trailing ``.gz`` is peeled
        for that decision (so ``out.cif.gz`` is mmCIF), exactly as :func:`read_structure`
        peels it -- and a name ending in ``.gz`` is written gzip-compressed, so the file is
        what its name says it is and ``gunzip``, a viewer and DODO's own readers all open it.
    conect, models_as_frames, annotate_regions, ca_only, box, seqres, bonded_to_next
        Forwarded to the chosen writer.
    """
    # Peel a trailing .gz before deciding, so "out.cif.gz" dispatches on ".cif" rather
    # than ".gz" -- which would otherwise fall through to the PDB writer and put PDB
    # records in a .cif.gz file, the mirror of the bug read_structure avoids on input.
    writer = write_cif if _format_suffix(Path(path)) in _CIF_SUFFIXES else write_pdb
    writer(
        structure,
        path,
        conect=conect,
        models_as_frames=models_as_frames,
        annotate_regions=annotate_regions,
        ca_only=ca_only,
        box=box,
        seqres=seqres,
        bonded_to_next=bonded_to_next,
    )
