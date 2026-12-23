"""Reader for the legacy PDB coordinate format.

Why fixed columns
-----------------
Every field below is read by column offset, never by ``str.split()``. That is not
pedantry: ``ATOM`` names are right-justified in a four-column field so that " CA " and
"CA  " mean different elements, residue names for nucleic acids are written "  A", and
coordinate fields run together with no separator as soon as one of them needs six
significant figures and a sign (``-100.123-200.456 -12.345``). A whitespace-splitting
reader gets a different number of fields per line on exactly the files this package
targets.

How models are framed
---------------------
A *frame* starts at a ``MODEL`` record, or at the first coordinate record that follows
an ``ENDMDL`` (or the start of the file) with no ``MODEL`` in between; it ends at the
next ``MODEL`` or ``ENDMDL``. Frames are numbered positionally from 1 and the serial in
columns 10-14 of the ``MODEL`` record is never read, because files written by modelling
scripts -- DODO's own v1 output among them -- put it in the wrong columns or number it
inconsistently. One consequence is worth stating plainly: coordinates appearing *before*
a file's first ``MODEL`` record are model 1, and that file's ``MODEL 1`` header then
opens model *2*. Such a file is malformed either way, and of the two readings the other
one merges records from different frames into a single residue -- which is the class of
silently impossible structure this rewrite exists to eliminate.

Every coordinate record belonging to a frame other than the requested one is counted and
reported in ``structure.notes``. So is every ``MODEL`` left unclosed by an ``ENDMDL`` and
every ``ENDMDL`` that closes nothing.

Which HETATM records are part of a chain
----------------------------------------
``ATOM`` records are polymer records by definition. A ``HETATM`` record is one of three
things -- a modified residue inside a chain, a ligand, or solvent -- and its residue name
does not say which: a selenomethionine in a chain and a free glutamate in a binding site
are both ``HETATM``, and the glutamate carries a perfectly standard residue name. So the
decision is taken from what the file itself states, in this order (see
:func:`_hetatm_is_polymer`):

1. a ``MODRES`` record naming the residue makes it part of the polymer;
2. a ``HETATM`` group that comes after its chain's ``TER`` and is not itself followed by
   ``ATOM`` records of that chain is a ligand, whatever its name -- ``TER`` is the file's
   statement that the chain has ended;
3. otherwise a name in :data:`~dodo.constants.THREE_TO_ONE` is polymer, as before;
4. otherwise the chain's ``SEQRES`` decides: named there, polymer; absent, not;
5. with no ``SEQRES`` at all, the group is polymer only if ``ATOM`` records of the same
   chain follow it before any ``TER`` -- it sits *inside* the chain rather than after it.

A group that passes but carries no alpha carbon (an ``ACE`` or ``NH2`` cap) is not a
residue DODO can model and is dropped with a note. A polymer residue whose name DODO does
not know is kept, and reads as ``X`` in the sequence, because deleting it fabricates a
chain break.

What this reader deliberately does not carry
--------------------------------------------
:class:`~dodo.structure.Structure` has no column for atom serial numbers or formal
charges, so neither is stored. The serial field is still *decoded* (see
:func:`decode_hybrid36`), because a file whose serials DODO cannot read is a file worth
mentioning in ``structure.notes`` -- but an unreadable serial is not fatal, since
nothing downstream uses it.
"""

from __future__ import annotations

import gzip
import math
import re
from collections import Counter
from collections.abc import Callable, Iterable, Sequence
from pathlib import Path
from typing import Final

import numpy as np

from ..constants import ATOMIC_MASSES, THREE_TO_ONE
from ..exceptions import (
    EmptyStructureError,
    MalformedRecordError,
    StructureFileError,
    UnsupportedFormatError,
)
from ..structure import Structure, classify_experimental_method

__all__ = [
    "decode_hybrid36",
    "parse_pdb_lines",
    "read_pdb",
]

# ---------------------------------------------------------------------------
# Format constants
# ---------------------------------------------------------------------------

#: Field widths of the two PDB columns that overflow into hybrid-36 encoding.
_SERIAL_WIDTH: Final[int] = 5
_RESSEQ_WIDTH: Final[int] = 4

#: Minimum line length that can still hold a complete coordinate triple. Everything
#: past column 54 (occupancy, temperature factor, element, charge) is optional, and
#: real files -- especially anything hand-edited or written by a modelling script --
#: routinely stop at 54, 66 or 78 rather than padding to 80.
_MIN_COORDINATE_COLUMNS: Final[int] = 54

#: Elements dropped unless ``keep_hydrogens`` is set. DODO's geometry is heavy-atom
#: based throughout, and deuterium is a hydrogen for that purpose.
_HYDROGEN_ELEMENTS: Final[frozenset[str]] = frozenset({"H", "D"})

#: Residue names that are solvent no matter which record type they arrive on. Some
#: modelling tools write waters as ATOM rather than HETATM, and ``TIP``/``SOL`` come from
#: MD-derived structures. Checked ahead of the polymer whitelist so that a water written
#: as an ATOM record cannot become a residue in the middle of a chain. Three characters
#: only, because that is the width of the resName field.
_SOLVENT_NAMES: Final[frozenset[str]] = frozenset({"HOH", "DOD", "WAT", "TIP", "SOL"})

#: Every element symbol, uppercased, plus ``D`` for deuterium. Columns 77-78 are trusted only
#: when they hold one of these: files in the pre-1996 layout carry an entry code and a line
#: number in columns 73-80, so a record past line 999 has digits there, and reading ``"10"``
#: as an element keeps hydrogens that should have been dropped and writes ``10`` back out.
# fmt: off
_ELEMENT_SYMBOLS: Final[frozenset[str]] = frozenset(
    {
        "H", "HE", "LI", "BE", "B", "C", "N", "O", "F", "NE", "NA", "MG", "AL", "SI", "P", "S",
        "CL", "AR", "K", "CA", "SC", "TI", "V", "CR", "MN", "FE", "CO", "NI", "CU", "ZN", "GA",
        "GE", "AS", "SE", "BR", "KR", "RB", "SR", "Y", "ZR", "NB", "MO", "TC", "RU", "RH", "PD",
        "AG", "CD", "IN", "SN", "SB", "TE", "I", "XE", "CS", "BA", "LA", "CE", "PR", "ND", "PM",
        "SM", "EU", "GD", "TB", "DY", "HO", "ER", "TM", "YB", "LU", "HF", "TA", "W", "RE", "OS",
        "IR", "PT", "AU", "HG", "TL", "PB", "BI", "PO", "AT", "RN", "FR", "RA", "AC", "TH",
        "PA", "U", "NP", "PU", "AM", "CM", "BK", "CF", "ES", "FM", "MD", "NO", "LR", "RF", "DB",
        "SG", "BH", "HS", "MT", "DS", "RG", "CN", "NH", "FL", "MC", "LV", "TS", "OG", "D",
    }
)
# fmt: on

_GZIP_MAGIC: Final[bytes] = b"\x1f\x8b"

#: The UTF-8 byte-order mark some Windows tools put at the start of a text file.
_UTF8_BOM: Final[bytes] = b"\xef\xbb\xbf"

#: Accepted names, after any ``.gz`` has been peeled off. ``.pdb1``/``.pdb2`` are
#: biological-assembly files as served by the RCSB, and ``.ent`` is the name the PDB's
#: own FTP mirrors use.
_ACCEPTED_SUFFIX: Final[re.Pattern[str]] = re.compile(r"\.(pdb|ent)\d*\Z", re.IGNORECASE)

#: Code points handed out as stand-in chain labels while a structure is being assembled: the
#: Unicode Private Use Area, which no structure file uses for a chain id.
_RUN_TOKEN_BASE: Final[int] = 0xE000
_RUN_TOKEN_COUNT: Final[int] = 0xF8FF - 0xE000 + 1


# ---------------------------------------------------------------------------
# File plumbing shared by every text reader in this package
# ---------------------------------------------------------------------------


def _read_file_bytes(path: Path) -> bytes:
    """Read a file whole, decompressing it when it is gzip and dropping a UTF-8 byte-order mark.

    The one place DODO decides whether a file is compressed, and it decides from the first two
    bytes rather than from the name. Names are wrong in both directions: RCSB serves
    ``x.cif.gz``, a download tool decompresses it without renaming it, and a compressed file is
    just as often saved without its ``.gz``. Asking the name in one reader and the bytes in
    another is how a file one function wrote could not be read by the next.

    Raises
    ------
    StructureFileError
        If the file cannot be read, or starts with the gzip magic number and does not
        decompress.
    """
    try:
        raw = path.read_bytes()
    except OSError as error:
        raise StructureFileError(f"Could not read {path}: {error}") from error
    if raw[:2] == _GZIP_MAGIC:
        try:
            raw = gzip.decompress(raw)
        except (OSError, EOFError) as error:
            raise StructureFileError(
                f"{path} looks gzipped but could not be decompressed: {error}"
            ) from error
    if raw[:3] == _UTF8_BOM:
        # A byte-order mark is not content. Left in place it glues itself to the first record
        # name, so a PDB whose first line is an ATOM record loses that atom, a FASTA loses its
        # first record, and an mmCIF has no ``data_`` line at all.
        raw = raw[3:]
    return raw


def _split_lines(text: str) -> list[str]:
    r"""Split text on line terminators -- ``\n``, ``\r\n`` and bare ``\r`` -- and nothing else.

    ``str.splitlines`` also breaks at form feed, vertical tab, the C1 control ``\x85``, the
    file/group/record separators and U+2028/U+2029. None of those ends a line in PDB or in
    STAR, and all of them occur inside real values: ``\x85`` is the Windows-1252 ellipsis
    and the second byte of a UTF-8 ``Å``. Breaking there cuts a quoted mmCIF value in half,
    which makes the whole file unreadable, and turns the tail of a REMARK into a record of
    its own.

    Returns exactly what ``splitlines`` returns for text that holds only real terminators,
    including no empty final element after a trailing newline.
    """
    if "\r" in text:
        text = text.replace("\r\n", "\n").replace("\r", "\n")
    lines = text.split("\n")
    if lines and not lines[-1]:
        lines.pop()
    return lines


def _run_token(index: int) -> str:
    """Return a stand-in chain label, unique per ``index``, at most four characters long.

    :meth:`~dodo.structure.Structure.from_atom_records` starts a new chain wherever the chain
    label changes and reports a residue identity seen under one label twice. Two chains that
    share a chain id therefore need different labels while the structure is assembled, and
    the real id is put back afterwards. Appending a marker to the id cannot do it for more
    than two such chains without the marker reaching the user; a label drawn from the
    Private Use Area cannot collide with any id a file holds.
    """
    token = chr(_RUN_TOKEN_BASE + index % _RUN_TOKEN_COUNT)
    index //= _RUN_TOKEN_COUNT
    while index:
        token = chr(_RUN_TOKEN_BASE + index % _RUN_TOKEN_COUNT) + token
        index //= _RUN_TOKEN_COUNT
    return token


def _restore_chain_ids(structure: Structure, chain_id_of_token: dict[str, str]) -> None:
    """Put real chain ids back in place of the stand-in labels, on the chains and in the notes."""
    for chain in structure.chains:
        chain.chain_id = chain_id_of_token.get(chain.chain_id, chain.chain_id)
    if any(_RUN_TOKEN_BASE <= ord(ch) <= 0xF8FF for note in structure.notes for ch in note):
        # Longest first: past 6,400 chains a label is two characters, each of which is also
        # some other chain's whole label.
        tokens = sorted(chain_id_of_token, key=len, reverse=True)
        restored = []
        for note in structure.notes:
            for token in tokens:
                if token in note:
                    note = note.replace(token, chain_id_of_token[token])
            restored.append(note)
        structure.notes[:] = restored


# ---------------------------------------------------------------------------
# Hybrid-36
# ---------------------------------------------------------------------------


def decode_hybrid36(field: str, width: int) -> int:
    """Decode a PDB hybrid-36 integer field.

    Hybrid-36 is what real files use once a fixed-width integer column overflows, and
    the EM assemblies DODO targets overflow the five-column atom serial routinely: an
    ordinary ribosome or virus capsid entry passes 99,999 atoms. The encoding is plain
    decimal while the value fits, then unsigned base 36 with an uppercase leading
    digit, then base 36 with a lowercase leading digit. For a five-column field that
    means ``99999`` is followed by ``A0000`` = 100000 and, much later, ``a0000``; for a
    four-column field ``9999`` is followed by ``A000`` = 10000.

    Parameters
    ----------
    field
        The raw column text. Surrounding whitespace is ignored.
    width
        Width of the field in columns: 5 for an atom serial, 4 for a residue sequence
        number. The decimal/base-36 boundary depends on it.

    Returns
    -------
    int
        The decoded value. Decimal fields may be negative, which is legal (and
        common) for residue sequence numbers; base-36 fields never are.

    Raises
    ------
    ValueError
        If ``width`` is not positive, or the field is empty, or it is neither a decimal
        integer nor a well-formed base-36 value of exactly ``width`` characters.

    Examples
    --------
    >>> decode_hybrid36("99999", 5), decode_hybrid36("A0000", 5)
    (99999, 100000)
    >>> decode_hybrid36("9999", 4), decode_hybrid36("A000", 4)
    (9999, 10000)
    """
    if width < 1:
        raise ValueError(f"Field width must be positive, got {width}.")
    text = field.strip()
    if not text:
        raise ValueError("Cannot decode an empty hybrid-36 field.")

    first = text[0]
    if first == "-" or first.isdigit():
        try:
            return int(text)
        except ValueError:
            raise ValueError(f"{text!r} is not a decimal integer.") from None

    if len(text) != width:
        raise ValueError(
            f"A base-36 hybrid-36 value must fill all {width} columns, but {text!r} "
            f"has {len(text)}."
        )
    # The powers are wrapped in int() because typeshed types int.__pow__ as returning
    # Any (a negative exponent yields a float), which would leak Any into the result.
    digit_span = int(36 ** (width - 1))
    # The case of the *leading* character selects the range, so a mixed-case field is
    # ambiguous rather than merely unusual: int(x, 36) is case-insensitive and would
    # silently decode "Aa000" as if it were "AA000".
    if first.isupper():
        if any(character.islower() for character in text):
            raise ValueError(f"Mixed-case hybrid-36 value {text!r} is ambiguous.")
        case_offset = 0
    elif first.islower():
        if any(character.isupper() for character in text):
            raise ValueError(f"Mixed-case hybrid-36 value {text!r} is ambiguous.")
        case_offset = 26 * digit_span
    else:
        raise ValueError(f"{text!r} is not a valid hybrid-36 value.")

    try:
        raw = int(text, 36)
    except ValueError:
        raise ValueError(f"{text!r} is not a valid base-36 value.") from None
    return raw - 10 * digit_span + int(10**width) + case_offset


# ---------------------------------------------------------------------------
# Element inference
# ---------------------------------------------------------------------------


def _infer_element(name_field: str) -> str:
    """Infer an element symbol from an atom-name field that has no element column.

    Older depositions and anything hand-edited or written by a modelling script often
    stop the line at column 66 or 78, leaving columns 76-78 empty. Guessing here beats
    handing the structure on with a blank element, because the element drives both
    hydrogen filtering and the atomic-mass lookup.

    Parameters
    ----------
    name_field
        Columns 12-16 of the record, sliced but *not* stripped: the leading space is
        the only thing distinguishing an alpha carbon from a calcium ion.

    Returns
    -------
    str
        Uppercase element symbol, or ``""`` if the field contains no letters.
    """
    field = name_field.ljust(4)
    stripped = field.strip()
    if not stripped:
        return ""
    if field[0] == " ":
        # Element symbols are right-justified in columns 12-13, so a name that leaves
        # column 12 blank has a one-letter element in column 13: " CA " is C, "CA  "
        # is calcium.
        if field[1].isalpha():
            return field[1].upper()
    else:
        # A fully occupied name field is either a two-letter element -- selenium in a
        # selenomethionine is written "SE  " -- or a four-character hydrogen name such
        # as "HG12" or the old-style digit-first "1HG2". Take the two-letter reading
        # only when it names an element DODO has data for; that keeps MSE's selenium
        # right without inventing elements for files that left-justify their names.
        candidate = field[:2].strip().upper()
        if candidate in ATOMIC_MASSES:
            return candidate
    for character in stripped:
        if character.isalpha():
            return character.upper()
    return ""


# ---------------------------------------------------------------------------
# Alternate conformers
# ---------------------------------------------------------------------------


def _alternate_location_mask(
    segment_labels: Sequence[str],
    residue_numbers: Sequence[int],
    insertion_codes: Sequence[str],
    alt_locs: Sequence[str],
) -> np.ndarray:
    """Select one conformer per residue from records carrying altLoc indicators.

    A residue is identified by what it *is* -- chain label, sequence number, insertion code --
    and not by where its records sit. Most files interleave the conformers within each
    residue, but a file written conformer by conformer (every altLoc A atom of a stretch,
    then every altLoc B atom) is just as legal, and grouping by contiguous run keeps both
    copies of every residue in one: the stretch is read twice over, each residue gets two
    alpha carbons' worth of atoms, and nothing looks wrong because no alternate ever appears
    twice in a row. The mmCIF reader was fixed for exactly this; this is the same fix.

    Parameters
    ----------
    segment_labels
        Per-atom chain label, TER-splitting already applied.
    residue_numbers
        Per-atom decoded residue sequence number.
    insertion_codes
        Per-atom insertion code, ``""`` when absent.
    alt_locs
        Per-atom altLoc character, ``""`` when absent.

    Returns
    -------
    np.ndarray
        Boolean mask over the records, ``True`` for the atoms to keep.
    """
    n = len(alt_locs)
    codes = np.fromiter((ord(alt) if alt else 0 for alt in alt_locs), dtype=np.int64, count=n)
    blank = codes == 0
    carrying = np.flatnonzero(~blank)

    # Only records that carry an altLoc need grouping, and only among themselves: a blank
    # record is kept whatever its residue's alternates do.
    _, label_code = np.unique(
        np.asarray(segment_labels, dtype=np.str_)[carrying], return_inverse=True
    )
    _, icode_code = np.unique(
        np.asarray(insertion_codes, dtype="<U1")[carrying], return_inverse=True
    )
    numbers = np.asarray(residue_numbers, dtype=np.int64)[carrying]
    identity = np.stack([label_code.astype(np.int64), numbers, icode_code.astype(np.int64)], axis=1)
    _, group = np.unique(identity, axis=0, return_inverse=True)
    group = np.asarray(group).reshape(-1)
    n_groups = int(group.max()) + 1 if group.size else 0

    # Alternates are written in descending occupancy, so 'A' is the one to keep;
    # ranking it below every other code makes a per-residue minimum pick it whenever
    # it is present. When it is *not* -- a residue modelled only as 'B' happens in
    # real depositions -- the minimum falls back to the first code that is there.
    # Dropping such a residue outright would fabricate exactly the phantom chain break
    # that the MSE bug used to produce.
    rank = np.where(codes[carrying] == ord("A"), 1, codes[carrying])
    preferred = np.full(n_groups, np.iinfo(np.int64).max, dtype=np.int64)
    np.minimum.at(preferred, group, rank)
    mask: np.ndarray = blank.copy()
    mask[carrying] = rank == preferred[group]
    return mask


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------


def read_pdb(
    path: str | Path,
    *,
    model: int | None = None,
    keep_hydrogens: bool = False,
    on_progress: Callable[[int], None] | None = None,
) -> Structure:
    """Read a PDB-format file into a :class:`~dodo.structure.Structure`.

    Parameters
    ----------
    path
        Path to a ``.pdb``, ``.PDB``, ``.ent`` or biological-assembly ``.pdb1`` file,
        optionally gzipped. Gzip is detected from the file's magic bytes as well as
        from the ``.gz`` suffix, so a compressed file that was renamed still reads.
    model
        Which model to read, 1-based. ``None`` (the default) reads the first.
    keep_hydrogens
        Keep hydrogen and deuterium atoms. Off by default because every geometric
        operation in DODO is heavy-atom based. The count is recorded in
        ``structure.notes`` either way.

    Returns
    -------
    Structure
        The parsed structure, with ``notes`` describing anything skipped, inferred or
        deduplicated along the way.

    Raises
    ------
    UnsupportedFormatError
        If the extension is not one of the PDB-format extensions.
    StructureFileError
        If the file cannot be read or decompressed, or ``model`` does not exist.
    MalformedRecordError
        If an atom record is too short to hold coordinates, or its coordinates or
        residue sequence number cannot be parsed.
    EmptyStructureError
        If the file holds no polymer atoms at all.
    """
    file_path = Path(path)
    name = file_path.name
    if name.lower().endswith(".gz"):
        name = name[: -len(".gz")]
    if not _ACCEPTED_SUFFIX.search(name):
        raise UnsupportedFormatError(
            f"{file_path.name!r} is not a PDB-format file name. Accepted: .pdb, .PDB, "
            f".ent, .pdb1 (and other assembly numbers), each optionally .gz. mmCIF "
            f"files need DODO's mmCIF reader instead."
        )
    return _parse_pdb_bytes(
        _read_file_bytes(file_path),
        source=str(file_path),
        model=model,
        keep_hydrogens=keep_hydrogens,
        on_progress=on_progress,
    )


def _parse_pdb_bytes(
    raw: bytes,
    *,
    source: str | None,
    model: int | None = None,
    keep_hydrogens: bool = False,
    on_progress: Callable[[int], None] | None = None,
) -> Structure:
    """Parse the decompressed bytes of a PDB file.

    Separate from :func:`read_pdb` so that :func:`~dodo.io.read_structure`, which has to read
    the file to decide its format, does not then read it a second time -- and so that PDB
    content under a name :func:`read_pdb` would refuse (no extension at all) still has a way
    in.
    """
    # latin-1, not utf-8: this is a fixed-column format, and latin-1 is the only codec
    # that guarantees one character per byte. A single non-ASCII byte in an author name
    # in a TITLE or JRNL record would otherwise shift every subsequent column of the
    # decoded text, silently corrupting coordinates.
    return parse_pdb_lines(
        _split_lines(raw.decode("latin-1")),
        source=source,
        model=model,
        keep_hydrogens=keep_hydrogens,
        on_progress=on_progress,
    )


def _atom_record_follows(records: list[str], index: int, chain_id: str) -> tuple[bool, int]:
    """Report whether an ``ATOM`` record of ``chain_id`` follows the HETATM records at ``index``.

    Looks past the rest of the HETATM group (and any further HETATM groups of the same chain)
    to the first record that settles it: an ``ATOM`` record of the same chain means the group
    sits inside, or opens, a polymer run; a ``TER``, the end of the model, or a record of
    another chain means it does not.

    Returns
    -------
    tuple[bool, int]
        The answer, and the index of the record that settled it -- every HETATM record of this
        chain before that index has the same answer, so the caller need not ask again.
    """
    total = len(records)
    position = index + 1
    while position < total:
        record = records[position]
        head = record[:6]
        if head.startswith("HETATM"):
            if record[21:22].strip() != chain_id:
                return False, position
        elif head.startswith("ATOM"):
            return record[21:22].strip() == chain_id, position
        elif head.startswith(("TER", "END", "MODEL")):
            return False, position
        position += 1
    return False, total


def parse_pdb_lines(
    lines: Iterable[str],
    *,
    source: str | None = None,
    model: int | None = None,
    keep_hydrogens: bool = False,
    on_progress: Callable[[int], None] | None = None,
) -> Structure:
    """Parse PDB-format records into a :class:`~dodo.structure.Structure`.

    Parameters
    ----------
    lines
        The records, one per string. Line terminators are tolerated. Consumed once,
        so a file handle or generator is fine.
    source
        Provenance string stored on the structure, for error messages.
    model
        Which model to read, 1-based. ``None`` reads the first. Models are counted
        positionally, in file order; see the module docstring for how frames are
        delimited when ``MODEL``/``ENDMDL`` records are missing or unbalanced.
    keep_hydrogens
        Keep hydrogen and deuterium atoms rather than dropping them.

    Returns
    -------
    Structure
        The parsed structure. ``Chain.uniprot_id`` is filled from ``DBREF`` records
        naming UniProt, and ``Chain.full_sequence`` from ``SEQRES``.

    Raises
    ------
    StructureFileError
        If ``model`` is not positive, or exceeds the number of models present.
    MalformedRecordError
        If an atom record is too short to hold coordinates, if its coordinates or residue
        sequence number cannot be parsed, or if a coordinate of an atom that would be kept
        is not finite (``nan``, ``inf``, or a number too large for a float).
    EmptyStructureError
        If no polymer atoms were found.
    """
    target_model = 1 if model is None else int(model)
    if target_model < 1:
        raise StructureFileError(f"Models are numbered from 1; got model={model!r}.")

    # Held as a list because deciding whether a HETATM group belongs to a chain can mean
    # looking at the records that follow it. A generator is consumed here, once.
    records: list[str] = lines if isinstance(lines, list) else list(lines)
    if records:
        # A byte-order mark that survived decoding: U+FEFF if the caller decoded UTF-8, the
        # three characters below if it decoded latin-1. Either way it is glued to the first
        # record name, and that record would not be recognised.
        first = records[0]
        if first.startswith("\ufeff"):
            records = [first[1:], *records[1:]]
        elif first.startswith("\xef\xbb\xbf"):
            records = [first[3:], *records[1:]]

    xyz_rows: list[tuple[float, float, float]] = []
    atom_names: list[str] = []
    elements: list[str] = []
    residue_names: list[str] = []
    residue_numbers: list[int] = []
    insertion_codes: list[str] = []
    occupancies: list[float] = []
    b_factors: list[float] = []
    segment_labels: list[str] = []
    alt_locs: list[str] = []
    #: Positions, in the lists above, of HETATM atoms kept as polymer under a residue name
    #: DODO does not know. Checked for an alpha carbon once the whole model has been read.
    unknown_hetatm_positions: list[int] = []

    seqres_codes: dict[str, list[str]] = {}
    seqres_names: dict[str, set[str]] = {}
    seqres_declared: dict[str, int] = {}
    modres: set[tuple[str, str, str, str]] = set()
    dbref_hits: list[tuple[str, str]] = []
    dbref1_uniprot_chains: set[str] = set()
    expdta_lines: list[str] = []

    skipped_names: Counter[str] = Counter()
    ligand_names: Counter[str] = Counter()
    unrecognized_polymer_names: Counter[str] = Counter()
    invalid_elements: Counter[str] = Counter()
    n_hydrogens = 0
    n_unreadable_serials = 0
    n_unreadable_optional_fields = 0
    n_inferred_elements = 0
    n_ter_splits = 0

    # Model framing. ``n_frames`` counts every frame seen so far, whether it was opened
    # by a MODEL record or implicitly by a coordinate record outside one; ``open_frame``
    # is the 1-based number of the frame currently open, or 0 when none is. A file with
    # no MODEL record at all therefore has exactly one, implicit, model.
    n_frames = 0
    open_frame = 0
    n_other_model_atoms = 0
    n_unclosed_models = 0
    n_stray_endmdl = 0

    # Chain bookkeeping. Each run of a chain id gets a stand-in label (see _run_token): the
    # same label as the id's previous run when nothing but other chains came between them,
    # a new one when a TER closed the previous run. ``generation`` counts those TERs per id.
    current_token: str | None = None
    current_chain_id: str | None = None
    break_pending = False
    generation: dict[str, int] = {}
    token_of: dict[tuple[str, int], str] = {}
    chain_id_of_token: dict[str, str] = {}
    ter_since_label: set[str] = set()
    #: Chain ids whose polymer run a TER has closed, and the id of the run now open.
    terminated: set[str] = set()
    open_run_chain: str | None = None
    last_coordinate_chain: str | None = None

    # The HETATM decision is taken once per group and reused for the rest of its records.
    het_key: tuple[str, str, str] | None = None
    het_keep = False
    het_known = False
    het_ligand = False
    follow_chain: str | None = None
    follow_until = -1
    follow_result = False

    for line_number, raw_line in enumerate(records, start=1):
        line = raw_line.rstrip("\r\n")
        record = line[:6]

        if record.startswith(("ATOM", "HETATM")):
            if open_frame == 0:
                # A coordinate record with no model open opens one: the whole of a file
                # that has no MODEL records, a frame separated from the previous one by
                # a bare ENDMDL, or coordinates preceding the first MODEL record.
                n_frames += 1
                open_frame = n_frames
            if open_frame != target_model:
                # Counted, never merely dropped: an atom that leaves this reader
                # unaccounted for is the failure mode the rewrite exists to remove.
                n_other_model_atoms += 1
                continue
            if len(line) < _MIN_COORDINATE_COLUMNS:
                raise MalformedRecordError(
                    f"Atom record is only {len(line)} columns long; coordinates need at "
                    f"least {_MIN_COORDINATE_COLUMNS}",
                    line_number,
                    line,
                )

            residue_name = line[17:20].strip().upper()
            chain_id = line[21:22].strip()
            last_coordinate_chain = chain_id
            if residue_name in _SOLVENT_NAMES:
                # Ahead of everything else, so a water written as an ATOM record cannot
                # become a residue in the middle of a chain.
                skipped_names[residue_name or "(blank)"] += 1
                continue

            is_hetatm = record.startswith("HETATM")
            if is_hetatm:
                key = (chain_id, line[22:27], residue_name)
                if key != het_key:
                    het_key = key
                    het_known = residue_name in THREE_TO_ONE
                    het_ligand = False
                    in_open_run = open_run_chain == chain_id
                    numbered = key[1]
                    if modres and (
                        (chain_id, numbered[:4].strip(), numbered[4:].strip(), residue_name)
                        in modres
                    ):
                        # MODRES names this very residue as a modification of a polymer
                        # residue. Nothing else in the format says it more directly.
                        het_keep = True
                    elif het_known and in_open_run:
                        # A selenomethionine in the middle of its chain: the common case,
                        # and the one that needs no further look.
                        het_keep = True
                    else:
                        after_ter = chain_id in terminated and not in_open_run
                        chain_seqres = seqres_names.get(chain_id)
                        follows = False
                        if after_ter or (not het_known and chain_seqres is None):
                            if follow_chain == chain_id and line_number - 1 < follow_until:
                                follows = follow_result
                            else:
                                follows, follow_until = _atom_record_follows(
                                    records, line_number - 1, chain_id
                                )
                                follow_chain, follow_result = chain_id, follows
                        if after_ter and not follows:
                            # After the TER that closed its chain, and not the start of
                            # another run of it: a ligand that shares the chain's id. A
                            # free amino acid is one however standard its name is.
                            het_keep = False
                            het_ligand = het_known
                        elif het_known:
                            het_keep = True
                        elif chain_seqres is not None:
                            het_keep = residue_name in chain_seqres
                        else:
                            het_keep = follows
                if not het_keep:
                    if het_ligand:
                        ligand_names[residue_name] += 1
                    else:
                        skipped_names[residue_name or "(blank)"] += 1
                    continue
            elif residue_name not in THREE_TO_ONE:
                # Kept, not skipped: an ATOM record is a polymer record by definition,
                # and dropping it would break the chain. It will read as 'X' in the
                # sequence, which is honest.
                unrecognized_polymer_names[residue_name or "(blank)"] += 1

            try:
                decode_hybrid36(line[6:11], _SERIAL_WIDTH)
            except ValueError:
                # Nothing downstream uses the serial, so an unreadable one is worth a
                # note rather than a refusal to read the file.
                n_unreadable_serials += 1

            resseq_field = line[22:26]
            try:
                residue_number = int(resseq_field)
            except ValueError:
                try:
                    residue_number = decode_hybrid36(resseq_field, _RESSEQ_WIDTH)
                except ValueError as error:
                    raise MalformedRecordError(
                        f"Unreadable residue sequence number {resseq_field!r}: {error}",
                        line_number,
                        line,
                    ) from error

            try:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
            except ValueError as error:
                raise MalformedRecordError(
                    f"Unreadable coordinates: {error}", line_number, line
                ) from error

            element = line[76:78].strip().upper()
            if element not in _ELEMENT_SYMBOLS:
                if element:
                    invalid_elements[element] += 1
                else:
                    n_inferred_elements += 1
                element = _infer_element(line[12:16])
            if element in _HYDROGEN_ELEMENTS:
                n_hydrogens += 1
                if not keep_hydrogens:
                    continue

            # ``float`` reads "nan", "inf" and "1e999" without complaint, and a structure
            # holding one fails much later, inside a KD-tree, with an error that names no
            # atom. The sum is the cheap test -- it is non-finite whenever a term is -- and
            # the exact test runs only when it trips.
            total = x + y + z
            if total - total != 0.0 and not (
                math.isfinite(x) and math.isfinite(y) and math.isfinite(z)
            ):
                raise MalformedRecordError(
                    f"Atom {line[12:16].strip()!r} of residue {residue_name} "
                    f"{chain_id}{line[22:27].strip()} has a non-finite coordinate "
                    f"({line[30:54].strip()!r}); DODO will not place an atom at NaN or infinity",
                    line_number,
                    line,
                )

            occupancy = 1.0
            occupancy_field = line[54:60].strip()
            if occupancy_field:
                try:
                    occupancy = float(occupancy_field)
                except ValueError:
                    n_unreadable_optional_fields += 1
            b_factor = 0.0
            b_factor_field = line[60:66].strip()
            if b_factor_field:
                try:
                    b_factor = float(b_factor_field)
                except ValueError:
                    n_unreadable_optional_fields += 1

            if current_token is None or chain_id != current_chain_id or break_pending:
                if chain_id in ter_since_label:
                    # A TER closed this id's previous run, so this is another chain that
                    # happens to carry the same id, not more of the same one. Ignoring the
                    # TER is how two chains both labelled 'A' used to be merged into one.
                    ter_since_label.discard(chain_id)
                    generation[chain_id] = generation.get(chain_id, 0) + 1
                    n_ter_splits += 1
                run = (chain_id, generation.get(chain_id, 0))
                token = token_of.get(run)
                if token is None:
                    token = _run_token(len(token_of))
                    token_of[run] = token
                    chain_id_of_token[token] = chain_id
                current_token = token
                current_chain_id = chain_id
                break_pending = False
                open_run_chain = chain_id
                terminated.discard(chain_id)

            if is_hetatm and not het_known:
                unknown_hetatm_positions.append(len(xyz_rows))
            xyz_rows.append((x, y, z))
            atom_names.append(line[12:16].strip())
            elements.append(element)
            residue_names.append(residue_name)
            residue_numbers.append(residue_number)
            insertion_codes.append(line[26:27].strip())
            occupancies.append(occupancy)
            b_factors.append(b_factor)
            segment_labels.append(current_token)
            alt_locs.append(line[16:17].strip())
            if on_progress is not None:
                on_progress(1)

        elif record.startswith("TER"):
            # A TER ends a chain even when the next one reuses the id.
            if open_frame == target_model:
                break_pending = True
                open_run_chain = None
                if last_coordinate_chain is not None:
                    terminated.add(last_coordinate_chain)
                    ter_since_label.add(last_coordinate_chain)

        elif record.startswith("MODEL"):
            # Counted positionally rather than read from the serial in columns 10-14:
            # files written by modelling scripts contain things like "MODEL 1" with the
            # number left-justified, and DODO's own multi-model outputs are among them.
            if open_frame != 0:
                # No ENDMDL closed the previous frame. Letting this MODEL end it is an
                # inference -- the alternative, treating both blocks as one model, is
                # the merge this reader must never perform -- so it is recorded.
                n_unclosed_models += 1
            n_frames += 1
            open_frame = n_frames
            break_pending = False

        elif record.startswith("ENDMDL"):
            if open_frame == 0:
                n_stray_endmdl += 1
            open_frame = 0
            break_pending = False

        elif record.startswith("EXPDTA"):
            # How DODO tells a measurement from a prediction. The record is free text and may
            # be continued over several lines, so they are joined rather than the first taken.
            expdta_lines.append(line[10:].strip())

        elif record.startswith("SEQRES"):
            seqres_chain = line[11:12].strip()
            cells = line[19:70]
            names = [cells[i : i + 3].strip().upper() for i in range(0, len(cells), 4)]
            named = [name for name in names if name]
            seqres_codes.setdefault(seqres_chain, []).extend(
                THREE_TO_ONE.get(name, "X") for name in named
            )
            seqres_names.setdefault(seqres_chain, set()).update(named)
            declared = line[13:17].strip()
            if declared.isdigit():
                seqres_declared[seqres_chain] = int(declared)

        elif record.startswith("MODRES"):
            # resName 13-15, chainID 17, seqNum 19-22, iCode 23.
            modres.add(
                (
                    line[16:17].strip(),
                    line[18:22].strip(),
                    line[22:23].strip(),
                    line[12:15].strip().upper(),
                )
            )

        elif record.startswith("DBREF"):
            tag = record.strip()
            dbref_chain = line[12:13].strip()
            if tag == "DBREF":
                if line[26:32].strip().upper() == "UNP":
                    dbref_hits.append((dbref_chain, line[33:41].strip()))
            elif tag == "DBREF1":
                # DBREF1/DBREF2 pairs carry accessions too long for the DBREF layout;
                # the database name is on the DBREF1 line and the accession on DBREF2.
                if line[26:32].strip().upper() == "UNP":
                    dbref1_uniprot_chains.add(dbref_chain)
            elif tag == "DBREF2" and dbref_chain in dbref1_uniprot_chains:
                dbref_hits.append((dbref_chain, line[18:40].strip()))

    total_models = max(n_frames, 1)
    if target_model > total_models:
        where = f" in {source}" if source else ""
        raise StructureFileError(
            f"Model {target_model} was requested but there are only {total_models} model(s){where}."
        )

    # A HETATM group the file marks as polymer but DODO has no name for is a residue only if
    # it has an alpha carbon. Capping groups (ACE, NH2, NME) are listed in SEQRES and sit
    # inside the chain's records, and are not residues: kept, each would be a residue with no
    # CA, and one of those makes every later step refuse the whole structure.
    capping_groups: Counter[str] = Counter()
    kept_unknown_hetatm: Counter[str] = Counter()
    if unknown_hetatm_positions:
        has_alpha_carbon: dict[tuple[str, int, str, str], bool] = {}
        group_of: list[tuple[str, int, str, str]] = []
        for position in unknown_hetatm_positions:
            group = (
                segment_labels[position],
                residue_numbers[position],
                insertion_codes[position],
                residue_names[position],
            )
            group_of.append(group)
            is_alpha = atom_names[position] == "CA" and elements[position] == "C"
            has_alpha_carbon[group] = has_alpha_carbon.get(group, False) or is_alpha
        dropped_positions = set()
        for position, group in zip(unknown_hetatm_positions, group_of, strict=True):
            if has_alpha_carbon[group]:
                kept_unknown_hetatm[group[3]] += 1
            else:
                capping_groups[group[3]] += 1
                dropped_positions.add(position)
        if dropped_positions:
            survivors = [i for i in range(len(xyz_rows)) if i not in dropped_positions]
            xyz_rows = [xyz_rows[i] for i in survivors]
            atom_names = [atom_names[i] for i in survivors]
            elements = [elements[i] for i in survivors]
            residue_names = [residue_names[i] for i in survivors]
            residue_numbers = [residue_numbers[i] for i in survivors]
            insertion_codes = [insertion_codes[i] for i in survivors]
            occupancies = [occupancies[i] for i in survivors]
            b_factors = [b_factors[i] for i in survivors]
            segment_labels = [segment_labels[i] for i in survivors]
            alt_locs = [alt_locs[i] for i in survivors]

    notes: list[str] = []
    if not xyz_rows:
        not_polymer = skipped_names + ligand_names + capping_groups
        detail = (
            f" {sum(not_polymer.values())} record(s) were skipped as solvent or "
            f"ligand ({_summarize(not_polymer)})."
            if not_polymer
            else ""
        )
        dropped_hydrogens = n_hydrogens and not keep_hydrogens
        hydrogen_detail = (
            f" {n_hydrogens} hydrogen atom(s) were dropped." if dropped_hydrogens else ""
        )
        # An empty requested model in a file that does have coordinates elsewhere is
        # much more often a wrong ``model=`` argument than an empty file, so say so.
        model_detail = (
            f" {n_other_model_atoms} atom record(s) belong to the other "
            f"{total_models - 1} model(s) of this file."
            if n_other_model_atoms
            else ""
        )
        raise EmptyStructureError(
            f"No polymer atoms found in model {target_model} of {source or 'the input'}."
            f"{detail}{hydrogen_detail}{model_detail}"
        )

    n_alternates_dropped = 0
    if any(alt_locs):
        keep = _alternate_location_mask(segment_labels, residue_numbers, insertion_codes, alt_locs)
        n_alternates_dropped = int(np.count_nonzero(~keep))
        if n_alternates_dropped:
            kept: list[int] = np.flatnonzero(keep).tolist()
            xyz_rows = [xyz_rows[i] for i in kept]
            atom_names = [atom_names[i] for i in kept]
            elements = [elements[i] for i in kept]
            residue_names = [residue_names[i] for i in kept]
            residue_numbers = [residue_numbers[i] for i in kept]
            insertion_codes = [insertion_codes[i] for i in kept]
            occupancies = [occupancies[i] for i in kept]
            b_factors = [b_factors[i] for i in kept]
            segment_labels = [segment_labels[i] for i in kept]

    b_factor_array = np.asarray(b_factors, dtype=np.float64)
    occupancy_array = np.asarray(occupancies, dtype=np.float64)
    structure = Structure.from_atom_records(
        xyz=np.asarray(xyz_rows, dtype=np.float64),
        atom_name=atom_names,
        element=elements,
        residue_name=residue_names,
        residue_number=residue_numbers,
        chain_id=segment_labels,
        insertion_code=insertion_codes,
        b_factor=b_factor_array,
        occupancy=occupancy_array,
        source=source,
    )
    structure.experimental_method = classify_experimental_method(" ".join(expdta_lines))
    _restore_chain_ids(structure, chain_id_of_token)

    notes.extend(
        _annotate_chains(
            structure,
            seqres_codes=seqres_codes,
            seqres_declared=seqres_declared,
            dbref_hits=dbref_hits,
        )
    )

    # Reported whenever more than one frame exists *or* any record was passed over,
    # never gated on having seen a MODEL record: a file whose frames are separated by
    # bare ENDMDL records has no MODEL records at all, and gating on them is how every
    # atom after the first ENDMDL used to vanish with an empty notes list.
    if total_models > 1 or n_other_model_atoms:
        ignored = (
            f"{n_other_model_atoms} atom record(s) belonging to the other model(s) were ignored"
            if n_other_model_atoms
            else "the other model(s) hold no atom records"
        )
        notes.append(f"Read model {target_model} of {total_models}; {ignored}.")
    if n_unclosed_models:
        notes.append(
            f"{n_unclosed_models} MODEL record(s) were not closed by an ENDMDL; each was "
            f"taken to end the model that preceded it rather than continue it."
        )
    if n_stray_endmdl:
        notes.append(f"{n_stray_endmdl} ENDMDL record(s) closed no open model and were ignored.")
    if skipped_names:
        notes.append(
            f"Skipped {sum(skipped_names.values())} record(s) whose residue name is not "
            f"a recognized polymer residue: {_summarize(skipped_names)}."
        )
    if ligand_names:
        notes.append(
            f"Skipped {sum(ligand_names.values())} HETATM record(s) of amino-acid ligand(s) "
            f"({_summarize(ligand_names)}): they come after the TER that ends their chain, so "
            f"they are bound molecules that share its chain id, not residues of it."
        )
    if capping_groups:
        notes.append(
            f"Skipped {sum(capping_groups.values())} HETATM record(s) of group(s) the file "
            f"lists in a chain but which have no alpha carbon ({_summarize(capping_groups)}). "
            f"DODO models one alpha carbon per residue, so a terminal cap or other "
            f"non-amino-acid group is not a residue it can keep."
        )
    if kept_unknown_hetatm:
        notes.append(
            f"Kept {sum(kept_unknown_hetatm.values())} HETATM record(s) of modified "
            f"residue(s) DODO has no one-letter code for "
            f"({_summarize(kept_unknown_hetatm)}): the file places them in a chain (MODRES, "
            f"SEQRES, or their position among its ATOM records), so they were kept rather "
            f"than leave a hole in it. They read as 'X' in the sequence."
        )
    if unrecognized_polymer_names:
        notes.append(
            f"Kept {sum(unrecognized_polymer_names.values())} ATOM record(s) with an "
            f"unrecognized residue name ({_summarize(unrecognized_polymer_names)}); they "
            f"read as 'X' in the sequence."
        )
    notes.extend(_non_protein_chain_notes(structure))
    if n_hydrogens:
        notes.append(
            f"{n_hydrogens} hydrogen/deuterium atom(s) "
            f"{'kept' if keep_hydrogens else 'dropped (DODO geometry is heavy-atom based)'}."
        )
    if n_alternates_dropped:
        notes.append(
            f"Dropped {n_alternates_dropped} alternate-conformer atom(s); one conformer "
            f"per residue was kept, preferring altLoc 'A'."
        )
    if n_ter_splits:
        notes.append(
            f"{n_ter_splits} TER record(s) separated two runs of the same chain id; they "
            f"were kept as separate chains rather than merged."
        )
    if n_inferred_elements:
        notes.append(
            f"Inferred the element of {n_inferred_elements} atom(s) from the atom name "
            f"because columns 76-78 were empty."
        )
    if invalid_elements:
        notes.append(
            f"Columns 77-78 of {sum(invalid_elements.values())} atom record(s) hold text "
            f"that is not an element symbol ({_summarize(invalid_elements)}); the element "
            f"of each was inferred from its atom name instead."
        )
    if n_unreadable_serials:
        notes.append(
            f"{n_unreadable_serials} atom serial(s) could not be decoded as decimal or "
            f"hybrid-36. Serials are not used by DODO, so the atoms were kept."
        )
    if n_unreadable_optional_fields:
        notes.append(
            f"{n_unreadable_optional_fields} occupancy/temperature-factor field(s) were "
            f"unreadable; defaults (1.0 / 0.0) were used."
        )
    per_atom_note = _per_atom_annotation_note(structure, b_factor_array, occupancy_array)
    if per_atom_note is not None:
        notes.append(per_atom_note)
    structure.notes.extend(notes)
    return structure


def _non_protein_chain_notes(structure: Structure) -> list[str]:
    """Name every chain that is not protein, and say what that means for the rest of DODO.

    A chain none of whose residues has an alpha carbon -- DNA, RNA, a lipid written as ATOM
    records -- is read faithfully, and is then the reason region identification and
    ``rebuild`` refuse the structure: DODO's geometry is one alpha carbon per residue. That
    refusal names residues, not the chain or the cause, so the reader says it here, where the
    file is still in view.
    """
    is_alpha = structure.atom_name == "CA"
    has_alpha = np.zeros(structure.n_residues, dtype=bool)
    has_alpha[structure.residue_index[is_alpha]] = True
    notes: list[str] = []
    for chain in structure.chains:
        span = chain.span.slice
        if has_alpha[span].any():
            continue
        names = Counter(str(name) for name in structure.residue_name[span])
        notes.append(
            f"Chain {chain.chain_id!r} is not protein: none of its {len(chain)} residue(s) "
            f"({_summarize(names)}) has an alpha carbon, as for DNA, RNA or a lipid. DODO "
            f"models polypeptides only -- one alpha carbon per residue -- so region "
            f"identification and rebuild() will refuse this structure while the chain is in "
            f"it. To work on the protein chains, drop this one first with "
            f"Structure.select_residues()."
        )
    return notes


def _per_atom_annotation_note(
    structure: Structure, b_factor: np.ndarray, occupancy: np.ndarray
) -> str | None:
    """Say so when a file's per-atom B-factors or occupancies will not survive a write.

    A :class:`~dodo.structure.Structure` keeps one B-factor and one occupancy per residue --
    the alpha carbon's, since for an AlphaFold model the column is per-residue pLDDT -- and
    both writers put that value on every atom of the residue. For a file whose atoms really do
    differ, a crystal structure above all, the other values are gone the moment it is read.
    That is by design; passing it over in silence is not.

    Parameters
    ----------
    structure
        The structure just built.
    b_factor, occupancy
        The per-atom values it was built from, in its atom order.
    """
    residue_of_atom = structure.residue_index
    b_differs = b_factor != structure.b_factor[residue_of_atom]
    occupancy_differs = occupancy != structure.occupancy[residue_of_atom]
    n_b = int(np.unique(residue_of_atom[b_differs]).size)
    n_occupancy = int(np.unique(residue_of_atom[occupancy_differs]).size)
    if not n_b and not n_occupancy:
        return None
    parts = []
    if n_b:
        parts.append(f"B-factors differ between the atoms of {n_b} residue(s)")
    if n_occupancy:
        parts.append(f"occupancies differ between the atoms of {n_occupancy} residue(s)")
    return (
        f"Per-atom {' and '.join(parts)}. A Structure keeps one value per residue, the "
        f"alpha carbon's (the first atom's where there is none), so a file written from it "
        f"carries that value on every atom of the residue and the other per-atom values are "
        f"not written back."
    )


def _annotate_chains(
    structure: Structure,
    *,
    seqres_codes: dict[str, list[str]],
    seqres_declared: dict[str, int],
    dbref_hits: list[tuple[str, str]],
) -> list[str]:
    """Attach SEQRES sequences and UniProt accessions to a structure's chains.

    Parameters
    ----------
    structure
        The structure whose chains are annotated, in place.
    seqres_codes
        One-letter deposited sequence per chain id, harvested from SEQRES.
    seqres_declared
        Residue count each chain's SEQRES header claims, for cross-checking.
    dbref_hits
        ``(chain_id, accession)`` pairs from DBREF records naming UniProt, in file
        order.

    Returns
    -------
    list[str]
        Notes describing any inconsistency found while annotating.
    """
    notes: list[str] = []

    uniprot_by_chain: dict[str, str] = {}
    conflicting: list[str] = []
    for chain_id, accession in dbref_hits:
        if not accession:
            continue
        existing = uniprot_by_chain.setdefault(chain_id, accession)
        if existing != accession and chain_id not in conflicting:
            conflicting.append(chain_id)
    if conflicting:
        notes.append(
            f"Chain(s) {', '.join(sorted(conflicting))} have DBREF records naming more "
            f"than one UniProt accession (a chimeric construct); the first was used."
        )

    full_sequences = {chain_id: "".join(codes) for chain_id, codes in seqres_codes.items()}
    for chain_id, sequence in full_sequences.items():
        declared = seqres_declared.get(chain_id)
        if declared is not None and declared != len(sequence):
            notes.append(
                f"SEQRES for chain {chain_id!r} declares {declared} residues but lists "
                f"{len(sequence)}; the listed residues were used."
            )

    present = {chain.chain_id for chain in structure.chains}
    for chain in structure.chains:
        # The *deposited* sequence, deliberately not the UniProt canonical isoform:
        # measuring missing residues against the isoform invents phantom termini for
        # every tagged or truncated construct.
        if chain.chain_id in full_sequences:
            chain.full_sequence = full_sequences[chain.chain_id]
        if chain.chain_id in uniprot_by_chain:
            chain.uniprot_id = uniprot_by_chain[chain.chain_id]

    unmodelled = sorted(set(full_sequences) - present)
    if unmodelled:
        notes.append(
            f"SEQRES describes chain(s) {', '.join(repr(c) for c in unmodelled)} that "
            f"have no coordinates in this model."
        )
    return notes


def _summarize(counts: Counter[str], limit: int = 5) -> str:
    """Render a residue-name histogram compactly for a provenance note.

    Parameters
    ----------
    counts
        Residue name to record count.
    limit
        How many of the most common names to name individually.

    Returns
    -------
    str
        Something like ``"HOH x412, ADP x2 and 3 more"``.
    """
    head = ", ".join(f"{name} x{count}" for name, count in counts.most_common(limit))
    remainder = len(counts) - limit
    return f"{head} and {remainder} more" if remainder > 0 else head
