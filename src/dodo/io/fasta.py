"""Reading FASTA, and working out which chain each record belongs to.

DODO needs a reference sequence when the input structure is missing residues -- a crystal or
cryo-EM structure models what it could see, and what it could not see is very often exactly the
disordered region DODO exists to rebuild. The reference says what should be there.

The hard part is not the format, it is the mapping. A FASTA downloaded from the RCSB names its
chains like this::

    >7R5J_11|Chains TA[auth I0], UA[auth I1], VA[auth I2], WA[auth I3]|Nucleoporin p58/p45|...

so one record covers four chains, each under two different names: the mmCIF ``label_asym_id``
and the author's own ``auth_asym_id``. DODO keys chains on the **author** id, because that is
what the reader uses and what a user sees in a viewer, so ``I0`` is the name that has to match --
but a hand-written FASTA is just as likely to say ``>I0`` or ``>chain I0``, and a biological
assembly renames every chain again (``I0-2``, ``I0-3``, ... for the symmetry copies).

Rather than pick one convention and make everyone else's file an error, :func:`match_chains`
tries the cheap exact answers first and falls back to matching on the sequence itself, which is
the one thing that cannot be renamed.

What counts as a sequence
-------------------------
A sequence line holds amino-acid letters. Lowercase is accepted, a trailing ``*`` (the stop
that translation tools append) is dropped, and ``-`` alignment gaps are removed. Anything else
is refused with the record and the character named, rather than carried into the sequence: a
"FASTA" pasted from a GenBank or UniProt flat-file view has a position number at the start of
every line, and reading ``1MKV...61AGS`` as a sequence builds a protein with residues called
``1`` and ``6``. The non-standard letters ``X``, ``U``, ``B``, ``Z``, ``O`` and ``J`` are legal
here -- they are sequence -- and what a predictor makes of them is decided where it is called.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from ..exceptions import InvalidParameterError, StructureFileError
from .pdb import _read_file_bytes, _split_lines

__all__ = [
    "FastaRecord",
    "match_chains",
    "parse_fasta",
    "read_fasta",
]

#: ``LABEL[auth AUTH]`` or a bare ``LABEL`` inside an RCSB "Chains ..." header field.
_CHAIN_TOKEN = re.compile(r"\s*([^\s,\[\]]+)\s*(?:\[\s*auth\s+([^\]]+?)\s*\])?\s*$")

#: Trailing ``-2``, ``-3``, ... that a biological-assembly file appends to duplicate a chain.
_ASSEMBLY_COPY_SUFFIX = re.compile(r"^(.*?)-\d+$")

#: Header prefixes that carry no chain information, so the first token is not a chain id.
_DATABASE_PREFIXES = frozenset({"sp", "tr", "gi", "ref", "pdb", "gb", "emb", "dbj"})

#: Shortest stretch of consecutive residues a chain must have before it is matched to a record
#: on sequence alone.
#:
#: A chain is matched by finding its residues in a record's sequence, and a short stretch is
#: found by chance. MEASURED, natural amino-acid composition, an unrelated stretch of n
#: residues against one record of 3,000: n = 3 is found 44% of the time, n = 4 3.6%, n = 5
#: 0.27%, n = 6 0.01% (against a record of 300: 6.4%, 0.39%, 0.02%, none in 20,000). Below
#: five, "it occurs in the record" is not evidence the chain is that protein, and the chain is
#: reported as unmatched instead -- name it in a header, or pass ``sequences=``.
_MIN_SEQUENCE_MATCH_LENGTH = 5


@dataclass(frozen=True, slots=True)
class FastaRecord:
    """One FASTA entry, with every chain id its header names."""

    header: str
    sequence: str
    #: Chain ids this record claims, most specific first: author ids before label ids, because
    #: the author id is what DODO keys chains on.
    chain_ids: tuple[str, ...]
    description: str = ""
    #: Author ids (or bare ids without an author/label distinction). ``None`` preserves the
    #: convention of manually constructed records: every entry of chain_ids is authoritative.
    author_chain_ids: tuple[str, ...] | None = None

    def __str__(self) -> str:
        chains = ", ".join(self.chain_ids) if self.chain_ids else "no chain named"
        return f"{len(self.sequence)} residues [{chains}] {self.description}".rstrip()


def _strip_assembly_copy(chain_id: str) -> str:
    """``"I0-3"`` -> ``"I0"``. A biological assembly numbers its symmetry copies this way."""
    match = _ASSEMBLY_COPY_SUFFIX.match(chain_id)
    return match.group(1) if match else chain_id


def _chain_ids_from_header(header: str) -> tuple[tuple[str, ...], tuple[str, ...], str]:
    """Extract author ids, label aliases and a description from a FASTA header."""
    fields = [f.strip() for f in header.split("|")]
    auth_ids: list[str] = []
    label_ids: list[str] = []
    description = ""

    for index, field in enumerate(fields):
        lowered = field.lower()
        if not (lowered.startswith("chains ") or lowered.startswith("chain ")):
            continue
        listing = field.split(None, 1)[1] if " " in field else ""
        for token in listing.split(","):
            match = _CHAIN_TOKEN.match(token)
            if match is None:
                continue
            label, auth = match.group(1), match.group(2)
            if auth:
                auth_ids.append(auth)
                label_ids.append(label)
            else:
                auth_ids.append(label)
        # The RCSB puts the molecule name in the field after the chain list.
        if index + 1 < len(fields):
            description = fields[index + 1]
        break
    else:
        # No "Chains" field. Either a bare ``>A`` / ``>A some description``, or a database
        # header like ``>sp|P04637|P53_HUMAN``, which names no chain at all.
        first = fields[0]
        token = first.split()[0] if first.split() else ""
        description = first[len(token) :].strip()
        if token and token.lower() not in _DATABASE_PREFIXES and len(fields) == 1:
            auth_ids.append(token)
        elif len(fields) > 1:
            description = " ".join(f for f in fields[1:] if f)

    return tuple(dict.fromkeys(auth_ids)), tuple(dict.fromkeys(label_ids)), description


def _sequence_of(header: str, chunks: list[tuple[int, str]], where: str) -> str:
    """Join one record's sequence lines into a sequence, refusing anything that is not one.

    Parameters
    ----------
    header
        The record's header, for the error message.
    chunks
        ``(line_number, text)`` for each sequence line, whitespace already removed.
    where
        ``" in <source>"`` or ``""``.

    Raises
    ------
    StructureFileError
        If the record has no sequence, or a sequence line holds a character that is neither an
        amino-acid letter, a ``-`` gap, nor a ``*`` at the very end.
    """
    sequence = "".join(text for _, text in chunks).rstrip("*").replace("-", "")
    if not sequence:
        raise StructureFileError(f"FASTA record {header!r}{where} has no sequence.")
    if sequence.isascii() and sequence.isalpha():
        return sequence.upper()

    # Something that is not a letter. Find it, and say where: the user has to go and fix it.
    n_lines = len(chunks)
    for position, (line_number, text) in enumerate(chunks):
        body = text.rstrip("*") if position == n_lines - 1 else text
        for character in body:
            if character == "-" or (character.isascii() and character.isalpha()):
                continue
            if character.isdigit():
                hint = (
                    " Numbered lines are how GenBank and UniProt flat files print a sequence; "
                    "FASTA has letters only, so remove the position numbers."
                )
            elif character == "*":
                hint = (
                    " A '*' is accepted as the stop at the end of a record; inside the "
                    "sequence it means the translation stopped there."
                )
            else:
                hint = ""
            raise StructureFileError(
                f"FASTA record {header!r}{where} has {character!r} in its sequence (line "
                f"{line_number}), which is not an amino-acid letter.{hint}"
            )
    raise StructureFileError(  # pragma: no cover - the loop above always finds the character
        f"FASTA record {header!r}{where} has a character that is not an amino-acid letter."
    )


def parse_fasta(text: str, *, source: str | None = None) -> list[FastaRecord]:
    """Parse FASTA text into records.

    Raises
    ------
    StructureFileError
        If the text contains no ``>`` header, a header with no sequence under it, or a sequence
        line holding anything but amino-acid letters (see the module docstring). All three mean
        the file is not what the caller thinks it is, and guessing would produce a rebuild
        against the wrong sequence -- a failure that looks like a modelling problem rather than
        an input problem.
    """
    where = f" in {source}" if source else ""
    if text[:1] == "\ufeff":
        # A byte-order mark that survived decoding. Left in place it sits in front of the first
        # '>', so the first record is not seen as a record at all and is dropped without a word.
        text = text[1:]
    records: list[FastaRecord] = []
    header: str | None = None
    chunks: list[tuple[int, str]] = []

    def flush() -> None:
        if header is None:
            return
        sequence = _sequence_of(header, chunks, where)
        author_ids, label_ids, description = _chain_ids_from_header(header)
        chain_ids = tuple(dict.fromkeys([*author_ids, *label_ids]))
        records.append(
            FastaRecord(
                header=header,
                sequence=sequence,
                chain_ids=chain_ids,
                description=description,
                author_chain_ids=author_ids,
            )
        )

    for line_number, raw in enumerate(_split_lines(text), start=1):
        line = raw.strip()
        if not line or line.startswith(";"):
            continue
        if line.startswith(">"):
            flush()
            header = line[1:].strip()
            chunks = []
        elif header is not None:
            chunks.append((line_number, re.sub(r"\s+", "", line)))
    flush()

    if not records:
        raise StructureFileError(
            f"No FASTA records found{where}. A FASTA file has at least one line starting with '>'."
        )
    return records


def read_fasta(path: str | Path) -> list[FastaRecord]:
    """Read a FASTA file, gzipped or not.

    Whether the file is compressed is decided from its first bytes, as for every structure
    reader in this package, and a leading UTF-8 byte-order mark is dropped.
    """
    path = Path(path)
    text = _read_file_bytes(path).decode("utf-8", errors="replace")
    return parse_fasta(text, source=str(path))


def _consecutive_runs(sequence: str, numbers: Sequence[int] | None) -> list[str]:
    """Split a chain's observed sequence into the stretches that have no residue missing.

    With no numbering there is nothing to say where the gaps are, so the whole sequence is one
    stretch: it has to be found in a record as it stands. With numbering, a new stretch starts
    wherever the residue number does not step by one -- or by zero, which is two residues
    sharing a number and differing by insertion code (52, 52A, 52B), and those are neighbours.
    """
    if numbers is None:
        return [sequence]
    runs: list[str] = []
    start = 0
    for index in range(1, len(sequence)):
        step = int(numbers[index]) - int(numbers[index - 1])
        if step != 1 and step != 0:
            runs.append(sequence[start:index])
            start = index
    runs.append(sequence[start:])
    return runs


def _runs_fit(runs: Sequence[str], full: str) -> bool:
    """Report whether every run occurs in ``full`` as a contiguous stretch, in order.

    The relationship between a modelled chain and its reference: the structure shows stretches
    of the sequence, each with nothing missing inside it, with gaps *between* them where
    nothing was resolved. So each stretch must be found whole.

    This used to ask only that the residues appear in order with any gaps at all between any
    two of them. Nearly every short chain passes that test against nearly every long protein
    -- MEASURED, an unrelated 10-residue peptide against a 300-residue protein: 90% -- so a
    bound peptide was matched to its partner's record, renumbered along it and rebuilt as that
    protein.
    """
    position = 0
    for run in runs:
        position = full.find(run, position)
        if position < 0:
            return False
        position += len(run)
    return True


def match_chains(
    records: Sequence[FastaRecord],
    chain_ids: Iterable[str],
    observed: Mapping[str, str] | None = None,
    *,
    numbering: Mapping[str, Sequence[int]] | None = None,
) -> tuple[dict[str, str], list[str]]:
    """Work out which FASTA record belongs to each chain.

    Parameters
    ----------
    records
        Parsed FASTA records.
    chain_ids
        The structure's chain ids, as DODO reads them (author ids).
    observed
        Each chain's observed one-letter sequence. Optional, but without it the only thing
        available is the names in the headers, and a biological assembly renames every chain.
    numbering
        Each chain's residue numbers, one per residue of ``observed[chain_id]`` and in the
        same order. This is what says where a chain's gaps are, so that a chain with
        unmodelled loops can still be matched on sequence: each stretch of consecutively
        numbered residues has to occur in the record whole, and the stretches in order. A
        chain with no entry here is treated as one stretch and must occur in the record as it
        stands.

    Returns
    -------
    tuple
        ``(sequences, notes)``: chain id to reference sequence for every chain that matched, and
        human-readable notes describing how the awkward ones were resolved and which were left
        unmatched.

    Notes
    -----
    Four passes, cheapest and most certain first:

    1. the chain id appears verbatim in a header (author ids take precedence over label aliases
       from other records);
    2. it appears after stripping a biological assembly's ``-2``/``-3`` copy suffix;
    3. the chain's observed residues are found in exactly one record's sequence, or in several
       records that all carry the *same* sequence -- identical entities are interchangeable by
       definition. "Found" means every stretch of the chain with no residue missing occurs in
       the record as a contiguous stretch, in order (see ``numbering``), and at least one such
       stretch is :data:`_MIN_SEQUENCE_MATCH_LENGTH` residues long;
    4. nothing matched, which is reported rather than guessed at.

    Pass 3 is the one that earns its keep. Matching on sequence cannot be defeated by renaming,
    and renaming is exactly what a biological-assembly file does to every chain it duplicates.

    Raises
    ------
    StructureFileError
        If two records with different sequences claim one chain id.
    InvalidParameterError
        If ``numbering`` gives a chain a different number of residues than ``observed`` does.
    """
    chain_ids = list(chain_ids)
    observed = dict(observed or {})
    numbering = dict(numbering or {})
    by_id: dict[str, FastaRecord] = {}

    def claim(name: str, record: FastaRecord) -> None:
        previous = by_id.get(name)
        if previous is not None and previous.sequence != record.sequence:
            raise StructureFileError(
                f"FASTA chain id {name!r} is claimed by two records with different "
                f"sequences ({previous.header!r} and {record.header!r}); DODO cannot choose "
                "which sequence to insert. Give each record an unambiguous chain id."
            )
        by_id.setdefault(name, record)

    # Author and label ids are different namespaces. Register all authoritative names before
    # considering aliases, so a label alias cannot override or conflict with another author id.
    for record in records:
        names = record.chain_ids if record.author_chain_ids is None else record.author_chain_ids
        for name in names:
            claim(name, record)
    author_names = set(by_id)
    for record in records:
        for name in record.chain_ids:
            if name not in author_names:
                claim(name, record)

    sequences: dict[str, str] = {}
    notes: list[str] = []
    renamed: list[str] = []
    by_sequence: list[str] = []
    unmatched: list[str] = []
    ambiguous: list[str] = []
    too_short: list[str] = []

    for chain_id in chain_ids:
        named = by_id.get(chain_id)
        if named is not None:
            sequences[chain_id] = named.sequence
            continue

        stripped = _strip_assembly_copy(chain_id)
        if stripped != chain_id and stripped in by_id:
            sequences[chain_id] = by_id[stripped].sequence
            renamed.append(chain_id)
            continue

        chain_sequence = observed.get(chain_id)
        if not chain_sequence:
            unmatched.append(chain_id)
            continue
        numbers = numbering.get(chain_id)
        if numbers is not None and len(numbers) != len(chain_sequence):
            raise InvalidParameterError(
                f"numbering for chain {chain_id!r} has {len(numbers)} residue number(s) but "
                f"its observed sequence has {len(chain_sequence)} residue(s); they must "
                f"describe the same residues, in the same order."
            )
        runs = _consecutive_runs(chain_sequence, numbers)
        if max(len(run) for run in runs) < _MIN_SEQUENCE_MATCH_LENGTH:
            too_short.append(chain_id)
            continue
        candidates = [r for r in records if _runs_fit(runs, r.sequence)]
        distinct = {r.sequence for r in candidates}
        if len(distinct) == 1:
            sequences[chain_id] = candidates[0].sequence
            by_sequence.append(chain_id)
        elif not candidates:
            unmatched.append(chain_id)
        else:
            ambiguous.append(chain_id)

    if renamed:
        notes.append(
            f"{len(renamed)} chain(s) matched a FASTA record after stripping a biological "
            f"assembly copy suffix (e.g. {renamed[0]!r})."
        )
    if by_sequence:
        notes.append(
            f"{len(by_sequence)} chain(s) matched a FASTA record by sequence rather than by "
            f"name (e.g. {by_sequence[0]!r}); the headers did not name them."
        )
    if ambiguous:
        notes.append(
            f"{len(ambiguous)} chain(s) are found in the sequence of two or more DIFFERENT FASTA "
            f"records and were left unmatched rather than guessed at: "
            f"{', '.join(ambiguous[:8])}"
            + (f" and {len(ambiguous) - 8} more" if len(ambiguous) > 8 else "")
            + ". Name them in the headers to disambiguate."
        )
    if too_short:
        notes.append(
            f"{len(too_short)} chain(s) no header names have no stretch of "
            f"{_MIN_SEQUENCE_MATCH_LENGTH} or more consecutive residues, which is too little to "
            f"match on sequence without matching by chance; they were left as-is: "
            f"{', '.join(too_short[:8])}"
            + (f" and {len(too_short) - 8} more" if len(too_short) > 8 else "")
            + ". Name them in a header to give them a reference."
        )
    if unmatched:
        notes.append(
            f"{len(unmatched)} chain(s) had no matching FASTA record and were left as-is: "
            f"{', '.join(unmatched[:8])}"
            + (f" and {len(unmatched) - 8} more" if len(unmatched) > 8 else "")
            + "."
        )
    return sequences, notes
