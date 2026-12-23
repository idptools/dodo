"""mmCIF / PDBx reading, on top of a real STAR tokenizer.

Why a tokenizer at all
----------------------
The reader this replaces found the ``_atom_site`` loop with line-prefix heuristics: it
looked for lines beginning ``ATOM``/``HETATM``, assumed ``_atom_site.group_PDB`` was the
first tag in the loop (and raised ``ValueError`` on any file where it was not), split
rows on whitespace, and stopped at the first blank or ``#`` line. Every one of those
assumptions is false for some legal file, and each failure was silent or misattributed:

* tags in a loop may appear in any order, so columns must be resolved by tag *name*;
* a row may be spread over several lines, so "one line is one row" loses atoms;
* comment and blank lines are permitted inside a loop, so stopping at one truncates it;
* values may be quoted and contain whitespace (6kn7's ADP atom names are ``"O5'"``), so
  naive splitting shifts every subsequent column;
* semicolon-delimited text fields span lines, and that is how a deposited sequence is
  written, which is why the old code could not read one and fetched it over HTTP instead.

So this module tokenizes properly. That costs a few hundred lines, and it buys back both
the heuristics and the HTTP module that existed only to fetch deposited sequences.

Author versus label identifiers
-------------------------------
Chain and residue identity come from ``auth_asym_id`` / ``auth_seq_id``, falling back to
``label_*`` only when the author fields are absent. Author numbering is what is printed
in papers, what the equivalent PDB file contains, and therefore what DODO must round
trip. The previous reader took chains from ``label_asym_id`` and residue numbers from
``auth_seq_id``, which produced chain ids disagreeing with the same entry's PDB file
(in 6kn7, the ADP bound to author chain ``O`` sits in label chain ``RA``).
"""

from __future__ import annotations

import gc
import math
import re
from collections import Counter
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Final, NamedTuple

import numpy as np

from ..constants import ATOMIC_MASSES, THREE_TO_ONE
from ..exceptions import (
    EmptyStructureError,
    MalformedRecordError,
    StructureFileError,
    UnsupportedFormatError,
)
from ..structure import IDENTIFIER_WIDTHS, Structure, classify_experimental_method
from .pdb import (
    _non_protein_chain_notes,
    _per_atom_annotation_note,
    _read_file_bytes,
    _restore_chain_ids,
    _run_token,
    _split_lines,
)

__all__ = [
    "parse_cif_text",
    "read_cif",
    "read_unobserved_residues",
]

# ---------------------------------------------------------------------------
# Tokenizer
# ---------------------------------------------------------------------------

_TAG: Final = "tag"
_VALUE: Final = "value"
_NULL: Final = "null"  # unquoted '.' (inapplicable) or '?' (unknown)
_LOOP: Final = "loop"
_DATA: Final = "data"
_CONTROL: Final = "control"  # save_ / stop_ / global_

_WHITESPACE: Final = " \t"


class _Token(NamedTuple):
    """One STAR token, with the 1-based line it started on."""

    kind: str
    value: str
    line: int


def _classify(raw: str, line: int) -> _Token:
    """Classify an unquoted whitespace-delimited word."""
    first = raw[0]
    if first == "_":
        return _Token(_TAG, raw, line)
    if len(raw) == 1 and (first == "." or first == "?"):
        return _Token(_NULL, raw, line)
    lowered = raw.lower()
    if lowered == "loop_":
        return _Token(_LOOP, raw, line)
    if lowered.startswith("data_"):
        return _Token(_DATA, raw[5:], line)
    if lowered.startswith("save_") or lowered in ("stop_", "global_"):
        return _Token(_CONTROL, raw, line)
    return _Token(_VALUE, raw, line)


def _scan_line(line: str, lineno: int) -> Iterator[_Token]:
    """Tokenize one line that contains a quote or a possible comment."""
    i = 0
    end = len(line)
    while i < end:
        ch = line[i]
        if ch in _WHITESPACE:
            i += 1
            continue
        # A '#' only starts a comment at the start of a token, i.e. at line start or
        # after whitespace. Inside an unquoted value it is an ordinary character.
        if ch == "#":
            return
        if ch == "'" or ch == '"':
            j = i + 1
            while True:
                j = line.find(ch, j)
                if j < 0:
                    raise MalformedRecordError(f"Unterminated {ch}-quoted value", lineno, line)
                # Per CIF 1.1 the closing quote must be followed by whitespace or the
                # end of the line. That rule is what keeps 6kn7's ADP atom name
                # "O5'" -- and unquoted names like O5' -- from being cut in half.
                if j + 1 >= end or line[j + 1] in _WHITESPACE:
                    break
                j += 1
            yield _Token(_VALUE, line[i + 1 : j], lineno)
            i = j + 1
            continue
        j = i
        while j < end and line[j] not in _WHITESPACE:
            j += 1
        yield _classify(line[i:j], lineno)
        i = j


class _Cursor:
    """A STAR token stream over the lines of a text, which can also hand out whole lines.

    Tokens are produced a line at a time and held until asked for. That is what lets the loop
    parser, when it stands at a row boundary with no token of the current line left over, look
    at the lines ahead and take the plain ones whole (see :func:`_parse_loop`) -- the one thing
    a pure token generator cannot offer, and where almost all the time in a large file goes.

    Handles single- and double-quoted values, semicolon-delimited multi-line text fields,
    comments, blank lines, and the ``.``/``?`` placeholders.
    """

    __slots__ = ("index", "lines", "pending", "total")

    def __init__(self, text: str) -> None:
        self.lines = _split_lines(text)
        self.total = len(self.lines)
        #: Index of the next line not yet tokenized.
        self.index = 0
        #: Tokens of the line most recently tokenized that have not been handed out, last first.
        self.pending: list[_Token] = []

    def next(self) -> _Token | None:
        """Return the next token, or ``None`` at the end of the text."""
        while not self.pending:
            if self.index >= self.total:
                return None
            self._tokenize_next_line()
        return self.pending.pop()

    def _tokenize_next_line(self) -> None:
        lines = self.lines
        line = lines[self.index]
        lineno = self.index + 1
        self.index += 1
        if not line or line.isspace():
            return
        if line[0] == ";":
            # A semicolon text field: the value starts after the ';' and runs until a
            # line whose first character is ';'. This is how deposited sequences and
            # long author lists are written.
            chunks = [line[1:]]
            closed = False
            trailer = ""
            trailer_line = lineno
            while self.index < self.total:
                nxt = lines[self.index]
                self.index += 1
                if nxt[:1] == ";":
                    closed = True
                    # Per CIF 1.1 the closing ';' need only be followed by whitespace or
                    # the end of the line: any further values on it are legal tokens, and
                    # a loop row may well continue there. Dropping the rest of the line
                    # loses them with no error and no note.
                    trailer = nxt[1:]
                    trailer_line = self.index
                    break
                chunks.append(nxt)
            if not closed:
                raise MalformedRecordError(
                    "Unterminated semicolon-delimited text field", lineno, line
                )
            tokens = [_Token(_VALUE, "\n".join(chunks), lineno)]
            if trailer.strip():
                # Scanned character by character rather than split, so a quoted value or
                # a comment after the closing ';' behaves as it would anywhere else.
                tokens.extend(_scan_line(trailer, trailer_line))
            tokens.reverse()
            self.pending = tokens
            return
        if line.lstrip()[0] == "#":
            return
        # Fast path for the overwhelming majority of lines: no quoting and no comment means
        # plain whitespace splitting is correct, and it is several times quicker than
        # scanning character by character.
        if "'" not in line and '"' not in line and "#" not in line:
            tokens = [_classify(raw, lineno) for raw in line.split()]
        else:
            tokens = list(_scan_line(line, lineno))
        tokens.reverse()
        self.pending = tokens


def _tokenize(text: str) -> Iterator[_Token]:
    """Yield STAR tokens from mmCIF text, in file order.

    Parameters
    ----------
    text
        Complete mmCIF text.

    Yields
    ------
    _Token
        Tokens in file order.
    """
    cursor = _Cursor(text)
    while True:
        token = cursor.next()
        if token is None:
            return
        yield token


# ---------------------------------------------------------------------------
# Parser
# ---------------------------------------------------------------------------


@contextmanager
def _gc_paused() -> Iterator[None]:
    """Hold the cyclic garbage collector off while a file's rows are being built.

    Reading a large mmCIF creates a list per row and a string per value, and nothing among
    them forms a cycle. The collector cannot know that: every few hundred thousand new
    containers it walks all of them again to look, so the cost of reading grows faster than
    the file. MEASURED on 482,800 ``_atom_site`` rows: 0.85-1.0 s to parse with the collector
    running against 0.33 s with it paused, for identical blocks. Reference counting still
    frees everything as usual; only the cycle search waits, and the previous state is put
    back however the block is left.
    """
    was_enabled = gc.isenabled()
    gc.disable()
    try:
        yield
    finally:
        if was_enabled:
            gc.enable()


@dataclass(slots=True)
class _ModelFilter:
    """Which ``_atom_site`` rows were kept while the loop was read, and what was passed over.

    Filled in by :func:`_parse_loop` when it is asked for one model, so that the rows of every
    other model are never stored: read whole and filtered afterwards, one model of a 200-model
    file cost the memory of all 200.
    """

    #: The ``pdbx_PDB_model_num`` whose rows were kept; ``None`` if no row carried a number.
    selected: str | None = None
    #: Every model number seen, kept or not.
    models_seen: set[str] = field(default_factory=set)
    #: Rows read and not stored: other models, and placeholder-numbered rows beside a real one.
    skipped: int = 0


@dataclass(slots=True)
class _Loop:
    """A parsed CIF loop (or a single-row category promoted to loop shape).

    ``names`` are lowercased tag names with the category prefix removed, so a column is
    always addressed by name and never by position.
    """

    category: str
    names: list[str]
    index: dict[str, int]
    rows: list[list[str | None]]
    #: 1-based line each row started on, or 0 when unknown (a promoted single row).
    row_lines: list[int]
    #: Set when the rows were filtered by model as they were read; see :class:`_ModelFilter`.
    model_filter: _ModelFilter | None = None

    def column(self, *names: str) -> int:
        """Return the position of the first present column, or -1 if none are."""
        for name in names:
            position = self.index.get(name)
            if position is not None:
                return position
        return -1

    def dict_rows(self) -> Iterator[tuple[dict[str, str | None], int]]:
        """Yield ``(row_by_name, line_number)`` for small categories."""
        for row, line in zip(self.rows, self.row_lines, strict=True):
            yield dict(zip(self.names, row, strict=True)), line


@dataclass(slots=True)
class _Block:
    """One ``data_`` block: its non-loop items and its loops, keyed by category."""

    name: str
    items: dict[str, str | None]
    loops: dict[str, _Loop]


#: Passed as ``atom_site_model`` to keep the rows of every model, which is what an ensemble read
#: needs. Distinct from ``None``, which means "the first model in the file".
_EVERY_MODEL: Final = object()


def _parse_blocks(
    text: str,
    *,
    categories: frozenset[str] | None = None,
    on_progress_rows: Callable[[int], None] | None = None,
    atom_site_model: object = _EVERY_MODEL,
) -> list[_Block]:
    """Parse mmCIF text into data blocks.

    Parameters
    ----------
    text
        Complete mmCIF text.
    categories
        Lowercased category names to retain, e.g. ``{"atom_site"}``. Values of other
        categories are still tokenized and validated but not stored, which is what keeps
        a 6.8 MB entry from costing several hundred megabytes of Python strings. Pass
        ``None`` to keep everything.
    on_progress_rows
        Called with the number of loop rows read since the last call. The only place a large
        file spends real time, so it is the only place worth reporting from.
    atom_site_model
        Which model's ``_atom_site`` rows to store: an ``int`` for that
        ``pdbx_PDB_model_num``, ``None`` for the first model in the file, or
        :data:`_EVERY_MODEL` (the default) for all of them. The rows left out are counted on
        the loop's :attr:`_Loop.model_filter`, not stored.

    Returns
    -------
    list of _Block
        Blocks in file order.
    """
    blocks: list[_Block] = []
    current: _Block | None = None
    cursor = _Cursor(text)
    pending: _Token | None = None

    while True:
        token = pending if pending is not None else cursor.next()
        pending = None
        if token is None:
            break

        if token.kind == _DATA:
            current = _Block(token.value, {}, {})
            blocks.append(current)
            continue

        if current is None:
            raise MalformedRecordError(
                f"Found {token.value!r} before any data_ block; this is not mmCIF",
                token.line,
            )

        if token.kind == _CONTROL:
            # save_ frames occur in dictionaries, not in coordinate files. Ignoring the
            # marker (rather than its contents) keeps their contents readable as
            # ordinary items, which is harmless here since we only read named
            # categories.
            continue

        if token.kind == _LOOP:
            pending = _parse_loop(
                token, cursor, current, categories, on_progress_rows, atom_site_model
            )
            continue

        if token.kind == _TAG:
            value_token = cursor.next()
            if value_token is None or value_token.kind not in (_VALUE, _NULL):
                raise MalformedRecordError(
                    f"Tag {token.value} has no value", token.line, token.value
                )
            key = token.value[1:].lower()
            if categories is not None and key.partition(".")[0] not in categories:
                continue
            if key in current.items:
                raise MalformedRecordError(
                    f"Tag {token.value} appears twice in data block {current.name!r}",
                    token.line,
                )
            current.items[key] = None if value_token.kind == _NULL else value_token.value
            continue

        raise MalformedRecordError(
            f"Unexpected value {token.value!r} where a tag or loop_ was expected",
            token.line,
        )

    return blocks


def _parse_loop(
    loop_token: _Token,
    cursor: _Cursor,
    block: _Block,
    categories: frozenset[str] | None,
    on_row: Callable[[int], None] | None = None,
    atom_site_model: object = _EVERY_MODEL,
) -> _Token | None:
    """Consume one ``loop_`` and store it on ``block``; return the first token after it.

    The body is read two ways. Token by token is always correct and is where every unusual
    construct goes: a row spread over several lines, a quoted value, a text field, a comment.
    But nearly every row of every ``_atom_site`` loop ever written is one plain line, and for
    those the generic route -- a token object per value, a classification per value, a
    function call per value -- is the whole cost of reading the file (measured: 86% of the
    time to read a 61,511-atom structure). So when the parser stands at a row boundary with
    nothing left of the current line, it takes the following lines whole for as long as each
    one is unmistakably a single row: no quote, no ``#``, not a text field, exactly as many
    words as the loop has columns, and no ``_`` anywhere -- which rules out a tag, ``loop_``,
    ``data_``, ``save_``, ``stop_`` and ``global_`` in one test, since each contains one. The
    first line that is not so plain goes back to the generic route.
    """
    names: list[str] = []
    seen_categories: set[str] = set()
    token = cursor.next()
    while token is not None and token.kind == _TAG:
        category, dot, name = token.value[1:].partition(".")
        if not dot:
            # Plain CIF (no category prefix). mmCIF always has one; keep the whole tag
            # as the name so nothing is lost if we meet such a file.
            category, name = "", token.value[1:]
        names.append(name.lower())
        seen_categories.add(category.lower())
        token = cursor.next()

    if not names:
        raise MalformedRecordError("loop_ with no tags", loop_token.line)
    if len(seen_categories) > 1:
        raise MalformedRecordError(
            f"loop_ mixes categories {sorted(seen_categories)}; each loop describes one",
            loop_token.line,
        )
    if len(set(names)) != len(names):
        duplicated = sorted({n for n in names if names.count(n) > 1})
        raise MalformedRecordError(f"loop_ repeats tag(s) {duplicated}", loop_token.line)

    category = seen_categories.pop()
    keep = categories is None or category in categories
    width = len(names)
    rows: list[list[str | None]] = []
    row_lines: list[int] = []
    buffer: list[str | None] = []
    buffer_line = loop_token.line
    lines = cursor.lines
    total = cursor.total

    # Model filtering applies to the rows of _atom_site only, and only when they are numbered.
    model_filter: _ModelFilter | None = None
    model_col = -1
    wanted: str | None = None
    if keep and category == "atom_site" and atom_site_model is not _EVERY_MODEL:
        model_col = names.index("pdbx_pdb_model_num") if "pdbx_pdb_model_num" in names else -1
        if model_col >= 0:
            model_filter = _ModelFilter()
            wanted = None if atom_site_model is None else str(atom_site_model)
    choose_first = model_filter is not None and atom_site_model is None

    def admit(row_model: str | None) -> bool:
        """Decide whether the row just completed belongs to the model being read."""
        nonlocal wanted
        assert model_filter is not None
        if row_model is None:
            # A placeholder number. Kept only while no row has carried a real one: a file
            # that numbers no row at all holds a single unnumbered model, but once a
            # numbered row turns up the placeholder rows belong to no model.
            if choose_first and wanted is None:
                return True
            model_filter.skipped += 1
            return False
        model_filter.models_seen.add(row_model)
        if row_model == wanted:
            return True
        if choose_first and wanted is None:
            wanted = row_model
            model_filter.skipped += len(rows)
            rows.clear()
            row_lines.clear()
            return True
        model_filter.skipped += 1
        return False

    while token is not None and (token.kind == _VALUE or token.kind == _NULL):
        if not buffer:
            buffer_line = token.line
        buffer.append(None if token.kind == _NULL else token.value)
        if len(buffer) == width:
            if keep and (model_filter is None or admit(buffer[model_col])):
                rows.append(buffer)
                row_lines.append(buffer_line)
            buffer = []
            if on_row is not None:
                on_row(1)
            if not cursor.pending:
                # At a row boundary and a line boundary at once: take plain lines whole.
                index = start = cursor.index
                while index < total:
                    line = lines[index]
                    if (
                        not line
                        or line[0] == ";"
                        or "_" in line
                        or "'" in line
                        or '"' in line
                        or "#" in line
                    ):
                        break
                    words = line.split()
                    if len(words) != width:
                        break
                    index += 1
                    if not keep:
                        continue
                    if model_filter is not None:
                        number = words[model_col]
                        # The comparison that settles nearly every row; everything rarer -- a
                        # placeholder, another model, the first model of all -- is admit().
                        if (number != wanted or wanted is None) and not admit(
                            None if number == "." or number == "?" else number
                        ):
                            continue
                    if "." in words or "?" in words:
                        rows.append(
                            [None if word == "." or word == "?" else word for word in words]
                        )
                    else:
                        rows.append(words)  # type: ignore[arg-type]
                    row_lines.append(index)
                if index != start:
                    cursor.index = index
                    if on_row is not None:
                        on_row(index - start)
        token = cursor.next()

    if buffer:
        raise MalformedRecordError(
            f"_{category} loop ended with {len(buffer)} value(s) for {width} tags; "
            f"the last row is incomplete",
            buffer_line,
        )

    if keep:
        if category in block.loops:
            raise MalformedRecordError(
                f"Category _{category} appears in two loops in data block {block.name!r}",
                loop_token.line,
            )
        if model_filter is not None:
            model_filter.selected = wanted
            if wanted is not None and rows:
                # Rows accepted by the plain comparison above never went through admit().
                model_filter.models_seen.add(wanted)
        block.loops[category] = _Loop(
            category=category,
            names=names,
            index={name: position for position, name in enumerate(names)},
            rows=rows,
            row_lines=row_lines,
            model_filter=model_filter,
        )
    return token


def _category_loop(block: _Block, category: str) -> _Loop | None:
    """Return ``category`` as a loop, promoting a single-row (non-loop) category.

    A category with one row may legally be written as plain ``_cat.tag value`` items --
    which is exactly how AlphaFold writes ``_entity_poly`` for a monomer. Promoting it
    means every caller sees one shape.
    """
    loop = block.loops.get(category)
    if loop is not None:
        return loop
    prefix = f"{category}."
    names = [key[len(prefix) :] for key in block.items if key.startswith(prefix)]
    if not names:
        return None
    row: list[str | None] = [block.items[prefix + name] for name in names]
    return _Loop(
        category=category,
        names=names,
        index={name: position for position, name in enumerate(names)},
        rows=[row],
        row_lines=[0],
    )


# ---------------------------------------------------------------------------
# Value conversion
# ---------------------------------------------------------------------------


def _line_or_none(line: int) -> int | None:
    return line or None


def _to_float(value: str | None, *, default: float, field: str, line: int) -> float:
    if value is None:
        return default
    try:
        return float(value)
    except ValueError:
        raise MalformedRecordError(
            f"_atom_site.{field} is not a number: {value!r}", _line_or_none(line)
        ) from None


def _to_int(value: str | None, *, field: str, line: int) -> int:
    if value is None:
        raise MalformedRecordError(
            f"_atom_site.{field} is missing (. or ?), so this atom has no residue number",
            _line_or_none(line),
        )
    try:
        return int(value)
    except ValueError:
        raise MalformedRecordError(
            f"_atom_site.{field} is not an integer: {value!r}", _line_or_none(line)
        ) from None


def _coordinate(value: str | None, *, field: str, line: int) -> float:
    if value is None:
        raise MalformedRecordError(
            f"_atom_site.{field} is a placeholder ({field} unknown), so this atom has "
            f"no position; DODO will not invent one",
            _line_or_none(line),
        )
    try:
        return float(value)
    except ValueError:
        raise MalformedRecordError(
            f"_atom_site.{field} is not a number: {value!r}", _line_or_none(line)
        ) from None


def _element_from_atom_name(atom_name: str) -> str:
    """Guess an element symbol from an atom name, for files with no ``type_symbol``.

    Two-letter guesses are only accepted when they name an element DODO knows a mass
    for, so ``SE`` of selenomethionine survives while ``CA`` (alpha carbon) does not
    become calcium.
    """
    letters = "".join(ch for ch in atom_name if ch.isalpha()).upper()
    if not letters:
        return "C"
    if len(letters) >= 2 and letters[:2] in ATOMIC_MASSES:
        return letters[:2]
    return letters[0]


def _summarize(counter: Counter[str], limit: int = 5) -> str:
    common = counter.most_common(limit)
    text = ", ".join(f"{name} x{count}" for name, count in common)
    if len(counter) > limit:
        text += f", and {len(counter) - limit} more kind(s)"
    return text


# ---------------------------------------------------------------------------
# _atom_site
# ---------------------------------------------------------------------------


@dataclass(slots=True)
class _AtomTable:
    """Flat per-atom records, in file order, ready for ``from_atom_records``."""

    xyz: list[tuple[float, float, float]]
    atom_name: list[str]
    element: list[str]
    residue_name: list[str]
    residue_number: list[int]
    chain_id: list[str]
    insertion_code: list[str]
    b_factor: list[float]
    occupancy: list[float]
    #: Stand-in chain label per atom (see :func:`dodo.io.pdb._run_token`), one per distinct
    #: ``(auth_asym_id, label_asym_id)`` pair, and the real chain id each stands for.
    chain_token: list[str] = field(default_factory=list)
    chain_id_of_token: dict[str, str] = field(default_factory=dict)
    #: Author chain ids of the kept atoms of each ``label_entity_id``, in order of appearance.
    entity_chains: dict[str, list[str]] = field(default_factory=dict)


class _PolymerEntities(NamedTuple):
    """What a block's ``_entity`` and ``_entity_poly`` tables say about each entity id."""

    #: Entity ids declared ``polymer``, or listed in ``_entity_poly``.
    polymer: frozenset[str]
    #: Entity ids ``_entity.type`` declares to be something else: non-polymer, water, branched.
    other: frozenset[str]


_NO_ENTITIES: Final = _PolymerEntities(frozenset(), frozenset())


def _polymer_entities(block: _Block) -> _PolymerEntities:
    """Read which entities are polymers from ``_entity.type`` and ``_entity_poly``."""
    polymer: set[str] = set()
    other: set[str] = set()
    entity = _category_loop(block, "entity")
    if entity is not None:
        for row, _line in entity.dict_rows():
            entity_id, kind = row.get("id"), row.get("type")
            if entity_id is None or kind is None:
                continue
            (polymer if kind.strip().lower() == "polymer" else other).add(entity_id)
    entity_poly = _category_loop(block, "entity_poly")
    if entity_poly is not None:
        for row, _line in entity_poly.dict_rows():
            entity_id = row.get("entity_id")
            if entity_id is not None:
                polymer.add(entity_id)
                other.discard(entity_id)
    return _PolymerEntities(frozenset(polymer), frozenset(other))


def _label_seq_id_tells_polymers_apart(loop: _Loop, label_seq_col: int) -> bool:
    """Whether ``label_seq_id`` distinguishes polymer residues from everything else here.

    In a file that follows the PDBx/mmCIF convention ``label_seq_id`` numbers a residue within
    its polymer entity and is ``.`` for an atom that belongs to none -- a ligand, an ion, a
    water. That makes it the file's own statement of polymer membership, but only if the
    writer actually used it that way, and two widespread kinds of file do not: one leaves it
    ``.`` on every row (gemmi does, unless asked to assign it), the other copies the residue
    number into it on every row, waters and ligands included. Neither says anything. So the
    column is trusted only when it is set on some rows and absent on others.
    """
    any_set = any_null = False
    for row in loop.rows:
        if row[label_seq_col] is None:
            any_null = True
            if any_set:
                return True
        else:
            any_set = True
            if any_null:
                return True
    return False


def _extract_atoms(
    loop: _Loop,
    *,
    model: int | None,
    keep_hydrogens: bool,
    source: str | None,
    entities: _PolymerEntities = _NO_ENTITIES,
) -> tuple[_AtomTable, list[str]]:
    """Turn an ``_atom_site`` loop into flat per-atom records plus provenance notes.

    Which HETATM rows are part of a chain
    -------------------------------------
    A ``HETATM`` row is a modified residue inside a polymer, a ligand, or solvent, and its
    component id does not say which: selenomethionine in a chain and a free glutamate in a
    binding site are both ``HETATM``. The decision is taken from what the file states, in
    this order:

    1. the entity tables -- the row's ``label_entity_id`` is declared ``polymer`` by
       ``_entity.type`` or listed in ``_entity_poly``, or is declared something else;
    2. ``label_seq_id``, where the file uses it to tell the two apart (see
       :func:`_label_seq_id_tells_polymers_apart`): set means polymer, ``.`` means not;
    3. failing both, the component id: in :data:`~dodo.constants.THREE_TO_ONE` or not, which
       is all the reader used to go on.

    A row that passes under a component id DODO does not know is kept only if its residue has
    an alpha carbon; a terminal cap (``ACE``, ``NH2``) is listed in the polymer and is not a
    residue DODO can model.
    """
    notes: list[str] = []

    x_col = loop.column("cartn_x")
    y_col = loop.column("cartn_y")
    z_col = loop.column("cartn_z")
    missing = [
        tag for tag, col in (("Cartn_x", x_col), ("Cartn_y", y_col), ("Cartn_z", z_col)) if col < 0
    ]
    if missing:
        raise StructureFileError(
            f"_atom_site has no {', '.join(missing)} column(s), so it carries no "
            f"coordinates (source: {source!r})."
        )

    name_col = loop.column("label_atom_id", "auth_atom_id")
    if name_col < 0:
        raise StructureFileError(
            f"_atom_site has neither label_atom_id nor auth_atom_id, so atoms cannot be "
            f"named (source: {source!r})."
        )
    comp_col = loop.column("label_comp_id", "auth_comp_id")
    if comp_col < 0:
        raise StructureFileError(
            f"_atom_site has neither label_comp_id nor auth_comp_id, so residues cannot "
            f"be typed (source: {source!r})."
        )

    # Author identifiers first: they are what the equivalent PDB file uses and what DODO
    # writes back out. label_* is a fallback, not a peer.
    chain_col = loop.column("auth_asym_id")
    chain_tag = "auth_asym_id"
    # Two chains may share an author chain id -- mmCIF has no TER to keep them apart, only
    # label_asym_id, which is unique to each. Consulted alongside the author id, never
    # instead of it.
    label_asym_col = loop.column("label_asym_id")
    if chain_col < 0:
        chain_col = label_asym_col
        chain_tag = "label_asym_id"
        label_asym_col = -1
        if chain_col >= 0:
            notes.append(
                "_atom_site has no auth_asym_id; chain ids were taken from "
                "label_asym_id and may disagree with the equivalent PDB file."
            )
    if chain_col < 0:
        raise StructureFileError(
            f"_atom_site has neither auth_asym_id nor label_asym_id, so atoms cannot be "
            f"assigned to chains (source: {source!r})."
        )

    seq_col = loop.column("auth_seq_id")
    seq_tag = "auth_seq_id"
    if seq_col < 0:
        seq_col = loop.column("label_seq_id")
        seq_tag = "label_seq_id"
        if seq_col >= 0:
            notes.append(
                "_atom_site has no auth_seq_id; residue numbers were taken from "
                "label_seq_id, which counts from 1 within each entity and therefore "
                "does not match the numbering used in publications."
            )
    if seq_col < 0:
        raise StructureFileError(
            f"_atom_site has neither auth_seq_id nor label_seq_id, so residues cannot be "
            f"numbered (source: {source!r})."
        )

    group_col = loop.column("group_pdb")
    symbol_col = loop.column("type_symbol")
    alt_col = loop.column("label_alt_id")
    icode_col = loop.column("pdbx_pdb_ins_code")
    occupancy_col = loop.column("occupancy")
    b_col = loop.column("b_iso_or_equiv")
    model_col = loop.column("pdbx_pdb_model_num")
    serial_col = loop.column("id")
    label_seq_col = loop.column("label_seq_id")
    entity_col = loop.column("label_entity_id")
    use_entities = entity_col >= 0 and bool(entities.polymer or entities.other)
    #: Decided on the first HETATM row the entity tables do not settle; most files have none.
    label_seq_informative: bool | None = None

    if symbol_col < 0:
        notes.append(
            "_atom_site has no type_symbol; element symbols were inferred from atom names."
        )
    if group_col < 0:
        notes.append(
            "_atom_site has no group_PDB; every record was treated as ATOM, so any "
            "ligand or solvent whose component is a standard residue code was kept."
        )

    models_seen: set[str] = set()
    skipped_model = 0
    n_rows = len(loop.rows)
    selected_model: str | None = None
    prefiltered = loop.model_filter is not None
    if loop.model_filter is not None:
        # The parser already kept this model's rows alone; what it passed over is on record.
        selected_model = loop.model_filter.selected
        models_seen = set(loop.model_filter.models_seen)
        skipped_model = loop.model_filter.skipped
        n_rows += skipped_model
    elif model_col >= 0:
        if model is None:
            for row in loop.rows:
                if row[model_col] is not None:
                    selected_model = row[model_col]
                    break
        else:
            selected_model = str(model)
    if model_col < 0 and model is not None and model != 1:
        raise StructureFileError(
            f"model={model} was requested but _atom_site has no pdbx_PDB_model_num "
            f"column, so the file holds a single unnumbered model (source: {source!r})."
        )

    table = _AtomTable([], [], [], [], [], [], [], [], [])
    skipped_hydrogen = 0
    skipped_altloc = 0
    skipped_component: Counter[str] = Counter()
    skipped_ligand: Counter[str] = Counter()
    nonstandard_atom_records: Counter[str] = Counter()
    inferred_elements = 0
    #: Positions, in the table, of HETATM atoms kept as polymer under an unknown component id.
    unknown_hetatm_positions: list[int] = []

    # Which alternate was kept for each residue *identity*, not for each contiguous run
    # of records. A file ordered by conformer (every altloc A atom, then every altloc B
    # atom) is legal, and run-based tracking keeps every alternate in one -- doubling the
    # residue count, giving each residue two CA atoms, and reporting nothing because no
    # alternate was ever seen twice in a row. Only residues that actually carry an
    # alternate get an entry, so this costs nothing on the overwhelming majority of files.
    kept_altloc: dict[tuple[str, str | None, int, str], str] = {}

    # One stand-in label per (author chain id, label_asym_id) pair; see _run_token.
    token_of: dict[tuple[str, str | None], str] = {}
    last_chain: str | None = None
    last_asym: str | None = None
    last_token = ""
    last_entity: str | None = None

    filter_models = model_col >= 0 and not prefiltered
    for row, line in zip(loop.rows, loop.row_lines, strict=True):
        if filter_models:
            row_model = row[model_col]
            if row_model is not None:
                models_seen.add(row_model)
            if row_model != selected_model:
                skipped_model += 1
                continue

        residue_name = row[comp_col]
        if residue_name is None:
            raise MalformedRecordError(
                "_atom_site row has no component id, so its residue cannot be typed",
                _line_or_none(line),
            )
        residue_name = residue_name.upper()

        group = (row[group_col] or "ATOM").upper() if group_col >= 0 else "ATOM"
        unknown_hetatm = False
        if group == "HETATM":
            known = residue_name in THREE_TO_ONE
            polymer: bool | None = None
            if use_entities:
                entity_id = row[entity_col]
                if entity_id in entities.polymer:
                    polymer = True
                elif entity_id in entities.other:
                    polymer = False
            if polymer is None and label_seq_col >= 0:
                if label_seq_informative is None:
                    label_seq_informative = _label_seq_id_tells_polymers_apart(loop, label_seq_col)
                if label_seq_informative:
                    polymer = row[label_seq_col] is not None
            if polymer is None:
                polymer = known
            if not polymer:
                # Solvent, ions, nucleotides, ligands -- and a free amino acid, which is a
                # ligand however standard its component id.
                if known:
                    skipped_ligand[residue_name] += 1
                else:
                    skipped_component[residue_name] += 1
                continue
            unknown_hetatm = not known
        elif group != "ATOM":
            raise MalformedRecordError(
                f"_atom_site.group_PDB is {group!r}; expected ATOM or HETATM",
                _line_or_none(line),
            )
        elif residue_name not in THREE_TO_ONE:
            nonstandard_atom_records[residue_name] += 1

        atom_name = row[name_col]
        if atom_name is None:
            serial = row[serial_col] if serial_col >= 0 else None
            raise MalformedRecordError(
                f"_atom_site row (id {serial}) has no atom name",
                _line_or_none(line),
            )

        symbol = row[symbol_col] if symbol_col >= 0 else None
        if symbol:
            element = symbol.upper()
        else:
            element = _element_from_atom_name(atom_name)
            inferred_elements += 1

        if not keep_hydrogens and (element == "H" or element == "D"):
            skipped_hydrogen += 1
            continue

        icode_raw = row[icode_col] if icode_col >= 0 else None
        insertion_code = icode_raw or ""

        residue_number = _to_int(row[seq_col], field=seq_tag, line=line)
        chain_raw = row[chain_col]
        if chain_raw is None:
            raise MalformedRecordError(
                f"_atom_site.{chain_tag} is a placeholder, so this atom belongs to no chain",
                _line_or_none(line),
            )
        asym = row[label_asym_col] if label_asym_col >= 0 else None

        altloc = (row[alt_col] if alt_col >= 0 else None) or ""
        if altloc:
            # Structure has no altloc axis, and two conformers of one residue would give
            # it two CA atoms -- which silently makes ca_xyz pick whichever came last. So
            # keep the first alternate that appears for each residue identity and count
            # the rest, wherever in the file the other conformer's atoms turn up.
            key = (chain_raw, asym, residue_number, insertion_code)
            if kept_altloc.setdefault(key, altloc) != altloc:
                skipped_altloc += 1
                continue

        try:
            x = float(row[x_col])  # type: ignore[arg-type]
            y = float(row[y_col])  # type: ignore[arg-type]
            z = float(row[z_col])  # type: ignore[arg-type]
        except (TypeError, ValueError):
            # Rare, so the helper that words the error exactly is only called here.
            x = _coordinate(row[x_col], field="Cartn_x", line=line)
            y = _coordinate(row[y_col], field="Cartn_y", line=line)
            z = _coordinate(row[z_col], field="Cartn_z", line=line)
        # float() reads "nan", "inf" and "1e999" without complaint. The sum is the cheap
        # test -- non-finite whenever a term is -- and the exact one runs only if it trips.
        total = x + y + z
        if total - total != 0.0 and not (
            math.isfinite(x) and math.isfinite(y) and math.isfinite(z)
        ):
            serial = row[serial_col] if serial_col >= 0 else None
            numbered = f" (id {serial})" if serial is not None else ""
            raise MalformedRecordError(
                f"Atom {atom_name!r}{numbered} of residue {residue_name} "
                f"{chain_raw}{residue_number}{insertion_code} has a non-finite coordinate "
                f"({row[x_col]}, {row[y_col]}, {row[z_col]}); DODO will not place an atom "
                f"at NaN or infinity",
                _line_or_none(line),
            )

        if chain_raw != last_chain or asym != last_asym:
            run = (chain_raw, asym)
            token = token_of.get(run)
            if token is None:
                token = _run_token(len(token_of))
                token_of[run] = token
                table.chain_id_of_token[token] = chain_raw
            last_chain, last_asym, last_token = chain_raw, asym, token
            last_entity = None
        if entity_col >= 0:
            entity_id = row[entity_col]
            if entity_id != last_entity:
                last_entity = entity_id
                if entity_id is not None:
                    strands = table.entity_chains.setdefault(entity_id, [])
                    if chain_raw not in strands:
                        strands.append(chain_raw)

        if unknown_hetatm:
            unknown_hetatm_positions.append(len(table.xyz))
        table.xyz.append((x, y, z))
        table.atom_name.append(atom_name)
        table.element.append(element)
        table.residue_name.append(residue_name)
        table.residue_number.append(residue_number)
        table.chain_id.append(chain_raw)
        table.chain_token.append(last_token)
        table.insertion_code.append(insertion_code)
        table.occupancy.append(
            _to_float(
                row[occupancy_col] if occupancy_col >= 0 else None,
                default=1.0,
                field="occupancy",
                line=line,
            )
        )
        table.b_factor.append(
            _to_float(
                row[b_col] if b_col >= 0 else None, default=0.0, field="B_iso_or_equiv", line=line
            )
        )

    capping_groups, kept_unknown = _drop_groups_without_alpha_carbon(
        table, unknown_hetatm_positions
    )

    notes.extend(
        _atom_notes(
            n_rows=n_rows,
            n_kept=len(table.xyz),
            chain_tag=chain_tag,
            seq_tag=seq_tag,
            selected_model=selected_model,
            models_seen=models_seen,
            skipped_model=skipped_model,
            skipped_hydrogen=skipped_hydrogen,
            skipped_altloc=skipped_altloc,
            skipped_component=skipped_component,
            skipped_ligand=skipped_ligand,
            capping_groups=capping_groups,
            kept_unknown=kept_unknown,
            nonstandard_atom_records=nonstandard_atom_records,
            inferred_elements=inferred_elements,
        )
    )

    # Checked before emptiness: "model 7 does not exist" is the useful message, and
    # "nothing survived filtering" is only its consequence.
    if model is not None and model_col >= 0 and str(model) not in models_seen:
        raise StructureFileError(
            f"model={model} is not present; _atom_site holds model(s) "
            f"{', '.join(sorted(models_seen))} (source: {source!r})."
        )

    if not table.xyz:
        raise EmptyStructureError(
            f"No polymer atoms survived filtering of {n_rows} _atom_site "
            f"record(s) (source: {source!r}). "
            + " ".join(notes[-3:] if notes else ["The loop may be empty."])
        )

    return table, notes


def _drop_groups_without_alpha_carbon(
    table: _AtomTable, positions: list[int]
) -> tuple[Counter[str], Counter[str]]:
    """Remove polymer-listed HETATM groups that have no alpha carbon, in place.

    Returns
    -------
    tuple
        Atom counts per component id for the groups removed, and for the groups kept.
    """
    removed: Counter[str] = Counter()
    kept: Counter[str] = Counter()
    if not positions:
        return removed, kept
    has_alpha: dict[tuple[str, int, str, str], bool] = {}
    groups: list[tuple[str, int, str, str]] = []
    for position in positions:
        group = (
            table.chain_token[position],
            table.residue_number[position],
            table.insertion_code[position],
            table.residue_name[position],
        )
        groups.append(group)
        is_alpha = table.atom_name[position] == "CA" and table.element[position] == "C"
        has_alpha[group] = has_alpha.get(group, False) or is_alpha
    doomed: set[int] = set()
    for position, group in zip(positions, groups, strict=True):
        if has_alpha[group]:
            kept[group[3]] += 1
        else:
            removed[group[3]] += 1
            doomed.add(position)
    if doomed:
        survivors = [i for i in range(len(table.xyz)) if i not in doomed]
        table.xyz = [table.xyz[i] for i in survivors]
        table.atom_name = [table.atom_name[i] for i in survivors]
        table.element = [table.element[i] for i in survivors]
        table.residue_name = [table.residue_name[i] for i in survivors]
        table.residue_number = [table.residue_number[i] for i in survivors]
        table.chain_id = [table.chain_id[i] for i in survivors]
        table.chain_token = [table.chain_token[i] for i in survivors]
        table.insertion_code = [table.insertion_code[i] for i in survivors]
        table.b_factor = [table.b_factor[i] for i in survivors]
        table.occupancy = [table.occupancy[i] for i in survivors]
    return removed, kept


def _atom_notes(
    *,
    n_rows: int,
    n_kept: int,
    chain_tag: str,
    seq_tag: str,
    selected_model: str | None,
    models_seen: set[str],
    skipped_model: int,
    skipped_hydrogen: int,
    skipped_altloc: int,
    skipped_component: Counter[str],
    skipped_ligand: Counter[str],
    capping_groups: Counter[str],
    kept_unknown: Counter[str],
    nonstandard_atom_records: Counter[str],
    inferred_elements: int,
) -> list[str]:
    """Compose the provenance notes for one ``_atom_site`` pass.

    Every atom that was read and every atom that was not is accounted for here. The
    reader this replaces dropped records with no record of having done so, which is how
    a structure could lose half its atoms and still look plausible.
    """
    notes = [
        f"Read {n_kept} atom(s) from {n_rows} _atom_site record(s), using {chain_tag} "
        f"for chain ids and {seq_tag} for residue numbers."
    ]
    # Reported whenever anything was skipped, not only when several models were found: a
    # row whose pdbx_PDB_model_num is a placeholder is also skipped, and that would
    # otherwise be an unexplained gap between records read and atoms kept.
    if len(models_seen) > 1 or skipped_model:
        notes.append(
            f"_atom_site contains {len(models_seen)} model(s) "
            f"({', '.join(sorted(models_seen))}); model {selected_model} was read and "
            f"{skipped_model} atom(s) from other or unnumbered models were skipped. "
            f"Pass model=N to choose another."
        )
    if skipped_component:
        notes.append(
            f"Skipped {sum(skipped_component.values())} HETATM atom(s) of "
            f"{len(skipped_component)} non-polymer component(s): "
            f"{_summarize(skipped_component)}."
        )
    if skipped_ligand:
        notes.append(
            f"Skipped {sum(skipped_ligand.values())} HETATM atom(s) of amino-acid ligand(s) "
            f"({_summarize(skipped_ligand)}): the file places them outside every polymer "
            f"(their entity is not a polymer, or they have no label_seq_id), so they are "
            f"bound molecules, not residues of a chain."
        )
    if capping_groups:
        notes.append(
            f"Skipped {sum(capping_groups.values())} HETATM atom(s) of group(s) the file "
            f"lists in a polymer but which have no alpha carbon "
            f"({_summarize(capping_groups)}). DODO models one alpha carbon per residue, so a "
            f"terminal cap or other non-amino-acid group is not a residue it can keep."
        )
    if kept_unknown:
        notes.append(
            f"Kept {sum(kept_unknown.values())} HETATM atom(s) of modified residue(s) DODO "
            f"has no one-letter code for ({_summarize(kept_unknown)}): the file places them "
            f"in a polymer, so they were kept rather than leave a hole in the chain. They "
            f"read as 'X' in the sequence."
        )
    if skipped_hydrogen:
        notes.append(
            f"Skipped {skipped_hydrogen} hydrogen/deuterium atom(s); pass "
            f"keep_hydrogens=True to retain them."
        )
    if skipped_altloc:
        notes.append(
            f"Skipped {skipped_altloc} atom(s) in alternate locations; the first "
            f"alternate listed for each residue was kept."
        )
    if nonstandard_atom_records:
        notes.append(
            f"Kept {sum(nonstandard_atom_records.values())} ATOM atom(s) whose "
            f"component is not a standard amino acid "
            f"({_summarize(nonstandard_atom_records)}); these are most likely nucleic "
            f"acid or sugar residues. They were kept because they are ATOM records, but "
            f"DODO's geometry requires an alpha carbon per residue and will reject them."
        )
    if inferred_elements:
        notes.append(
            f"Inferred the element of {inferred_elements} atom(s) from their names "
            f"because type_symbol was absent or blank."
        )
    return notes


# ---------------------------------------------------------------------------
# Polymer metadata: deposited sequence and UniProt accession
# ---------------------------------------------------------------------------

_PARENTHESIZED: Final = re.compile(r"\(([^)]*)\)")


def _expand_one_letter_code(raw: str) -> str:
    """Collapse ``pdbx_seq_one_letter_code`` to plain one-letter codes.

    The non-canonical form writes modified monomers as ``(MSE)``. Only used as a
    fallback when ``pdbx_seq_one_letter_code_can`` is absent.
    """

    def substitute(match: re.Match[str]) -> str:
        return THREE_TO_ONE.get(match.group(1).strip().upper(), "X")

    return _PARENTHESIZED.sub(substitute, "".join(raw.split()))


def _split_strand_ids(raw: str | None) -> list[str]:
    if raw is None:
        return []
    return [part.strip() for part in raw.split(",") if part.strip()]


def _exptl_method(block: _Block) -> str | None:
    """Read ``_exptl.method``, whether it was written as an item or as a loop.

    A single-method entry is usually a plain item; a structure solved by more than one technique
    writes a loop instead. Both forms mean the same thing here -- the file describes a
    measurement -- so the methods are joined rather than the first taken.
    """
    loop = _category_loop(block, "exptl")
    if loop is None:
        return None
    methods = [row.get("method") for row, _line in loop.dict_rows()]
    return "; ".join(m for m in methods if m) or None


def _entity_poly_seq_sequences(block: _Block) -> dict[str, str]:
    """Read one-letter sequences from ``_entity_poly_seq``, keyed by entity id.

    ``_entity_poly_seq`` is the mmCIF SEQRES: one row per monomer of each polymer entity. It
    is the only place AlphaFold 3 output and DODO's own ``seqres=True`` files state a
    sequence at all -- neither writes ``_entity_poly.pdbx_seq_one_letter_code`` -- so a reader
    that looks only at ``_entity_poly`` finds those files have none.

    A position listed twice (``hetero`` microheterogeneity) contributes its first monomer.
    """
    loop = _category_loop(block, "entity_poly_seq")
    if loop is None:
        return {}
    entity_col = loop.column("entity_id")
    monomer_col = loop.column("mon_id")
    number_col = loop.column("num")
    if entity_col < 0 or monomer_col < 0:
        return {}
    monomers: dict[str, list[tuple[int, str]]] = {}
    seen: dict[str, set[str]] = {}
    for row in loop.rows:
        entity_id, monomer = row[entity_col], row[monomer_col]
        if entity_id is None or monomer is None:
            continue
        listed = monomers.setdefault(entity_id, [])
        number = row[number_col] if number_col >= 0 else None
        position = len(listed)
        if number is not None:
            if number in seen.setdefault(entity_id, set()):
                continue
            seen[entity_id].add(number)
            try:
                position = int(number)
            except ValueError:
                position = len(listed)
        listed.append((position, THREE_TO_ONE.get(monomer.upper(), "X")))
    # Sorted on ``num`` rather than trusted to be in order; the sort is stable, so rows that
    # carry no usable number keep the order they were written in.
    return {
        entity_id: "".join(letter for _, letter in sorted(listed, key=lambda item: item[0]))
        for entity_id, listed in monomers.items()
    }


def _entity_poly_sequences(
    block: _Block,
    entity_chains: dict[str, list[str]] | None = None,
) -> tuple[dict[str, str], dict[str, list[str]], list[str]]:
    """Read deposited sequences from ``_entity_poly``, falling back to ``_entity_poly_seq``.

    Parameters
    ----------
    block
        The data block.
    entity_chains
        Author chain ids of the atoms read for each ``label_entity_id``. Used to attach a
        sequence found only in ``_entity_poly_seq`` when no ``_entity_poly`` row names the
        entity's chains.

    Returns
    -------
    dict
        Chain id (author, per ``pdbx_strand_id``) to deposited one-letter sequence.
    dict
        Entity id to its strand ids, reused to map ``_struct_ref`` by entity.
    list of str
        Provenance notes.
    """
    notes: list[str] = []
    sequences: dict[str, str] = {}
    entity_strands: dict[str, list[str]] = {}
    monomer_sequences = _entity_poly_seq_sequences(block)

    def attach(strands: list[str], sequence: str) -> None:
        for chain_id in strands:
            if chain_id in sequences and sequences[chain_id] != sequence:
                notes.append(
                    f"_entity_poly maps chain {chain_id!r} to more than one sequence; "
                    f"the first was kept."
                )
                continue
            sequences[chain_id] = sequence

    used_fallback = 0
    from_monomers = 0
    described: set[str] = set()
    loop = _category_loop(block, "entity_poly")
    for row, _line in loop.dict_rows() if loop is not None else ():
        strands = _split_strand_ids(row.get("pdbx_strand_id"))
        entity_id = row.get("entity_id")
        if entity_id is not None:
            entity_strands[entity_id] = strands
            described.add(entity_id)
        canonical = row.get("pdbx_seq_one_letter_code_can")
        if canonical is not None:
            sequence = "".join(canonical.split())
        else:
            raw = row.get("pdbx_seq_one_letter_code")
            if raw is not None:
                sequence = _expand_one_letter_code(raw)
                used_fallback += 1
            elif entity_id is not None and entity_id in monomer_sequences:
                sequence = monomer_sequences[entity_id]
                from_monomers += 1
            else:
                notes.append(
                    f"_entity_poly entity {entity_id!r} has no sequence; the deposited "
                    f"sequence for chain(s) {strands or '(unnamed)'} is unavailable."
                )
                continue
        if not strands:
            notes.append(
                f"_entity_poly entity {entity_id!r} has no pdbx_strand_id, so its "
                f"deposited sequence could not be attached to a chain."
            )
            continue
        attach(strands, sequence)

    # Entities that _entity_poly does not describe at all, but whose monomers are listed. The
    # atoms say which chains they are: label_entity_id ties each row to its entity.
    for entity_id, sequence in monomer_sequences.items():
        if entity_id in described:
            continue
        strands = list((entity_chains or {}).get(entity_id, ()))
        if not strands:
            notes.append(
                f"_entity_poly_seq lists entity {entity_id!r}, but no _entity_poly row and no "
                f"atom names its chain(s), so its sequence could not be attached to a chain."
            )
            continue
        entity_strands[entity_id] = strands
        attach(strands, sequence)
        from_monomers += 1

    if used_fallback:
        notes.append(
            f"{used_fallback} _entity_poly entity/entities had no "
            f"pdbx_seq_one_letter_code_can; the sequence was derived from "
            f"pdbx_seq_one_letter_code, with unrecognized modified monomers as X."
        )
    if from_monomers:
        notes.append(
            f"The sequence of {from_monomers} entity/entities is stated only as "
            f"_entity_poly_seq monomers; it was read from there, with unrecognized monomers "
            f"as X."
        )
    return sequences, entity_strands, notes


def _struct_ref_uniprot(
    block: _Block, entity_strands: dict[str, list[str]]
) -> tuple[dict[str, str], list[str]]:
    """Map chain ids to UniProt accessions via ``_struct_ref`` / ``_struct_ref_seq``."""
    notes: list[str] = []
    mapping: dict[str, str] = {}

    ref_loop = _category_loop(block, "struct_ref")
    if ref_loop is None:
        return mapping, notes

    accession_by_ref: dict[str, str] = {}
    entity_by_ref: dict[str, str] = {}
    non_uniprot: Counter[str] = Counter()
    for row, _line in ref_loop.dict_rows():
        db_name = (row.get("db_name") or "").upper()
        ref_id = row.get("id")
        accession = row.get("pdbx_db_accession")
        if db_name != "UNP":
            if db_name:
                non_uniprot[db_name] += 1
            continue
        if accession is None:
            notes.append(
                f"_struct_ref {ref_id!r} names UNP but has no pdbx_db_accession, so no "
                f"UniProt id could be recorded."
            )
            continue
        if ref_id is not None:
            accession_by_ref[ref_id] = accession
            entity_id = row.get("entity_id")
            if entity_id is not None:
                entity_by_ref[ref_id] = entity_id

    if non_uniprot:
        notes.append(
            f"_struct_ref cites non-UniProt database(s) ({_summarize(non_uniprot)}); "
            f"only UNP references are recorded."
        )
    if not accession_by_ref:
        return mapping, notes

    seq_loop = _category_loop(block, "struct_ref_seq")
    if seq_loop is not None:
        for row, _line in seq_loop.dict_rows():
            ref_id = row.get("ref_id")
            if ref_id is None or ref_id not in accession_by_ref:
                continue
            for chain_id in _split_strand_ids(row.get("pdbx_strand_id")):
                mapping.setdefault(chain_id, accession_by_ref[ref_id])

    if not mapping:
        # Some depositions carry _struct_ref without _struct_ref_seq. The entity is
        # still enough to reach the chains, via _entity_poly.pdbx_strand_id.
        for ref_id, accession in accession_by_ref.items():
            for chain_id in entity_strands.get(entity_by_ref.get(ref_id, ""), []):
                mapping.setdefault(chain_id, accession)
        if mapping:
            notes.append(
                "_struct_ref_seq was absent or unusable; UniProt accessions were mapped "
                "to chains through _entity_poly.pdbx_strand_id instead."
            )
        else:
            notes.append(
                "_struct_ref names a UniProt accession but it could not be attached to "
                "any chain (no _struct_ref_seq.pdbx_strand_id and no matching entity)."
            )
    return mapping, notes


# ---------------------------------------------------------------------------
# Unobserved residues
# ---------------------------------------------------------------------------

_UNOBS_CATEGORY: Final = "pdbx_unobs_or_zero_occ_residues"


def read_unobserved_residues(text: str) -> dict[str, list[tuple[int, str]]]:
    """Read the depositor's list of residues present in the construct but not modelled.

    ``_pdbx_unobs_or_zero_occ_residues`` is the authoritative statement of what is
    missing from a deposited model: it is written by the depositor, who knows the
    construct, and it needs no alignment to recover. It is the correct starting point
    for finding regions DODO must rebuild.

    Parameters
    ----------
    text
        Complete mmCIF text.

    Returns
    -------
    dict
        Author chain id to ``(residue_number, insertion_code)`` pairs, in file order,
        deduplicated. Empty when the file does not carry the category -- which most
        AlphaFold models and many older entries do not.

        The insertion code is part of the key rather than dropped, because 100 and 100A
        are two residues of the construct and reporting one where two are missing
        understates the gap. Kabat CDR numbering makes unmodelled ``100A``-``100K`` loops
        routine in antibody structures, which are exactly the entries with loops to
        rebuild.

    Notes
    -----
    Rows are merged across models: the category carries ``PDB_model_num``, but a residue
    unmodelled in one model is unmodelled in the deposited construct either way.

    This should eventually live on :class:`~dodo.structure.Structure` (as a per-chain
    array of unmodelled residue numbers) rather than being re-read from text; it is a
    free function only because this module may not modify ``structure.py``.

    Raises
    ------
    MalformedRecordError
        If the category is present but a row lacks a chain id or residue number, or the
        residue number is not an integer. Silently skipping such a row would understate
        what is missing from the model, which is the opposite of this function's job.
    """
    result: dict[str, list[tuple[int, str]]] = {}
    for block in _parse_blocks(text, categories=frozenset({_UNOBS_CATEGORY})):
        loop = _category_loop(block, _UNOBS_CATEGORY)
        if loop is None:
            continue
        for row, line in loop.dict_rows():
            chain_id = row.get("auth_asym_id") or row.get("label_asym_id")
            number = row.get("auth_seq_id") or row.get("label_seq_id")
            if chain_id is None or number is None:
                raise MalformedRecordError(
                    f"_{_UNOBS_CATEGORY} row has no usable chain id and residue number "
                    f"(needs auth_asym_id/auth_seq_id or the label_ equivalents)",
                    _line_or_none(line),
                )
            try:
                residue_number = int(number)
            except ValueError:
                raise MalformedRecordError(
                    f"_{_UNOBS_CATEGORY} residue number is not an integer: {number!r}",
                    _line_or_none(line),
                ) from None
            # A '.' or '?' placeholder arrives as None and means "no insertion code".
            insertion_code = row.get("pdb_ins_code") or ""
            residues = result.setdefault(chain_id, [])
            identity = (residue_number, insertion_code)
            if identity not in residues:
                residues.append(identity)
    return result


# ---------------------------------------------------------------------------
# Public reader
# ---------------------------------------------------------------------------

_READ_CATEGORIES: Final = frozenset(
    {
        "atom_site",
        "entity",
        "entity_poly",
        "entity_poly_seq",
        "exptl",
        "struct_ref",
        "struct_ref_seq",
        _UNOBS_CATEGORY,
    }
)


#: A ``data_`` block header. Mandatory in mmCIF: a file without one is not mmCIF,
#: whatever else it contains.
_DATA_BLOCK: Final = re.compile(r"(?mi)^[ \t]*data_\S")
#: Any other STAR construct -- ``loop_``, or a ``_category.tag`` item. Present in every
#: mmCIF and in no PDB file, since PDB lines begin with a fixed-width record name.
_STAR_CONSTRUCT: Final = re.compile(r"(?mi)^[ \t]*(?:loop_[ \t]*$|_[A-Za-z0-9]+\.[A-Za-z0-9_]+)")
#: How many lines to inspect when looking for PDB record names.
_SNIFF_LINES: Final = 200


def _looks_like_pdb(text: str) -> bool:
    """Report whether ``text`` is plainly a PDB-format file rather than mmCIF.

    Keyed on PDB record names, which a column-aligned mmCIF ``_atom_site`` row shares: a
    real RCSB row begins with the literal text ``"ATOM  "``, so this cannot be used to
    tell the formats apart on its own. It is only ever consulted once :data:`_DATA_BLOCK`
    and :data:`_STAR_CONSTRUCT` have established that the text is not mmCIF, and then only
    to make the error message name the right reader. Consulting it *after* a failed parse
    instead -- which is what this module used to do -- turns every diagnostic about a
    legal-but-broken mmCIF into "this is PDB format", discarding the real cause and the
    line number that located it.
    """
    pdb_records = ("HEADER", "ATOM  ", "HETATM", "REMARK", "SEQRES", "CRYST1", "MODEL ")
    return any(line[:6] in pdb_records for line in _split_lines(text)[:_SNIFF_LINES])


def _select_block(blocks: list[_Block], source: str | None) -> tuple[_Block, _Loop, list[str]]:
    """Choose the data block holding coordinates, and note any others."""
    notes: list[str] = []
    with_atoms = [
        (block, loop)
        for block, loop in ((b, _category_loop(b, "atom_site")) for b in blocks)
        if loop is not None
    ]
    if not with_atoms:
        raise StructureFileError(
            f"No _atom_site records found in {source or 'the mmCIF text'}; "
            f"data block(s) present: {', '.join(block.name for block in blocks) or 'none'}."
        )
    block, loop = with_atoms[0]
    if len(with_atoms) > 1:
        others = ", ".join(other.name for other, _ in with_atoms)
        notes.append(
            f"{len(with_atoms)} data blocks carry coordinates ({others}); block "
            f"{block.name!r} was read."
        )
    elif len(blocks) > 1:
        notes.append(
            f"Read data block {block.name!r}; {len(blocks) - 1} other block(s) carry no "
            f"coordinates and were ignored."
        )
    return block, loop, notes


def _require_storable_insertion_codes(table: _AtomTable, source: str | None) -> None:
    """Refuse a file whose insertion codes are longer than ``Structure`` stores.

    Called *before* a ``Structure`` is built, because clipping part of a residue's identity is
    not a cosmetic loss: two residues differing only in insertion code (10A and 10AB) become one
    residue holding two alpha carbons, and ``ca_indices`` then keeps whichever came last without
    a word. By the time ``from_atom_records`` has grouped the atoms, the evidence that two
    residues went in has been destroyed, so it has to be caught here.

    The width is read from :data:`~dodo.structure.IDENTIFIER_WIDTHS`, which is where
    ``Structure`` states it. The other fields listed there -- atom name, element, residue name
    -- are labels nothing keys on; ``Structure`` clips an over-wide one and says so in its own
    notes, so this reader no longer says it a second time. Chain ids are not listed at all:
    they are held whole, at any length, so a biological assembly's ``AB-10`` reads.
    """
    width = IDENTIFIER_WIDTHS["insertion_code"]
    offenders = sorted({code for code in table.insertion_code if len(code) > width})
    if offenders:
        raise StructureFileError(
            f"{len(offenders)} insertion_code value(s) do not survive storage in Structure, "
            f"which holds {width} character(s) of an insertion code: {offenders[:5]}. Keeping "
            f"them would merge residues that differ only by insertion code, leaving one "
            f"residue with two alpha carbons (source: {source!r})."
        )


def _component_id_conflicts(structure: Structure, table: _AtomTable) -> list[str]:
    """Report residues whose atoms disagree about the component id.

    ``from_atom_records`` stores one residue name per residue, taken from that residue's
    first atom, so a residue whose atoms carry two different component ids -- point
    microheterogeneity, or a malformed file -- loses the others. That loss is real and
    belongs in the notes. It is emphatically *not* a fixed-width dtype problem, which is
    what comparing a per-atom set of names against a per-residue array made it look like:
    that comparison reported a three-character component id as "truncated" while never
    reporting the component id that was actually dropped.
    """
    per_atom = np.asarray(table.residue_name, dtype=np.str_)
    first_of_residue = per_atom[structure.residue_atom_offsets[:-1]]
    differing = np.flatnonzero(per_atom != first_of_residue[structure.residue_index])
    if differing.size == 0:
        return []
    examples = "; ".join(
        f"{structure.residue_label(int(structure.residue_index[i]))} has atom "
        f"{table.atom_name[i]} labelled {per_atom[i]}"
        for i in differing[:3]
    )
    return [
        f"{differing.size} atom(s) carry a component id that differs from the one stored "
        f"for their residue ({examples}). Structure keeps one component id per residue, "
        f"taken from its first atom, so the others were dropped."
    ]


def _structure_from_table(table: _AtomTable, source: str | None) -> Structure:
    """Build the structure for one model's atoms, with each chain under its own id.

    Chains are assembled under stand-in labels, one per ``(auth_asym_id, label_asym_id)``
    pair, so that two chains sharing an author chain id stay two chains: mmCIF has no ``TER``
    to keep them apart, only ``label_asym_id``. The author ids are put back afterwards.
    """
    structure = Structure.from_atom_records(
        xyz=np.array(table.xyz, dtype=np.float64),
        atom_name=table.atom_name,
        element=table.element,
        residue_name=table.residue_name,
        residue_number=table.residue_number,
        chain_id=table.chain_token,
        insertion_code=table.insertion_code,
        b_factor=np.asarray(table.b_factor, dtype=np.float64),
        occupancy=np.asarray(table.occupancy, dtype=np.float64),
        source=source,
    )
    _restore_chain_ids(structure, table.chain_id_of_token)
    return structure


def _attach_block_metadata(structure: Structure, table: _AtomTable, block: _Block) -> list[str]:
    """Attach what the data block says about a structure, and return the notes that go with it.

    Experimental method, deposited sequences, UniProt accessions, and the checks that compare
    the atoms read against them. Shared by :func:`parse_cif_text` and
    :func:`~dodo.io.ensemble.read_ensemble`, so that an ensemble's topology is described
    exactly as a single structure read from the same file would be.
    """
    notes = _component_id_conflicts(structure, table)

    structure.experimental_method = classify_experimental_method(_exptl_method(block))

    sequences, entity_strands, sequence_notes = _entity_poly_sequences(block, table.entity_chains)
    notes.extend(sequence_notes)
    uniprot, uniprot_notes = _struct_ref_uniprot(block, entity_strands)
    notes.extend(uniprot_notes)

    observed_ids = {chain.chain_id for chain in structure.chains}
    for chain in structure.chains:
        chain.full_sequence = sequences.get(chain.chain_id)
        chain.uniprot_id = uniprot.get(chain.chain_id)
        if chain.full_sequence is not None and len(chain.sequence) > len(chain.full_sequence):
            notes.append(
                f"Chain {chain.chain_id!r} has {len(chain.sequence)} observed residues "
                f"but its deposited sequence is only {len(chain.full_sequence)} long; "
                f"the _entity_poly strand mapping looks wrong, so treat full_sequence "
                f"for this chain with suspicion."
            )
    unmapped = sorted(set(sequences) - observed_ids)
    if unmapped:
        notes.append(
            f"_entity_poly names chain(s) {unmapped[:5]} that have no atoms in the "
            f"model read; their deposited sequences were not attached to anything."
        )
    notes.extend(_non_protein_chain_notes(structure))
    per_atom_note = _per_atom_annotation_note(
        structure,
        np.asarray(table.b_factor, dtype=np.float64),
        np.asarray(table.occupancy, dtype=np.float64),
    )
    if per_atom_note is not None:
        notes.append(per_atom_note)
    return notes


def parse_cif_text(
    text: str,
    *,
    source: str | None = None,
    model: int | None = None,
    keep_hydrogens: bool = False,
    on_progress: Callable[[int], None] | None = None,
) -> Structure:
    """Parse mmCIF text into a :class:`~dodo.structure.Structure`.

    Atoms are kept in file order, which is already residue-grouped in any file written
    by a deposition or prediction pipeline. Nothing is sorted and nothing is merged:
    residue grouping and chain construction are left entirely to
    :meth:`~dodo.structure.Structure.from_atom_records`, so an out-of-order file is
    reported through ``structure.notes`` rather than quietly repaired.

    Parameters
    ----------
    text
        Complete mmCIF text.
    source
        Provenance string recorded on the structure, normally a path.
    model
        ``pdbx_PDB_model_num`` to read. ``None`` reads the first model in the file;
        merging models (which the previous reader did) puts every model's atoms in one
        coordinate array and doubles every residue. Only the rows of the model read are
        held in memory.
    keep_hydrogens
        Keep hydrogen and deuterium atoms. Off by default: DODO rebuilds CA traces and
        then adds backbone atoms, so input hydrogens are dead weight.

    Returns
    -------
    Structure
        With ``notes`` describing everything read and everything skipped, and with
        ``Chain.full_sequence`` and ``Chain.uniprot_id`` filled in where ``_entity_poly``
        (or ``_entity_poly_seq``) and ``_struct_ref`` provide them.

    Raises
    ------
    UnsupportedFormatError
        If the text has no ``data_`` block.
    StructureFileError
        If there is no ``_atom_site`` category, if it lacks a column DODO cannot do
        without, if the requested model is absent, or if an insertion code is too long for
        ``Structure`` to store without merging distinct residues.
    MalformedRecordError
        If a row cannot be parsed, or holds a coordinate that is not finite (``nan``,
        ``inf``, a number too large for a float); carries the line number.
    EmptyStructureError
        If no polymer atoms survive filtering.
    """
    if text[:1] == "\ufeff":
        # A byte-order mark that survived decoding. It is not content, and left in place it
        # hides the data_ line behind it.
        text = text[1:]
    # Format is decided before parsing, and on STAR constructs rather than on what the
    # atom rows look like. Deciding it afterwards, from the shape of the lines, mistakes
    # any column-aligned mmCIF -- which is to say any file RCSB wrote -- for PDB the
    # moment anything else about it is wrong, and throws away the real error with its
    # line number.
    if _DATA_BLOCK.search(text) is None:
        if _STAR_CONSTRUCT.search(text) is None and _looks_like_pdb(text):
            raise UnsupportedFormatError(
                f"{source or 'This text'} is PDB format, not mmCIF; use read_pdb."
            )
        raise UnsupportedFormatError(
            f"{source or 'This text'} contains no data_ block, so it is not mmCIF."
        )

    with _gc_paused():
        blocks = _parse_blocks(
            text,
            categories=_READ_CATEGORIES,
            on_progress_rows=on_progress,
            atom_site_model=model,
        )
        if not blocks:
            # A data_ header matched but the tokenizer found none, so the only ``data_`` in
            # the file is inside a text field or a comment.
            raise UnsupportedFormatError(
                f"{source or 'This text'} contains no data_ block, so it is not mmCIF."
            )

        block, atom_site, notes = _select_block(blocks, source)

        table, atom_notes = _extract_atoms(
            atom_site,
            model=model,
            keep_hydrogens=keep_hydrogens,
            source=source,
            entities=_polymer_entities(block),
        )
        notes.extend(atom_notes)
        _require_storable_insertion_codes(table, source)

        structure = _structure_from_table(table, source)
        notes.extend(_attach_block_metadata(structure, table, block))

    # Parse provenance first, so a reader of structure.notes sees what was read before
    # what from_atom_records inferred from it.
    structure.notes[:0] = notes
    return structure


def _decode_cif_bytes(raw: bytes, name: str) -> tuple[str, str | None]:
    """Decode the bytes of an mmCIF file, returning the text and a note if it was not UTF-8."""
    try:
        return raw.decode("utf-8"), None
    except UnicodeDecodeError:
        # mmCIF is meant to be ASCII, but depositor-authored fields (author names,
        # titles) occasionally carry latin-1 bytes. Those fields are not coordinates,
        # so decode permissively rather than refusing the file.
        return raw.decode("latin-1"), f"{name} is not valid UTF-8; it was decoded as latin-1."


def _parse_cif_bytes(
    raw: bytes,
    *,
    source: str,
    model: int | None = None,
    keep_hydrogens: bool = False,
    on_progress: Callable[[int], None] | None = None,
) -> Structure:
    """Parse the decompressed bytes of an mmCIF file.

    Separate from :func:`read_cif` so that :func:`~dodo.io.read_structure`, which has to read
    a file to decide its format, does not then read it a second time.
    """
    text, decode_note = _decode_cif_bytes(raw, source)
    structure = parse_cif_text(
        text,
        source=source,
        model=model,
        keep_hydrogens=keep_hydrogens,
        on_progress=on_progress,
    )
    if decode_note is not None:
        structure.notes.insert(0, decode_note)
    return structure


def read_cif(
    path: str | Path,
    *,
    model: int | None = None,
    keep_hydrogens: bool = False,
    on_progress: Callable[[int], None] | None = None,
) -> Structure:
    """Read an mmCIF file into a :class:`~dodo.structure.Structure`.

    Parameters
    ----------
    path
        Path to a ``.cif``/``.mmcif`` file, optionally gzipped (detected by magic
        bytes, since that is how RCSB and the AlphaFold database serve them).
    model
        ``pdbx_PDB_model_num`` to read; ``None`` reads the first model.
    keep_hydrogens
        Keep hydrogen and deuterium atoms.

    Returns
    -------
    Structure
        See :func:`parse_cif_text`.

    Raises
    ------
    StructureFileError
        If the file cannot be read or decompressed, plus everything
        :func:`parse_cif_text` raises.
    """
    file_path = Path(path)
    return _parse_cif_bytes(
        _read_file_bytes(file_path),
        source=str(file_path),
        model=model,
        keep_hydrogens=keep_hydrogens,
        on_progress=on_progress,
    )
