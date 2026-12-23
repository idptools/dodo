"""Putting back the residues a structure did not model.

A crystal or cryo-EM structure contains what could be resolved. What could not be resolved is,
overwhelmingly, disordered -- which is to say it is exactly what DODO exists to rebuild, and it
is not in the file. Handing DODO such a structure and a reference sequence lets it answer the
question the file cannot: **every residue the reference says is there and the structure does not
show is treated as disordered, and rebuilt.**

The reference comes from whichever of these is available, in this order:

* a FASTA the caller supplies (see :mod:`dodo.io.fasta`), which is the general case;
* ``Chain.full_sequence``, already parsed from ``SEQRES`` or mmCIF ``_entity_poly``.

Where the inserted residues go
------------------------------
Insertion happens **after** region identification, and that ordering is load-bearing. An
inserted residue has no coordinates; it gets a placeholder alpha carbon so the arrays stay
well-formed, and that placeholder is fiction. Burial is scored from coordinates, so letting
region identification see the placeholders would let fiction decide which residues are folded --
a straight line drawn through a protein core scores as buried, and the region DODO most needs to
rebuild would come out classified as structure.

So the regions are decided on the observed geometry, and the inserted residues are then spliced
into that decision by where they fall:

* strictly inside a folded domain -- an unresolved surface loop -- becomes a **loop** of that
  domain. It is rebuilt between two fixed anchors, and the domain stays one rigid body, which is
  what keeps the two halves of a split domain from being pulled apart;
* inside or against a disordered region extends that region;
* between two folded domains with nothing between them becomes a new connecting IDR;
* past either end of the chain extends, or creates, a terminal IDR.

What is not guessed
-------------------
A gap whose flanking anchors are further apart than the missing residues can physically span is
detected before anything is inserted and reported, not attempted: no conformation exists, and
inserting the residues would only turn a statement about the input into a build failure. And a
region whose build fails afterwards has its placeholder residues **removed from the output**
rather than written -- there is no input geometry to fall back on, so writing them would be
writing a straight line and calling it a structure.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from itertools import pairwise

import numpy as np

from ..constants import (
    BACKBONE_ANGLE_OBSERVED_MAX,
    BACKBONE_ANGLE_OBSERVED_MIN,
    CA_CA_BOND_LENGTH,
)
from ..engines.walk import max_reach, min_reach
from ..exceptions import InvalidRegionError
from ..structure import Chain, Domain, DomainKind, Span, Structure

__all__ = [
    "ChainInsertion",
    "InsertionReport",
    "NumberingBreak",
    "SequenceMapping",
    "hold_observed_residues",
    "insert_unmodelled_residues",
    "kept_as_input",
    "map_to_reference",
    "numbering_breaks",
    "region_break",
    "skipped_for_length",
]


def hold_observed_residues(structure: Structure) -> list[str]:
    """Re-tile every chain so that anything observed is fixed and only insertions are rebuilt.

    The rule for an experimental structure, in Ryan's words: a residue resolved in the map is
    "sufficiently static to be resolved", so it stays exactly where the experiment put it --
    **however few of them there are**. It is not a claim that the residues form a folded domain.
    What is missing is what is dynamic, and that is what gets built.

    Region identification cannot express this, because it answers a different question. It scores
    burial and needs :data:`~dodo.constants.MIN_FOLDED_DOMAIN_LENGTH` residues before it will call
    anything folded -- so a chain with 19 residues resolved gets *no* folded domain, the whole
    chain becomes one anchor-free region, and DODO regenerates it and lands it on a centroid
    computed from placeholder coordinates. Measured on 7R5J: 48 of the 56 Nup98 copies model only
    19 residues each, and every one of them was rebuilt from scratch and flung up to 855 A out of
    the pore, leaving 38 detached islands in the output.

    So this replaces the burial-based tiling outright: each run of observed residues becomes a
    folded domain, each run of inserted residues an IDR anchored to whatever flanks it. Length
    does not enter into it.

    Returns notes describing what it did, for the report.
    """
    notes: list[str] = []
    held = rebuilt = 0
    for chain in structure.chains:
        inserted = structure.inserted[chain.span.slice]
        domains: list[Domain] = []
        for start, stop, is_inserted in _alternating_runs(inserted, chain.span.start):
            if is_inserted:
                domains.append(
                    Domain(
                        structure=structure,
                        span=Span(
                            start,
                            stop,
                            n_anchor=start - 1 if start > chain.span.start else None,
                            c_anchor=stop if stop < chain.span.stop else None,
                        ),
                        kind=DomainKind.IDR,
                    )
                )
                rebuilt += stop - start
            else:
                domains.append(
                    Domain(structure=structure, span=Span(start, stop), kind=DomainKind.FOLDED)
                )
                held += stop - start
        chain.domains = domains
        chain.validate_domains()

    notes.append(
        f"experimental input: {held} observed residue(s) are held exactly as deposited and "
        f"{rebuilt} inserted residue(s) are rebuilt around them. A residue resolved in the "
        f"experiment is treated as static however short the stretch it belongs to, so region "
        f"identification's folded/disordered call is not used here."
    )
    if not rebuilt:
        notes.append(
            "nothing was rebuilt: every residue in this structure was observed. Supply the "
            "full-length sequence with fasta= (or --fasta) to build the residues the file does "
            "not model, or pass units='predicted' (--units predicted) to re-sample its "
            "disordered regions."
        )
    return notes


def _alternating_runs(mask: np.ndarray, offset: int) -> list[tuple[int, int, bool]]:
    """Split a boolean mask into maximal runs, as ``(start, stop, value)`` absolute indices."""
    if mask.size == 0:
        return []
    edges = np.flatnonzero(np.diff(mask)) + 1
    bounds = np.concatenate([[0], edges, [mask.size]])
    return [(offset + int(a), offset + int(b), bool(mask[a])) for a, b in pairwise(bounds)]


def skipped_for_length(structure: Structure, span: Span, min_length: int) -> bool:
    """Whether a region is left alone for being too short to be worth rebuilding.

    The one predicate every caller must agree on -- the builder that skips the region, the
    pre-marker that puts it into the obstacle set before anything is built, and the rigid-unit
    rule that treats an unrebuilt link as part of the rigid body. When they disagreed, a region
    was skipped by one and treated as buildable by another.

    **An inserted region is never skipped, however short.** The skip exists because a short
    region's input coordinates are good enough to leave alone; an inserted region has no input
    coordinates at all, only a placeholder, so skipping it would leave a straight line in the
    output. Two inserted residues between two folded domains have to be built or removed, and
    building them is trivially possible.
    """
    if bool(structure.inserted[span.slice].any()):
        return False
    return (span.stop - span.start) < min_length


@dataclass(frozen=True, slots=True)
class NumberingBreak:
    """Two successive residues of one chain that are not bonded: residues are missing between.

    Both signals have to agree. The file's numbering skips (499 is followed by 521), AND the two
    alpha carbons are too far apart to be one virtual bond. Either alone is ordinary: author
    numbering jumps at a fusion boundary with nothing missing, and a strained junction is still
    a junction.
    """

    chain_id: str
    #: Positional index of the residue before the break. The one after it is ``before + 1``.
    before: int
    #: The two residues as the input file numbers them, insertion code included.
    before_id: str
    after_id: str
    #: Residue numbers the file skips between the two. Zero when the numbering runs backwards.
    n_missing: int
    #: Distance between the two alpha carbons, in Angstroms.
    separation: float

    def __str__(self) -> str:
        skipped = (
            f"the numbering skips {self.n_missing} residue(s)"
            if self.n_missing > 0
            else "the numbering does not continue"
        )
        return (
            f"chain {self.chain_id} residues {self.before_id} and {self.after_id}: {skipped} "
            f"and their alpha carbons are {self.separation:.1f} A apart, too far to be bonded"
        )


def numbering_breaks(structure: Structure) -> tuple[NumberingBreak, ...]:
    """Find every place a chain is interrupted by residues the file does not contain.

    The rule ``dodo add-backbone`` cuts a trace on
    (:func:`~dodo.construct.ca_trace.prepare_ca_trace`), reused rather than restated: residue
    ``i + 1`` is NOT bonded to residue ``i`` when the
    numbering says they are not neighbours -- its own
    :func:`~dodo.construct.ca_trace._contiguous_numbering` -- and their alpha carbons are further
    apart than :data:`~dodo.construct.ca_trace.DEFAULT_BREAK_DISTANCE`. That is also the margin
    the PDB writer draws a CONECT record on and the rule the validator skips a bond on, so a
    break found here is one every other part of DODO already agrees is a break.

    It matters because a region is generated as ONE continuous chain. Rebuilding a disordered
    region that contains such a break closes it: measured on arf19 with residues 500-520 removed,
    the two residues 35.9 A apart came out 3.81 A apart with a 1.33 A peptide bond between them,
    and the report said nothing was missing.

    Returns
    -------
    tuple of NumberingBreak
        In residue order. Empty for a structure numbered without gaps.
    """
    from .ca_trace import DEFAULT_BREAK_DISTANCE, _contiguous_numbering

    if structure.n_residues < 2:
        return ()
    same_chain = structure.chain_index[1:] == structure.chain_index[:-1]
    # Observed residues only. An inserted residue's alpha carbon is a placeholder on a straight
    # line between its anchors, so its distance to a neighbour says nothing about the chain --
    # and a region of inserted residues is exactly what must NOT be mistaken for unbuildable.
    observed = ~(structure.inserted[1:] | structure.inserted[:-1])
    candidates = np.flatnonzero(same_chain & observed & ~_contiguous_numbering(structure))
    if candidates.size == 0:
        return ()
    ca = structure.xyz[structure.ca_indices]
    separation = np.linalg.norm(ca[candidates + 1] - ca[candidates], axis=1)
    breaks: list[NumberingBreak] = []
    for junction, distance in zip(candidates, separation, strict=True):
        if not distance > DEFAULT_BREAK_DISTANCE:
            continue
        before = int(junction)
        breaks.append(
            NumberingBreak(
                chain_id=structure.chains[int(structure.chain_index[before])].chain_id,
                before=before,
                before_id=structure.residue_id(before),
                after_id=structure.residue_id(before + 1),
                n_missing=max(
                    0,
                    int(structure.residue_number[before + 1] - structure.residue_number[before])
                    - 1,
                ),
                separation=float(distance),
            )
        )
    return tuple(breaks)


def region_break(
    structure: Structure, span: Span, breaks: Sequence[NumberingBreak] | None = None
) -> NumberingBreak | None:
    """Return the first chain break a region would have to be built across, or ``None``.

    A region is built from its N-terminal anchor to its C-terminal one, so the junctions that
    count are every one from the anchor before the span to the anchor after it -- a break
    between the last folded residue and the first disordered one is as fatal as one mid-region.

    Parameters
    ----------
    structure
        The structure the span indexes.
    span
        The region, with its anchors.
    breaks
        The result of :func:`numbering_breaks` for ``structure``, when the caller already has
        it. Pass it from any loop over regions: recomputing it costs a pass over the whole
        structure each time.
    """
    if breaks is None:
        breaks = numbering_breaks(structure)
    first = span.n_anchor if span.n_anchor is not None else span.start
    last = span.c_anchor if span.c_anchor is not None else span.stop - 1
    for found in breaks:
        if first <= found.before < last:
            return found
    return None


def kept_as_input(
    structure: Structure,
    span: Span,
    min_length: int,
    breaks: Sequence[NumberingBreak] | None = None,
) -> bool:
    """Whether a region is known, before anything is built, to keep its input coordinates.

    Two reasons, and every caller has to agree on both: it is too short to be worth rebuilding
    (:func:`skipped_for_length`), or it cannot be built as one chain because residues are missing
    from the middle of it (:func:`region_break`).

    What follows from "kept" is the same either way, which is why this is one predicate. The
    region's coordinates are final from the outset, so it is an obstacle to everything built
    around it; it is a rigid link between the folded domains on either side of it; and it has to
    MOVE with the folded domain it is bonded to, or repositioning that domain tears the chain --
    measured at 165 A between residues 1041 and 1042 of arf19 under ``min_length=50``.
    """
    return skipped_for_length(structure, span, min_length) or (
        region_break(structure, span, breaks) is not None
    )


#: One-letter code to the three-letter name written for an inserted residue.
#:
#: Inverted from :data:`~dodo.constants.THREE_TO_ONE`, preferring the standard name where
#: several map to the same letter -- an inserted residue is one the structure never showed, so
#: there is no evidence it is selenomethionine rather than methionine, and writing MSE would be
#: inventing a modification.
_ONE_TO_THREE: dict[str, str] = {
    "A": "ALA",
    "C": "CYS",
    "D": "ASP",
    "E": "GLU",
    "F": "PHE",
    "G": "GLY",
    "H": "HIS",
    "I": "ILE",
    "K": "LYS",
    "L": "LEU",
    "M": "MET",
    "N": "ASN",
    "P": "PRO",
    "Q": "GLN",
    "R": "ARG",
    "S": "SER",
    "T": "THR",
    "V": "VAL",
    "W": "TRP",
    "Y": "TYR",
    "O": "PYL",
    "U": "SEC",
    "X": "UNK",
}

#: Fraction of a chain's observed residues that may disagree with the reference before the
#: reference is rejected for that chain.
#:
#: CHOICE. A few disagreements are ordinary -- engineered point mutations, a modified residue
#: read as X, a cloning artefact. A tenth of the chain disagreeing means the reference is a
#: different protein, and rebuilding a chain against the wrong sequence produces a confident,
#: wrong answer, which is worse than declining.
MAX_REFERENCE_MISMATCH_FRACTION = 0.1

#: Shifts searched when trying to explain author numbering as a constant offset into the
#: reference. CHOICE: wide enough for a cleaved tag or a construct numbered from its own start,
#: narrow enough that the scan stays trivial.
_MAX_NUMBERING_SHIFT = 5000


@dataclass(frozen=True, slots=True)
class SequenceMapping:
    """Where each observed residue of a chain sits in its reference sequence."""

    #: Index into the reference for each observed residue, strictly increasing.
    positions: np.ndarray
    #: How the mapping was found: ``"author numbering"`` or ``"alignment"``.
    method: str
    #: Observed residues whose identity disagrees with the reference at their mapped position.
    mismatches: int
    #: Constant offset such that ``reference_index == residue_number - 1 - shift``, when the
    #: author numbering explains the mapping. ``None`` when it does not.
    shift: int | None

    def __len__(self) -> int:
        return int(self.positions.shape[0])


@dataclass(frozen=True, slots=True)
class ChainInsertion:
    """What was inserted into one chain."""

    chain_id: str
    observed: int
    reference: int
    inserted: int
    leading: int
    trailing: int
    internal_gaps: int
    method: str
    mismatches: int
    #: Gaps that were NOT filled because no chain of that length could bridge their anchors,
    #: as ``(first_residue_number, last_residue_number, separation, violated_bound)``.
    impossible_gaps: tuple[tuple[int, int, float, float], ...] = ()

    def __str__(self) -> str:
        if not self.inserted:
            return f"chain {self.chain_id}: nothing missing ({self.observed} residues)"
        parts = []
        if self.leading:
            parts.append(f"{self.leading} at the N terminus")
        if self.internal_gaps:
            parts.append(f"{self.internal_gaps} internal gap(s)")
        if self.trailing:
            parts.append(f"{self.trailing} at the C terminus")
        detail = f" ({', '.join(parts)})" if parts else ""
        mismatch = (
            f", {self.mismatches} mismatch(es) against the reference" if self.mismatches else ""
        )
        skipped = (
            f"; {len(self.impossible_gaps)} gap(s) left empty as unbridgeable"
            if self.impossible_gaps
            else ""
        )
        return (
            f"chain {self.chain_id}: {self.observed} observed of {self.reference} in the "
            f"reference, {self.inserted} inserted{detail} by {self.method}{mismatch}{skipped}"
        )


@dataclass(slots=True)
class InsertionReport:
    """Outcome of filling in a structure's unmodelled residues."""

    chains: list[ChainInsertion] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    @property
    def n_inserted(self) -> int:
        """Total residues inserted across every chain."""
        return sum(c.inserted for c in self.chains)

    @property
    def impossible_gaps(self) -> list[tuple[str, tuple[int, int, float, float]]]:
        """Gaps left empty because no chain of that length could bridge them."""
        return [(c.chain_id, gap) for c in self.chains for gap in c.impossible_gaps]

    def summary(self) -> str:
        """Multi-line human-readable summary."""
        lines = [
            f"{self.n_inserted} unmodelled residue(s) inserted across "
            f"{sum(1 for c in self.chains if c.inserted)} chain(s)"
        ]
        lines += [f"  {c}" for c in self.chains if c.inserted or c.mismatches]
        for chain_id, (first, last, separation, bound) in self.impossible_gaps:
            limit = "at most" if separation > bound else "at least"
            lines.append(
                f"  chain {chain_id} residues {first}-{last}: NOT inserted -- the flanking "
                f"residues are {separation:.1f} A apart and this many residues span {limit} "
                f"{bound:.1f} A, so no conformation exists"
            )
        lines += [f"  note: {n}" for n in self.notes]
        return "\n".join(lines)


def _numbering_mapping(
    observed: str, residue_numbers: np.ndarray, reference: str
) -> SequenceMapping | None:
    """Try to explain the mapping as ``reference_index = residue_number - 1 - shift``.

    The common case by a wide margin: author numbering usually *is* the position in the
    deposited sequence, sometimes offset by a constant when a tag was cleaved. When it works it
    gives an exact answer with no alignment ambiguity at all.

    The shift is not searched exhaustively. Only a shift that lands the first observed residue
    on a matching reference residue can possibly work, so the candidates are read straight off
    the positions where that residue occurs -- a few dozen, against the ten thousand a blind
    scan would test. Each candidate is then rejected on a handful of sampled residues before
    anything compares the whole chain.
    """
    numbers = np.asarray(residue_numbers, dtype=np.int64)
    if numbers.size == 0 or np.any(np.diff(numbers) <= 0):
        # Non-increasing author numbering cannot be an index into anything.
        return None
    reference_array = np.frombuffer(reference.encode("ascii", "replace"), dtype="S1")
    observed_array = np.frombuffer(observed.encode("ascii", "replace"), dtype="S1")

    # Preserve author numbering when it already explains the sequence. Searching sorted shifts
    # first would pick a later copy of a repeated sequence and insert residues at the wrong end.
    positions = numbers - 1
    if (
        positions[0] >= 0
        and positions[-1] < len(reference)
        and np.array_equal(reference_array[positions], observed_array)
    ):
        return SequenceMapping(
            positions=positions, method="author numbering", mismatches=0, shift=0
        )

    lowest, highest = int(numbers[0]), int(numbers[-1])
    low_shift = max(highest - len(reference), -_MAX_NUMBERING_SHIFT)
    high_shift = min(lowest - 1, _MAX_NUMBERING_SHIFT)
    if high_shift < low_shift:
        return None

    occurrences = np.flatnonzero(reference_array == observed_array[0])
    candidates = np.unique(lowest - 1 - occurrences)
    candidates = candidates[(candidates >= low_shift) & (candidates <= high_shift)]

    probe = np.unique(np.linspace(0, numbers.size - 1, num=min(8, numbers.size)).astype(np.int64))
    for shift in candidates:
        positions = numbers - 1 - int(shift)
        if positions[0] < 0 or positions[-1] >= len(reference):
            continue
        if not np.array_equal(reference_array[positions[probe]], observed_array[probe]):
            continue
        if np.array_equal(reference_array[positions], observed_array):
            return SequenceMapping(
                positions=positions.astype(np.int64),
                method="author numbering",
                mismatches=0,
                shift=int(shift),
            )
    return None


def _alignment_mapping(
    observed: str, residue_numbers: np.ndarray, reference: str
) -> SequenceMapping:
    """Best embedding of the observed sequence into the reference, allowing mismatches.

    Dynamic programming over ``(observed residue, reference position)``: every observed residue
    must be placed and positions must strictly increase. Three things are scored, in strict
    priority order -- a lower one can only ever decide between embeddings the higher ones cannot
    tell apart:

    1. **Mismatches.** One per observed residue whose identity disagrees with the reference.
    2. **Spacing against the author numbering.** For each pair of consecutive observed residues,
       whether the gap between their reference positions is the gap between their residue
       numbers, and by how much it is out when it is not. Residues numbered 41 and 42 want to
       be adjacent in the reference; residues numbered 41 and 52 want ten positions between
       them.
    3. **Where the first residue sits**, against where the numbering would put it.

    The second is the one that matters, and its absence was a defect rather than a
    simplification. Skipping reference positions used to be free everywhere, with a single
    global offset as the only tie-break -- so the observed chain was matched as a *subsequence*,
    and any residue could slide to an earlier or later copy of its own letter at no cost. Measured
    on a 310-residue fragment of dnmt3a numbered 300-620 with one point mutation: 15 residues
    mapped to the wrong position and 13 "gaps" were opened between residues 3.8 A apart, 12 of
    them fictitious. A chain is contiguous unless something says otherwise, and here the
    something is its own numbering.

    Spacing is relative, never absolute, which is what makes it robust to the ways author
    numbering really departs from reference position: a constant offset costs nothing at all,
    an insertion code (349, 349A, 350) costs nothing because a repeated number is read as "the
    next residue", and a jump the reference does not share -- 1-200 then 301-400 with nothing
    missing -- costs one disagreement at the jump instead of dragging every later residue with it.

    Costs are integers, so ties are exact and resolve to the earliest position. Vectorised over
    the reference: the Python loop runs once per observed residue.
    """
    n, m = len(observed), len(reference)
    if n == 0 or n > m:
        raise InvalidRegionError(
            f"Cannot map {n} observed residues into a reference of {m}: the reference must be "
            f"at least as long as what was modelled."
        )
    reference_array = np.frombuffer(reference.encode("ascii", "replace"), dtype="S1")
    observed_array = np.frombuffer(observed.encode("ascii", "replace"), dtype="S1")
    numbers = np.asarray(residue_numbers, dtype=np.int64)
    index = np.arange(m, dtype=np.int64)

    # Integer weights, so ties are exact. One unit is one reference position of first-residue
    # disagreement. A pair spaced other than its numbering says costs ``gap_open`` for
    # disagreeing at all plus ``spacing_unit`` per position it is out by: the fixed part is what
    # makes one six-residue gap cheaper than three gaps adding up to six, and two units per
    # position is what stops the first residue moving alone to where the numbering points, since
    # that can never pay for the break it opens behind it. A mismatch costs more than every
    # lower-priority term can sum to.
    spacing_unit, gap_open = 2, 1
    mismatch_cost = (n - 1) * (spacing_unit * m + gap_open) + m + 1
    unreachable = np.int64(2**62)
    if (n + 1) * mismatch_cost >= int(unreachable):  # pragma: no cover - needs n * n * m > 2e18
        raise InvalidRegionError(
            f"A chain of {n} residues against a reference of {m} is too large to align."
        )

    hint = int(numbers[0]) - 1 - _numbering_shift_guess(numbers, n, m)
    best = np.where(reference_array == observed_array[0], 0, mismatch_cost).astype(np.int64)
    best += np.minimum(np.abs(index - hint), m)
    choice = np.full((n, m), -1, dtype=np.int32)

    for i in range(1, n):
        # What the numbering says separates this residue from the last one. A repeated or
        # decreasing number is an insertion code or a restart: read it as "the next residue".
        wanted = int(numbers[i] - numbers[i - 1])
        wanted = min(max(wanted, 1), m)

        # Exactly as far apart as the numbering says: free.
        current = np.full(m, unreachable, dtype=np.int64)
        source = np.full(m, -1, dtype=np.int64)
        current[wanted:] = best[: m - wanted]
        source[wanted:] = index[: m - wanted]

        # Further apart than the numbering says: the cost grows with the excess.
        # best[j] + unit * (k - wanted - j) = (best[j] - unit * j) + unit * (k - wanted).
        if wanted + 1 < m:
            far_key = best - spacing_unit * index
            far_min = np.minimum.accumulate(far_key)
            far_arg = _running_argmin(far_key)
            far = far_min[: m - wanted - 1] + spacing_unit * (index[wanted + 1 :] - wanted)
            far += gap_open
            better = far < current[wanted + 1 :]
            current[wanted + 1 :] = np.where(better, far, current[wanted + 1 :])
            source[wanted + 1 :] = np.where(better, far_arg[: m - wanted - 1], source[wanted + 1 :])

        if wanted > 1:
            # Closer than the numbering says: the cost grows with the shortfall.
            # best[j] + unit * (wanted - k + j) = (best[j] + unit * j) + unit * (wanted - k),
            # minimised over the ``wanted - 1`` positions immediately before ``k``.
            near_key = best + spacing_unit * index
            near_min, near_arg = _trailing_window_min(near_key, wanted - 1)
            near = near_min[:-1] + spacing_unit * (wanted - index[1:]) + gap_open
            better = near < current[1:]
            current[1:] = np.where(better, near, current[1:])
            source[1:] = np.where(better, near_arg[:-1], source[1:])

        current = np.minimum(current, unreachable)
        current += np.where(reference_array == observed_array[i], 0, mismatch_cost)
        choice[i] = source
        best = np.minimum(current, unreachable)

    end = int(np.argmin(best))
    positions = np.empty(n, dtype=np.int64)
    for i in range(n - 1, -1, -1):
        positions[i] = end
        end = int(choice[i, end])
    mismatches = int(np.sum(reference_array[positions] != observed_array))
    return SequenceMapping(
        positions=positions, method="alignment", mismatches=mismatches, shift=None
    )


def _running_argmin(values: np.ndarray) -> np.ndarray:
    """Index of the minimum of ``values[:k + 1]`` for each ``k``. The argmin of a prefix min.

    The EARLIEST index on a tie. Works for integer and floating arrays alike: the comparison is
    against the previous prefix minimum, and position 0 always starts one.
    """
    indices = np.arange(values.shape[0])
    improved = np.ones(values.shape[0], dtype=bool)
    improved[1:] = values[1:] < np.minimum.accumulate(values)[:-1]
    result: np.ndarray = np.maximum.accumulate(np.where(improved, indices, -1))
    return result


def _trailing_window_min(values: np.ndarray, width: int) -> tuple[np.ndarray, np.ndarray]:
    """Minimum and argmin of ``values[max(0, k - width + 1) : k + 1]`` for every ``k``.

    The earliest index on a tie. O(n) whatever the width (the van Herk / Gil-Werman
    decomposition): the array is cut into blocks of ``width``, a running minimum is taken forward
    and backward inside each block, and any window is then the union of a block suffix and a
    block prefix. A window-sized Python loop here would make one alignment row cost the gap it
    is bridging, and unresolved gaps run to thousands of residues.
    """
    n = values.shape[0]
    width = max(1, min(int(width), n))
    n_blocks = -(-n // width)
    top = np.iinfo(values.dtype).max if values.dtype.kind in "iu" else np.inf
    padded = np.full(n_blocks * width, top, dtype=values.dtype)
    padded[:n] = values
    blocks = padded.reshape(n_blocks, width)
    column = np.arange(width)
    offsets = (np.arange(n_blocks) * width)[:, None]

    forward = np.minimum.accumulate(blocks, axis=1)
    first = np.ones(blocks.shape, dtype=bool)
    first[:, 1:] = blocks[:, 1:] < forward[:, :-1]
    forward_arg = np.maximum.accumulate(np.where(first, column, -1), axis=1) + offsets

    # Backward: the minimum of each block's suffix, and its EARLIEST position, so a value
    # equal to the running one has to replace it -- hence <= where the forward pass has <.
    reverse = blocks[:, ::-1]
    backward_reversed = np.minimum.accumulate(reverse, axis=1)
    newer = np.ones(blocks.shape, dtype=bool)
    newer[:, 1:] = reverse[:, 1:] <= backward_reversed[:, :-1]
    backward_arg = (
        width - 1 - np.maximum.accumulate(np.where(newer, column, -1), axis=1)[:, ::-1]
    ) + offsets
    backward = backward_reversed[:, ::-1]

    forward_flat, forward_arg_flat = forward.reshape(-1)[:n], forward_arg.reshape(-1)[:n]
    backward_flat, backward_arg_flat = backward.reshape(-1), backward_arg.reshape(-1)

    ends = np.arange(n)
    starts = np.maximum(ends - width + 1, 0)
    # A window that begins on a block boundary is that block's prefix alone; otherwise it is the
    # suffix of the block it starts in joined to the prefix of the block it ends in.
    use_suffix = (starts % width != 0) & (backward_flat[starts] <= forward_flat)
    minimum: np.ndarray = np.where(use_suffix, backward_flat[starts], forward_flat)
    argmin: np.ndarray = np.where(use_suffix, backward_arg_flat[starts], forward_arg_flat)
    return minimum, argmin


def _numbering_shift_guess(numbers: np.ndarray, n: int, m: int) -> int:
    """Guess the constant offset between author numbering and reference position.

    ``reference_index = residue_number - 1 - shift``. The guess is that there is no offset --
    the numbering IS the position in the reference, which is the common case by a wide margin --
    moved only as far as it must be for the chain to fit inside the reference at all.

    It used to return the LARGEST feasible shift instead, which pins the first observed residue
    to reference position 0. For any chain not numbered from 1 that is wrong by the whole of its
    first residue number, and it was the hint every residue was pulled toward.

    Only the lowest-priority tie-break in :func:`_alignment_mapping`, so being approximately
    right is the whole requirement.
    """
    if numbers.size == 0:
        return 0
    lowest_feasible = int(numbers[-1]) - m
    highest_feasible = int(numbers[0]) - 1
    if lowest_feasible > highest_feasible:
        # The numbering spans more than the reference holds, so no single offset fits. Anchor
        # on the first residue; the spacing terms sort out the rest.
        return highest_feasible
    return min(max(0, lowest_feasible), highest_feasible)


def map_to_reference(
    observed: str, residue_numbers: Sequence[int] | np.ndarray, reference: str
) -> SequenceMapping:
    """Map a chain's observed residues onto its reference sequence.

    Tries the author numbering first, because when it works it is exact and free, and falls back
    to alignment when it does not.
    """
    numbers = np.asarray(residue_numbers, dtype=np.int64)
    exact = _numbering_mapping(observed, numbers, reference)
    if exact is not None:
        return exact
    return _alignment_mapping(observed, numbers, reference)


# ----------------------------------------------------------------------------------
# Building the filled-in structure
# ----------------------------------------------------------------------------------


@dataclass(slots=True)
class _ChainPlan:
    """Per-chain bookkeeping between deciding what to insert and building the arrays."""

    chain: Chain
    reference: str
    mapping: SequenceMapping
    #: Reference positions to insert, sorted.
    positions: list[int]
    #: Author residue numbers for the inserted residues, parallel to ``positions``.
    numbers: list[int]
    renumbered: bool
    impossible: list[tuple[int, int, float, float]]


def _gaps(mapping: SequenceMapping, reference_length: int) -> list[tuple[int, int, int, int]]:
    """Find runs of unmodelled reference positions, as ``(before, after, start, stop)``.

    ``before`` and ``after`` are observed residue indices flanking the run (``-1`` and ``n`` at
    the termini), and ``[start, stop)`` are reference positions.
    """
    positions = mapping.positions
    runs: list[tuple[int, int, int, int]] = []
    if positions[0] > 0:
        runs.append((-1, 0, 0, int(positions[0])))
    for k in range(len(positions) - 1):
        lo, hi = int(positions[k]), int(positions[k + 1])
        if hi > lo + 1:
            runs.append((k, k + 1, lo + 1, hi))
    if positions[-1] < reference_length - 1:
        runs.append((len(positions) - 1, len(positions), int(positions[-1]) + 1, reference_length))
    return runs


def _plan_chain(
    structure: Structure, chain: Chain, reference: str, report: InsertionReport
) -> _ChainPlan | None:
    """Decide what to insert into one chain, or return None to leave it alone."""
    observed = chain.sequence
    numbers = structure.residue_number[chain.span.slice]
    if not observed:
        return None
    if len(observed) > len(reference):
        report.notes.append(
            f"chain {chain.chain_id}: the reference is {len(reference)} residues but "
            f"{len(observed)} are modelled, so it is not this chain's sequence; left as-is."
        )
        return None

    mapping = map_to_reference(observed, numbers, reference)
    if mapping.mismatches > MAX_REFERENCE_MISMATCH_FRACTION * len(observed):
        report.notes.append(
            f"chain {chain.chain_id}: {mapping.mismatches} of {len(observed)} modelled residues "
            f"disagree with the reference, which is more than "
            f"{MAX_REFERENCE_MISMATCH_FRACTION:.0%}; the reference is a different sequence, so "
            f"the chain was left as-is."
        )
        return None

    ca = structure.ca_xyz[chain.span.slice]
    positions: list[int] = []
    impossible: list[tuple[int, int, float, float]] = []
    n_reference = len(reference)

    for before, after, start, stop in _gaps(mapping, n_reference):
        length = stop - start
        if before >= 0 and after < len(observed):
            # An internal gap has two fixed anchors, so it is bridgeable or it is not, and that
            # is decided by geometry alone. Saying so here beats inserting residues that no
            # conformation can place and calling it a build failure later.
            separation = float(np.linalg.norm(ca[after] - ca[before]))
            floor, ceiling = _bridgeable_range(
                structure, chain.span.start + before, chain.span.start + after, length
            )
            if separation > ceiling or separation < floor:
                impossible.append(
                    (
                        int(numbers[before]),
                        int(numbers[after]),
                        separation,
                        ceiling if separation > ceiling else floor,
                    )
                )
                continue
        positions.extend(range(start, stop))

    if not positions:
        return _empty_plan(chain, reference, mapping, impossible)

    numbers_for_inserted, renumbered = _number_inserted(mapping, numbers, positions, n_reference)
    return _ChainPlan(
        chain=chain,
        reference=reference,
        mapping=mapping,
        positions=positions,
        numbers=numbers_for_inserted,
        renumbered=renumbered,
        impossible=impossible,
    )


def _bridgeable_range(
    structure: Structure, before: int, after: int, length: int
) -> tuple[float, float]:
    """Least and greatest separation of two residues that ``length`` missing ones can bridge.

    In general that is what the walk can build -- :func:`~dodo.engines.walk.min_reach` to
    :func:`~dodo.engines.walk.max_reach` of ``length + 1`` bonds -- because the walk is what
    will build it.

    A SINGLE missing residue between two residues that have their backbone atoms is not built
    by the walk at all: it is placed from its two neighbours
    (:mod:`dodo.construct.seams`), so the walk's limits are not its limits. The difference is
    the angle at the missing residue, which the walk generates between 91 and 161 degrees and
    real backbones show between 75 and 179. MEASURED by removing each residue of dnmt3a's
    folded domain in turn (residues 640-899): 40 of the 260 one-residue gaps are narrower than
    the walk's 5.43 A -- a helix puts residues ``i`` and ``i + 2`` about 5.4 A apart -- and
    were refused as unbridgeable, where the residue that had been removed bridged them.

    Parameters
    ----------
    structure
        The structure, before anything is inserted.
    before, after
        Residue indices of the observed residues either side of the gap.
    length
        How many residues are missing between them.
    """
    bonds = length + 1
    if (
        length == 1
        and _has_atoms(structure, before, ("CA", "C", "O"))
        and _has_atoms(structure, after, ("N", "CA"))
    ):
        low, high = (
            2.0 * CA_CA_BOND_LENGTH * float(np.sin(np.radians(angle) / 2.0))
            for angle in (BACKBONE_ANGLE_OBSERVED_MIN, BACKBONE_ANGLE_OBSERVED_MAX)
        )
        return low, high
    return min_reach(bonds), max_reach(bonds)


def _has_atoms(structure: Structure, residue: int, names: Sequence[str]) -> bool:
    """Whether one residue has every one of the named atoms."""
    atoms = structure.atom_slice_for_residues(residue, residue + 1)
    present = {str(name) for name in structure.atom_name[atoms]}
    return present.issuperset(names)


def _empty_plan(
    chain: Chain,
    reference: str,
    mapping: SequenceMapping,
    impossible: list[tuple[int, int, float, float]],
) -> _ChainPlan:
    return _ChainPlan(
        chain=chain,
        reference=reference,
        mapping=mapping,
        positions=[],
        numbers=[],
        renumbered=False,
        impossible=impossible,
    )


def _number_inserted(
    mapping: SequenceMapping,
    observed_numbers: np.ndarray,
    positions: Sequence[int],
    reference_length: int,
) -> tuple[list[int], bool]:
    """Choose author residue numbers for the inserted residues.

    Two residues of one chain must not share a ``(number, insertion code)`` pair -- readers group
    residues on exactly that, so a collision silently merges two residues into one. When the
    author numbering has room for the missing residues, which is the usual case because a gap in
    the numbering is *how* an unmodelled stretch is recorded, they take the numbers the file left
    free. When it does not, the whole chain is renumbered from the reference and the report says
    so, rather than producing a file whose numbering quietly disagrees with itself.
    """
    if mapping.shift is not None:
        # The numbering IS the reference position, so there is by construction room for
        # everything and the inserted residues take the numbers the gaps left free.
        return [p + 1 + mapping.shift for p in positions], False

    taken = {int(n) for n in observed_numbers}
    by_position = {int(p): int(o) for o, p in enumerate(mapping.positions)}
    first_position = int(mapping.positions[0])
    first_number = int(observed_numbers[0])
    numbers: list[int] = []
    fits = True
    for position in positions:
        # Walk back to the nearest observed residue and count forward from its number. Before
        # the first observed residue there is nothing to count forward from, so count BACK from
        # it instead -- counting forward from it would number the leading tail in reverse.
        anchor = position - 1
        while anchor >= 0 and anchor not in by_position:
            anchor -= 1
        if anchor >= 0:
            candidate = int(observed_numbers[by_position[anchor]]) + (position - anchor)
        else:
            candidate = first_number - (first_position - position)
        if candidate in taken:
            fits = False
            break
        taken.add(candidate)
        numbers.append(candidate)

    if fits:
        return numbers, False
    return [p + 1 for p in positions], True


def _placeholder_coordinates(
    structure: Structure, chain: Chain, mapping: SequenceMapping, positions: Sequence[int]
) -> np.ndarray:
    """Provisional alpha carbons for the inserted residues.

    Fiction, and treated as such everywhere downstream: an internal run is spread evenly along
    the straight line between its anchors, and a terminal run walks outward from the last
    observed residue at the CA-CA bond length. It exists so the arrays are well-formed and the
    rebuilt region has somewhere to start; nothing reads it as data, and a region that fails to
    build has these residues removed from the output rather than written.

    One ``searchsorted`` finds every inserted residue's flanking observed residues at once. It
    used to walk back and forward one reference position at a time per inserted residue, which
    is quadratic in the length of a run: MEASURED at 2.26 s for one 16,000-residue tail against
    0.9 ms here, with bit-identical coordinates.
    """
    ca = structure.ca_xyz[chain.span.slice]
    observed = np.asarray(mapping.positions, dtype=np.int64)
    inserted = np.asarray(positions, dtype=np.int64)
    coordinates = np.empty((inserted.size, 3), dtype=np.float64)
    if observed.size == 0:  # pragma: no cover - a chain with no observed residue has no atoms
        coordinates[:] = 0.0
        return coordinates
    # How many observed residues precede each inserted one. Zero is a leading tail, all of
    # them a trailing one, anything between an internal gap.
    before = np.searchsorted(observed, inserted)

    internal = (before > 0) & (before < observed.size)
    left, right = before[internal] - 1, before[internal]
    fraction = (inserted[internal] - observed[left]) / (observed[right] - observed[left])
    coordinates[internal] = ca[left] + fraction[:, None] * (ca[right] - ca[left])

    leading = before == 0
    if leading.any():
        # Walk outward from the first observed residue, away from the chain.
        step = _unit(ca[0] - ca[min(1, len(ca) - 1)]) * CA_CA_BOND_LENGTH
        coordinates[leading] = ca[0] + step[None, :] * (observed[0] - inserted[leading])[:, None]
    trailing = before == observed.size
    if trailing.any():
        last = observed.size - 1
        step = _unit(ca[last] - ca[max(last - 1, 0)]) * CA_CA_BOND_LENGTH
        coordinates[trailing] = (
            ca[last] + step[None, :] * (inserted[trailing] - observed[last])[:, None]
        )
    return coordinates


def _unit(vector: np.ndarray) -> np.ndarray:
    norm = float(np.linalg.norm(vector))
    if norm < 1e-9:
        return np.array([1.0, 0.0, 0.0])
    return vector / norm


def insert_unmodelled_residues(
    structure: Structure,
    sequences: Mapping[str, str] | None = None,
    *,
    use_full_sequence: bool = True,
    on_chain_done: Callable[[int], None] | None = None,
) -> tuple[Structure, InsertionReport]:
    """Insert the residues a reference sequence says are missing from ``structure``.

    ``structure`` must already have regions assigned -- see the module docstring for why the
    order matters. The returned structure has the same regions, with the inserted residues
    spliced into them, and :attr:`Structure.inserted` marking every residue that was added.

    Parameters
    ----------
    structure
        A structure with regions assigned. Not modified.
    sequences
        Chain id to reference sequence. Chains absent from the mapping fall back to
        ``Chain.full_sequence`` when ``use_full_sequence`` is set, and are otherwise untouched.
    use_full_sequence
        Fall back to the deposited sequence parsed from ``SEQRES`` or mmCIF ``_entity_poly``.
    on_chain_done
        Called with ``1`` after each chain is planned, for a caller showing progress. The
        alignment fallback is the expensive path and it runs per chain, so on an assembly this
        is the difference between a moving count and a frozen one.

    Returns
    -------
    tuple
        The new structure and a report of what was inserted, per chain.
    """
    sequences = dict(sequences or {})
    report = InsertionReport()

    plans: list[_ChainPlan | None] = []
    for chain in structure.chains:
        reference = sequences.get(chain.chain_id)
        if reference is None and use_full_sequence:
            reference = chain.full_sequence
        if not reference:
            plans.append(None)
            if on_chain_done is not None:
                on_chain_done(1)
            continue
        if not chain.domains:
            raise InvalidRegionError(
                f"Chain {chain.chain_id!r} has no assigned regions. Regions must be identified "
                f"on the OBSERVED geometry before unmodelled residues are inserted, so that "
                f"placeholder coordinates cannot influence which residues are called folded."
            )
        plans.append(_plan_chain(structure, chain, reference, report))
        if on_chain_done is not None:
            on_chain_done(1)

    for chain, plan in zip(structure.chains, plans, strict=True):
        if plan is None:
            continue
        report.chains.append(
            ChainInsertion(
                chain_id=chain.chain_id,
                observed=len(chain.span),
                reference=len(plan.reference),
                inserted=len(plan.positions),
                leading=sum(1 for p in plan.positions if p < int(plan.mapping.positions[0])),
                trailing=sum(1 for p in plan.positions if p > int(plan.mapping.positions[-1])),
                # Filled gaps only. An unbridgeable gap is reported on its own, under
                # impossible_gaps, and counting it here as well made "10 inserted (2 internal
                # gap(s))" describe a chain with one gap filled and one left empty.
                internal_gaps=sum(
                    1
                    for before, after, _, _ in _gaps(plan.mapping, len(plan.reference))
                    if before >= 0 and after < len(plan.mapping)
                )
                - len(plan.impossible),
                method=plan.mapping.method,
                mismatches=plan.mapping.mismatches,
                impossible_gaps=tuple(plan.impossible),
            )
        )
        if plan.renumbered:
            report.notes.append(
                f"chain {chain.chain_id}: the author numbering had no room for the missing "
                f"residues, so the whole chain was renumbered 1..{len(plan.reference)} from the "
                f"reference. Residue numbers in the output will not match the input for this "
                f"chain."
            )

    if not any(plan is not None and plan.positions for plan in plans):
        report.notes.append("no unmodelled residues to insert")
        return structure.copy(), report

    return _build_filled_structure(structure, plans), report


def _build_filled_structure(structure: Structure, plans: Sequence[_ChainPlan | None]) -> Structure:
    """Assemble the new arrays, then splice the regions onto them."""
    # A per-new-residue source: an index into the old residue arrays, or -1 for an insertion.
    residue_source: list[np.ndarray] = []
    inserted_flags: list[np.ndarray] = []
    new_numbers: list[np.ndarray] = []
    new_names: list[np.ndarray] = []
    placeholder_xyz: list[np.ndarray] = []
    # old residue index -> new residue index, for remapping every span.
    remap = np.full(structure.n_residues, -1, dtype=np.int64)
    cursor = 0

    for chain, plan in zip(structure.chains, plans, strict=True):
        old_indices = np.arange(chain.span.start, chain.span.stop)
        if plan is None or not plan.positions:
            residue_source.append(old_indices)
            inserted_flags.append(np.zeros(old_indices.size, dtype=bool))
            new_numbers.append(structure.residue_number[chain.span.slice])
            new_names.append(structure.residue_name[chain.span.slice])
            remap[old_indices] = np.arange(cursor, cursor + old_indices.size)
            cursor += old_indices.size
            continue

        order = np.argsort(
            np.concatenate([plan.mapping.positions, np.asarray(plan.positions, dtype=np.int64)]),
            kind="stable",
        )
        source = np.concatenate([old_indices, np.full(len(plan.positions), -1, dtype=np.int64)])[
            order
        ]
        flags = np.concatenate(
            [np.zeros(old_indices.size, dtype=bool), np.ones(len(plan.positions), dtype=bool)]
        )[order]
        numbers = np.concatenate(
            [
                structure.residue_number[chain.span.slice],
                np.asarray(plan.numbers, dtype=np.int64),
            ]
        )[order]
        if plan.renumbered:
            all_positions = np.concatenate(
                [plan.mapping.positions, np.asarray(plan.positions, dtype=np.int64)]
            )[order]
            numbers = all_positions + 1
        names = np.concatenate(
            [
                structure.residue_name[chain.span.slice],
                np.asarray(
                    [_ONE_TO_THREE.get(plan.reference[p], "UNK") for p in plan.positions],
                    dtype="<U3",
                ),
            ]
        )[order]

        residue_source.append(source)
        inserted_flags.append(flags)
        new_numbers.append(numbers)
        new_names.append(names)
        placeholder_xyz.append(
            _placeholder_coordinates(structure, chain, plan.mapping, plan.positions)
        )
        observed_new = cursor + np.flatnonzero(~flags)
        remap[old_indices] = observed_new
        cursor += source.size

    source = np.concatenate(residue_source)
    inserted = np.concatenate(inserted_flags)
    n_residues = source.size

    old_counts = np.diff(structure.residue_atom_offsets)
    counts = np.where(inserted, 1, old_counts[np.maximum(source, 0)])
    offsets = np.empty(n_residues + 1, dtype=np.int64)
    offsets[0] = 0
    np.cumsum(counts, out=offsets[1:])
    n_atoms = int(offsets[-1])

    atom_source = np.full(n_atoms, -1, dtype=np.int64)
    kept = np.flatnonzero(~inserted)
    if kept.size:
        starts_new = offsets[kept]
        starts_old = structure.residue_atom_offsets[source[kept]]
        lengths = counts[kept]
        # One flat gather: for every kept atom, its index in the old array.
        atom_source[_ranges(starts_new, lengths)] = _ranges(starts_old, lengths)

    xyz = np.empty((n_atoms, 3), dtype=np.float64)
    atom_name = np.empty(n_atoms, dtype=structure.atom_name.dtype)
    element = np.empty(n_atoms, dtype=structure.element.dtype)
    real = atom_source >= 0
    xyz[real] = structure.xyz[atom_source[real]]
    atom_name[real] = structure.atom_name[atom_source[real]]
    element[real] = structure.element[atom_source[real]]
    xyz[~real] = np.concatenate(placeholder_xyz) if placeholder_xyz else np.zeros((0, 3))
    atom_name[~real] = "CA"
    element[~real] = "C"

    filled = Structure(
        xyz=xyz,
        atom_name=atom_name,
        element=element,
        residue_index=np.repeat(np.arange(n_residues), counts),
        residue_name=np.concatenate(new_names).astype(structure.residue_name.dtype),
        residue_number=np.concatenate(new_numbers),
        insertion_code=np.where(
            inserted, "", structure.insertion_code[np.maximum(source, 0)]
        ).astype(structure.insertion_code.dtype),
        b_factor=np.where(inserted, 0.0, structure.b_factor[np.maximum(source, 0)]),
        # Occupancy zero is the crystallographic convention for a position that was not
        # observed, and it is the one field a viewer will show without being asked.
        occupancy=np.where(inserted, 0.0, structure.occupancy[np.maximum(source, 0)]),
        chain_index=np.repeat(
            np.arange(len(structure.chains)), [len(part) for part in residue_source]
        ),
        residue_atom_offsets=offsets,
        inserted=inserted,
        source=structure.source,
        experimental_method=structure.experimental_method,
        notes=list(structure.notes),
    )

    _splice_regions(structure, filled, plans, remap)
    filled.validate()
    for chain in filled.chains:
        chain.validate_domains()
    return filled


def _ranges(starts: np.ndarray, lengths: np.ndarray) -> np.ndarray:
    """Concatenate ``range(s, s + n)`` for each ``(s, n)``, without a Python loop."""
    total = int(lengths.sum())
    if total == 0:
        return np.zeros(0, dtype=np.int64)
    offsets = np.zeros(total, dtype=np.int64)
    boundaries = np.cumsum(lengths)[:-1]
    offsets[boundaries] = 1
    group = np.cumsum(offsets)
    within = np.arange(total) - np.repeat(np.concatenate([[0], boundaries]), lengths)
    flat: np.ndarray = starts[group] + within
    return flat


def _splice_regions(
    original: Structure,
    filled: Structure,
    plans: Sequence[_ChainPlan | None],
    remap: np.ndarray,
) -> None:
    """Carry the region assignment across, absorbing each inserted run into the right region."""
    for chain_index, (chain, plan) in enumerate(zip(original.chains, plans, strict=True)):
        span_start = int(np.flatnonzero(filled.chain_index == chain_index)[0])
        span_stop = int(np.flatnonzero(filled.chain_index == chain_index)[-1]) + 1
        new_chain = Chain(
            structure=filled,
            span=Span(span_start, span_stop),
            chain_id=chain.chain_id,
            uniprot_id=chain.uniprot_id,
            full_sequence=plan.reference if plan is not None else chain.full_sequence,
        )
        filled.chains.append(new_chain)

        ordered = sorted(chain.domains, key=lambda d: d.span.start)
        # Every domain keeps its first and last OBSERVED residue, and swallows whatever was
        # inserted strictly inside it. A folded domain therefore stays one domain when an
        # unresolved loop is filled in -- which is what keeps its two halves from being pulled
        # apart, since a rigid unit is a set of whole domains.
        domains: list[Domain] = []
        for domain in ordered:
            start = int(remap[domain.span.start])
            stop = int(remap[domain.span.stop - 1]) + 1
            loops = [
                Span(int(remap[loop.start]), int(remap[loop.stop - 1]) + 1) for loop in domain.loops
            ]
            if domain.kind is DomainKind.FOLDED:
                # An unresolved stretch strictly inside a folded domain is a loop: fixed
                # geometry on both sides, so its span is dictated rather than predicted. A run
                # touching either boundary is not -- that is a tail, and _absorb_between hands
                # it to the neighbouring disordered region instead.
                for run_start, run_stop in _runs(filled.inserted, start, stop):
                    if run_start > start and run_stop < stop:
                        loops.append(Span(run_start, run_stop))
            domains.append(
                Domain(
                    structure=filled,
                    span=Span(start, stop),
                    kind=domain.kind,
                    # Anchors, not just bounds. A loop is rebuilt between two FIXED residues,
                    # and a Span without them reads as a region with one free end -- which the
                    # builder rejects outright as "not a loop". Merging first, then anchoring,
                    # so a merged pair anchors on the residues that actually flank the union.
                    loops=tuple(
                        Span(loop.start, loop.stop, n_anchor=loop.start - 1, c_anchor=loop.stop)
                        for loop in _merge_spans(loops)
                    ),
                    label=domain.label,
                )
            )

        domains = _absorb_between(filled, new_chain, domains)
        for index, domain in enumerate(domains):
            if domain.kind is not DomainKind.IDR:
                continue
            domains[index] = Domain(
                structure=filled,
                span=Span(
                    domain.span.start,
                    domain.span.stop,
                    n_anchor=domain.span.start - 1 if domain.span.start > span_start else None,
                    c_anchor=domain.span.stop if domain.span.stop < span_stop else None,
                ),
                kind=DomainKind.IDR,
                label=domain.label,
            )
        new_chain.domains = domains


def _runs(mask: np.ndarray, start: int, stop: int) -> list[tuple[int, int]]:
    """Contiguous True runs of ``mask`` within ``[start, stop)``, as absolute indices."""
    window = mask[start:stop]
    if not window.any():
        return []
    padded = np.concatenate([[False], window, [False]])
    edges = np.flatnonzero(padded[1:] != padded[:-1])
    return [(start + int(a), start + int(b)) for a, b in zip(edges[::2], edges[1::2], strict=True)]


def _merge_spans(spans: Sequence[Span]) -> list[Span]:
    """Sort and merge overlapping or abutting spans, so loops stay disjoint and ordered."""
    if not spans:
        return []
    ordered = sorted(spans, key=lambda s: s.start)
    merged = [ordered[0]]
    for span in ordered[1:]:
        last = merged[-1]
        if span.start <= last.stop:
            merged[-1] = Span(last.start, max(last.stop, span.stop))
        else:
            merged.append(span)
    return merged


def _absorb_between(filled: Structure, chain: Chain, domains: list[Domain]) -> list[Domain]:
    """Give every residue between (and around) the domains to a disordered region.

    After the domains have taken their observed residues, whatever is left is inserted geometry
    lying between two regions or past a chain end. It extends an adjacent IDR when there is one,
    and becomes a new IDR when there is not -- which is the case of two folded domains whose
    connecting linker was never modelled at all.
    """
    result: list[Domain] = []
    cursor = chain.span.start

    def new_idr(start: int, stop: int) -> Domain:
        return Domain(structure=filled, span=Span(start, stop), kind=DomainKind.IDR)

    for domain in domains:
        if domain.span.start > cursor:
            if domain.kind is DomainKind.IDR:
                domain = Domain(
                    structure=filled,
                    span=Span(cursor, domain.span.stop),
                    kind=DomainKind.IDR,
                    label=domain.label,
                )
            elif result and result[-1].kind is DomainKind.IDR:
                previous = result[-1]
                result[-1] = Domain(
                    structure=filled,
                    span=Span(previous.span.start, domain.span.start),
                    kind=DomainKind.IDR,
                    label=previous.label,
                )
            else:
                result.append(new_idr(cursor, domain.span.start))
        result.append(domain)
        cursor = domain.span.stop

    if cursor < chain.span.stop:
        if result and result[-1].kind is DomainKind.IDR:
            previous = result[-1]
            result[-1] = Domain(
                structure=filled,
                span=Span(previous.span.start, chain.span.stop),
                kind=DomainKind.IDR,
                label=previous.label,
            )
        else:
            result.append(new_idr(cursor, chain.span.stop))
    return result
