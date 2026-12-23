"""The core structure representation: a struct-of-arrays molecular structure.

Two conventions, stated once and enforced everywhere
----------------------------------------------------
1. **Indices are 0-based positional.** ``residue_index`` counts residues from the start
   of the structure. PDB numbering (``residue_number``) is *data*: it is preserved,
   written back out, and never used to index or key anything. Crossing these two spaces
   was the single largest bug source in the pre-rewrite code -- it made region selection
   silently match nothing on any structure not numbered from 1, which is to say on every
   crystal and EM structure.

2. **Spans are half-open ``[start, stop)``.** Always. Adjacent regions do not share a
   boundary residue. The pre-rewrite code used inclusive bounds in which an IDR's first
   and last residues *were* the terminal residues of the flanking folded domains,
   because those residues serve as geometric anchors -- and then resolved the resulting
   overlap with three different conventions inside a single function. Here, anchors are
   named explicitly (:attr:`Span.n_anchor`, :attr:`Span.c_anchor`) and are not part of
   the span they anchor.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field, replace
from enum import Enum
from itertools import pairwise
from typing import Final

import numpy as np
from scipy.spatial import cKDTree

from .constants import (
    ATOMIC_MASSES,
    CA_CLASH_DISTANCE,
    CLASH_EXCLUDE_WITHIN_RESIDUES,
    THREE_TO_ONE,
)
from .exceptions import EmptyStructureError, GeometryError, InvalidRegionError

__all__ = [
    "IDENTIFIER_WIDTHS",
    "Chain",
    "Domain",
    "DomainKind",
    "Span",
    "Structure",
    "classify_experimental_method",
]

#: Values that appear in an experimental-method field but describe a PREDICTION.
#:
#: ``EXPDTA    THEORETICAL MODEL`` is the long-standing PDB convention for a computed structure,
#: and treating it as a measurement would be exactly backwards: DODO would decline to reposition
#: folded domains whose arrangement is the arbitrary part.
_PREDICTED_METHODS: frozenset[str] = frozenset(
    {"THEORETICAL MODEL", "PREDICTED", "COMPUTATIONAL MODEL", "IN SILICO MODEL"}
)


#: Characters of each per-atom / per-residue identifier a :class:`Structure` stores.
#:
#: These four are fixed-width on purpose: the PDB writer lays each one into a fixed column
#: (atom name 13-16, residue name 18-20, insertion code 27, element 77-78), so a wider value
#: cannot be written without shifting every column after it. A value longer than its width is
#: clipped by :meth:`Structure.from_atom_records` and the clipping is recorded in
#: :attr:`Structure.notes` -- it is never silent.
#:
#: Chain ids are deliberately absent. They are held as Python strings on :class:`Chain`, not in
#: an array, and both writers handle any length (PDB remaps to single characters and says so,
#: mmCIF writes them as they are), so they are never clipped at all.
IDENTIFIER_WIDTHS: Final[dict[str, int]] = {
    "atom_name": 4,
    "element": 2,
    "residue_name": 3,
    "insertion_code": 1,
}


#: The chain-id width that is read without a second pass. Not a limit: a longer id is read at
#: its own width. Four covers every PDB id and the ``label_asym_id`` of all but the largest
#: mmCIF assemblies, so the common case costs one conversion.
_USUAL_CHAIN_ID_WIDTH: Final[int] = 4


def _one_letter(residue_names: np.ndarray) -> str:
    """One-letter sequence for an array of three-letter residue names."""
    return "".join(THREE_TO_ONE.get(str(name), "X") for name in residue_names)


def _probe(values: object, width: int) -> tuple[np.ndarray, np.ndarray | None]:
    """Read strings at ``width + 1`` characters and say which of them are longer than ``width``.

    numpy clips a string that does not fit its dtype without raising or warning, so "did
    anything get clipped" cannot be asked of the stored array. Reading at the natural width
    answers it but costs twice the conversion (measured 2.0 ms against 1.1 ms for 61,511
    names). Reading one character wider costs nothing extra and answers it just as well: a
    value is over-wide exactly when it has a character in the extra position.

    Returns the probe array and a mask of the over-wide entries, or ``None`` for the mask when
    there are none -- which is every call on ordinary input.
    """
    probe = np.ascontiguousarray(values, dtype=f"U{width + 1}")
    if probe.ndim != 1 or probe.shape[0] == 0:
        return probe, None
    # A numpy unicode array is four bytes per character, zero-padded on the right.
    over_wide = probe.view(np.uint32).reshape(probe.shape[0], width + 1)[:, width] != 0
    return probe, (over_wide if over_wide.any() else None)


def _fixed_width(
    values: object, field_name: str, notes: list[str]
) -> tuple[np.ndarray, np.ndarray]:
    """Store identifiers at their field's fixed width, noting any that had to be clipped.

    Returns the stored array and the same values unclipped, for anything that has to be
    decided on what the caller actually passed.
    """
    width = IDENTIFIER_WIDTHS[field_name]
    probe, over_wide = _probe(values, width)
    stored = probe.astype(f"<U{width}")
    if over_wide is None:
        return stored, probe
    full = np.asarray(values, dtype=np.str_)
    clipped = np.unique(full[over_wide])
    label = field_name.replace("_", " ")
    examples = ", ".join(f"{value!s}->{value[:width]!s}" for value in clipped[:5])
    more = f" and {clipped.size - 5} more" if clipped.size > 5 else ""
    notes.append(
        f"{clipped.size} {label}(s) are longer than the {width} character(s) a Structure "
        f"stores for that field and were clipped ({examples}{more}). A clipped label can read "
        f"as a different one, so check what the input calls these."
    )
    return stored, full


def _full_width(values: object, usual_width: int) -> np.ndarray:
    """Read strings at whatever width holds them whole, cheaply when they are short."""
    probe, over_wide = _probe(values, usual_width)
    return probe if over_wide is None else np.asarray(values, dtype=np.str_)


def _rebound(domain: Domain, structure: Structure) -> Domain:
    """Copy ``domain`` onto ``structure``, sharing no mutable state with the original.

    ``dataclasses.replace`` copies field *references*, so the copy used to hold the very same
    ``rebuilt_loops`` set as its source. Every copy of a structure therefore shared one set per
    domain: marking a loop rebuilt in one model of an ensemble marked it in the base structure
    and in every model built afterwards, and through ``rebuild(structure, strategy="preset")``
    in the caller's own structure too.
    """
    return replace(domain, structure=structure, rebuilt_loops=set(domain.rebuilt_loops))


def classify_experimental_method(declared: str | None) -> str | None:
    """Normalise a declared experimental method, or return ``None`` for a prediction.

    One rule for both readers -- ``EXPDTA`` in a PDB and ``_exptl.method`` in an mmCIF -- because
    a difference between them would mean the same structure got repositioned in one format and
    held rigid in the other.

    Returns the uppercased method for a real measurement, and ``None`` both when nothing was
    declared and when what was declared says "this is a model". AlphaFold DB files and
    AlphaFold 3 server output declare nothing at all, which is the common case for a prediction.
    """
    if declared is None:
        return None
    text = " ".join(declared.replace(";", " ").split()).upper().strip()
    if not text or text in {"?", ".", "NULL"}:
        return None
    if any(marker in text for marker in _PREDICTED_METHODS):
        return None
    return text


class DomainKind(str, Enum):
    """What kind of region a :class:`Domain` is.

    Deliberately only two values. The pre-rewrite code had a third,
    "folded-with-loops", which duplicated every code path that handled folded domains.
    A folded domain with rebuildable loops is just a :attr:`FOLDED` domain whose
    :attr:`Domain.loops` is non-empty.
    """

    FOLDED = "folded"
    IDR = "idr"


@dataclass(frozen=True, slots=True)
class Span:
    """A half-open range of residue indices, ``[start, stop)``.

    Attributes
    ----------
    start
        First residue index in the span, 0-based positional, inclusive.
    stop
        One past the last residue index. Exclusive.
    n_anchor
        Residue index of the fixed residue immediately N-terminal to this span, or
        ``None`` if the span starts at a chain terminus. This residue is *not* part of
        the span; it is the geometric anchor a rebuilt region must connect to.
    c_anchor
        Residue index of the fixed residue immediately C-terminal to this span, or
        ``None`` if the span ends at a chain terminus.
    """

    start: int
    stop: int
    n_anchor: int | None = None
    c_anchor: int | None = None

    def __post_init__(self) -> None:
        if self.stop < self.start:
            raise InvalidRegionError(f"Span stop ({self.stop}) precedes start ({self.start}).")
        if self.start < 0:
            raise InvalidRegionError(f"Span start must be non-negative, got {self.start}.")

    def __len__(self) -> int:
        return self.stop - self.start

    def __iter__(self) -> Iterator[int]:
        return iter(range(self.start, self.stop))

    def __contains__(self, residue_index: int) -> bool:
        return self.start <= residue_index < self.stop

    @property
    def slice(self) -> slice:
        """Return this span as a :class:`slice`, for indexing residue-level arrays."""
        return slice(self.start, self.stop)

    @property
    def is_terminal(self) -> bool:
        """True if this span is missing an anchor on either side.

        A terminal span (a tail) is free at one end, so it is built outward toward a
        sampled target rather than closed onto two fixed points.
        """
        return self.n_anchor is None or self.c_anchor is None

    def overlaps(self, other: Span) -> bool:
        """Return True if this span shares any residue with ``other``."""
        return self.start < other.stop and other.start < self.stop


@dataclass(slots=True)
class Domain:
    """A view onto a contiguous region of a :class:`Structure`.

    A ``Domain`` owns no coordinates. Its :attr:`xyz` is a zero-copy view into the
    parent structure's array, so it is always current by construction.
    """

    structure: Structure
    span: Span
    kind: DomainKind
    #: Rebuildable loops inside a folded domain, as spans of residue indices. Always
    #: empty for an IDR (an IDR is rebuilt in its entirety, so a "loop" within it is
    #: not a distinct concept).
    loops: tuple[Span, ...] = ()
    #: Whether DODO **generated** this domain's coordinates. Set only for an IDR whose build
    #: succeeded. Never set for a folded domain, which is translated and rotated but never
    #: regenerated, and never set for a region whose build failed.
    #:
    #: This is the provenance question, and it is NOT the same as :attr:`placed`. Conflating
    #: them made the validators attribute AlphaFold's own broken geometry to DODO -- see
    #: :meth:`generated_spans`.
    rebuilt: bool = False
    #: Whether this domain's coordinates are **final**, so it must be avoided as an obstacle.
    #:
    #: Deliberately a different question from :attr:`rebuilt`, and all three combinations are
    #: real:
    #:
    #: * a folded domain is placed once repositioned, and never generated;
    #: * an IDR that built successfully is both placed and generated;
    #: * an IDR whose build FAILED is placed but not generated -- it keeps its input
    #:   coordinates, and nothing will move them again.
    #:
    #: That last case is why this field exists. While ``rebuilt`` served both purposes, a failed
    #: region was excluded from the obstacle set for the rest of the run, so a later region
    #: could be built straight through it.
    placed: bool = False
    #: Indices into :attr:`loops` of the loops that were **successfully** rebuilt. A loop whose
    #: build failed keeps its input coordinates, so it is absent here.
    rebuilt_loops: set[int] = field(default_factory=set)
    #: Optional label carried through to output, e.g. for beta-factor annotation.
    label: str | None = None

    def __repr__(self) -> str:
        loops = f", {len(self.loops)} loops" if self.loops else ""
        return (
            f"Domain({self.kind.value}, residues "
            f"{self.span.start}-{self.span.stop}{loops}"
            f"{', rebuilt' if self.rebuilt else ''})"
        )

    def __len__(self) -> int:
        return len(self.span)

    def generated_spans(self) -> tuple[Span, ...]:
        """Spans whose coordinates DODO actually generated, as opposed to merely moved.

        The distinction matters and getting it wrong is not cosmetic. Two things are *not*
        DODO-generated even though they live inside a domain marked :attr:`rebuilt`:

        * **A folded domain.** It is translated and rotated as a rigid body and its atoms are
          never regenerated, so every bond inside it is exactly the input's.
        * **A region whose build failed.** Its input coordinates are deliberately left in
          place, so it is input geometry too.

        Both used to be reported as DODO's work.
        """
        spans: list[Span] = []
        if self.kind is DomainKind.IDR and self.rebuilt:
            spans.append(self.span)
        spans.extend(self.loops[index] for index in sorted(self.rebuilt_loops))
        return tuple(spans)

    @property
    def atom_slice(self) -> slice:
        """Slice selecting this domain's atoms in the parent's atom-level arrays."""
        return self.structure.atom_slice_for_residues(self.span.start, self.span.stop)

    @property
    def xyz(self) -> np.ndarray:
        """Return atomic coordinates as a zero-copy ``(n_atoms, 3)`` view.

        Writing through this view mutates the parent structure, which is intended --
        it is how transforms are applied without copying.
        """
        return self.structure.xyz[self.atom_slice]

    @property
    def ca_xyz(self) -> np.ndarray:
        """Alpha-carbon coordinates, one row per residue, as an ``(n_residues, 3)`` array.

        A copy, not a view: alpha carbons are not contiguous in the atom array.
        """
        return self.structure.ca_xyz[self.span.slice]

    @property
    def sequence(self) -> str:
        """One-letter sequence of this domain.

        Sliced before it is joined. Building the whole structure's sequence and slicing the
        string cost one pass over every residue per call, which is quadratic when it is asked
        once per region: measured at 696 chains and 186,744 residues, 12.1 s for one call per
        IDR against 0.9 ms this way, for the identical strings.
        """
        return _one_letter(self.structure.residue_name[self.span.slice])

    @property
    def n_terminal_ca(self) -> np.ndarray | None:
        """Coordinates of the alpha carbon anchoring this domain on its N-terminal side.

        ``None`` at a chain start. This reads the *anchor* residue, which lies outside
        the span. The pre-rewrite code derived the equivalent value from "the first
        atom of the domain", which broke as soon as rebuilt residues were appended out
        of order -- it returned an interior loop residue and grafted the next region
        onto the wrong atom.
        """
        if self.span.n_anchor is None:
            return None
        anchor: np.ndarray = self.structure.ca_xyz[self.span.n_anchor]
        return anchor

    @property
    def c_terminal_ca(self) -> np.ndarray | None:
        """Coordinates of the alpha carbon anchoring this domain C-terminally."""
        if self.span.c_anchor is None:
            return None
        anchor: np.ndarray = self.structure.ca_xyz[self.span.c_anchor]
        return anchor

    def centroid(self, mass_weighted: bool = False) -> np.ndarray:
        """Geometric centroid, or mass-weighted centre of mass.

        The pre-rewrite code had two methods both named as if they computed a centre of
        mass, one mass-weighted and one not, and rotated domains about whichever it
        happened to call. The distinction is explicit here.
        """
        coords = self.xyz
        if coords.shape[0] == 0:
            raise GeometryError(f"Cannot take the centroid of an empty domain: {self!r}")
        if not mass_weighted:
            centroid: np.ndarray = coords.mean(axis=0)
            return centroid
        masses = self.structure.atom_masses[self.atom_slice]
        weighted: np.ndarray = (masses[:, None] * coords).sum(axis=0) / masses.sum()
        return weighted

    def translate(self, vector: Sequence[float] | np.ndarray) -> None:
        """Translate this domain in place."""
        self.structure.xyz[self.atom_slice] += np.asarray(vector, dtype=np.float64)

    def rotate(self, rotation: np.ndarray, about: np.ndarray | None = None) -> None:
        """Rotate this domain in place.

        Parameters
        ----------
        rotation
            A ``(3, 3)`` rotation matrix.
        about
            Point to rotate about. Defaults to this domain's centroid, which is what
            "rotate the domain" almost always means. The pre-rewrite ``Chain.rotate``
            and ``Complex.rotate`` rotated about the world origin instead, silently
            translating as well as rotating.
        """
        rotation = np.asarray(rotation, dtype=np.float64)
        if rotation.shape != (3, 3):
            raise GeometryError(f"Rotation must be a (3, 3) matrix, got {rotation.shape}.")
        centre = self.centroid() if about is None else np.asarray(about, dtype=np.float64)
        sl = self.atom_slice
        self.structure.xyz[sl] = (self.structure.xyz[sl] - centre) @ rotation.T + centre


@dataclass(slots=True)
class Chain:
    """A view onto one polymer chain of a :class:`Structure`."""

    structure: Structure
    span: Span
    chain_id: str
    domains: list[Domain] = field(default_factory=list)
    #: UniProt accession, when known from a DBREF record or an mmCIF struct_ref.
    uniprot_id: str | None = None
    #: The full construct sequence as deposited (SEQRES / entity_poly), when known.
    #: Compared against the observed sequence to locate unmodelled residues. This is
    #: deliberately the *deposited* sequence rather than the UniProt canonical isoform:
    #: using the canonical isoform invents phantom terminal residues for any tagged or
    #: truncated construct.
    full_sequence: str | None = None

    def __repr__(self) -> str:
        return (
            f"Chain({self.chain_id!r}, residues {self.span.start}-{self.span.stop}, "
            f"{len(self.domains)} domains)"
        )

    def __len__(self) -> int:
        return len(self.span)

    @property
    def sequence(self) -> str:
        """Observed one-letter sequence of this chain.

        Sliced before it is joined, for the reason given on :attr:`Domain.sequence`: one call
        per chain used to cost 16 s at 696 chains, against 24 ms now.
        """
        return _one_letter(self.structure.residue_name[self.span.slice])

    @property
    def ca_xyz(self) -> np.ndarray:
        """Alpha-carbon coordinates for this chain, ``(n_residues, 3)``."""
        return self.structure.ca_xyz[self.span.slice]

    def domain_at(self, residue_index: int) -> Domain | None:
        """Return the domain containing ``residue_index``, or ``None`` if unassigned."""
        for domain in self.domains:
            if residue_index in domain.span:
                return domain
        return None

    def validate_domains(self) -> None:
        """Check that this chain's domains tile its residues without gaps or overlaps.

        Raises
        ------
        InvalidRegionError
            If domains overlap, extend outside the chain, or leave residues
            unassigned. The pre-rewrite manual-override path accepted all three
            silently and failed much later with an unrelated error.
        """
        if not self.domains:
            raise InvalidRegionError(f"Chain {self.chain_id!r} has no domains assigned.")

        # Report residues the way the caller wrote them and the way `dodo regions` prints
        # them. These messages used to name raw positional indices, which appear neither in
        # the user's input nor anywhere in their file.
        #
        # Every labeller here is bounds-checked, because several of these branches exist
        # precisely to report a span that runs off the end of the structure -- an error path
        # that raises IndexError while formatting its own message is worse than the bug it
        # was trying to describe.
        n_residues = self.structure.n_residues

        def label(index: int) -> str:
            if 0 <= index < n_residues:
                return self.structure.residue_id(index)
            return f"index {index}"

        def span_label(span: Span) -> str:
            if 0 <= span.start < n_residues and 0 < span.stop <= n_residues:
                return f"{label(span.start)}-{label(span.stop - 1)}"
            return (
                f"positional {span.start}-{span.stop}, outside this structure's "
                f"{n_residues} residues"
            )

        ordered = sorted(self.domains, key=lambda d: d.span.start)
        if ordered[0].span.start != self.span.start:
            raise InvalidRegionError(
                f"Chain {self.chain_id!r} domains start at residue "
                f"{label(ordered[0].span.start)} but the chain starts at "
                f"{label(self.span.start)}."
            )
        if ordered[-1].span.stop != self.span.stop:
            raise InvalidRegionError(
                f"Chain {self.chain_id!r} domains end at residue "
                f"{label(ordered[-1].span.stop - 1)} but the chain ends at "
                f"{label(self.span.stop - 1)}."
            )
        for previous, nxt in pairwise(ordered):
            if previous.span.stop < nxt.span.start:
                raise InvalidRegionError(
                    f"Chain {self.chain_id!r} has unassigned residues "
                    f"{label(previous.span.stop)}-{label(nxt.span.start - 1)}."
                )
            if previous.span.stop > nxt.span.start:
                raise InvalidRegionError(
                    f"Chain {self.chain_id!r} has overlapping domains: "
                    f"{span_label(previous.span)} and {span_label(nxt.span)}."
                )
        for domain in self.domains:
            for loop in domain.loops:
                if loop.start < domain.span.start or loop.stop > domain.span.stop:
                    raise InvalidRegionError(
                        f"Loop {span_label(loop)} lies outside its domain "
                        f"{span_label(domain.span)} of chain {self.chain_id!r}."
                    )


@dataclass(slots=True)
class Structure:
    """A molecular structure held as parallel numpy arrays.

    One instance owns exactly one coordinate array. All views into it -- chains,
    domains, loops -- are index ranges, so no coordinate is ever duplicated and no
    view can go stale.

    Invariants, checked by :meth:`validate`
    ---------------------------------------
    * Atoms are ordered by residue: all atoms of residue ``i`` precede all atoms of
      residue ``i + 1``. This is what makes a residue range map to an atom *slice*
      rather than a fancy index, and therefore what makes views zero-copy.
    * ``residue_atom_offsets`` has length ``n_residues + 1`` and is non-decreasing;
      residue ``i``'s atoms are ``[offsets[i], offsets[i + 1])``.
    * Every atom-level array has length ``n_atoms``; every residue-level array has
      length ``n_residues``.
    """

    # --- atom-level arrays, all length n_atoms -----------------------------------
    #: The coordinates. ``(n_atoms, 3)`` float64. The single source of truth.
    xyz: np.ndarray
    #: PDB atom names, e.g. ``"CA"``, ``"OD1"``. ``(n_atoms,)`` unicode.
    atom_name: np.ndarray
    #: Element symbols, uppercase. ``(n_atoms,)`` unicode.
    element: np.ndarray
    #: 0-based positional residue index for each atom. ``(n_atoms,)`` int64.
    residue_index: np.ndarray

    # --- residue-level arrays, all length n_residues ------------------------------
    #: Three-letter residue names. ``(n_residues,)`` unicode.
    residue_name: np.ndarray
    #: PDB residue numbers. Data, never an index. ``(n_residues,)`` int64.
    residue_number: np.ndarray
    #: PDB insertion codes, ``""`` when absent. Preserving these is what keeps
    #: residues 10 and 10A distinct; the pre-rewrite reader merged them.
    insertion_code: np.ndarray
    #: B-factor per residue, taken from the alpha carbon. For AlphaFold models this is
    #: pLDDT, which is a directly usable disorder signal.
    b_factor: np.ndarray
    #: Occupancy per residue, from the alpha carbon.
    occupancy: np.ndarray
    #: 0-based positional chain index for each residue. ``(n_residues,)`` int64.
    chain_index: np.ndarray
    #: CSR-style offsets into the atom arrays. ``(n_residues + 1,)`` int64.
    residue_atom_offsets: np.ndarray

    #: Per-residue flag: True where DODO INSERTED the residue because a reference sequence
    #: said it exists and the input did not model it. ``(n_residues,)`` bool, all False for a
    #: structure read from a file.
    #:
    #: An inserted residue has no observed coordinates. It carries a placeholder alpha carbon
    #: so the arrays stay well-formed, and that placeholder is fiction: it must never be scored
    #: for burial, never be a clash obstacle, and never be written out unless the region
    #: containing it was actually rebuilt. Every one of those is a separate code path, which is
    #: why this is a first-class field rather than something a caller carries alongside.
    #:
    #: Never ``None`` once constructed. The default is an empty array only because a dataclass
    #: default cannot depend on another field's length; :meth:`__post_init__` expands it, so
    #: every reader can index it without a check.
    inserted: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=bool))

    # --- structure-level metadata --------------------------------------------------
    chains: list[Chain] = field(default_factory=list)
    #: Where this structure came from, for error messages and provenance.
    source: str | None = None
    #: The experimental method the file declares -- ``EXPDTA`` in a PDB, ``_exptl.method`` in an
    #: mmCIF -- uppercased, or ``None`` when the file declares none.
    #:
    #: This is how DODO tells a measurement from a prediction, and the distinction decides
    #: whether folded domains may be repositioned at all. A predicted structure's inter-domain
    #: arrangement across a long linker is arbitrary, which is the premise the whole package
    #: rests on; an experimental structure's is data. ``"THEORETICAL MODEL"`` is a prediction
    #: despite living in an experimental-method field, and is not stored here.
    experimental_method: str | None = None
    #: Free-form provenance notes, e.g. which records were skipped while parsing.
    notes: list[str] = field(default_factory=list)

    # ------------------------------------------------------------------
    # Construction
    # ------------------------------------------------------------------

    def __post_init__(self) -> None:
        self.xyz = np.ascontiguousarray(self.xyz, dtype=np.float64)
        if self.xyz.ndim != 2 or self.xyz.shape[1] != 3:
            raise GeometryError(f"xyz must have shape (n_atoms, 3), got {self.xyz.shape}.")
        # A caller that never heard of unmodelled residues gets all-False, so every downstream
        # `structure.inserted[i]` is answerable without a check. A wrong-length array that is not
        # the empty default is left alone for validate() to reject by name.
        self.inserted = np.asarray(self.inserted, dtype=bool)
        if self.inserted.size == 0 and self.residue_name.shape[0]:
            self.inserted = np.zeros(self.residue_name.shape[0], dtype=bool)

    def __repr__(self) -> str:
        return (
            f"Structure({self.n_atoms} atoms, {self.n_residues} residues, "
            f"{len(self.chains)} chains" + (f", from {self.source!r}" if self.source else "") + ")"
        )

    # ------------------------------------------------------------------
    # Shape
    # ------------------------------------------------------------------

    @property
    def n_atoms(self) -> int:
        """Number of atoms in this structure."""
        return int(self.xyz.shape[0])

    @property
    def n_residues(self) -> int:
        """Number of residues in this structure."""
        return int(self.residue_name.shape[0])

    # ------------------------------------------------------------------
    # Derived views and lookups
    # ------------------------------------------------------------------

    def atom_slice_for_residues(self, start: int, stop: int) -> slice:
        """Atom-array slice covering residues ``[start, stop)``.

        O(1), and returns a real :class:`slice` so downstream indexing produces views
        rather than copies. This is the payoff of keeping atoms residue-ordered.
        """
        if not (0 <= start <= stop <= self.n_residues):
            raise InvalidRegionError(
                f"Residue range [{start}, {stop}) is outside this structure, which has "
                f"{self.n_residues} residues."
            )
        return slice(int(self.residue_atom_offsets[start]), int(self.residue_atom_offsets[stop]))

    @property
    def ca_indices(self) -> np.ndarray:
        """Atom index of each residue's alpha carbon, ``(n_residues,)`` int64.

        Raises
        ------
        EmptyStructureError
            If any residue has no alpha carbon. Every downstream geometric operation
            assumes one exists, so failing here with a clear message beats failing
            later with an index error. When a whole chain has none, the message says the
            chain is not protein, names it, and says how to leave it out.
        """
        is_ca = self.atom_name == "CA"
        idx = np.full(self.n_residues, -1, dtype=np.int64)
        idx[self.residue_index[is_ca]] = np.flatnonzero(is_ca)
        if idx.size and int(idx.min()) < 0:
            raise EmptyStructureError(self._missing_ca_message(idx < 0))
        return idx

    def _missing_ca_message(self, lacking: np.ndarray) -> str:
        """Explain residues with no alpha carbon, telling a non-protein chain from a defect.

        Two different situations end here and they need different advice. A residue or two
        without a CA inside a protein chain is an incomplete model. A chain in which NO residue
        has one is not a protein at all -- DNA, RNA, a lipid written as ATOM records -- and
        listing "DA1, DT2, DG3 have no CA atom" for it describes the symptom residue by
        residue without ever saying what the thing is or what to do about it. The reader
        already says so in its notes (``Chain 'B' is not protein: ...``); this says the same
        thing, in the same words, at the point where the structure is actually refused.
        """
        non_protein = [
            chain for chain in self.chains if len(chain) and bool(lacking[chain.span.slice].all())
        ]
        elsewhere = lacking.copy()
        for chain in non_protein:
            elsewhere[chain.span.slice] = False
        stray = np.flatnonzero(elsewhere)

        parts: list[str] = []
        if non_protein:
            for chain in non_protein[:5]:
                names = Counter(str(name) for name in self.residue_name[chain.span.slice])
                listed = ", ".join(f"{name} x{count}" for name, count in names.most_common(5))
                if len(names) > 5:
                    listed += f" and {len(names) - 5} more"
                parts.append(
                    f"Chain {chain.chain_id!r} is not protein: none of its {len(chain)} "
                    f"residue(s) ({listed}) has an alpha carbon, as for DNA, RNA or a lipid."
                )
            if len(non_protein) > 5:
                parts.append(f"So are {len(non_protein) - 5} more chain(s).")
            parts.append(
                "DODO models polypeptides only -- one alpha carbon per residue -- so it cannot "
                "work on this structure while such a chain is in it."
            )
            if len(non_protein) == len(self.chains):
                parts.append("No chain of this structure has alpha carbons at all.")
            else:
                indices = sorted({int(self.chain_index[c.span.start]) for c in non_protein})
                keep = (
                    f"structure.chain_index != {indices[0]}"
                    if len(indices) == 1
                    else f"~np.isin(structure.chain_index, {indices})"
                )
                parts.append(
                    f"Remove the chain from the file, or keep only the protein chains in "
                    f"Python with structure.select_residues({keep})."
                )
        if stray.size:
            # Chain-qualified only when chains are already being discussed; on its own this
            # sentence is the message it has always been.
            preview = ", ".join(
                self.residue_label(int(i))
                if non_protein
                else f"{self.residue_name[i]}{self.residue_number[i]}"
                for i in stray[:5]
            )
            more = f" (and {stray.size - 5} more)" if stray.size > 5 else ""
            prefix = "In addition, " if non_protein else ""
            parts.append(
                f"{prefix}{stray.size} residue(s) have no CA atom: {preview}{more}. "
                f"DODO needs an alpha carbon for every residue."
            )
        return " ".join(parts)

    @property
    def ca_xyz(self) -> np.ndarray:
        """Alpha-carbon coordinates, ``(n_residues, 3)``.

        A copy, since alpha carbons are not contiguous. Cheap relative to the geometry
        that consumes it, and callers that need to *write* coordinates go through
        :meth:`set_ca_xyz` so the intent is explicit.
        """
        coords: np.ndarray = self.xyz[self.ca_indices]
        return coords

    def set_ca_xyz(self, residue_indices: np.ndarray | Sequence[int], coords: np.ndarray) -> None:
        """Write alpha-carbon coordinates for the given residues."""
        residue_indices = np.asarray(residue_indices, dtype=np.int64)
        coords = np.asarray(coords, dtype=np.float64)
        if coords.shape != (residue_indices.size, 3):
            raise GeometryError(
                f"Expected coords of shape ({residue_indices.size}, 3), got {coords.shape}."
            )
        self.xyz[self.ca_indices[residue_indices]] = coords

    @property
    def sequence(self) -> str:
        """One-letter sequence of the whole structure, in residue order."""
        return _one_letter(self.residue_name)

    @property
    def atom_masses(self) -> np.ndarray:
        """Atomic mass of each atom, ``(n_atoms,)`` float64.

        Unrecognized elements fall back to carbon rather than raising: an exotic
        heteroatom should not stop a visualization, and the error in a centre of mass
        from one mislabelled atom is negligible.
        """
        return np.array(
            [ATOMIC_MASSES.get(str(e).upper(), ATOMIC_MASSES["C"]) for e in self.element],
            dtype=np.float64,
        )

    def residue_id(self, residue_index: int) -> str:
        """Residue number with its insertion code, e.g. ``"142"`` or ``"142A"``.

        The file's own numbering, for output a user will compare against the input
        structure or type into a viewer. Distinct from :meth:`residue_label`, which
        prepends chain and residue name and is meant for error messages.
        """
        return f"{int(self.residue_number[residue_index])}{self.insertion_code[residue_index]!s}"

    def residue_label(self, residue_index: int) -> str:
        """Human-readable residue label, e.g. ``"A:GLU142"``. For error messages."""
        chain = self.chains[int(self.chain_index[residue_index])].chain_id if self.chains else "?"
        icode = str(self.insertion_code[residue_index])
        return (
            f"{chain}:{self.residue_name[residue_index]}"
            f"{int(self.residue_number[residue_index])}{icode}"
        )

    # ------------------------------------------------------------------
    # Domains
    # ------------------------------------------------------------------

    @property
    def domains(self) -> list[Domain]:
        """All domains across all chains, in residue order."""
        return [d for chain in self.chains for d in chain.domains]

    def idrs(self) -> list[Domain]:
        """All IDR domains, in residue order."""
        return [d for d in self.domains if d.kind is DomainKind.IDR]

    def folded_domains(self) -> list[Domain]:
        """All folded domains, in residue order."""
        return [d for d in self.domains if d.kind is DomainKind.FOLDED]

    # ------------------------------------------------------------------
    # Geometry
    # ------------------------------------------------------------------

    def kdtree(self, atom_mask: np.ndarray | None = None) -> cKDTree:
        """Build a KD-tree over this structure's atoms.

        Deliberately *not* cached. The pre-rewrite code cached spatial indexes inside
        the structure objects and got the invalidation wrong in three separate ways --
        including returning a tree built from a different subset than the caller asked
        for. Callers that need a tree across many queries should hold it themselves;
        they know when they mutate coordinates and the structure does not.

        Parameters
        ----------
        atom_mask
            Boolean mask over atoms. Defaults to all atoms.
        """
        coords = self.xyz if atom_mask is None else self.xyz[atom_mask]
        if coords.shape[0] == 0:
            raise GeometryError(
                "Cannot build a spatial index over zero atoms. Callers should check "
                "for an empty obstacle set instead of relying on this."
            )
        return cKDTree(coords)

    def placed_atom_mask(self) -> np.ndarray:
        """Boolean atom mask selecting atoms whose coordinates are final.

        The obstacle set for clash checking during a build. Geometry that has yet to be placed
        should not veto a candidate conformation -- but geometry that is final must, and that
        includes a region whose build FAILED. Its input coordinates are staying, so a later
        region must avoid it. Keying this on :attr:`Domain.rebuilt` instead left failed regions
        invisible for the rest of the run.
        """
        mask = np.zeros(self.n_atoms, dtype=bool)
        for domain in self.domains:
            if domain.placed:
                mask[domain.atom_slice] = True
        return mask

    def clash_mask(
        self,
        query_xyz: np.ndarray,
        *,
        query_residue_index: np.ndarray | Sequence[int] | None = None,
        cutoff: float = CA_CLASH_DISTANCE,
        obstacle_atom_mask: np.ndarray | None = None,
        exclude_within: int = CLASH_EXCLUDE_WITHIN_RESIDUES,
    ) -> np.ndarray:
        """Which query points clash with this structure.

        Parameters
        ----------
        query_xyz
            ``(n_query, 3)`` candidate positions.
        query_residue_index
            Residue index each query point belongs to. When given together with
            ``exclude_within``, contacts to residues within that separation **in the same
            chain** are not counted as clashes -- adjacent residues are covalently bonded at
            3.8 A and next-nearest are angle-constrained to 5-7.5 A, so counting either as a
            clash makes every valid backbone look like a collision. The pre-rewrite
            whole-structure clash check had no such exclusion and duly reported every
            peptide bond.

            The exemption stops at a chain boundary. Residue indices run on across chains,
            so the last residue of one chain and the first of the next differ by one without
            being bonded; exempting them hid a real collision between two chain termini.
        cutoff
            Clash distance in Angstroms.
        obstacle_atom_mask
            Which of this structure's atoms count as obstacles. Defaults to all.
        exclude_within
            Residue separation exempt from clash checking.

        Returns
        -------
        np.ndarray
            Boolean mask over the query points, ``True`` where the point clashes.
        """
        query_xyz = np.atleast_2d(np.asarray(query_xyz, dtype=np.float64))
        if query_xyz.shape[1] != 3:
            raise GeometryError(f"query_xyz must be (n, 3), got {query_xyz.shape}.")

        obstacle_indices = (
            np.arange(self.n_atoms)
            if obstacle_atom_mask is None
            else np.flatnonzero(obstacle_atom_mask)
        )
        # An empty obstacle set means nothing can clash. This is the normal state at
        # the very start of a rebuild, and the pre-rewrite equivalent raised a
        # ValueError from scipy here instead of returning the obvious answer.
        if obstacle_indices.size == 0:
            return np.zeros(query_xyz.shape[0], dtype=bool)

        # Through kdtree(), not a bare cKDTree, so the one spatial-index entry point in this
        # class actually has a caller. It was public API with zero call sites and zero coverage,
        # which is how a method quietly stops matching what everything else does.
        mask = np.zeros(self.n_atoms, dtype=bool)
        mask[obstacle_indices] = True
        neighbours = self.kdtree(mask).query_ball_point(query_xyz, cutoff)

        clashing = np.zeros(query_xyz.shape[0], dtype=bool)
        if query_residue_index is None or exclude_within <= 0:
            for i, hits in enumerate(neighbours):
                clashing[i] = len(hits) > 0
            return clashing

        query_residue_index = np.asarray(query_residue_index, dtype=np.int64)
        if query_residue_index.size != query_xyz.shape[0]:
            raise GeometryError(
                f"query_residue_index has {query_residue_index.size} entries but there "
                f"are {query_xyz.shape[0]} query points."
            )
        if query_residue_index.size and (
            int(query_residue_index.min()) < 0 or int(query_residue_index.max()) >= self.n_residues
        ):
            raise GeometryError(
                f"query_residue_index must name residues of this structure (0 to "
                f"{self.n_residues - 1}), got values from {int(query_residue_index.min())} to "
                f"{int(query_residue_index.max())}."
            )
        obstacle_residues = self.residue_index[obstacle_indices]
        obstacle_chains = self.chain_index[obstacle_residues]
        query_chains = self.chain_index[query_residue_index]
        for i, hits in enumerate(neighbours):
            if not hits:
                continue
            separation = np.abs(obstacle_residues[hits] - query_residue_index[i])
            # Sequence neighbours are exempt only where they can be bonded: in the same chain.
            exempt = (separation <= exclude_within) & (obstacle_chains[hits] == query_chains[i])
            clashing[i] = bool(np.any(~exempt))
        return clashing

    def radius_of_gyration(self, span: Span | None = None, mass_weighted: bool = False) -> float:
        """Radius of gyration in Angstroms, over the CA trace of ``span``.

        Computed on alpha carbons rather than all atoms, because that is the quantity
        ALBATROSS predicts and therefore the one worth comparing against.
        """
        coords = self.ca_xyz if span is None else self.ca_xyz[span.slice]
        if coords.shape[0] < 2:
            raise GeometryError("Radius of gyration needs at least 2 residues.")
        if mass_weighted:
            raise NotImplementedError(
                "Mass-weighted Rg over a CA trace is not meaningful; use all-atom "
                "coordinates if you need it."
            )
        centred = coords - coords.mean(axis=0)
        return float(np.sqrt((centred**2).sum() / coords.shape[0]))

    def end_to_end_distance(self, span: Span | None = None) -> float:
        """CA-to-CA end-to-end distance in Angstroms over ``span``."""
        coords = self.ca_xyz if span is None else self.ca_xyz[span.slice]
        if coords.shape[0] < 2:
            raise GeometryError("End-to-end distance needs at least 2 residues.")
        return float(np.linalg.norm(coords[-1] - coords[0]))

    # ------------------------------------------------------------------
    # Whole-structure transforms
    # ------------------------------------------------------------------

    def translate(self, vector: Sequence[float] | np.ndarray) -> None:
        """Translate every atom in place."""
        self.xyz += np.asarray(vector, dtype=np.float64)

    def rotate(self, rotation: np.ndarray, about: np.ndarray | None = None) -> None:
        """Rotate every atom in place, about ``about`` (default: the centroid)."""
        rotation = np.asarray(rotation, dtype=np.float64)
        if rotation.shape != (3, 3):
            raise GeometryError(f"Rotation must be (3, 3), got {rotation.shape}.")
        centre = self.xyz.mean(axis=0) if about is None else np.asarray(about, dtype=np.float64)
        self.xyz[:] = (self.xyz - centre) @ rotation.T + centre

    # ------------------------------------------------------------------
    # Copying and validation
    # ------------------------------------------------------------------

    def select_atoms(self, keep: np.ndarray) -> Structure:
        """Return a copy containing only the atoms selected by a boolean mask.

        Residues and chains are preserved -- this drops ATOMS, not residues -- so every
        :class:`Domain` and :class:`Chain` span stays valid and is rebound to the new structure.
        A residue that loses every atom would break that invariant, so it is rejected rather
        than silently collapsing the residue numbering.


        Parameters
        ----------
        keep
            Boolean mask over atoms, length ``n_atoms``.

        Returns
        -------
        Structure
            A new structure. The original is unchanged.

        Raises
        ------
        GeometryError
            If the mask is the wrong length, or would leave a residue with no atoms.
        """
        keep = np.asarray(keep, dtype=bool)
        if keep.shape != (self.n_atoms,):
            raise GeometryError(
                f"keep must be a boolean mask of length n_atoms ({self.n_atoms}), got "
                f"shape {keep.shape}."
            )
        if not keep.any():
            raise GeometryError("keep would remove every atom.")

        surviving_per_residue = np.bincount(self.residue_index[keep], minlength=self.n_residues)
        empty = np.flatnonzero(surviving_per_residue == 0)
        if empty.size:
            preview = ", ".join(self.residue_label(int(i)) for i in empty[:5])
            more = f" (and {empty.size - 5} more)" if empty.size > 5 else ""
            raise GeometryError(
                f"keep would leave {empty.size} residue(s) with no atoms at all: {preview}"
                f"{more}. Dropping a residue entirely would invalidate every Domain and Chain "
                f"span, so select_atoms only removes atoms from residues that keep at least one."
            )

        offsets = np.empty(self.n_residues + 1, dtype=np.int64)
        offsets[0] = 0
        np.cumsum(surviving_per_residue, out=offsets[1:])

        new = Structure(
            xyz=self.xyz[keep].copy(),
            atom_name=self.atom_name[keep].copy(),
            element=self.element[keep].copy(),
            residue_index=self.residue_index[keep].copy(),
            residue_name=self.residue_name.copy(),
            residue_number=self.residue_number.copy(),
            insertion_code=self.insertion_code.copy(),
            b_factor=self.b_factor.copy(),
            occupancy=self.occupancy.copy(),
            chain_index=self.chain_index.copy(),
            residue_atom_offsets=offsets,
            inserted=self.inserted.copy(),
            source=self.source,
            experimental_method=self.experimental_method,
            notes=list(self.notes),
        )
        for chain in self.chains:
            new_chain = Chain(
                structure=new,
                span=chain.span,
                chain_id=chain.chain_id,
                uniprot_id=chain.uniprot_id,
                full_sequence=chain.full_sequence,
            )
            new_chain.domains = [_rebound(domain, new) for domain in chain.domains]
            new.chains.append(new_chain)

        new.validate()
        return new

    def select_residues(self, keep: np.ndarray) -> Structure:
        """Return a copy containing only the residues selected by a boolean mask.

        Unlike :meth:`select_atoms`, this drops whole residues, so every chain and domain span
        has to be recomputed. That is the reason the two are separate methods rather than one
        with a flag: dropping atoms is a filter, dropping residues is a renumbering, and the
        pre-rewrite code conflated them and left spans pointing at the wrong residues.

        Exists for one job: DODO can INSERT residues that a structure did not model, from a
        reference sequence. When such a region cannot be rebuilt there is no input geometry to
        fall back on -- the placeholder alpha carbons are fiction -- so the residues come back
        out rather than being written as though they had been modelled.

        Parameters
        ----------
        keep
            Boolean mask over residues, length ``n_residues``.

        Returns
        -------
        Structure
            A new structure. The original is unchanged. Chains that lose every residue are
            dropped; domains that lose every residue are dropped; domains that lose some are
            clipped, and their anchors re-resolved to the surviving neighbours.

        Raises
        ------
        GeometryError
            If the mask is the wrong length or would remove every residue.
        """
        keep = np.asarray(keep, dtype=bool)
        if keep.shape != (self.n_residues,):
            raise GeometryError(
                f"keep must be a boolean mask of length n_residues ({self.n_residues}), got "
                f"shape {keep.shape}."
            )
        if not keep.any():
            raise GeometryError("keep would remove every residue.")

        atom_keep = keep[self.residue_index]
        counts = np.diff(self.residue_atom_offsets)[keep]
        offsets = np.empty(int(keep.sum()) + 1, dtype=np.int64)
        offsets[0] = 0
        np.cumsum(counts, out=offsets[1:])

        # Old residue index -> new, or -1 where dropped. The single source of truth for every
        # span remap below; deriving each one independently is how spans drift apart.
        remap = np.full(self.n_residues, -1, dtype=np.int64)
        remap[keep] = np.arange(int(keep.sum()))

        new = Structure(
            xyz=self.xyz[atom_keep].copy(),
            atom_name=self.atom_name[atom_keep].copy(),
            element=self.element[atom_keep].copy(),
            residue_index=np.repeat(np.arange(int(keep.sum())), counts),
            residue_name=self.residue_name[keep].copy(),
            residue_number=self.residue_number[keep].copy(),
            insertion_code=self.insertion_code[keep].copy(),
            b_factor=self.b_factor[keep].copy(),
            occupancy=self.occupancy[keep].copy(),
            chain_index=self.chain_index[keep].copy(),
            residue_atom_offsets=offsets,
            inserted=self.inserted[keep].copy(),
            source=self.source,
            experimental_method=self.experimental_method,
            notes=list(self.notes),
        )

        def clip(span: Span, *, within: Span | None = None) -> Span | None:
            """Map a span through the remap, dropping residues that did not survive.

            ``within`` is the surviving span of the chain the region belongs to. Given, the
            result carries anchors; omitted, it carries none.
            """
            surviving = remap[span.start : span.stop]
            surviving = surviving[surviving >= 0]
            if surviving.size == 0:
                return None
            start, stop = int(surviving[0]), int(surviving[-1]) + 1
            if within is None:
                return Span(start, stop)
            # An anchor is a fixed residue OUTSIDE the span. If it was dropped, the nearest
            # surviving residue on that side becomes the anchor -- and if there is none, the
            # span is now terminal, which is exactly what a None anchor means.
            #
            # "On that side" means in the same CHAIN. Residue indices run on across chains, so
            # `start - 1` at the first surviving residue of a chain is the last residue of the
            # chain before it: a residue the region is not bonded to and must not be built from.
            # Bounding by the structure instead of by the chain handed a region of chain B an
            # anchor in chain A.
            n_anchor = start - 1 if start > within.start else None
            c_anchor = stop if stop < within.stop else None
            if span.n_anchor is None:
                n_anchor = None
            if span.c_anchor is None:
                c_anchor = None
            return Span(start, stop, n_anchor=n_anchor, c_anchor=c_anchor)

        kept_chain_indices: list[int] = []
        for chain_index, chain in enumerate(self.chains):
            chain_span = clip(chain.span)
            if chain_span is None:
                continue
            kept_chain_indices.append(chain_index)
            new_chain = Chain(
                structure=new,
                span=chain_span,
                chain_id=chain.chain_id,
                uniprot_id=chain.uniprot_id,
                full_sequence=chain.full_sequence,
            )
            for domain in chain.domains:
                domain_span = clip(domain.span, within=chain_span)
                if domain_span is None:
                    continue
                # Loop indices are positional, and `rebuilt_loops` holds indices -- so a
                # dropped loop renumbers the survivors and the set has to move with them.
                # Keeping the set as-is would attribute one loop's provenance to another.
                loops: list[Span] = []
                rebuilt_loops: set[int] = set()
                for old_index, original in enumerate(domain.loops):
                    clipped = clip(original, within=chain_span)
                    if clipped is None:
                        continue
                    if old_index in domain.rebuilt_loops:
                        rebuilt_loops.add(len(loops))
                    loops.append(clipped)
                new_chain.domains.append(
                    replace(
                        domain,
                        structure=new,
                        span=domain_span,
                        loops=tuple(loops),
                        rebuilt_loops=rebuilt_loops,
                    )
                )
            new.chains.append(new_chain)

        # chain_index is positional, so dropping a chain has to renumber the rest.
        if len(kept_chain_indices) != len(self.chains):
            chain_remap = np.full(len(self.chains), -1, dtype=np.int64)
            chain_remap[kept_chain_indices] = np.arange(len(kept_chain_indices))
            new.chain_index = chain_remap[new.chain_index]

        new.validate()
        return new

    def copy(self) -> Structure:
        """Deep copy, with domain and chain views rebound to the new structure.

        Used to generate independent conformers from one input without re-parsing.
        """
        new = Structure(
            xyz=self.xyz.copy(),
            atom_name=self.atom_name.copy(),
            element=self.element.copy(),
            residue_index=self.residue_index.copy(),
            residue_name=self.residue_name.copy(),
            residue_number=self.residue_number.copy(),
            insertion_code=self.insertion_code.copy(),
            b_factor=self.b_factor.copy(),
            occupancy=self.occupancy.copy(),
            chain_index=self.chain_index.copy(),
            residue_atom_offsets=self.residue_atom_offsets.copy(),
            inserted=self.inserted.copy(),
            source=self.source,
            experimental_method=self.experimental_method,
            notes=list(self.notes),
        )
        for chain in self.chains:
            new_chain = Chain(
                structure=new,
                span=chain.span,
                chain_id=chain.chain_id,
                uniprot_id=chain.uniprot_id,
                full_sequence=chain.full_sequence,
            )
            new_chain.domains = [_rebound(domain, new) for domain in chain.domains]
            new.chains.append(new_chain)
        return new

    def validate(self) -> None:
        """Assert every documented invariant. Cheap enough to call after parsing.

        Raises
        ------
        EmptyStructureError
            If the structure has no atoms or residues.
        GeometryError
            If any array length, ordering or offset invariant is violated.
        """
        if self.n_atoms == 0:
            raise EmptyStructureError(f"Structure has no atoms (source: {self.source!r}).")
        if self.n_residues == 0:
            raise EmptyStructureError(f"Structure has no residues (source: {self.source!r}).")

        atom_arrays = {
            "atom_name": self.atom_name,
            "element": self.element,
            "residue_index": self.residue_index,
        }
        for name, array in atom_arrays.items():
            if array.shape[0] != self.n_atoms:
                raise GeometryError(
                    f"{name} has {array.shape[0]} entries but there are {self.n_atoms} atoms."
                )

        residue_arrays = {
            "residue_name": self.residue_name,
            "residue_number": self.residue_number,
            "insertion_code": self.insertion_code,
            "b_factor": self.b_factor,
            "occupancy": self.occupancy,
            "chain_index": self.chain_index,
            "inserted": self.inserted,
        }
        for name, array in residue_arrays.items():
            if array.shape[0] != self.n_residues:
                raise GeometryError(
                    f"{name} has {array.shape[0]} entries but there are {self.n_residues} residues."
                )

        if self.residue_atom_offsets.shape[0] != self.n_residues + 1:
            raise GeometryError(
                f"residue_atom_offsets has {self.residue_atom_offsets.shape[0]} entries; "
                f"expected n_residues + 1 = {self.n_residues + 1}."
            )
        if self.residue_atom_offsets[0] != 0 or self.residue_atom_offsets[-1] != self.n_atoms:
            raise GeometryError(
                f"residue_atom_offsets must run from 0 to n_atoms ({self.n_atoms}), got "
                f"{self.residue_atom_offsets[0]} to {self.residue_atom_offsets[-1]}."
            )
        if np.any(np.diff(self.residue_atom_offsets) < 0):
            raise GeometryError("residue_atom_offsets must be non-decreasing.")

        # The ordering invariant that makes views zero-copy.
        if np.any(np.diff(self.residue_index) < 0):
            raise GeometryError(
                "Atoms are not ordered by residue. A residue range must map to a "
                "contiguous atom slice for domain views to be zero-copy."
            )

        # Offsets must agree with residue_index, or slicing silently returns the
        # wrong atoms -- the kind of mismatch that produces plausible wrong output.
        expected = np.searchsorted(self.residue_index, np.arange(self.n_residues + 1))
        if not np.array_equal(expected, self.residue_atom_offsets):
            raise GeometryError(
                "residue_atom_offsets disagrees with residue_index; the two must "
                "describe the same atom-to-residue mapping."
            )

        if self.chains:
            for chain in self.chains:
                if chain.structure is not self:
                    raise GeometryError(
                        f"Chain {chain.chain_id!r} is bound to a different Structure."
                    )
                for domain in chain.domains:
                    if domain.structure is not self:
                        raise GeometryError(f"{domain!r} is bound to a different Structure.")

    # ------------------------------------------------------------------
    # Factory
    # ------------------------------------------------------------------

    @classmethod
    def from_atom_records(
        cls,
        *,
        xyz: np.ndarray,
        atom_name: Sequence[str] | np.ndarray,
        element: Sequence[str] | np.ndarray,
        residue_name: Sequence[str] | np.ndarray,
        residue_number: Sequence[int] | np.ndarray,
        chain_id: Sequence[str] | np.ndarray,
        insertion_code: Sequence[str] | np.ndarray | None = None,
        b_factor: Sequence[float] | np.ndarray | None = None,
        occupancy: Sequence[float] | np.ndarray | None = None,
        source: str | None = None,
    ) -> Structure:
        """Build a :class:`Structure` from flat per-atom records.

        This is the single entry point readers use. It groups atoms into residues and
        chains, assigns the positional indices, and computes the CSR offsets, so that
        no reader has to get those right independently.

        A new residue starts whenever ``(chain_id, residue_number, insertion_code)``
        changes from the previous atom. Grouping on the triple rather than on
        ``residue_number`` alone is what keeps residues 10 and 10A distinct; grouping
        on change rather than on value is what keeps two separate runs of the same
        chain id from being merged, which is how the pre-rewrite reader silently lost
        half the atoms in an interleaved file.

        Chain ids are kept at whatever length they arrive, so two chains can never merge
        because their ids share a prefix. Atom names, element symbols, residue names and
        insertion codes are stored at the fixed widths in :data:`IDENTIFIER_WIDTHS`; a longer
        value is clipped, and the clipping is recorded in :attr:`notes` rather than applied
        silently. Residue boundaries are decided before any clipping.

        All input sequences must have the same length as ``xyz``.
        """
        xyz = np.ascontiguousarray(xyz, dtype=np.float64)
        n = xyz.shape[0]
        if n == 0:
            raise EmptyStructureError(f"No atoms to build a structure from (source: {source!r}).")

        # Nothing is decided on a clipped value. Three things used to go wrong when the arrays
        # were created at their storage width directly, because numpy clips a string to its
        # dtype without a word:
        #
        # * chain ids "AAAAA" and "AAAAB" both became "AAAA", and the two chains merged;
        # * insertion codes sharing a first character merged two residues into one;
        # * a residue name "GLYX" became "GLY" -- a different, real residue.
        #
        # Chain ids now keep their full length (see IDENTIFIER_WIDTHS for why that is safe),
        # residue boundaries are found on the unclipped insertion codes, and every clipped label
        # is recorded in the notes.
        clip_notes: list[str] = []
        atom_name_arr, _ = _fixed_width(atom_name, "atom_name", clip_notes)
        element_arr, _ = _fixed_width([str(e).upper() for e in element], "element", clip_notes)
        residue_name_arr, _ = _fixed_width(residue_name, "residue_name", clip_notes)
        residue_number_arr = np.asarray(residue_number, dtype=np.int64)
        chain_id_arr = _full_width(chain_id, _USUAL_CHAIN_ID_WIDTH)
        if insertion_code is None:
            insertion_arr = np.zeros(n, dtype=f"<U{IDENTIFIER_WIDTHS['insertion_code']}")
            insertion_full = insertion_arr
        else:
            insertion_arr, insertion_full = _fixed_width(
                insertion_code, "insertion_code", clip_notes
            )
        b_factor_arr = np.asarray(np.zeros(n) if b_factor is None else b_factor, dtype=np.float64)
        occupancy_arr = np.asarray(np.ones(n) if occupancy is None else occupancy, dtype=np.float64)

        for label, arr in (
            ("atom_name", atom_name_arr),
            ("element", element_arr),
            ("residue_name", residue_name_arr),
            ("residue_number", residue_number_arr),
            ("chain_id", chain_id_arr),
            ("insertion_code", insertion_arr),
            ("b_factor", b_factor_arr),
            ("occupancy", occupancy_arr),
        ):
            if arr.shape[0] != n:
                raise GeometryError(f"{label} has {arr.shape[0]} entries but xyz has {n} atoms.")

        # A new residue begins wherever the identifying triple changes. Decided on the insertion
        # codes as given, not as stored: two codes that differ only past the stored width are
        # still two residues.
        changed = np.ones(n, dtype=bool)
        changed[1:] = (
            (chain_id_arr[1:] != chain_id_arr[:-1])
            | (residue_number_arr[1:] != residue_number_arr[:-1])
            | (insertion_full[1:] != insertion_full[:-1])
        )
        residue_index_arr = np.cumsum(changed) - 1
        n_residues = int(residue_index_arr[-1]) + 1

        first_atom_of_residue = np.flatnonzero(changed)
        offsets = np.empty(n_residues + 1, dtype=np.int64)
        offsets[:-1] = first_atom_of_residue
        offsets[-1] = n

        # Residue-level annotations are taken from the alpha carbon where there is one,
        # else the residue's first atom. B-factor in particular is per-atom in the file
        # but per-residue in meaning for AlphaFold pLDDT.
        representative = first_atom_of_residue.copy()
        is_ca = atom_name_arr == "CA"
        ca_atom_indices = np.flatnonzero(is_ca)
        representative[residue_index_arr[ca_atom_indices]] = ca_atom_indices

        chain_ids_per_residue = chain_id_arr[first_atom_of_residue]
        # Chain boundaries: a new chain wherever the chain id changes between
        # consecutive residues. Same change-based logic, same reason.
        chain_changed = np.ones(n_residues, dtype=bool)
        chain_changed[1:] = chain_ids_per_residue[1:] != chain_ids_per_residue[:-1]
        chain_index_arr = np.cumsum(chain_changed) - 1

        structure = cls(
            xyz=xyz,
            atom_name=atom_name_arr,
            element=element_arr,
            residue_index=residue_index_arr.astype(np.int64),
            residue_name=residue_name_arr[first_atom_of_residue],
            residue_number=residue_number_arr[first_atom_of_residue],
            insertion_code=insertion_arr[first_atom_of_residue],
            b_factor=b_factor_arr[representative],
            occupancy=occupancy_arr[representative],
            chain_index=chain_index_arr.astype(np.int64),
            residue_atom_offsets=offsets,
            source=source,
        )

        chain_starts = np.flatnonzero(chain_changed)
        chain_stops = np.append(chain_starts[1:], n_residues)
        for start, stop in zip(chain_starts, chain_stops, strict=True):
            structure.chains.append(
                Chain(
                    structure=structure,
                    span=Span(int(start), int(stop)),
                    chain_id=str(chain_ids_per_residue[start]),
                )
            )

        # Grouping on *change* rather than on value means a file whose records are
        # interleaved (chain A, chain B, chain A again; or residue 1, 2, 1) yields
        # repeated residue keys rather than losing atoms. That is the right tradeoff --
        # the pre-rewrite reader silently discarded roughly half the atoms of an
        # interleaved file -- but a repeated key still signals a malformed input, so
        # say so instead of leaving the caller to wonder why the residue count is high.
        identifiers = list(
            zip(
                chain_ids_per_residue.tolist(),
                structure.residue_number.tolist(),
                structure.insertion_code.tolist(),
                strict=True,
            )
        )
        # A dict, for an ordered set: first-repeat order is what the note prints, and membership
        # has to be O(1). This was a list, so every repeated residue was searched for in the
        # list of all the others -- 1.9 s on a 62,248-residue assembly whose copies reuse chain
        # ids, against 4.5 ms.
        seen: set[tuple[str, int, str]] = set()
        repeated: dict[tuple[str, int, str], None] = {}
        for identifier in identifiers:
            if identifier in seen:
                repeated.setdefault(identifier, None)
            seen.add(identifier)
        repeated_ids = list(repeated)
        structure.notes.extend(clip_notes)
        if repeated_ids:
            examples = ", ".join(
                f"{chain}:{number}{icode}" for chain, number, icode in repeated_ids[:5]
            )
            more = f" and {len(repeated_ids) - 5} more" if len(repeated_ids) > 5 else ""
            structure.notes.append(
                f"{len(repeated_ids)} residue identifier(s) appear in more than one run "
                f"of atom records ({examples}{more}). The atoms were kept and treated as "
                f"separate residues rather than merged or dropped, but this usually "
                f"means the input file's records are out of order."
            )

        structure.validate()
        return structure
