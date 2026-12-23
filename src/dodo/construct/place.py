"""Reposition folded domains so linker IDRs can adopt their predicted dimensions.

This is step 3 of DODO's algorithm, and it is the step that makes the whole thing work.

AlphaFold places folded domains at whatever separation its prediction happened to produce,
which for a long disordered linker is essentially arbitrary. If a linker's predicted end-to-end
distance is 100 A and AlphaFold left its flanking domains 300 A apart, then rebuilding the
linker *in place* can only produce a stretched rod -- the chain is forced to span a distance its
sequence says it should not. The fix is not a better linker builder. It is to **move the
domains** so their separation matches the prediction, and only then build the linker.

What moves, and what moves together
-----------------------------------
Folded-domain atoms are **never rebuilt**. They come from AlphaFold (or a crystal structure) and
are trusted. A domain only ever moves as part of a **rigid unit** -- see
:mod:`dodo.construct.assembly` -- and a unit moves as one rigid body or not at all.

That indirection is the whole complex story. On a single chain every folded domain is its own
unit and this module does exactly what it always did. In a complex the domains that pack against
each other are one unit, so satisfying a linker prediction can never take an interface apart:
there is no code path that moves one domain of a unit without the others, because every
transform here goes through :meth:`~dodo.construct.assembly.RigidUnit.rotate`, which requires a
common centre of rotation.

Which units can move
--------------------
Only a chain is covalent, so the only thing that relates two units geometrically is a connecting
IDR inside one chain. Units and those linkers form a graph; each connected component is placed
independently, anchored on its earliest unit, and units in different components keep whatever
relative position the input gave them, because nothing in the input says what else it should be.

A consequence worth stating plainly: in a complex where every folded domain packs into one
assembly there is a single unit, no linker crosses between units, and **this module correctly
does nothing**.

Placing one unit
----------------
A unit reached by a single linker is placed the way DODO has always placed a domain: sample a
direction, put the attachment alpha carbon at the predicted separation along it, turn the unit so
its body extends away from the domain it connects back to, perturb, and reject on clash.

A unit reached by two or more linkers cannot be placed by choosing one direction, and in a
complex that is common rather than exotic. Those are placed by projecting each attachment point
onto the sphere its constraint defines and superposing onto the result, iterated -- which
degenerates to a pure translation for one constraint, hits the exact answer for two when one
exists, and returns the least-squares compromise when the constraints cannot all be met. The
same step, swept over a whole component, is what closes a cycle.
"""

from __future__ import annotations

from collections import deque
from collections.abc import Callable
from dataclasses import dataclass, field, replace
from itertools import pairwise

import numpy as np
from scipy.spatial import cKDTree

from ..constants import (
    CA_CLASH_DISTANCE,
    DEFAULT_MODE,
    MAX_FD_PLACEMENT_ATTEMPTS,
    MAX_UNIT_RELAX_ITERATIONS,
    MAX_UNIT_RELAX_SWEEPS,
    MIN_IDR_LENGTH,
    UNIT_PLACEMENT_TOLERANCE,
)
from ..engines.walk import max_reach, min_reach
from ..exceptions import BuildError, GeometryError
from ..geometry.transforms import rotation_between_vectors, superpose
from ..structure import Chain, Domain, DomainKind, Structure
from . import seams
from .assembly import Assembly, Interface, RigidUnit, _rigid_drift, find_rigid_units
from .dimensions import DimensionTarget, target_dimensions

__all__ = [
    "DomainPlacement",
    "LinkerOutcome",
    "PlacementReport",
    "UnitPlacement",
    "reposition_folded_domains",
    "verify_rigid",
]

#: Maximum random perturbation applied to the "face the neighbour" orientation, in degrees.
#:
#: CHOICE. Large enough that repeated runs explore genuinely different arrangements, small
#: enough that the perturbation does not undo the facing constraint it perturbs. v1 used fully
#: random directions and the author noted that worked better than being clever about the
#: system's centre -- this keeps most of that freedom while still preferring sane linker routes.
PERTURBATION_DEGREES = 60.0


#: What a line of the report says of a linker that was lengthened: by how much, and why.
_LENGTHENED = "lengthened by {by:.0f} A to place a rigid unit clear of its neighbours"


@dataclass(frozen=True, slots=True)
class DomainPlacement:
    """Where one folded domain ended up, and against what target."""

    chain_id: str
    #: 1-based inclusive residue range, as a user reads it off a PDB file.
    residues: tuple[int, int]
    moved: bool
    #: Target anchor separation in Angstroms, from the linker's predicted dimensions. ``None``
    #: when this domain carries no linker of its own -- which happens when it moved as part of a
    #: multi-domain rigid unit that some *other* domain's linker positioned.
    target_separation: float | None = None
    achieved_separation: float | None = None
    attempts: int = 0
    clashing: bool = False
    reason: str | None = None
    #: Index of the rigid unit this domain belongs to.
    unit: int = 0
    #: How far, in Angstroms, the linker behind :attr:`target_separation` was lengthened past
    #: that target so that a rigid unit it holds could be placed clear of its neighbours (see
    #: :attr:`LinkerOutcome.lengthened`). Zero when it was not, which is the ordinary case.
    lengthened: float = 0.0

    def __str__(self) -> str:
        where = f"chain {self.chain_id} FD {self.residues[0]}-{self.residues[1]}"
        if not self.moved:
            return f"{where}: held in place ({self.reason})"
        detail = ""
        if self.target_separation is not None and self.achieved_separation is not None:
            detail = (
                f", anchor separation {self.achieved_separation:.1f} A "
                f"against a {self.target_separation:.1f} A target"
            )
            if self.lengthened:
                detail += f" (its linker was {_LENGTHENED.format(by=self.lengthened)})"
        elif self.reason:
            detail = f", {self.reason}"
        flag = " [CLASHING]" if self.clashing else ""
        return f"{where}: moved in {self.attempts} attempt(s){detail}{flag}"


@dataclass(frozen=True, slots=True)
class UnitPlacement:
    """What happened to one rigid unit."""

    index: int
    chains: tuple[str, ...]
    domains: tuple[str, ...]
    n_atoms: int
    moved: bool
    reason: str | None = None
    attempts: int = 0
    clashing: bool = False
    #: Atoms of this unit within the clash distance of another unit's -- plus one for each site
    #: where a residue is about to be pinned against this unit that another unit's atoms have
    #: blocked, which is a residue with nowhere to go (see ``_PinSites``).
    clashing_atoms: int = 0
    #: Worst ``|achieved - target|`` over the linkers that positioned this unit, in Angstroms.
    worst_residual: float | None = None
    n_constraints: int = 0
    #: How far, in Angstroms, the linkers holding this unit were lengthened past their targets
    #: to place it clear of its neighbours (:func:`_ease_off`). Zero when they were not. The
    #: same thing is said in words in :attr:`reason`; each linker's own share is
    #: :attr:`LinkerOutcome.lengthened`.
    lengthened: float = 0.0

    def __str__(self) -> str:
        what = (
            f"unit {self.index} ({len(self.domains)} domain(s) over "
            f"chain(s) {', '.join(self.chains)}, {self.n_atoms} atoms)"
        )
        if not self.moved:
            return f"{what}: held in place ({self.reason})"
        detail = f" against {self.n_constraints} linker constraint(s)"
        if self.worst_residual is not None:
            detail += f", worst error {self.worst_residual:.2f} A"
        if self.lengthened:
            detail += (
                f"; its linkers were lengthened by {self.lengthened:.0f} A, because it could "
                f"not be placed clear of its neighbours with them at their target lengths"
            )
        flag = f" [CLASHING: {self.clashing_atoms} atoms]" if self.clashing else ""
        return f"{what}: moved in {self.attempts} attempt(s){detail}{flag}"


@dataclass(frozen=True, slots=True)
class LinkerOutcome:
    """One connecting IDR's span: what was predicted, and what the geometry actually allows."""

    chain_id: str
    #: 1-based inclusive residue range of the linker itself.
    residues: tuple[int, int]
    n_residues: int
    target: float
    achieved: float
    #: True when both flanking domains are in the same rigid unit, so the span was not ours to
    #: set. The prediction is reported anyway: a large disagreement is real information about the
    #: input, and hiding it would misrepresent what DODO did.
    dictated: bool
    #: True when the span exceeds what this many residues can physically bridge, so the region
    #: cannot be built at all.
    unbridgeable: bool
    ceiling: float
    #: How far, in Angstroms, this linker's target was lengthened so that a rigid unit it holds
    #: could be placed clear of its neighbours -- a unit held by two or more linkers that no
    #: arrangement at their target lengths kept out of contact (:func:`_ease_off`). Zero when
    #: it was not. :attr:`target` stays the PREDICTED span, so ``achieved - target`` is what
    #: the lengthening cost.
    lengthened: float = 0.0

    def __str__(self) -> str:
        where = f"chain {self.chain_id} linker {self.residues[0]}-{self.residues[1]}"
        if self.unbridgeable:
            return (
                f"{where}: UNBRIDGEABLE -- its flanking domains are {self.achieved:.1f} A apart "
                f"but {self.n_residues} residue(s) span at most {self.ceiling:.1f} A"
            )
        if self.dictated:
            return (
                f"{where}: span {self.achieved:.1f} A, dictated by the complex "
                f"(both flanking domains are in one rigid unit); predicted {self.target:.1f} A"
            )
        said = f"{where}: span {self.achieved:.1f} A against a {self.target:.1f} A target"
        return f"{said} ({_LENGTHENED.format(by=self.lengthened)})" if self.lengthened else said


@dataclass(slots=True)
class PlacementReport:
    """Outcome of repositioning every folded domain in a structure."""

    placements: list[DomainPlacement] = field(default_factory=list)
    units: list[UnitPlacement] = field(default_factory=list)
    linkers: list[LinkerOutcome] = field(default_factory=list)
    interfaces: list[Interface] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    @property
    def moved(self) -> list[DomainPlacement]:
        """Domains that were repositioned."""
        return [p for p in self.placements if p.moved]

    @property
    def clashing(self) -> list[DomainPlacement]:
        """Domains that could not be placed without a clash."""
        return [p for p in self.placements if p.clashing]

    @property
    def rigid_units(self) -> list[UnitPlacement]:
        """Units holding more than one folded domain: the ones locking a complex together."""
        return [u for u in self.units if len(u.domains) > 1]

    @property
    def unbridgeable_linkers(self) -> list[LinkerOutcome]:
        """Linkers whose flanking domains are too far apart to connect."""
        return [linker for linker in self.linkers if linker.unbridgeable]

    @property
    def broken_interfaces(self) -> list[Interface]:
        """Contacts between folded domains that were not locked, and so may have been broken."""
        return [i for i in self.interfaces if not i.preserved]

    @property
    def ok(self) -> bool:
        """True if every moved unit was placed without a clash and every linker can be built."""
        return not self.clashing and not self.unbridgeable_linkers

    def summary(self) -> str:
        """Multi-line human-readable summary."""
        lines = [f"{len(self.moved)}/{len(self.placements)} folded domain(s) repositioned"]
        if self.rigid_units:
            lines.append(
                f"  {len(self.rigid_units)} rigid unit(s) hold more than one folded domain "
                f"and were moved, if at all, as one body:"
            )
            lines += [f"    {u}" for u in self.rigid_units]
        lines += [f"  {p}" for p in self.placements]
        if self.unbridgeable_linkers:
            lines.append(f"  {len(self.unbridgeable_linkers)} unbridgeable linker(s):")
            lines += [f"    {linker}" for linker in self.unbridgeable_linkers]
        lines += [f"  note: {n}" for n in self.notes]
        return "\n".join(lines)


def verify_rigid(before: np.ndarray, after: np.ndarray, *, tolerance: float = 1e-6) -> None:
    """Assert that a set of atoms survived a transform unchanged.

    Folded-domain atoms are never rebuilt, so any transform applied to one must be a rigid
    motion: every internal pairwise distance is preserved. This checks that directly rather than
    trusting the arithmetic, because a subtly non-orthonormal rotation would deform a real
    domain while still looking plausible in a viewer.

    Fits the best proper rigid transform and checks every aligned atom's residual. This is O(n)
    and, unlike centroid radii, cannot accept a non-rigid rearrangement that happens to leave
    every atom the same distance from the centroid.

    **Called on a whole rigid unit, not on one domain.** Rotating each domain of a unit about
    its own centroid preserves every domain's internal geometry perfectly and still takes the
    assembly apart, so a per-domain check would pass on exactly the bug that matters.

    Raises
    ------
    GeometryError
        If the transform was not rigid.
    """
    if before.shape != after.shape:
        raise GeometryError(
            f"Cannot compare geometry: shapes differ, {before.shape} vs {after.shape}."
        )
    if before.shape[0] < 2:
        return
    drift = _rigid_drift(before, after)
    if drift > tolerance:
        raise GeometryError(
            f"A folded domain was deformed rather than moved rigidly: the worst atom's "
            f"distance to the centroid changed by {drift:.3e} A. Folded-domain atoms "
            f"must never be rebuilt or rescaled, only rotated and translated."
        )


def _linker_between(chain: Chain, first: Domain, second: Domain) -> Domain | None:
    """Return the IDR between two folded domains, if they are consecutive with one between."""
    ordered = sorted(chain.domains, key=lambda d: d.span.start)
    starts = [d.span.start for d in ordered]
    try:
        index = starts.index(first.span.start)
    except ValueError:  # pragma: no cover - callers pass domains from this chain
        return None
    if index + 2 >= len(ordered) or ordered[index + 2].span.start != second.span.start:
        return None
    middle = ordered[index + 1]
    return middle if middle.kind is DomainKind.IDR else None


# ----------------------------------------------------------------------------------
# Constraints: one per connecting IDR
# ----------------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class _Constraint:
    """A connecting IDR, as a distance between one atom of each of two rigid units.

    ``lo`` is the domain the linker leaves (so the attachment point is its *exit* alpha carbon)
    and ``hi`` the one it arrives at (its *entry* alpha carbon). Which of the two gets moved
    depends on the traversal order, so both directions have to be expressible.
    """

    chain_id: str
    residues: tuple[int, int]
    n_residues: int
    lo: Domain
    hi: Domain
    lo_unit: int
    hi_unit: int
    target: float
    ceiling: float
    floor: float
    #: Atom indices of the two attachment alpha carbons -- ``lo``'s exit and ``hi``'s entry.
    #:
    #: Looked up once, when the constraint is made, because the placement loop reads these two
    #: atoms thousands of times and :attr:`Structure.ca_xyz` rebuilds the alpha-carbon index of
    #: the WHOLE structure on every access. MEASURED on a three-chain complex: 4,473 such reads
    #: were 5.6% of the rebuild, and placement ran 2.2x faster reading the atom directly, with
    #: bit-identical coordinates. Atom order never changes while units are being placed.
    lo_atom: int
    hi_atom: int

    @property
    def inter_unit(self) -> bool:
        return self.lo_unit != self.hi_unit

    def point_lo(self, structure: Structure) -> np.ndarray:
        point: np.ndarray = structure.xyz[self.lo_atom].copy()
        return point

    def point_hi(self, structure: Structure) -> np.ndarray:
        point: np.ndarray = structure.xyz[self.hi_atom].copy()
        return point

    def separation(self, structure: Structure) -> float:
        return float(np.linalg.norm(self.point_hi(structure) - self.point_lo(structure)))

    def other_unit(self, unit_index: int) -> int:
        return self.hi_unit if unit_index == self.lo_unit else self.lo_unit

    def attachment(self, structure: Structure, unit_index: int) -> np.ndarray:
        """Where the linker attaches to the unit being moved."""
        return self.point_lo(structure) if unit_index == self.lo_unit else self.point_hi(structure)

    def anchor(self, structure: Structure, unit_index: int) -> np.ndarray:
        """Where the linker attaches to the *other* unit, which is not being moved."""
        return self.point_hi(structure) if unit_index == self.lo_unit else self.point_lo(structure)

    def attached_domain(self, unit_index: int) -> Domain:
        return self.lo if unit_index == self.lo_unit else self.hi


def _constraints(
    structure: Structure,
    assembly: Assembly,
    *,
    mode: str,
    on_linker_done: Callable[[int], None] | None = None,
) -> list[_Constraint]:
    """One constraint per connecting IDR between two folded domains, in structure order.

    Each one costs a dimension prediction, and on a large assembly that is the slowest thing
    this module does -- measured on the 808-chain nuclear pore, 68 s, against under a second for
    the placement itself. Hence the callback: without it the stage shows "0/1 units" and sits
    there, which is the frozen line a progress indicator exists to prevent.
    """
    constraints: list[_Constraint] = []
    ca_atom: np.ndarray | None = None
    for chain in structure.chains:
        folded = [
            d
            for d in sorted(chain.domains, key=lambda d: d.span.start)
            if d.kind is DomainKind.FOLDED
        ]
        for previous, current in pairwise(folded):
            linker = _linker_between(chain, previous, current)
            if linker is None:
                # No IDR between them: either they are covalently adjacent or the tiling put
                # something else there. Either way there is no linker to satisfy, and
                # find_rigid_units has already put covalently adjacent domains in one unit.
                continue
            n = len(linker.span)
            target: DimensionTarget = target_dimensions(linker.sequence, mode=mode)
            ceiling = max_reach(n + 1)
            floor = min_reach(n + 1)
            if ca_atom is None:
                ca_atom = structure.ca_indices
            constraints.append(
                _Constraint(
                    chain_id=chain.chain_id,
                    residues=(
                        int(structure.residue_number[linker.span.start]),
                        int(structure.residue_number[linker.span.stop - 1]),
                    ),
                    n_residues=n,
                    lo=previous,
                    hi=current,
                    lo_unit=assembly.unit_of(previous).index,
                    hi_unit=assembly.unit_of(current).index,
                    # A target above the reach of this many bonds is unreachable at any
                    # conformation, so aiming at it would place the domains where the linker
                    # cannot follow. dimensions clamps to 0.95 * contour_length, which is a
                    # slightly different (and looser) bound than the pseudo-angle reach.
                    #
                    # And a target below what they can contract to puts the two attachment
                    # carbons on top of each other. The target is the linker's OWN end-to-end
                    # distance, which spans two bonds fewer than the anchors do, so for a one-
                    # or two-residue linker it is legitimately under the anchors' floor --
                    # measured before this bound was applied: a 2-residue linker placed its
                    # flanking domains 1.50 A apart, both units clashing.
                    target=max(min(target.end_to_end, ceiling), floor),
                    ceiling=ceiling,
                    floor=floor,
                    lo_atom=int(ca_atom[previous.span.stop - 1]),
                    hi_atom=int(ca_atom[current.span.start]),
                )
            )
            if on_linker_done is not None:
                on_linker_done(1)
    return constraints


# ----------------------------------------------------------------------------------
# Moving a unit
# ----------------------------------------------------------------------------------


def _snapshot(unit: RigidUnit) -> list[np.ndarray]:
    return unit.snapshot()


def _restore(unit: RigidUnit, snapshot: list[np.ndarray]) -> None:
    unit.restore(snapshot)


def _apply_transform(unit: RigidUnit, rotation: np.ndarray, translation: np.ndarray) -> None:
    """Apply ``coords @ R.T + t`` to a whole unit, rotating about its centroid.

    Mathematically identical to rotating about the origin and translating, but done about the
    centroid so the arithmetic stays conditioned: an assembly can sit a thousand Angstroms from
    the origin, and rotating there throws away significant digits for no reason.
    """
    centre = unit.centroid()
    unit.rotate(rotation, about=centre)
    unit.translate(translation + rotation @ centre - centre)


def _orient_away_from(
    structure: Structure,
    unit: RigidUnit,
    *,
    attachment: np.ndarray,
    from_point: np.ndarray,
    rng: np.random.Generator,
    perturb: bool,
) -> None:
    """Rotate ``unit`` in place so its body extends away from ``from_point``.

    The construction: the vector from the attachment alpha carbon to the unit's centroid should
    point in the same direction as the vector from ``from_point`` to that alpha carbon. Then the
    attachment point is the closest part of the unit to the one it connects back to, and the
    linker arrives at the near face rather than having to wrap around to a far one.

    Rotation is about the attachment point, so it stays put and a subsequent translation can
    place it exactly.
    """
    centroid = unit.centroid()
    body = centroid - attachment
    if float(np.linalg.norm(body)) < 1e-9:
        # A single-residue unit has no body direction to align. Nothing to orient.
        return
    approach = attachment - np.asarray(from_point, dtype=np.float64)
    if float(np.linalg.norm(approach)) < 1e-9:
        # The attachment sits on the other unit's own attachment point; any orientation is as
        # good as another.
        return

    unit.rotate(rotation_between_vectors(body, approach), about=attachment)

    if perturb:
        # A small random rotation about the attachment point, so repeated runs differ without
        # abandoning the facing constraint just established.
        axis = rng.normal(size=3)
        axis /= np.linalg.norm(axis)
        angle = np.deg2rad(rng.uniform(-PERTURBATION_DEGREES, PERTURBATION_DEGREES))
        from ..geometry.transforms import rotation_from_axis_angle

        unit.rotate(rotation_from_axis_angle(axis, float(angle)), about=attachment)


def _place_at_separation(
    unit: RigidUnit,
    attachment: np.ndarray,
    *,
    from_point: np.ndarray,
    separation: float,
    direction: np.ndarray,
) -> None:
    """Translate ``unit`` so its attachment CA sits ``separation`` A from ``from_point``."""
    unit_vector = np.asarray(direction, dtype=np.float64)
    norm = float(np.linalg.norm(unit_vector))
    if norm < 1e-9:
        raise GeometryError("Cannot place a unit along a zero-length direction.")
    wanted = np.asarray(from_point, dtype=np.float64) + (unit_vector / norm) * separation
    unit.translate(wanted - attachment)


def _clash_count(unit: RigidUnit, obstacles: cKDTree | None, cutoff: float) -> int:
    """Atoms of ``unit`` within ``cutoff`` of an already-placed atom.

    Queries a tree built once per placement rather than going through
    :meth:`Structure.clash_mask`, which rebuilds its index on every call. Measured on a
    61,511-atom assembly with 50,000 obstacle atoms and a 3,000-atom query: 7.6 ms per call
    against 0.69 ms with the tree already built, so at the 500-attempt budget this is the
    difference between 3.8 s and 0.35 s for a single unit. Identical semantics -- both count a
    query atom as clashing when any obstacle lies at or within the cutoff.
    """
    if obstacles is None:
        return 0
    lengths = obstacles.query_ball_point(unit.xyz, cutoff, return_length=True)
    return int(np.count_nonzero(lengths))


# ----------------------------------------------------------------------------------
# Pin sites: where residues are about to be placed against each unit
# ----------------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class _PinSites:
    """Where the residues bonded to one rigid unit are about to be pinned, carried with the unit.

    The pipeline does not sample the end residue of a rebuilt region: it PLACES it from the
    folded residue it is bonded to (:mod:`dodo.construct.seams`) -- exactly, after such a
    residue; on the small circle its N and CA allow, before one. Those positions are rigidly
    attached to the folded domain, so they are known while the domains are still being
    arranged, and an arrangement that puts another unit on one of them leaves the region no
    choice but to be pinned into that unit. MEASURED before placement knew about them, over 315
    rebuilds of nine structures in seven modes: 12 of 3,115 regions had an end residue pinned
    inside the clash distance of another unit's atoms, all in the two compact modes, six of
    them under 2.5 A and the worst 0.81 A.

    A *site* is one residue about to be pinned, and has one or more *options*: the single
    dictated position, or each point of the circle that the unit's own atoms leave open. An
    option is a handful of points -- the atoms that position dictates. An option is lost when a
    foreign atom is within the clash distance of any of its points, and a site is BLOCKED when
    it has no option left. A blocked site counts toward a unit's clashes exactly as an atom
    does.

    Only the seams of disordered regions are tracked. A loop's seams lie inside its own folded
    domain, whose atoms -- the loop's input atoms among them -- already keep other units out.
    """

    unit: int
    #: Three atoms of the unit that are not collinear: the frame its sites are stored in. The
    #: unit only ever moves rigidly, so the sites are wherever these three atoms put them.
    frame: tuple[int, int, int]
    #: ``(k, 3)`` site points in that frame.
    local: np.ndarray
    #: ``(k,)`` which option each point belongs to.
    option: np.ndarray
    #: ``(n_options,)`` which site each option belongs to.
    site: np.ndarray
    n_sites: int

    def points(self, xyz: np.ndarray) -> np.ndarray:
        """Return the site points where the unit is now, ``(k, 3)``."""
        origin, axes = _frame_of(xyz[list(self.frame)])
        world: np.ndarray = origin + self.local @ axes
        return world

    def blocked(self, hit: np.ndarray) -> int:
        """Count the sites left with no option, given which points have a foreign atom close."""
        lost = np.bincount(self.option, weights=hit, minlength=self.site.size) > 0
        left = np.bincount(self.site, weights=~lost, minlength=self.n_sites)
        return int(np.count_nonzero(left == 0))


def _frame_of(three: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return an origin and a right-handed orthonormal frame (rows) from three points."""
    origin = three[0]
    first = three[1] - origin
    first = first / np.linalg.norm(first)
    normal = np.cross(first, three[2] - origin)
    normal = normal / np.linalg.norm(normal)
    return origin, np.array([first, np.cross(normal, first), normal])


def _frame_atoms(xyz: np.ndarray, atoms: np.ndarray) -> tuple[int, int, int] | None:
    """Pick three well-separated, non-collinear atoms out of ``atoms``, or ``None``."""
    if atoms.size < 3:
        return None
    coords = xyz[atoms]
    second = int(np.linalg.norm(coords - coords[0], axis=1).argmax())
    along = coords[second] - coords[0]
    length = float(np.linalg.norm(along))
    if length < 1e-6:
        return None
    offset = coords - coords[0]
    away = np.linalg.norm(offset - np.outer(offset @ along, along) / length**2, axis=1)
    third = int(away.argmax())
    if float(away[third]) < 1e-3:
        return None
    return int(atoms[0]), int(atoms[second]), int(atoms[third])


def _named_atoms(structure: Structure, residue: int) -> dict[str, np.ndarray]:
    """Backbone atoms of one residue by name, as far as the input has them."""
    atoms = structure.atom_slice_for_residues(residue, residue + 1)
    found: dict[str, np.ndarray] = {}
    for index in range(atoms.start, atoms.stop):
        name = str(structure.atom_name[index])
        if name in ("N", "CA", "C", "O") and name not in found:
            found[name] = structure.xyz[index]
    return found


def _pin_sites(structure: Structure, assembly: Assembly, *, cutoff: float) -> dict[int, _PinSites]:
    """Work out every unit's pin sites, at the coordinates the structure has now.

    One site per end of a disordered region that is going to be rebuilt and is bonded to a
    residue with the atoms to pin against: CA, C and O for the residue before the region, N and
    CA for the one after -- the same conditions, and the same 72-point circle, as the pipeline's
    own (:func:`dodo.construct.seams.enumerate_circle` at its default step). A region that
    rides along with a unit as a passenger keeps its input coordinates and has no sites.

    Points of a circle that the unit's OWN atoms already sit on are not options: the pipeline
    will not draw them, so another unit covering the rest of the circle blocks it. If the unit
    leaves none open the site is dropped -- that is the input's geometry, and nothing placement
    does can change it.
    """
    owner = np.full(structure.n_atoms, -1, dtype=np.int64)
    kept: set[int] = set()
    for member in assembly.units:
        owner[member.atom_mask] = member.index
        kept.update(passenger.span.start for passenger in member.passengers)
    ca_atom = structure.ca_indices
    # Per unit: the points of each option, and which site each option belongs to.
    options: dict[int, list[np.ndarray]] = {}
    site_of: dict[int, list[int]] = {}
    n_sites: dict[int, int] = {}
    members: dict[int, np.ndarray] = {}

    def add(unit: int, offered: list[np.ndarray]) -> None:
        if not offered:
            return
        site = n_sites.get(unit, 0)
        n_sites[unit] = site + 1
        options.setdefault(unit, []).extend(offered)
        site_of.setdefault(unit, []).extend([site] * len(offered))

    for chain in structure.chains:
        for domain in chain.domains:
            if domain.kind is not DomainKind.IDR or domain.span.start in kept:
                continue
            before, after = domain.span.n_anchor, domain.span.c_anchor
            if before is not None and owner[ca_atom[before]] >= 0:
                atoms = _named_atoms(structure, before)
                if {"CA", "C", "O"} <= atoms.keys():
                    try:
                        dictated = seams.after_anchor(atoms["CA"], atoms["C"], atoms["O"])
                    except GeometryError:
                        dictated = None
                    if dictated is not None:
                        add(int(owner[ca_atom[before]]), [np.array([dictated.n, dictated.ca])])
            if after is not None and owner[ca_atom[after]] >= 0:
                atoms = _named_atoms(structure, after)
                if {"N", "CA"} <= atoms.keys():
                    try:
                        circle = seams.enumerate_circle(atoms["N"], atoms["CA"], atoms.get("C"))
                    except GeometryError:
                        continue
                    unit = int(owner[ca_atom[after]])
                    # Each point of the circle with the C and O it dictates: (72, 3 atoms, 3).
                    alternatives = np.stack([circle.ca, circle.c, circle.o], axis=1)
                    # The unit's own atoms that could reach any of them, less the residue the
                    # circle is drawn about. Every point is about a virtual bond from that
                    # residue's alpha carbon, so only atoms within that plus the cutoff
                    # matter -- a few dozen, not the unit.
                    if unit not in members:
                        members[unit] = np.flatnonzero(owner == unit)
                    theirs = members[unit]
                    residue = structure.atom_slice_for_residues(after, after + 1)
                    theirs = theirs[(theirs < residue.start) | (theirs >= residue.stop)]
                    close = structure.xyz[theirs]
                    spread = np.linalg.norm(alternatives.reshape(-1, 3) - atoms["CA"], axis=1)
                    reach = float(spread.max()) + cutoff
                    close = close[np.linalg.norm(close - atoms["CA"], axis=1) <= reach]
                    if close.shape[0]:
                        gaps = np.linalg.norm(
                            alternatives.reshape(-1, 1, 3) - close[None, :, :], axis=2
                        )
                        covered = (gaps <= cutoff).any(axis=1).reshape(-1, 3).any(axis=1)
                        alternatives = alternatives[~covered]
                    add(unit, list(alternatives))

    found: dict[int, _PinSites] = {}
    for unit_index, offered in options.items():
        if unit_index not in members:
            members[unit_index] = np.flatnonzero(owner == unit_index)
        frame = _frame_atoms(structure.xyz, members[unit_index])
        if frame is None:
            continue
        origin, axes = _frame_of(structure.xyz[list(frame)])
        points = np.concatenate(offered, axis=0)
        found[unit_index] = _PinSites(
            unit=unit_index,
            frame=frame,
            local=(points - origin) @ axes.T,
            option=np.repeat(np.arange(len(offered)), [len(a) for a in offered]),
            site=np.asarray(site_of[unit_index], dtype=np.int64),
            n_sites=n_sites[unit_index],
        )
    return found


class _PinWatch:
    """Counts the pin sites an arrangement blocks, for one unit being placed at a time.

    Two directions, because a site belongs to one unit and is blocked by another's atoms: the
    unit being placed can have its own sites covered by what is already there, and it can cover
    the sites of what is already there. Both are counted against the unit being placed, since
    that is the one with somewhere else to go.

    The units already in place do not move while another is being placed, so which of their
    site points are already lost to each other is carried from one placement to the next
    (:meth:`start`, :meth:`settle`) and each attempt costs two tree queries
    (:meth:`conflicts`).
    """

    def __init__(self, structure: Structure, sites: dict[int, _PinSites], cutoff: float) -> None:
        self._structure = structure
        self._sites = sites
        self._cutoff = cutoff
        #: Per placed unit with sites: where its site points are, and which are already lost
        #: to atoms of another placed unit.
        self._cloud: dict[int, np.ndarray] = {}
        self._lost: dict[int, np.ndarray] = {}
        self._order: list[int] = []
        self._offsets: np.ndarray = np.zeros(1, dtype=np.int64)
        self._tree: cKDTree | None = None
        #: The box the placed site points fit in, padded by the cutoff: an atom outside it is
        #: within reach of none of them, which is nearly every atom on nearly every attempt.
        self._low = np.zeros(3)
        self._high = np.zeros(3)

    def __bool__(self) -> bool:
        return bool(self._sites)

    def start(self, placed: list[RigidUnit], obstacles: cKDTree | None) -> None:
        """Take stock of units that are in place from the outset; ``obstacles`` holds them all."""
        self._cloud.clear()
        self._lost.clear()
        for unit in placed:
            sites = self._sites.get(unit.index)
            if sites is None:
                continue
            cloud = sites.points(self._structure.xyz)
            self._cloud[unit.index] = cloud
            if obstacles is None or len(placed) == 1:
                # Nothing else is in place, so nothing foreign can be near.
                self._lost[unit.index] = np.zeros(cloud.shape[0], dtype=bool)
                continue
            # Everything near, less the unit's own atoms: its own are not foreign, and the
            # options they cover were never offered.
            everything = obstacles.query_ball_point(cloud, self._cutoff, return_length=True)
            own = cKDTree(unit.xyz).query_ball_point(cloud, self._cutoff, return_length=True)
            self._lost[unit.index] = everything > own
        self._index()

    def _index(self) -> None:
        self._order = sorted(self._cloud)
        sizes = [self._cloud[k].shape[0] for k in self._order]
        self._offsets = np.concatenate([[0], np.cumsum(sizes)]).astype(np.int64)
        self._tree = None
        if self._order:
            cloud = np.concatenate([self._cloud[k] for k in self._order], axis=0)
            self._tree = cKDTree(cloud)
            self._low = cloud.min(axis=0) - self._cutoff
            self._high = cloud.max(axis=0) + self._cutoff

    def _covered(self, unit: RigidUnit) -> dict[int, np.ndarray]:
        """Placed site points ``unit``'s atoms are within reach of, per unit they belong to."""
        if self._tree is None:
            return {}
        atoms = unit.xyz
        atoms = atoms[np.all((atoms >= self._low) & (atoms <= self._high), axis=1)]
        if atoms.shape[0] == 0:
            return {}
        touching = self._tree.query_ball_point(atoms, self._cutoff, return_length=True) > 0
        if not touching.any():
            return {}
        hit = np.zeros(int(self._offsets[-1]), dtype=bool)
        for points in self._tree.query_ball_point(atoms[touching], self._cutoff):
            hit[points] = True
        return {
            k: hit[self._offsets[row] : self._offsets[row + 1]]
            for row, k in enumerate(self._order)
            if hit[self._offsets[row] : self._offsets[row + 1]].any()
        }

    def conflicts(self, unit: RigidUnit, obstacles: cKDTree | None) -> int:
        """Sites blocked because of where ``unit`` is now: its own, and those it covers."""
        count = 0
        own = self._sites.get(unit.index)
        if own is not None and obstacles is not None:
            near = obstacles.query_ball_point(
                own.points(self._structure.xyz), self._cutoff, return_length=True
            )
            count += own.blocked(near > 0)
        for k, hit in self._covered(unit).items():
            sites = self._sites[k]
            count += sites.blocked(self._lost[k] | hit) - sites.blocked(self._lost[k])
        return count

    def settle(self, unit: RigidUnit, obstacles: cKDTree | None) -> None:
        """Record that ``unit`` is now in place, where it is; ``obstacles`` is what it joined."""
        for k, hit in self._covered(unit).items():
            self._lost[k] = self._lost[k] | hit
        own = self._sites.get(unit.index)
        if own is not None:
            cloud = own.points(self._structure.xyz)
            self._cloud[unit.index] = cloud
            self._lost[unit.index] = (
                obstacles.query_ball_point(cloud, self._cutoff, return_length=True) > 0
                if obstacles is not None
                else np.zeros(cloud.shape[0], dtype=bool)
            )
        self._index()


def _place_one_constraint(
    structure: Structure,
    unit: RigidUnit,
    constraint: _Constraint,
    *,
    rng: np.random.Generator,
    perturb: bool,
    obstacles: cKDTree | None,
    max_attempts: int,
    clash_distance: float,
    pins: _PinWatch | None = None,
) -> tuple[int, int]:
    """Place a unit held by exactly one linker. Returns ``(attempts, clashing_atoms)``.

    ``clashing_atoms`` counts a blocked pin site as an atom: see :class:`_PinSites`.

    This is DODO's original folded-domain placement, generalised from a domain to a unit, and it
    is kept in that exact shape on purpose: for a single chain every unit holds one domain, so
    this path draws the same random numbers in the same order as before rigid units existed and
    the output is byte-identical. The regression suite asserts that.
    """
    from_point = constraint.anchor(structure, unit.index)
    separation = constraint.target
    before = _snapshot(unit)

    best_arrangement: list[np.ndarray] | None = None
    best_clash_count = np.inf
    attempts = 0

    for attempt in range(1, max_attempts + 1):
        attempts = attempt
        # Restore, then re-place: each attempt is independent, so a rejected orientation cannot
        # bias the next one.
        _restore(unit, before)

        direction = rng.normal(size=3)
        if float(np.linalg.norm(direction)) < 1e-9:
            continue
        attachment = constraint.attachment(structure, unit.index)
        _place_at_separation(
            unit, attachment, from_point=from_point, separation=separation, direction=direction
        )
        _orient_away_from(
            structure,
            unit,
            attachment=constraint.attachment(structure, unit.index),
            from_point=from_point,
            rng=rng,
            perturb=perturb,
        )
        # Orientation rotates about the attachment CA, which the translation had already
        # positioned, so the separation still holds. Re-place anyway: the rotation is about a
        # point that itself came from the pre-rotation geometry, and re-placing costs nothing
        # while removing any doubt.
        attachment = constraint.attachment(structure, unit.index)
        _place_at_separation(
            unit,
            attachment,
            from_point=from_point,
            separation=separation,
            direction=attachment - from_point,
        )

        clash_count = _clash_count(unit, obstacles, clash_distance)
        if pins:
            clash_count += pins.conflicts(unit, obstacles)
        if clash_count == 0:
            return attempts, 0
        if clash_count < best_clash_count:
            best_clash_count = clash_count
            best_arrangement = _snapshot(unit)

    # Exhausted attempts. Put back the least-bad arrangement rather than leaving whatever the
    # final attempt happened to produce, and report the clash instead of hiding it.
    #
    # The arrangement itself, from a snapshot. This used to keep only the DIRECTION of the best
    # attempt and rebuild from it without the random perturbation that attempt had been scored
    # with -- so what was left was a different orientation from the one counted, and usually a
    # worse one: measured on a crowded synthetic neighbourhood, 199 clashing atoms scored and
    # 257 left, 251 scored and 353 left.
    if best_arrangement is not None:
        _restore(unit, best_arrangement)
    return attempts, int(best_clash_count) if best_arrangement is not None else 0


def _relax_unit(
    structure: Structure,
    unit: RigidUnit,
    constraints: list[_Constraint],
    *,
    tolerance: float = UNIT_PLACEMENT_TOLERANCE,
    max_iterations: int = MAX_UNIT_RELAX_ITERATIONS,
) -> float:
    """Move one unit to satisfy several distance constraints at once. Returns the worst error.

    Alternating projection. Each constraint says the attachment point must lie on a sphere; the
    projection step moves each point to the nearest point of its own sphere, and the superposition
    step finds the single rigid motion that comes closest to hitting all of those at once. Repeat.

    Why this rather than an optimiser: it needs no gradients or step sizes, it is rigid by
    construction (the only thing ever applied is a proper rotation plus a translation), and it
    degenerates correctly at every constraint count -- a pure translation onto the sphere for one,
    the exact answer for two whenever one exists, and the least-squares compromise for three or
    more, which is the honest answer to an over-determined system.
    """
    if not constraints:
        return 0.0
    anchors = np.empty((len(constraints), 3), dtype=np.float64)
    targets = np.empty(len(constraints), dtype=np.float64)
    for k, constraint in enumerate(constraints):
        anchors[k] = constraint.anchor(structure, unit.index)
        targets[k] = constraint.target

    worst = np.inf
    for _ in range(max_iterations):
        points = np.array(
            [c.attachment(structure, unit.index) for c in constraints], dtype=np.float64
        )
        offsets = points - anchors
        norms = np.linalg.norm(offsets, axis=1)
        worst = float(np.abs(norms - targets).max())
        if worst <= tolerance:
            return worst
        # An attachment sitting exactly on its anchor gives no direction to project along. Use
        # the direction from the anchor to the unit's centroid, which is always defined for a
        # unit with more than one atom and is the sensible way to push the unit out.
        fallback = unit.centroid() - anchors
        fallback_norms = np.linalg.norm(fallback, axis=1)
        directions = np.where(
            norms[:, None] > 1e-9,
            offsets / np.maximum(norms, 1e-12)[:, None],
            np.where(
                fallback_norms[:, None] > 1e-9,
                fallback / np.maximum(fallback_norms, 1e-12)[:, None],
                np.array([1.0, 0.0, 0.0]),
            ),
        )
        wanted = anchors + directions * targets[:, None]
        rotation, translation = superpose(points, wanted)
        _apply_transform(unit, rotation, translation)
    return worst


def _place_multi_constraint(
    structure: Structure,
    unit: RigidUnit,
    constraints: list[_Constraint],
    *,
    rng: np.random.Generator,
    perturb: bool,
    obstacles: cKDTree | None,
    max_attempts: int,
    clash_distance: float,
    tolerance: float,
    pins: _PinWatch | None = None,
) -> tuple[int, int, float, float]:
    """Place a unit held by two or more linkers.

    Returns ``(attempts, clashing_atoms, residual, eased)``. ``clashing_atoms`` counts a blocked
    pin site as an atom (see :class:`_PinSites`); ``eased`` is how far, in Angstroms, the
    linkers had to be lengthened past their targets to get the unit clear (see
    :func:`_ease_off`), and zero when they were not.

    Each attempt seeds the relaxation from a fresh single-constraint placement, so the restarts
    explore genuinely different basins rather than re-converging on the one the first draw found.
    The budget is spent on restarts because the relaxation itself is deterministic: once started,
    it goes where the constraints send it.
    """
    before = _snapshot(unit)
    best: tuple[float, float, list[np.ndarray]] | None = None
    attempts = 0
    # Fewer restarts than the single-constraint budget: each one runs a full relaxation, and a
    # unit pinned by two or more linkers has far less freedom to explore in the first place.
    restarts = max(1, max_attempts // 25)

    for attempt in range(1, restarts + 1):
        attempts = attempt
        _restore(unit, before)
        _place_one_constraint(
            structure,
            unit,
            constraints[0],
            rng=rng,
            perturb=perturb,
            obstacles=None,  # seeding only; the placement is about to move again
            max_attempts=1,
            clash_distance=clash_distance,
        )
        residual = _relax_unit(structure, unit, constraints, tolerance=tolerance)
        clashes = _clash_count(unit, obstacles, clash_distance)
        if pins:
            clashes += pins.conflicts(unit, obstacles)
        if clashes == 0 and residual <= tolerance:
            return attempts, 0, residual, 0.0
        # Rank on clashes first: a placement that overlaps another chain is wrong in a way that
        # a linker half an Angstrom off its predicted mean is not.
        score = (float(clashes), residual)
        if best is None or score < (best[0], best[1]):
            best = (float(clashes), residual, _snapshot(unit))

    if best is not None:
        _restore(unit, best[2])
        if best[0] > 0:
            eased = _ease_off(
                structure,
                unit,
                constraints,
                obstacles=obstacles,
                clash_distance=clash_distance,
                tolerance=tolerance,
                pins=pins,
                clashes=int(best[0]),
            )
            if eased is not None:
                return attempts, eased[0], eased[1], eased[2]
        return attempts, int(best[0]), best[1], 0.0
    return attempts, 0, 0.0, 0.0


#: Step, in Angstroms, by which :func:`_ease_off` lengthens a unit's linkers, and the most
#: steps it takes.
#:
#: CHOICE. MEASURED on the 14 compact-mode rebuilds where a unit was left in contact (see
#: :func:`_ease_off`): steps of 1, 2 and 4 A clear all of them, leaving the linkers a mean
#: 27.9, 28.2 and 28.6 A from their targets in 13.9, 11.6 and 10.8 s. Two is where a finer step
#: stops buying anything. The cap keeps a unit on a very long linker to as many relaxations as
#: a unit on a short one: past 120 A of room the steps get longer instead of more numerous.
_EASE_OFF_STEP = 2.0
_EASE_OFF_MAX_STEPS = 60


def _ease_off(
    structure: Structure,
    unit: RigidUnit,
    constraints: list[_Constraint],
    *,
    obstacles: cKDTree | None,
    clash_distance: float,
    tolerance: float,
    pins: _PinWatch | None,
    clashes: int,
) -> tuple[int, float, float] | None:
    """Lengthen a unit's linkers, step by step, until it is clear of what is around it.

    For a unit held by two or more linkers that every restart left in contact with something:
    another unit's atoms, or a site where a residue is about to be pinned. Each step relaxes
    the unit against targets a little longer than the last, from the arrangement the restarts
    settled on, and the first step that is clear is kept -- so the linkers end no longer than
    it took. No linker is lengthened past what it can still span.

    This gives up a linker's predicted length to get an arrangement that can exist, which is
    the order of priority the restarts already rank on: a unit inside another is wrong in a
    way that a linker off its predicted mean is not. And a unit held this way that cannot be
    placed clear at its targets is, in practice, one whose linkers were never both free to be
    what was predicted: it closes a cycle of units, and the cycle decides.

    MEASURED over the 90 compact and super_compact rebuilds of nine structures. Fourteen left a
    unit in contact, or a residue pinned into one; in them, before and after:

        ==========================================  =========  ========
        .                                           before     after
        ==========================================  =========  ========
        units in contact (atoms in contact)         29 (3176)  0 (0)
        end residues pinned into another unit       12         0
        rebuilds that are ``ok``                    2          14
        linkers more than 5 A from their target     5 of 62    29 of 62
        mean / largest distance from target (A)     2.1 / 22   28 / 78
        ==========================================  =========  ========

    Unbuilt regions and unbridgeable linkers are 0 before and after. Two things that did NOT
    do this were tried and removed: turning the unit about the line through its two
    attachment points (which keeps both distances; cleared 1 of 11 pin contacts), and sampling
    arrangements that meet both distances exactly (500 per unit; found no clear one).

    Returns ``(clashes, residual, eased)`` for the arrangement it leaves the unit in -- what is
    still in contact, the worst linker's distance from its ORIGINAL target, and how far the
    targets were lengthened -- or ``None`` if nothing it tried was better and the unit was put
    back.
    """

    def count() -> int:
        found = _clash_count(unit, obstacles, clash_distance)
        return found + (pins.conflicts(unit, obstacles) if pins else 0)

    def residual() -> float:
        return max(abs(c.separation(structure) - c.target) for c in constraints)

    # No linker is lengthened past what it can still span, less one step of margin.
    room = max(c.ceiling - _EASE_OFF_STEP - c.target for c in constraints)
    if room < _EASE_OFF_STEP:
        return None
    n_steps = min(int(room // _EASE_OFF_STEP), _EASE_OFF_MAX_STEPS)
    stride = room / n_steps if n_steps == _EASE_OFF_MAX_STEPS else _EASE_OFF_STEP
    start = _snapshot(unit)
    best: tuple[int, list[np.ndarray], float, float] = (clashes, start, residual(), 0.0)
    for k in range(1, n_steps + 1):
        longer = k * stride
        eased = [
            replace(c, target=max(c.target, min(c.target + longer, c.ceiling - _EASE_OFF_STEP)))
            for c in constraints
        ]
        _restore(unit, start)
        _relax_unit(structure, unit, eased, tolerance=tolerance)
        found = count()
        if found < best[0]:
            best = (found, _snapshot(unit), residual(), longer)
            if found == 0:
                break
    if best[0] >= clashes:
        _restore(unit, start)
        return None
    _restore(unit, best[1])
    return best[0], best[2], best[3]


# ----------------------------------------------------------------------------------
# The traversal
# ----------------------------------------------------------------------------------


def _components(n_units: int, constraints: list[_Constraint]) -> list[list[int]]:
    """Group the units into connected components, each sorted, ordered by lowest unit."""
    adjacency: dict[int, set[int]] = {k: set() for k in range(n_units)}
    for constraint in constraints:
        if constraint.inter_unit:
            adjacency[constraint.lo_unit].add(constraint.hi_unit)
            adjacency[constraint.hi_unit].add(constraint.lo_unit)

    seen: set[int] = set()
    components: list[list[int]] = []
    for start in range(n_units):
        if start in seen:
            continue
        stack, group = [start], []
        seen.add(start)
        while stack:
            node = stack.pop()
            group.append(node)
            for neighbour in sorted(adjacency[node]):
                if neighbour not in seen:
                    seen.add(neighbour)
                    stack.append(neighbour)
        components.append(sorted(group))
    return components


def _obstacle_tree(structure: Structure, atom_mask: np.ndarray) -> cKDTree | None:
    if not atom_mask.any():
        return None
    return cKDTree(structure.xyz[atom_mask])


def _unit_clash_count(
    unit: RigidUnit,
    assembly: Assembly,
    cutoff: float,
    *,
    obstacle_mask: np.ndarray | None = None,
) -> int:
    """Count atoms of ``unit`` clashing with atoms in every other folded rigid unit."""
    if obstacle_mask is None:
        obstacles = np.zeros(unit.structure.n_atoms, dtype=bool)
        for other in assembly.units:
            obstacles |= other.atom_mask
    else:
        obstacles = obstacle_mask.copy()
    obstacles[unit.atom_mask] = False
    return _clash_count(unit, _obstacle_tree(unit.structure, obstacles), cutoff)


def _final_clash_counts(
    assembly: Assembly,
    moved: set[int],
    cutoff: float,
    sites: dict[int, _PinSites] | None = None,
) -> dict[int, int]:
    """Atoms of each unit within ``cutoff`` of another unit, counting only contacts DODO made.

    With ``sites``, a unit's pin sites that another unit's atoms have blocked are counted as
    atoms of that unit (see :class:`_PinSites`), on the same terms: only where one of the two
    units moved.

    A contact between two units that were both left where the input had them is input
    geometry, not a clash: chains of a deposited complex routinely approach closer than the
    alpha-carbon clash distance, which is what an interface is. Counting those flagged every
    unit of an untouched structure as clashing and turned ``ok`` False with nothing moved --
    measured on 6kn7 with a raised locking threshold, 7 of 7 units at a displacement of 0.0 A.
    So a pair of units is examined only when at least one of them moved, and when nothing moved
    at all there is nothing to count.

    One KD-tree per unit, built on first use and reused for every neighbour, with a bounding-box
    test to skip the pairs that cannot touch. The count used to build a fresh tree over all
    OTHER units' atoms for each unit in turn, which is quadratic in the number of units:
    measured at 11.6 s for 80 units over 984,176 atoms, against 0.9 s here with the same counts.
    For a handful of units it does the same queries the old count did and costs the same
    (measured 0.99x at 5 units).
    """
    counts = {unit.index: 0 for unit in assembly.units}
    if not moved or len(assembly.units) < 2:
        return counts
    order = [unit.index for unit in assembly.units]
    coords = {unit.index: unit.xyz for unit in assembly.units}
    low = np.array([coords[k].min(axis=0) for k in order]) - cutoff
    high = np.array([coords[k].max(axis=0) for k in order]) + cutoff
    hit = {k: np.zeros(coords[k].shape[0], dtype=bool) for k in order}
    trees: dict[int, cKDTree] = {}
    structure = assembly.units[0].structure
    clouds = {k: site.points(structure.xyz) for k, site in (sites or {}).items() if k in coords}
    lost = {k: np.zeros(cloud.shape[0], dtype=bool) for k, cloud in clouds.items()}

    def tree_for(k: int) -> cKDTree:
        if k not in trees:
            trees[k] = cKDTree(coords[k])
        return trees[k]

    def mark(target: int, other: int, row_other: int) -> None:
        """Flag atoms of ``target`` that have an atom of ``other`` within the cutoff."""
        inside = np.all(
            (coords[target] >= low[row_other]) & (coords[target] <= high[row_other]), axis=1
        )
        if not inside.any():
            return
        lengths = tree_for(other).query_ball_point(
            coords[target][inside], cutoff, return_length=True
        )
        hit[target][np.flatnonzero(inside)[lengths > 0]] = True

    def mark_sites(target: int, other: int, row_other: int) -> None:
        """Flag site points of ``target`` that have an atom of ``other`` within the cutoff."""
        cloud = clouds.get(target)
        if cloud is None:
            return
        inside = np.all((cloud >= low[row_other]) & (cloud <= high[row_other]), axis=1)
        if not inside.any():
            return
        lengths = tree_for(other).query_ball_point(cloud[inside], cutoff, return_length=True)
        lost[target][np.flatnonzero(inside)[lengths > 0]] = True

    for row, first in enumerate(order):
        if first not in moved:
            continue
        # Units whose padded box reaches this one's unpadded box: the only ones in range.
        touching = np.all((low <= high[row] - cutoff) & (high >= low[row] + cutoff), axis=1)
        for other_row in np.flatnonzero(touching):
            second = order[int(other_row)]
            if second == first or (second in moved and second < first):
                continue  # itself, or a moved pair already handled from the other side
            mark(first, second, int(other_row))
            mark(second, first, row)
            mark_sites(first, second, int(other_row))
            mark_sites(second, first, row)
    blocked = {k: (sites or {})[k].blocked(lost[k]) for k in clouds}
    return {k: int(np.count_nonzero(hit[k])) + blocked.get(k, 0) for k in order}


def reposition_folded_domains(
    structure: Structure,
    *,
    mode: str = DEFAULT_MODE,
    rng: np.random.Generator,
    max_attempts: int = MAX_FD_PLACEMENT_ATTEMPTS,
    clash_distance: float = CA_CLASH_DISTANCE,
    perturb: bool = True,
    assembly: Assembly | None = None,
    min_length: int = MIN_IDR_LENGTH,
    lock_interfaces: bool = True,
    lock_intra_chain_interfaces: bool = False,
    tolerance: float = UNIT_PLACEMENT_TOLERANCE,
    on_unit_done: Callable[[int], None] | None = None,
    on_linker_done: Callable[[int], None] | None = None,
) -> PlacementReport:
    """Move folded domains so each linker IDR can reach its predicted dimensions.

    Mutates ``structure`` in place. Domains move only as members of a rigid unit, and only as
    rigid bodies; the transform is verified unchanged across the whole unit.

    An arrangement is clear when no unit's atoms are within ``clash_distance`` of another's AND
    none sits on a site where a residue is about to be pinned against another unit (see
    ``_PinSites``): the end residue of a rebuilt region is placed from the folded residue it
    is bonded to, so a unit put there leaves that region nowhere else to go. A unit held by two
    or more linkers that cannot be placed clear at their target lengths has them lengthened
    until it is (``_ease_off``), which its :class:`UnitPlacement` and the linkers' own
    outcomes report.

    Parameters
    ----------
    structure
        A structure whose regions have already been assigned.
    mode
        Build mode, passed through to :func:`~dodo.construct.dimensions.target_dimensions` to
        get each linker's target end-to-end distance.
    rng
        Random generator, for the orientation perturbation and the search directions.
    max_attempts
        Placement attempts per unit before accepting the least-bad option.
    clash_distance
        Minimum acceptable approach between atoms of different units.
    perturb
        Apply the random orientation perturbation. Turn off for a deterministic,
        purely geometric arrangement.
    assembly
        Pre-computed rigid units. Built here when omitted, which is the normal case; the
        pipeline passes one in so the same grouping can be reported and reused.
    min_length, lock_interfaces, lock_intra_chain_interfaces
        Passed to :func:`~dodo.construct.assembly.find_rigid_units` when building the assembly.
    tolerance
        Worst per-linker error at which a multi-constraint placement is accepted.
    on_unit_done
        Called with ``1`` after each rigid unit is settled, for a caller showing progress.
        Placing one unit can spend the whole attempt budget, so on an assembly this is a real
        wait rather than a formality.
    on_linker_done
        Called with ``1`` after each connecting IDR's target is worked out. That is where the
        time actually goes on a large assembly -- one dimension prediction per linker -- so a
        caller showing progress wants both.

    Returns
    -------
    PlacementReport
        Where every domain and unit ended up, every linker's target against what it got, and
        every interface, locked or not.

    Raises
    ------
    BuildError
        If a chain's domains have not been assigned.
    GeometryError
        If any transform turns out not to be rigid, which would be a bug here.
    """
    for chain in structure.chains:
        if not chain.domains:
            raise BuildError(
                f"Chain {chain.chain_id!r} has no assigned regions. Call assign_regions() "
                f"before repositioning folded domains."
            )

    if assembly is None:
        assembly = find_rigid_units(
            structure,
            min_length=min_length,
            lock_interfaces=lock_interfaces,
            lock_intra_chain_interfaces=lock_intra_chain_interfaces,
        )

    report = PlacementReport(interfaces=list(assembly.interfaces))
    report.notes.extend(assembly.notes)
    if not assembly.units:
        return report

    constraints = _constraints(structure, assembly, mode=mode, on_linker_done=on_linker_done)
    inter_unit = [c for c in constraints if c.inter_unit]
    components = _components(len(assembly.units), constraints)

    before_unit: dict[int, np.ndarray] = {u.index: u.xyz for u in assembly.units}
    outcome: dict[int, UnitPlacement] = {}
    # How far each linker's target was lengthened to get a unit clear, by (chain, residues).
    lengthened: dict[tuple[str, tuple[int, int]], float] = {}

    # Everything that will never move is an obstacle from the outset: each component's anchor
    # unit, and every unit that has no linker to anywhere. Waiting until a unit's turn to add it
    # would let a unit placed early be put straight through geometry that was never going to
    # move -- the same forward-blindness the region builder had to fix separately.
    placed_mask = np.zeros(structure.n_atoms, dtype=bool)
    anchors: dict[int, int] = {}
    for group in components:
        anchor = group[0]
        anchors[anchor] = anchor
        placed_mask |= assembly.units[anchor].atom_mask
        reason = (
            "the earliest rigid unit of its connected group; it defines the frame of reference"
            if len(group) > 1
            else "no linker connects this unit to another, so nothing says where else to put it"
        )
        outcome[anchor] = _unit_outcome(assembly.units[anchor], moved=False, reason=reason)
        if on_unit_done is not None:
            on_unit_done(1)

    # Where residues are about to be pinned against each unit. Worked out only when something
    # is going to move: an arrangement nothing changes cannot put a unit on a site.
    sites: dict[int, _PinSites] = {}
    if any(len(group) > 1 for group in components):
        sites = _pin_sites(structure, assembly, cutoff=clash_distance)
    pins = _PinWatch(structure, sites, clash_distance)
    if pins:
        pins.start(
            [assembly.units[k] for k in anchors],
            _obstacle_tree(structure, placed_mask) if len(anchors) > 1 else None,
        )

    for group in components:
        if len(group) == 1:
            continue
        anchor = group[0]
        adjacency: dict[int, list[_Constraint]] = {k: [] for k in group}
        for constraint in inter_unit:
            if constraint.lo_unit in adjacency:
                adjacency[constraint.lo_unit].append(constraint)
                adjacency[constraint.hi_unit].append(constraint)

        settled = {anchor}
        queue: deque[int] = deque([anchor])
        while queue:
            current = queue.popleft()
            for constraint in adjacency[current]:
                nxt = constraint.other_unit(current)
                if nxt in settled:
                    continue
                unit = assembly.units[nxt]
                held = [c for c in adjacency[nxt] if c.other_unit(nxt) in settled]
                obstacles = _obstacle_tree(structure, placed_mask)
                if len(held) == 1:
                    attempts, clashes = _place_one_constraint(
                        structure,
                        unit,
                        held[0],
                        rng=rng,
                        perturb=perturb,
                        obstacles=obstacles,
                        max_attempts=max_attempts,
                        clash_distance=clash_distance,
                        pins=pins,
                    )
                    residual = abs(held[0].separation(structure) - held[0].target)
                    eased = 0.0
                else:
                    attempts, clashes, residual, eased = _place_multi_constraint(
                        structure,
                        unit,
                        held,
                        rng=rng,
                        perturb=perturb,
                        obstacles=obstacles,
                        max_attempts=max_attempts,
                        clash_distance=clash_distance,
                        tolerance=tolerance,
                        pins=pins,
                    )
                if pins:
                    pins.settle(unit, obstacles)
                if eased:
                    for constraint_held in held:
                        # No linker is lengthened past what it can still span: see _ease_off.
                        room = constraint_held.ceiling - _EASE_OFF_STEP - constraint_held.target
                        lengthened[(constraint_held.chain_id, constraint_held.residues)] = max(
                            0.0, min(eased, room)
                        )
                outcome[nxt] = _unit_outcome(
                    unit,
                    moved=True,
                    attempts=attempts,
                    clashing=clashes > 0,
                    clashing_atoms=clashes,
                    worst_residual=residual,
                    n_constraints=len(held),
                    lengthened=eased,
                    reason=_join(
                        f"no clash-free arrangement found in {attempts} attempt(s); kept the "
                        f"one with fewest clashing atoms ({clashes})"
                        if clashes
                        else None,
                        f"it could not be placed clear of its neighbours with its linkers at "
                        f"their target lengths, so they were lengthened by {eased:.0f} A; the "
                        f"spans that left are reported per linker"
                        if eased
                        else None,
                    ),
                )
                settled.add(nxt)
                placed_mask |= unit.atom_mask
                queue.append(nxt)
                if on_unit_done is not None:
                    on_unit_done(1)

        swept = _close_cycles(
            structure,
            assembly,
            group=group,
            anchor=anchor,
            constraints=[c for c in inter_unit if c.lo_unit in adjacency],
            tolerance=tolerance,
            clash_distance=clash_distance,
            obstacle_mask=placed_mask,
            report=report,
            pins=pins,
        )
        if swept and pins:
            # Units moved, and the watch was pointed at one unit at a time while they did.
            # Take stock again of everything that is in place before the next group.
            pins.start(
                [unit for unit in assembly.units if bool(placed_mask[unit.atom_mask].any())],
                _obstacle_tree(structure, placed_mask),
            )

    # Cycle relaxation runs after the tree-placement outcomes were created. Recompute from the
    # final coordinates so neither a cycle move nor a clash against a moved neighbour can leave
    # the report describing stale geometry.
    final_counts = _final_clash_counts(
        assembly,
        {index for index, placed in outcome.items() if placed.moved},
        clash_distance,
        sites,
    )
    for unit in assembly.units:
        if unit.index not in outcome:
            continue
        clashes = final_counts[unit.index]
        final_outcome = outcome[unit.index]
        final_reason: str | None = final_outcome.reason
        if clashes and not final_outcome.clashing:
            found = (
                f"final rigid-unit arrangement contains {clashes} clashing atom(s)"
                if final_outcome.moved
                else f"{clashes} atom(s) sit within the clash distance of a unit that was moved"
            )
            final_reason = f"{final_reason}; {found}" if final_reason else found
        outcome[unit.index] = replace(
            final_outcome,
            clashing=clashes > 0,
            clashing_atoms=clashes,
            reason=final_reason,
        )

    # Rigidity is the invariant of the whole mechanism, so it is checked over the unit -- a
    # per-domain check passes on exactly the bug that matters.
    for unit in assembly.units:
        verify_rigid(before_unit[unit.index], unit.xyz)

    _fill_report(report, structure, assembly, constraints, outcome, lengthened)
    return report


def _join(*parts: str | None) -> str | None:
    """Join the reasons that apply with ``"; "``, or return ``None`` if none does."""
    said = [part for part in parts if part]
    return "; ".join(said) if said else None


def _unit_outcome(
    unit: RigidUnit,
    *,
    moved: bool,
    reason: str | None = None,
    attempts: int = 0,
    clashing: bool = False,
    clashing_atoms: int = 0,
    worst_residual: float | None = None,
    n_constraints: int = 0,
    lengthened: float = 0.0,
) -> UnitPlacement:
    structure = unit.structure
    return UnitPlacement(
        index=unit.index,
        chains=unit.chain_ids(),
        domains=tuple(
            f"{structure.chains[int(structure.chain_index[d.span.start])].chain_id}:"
            f"{int(structure.residue_number[d.span.start])}-"
            f"{int(structure.residue_number[d.span.stop - 1])}"
            for d in unit.domains
        ),
        n_atoms=unit.n_atoms,
        moved=moved,
        reason=reason,
        attempts=attempts,
        clashing=clashing,
        clashing_atoms=clashing_atoms,
        worst_residual=worst_residual,
        n_constraints=n_constraints,
        lengthened=lengthened,
    )


def _close_cycles(
    structure: Structure,
    assembly: Assembly,
    *,
    group: list[int],
    anchor: int,
    constraints: list[_Constraint],
    tolerance: float,
    clash_distance: float,
    obstacle_mask: np.ndarray,
    report: PlacementReport,
    pins: _PinWatch | None = None,
) -> bool:
    """Sweep a component until its cycle-closing constraints are satisfied, or stop trying.

    Returns whether any sweep was run -- that is, whether a unit may have moved.

    A spanning tree can satisfy every edge it contains and nothing else, so a component with a
    cycle -- two units joined by two independent linker paths, which a homodimer of a two-domain
    protein produces immediately -- arrives here with the closing edge unsatisfied. Block
    coordinate descent fixes it: relax each non-anchor unit against *all* of its constraints in
    turn, and repeat.

    **Skipped entirely when the tree placement already satisfies every constraint**, which is
    every acyclic component and therefore every single-chain input. That is what keeps this
    whole mechanism invisible to the behaviour DODO already had.
    """

    def worst() -> float:
        errors = [abs(c.separation(structure) - c.target) for c in constraints]
        return max(errors) if errors else 0.0

    start = worst()
    if start <= tolerance:
        return False

    movable = [k for k in group if k != anchor]
    in_place = (
        [other for other in assembly.units if bool(obstacle_mask[other.atom_mask].any())]
        if pins
        else []
    )
    per_unit = {k: [c for c in constraints if k in (c.lo_unit, c.hi_unit)] for k in movable}
    previous = start
    rejected = 0
    for sweep in range(MAX_UNIT_RELAX_SWEEPS):
        for k in movable:
            unit = assembly.units[k]
            before = _snapshot(unit)
            # Everything else that is in place. It does not move while this unit is relaxed,
            # so one tree serves the count before and the count after.
            others = obstacle_mask.copy()
            others[unit.atom_mask] = False
            elsewhere = _obstacle_tree(structure, others)
            if pins:
                pins.start([other for other in in_place if other.index != k], elsewhere)

            def clashes(unit: RigidUnit = unit, elsewhere: cKDTree | None = elsewhere) -> int:
                count = _clash_count(unit, elsewhere, clash_distance)
                return count + (pins.conflicts(unit, elsewhere) if pins else 0)

            clashes_before = clashes()
            _relax_unit(structure, unit, per_unit[k], tolerance=tolerance)
            clashes_after = clashes()
            if clashes_after > clashes_before:
                _restore(unit, before)
                rejected += 1
        current = worst()
        if current <= tolerance:
            report.notes.append(
                f"units {group} form a cycle; {sweep + 1} relaxation sweep(s) closed it "
                f"(worst linker error {start:.1f} A -> {current:.2f} A)"
            )
            if rejected:
                report.notes.append(
                    f"cycle relaxation rejected {rejected} move(s) that would have introduced "
                    "additional inter-unit clashes"
                )
            return True
        # Converged short of the tolerance: the constraints are mutually unsatisfiable, and more
        # sweeps only burn time. Say so with the number rather than looping to the cap.
        if previous - current < 1e-3:
            report.notes.append(
                f"units {group} form a cycle whose linker predictions cannot all be met; "
                f"relaxation settled at a worst linker error of {current:.1f} A after "
                f"{sweep + 1} sweep(s). The spans DODO could not set are reported per linker."
            )
            if rejected:
                report.notes.append(
                    f"cycle relaxation rejected {rejected} move(s) that would have introduced "
                    "additional inter-unit clashes"
                )
            return True
        previous = current
    report.notes.append(
        f"units {group} form a cycle that had not converged after {MAX_UNIT_RELAX_SWEEPS} "
        f"sweeps; worst linker error {worst():.1f} A."
    )
    if rejected:
        report.notes.append(
            f"cycle relaxation rejected {rejected} move(s) that would have introduced "
            "additional inter-unit clashes"
        )
    return True


def _fill_report(
    report: PlacementReport,
    structure: Structure,
    assembly: Assembly,
    constraints: list[_Constraint],
    outcome: dict[int, UnitPlacement],
    lengthened: dict[tuple[str, tuple[int, int]], float] | None = None,
) -> None:
    """Turn unit-level outcomes into the per-domain and per-linker reports users read.

    ``lengthened`` is how far each linker's target was lengthened to get a unit clear, by
    ``(chain_id, residues)``; it goes onto the linker and onto both domains it joins.
    """
    lengthened = lengthened or {}
    report.units = [outcome[u.index] for u in assembly.units if u.index in outcome]

    for constraint in constraints:
        achieved = constraint.separation(structure)
        report.linkers.append(
            LinkerOutcome(
                chain_id=constraint.chain_id,
                residues=constraint.residues,
                n_residues=constraint.n_residues,
                target=constraint.target,
                achieved=achieved,
                dictated=not constraint.inter_unit,
                unbridgeable=achieved > constraint.ceiling,
                ceiling=constraint.ceiling,
                lengthened=lengthened.get((constraint.chain_id, constraint.residues), 0.0),
            )
        )

    # A domain's own linker, if it has one, so the per-domain line can still quote a target and
    # an achieved separation the way it always did. A domain that moved only because its unit
    # moved has none, and says so rather than borrowing another domain's numbers.
    by_domain: dict[int, _Constraint] = {}
    for constraint in constraints:
        if constraint.inter_unit:
            by_domain.setdefault(constraint.hi.span.start, constraint)
            by_domain.setdefault(constraint.lo.span.start, constraint)

    for unit in assembly.units:
        unit_outcome = outcome.get(unit.index)
        if unit_outcome is None:  # pragma: no cover - every unit gets an outcome
            continue
        for domain in unit.domains:
            chain_id = structure.chains[int(structure.chain_index[domain.span.start])].chain_id
            residues = (
                int(structure.residue_number[domain.span.start]),
                int(structure.residue_number[domain.span.stop - 1]),
            )
            own = by_domain.get(domain.span.start) if unit_outcome.moved else None
            report.placements.append(
                DomainPlacement(
                    chain_id=chain_id,
                    residues=residues,
                    moved=unit_outcome.moved,
                    target_separation=own.target if own is not None else None,
                    achieved_separation=(own.separation(structure) if own is not None else None),
                    attempts=unit_outcome.attempts,
                    clashing=unit_outcome.clashing,
                    reason=(
                        unit_outcome.reason
                        if not unit_outcome.moved or unit_outcome.reason
                        else (
                            None if own is not None else f"moved as part of rigid unit {unit.index}"
                        )
                    ),
                    unit=unit.index,
                    lengthened=(
                        lengthened.get((own.chain_id, own.residues), 0.0)
                        if own is not None
                        else 0.0
                    ),
                )
            )
    report.placements.sort(key=lambda p: (p.chain_id, p.residues))
