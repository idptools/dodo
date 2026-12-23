"""The one check no exclusion may suppress: atoms closer than any real bond.

Why this module exists separately
---------------------------------
Every structural validator needs exclusions. A clash detector that flags covalently bonded
atoms, or 1-3 pairs held at 2.2 A by a bond angle, or sequence neighbours held close by the
backbone, is useless -- it buries the real findings under thousands of correct ones.

But an exclusion is a statement about *why* two atoms are close, and it silently becomes a
statement that they *may be arbitrarily close*. That is how all three of DODO's validators
independently acquired the same blind spot: a pair of atoms at exactly 0.000 A was invisible to
each of them whenever the pair happened to fall inside an exclusion --

* bond validation skipped any geometric check on residues whose deposited numbering was not
  consecutive, so two alpha carbons at 0.000 A escaped;
* clash detection excluded pairs within three bonds, or adjacent in sequence, unconditionally on
  distance, so 198 of 300 sampled coincident pairs reported zero violations;
* CONECT validation applied a single flat 0.9 A floor to every declared bond, so two alpha
  carbons declared bonded at 1.0 A -- physically impossible -- passed.

Coincident atoms are not a hypothetical. They are the defect that actually shipped: DODO rebuilt
a region's alpha carbons while leaving the rest of each residue behind, and the result was
visible in a viewer as long spurious lines. A validation suite that can be talked out of
reporting a 0.000 A separation is not doing its job.

The principle
-------------
**No exclusion may suppress a physically impossible distance.** Two distinct heavy atoms have a
floor below which no bonding relationship, no strain and no crystallographic oddity can put them.
Below that floor the question "are these two atoms bonded?" is irrelevant; the geometry is broken
either way.

Every validator calls :func:`find_impossible_pairs` *before* applying any exclusion, and merges
its findings unconditionally.

Where the floor comes from
--------------------------
Measured. Across 105,299,848 bonds in 23,587 AlphaFold structures, the shortest bond of any kind
at its 0.1st percentile is ASN CG-OD1 at 1.2026 A, followed by the other carbonyl and
carboxylate C=O bonds at 1.207-1.213 A. So the shortest real heavy-atom separation in a protein
is a carbonyl double bond just above 1.20 A.

:data:`IMPOSSIBLE_SEPARATION` is set below that with margin, so a genuinely short-but-real bond
is never flagged here, while anything actually broken is.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Final

import numpy as np
from scipy.spatial import cKDTree

from ..exceptions import GeometryError
from ..structure import Structure
from ._common import checked_limit

__all__ = [
    "DEFAULT_MAX_PAIRS",
    "IMPOSSIBLE_SEPARATION",
    "ImpossiblePair",
    "ImpossiblePairs",
    "find_impossible_pairs",
]

#: Separation in Angstroms below which two distinct heavy atoms cannot be, whatever their
#: bonding relationship.
#:
#: MEASURED. The shortest bond observed in 105,299,848 measurements is a carbonyl C=O whose 0.1st
#: percentile is 1.2026 A (ASN CG-OD1). 1.00 sits below that with room to spare, so a real bond
#: at the extreme low end of its distribution is never reported here -- this check is for
#: geometry that is broken, not geometry that is tight.
#:
#: Deliberately NOT set close to 1.20. A validator that fires on unusual-but-real geometry gets
#: ignored, and being ignored is the only way this check can fail.
IMPOSSIBLE_SEPARATION: float = 1.00

#: Separation below which two atoms are reported as effectively the same point rather than merely
#: too close. Purely for message wording; both are reported either way.
COINCIDENT_SEPARATION: float = 0.10

#: How many offending pairs :func:`find_impossible_pairs` describes in detail by default.
#:
#: The COUNT is always exact; this bounds only the list. Each described pair is a Python object
#: with a formatted sentence -- measured at 1.2 KB -- and the number of pairs grows with the
#: square of the number of atoms piled on one point. 1,600 coincident atoms are 1,279,200 pairs
#: and took 1.6 GB and 4.9 s to describe; a structure with every one of its 8,467 atoms on one
#: point reached 45 GB before it was stopped. A validator exists to be pointed at broken
#: structures, so it cannot be the thing that falls over on one.
#:
#: 10,000 is two orders of magnitude above the worst real input on record (an AlphaFold model
#: shipping 92 impossible pairs of its own), so no finding is dropped from any structure that
#: is merely defective rather than degenerate, and it caps the list at about 12 MB.
DEFAULT_MAX_PAIRS: Final[int] = 10_000


@dataclass(frozen=True, slots=True)
class ImpossiblePair:
    """Two atoms closer together than any real bond could put them.

    Attributes
    ----------
    atom_indices
        The two atom indices, lower first.
    residue_indices
        Their residue indices, in the same order.
    residue_labels
        Human-readable residue labels, e.g. ``("A:GLU142", "A:PRO143")``.
    atom_names
        Their atom names.
    separation
        Measured distance in Angstroms.
    coincident
        True if the two atoms are effectively at the same point.
    message
        A complete, self-contained sentence naming the atoms and the distance.
    """

    atom_indices: tuple[int, int]
    residue_indices: tuple[int, int]
    residue_labels: tuple[str, str]
    atom_names: tuple[str, str]
    separation: float
    coincident: bool
    message: str


class ImpossiblePairs(tuple[ImpossiblePair, ...]):
    """The offending pairs described in detail, closest first, with the exact totals.

    A tuple of :class:`ImpossiblePair`, so everything that iterated, indexed or compared the
    plain tuple this used to be still works. What it adds is the count that the tuple can no
    longer be trusted for once the list is capped:

    Attributes
    ----------
    n_total
        How many pairs are closer than the threshold. Exact, whatever the cap.
    n_coincident
        How many of those are effectively the same point. Exact, whatever the cap.
    """

    n_total: int
    n_coincident: int

    def __new__(
        cls,
        pairs: Iterable[ImpossiblePair] = (),
        n_total: int | None = None,
        n_coincident: int | None = None,
    ) -> ImpossiblePairs:
        """Build from the described pairs; the totals default to what the pairs themselves say."""
        self = super().__new__(cls, pairs)
        self.n_total = len(self) if n_total is None else int(n_total)
        self.n_coincident = (
            sum(1 for pair in self if pair.coincident)
            if n_coincident is None
            else int(n_coincident)
        )
        return self

    @property
    def truncated(self) -> bool:
        """True when there are more offending pairs than are described here."""
        return self.n_total > len(self)


def _unordered_pair_count(tree: cKDTree, n_points: int, radius: float) -> int:
    """How many distinct pairs of the tree's points lie within ``radius``, without listing them.

    ``count_neighbors`` counts ordered pairs and pairs each point with itself, hence the
    arithmetic. It walks the two trees together and counts whole branches at once, so its cost
    does not grow with the answer the way enumerating the pairs does.
    """
    return (int(tree.count_neighbors(tree, radius)) - n_points) // 2


#: Most atoms one cell of side ``threshold`` may hold for the pairs to be listed outright.
#:
#: Two atoms within ``threshold`` of each other lie in the same cell or in adjacent ones, so if
#: no cell holds more than this many, no atom has more than ``27 * 8 - 1`` partners and the
#: whole list is bounded by 108 pairs per atom -- kilobytes per atom at the very worst, and in
#: any structure that is not degenerate a handful of pairs in total. Real atoms cannot get near
#: the limit: two heavy atoms are never closer than about 1.2 A, so a 1 A cube holds one or two.
#: Nine in one cube is a pile-up, and a pile-up is counted rather than listed.
_MAX_CELL_OCCUPANCY: Final[int] = 8


def _is_free_of_pile_ups(coords: np.ndarray, cell: float) -> bool:
    """Whether no cube of side ``cell`` holds more than :data:`_MAX_CELL_OCCUPANCY` atoms.

    A cheap certificate that listing the close pairs is safe: one sort of one integer per atom
    (1.7 ms for 61,511 atoms), against 26 ms to count the pairs exactly. Only a structure that
    fails it pays for the count.
    """
    cells = np.floor(coords / cell).astype(np.int64)
    cells -= cells.min(axis=0)
    extent = [int(v) + 1 for v in cells.max(axis=0)]
    if extent[0] * extent[1] * extent[2] >= 2**62:
        # Coordinates spread too widely to index cells with one integer. Not worth a second
        # scheme: say "not certified" and let the exact count decide.
        return False
    keys = (cells[:, 0] * extent[1] + cells[:, 1]) * extent[2] + cells[:, 2]
    keys.sort()
    boundaries = np.flatnonzero(np.diff(keys)) + 1
    occupancy = np.diff(np.concatenate([[0], boundaries, [keys.size]]))
    return int(occupancy.max()) <= _MAX_CELL_OCCUPANCY


def find_impossible_pairs(
    structure: Structure,
    *,
    threshold: float = IMPOSSIBLE_SEPARATION,
    include_hydrogens: bool = False,
    max_pairs: int | None = DEFAULT_MAX_PAIRS,
) -> ImpossiblePairs:
    """Find every pair of atoms closer than ``threshold``, with no exclusions whatsoever.

    Deliberately has no ``exclude`` parameter. Bonded pairs, 1-3 pairs, sequence neighbours,
    alternate conformers, atoms of the same residue -- none of them are exempt, because none of
    them can legitimately be this close. Adding an exclusion here would reintroduce exactly the
    blind spot this function exists to close.

    Parameters
    ----------
    structure
        The structure to check.
    threshold
        Separation in Angstroms below which a pair is reported. Defaults to
        :data:`IMPOSSIBLE_SEPARATION`. A caller may lower it, but raising it above the shortest
        real bond (1.20 A) would start flagging genuine carbonyl bonds, so that is rejected.
    include_hydrogens
        Include hydrogens. Off by default, since DODO works with heavy atoms and an X-H bond is
        legitimately ~1.0 A -- which is why the default threshold applies to heavy atoms only.
    max_pairs
        The most pairs to describe in detail; see :data:`DEFAULT_MAX_PAIRS` for why there is a
        limit at all. It never changes what is *counted*: ``n_total`` on the result is exact.
        ``None`` describes every pair, however many.

    Returns
    -------
    ImpossiblePairs
        The offending pairs, ordered by separation, closest first. Empty if the structure is
        sound. When there are no more than ``max_pairs`` of them this is all of them, and
        ``n_total`` says how many there really are either way.

        When there are more, what is listed depends on why. Ordinarily it is simply the
        ``max_pairs`` closest. If atoms are piled on one point -- more than
        :data:`_MAX_CELL_OCCUPANCY` in a cube the size of the threshold -- the pairs are too
        many even to enumerate, and each offending atom's closest partner is listed instead:
        every atom involved is still named at least once, with the worst contact it has.

    Raises
    ------
    GeometryError
        If ``threshold`` is not finite and positive, or is high enough to flag real bonds.
    InvalidParameterError
        If ``max_pairs`` is negative.
    """
    if not np.isfinite(threshold) or threshold <= 0.0:
        raise GeometryError(f"threshold must be finite and positive, got {threshold}.")
    if threshold > 1.20:
        raise GeometryError(
            f"threshold of {threshold} A would flag real carbonyl bonds, whose 0.1st percentile "
            f"is 1.2026 A. This check is for geometry that is broken, not geometry that is "
            f"tight; use the clash validator for contacts above a bond length."
        )
    limit = checked_limit("max_pairs", max_pairs)

    selected = (
        np.arange(structure.n_atoms)
        if include_hydrogens
        else np.flatnonzero(~np.isin(structure.element, ("H", "D")))
    )
    if selected.size < 2:
        return ImpossiblePairs()

    coords = structure.xyz[selected]
    # A non-finite coordinate cannot be closer than anything; excluding it here keeps the KD-tree
    # well-defined and is not a loss, since the bond validator reports non-finite atoms itself.
    finite = np.all(np.isfinite(coords), axis=1)
    selected = selected[finite]
    coords = coords[finite]
    if selected.size < 2:
        return ImpossiblePairs()

    tree = cKDTree(coords)
    n_coincident: int | None = None
    # Listing the pairs is only safe when there cannot be many, and listing them blindly is
    # what made the cost quadratic in a pile-up. So: certify cheaply that there is no pile-up
    # and list; or, failing that, count exactly without listing and list only if the count is
    # small enough to describe.
    listable = _is_free_of_pile_ups(coords, float(threshold))
    if not listable:
        n_total = _unordered_pair_count(tree, selected.size, threshold)
        listable = limit is None or n_total <= limit
    if listable:
        local = tree.query_pairs(threshold, output_type="ndarray")
        n_total = int(local.shape[0])
        if n_total == 0:
            return ImpossiblePairs()
    else:
        # Too many to list. Describe each offending atom's closest partner instead: at most one
        # pair per atom, so the work is bounded by the size of the structure, and every atom
        # that is part of the problem is still named, with the worst contact it has.
        distances, neighbours = tree.query(coords, k=2)
        own = np.arange(selected.size)
        # Two atoms on one point are both at distance zero, so either may be listed first.
        partner_is_second = neighbours[:, 0] == own
        partner = np.where(partner_is_second, neighbours[:, 1], neighbours[:, 0])
        gap = np.where(partner_is_second, distances[:, 1], distances[:, 0])
        offending = np.flatnonzero(gap <= threshold)
        local = np.unique(
            np.stack(
                [
                    np.minimum(offending, partner[offending]),
                    np.maximum(offending, partner[offending]),
                ],
                axis=1,
            ),
            axis=0,
        )
        n_coincident = _unordered_pair_count(
            tree, selected.size, float(np.nextafter(COINCIDENT_SEPARATION, 0.0))
        )

    atom_a = np.minimum(selected[local[:, 0]], selected[local[:, 1]])
    atom_b = np.maximum(selected[local[:, 0]], selected[local[:, 1]])
    separations = np.linalg.norm(structure.xyz[atom_a] - structure.xyz[atom_b], axis=1)
    if n_coincident is None:
        # Every pair was listed, so the coincident ones are counted from the list itself.
        n_coincident = int(np.count_nonzero(separations < COINCIDENT_SEPARATION))
    # Closest first; ties broken by atom index so the order does not depend on the tree.
    order = np.lexsort((atom_b, atom_a, separations))
    if limit is not None:
        order = order[:limit]

    found: list[ImpossiblePair] = []
    for index in order.tolist():
        first = int(atom_a[index])
        second = int(atom_b[index])
        separation = float(separations[index])
        residue_a = int(structure.residue_index[first])
        residue_b = int(structure.residue_index[second])
        label_a = structure.residue_label(residue_a)
        label_b = structure.residue_label(residue_b)
        name_a = str(structure.atom_name[first])
        name_b = str(structure.atom_name[second])
        coincident = separation < COINCIDENT_SEPARATION

        detail = "occupy the same point" if coincident else f"are {separation:.3f} A apart"
        message = (
            f"{label_a} {name_a} and {label_b} {name_b} {detail}, closer than the shortest bond "
            f"in any protein ({threshold:.2f} A floor; the shortest measured bond is a carbonyl "
            f"C=O at 1.20 A). No bonding relationship makes this possible, so it is reported "
            f"regardless of any exclusion."
        )
        found.append(
            ImpossiblePair(
                atom_indices=(first, second),
                residue_indices=(residue_a, residue_b),
                residue_labels=(label_a, label_b),
                atom_names=(name_a, name_b),
                separation=separation,
                coincident=coincident,
                message=message,
            )
        )

    return ImpossiblePairs(found, n_total=n_total, n_coincident=n_coincident)
