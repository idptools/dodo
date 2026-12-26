"""Refine a placed backbone: bond angles, dihedrals and steric clashes, alpha carbons held fixed.

Why the alpha carbons do not move
---------------------------------
The original thought was that because we build the alpha carbons as realistically as possible, it
doesn't make sense to allow them to move during refinement. After a lot of work to get this to
work, I kind of disagree with that. Anyways, that is how this currently works.

What is actually refined
------------------------
Three things the per-unit placement cannot see, because each involves more than one unit or more
than the backbone:

**The N-CA-C angle.** Unit ``i-1`` places N(i) and unit ``i`` places C(i), so the angle between them
at CA(i) is set by two independent azimuths and constrained by neither. Measured against 100 frames
of all-atom simulation, the unrefined backbone gets its centre right -- 110.38 degrees against a
real 109.90 -- but its spread is **3.3x too wide**, 9.29 degrees against 2.84. That is real
information the per-unit table never used.

**Phi and psi.** Backbone dihedrals are a property of consecutive units. A CA trace does not
determine them, but it does not licence every value either: a placement can land in a sterically
forbidden region of the Ramachandran plot, and nothing in the per-unit placement notices.

**Steric clashes.** Newly placed N, C and O atoms can collide with each other and with atoms DODO
did not build -- folded-domain side chains in particular, which the alpha-carbon stage never had to
avoid because it was only placing alpha carbons. "Each other" starts at four bonds: a carbonyl
oxygen and the next residue's carbon are a non-bonded pair whose separation phi alone sets, and
they are scored like any other (:data:`_BONDED_SEPARATION`, :data:`_CONTACT_PENALTY`).

Refinement is a bounded coordinate descent over the azimuths, followed by one move that descent
can't make: turning over the peptide after each proline (:func:`_turn_over_after_prolines`). It is
deterministic, with no random restarts, and no azimuth can change a bond length -- the three bonds
inside a unit are fixed by the unit's own geometry, whatever it is rotated to.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from functools import lru_cache
from typing import Any, Final

import numpy as np
from scipy.spatial.distance import cdist

from ..constants import (
    C_N_CA_ANGLE,
    C_N_PEPTIDE_BOND_LENGTH,
    C_O_BOND_LENGTH,
    CA_C_BOND_LENGTH,
    CA_C_N_ANGLE,
    CA_C_O_ANGLE,
    CA_CA_BOND_LENGTH,
    N_CA_BOND_LENGTH,
    N_CA_C_ANGLE,
    N_CA_C_WINDOW_MAX,
    N_CA_C_WINDOW_MIN,
)
from ..exceptions import GeometryError, InvalidParameterError, MissingDependencyError
from .ca_backbone import _end_row, _terminal_carbon, _terminal_nitrogen, _terminal_oxygen

__all__ = [
    "LINK_REAL_CIS",
    "LINK_TRANS_SPAN",
    "LINK_UNSPANNED",
    "RESIDUE_CLASS_ANY",
    "RESIDUE_CLASS_GLY",
    "RESIDUE_CLASS_PRO",
    "RefinementResult",
    "classify_links",
    "contact_limits",
    "n_ca_c_reach",
    "n_ca_c_window",
    "peptide_unit_geometry",
    "refine_backbone",
    "residue_classes",
    "trans_flex_range",
    "trans_span_range",
]

#: Polar angle of C off the CA(i)->CA(i+1) direction, in degrees.
_POLAR_C: Final[float] = 20.4118

#: Polar angle of N off the CA(i+1)->CA(i) direction, in degrees. DERIVED with :data:`_POLAR_C` by
#: solving the planar trans unit for exact bonds at :data:`~dodo.constants.CA_CA_BOND_LENGTH`.
_POLAR_N: Final[float] = 14.8941

#: Azimuthal separation of C and N about the CA-CA axis, in degrees. Exactly 180 for a planar trans
#: unit. Real units measure 163.1 +/- 12.7, so this is an idealization -- and a deliberate one: it
#: is what reduces the unit to a single free parameter.
_AZIMUTH_SEPARATION: Final[float] = 180.0

#: The trans unit at the 3.81 A DODO builds to, as the four numbers every placement uses: cos and
#: sin of :data:`_POLAR_C`, then cos and sin of :data:`_POLAR_N`. One row of what
#: :func:`peptide_unit_geometry` returns, and the row it returns for a unit of exactly that
#: spacing; a trans unit of any other spacing is this one with its two bond angles flexed
#: (:func:`_trans_flex`).
_TRANS_UNIT: Final[np.ndarray] = np.array(
    [
        np.cos(np.radians(_POLAR_C)),
        np.sin(np.radians(_POLAR_C)),
        np.cos(np.radians(_POLAR_N)),
        np.sin(np.radians(_POLAR_N)),
    ]
)

#: How far the two bond angles inside a trans peptide unit -- CA-C-N and C-N-CA -- may close and
#: open, in degrees from their ideal values (:data:`~dodo.constants.CA_C_N_ANGLE`,
#: :data:`~dodo.constants.C_N_CA_ANGLE`), for the unit to span its own alpha carbons with exact
#: bonds. MEASURED over 29,009 trans links of trustworthy all-atom structure (6kn7, 100
#: simulation frames, three AlphaFold models at pLDDT >= 70): real peptides keep C-N fixed and
#: open the two angles together as CA-CA grows, by +58.9 and +64.1 degrees per Angstrom (equal
#: flex predicts 62.9 for both); the flex those links need runs from -6.1 (0.1st percentile) to
#: +8.2 degrees (99.9th), and this cap leaves 43 of them (0.15%) beyond it. It is a cap and not
#: "whatever it takes" because an angle bent further than any real one is not a better answer
#: than a bond stretched a little: past the cap the unit stops flexing and the C-N bond takes
#: the rest, as it took all of it before.
_TRANS_FLEX_CLOSE: Final[float] = 7.0
_TRANS_FLEX_OPEN: Final[float] = 8.0

#: How close to :data:`~dodo.constants.CA_CA_BOND_LENGTH` a spacing must be, in Angstroms, for
#: its unit to be :data:`_TRANS_UNIT` itself rather than the flexed unit solved for that spacing.
#: The two agree there to 3e-7 A, so this is not a change of geometry: it is what makes a trace
#: built at 3.81 A -- everything the pipeline generates, where the spacing is 3.81 to within
#: 3e-14 A (MEASURED) -- come out bit for bit as it did when there was one unit for every
#: spacing, instead of differing in the last place through an arccos.
_DESIGN_SPACING_TOLERANCE: Final[float] = 1.0e-9

#: What a pair of consecutive alpha carbons can be, from the distance between them alone
#: (:func:`classify_links`). Three classes, because "it was built" is not "it is a peptide":
#:
#: * ``LINK_REAL_CIS`` -- the spacing real cis peptides have, :data:`REAL_CIS_CA_CA`;
#: * ``LINK_TRANS_SPAN`` -- a spacing the trans unit spans with its C-N bond inside the window
#:   ``dodo validate`` accepts (:func:`trans_span_range`, 3.608 to 4.009 A);
#: * ``LINK_UNSPANNED`` -- anything else: no peptide spans this. A backbone is still built
#:   across it (cis below 3.30 A, the capped trans unit elsewhere), and it is the input's
#:   spacing showing, not a peptide.
LINK_REAL_CIS: Final[int] = 0
LINK_TRANS_SPAN: Final[int] = 1
LINK_UNSPANNED: Final[int] = 2

#: CA-CA distances of real cis peptides, in Angstroms. MEASURED over every trustworthy link of
#: this repository's all-atom data -- 6kn7, 100 simulation frames, three AlphaFold models at
#: pLDDT >= 70; 29,019 links -- with omega within 30 degrees of zero and a sound C-N bond: ten
#: of them, 2.890 to 3.041 A apart, eight preceding a proline; widened to the hundredth. Of the
#: same links the shortest TRANS one is 3.50 A across, so nothing real lies between: an
#: AlphaFold model's low-confidence tail is full of pairs 3.05 to 3.5 A apart, and every one
#: of them, where there is a backbone to look at, is a twisted peptide (omega 30 to 150
#: degrees), which is not a thing a protein has.
REAL_CIS_CA_CA: Final[tuple[float, float]] = (2.89, 3.05)

#: Spread of the N-CA-C angle in real backbones: its standard deviation, in degrees. MEASURED
#: over the same trustworthy residues (29,191): mean 110.34, sd 2.84, range 98.2 to 125.8.
N_CA_C_SPREAD: Final[float] = 2.84

#: CA-C-N and C-N-CA of a *cis* peptide, in degrees. MEASURED on every trustworthy cis peptide in
#: this repository's all-atom fixtures -- omega within 30 degrees of zero, the peptide bond inside
#: the validator's own window, pLDDT at least 70: eight links, all preceding a proline (dnmt3a
#: 415, 579, 699; p300 1069, 1387, 1405; arf19 160, 185), CA-C-N 119.42 +/- 0.60 and C-N-CA
#: 127.29 +/- 0.78. Both are wider than the trans values in :mod:`dodo.constants` (116.2 and
#: 121.7), which is what lets a cis peptide span the 2.97-3.04 A those eight do: closed with the
#: trans angles, a planar cis unit is only 2.771 A across.
_CIS_CA_C_N_ANGLE: Final[float] = 119.42
_CIS_C_N_CA_ANGLE: Final[float] = 127.29

#: Default minimum separation between a refined backbone atom and any other atom, in Angstroms
#: (:func:`refine_backbone`'s ``clash_distance``).
DEFAULT_CLASH_DISTANCE: Final[float] = 2.9

#: How far beyond ``clash_distance`` a peptide unit's neighbour shell reaches, in Angstroms. The
#: shell is centred on the midpoint of the unit's two alpha carbons, and the three atoms an
#: azimuth moves stay inside it, so nothing beyond ``clash_distance + NEIGHBOUR_SHELL`` of the
#: midpoint can come within ``clash_distance`` of any of them. MEASURED, farthest of C, N and O
#: from the midpoint, over every unit :func:`peptide_unit_geometry` makes: 1.76 A at 3.81 A
#: (C 0.71, N 0.62, O 1.76); 1.81 over the range a trans unit flexes through (3.687-3.924 A);
#: 2.76 for a cis unit (2.60 A across), which is the most for any spacing up to the 4.95 A a
#: segment is cut at; 2.84 up to 8 A. Past 8.39 A a unit's atoms do leave the shell -- a virtual
#: bond no peptide spans, reached only when the caller turns cutting off -- and its clash term
#: then sees fewer atoms than it should. Shared by both backends and by the caller that
#: pre-selects each region's obstacles
#: (:func:`~dodo.construct.ca_backbone.add_backbone_to_rebuilt`), which must select at least
#: this far.
NEIGHBOUR_SHELL: Final[float] = 3.0

#: Step penalty for an N-CA-C angle outside the hard window
#: (:data:`~dodo.constants.N_CA_C_WINDOW_MIN`/``MAX``). The soft angle term (weight 0.124) is
#: deliberately weak -- tightening it was measured to hurt accuracy -- which leaves it able to lose
#: to a strong clash term: measured on the corpus (2026-08-13), two structures traded the angle
#: down to ~79 degrees, putting a residue's own N and C 1.90 A apart, which the bond validator
#: rightly reports as two atoms on top of each other. The step only has to dominate any clash
#: saving (a few thousand at worst), so candidates inside the window are still ranked purely by
#: the tuned objective. The compiled kernel applies the identical step (``ANGLE_PENALTY`` in
#: backbone_kernel.py); a test pins the two equal.
_ANGLE_WINDOW_PENALTY: Final[float] = 1.0e5

#: Ramachandran penalty, MEASURED from the same data as the peptide-unit tables and by the same
#: script (``scripts/derive_peptide_table.py``, which regenerates it exactly): phi and psi of
#: every residue with a trans peptide on both sides, 8,443 pairs from the even-indexed half of
#: the disordered simulation frames and 536,013 from 4,000 AlphaFold folded domains (pLDDT 70 or
#: more), the two sources at equal total weight.
#:
#: RECIPE. A weighted histogram at 30 degrees; smoothed with a 3x3 box that wraps round at
#: +/-180; divided by its largest cell; ``-log10`` of that; capped at 3.0. Base TEN: the weights
#: of the objective were tuned against a table made this way, and the natural logarithm is 2.3
#: times steeper (measured: the N-CA-C spread of refined disordered frames goes from 3.2 to 4.4
#: degrees with it).
#:
#: Indexed ``[phi_bin][psi_bin]``. Zero in the most populated cell and rising as occupancy falls,
#: capped so that an unusual dihedral is discouraged rather than forbidden -- disordered chains
#: do visit unusual dihedrals, which is the point of them.
#:
#: It was first made from the disordered frames alone, where extended and polyproline-II
#: conformations dominate and the alpha basin is a minority: the helix cell cost 1.09 against
#: 0.00 for the extended one, and refinement pulled real helices out of the basin they were in.
#: MEASURED on 6kn7 reduced to its alpha carbons, with that table and the tables of the time:
#: DSSP kept the helix on 41% of 4,175 helix residues.
#:
#: This is the map over EVERY residue, used when the refinement is not told what the residues
#: are, and for every residue that is neither glycine nor proline when it is.
_RAMA_BIN_WIDTH: Final[int] = 30
_RAMA_PENALTY: Final[tuple[tuple[float, ...], ...]] = (
    (0.93, 1.76, 1.56, 1.19, 1.12, 1.20, 1.50, 1.41, 0.92, 0.51, 0.41, 0.51),
    (0.69, 1.58, 1.38, 0.90, 0.76, 0.77, 1.03, 1.12, 0.63, 0.21, 0.12, 0.23),
    (0.59, 1.55, 1.33, 0.32, 0.20, 0.20, 0.69, 1.06, 0.54, 0.09, 0.00, 0.11),
    (0.75, 1.71, 1.50, 0.26, 0.16, 0.16, 0.73, 1.24, 0.68, 0.21, 0.12, 0.23),
    (1.06, 2.12, 1.83, 0.32, 0.22, 0.23, 0.90, 1.69, 1.04, 0.52, 0.43, 0.53),
    (2.20, 3.00, 2.71, 0.95, 0.90, 0.91, 1.89, 3.00, 2.02, 1.31, 1.26, 1.34),
    (2.84, 2.72, 2.77, 3.00, 3.00, 2.36, 1.87, 1.84, 1.96, 2.69, 2.91, 3.00),
    (2.24, 2.27, 2.42, 2.68, 2.21, 1.62, 1.45, 1.49, 1.79, 2.26, 2.31, 2.32),
    (2.05, 2.07, 2.21, 2.44, 2.04, 1.56, 1.41, 1.46, 1.74, 2.06, 2.08, 2.08),
    (1.96, 2.02, 2.20, 2.33, 2.00, 1.61, 1.58, 1.67, 2.03, 2.02, 1.99, 1.94),
    (1.94, 2.02, 2.14, 2.19, 2.17, 2.24, 2.26, 2.30, 2.14, 1.95, 1.87, 1.84),
    (1.43, 1.93, 1.90, 1.64, 1.66, 1.82, 2.29, 2.02, 1.49, 1.17, 1.05, 1.13),
)


@dataclass(frozen=True, slots=True)
class RefinementResult:
    """Outcome of refining a backbone.

    Attributes
    ----------
    n_xyz, c_xyz, o_xyz
        Refined coordinates. Alpha carbons are unchanged and are not returned.
    azimuths
        The refined azimuth of each peptide unit, in degrees.
    sweeps
        How many coordinate-descent sweeps ran.
    converged
        True if refinement stopped because a sweep improved the summed objective by ``tolerance``
        or less, or moved no azimuth at all; False if it ran out of ``max_sweeps`` first.
    energy_before, energy_after
        The objective, for reporting. Lower is better; the units are arbitrary.
    notes
        What changed, in words.
    backend
        Which implementation scored and swept the region: ``"numba"`` (the compiled kernel) or
        ``"numpy"``. The two run the same algorithm and agree to rounding -- MEASURED at most
        8.5e-14 A apart over 20 all-atom frames -- but the numpy path is tens of times slower
        (:data:`NUMPY_PATH_COST`), so which one ran is worth knowing.
    fallback_reason
        Why the numpy path ran although the compiled kernel was wanted (``backend="auto"``):
        the kernel module could not be imported, or this region overflowed one of its neighbour
        tables. ``None`` when the kernel ran, and when ``backend="numpy"`` was asked for by name
        or there were no sweeps to run.
    cis_units
        Index of every peptide unit built as a cis peptide, because its alpha carbons are closer
        than a trans peptide spans (see :func:`peptide_unit_geometry`). Unit ``i`` joins residues
        ``i`` and ``i + 1``.
    """

    n_xyz: np.ndarray
    c_xyz: np.ndarray
    o_xyz: np.ndarray
    azimuths: np.ndarray
    sweeps: int
    converged: bool
    energy_before: float
    energy_after: float
    notes: tuple[str, ...]
    backend: str = "numpy"
    fallback_reason: str | None = None
    cis_units: tuple[int, ...] = ()


def _clash_penalty(
    points: np.ndarray, others: np.ndarray, clash_distance: float, weight: float
) -> np.ndarray:
    """Return the summed squared overlap of each point against ``others`` that are too close.

    ``cdist`` with ``sqeuclidean``, not a broadcast ``norm``, and the difference is larger than it
    looks: the broadcast form materialises a ``(n_points, n_others, 3)`` array of differences before
    reducing it, while cdist writes straight into the ``(n_points, n_others)`` result. Measured at
    the shapes this is actually called with -- 25 candidates against a median of 2 neighbours and a
    90th percentile of 6 -- it is 1.6x faster at 2 neighbours and 4.3x at 50, for bit-identical
    output.

    Clamping the squared distance before the square root, rather than clipping the gap after it, is
    what keeps a single expression correct: beyond the cutoff the clamp makes the gap exactly zero.

    A KD-tree would be the obvious thing here and is the wrong thing: building one per call costs
    16-25 us against 4, because the neighbour sets are tiny. The tree earns its keep choosing those
    neighbour sets once per sweep, which is where it is used.
    """
    return _overlap_penalty(cdist(points, others, metric="sqeuclidean"), clash_distance, weight)


def _overlap_penalty(squared: np.ndarray, clash_distance: float, weight: float) -> np.ndarray:
    """Return :func:`_clash_penalty` for squared distances already in hand, clamping them."""
    limit = clash_distance * clash_distance
    np.minimum(squared, limit, out=squared)
    gaps = clash_distance - np.sqrt(squared)
    summed: np.ndarray = weight * np.einsum("ij,ij->i", gaps, gaps)
    return summed


@lru_cache(maxsize=1)
def contact_limits() -> np.ndarray:
    """Return the validator's contact limit for each pair of backbone elements, in Angstroms.

    ``(3, 3)``, read-only, rows and columns in the order nitrogen, carbon, oxygen -- which is also
    the order of the three blocks of the self-avoidance buffer, so a neighbour's block number is
    its column. Each entry is :func:`dodo.validate.clashes.contact_limit` for the two elements:
    Bondi radii less the measured allowed overlap (C-C 2.80, C-N 2.65, C-O 2.62, N-N 2.20,
    N-O 2.17, O-O 2.14 A). Nothing here is chosen: these are the separations below which
    ``dodo validate`` reports a clash, so they are the separations the refinement must not go
    below.
    """
    from ..validate.clashes import contact_limit

    elements = ("N", "C", "O")
    limits = np.array([[contact_limit(a, b) for b in elements] for a in elements])
    limits.setflags(write=False)
    return limits


def _cross(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Cross product of last-axis-3 arrays, written out by component.

    Not :func:`numpy.cross`, and the reason is measured rather than stylistic. ``np.cross`` supports
    arbitrary axes, and pays for it on every call with ``normalize_axis_tuple`` and ``moveaxis``
    -- pure Python bookkeeping that dwarfs six multiplies when the arrays are small. Profiling one
    583-residue region showed 219,816 calls to ``np.cross`` costing 6.0 s cumulative, with 1.3
    million calls to ``normalize_axis_tuple`` underneath it doing nothing but validate axes that
    were never anything other than -1.
    """
    ax, ay, az = a[..., 0], a[..., 1], a[..., 2]
    bx, by, bz = b[..., 0], b[..., 1], b[..., 2]
    return np.stack((ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx), axis=-1)


def _norm(v: np.ndarray) -> np.ndarray:
    """Euclidean length along the last axis, keeping the dimension.

    ``np.linalg.norm`` carries the same per-call overhead as ``np.cross`` for the same reason.
    """
    lengths: np.ndarray = np.sqrt(np.einsum("...i,...i->...i", v, v).sum(-1, keepdims=True))
    return lengths


def _unit(v: np.ndarray) -> np.ndarray:
    # np.maximum rather than a `where=` mask with a zeros_like buffer: the buffer was allocated on
    # every one of 193,623 calls per region, and a zero-length vector normalises to zero either way
    # because the numerator is already zero.
    norm = _norm(v)
    normalized: np.ndarray = v / np.maximum(norm, 1e-12)
    return normalized


def _azimuth_frame(ca_a: np.ndarray, ca_b: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Axis plus two perpendiculars defining where azimuth zero points, for one peptide unit."""
    axis = _unit(ca_b - ca_a)
    seed = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(seed, axis))) > 0.9:
        seed = np.array([0.0, 1.0, 0.0])
    first = _unit(seed - float(np.dot(seed, axis)) * axis)
    return axis, first, _cross(axis, first)


def _azimuth_frames(
    ca_a: np.ndarray, ca_b: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """:func:`_azimuth_frame` for every peptide unit of a region at once, ``(n_units, 3)`` each.

    The same arithmetic row by row -- the seed is one of two axis-aligned unit vectors, so its dot
    product with the axis is exactly one component of the axis -- which is what lets the region be
    seeded without a Python loop over its units. MEASURED: seeding one unit at a time was a third
    of the time spent in :func:`refine_backbone` outside the compiled sweep on a 140-residue chain.
    """
    axis = _unit(ca_b - ca_a)
    use_y = np.abs(axis[:, 2]) > 0.9
    seed = np.where(use_y[:, None], np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0]))
    first = _unit(seed - (seed * axis).sum(-1, keepdims=True) * axis)
    return axis, first, _cross(axis, first)


#: Position of each backbone atom along the main chain, in bonds from that residue's nitrogen.
#: The backbone is a linear graph -- N(i)-CA(i)-C(i)-N(i+1)-CA(i+1)... -- with each carbonyl oxygen
#: pendant on its own C, which is all :func:`_bond_separation` needs to count bonds.
_CHAIN_POSITION: Final[dict[str, int]] = {"N": 0, "CA": 1, "C": 2}


def _bond_separation(kind_a: str, residue_a: int, kind_b: str, residue_b: int) -> int:
    """Covalent bonds between two backbone atoms, counted along the backbone graph.

    Exists because the clash term needs to tell "close because they are bonded" from "close
    because they are colliding", and a residue-window rule cannot. Excluding everything within two
    residues -- which is what this replaced -- throws away real contacts: two carbonyl oxygens on
    ADJACENT residues are five bonds apart and perfectly free to collide, and on p300 one such
    pair ended up 0.6 A apart with nothing in the objective looking at it. It also over-excluded in
    the other direction, hiding genuine 1-4 and 1-5 contacts up to two residues away.
    """
    if kind_a == "O" and kind_b == "O":
        return abs(3 * residue_a - 3 * residue_b) + 2
    if kind_a == "O":
        return abs((3 * residue_a + 2) - (3 * residue_b + _CHAIN_POSITION[kind_b])) + 1
    if kind_b == "O":
        return abs((3 * residue_a + _CHAIN_POSITION[kind_a]) - (3 * residue_b + 2)) + 1
    return abs(
        (3 * residue_a + _CHAIN_POSITION[kind_a]) - (3 * residue_b + _CHAIN_POSITION[kind_b])
    )


#: Bond separation at or below which two backbone atoms are close for covalent reasons and must not
#: be scored as a clash: 1-2, 1-3 and 1-4 pairs, fixed by a bond length, a bond angle and one
#: dihedral. The validator's own number (:data:`dodo.validate.clashes.EXCLUDE_WITHIN_BONDS`), so
#: that what the refinement scores is exactly what the validator checks.
#:
#: It was 4, and the difference is the 1-5 pairs: O(i)-C(i+1) and C(i)-O(i+1) above all, which
#: phi and psi set and nothing else. With those outside the objective the only term that could
#: see them was the Ramachandran table, whose 30-degree bin for phi in [-60, -30) is priced for
#: its populated helical end. MEASURED on 20 default rebuilds (dnmt3a, arf19, p300 and the dimer,
#: seeds 0-4; 15,595 junctions inside rebuilt regions): 621 O(i)-C(i+1) pairs below the
#: validator's 2.62 A (median 2.50, closest 2.14; 91% at |phi(i+1)| < 45 degrees) and 113
#: C(i)-O(i+1), where 20 frames of all-atom simulation have 3 and 0 in 4,623 and the unmodified
#: AlphaFold input none.
_BONDED_SEPARATION: Final[int] = 3

#: Step penalty for a generated atom closer than the validator's contact limit to another
#: generated atom of its region, or to one of the region's alpha carbons (see
#: :func:`contact_limits`).
#:
#: The overlap term is soft by design -- squared overlap against one flat ``clash_distance`` --
#: so on its own it can be outvoted: MEASURED, an O(i)-O(i+1) pair at 2.0 A costs 32 against a
#: Ramachandran term worth up to 180, and nine such pairs survived in the 20 rebuilds above with
#: the term looking straight at them. A contact below the validator's limit is not a matter of
#: degree: the finished model fails validation on it. So, exactly as for the N-CA-C window
#: (:data:`_ANGLE_WINDOW_PENALTY`), it is a step and not a slope. It only decides between a
#: candidate with such a contact and one without; among clean candidates it is zero and the
#: tuned objective ranks them. Among candidates that all have one, the overlap term still
#: prefers the shallower.
#:
#: One order below the angle window's step, so that a residue's own N-CA-C angle is never the
#: price of clearing a contact, and above any overlap sum a candidate could save.
_CONTACT_PENALTY: Final[float] = 1.0e4

#: Clearance kept above a contact limit, in Angstroms. A PDB file holds three decimals, so each
#: coordinate of each atom can move by 0.0005 A on the way out and a distance by up to 0.0017 A;
#: without this a pair built at 2.6205 A could be read back at 2.6195 A and fail the validator's
#: 2.62 A on a file whose model passed.
_CONTACT_ROUNDING: Final[float] = 0.002


def _cis_span(flex_degrees: np.ndarray | float) -> np.ndarray | float:
    """CA-CA distance spanned by a planar cis unit with both bond angles opened by ``flex``.

    Exact bond lengths throughout; the two angles are :data:`_CIS_CA_C_N_ANGLE` and
    :data:`_CIS_C_N_CA_ANGLE`, each plus ``flex``. With C at the origin and N along +x, a cis
    peptide has both alpha carbons on the same side of the C-N bond.
    """
    first = np.radians(_CIS_CA_C_N_ANGLE + flex_degrees)
    second = np.radians(_CIS_C_N_CA_ANGLE + flex_degrees)
    along = (
        C_N_PEPTIDE_BOND_LENGTH
        - N_CA_BOND_LENGTH * np.cos(second)
        - CA_C_BOND_LENGTH * np.cos(first)
    )
    across = N_CA_BOND_LENGTH * np.sin(second) - CA_C_BOND_LENGTH * np.sin(first)
    span: np.ndarray | float = np.hypot(along, across)
    return span


@lru_cache(maxsize=1)
def _cis_window() -> tuple[float, float, float]:
    """Return ``(shortest, longest, flex)``: the CA-CA range built as a cis unit, and its flex.

    ``longest`` is :data:`dodo.validate.reference.CA_CA_CIS_THRESHOLD` (3.30 A), the boundary
    between the two CA-CA populations MEASURED across the proteome reference. It separates the
    fixtures in this repository completely: of 9,522 trustworthy links, all 8 below it are cis
    (2.971-3.041 A) and all 9,514 at or above it are trans (3.660 A and up).

    A cis unit reaches a given CA-CA distance by opening or closing its two bond angles together
    (:func:`_cis_span`). ``flex`` is how far that has to go to reach ``longest`` -- 8.08 degrees --
    and ``shortest`` is the distance the same flex the other way gives, 2.600 A: the window is as
    wide on the short side as the measured boundary makes it on the long side, and no wider. A
    pair of alpha carbons closer than that is not a cis peptide with strained angles; it is a
    virtual bond no peptide spans, and it is left to the report to say so.
    """
    from ..validate.reference import CA_CA_CIS_THRESHOLD

    low, high = 0.0, 40.0
    for _ in range(80):
        middle = 0.5 * (low + high)
        if float(_cis_span(middle)) < CA_CA_CIS_THRESHOLD:
            low = middle
        else:
            high = middle
    flex = 0.5 * (low + high)
    return float(_cis_span(-flex)), float(CA_CA_CIS_THRESHOLD), flex


@lru_cache(maxsize=1)
def _trans_flex() -> tuple[float, float, float, float, float, float, float]:
    """Return the constants of the flexible trans unit.

    A planar trans peptide with exact CA-C, C-N and N-CA has one degree of freedom left once
    its alpha carbons are a given distance apart: how the opening is shared between its two bond
    angles. Here they open and close TOGETHER, by the same ``flex`` from the angles of the 3.81 A
    unit (:data:`_TRANS_UNIT` -- CA-C-N 116.57 and C-N-CA 122.09, which are the ideal 116.2 and
    121.7 opened by 0.37 and 0.39 degrees, because the ideal angles span 3.804 A). That is what
    real peptides do (see :data:`_TRANS_FLEX_CLOSE`).

    With C at the origin, N along +x and the alpha carbons on opposite sides of the bond, the
    squared span is ``K - M * cos(flex + phase)`` -- the two angle terms combine into one cosine
    because their difference is fixed -- so the flex a spacing needs is one arccos, with no
    iteration.

    Returns ``(first, second, K, M, phase, lowest, highest)``: the two bond angles at zero flex
    and ``phase``, in radians; and the flex, in radians, at which either angle is
    :data:`_TRANS_FLEX_CLOSE` below or :data:`_TRANS_FLEX_OPEN` above its ideal value.
    """
    cos_c, sin_c, cos_n, sin_n = _TRANS_UNIT
    c = CA_C_BOND_LENGTH * np.array([cos_c, sin_c])
    n = np.array([CA_CA_BOND_LENGTH, 0.0]) + N_CA_BOND_LENGTH * np.array([-cos_n, -sin_n])
    along = _unit(n - c)
    first = float(np.arccos(np.clip(np.dot(_unit(-c), along), -1.0, 1.0)))
    to_ca = _unit(np.array([CA_CA_BOND_LENGTH, 0.0]) - n)
    second = float(np.arccos(np.clip(np.dot(-along, to_ca), -1.0, 1.0)))
    k = (
        CA_C_BOND_LENGTH**2
        + C_N_PEPTIDE_BOND_LENGTH**2
        + N_CA_BOND_LENGTH**2
        + 2.0 * CA_C_BOND_LENGTH * N_CA_BOND_LENGTH * np.cos(first - second)
    )
    combined = N_CA_BOND_LENGTH * np.exp(1j * second) + CA_C_BOND_LENGTH * np.exp(1j * first)
    m = 2.0 * C_N_PEPTIDE_BOND_LENGTH * abs(combined)
    lowest = np.radians(max(CA_C_N_ANGLE - _TRANS_FLEX_CLOSE, 0.0)) - first
    lowest = max(lowest, np.radians(C_N_CA_ANGLE - _TRANS_FLEX_CLOSE) - second)
    highest = min(
        np.radians(CA_C_N_ANGLE + _TRANS_FLEX_OPEN) - first,
        np.radians(C_N_CA_ANGLE + _TRANS_FLEX_OPEN) - second,
    )
    return first, second, float(k), float(m), float(np.angle(combined)), lowest, highest


def _trans_span(flex: np.ndarray | float) -> np.ndarray | float:
    """CA-CA distance, in A, spanned by the trans unit at ``flex`` radians (:func:`_trans_flex`)."""
    _, _, k, m, phase, _, _ = _trans_flex()
    span: np.ndarray | float = np.sqrt(k - m * np.cos(flex + phase))
    return span


def trans_flex_range() -> tuple[float, float]:
    """Return the CA-CA range, in A, a trans unit spans with all three of its bonds exact.

    3.687 to 3.924 A. Inside it :func:`peptide_unit_geometry` flexes the unit's two bond angles
    to fit the spacing; outside it the unit is the one at the nearer end and the C-N bond takes
    the difference.
    """
    _, _, _, _, _, lowest, highest = _trans_flex()
    return float(_trans_span(lowest)), float(_trans_span(highest))


@lru_cache(maxsize=1)
def trans_span_range() -> tuple[float, float]:
    """Return the CA-CA range, in A, a trans unit spans with a C-N bond the validator accepts.

    3.608 to 4.009 A. Wider than :func:`trans_flex_range`, inside which the bond is exact:
    beyond that the unit is the capped one and the bond takes the difference, and this is how
    far it can take it before ``dodo validate`` would report the bond -- the peptide bond of
    the proteome reference give or take the validator's own tolerance, 1.2776 to 1.3976 A.
    """
    from ..validate.bonds import DEFAULT_ABSOLUTE_TOLERANCE, DEFAULT_TOLERANCE_SIGMA
    from ..validate.reference import PEPTIDE_BOND_LENGTH, PEPTIDE_BOND_SD

    tolerance = max(DEFAULT_TOLERANCE_SIGMA * PEPTIDE_BOND_SD, DEFAULT_ABSOLUTE_TOLERANCE)
    ends = []
    for spacing, bond in zip(
        trans_flex_range(),
        (PEPTIDE_BOND_LENGTH - tolerance, PEPTIDE_BOND_LENGTH + tolerance),
        strict=True,
    ):
        # The capped unit is rigid: C sits off CA(i) and N off CA(i+1) at fixed polar angles,
        # so the bond between them is one side of a right triangle whose other side is fixed.
        cos_c, sin_c, cos_n, sin_n = _trans_rows(np.array([spacing]))[0]
        across = CA_C_BOND_LENGTH * sin_c + N_CA_BOND_LENGTH * sin_n
        along = float(np.sqrt(bond * bond - across * across))
        ends.append(CA_C_BOND_LENGTH * cos_c + N_CA_BOND_LENGTH * cos_n + along)
    return float(ends[0]), float(ends[1])


def classify_links(ca_ca: np.ndarray) -> np.ndarray:
    """Return, for each CA-CA distance, which of the three link classes it falls in.

    :data:`LINK_REAL_CIS`, :data:`LINK_TRANS_SPAN` or :data:`LINK_UNSPANNED`, same shape as
    ``ca_ca``. It reads the spacing and nothing else, so it says what the INPUT offers a
    backbone, whatever was then built across it.
    """
    spacing = np.asarray(ca_ca, dtype=np.float64)
    shortest, longest = trans_span_range()
    classes = np.full(spacing.shape, LINK_UNSPANNED, dtype=np.int64)
    classes[(spacing >= REAL_CIS_CA_CA[0]) & (spacing <= REAL_CIS_CA_CA[1])] = LINK_REAL_CIS
    classes[(spacing >= shortest) & (spacing <= longest)] = LINK_TRANS_SPAN
    return classes


def n_ca_c_window() -> tuple[float, float]:
    """Return the N-CA-C range, in degrees, a sound residue falls in: 93.96 to 128.04.

    The validator's rule for a bond, applied to this angle: the measured value
    (:data:`~dodo.constants.N_CA_C_ANGLE`) give or take
    :data:`~dodo.validate.bonds.DEFAULT_TOLERANCE_SIGMA` standard deviations of the real
    distribution (:data:`N_CA_C_SPREAD`). None of the 29,191 residues that spread was measured
    on is outside it. Not to be confused with the hard window the refinement enforces
    (:data:`~dodo.constants.N_CA_C_WINDOW_MIN` to ``MAX``, 80 to 160), which is where two
    atoms of one residue start to sit on top of each other.
    """
    from ..validate.bonds import DEFAULT_TOLERANCE_SIGMA

    reach = DEFAULT_TOLERANCE_SIGMA * N_CA_C_SPREAD
    return N_CA_C_ANGLE - reach, N_CA_C_ANGLE + reach


def n_ca_c_reach(
    ca: np.ndarray, geometry: np.ndarray | None = None
) -> tuple[np.ndarray, np.ndarray]:
    """Return the smallest and largest N-CA-C each interior residue's alpha carbons allow.

    A residue's N hangs off the unit before it and its C off the unit after, each at a fixed
    polar angle from the line to the neighbouring alpha carbon and free to turn about it. So
    the angle between them at CA(i) can be anything from the angle between the two virtual
    bonds less the two polar angles, to that angle plus them (or, past a straight line, as far
    short of 180 as the two polar angles differ) -- and nothing else, whatever the azimuths. A
    trace whose virtual bonds meet at 170 degrees cannot be given an N-CA-C under 135: that is
    the input's doing, and this is how to tell.

    Parameters
    ----------
    ca
        ``(n_residues, 3)`` alpha carbons of one segment.
    geometry
        Each unit's row from :func:`peptide_unit_geometry`; worked out from ``ca`` when omitted.

    Returns
    -------
    lowest, highest
        Degrees, each ``(n_residues - 2,)``: residue ``i + 1`` of the segment at index ``i``.
    """
    trace = np.asarray(ca, dtype=np.float64)
    steps = np.diff(trace, axis=0)
    if geometry is None:
        geometry, _ = peptide_unit_geometry(np.linalg.norm(steps, axis=1))
    back = -steps[:-1]
    ahead = steps[1:]
    cosine = np.sum(back * ahead, axis=1) / (
        np.linalg.norm(back, axis=1) * np.linalg.norm(ahead, axis=1)
    )
    between = np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))
    # N of residue i+1 is on unit i (its polar angle is columns 2-3); C on unit i+1 (0-1).
    polar_n = np.degrees(np.arccos(np.clip(geometry[:-1, 2], -1.0, 1.0)))
    polar_c = np.degrees(np.arccos(np.clip(geometry[1:, 0], -1.0, 1.0)))
    # Two small circles on a sphere, their centres ``between`` apart: the nearest two points on
    # them, and -- through the antipode of one circle -- the farthest.
    widest = polar_n + polar_c
    narrowest = np.abs(polar_n - polar_c)
    lowest = np.maximum(np.maximum(between - widest, narrowest - between), 0.0)
    opposite = 180.0 - between
    highest = 180.0 - np.maximum(np.maximum(opposite - widest, narrowest - opposite), 0.0)
    return lowest, highest


def _trans_rows(spacing: np.ndarray) -> np.ndarray:
    """Return the flexed trans unit of each spacing, as :func:`peptide_unit_geometry` rows."""
    first, second, k, m, phase, lowest, highest = _trans_flex()
    cosine = np.clip((k - spacing * spacing) / m, -1.0, 1.0)
    flex = np.clip(np.arccos(cosine) - phase, lowest, highest)
    angle_c = first + flex
    angle_n = second + flex
    # The unit in its own plane: C at the origin, N along +x, CA(i) above the bond, CA(i+1) below.
    ca_i = CA_C_BOND_LENGTH * np.stack([np.cos(angle_c), np.sin(angle_c)], axis=-1)
    ca_j = np.stack(
        [
            C_N_PEPTIDE_BOND_LENGTH - N_CA_BOND_LENGTH * np.cos(angle_n),
            -N_CA_BOND_LENGTH * np.sin(angle_n),
        ],
        axis=-1,
    )
    axis = ca_j - ca_i
    axis /= np.linalg.norm(axis, axis=-1, keepdims=True)
    to_c = -ca_i / CA_C_BOND_LENGTH
    to_n = np.stack([np.cos(angle_n), np.sin(angle_n)], axis=-1)  # N - CA(i+1), unit length
    cos_c = np.clip((to_c * axis).sum(-1), -1.0, 1.0)
    cos_n = np.clip((to_n * -axis).sum(-1), -1.0, 1.0)
    rows: np.ndarray = np.stack(
        [cos_c, np.sqrt(1.0 - cos_c * cos_c), cos_n, np.sqrt(1.0 - cos_n * cos_n)], axis=-1
    )
    return rows


def peptide_unit_geometry(ca_ca: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Choose each peptide unit's geometry from the distance between its alpha carbons.

    A peptide unit is planar and, at a given spacing, rigid, so C(i) and N(i+1) are fixed once
    the two alpha carbons and one azimuth about the line joining them are: C sits at a polar
    angle off CA(i)->CA(i+1), N at a polar angle off CA(i+1)->CA(i). Those two angles, and which
    side of the axis N is on, ARE the unit.

    * **trans** (the default). The planar trans unit, N across the axis from C, with all three
      bonds exact at the unit's OWN spacing: its two bond angles, CA-C-N and C-N-CA, open and
      close together to span it (:func:`_trans_flex`), as real peptides' do. At the 3.81 A DODO
      builds to it is :data:`_TRANS_UNIT` (:data:`_POLAR_C`, :data:`_POLAR_N`) exactly. The
      flex is capped (:data:`_TRANS_FLEX_CLOSE`, :data:`_TRANS_FLEX_OPEN`): from 3.687 to
      3.924 A the bonds are exact, and a spacing outside that gets the unit at the nearer end
      and lands what is left in the C-N bond (see ``refine_backbone``'s notes).
    * **cis**, where the alpha carbons are closer than a trans peptide can bring them: inside
      :func:`_cis_window`, 2.60 to 3.30 A. C and N are on the SAME side of the axis (omega 0),
      and the polar angles are solved per unit so that all three bonds are exact at the unit's
      own spacing, by flexing the two bond angles equally about their measured cis values. A
      real cis peptide -- 2.97 to 3.04 A across, in this repository's fixtures -- needs 0.1 to
      1.7 degrees of that.

    Before this, a cis peptide's alpha carbons were handed the trans unit: MEASURED on dnmt3a
    reduced to alpha carbons, GLY699-PRO700 (CA-CA 2.978 A) came out trans with a C-N bond of
    0.917 A. And every trans unit was the 3.81 A one whatever its spacing, so real alpha
    carbons -- 3.80 +/- 0.04 A apart -- stretched and squeezed the C-N bond: MEASURED on 6kn7
    reduced to alpha carbons, 262 of 7,750 peptide bonds outside the validator's window where
    the deposited structure has none, and 249 of 19,502 on 100 simulation frames; none on
    either with the flexed unit.

    Parameters
    ----------
    ca_ca
        CA(i)-CA(i+1) distances in Angstroms, any shape.

    Returns
    -------
    geometry
        ``ca_ca.shape + (4,)``: cos and sin of C's polar angle, then cos and SIGNED sin of N's --
        positive puts N across the axis from C (trans), negative on C's side (cis). The form
        every placement routine in both backends consumes.
    is_cis
        Boolean, ``ca_ca.shape``: which units were given the cis geometry.
    """
    spacing = np.asarray(ca_ca, dtype=np.float64)
    design = np.abs(spacing - CA_CA_BOND_LENGTH) <= _DESIGN_SPACING_TOLERANCE
    if design.all():
        # A trace built at the design spacing -- every region the pipeline generates -- has
        # nothing to solve and nothing cis.
        return (
            np.broadcast_to(_TRANS_UNIT, (*spacing.shape, 4)).copy(),
            np.zeros(spacing.shape, dtype=bool),
        )
    geometry = _trans_rows(spacing)
    geometry[design] = _TRANS_UNIT
    shortest, longest, flex = _cis_window()
    is_cis: np.ndarray = (spacing >= shortest) & (spacing < longest)
    if not is_cis.any():
        return geometry, is_cis

    target = spacing[is_cis]
    low = np.full(target.shape, -flex)
    high = np.full(target.shape, flex)
    for _ in range(60):  # bisection: the span grows monotonically with the flex over the window
        middle = 0.5 * (low + high)
        short = _cis_span(middle) < target
        low = np.where(short, middle, low)
        high = np.where(short, high, middle)
    solved = 0.5 * (low + high)

    # The unit in its own plane: C at the origin, N along +x, both alpha carbons above the bond.
    first = np.radians(_CIS_CA_C_N_ANGLE + solved)
    second = np.radians(_CIS_C_N_CA_ANGLE + solved)
    ca_i = CA_C_BOND_LENGTH * np.stack([np.cos(first), np.sin(first)], axis=-1)
    ca_j = np.stack(
        [
            C_N_PEPTIDE_BOND_LENGTH - N_CA_BOND_LENGTH * np.cos(second),
            N_CA_BOND_LENGTH * np.sin(second),
        ],
        axis=-1,
    )
    axis = ca_j - ca_i
    axis /= np.linalg.norm(axis, axis=-1, keepdims=True)
    to_c = -ca_i / CA_C_BOND_LENGTH
    to_n = np.stack([np.cos(second), -np.sin(second)], axis=-1)  # N - CA(i+1), unit length
    cos_c = np.clip((to_c * axis).sum(-1), -1.0, 1.0)
    cos_n = np.clip((to_n * -axis).sum(-1), -1.0, 1.0)
    geometry[is_cis] = np.stack(
        [cos_c, np.sqrt(1.0 - cos_c * cos_c), cos_n, -np.sqrt(1.0 - cos_n * cos_n)], axis=-1
    )
    return geometry, is_cis


def _place_unit(
    ca_a: np.ndarray,
    ca_b: np.ndarray,
    azimuth_degrees: float,
    geometry: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Place C(i) and N(i+1) for one peptide unit at the given azimuth.

    ``geometry`` is the unit's row from :func:`peptide_unit_geometry`; the trans unit when omitted.
    """
    axis, first, second = _azimuth_frame(ca_a, ca_b)
    psi = np.radians(azimuth_degrees)
    radial = np.cos(psi) * first + np.sin(psi) * second
    opposite = -radial

    cos_c, sin_c, cos_n, sin_n = _TRANS_UNIT if geometry is None else geometry
    c = ca_a + CA_C_BOND_LENGTH * (cos_c * axis + sin_c * radial)
    n = ca_b + N_CA_BOND_LENGTH * (-cos_n * axis + sin_n * opposite)
    return c, n


def _place_oxygen(ca: np.ndarray, c: np.ndarray, n_next: np.ndarray) -> np.ndarray:
    """O is fully determined by CA(i), C(i) and N(i+1) -- exact to 0.013 A from the true three."""
    to_ca = _unit(ca - c)
    to_n = _unit(n_next - c)
    normal = _cross(to_ca, to_n)
    if float(np.linalg.norm(normal)) < 1e-9:
        normal = np.array([0.0, 0.0, 1.0])
    normal = _unit(normal)
    angle = np.radians(CA_C_O_ANGLE)
    cos, sin = np.cos(-angle), np.sin(-angle)
    direction = (
        to_ca * cos
        + _cross(normal, to_ca) * sin
        + normal * float(np.dot(normal, to_ca)) * (1 - cos)
    )
    placed: np.ndarray = c + C_O_BOND_LENGTH * direction
    return placed


def _angle(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    v1, v2 = _unit(a - b), _unit(c - b)
    return float(np.degrees(np.arccos(np.clip(float(np.dot(v1, v2)), -1.0, 1.0))))


def _dihedral(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    b1 = _unit(p2 - p1)
    v = (p0 - p1) - float(np.dot(p0 - p1, b1)) * b1
    w = (p3 - p2) - float(np.dot(p3 - p2, b1)) * b1
    return float(np.degrees(np.arctan2(float(np.dot(_cross(b1, v), w)), float(np.dot(v, w)))))


def _rama_penalty(phi: np.ndarray, psi: np.ndarray, table: np.ndarray | None = None) -> np.ndarray:
    """Look up the measured penalty for phi/psi, vectorized over an array of candidates.

    ``table`` is the residue's own ``(12, 12)`` map; the one every residue shares when omitted.
    """
    n_bins = len(_RAMA_PENALTY)
    i = np.clip(((np.asarray(phi) + 180.0) // _RAMA_BIN_WIDTH).astype(np.int64), 0, n_bins - 1)
    j = np.clip(((np.asarray(psi) + 180.0) // _RAMA_BIN_WIDTH).astype(np.int64), 0, n_bins - 1)
    looked_up: np.ndarray = (_RAMA_TABLE if table is None else table)[i, j]
    return looked_up


#: The penalty table as an array, built once. Kept alongside the tuple form so the source stays
#: readable while lookups stay vectorized.
_RAMA_TABLE: Final[np.ndarray] = np.asarray(_RAMA_PENALTY, dtype=np.float64)

#: The same penalty for glycine alone: same script, data and recipe as :data:`_RAMA_PENALTY`,
#: over 421 disordered and 30,401 folded glycine phi/psi pairs.
#:
#: One map for every residue made a glycine an L-amino acid: its phi > 0 half, which no other
#: residue has, cost it up to 3.0. MEASURED, one map -> glycine on its own: glycines whose true
#: phi is positive and came out positive, 53% -> 87% of 250 on 6kn7 reduced to alpha carbons
#: and 12% -> 53% of 260 on the held-out disordered frames; the mean N / C / O error of ALL
#: residues, 0.118 / 0.158 / 0.472 -> 0.111 / 0.148 / 0.439 A on 6kn7 and 0.1409 / 0.1771 /
#: 0.5017 -> 0.1375 / 0.1707 / 0.4806 on the frames; prolines with phi in -110..-40, where
#: every real one is, 93.2% -> 96.6% of 293 (a glycine forced the wrong way drags its
#: neighbours). On traces that are not real backbones -- the walk engine's, 14 pipeline passes
#: -- the N-CA-C spread fell too, 9.49 -> 9.31 degrees, since a glycine stops fighting for a
#: phi its alpha carbons do not ask for.
#:
#: Proline has a map too (:data:`_RAMA_PENALTY_PRO`). One for everything but those two was tried
#: and is not shipped: on real traces it adds nothing that can be told from noise, and on walk
#: traces it widens the N-CA-C spread of those residues from 9.41 to 10.05 degrees. A map for the
#: residue before a proline isn't shipped either, except where that residue is itself a proline
#: (:data:`_RAMA_PENALTY_PRO_PRO`, which has the numbers). ``scripts/derive_peptide_table.py`` can
#: still make them (``derive_rama(..., residue_class=...)``).
_RAMA_PENALTY_GLY: Final[tuple[tuple[float, ...], ...]] = (
    (0.27, 0.44, 0.44, 0.50, 0.60, 1.14, 0.95, 0.70, 0.43, 0.29, 0.18, 0.18),
    (0.34, 0.50, 0.49, 0.56, 0.64, 0.93, 0.90, 0.70, 0.48, 0.32, 0.23, 0.25),
    (0.34, 0.52, 0.63, 0.24, 0.16, 0.18, 0.56, 0.80, 0.62, 0.33, 0.20, 0.19),
    (0.47, 0.66, 0.88, 0.17, 0.08, 0.07, 0.60, 1.07, 0.85, 0.50, 0.34, 0.33),
    (0.66, 0.96, 1.36, 0.22, 0.13, 0.11, 0.69, 1.34, 1.02, 0.68, 0.48, 0.49),
    (2.20, 3.00, 2.48, 0.70, 0.66, 0.67, 1.72, 3.00, 1.75, 1.43, 1.36, 1.59),
    (1.34, 1.25, 1.33, 1.95, 3.00, 2.20, 1.81, 1.54, 1.65, 1.87, 3.00, 2.00),
    (0.64, 0.67, 0.86, 1.17, 0.63, 0.14, 0.10, 0.20, 0.77, 1.01, 0.96, 0.81),
    (0.43, 0.45, 0.61, 0.86, 0.43, 0.05, 0.01, 0.13, 0.56, 0.61, 0.58, 0.51),
    (0.31, 0.36, 0.54, 0.69, 0.37, 0.03, 0.00, 0.11, 0.48, 0.48, 0.42, 0.33),
    (0.29, 0.36, 0.49, 0.57, 0.54, 0.60, 0.60, 0.65, 0.57, 0.41, 0.32, 0.24),
    (0.23, 0.38, 0.46, 0.53, 0.64, 1.05, 0.98, 0.71, 0.48, 0.37, 0.24, 0.19),
)

#: The same penalty for proline alone, over 303 disordered and 61,183 folded proline phi/psi pairs.
#: The folded ones come from whole AlphaFold human models rather than the folded-domain set, and
#: the recipe differs from the others' in two ways: no smoothing along phi, and a cap of 5.0. See
#: "The proline map" in ``scripts/derive_peptide_table.py`` for both.
#:
#: A proline's ring holds its phi near -63 degrees, and the map over every residue charges next to
#: nothing for -180 to -120. An all-atom build on such a proline can't close the ring without
#: bending it or driving its CD into the next residue. MEASURED, one map -> proline on its own, on
#: 50 frames of a 92-residue STARLING ensemble with 22 prolines (``adjust_ca="strict"``): prolines
#: within 45 degrees of -63, 36% -> 92%; energy after ``pyabsinth repack --backbone all``, median
#: -377 -> -1089 kcal/mol, frames below zero 35 -> 48, frames with a severe clash 5 -> 0. On 20
#: walk-engine chains of the same sequence, median -170 -> -960, lower in 18 of 20. On real traces
#: every one of 6kn7's 293 prolines comes out within 45 degrees of -63 (96.6% before), and the
#: mean N / C / O error goes from 0.111 / 0.147 / 0.439 to 0.111 / 0.146 / 0.435 A.
#:
#: THE COST is N-CA-C, on traces laid down without knowing which residues are prolines: outside
#: 94-128 degrees at 10.9% -> 22.8% of that ensemble's residues, and at 8.4% -> 27.4% of the
#: prolines in rebuilt dnmt3a, arf19 and p300. A map was once rejected on that alone. The all-atom
#: energies say it is the right trade: a bent N-CA-C costs far less than a clash.
#:
#: The two changes to the recipe were decided on those energies as well. Same 50 frames, median
#: and frames below zero: made like the other maps, -740 and 46; unsmoothed along phi but capped
#: at 3.0, -633 and 41; as shipped, -1089 and 48.
#:
#: Those numbers are from before :func:`_turn_over_after_prolines`, which this map needs: its steep
#: walls also trapped the peptide after a proline facing the wrong way. With it, that ensemble's
#: median is -1083 with 47 frames below zero, the same to within noise, and 6kn7's error falls
#: again, to 0.110 / 0.145 / 0.431 A.
_RAMA_PENALTY_PRO: Final[tuple[tuple[float, ...], ...]] = (
    (5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 4.69, 4.69, 4.69),
    (3.74, 4.39, 4.69, 4.69, 5.00, 5.00, 5.00, 4.69, 4.39, 4.39, 3.74, 3.74),
    (2.05, 3.69, 5.00, 5.00, 3.04, 2.81, 2.79, 3.10, 2.42, 2.10, 1.78, 1.88),
    (0.49, 1.53, 1.44, 0.66, 0.35, 0.37, 0.60, 1.31, 0.71, 0.14, 0.00, 0.06),
    (1.20, 5.00, 1.66, 0.69, 0.56, 0.59, 1.15, 2.41, 1.11, 0.34, 0.29, 0.36),
    (4.69, 5.00, 4.69, 4.69, 4.69, 5.00, 5.00, 4.21, 3.99, 3.79, 3.91, 4.09),
    (5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 4.69, 4.21, 4.21, 4.39, 5.00, 5.00),
    (5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 4.69, 4.69, 4.69, 5.00, 5.00, 5.00),
    (5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00),
    (5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00),
    (5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00),
    (5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00),
)

#: The penalty for a proline that is followed by another, over 52 disordered and 3,800 folded
#: phi/psi pairs from the same whole models as :data:`_RAMA_PENALTY_PRO`.
#:
#: The next ring's CD sits where a psi of -120 to -60 would put this residue's CB, so real Pro-Pro
#: pairs don't go there: 0.02% of them, against 94% at 120 to 180 and 5% in the helical -60 to
#: -30. The proline map charges as little as 0.66 for it.
#:
#: Not smoothed at all, because -90 to -60 is empty and the bin beside it is helix. And never below
#: :data:`_RAMA_PENALTY_PRO`, with psi's own share capped at 3.0, so that a bad psi always costs
#: less than a phi the ring can't close on. MEASURED with both capped at 5.0: 4 of 100 first
#: prolines escaped a bad psi by going to phi 149 to 167, and 3 frames of 50 ended above +10,000
#: kcal/mol.
#:
#: MEASURED on that STARLING ensemble, all-atom energies after ``pyabsinth repack --backbone all``,
#: with prolines' alpha-carbon angles held to 130 degrees (:mod:`~dodo.construct.ca_adjust`), which
#: is what makes most of the difference: median -1083 -> -1326 kcal/mol from the angles alone and
#: -1343 with this map, frames below zero 47 -> 47 -> 49.
#:
#: The same kind of map for every residue before a proline is not shipped. On 200 AlphaFold models
#: it takes the prolines' N, C and O error from 0.399 to 0.38 A, but on that ensemble it bends
#: N-CA-C to get its psi, and the energies are worse: higher in 39 frames of 50 with a cap of 5.0
#: and in 33 with one of 2.0.
_RAMA_PENALTY_PRO_PRO: Final[tuple[tuple[float, ...], ...]] = (
    (5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 4.69, 4.69, 4.69),
    (3.74, 4.39, 4.69, 4.69, 5.00, 5.00, 5.00, 4.69, 4.39, 4.39, 3.74, 3.74),
    (3.00, 3.69, 5.00, 5.00, 3.04, 3.00, 3.00, 3.10, 3.00, 3.00, 3.00, 2.62),
    (1.37, 3.00, 3.00, 3.00, 1.92, 3.00, 3.00, 3.00, 3.00, 0.66, 0.03, 0.06),
    (3.00, 5.00, 3.00, 3.00, 1.43, 3.00, 3.00, 3.00, 3.00, 1.06, 0.29, 0.78),
    (4.69, 5.00, 4.69, 4.69, 4.69, 5.00, 5.00, 4.21, 3.99, 3.79, 3.91, 4.09),
    (5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 4.69, 4.21, 4.21, 4.39, 5.00, 5.00),
    (5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 4.69, 4.69, 4.69, 5.00, 5.00, 5.00),
    (5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00),
    (5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00),
    (5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00),
    (5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00),
)

#: Residue classes the Ramachandran prior tells apart, as the index of each one's map in
#: :data:`_RAMA_TABLES`. ``ANY`` is the map made over every residue, and is what a refinement
#: given no classes uses for all of them.
RESIDUE_CLASS_ANY: Final[int] = 0
RESIDUE_CLASS_GLY: Final[int] = 1
RESIDUE_CLASS_PRO: Final[int] = 2

#: The maps as one array, ``(3, 12, 12)``, in the order of the classes above.
_RAMA_TABLES: Final[np.ndarray] = np.asarray(
    [_RAMA_PENALTY, _RAMA_PENALTY_GLY, _RAMA_PENALTY_PRO], dtype=np.float64
)

#: Every map a residue can be scored on: the classes' own, then a proline's before a proline.
_ALL_RAMA_TABLES: Final[np.ndarray] = np.concatenate(
    [_RAMA_TABLES, np.asarray([_RAMA_PENALTY_PRO_PRO], dtype=np.float64)]
)
_PRO_PRO_MAP: Final[int] = _RAMA_TABLES.shape[0]

#: How the peptide after a proline is turned over (:func:`_turn_over_after_prolines`): how many
#: units either side of it are re-swept, and the half-widths of those sweeps in degrees. The
#: neighbours go first, over everything and then more finely, while the turned unit holds still;
#: then all of them together, narrowing. MEASURED: a reach of 3, or repeating the pass until
#: nothing turns, changes no more than 1 flipped peptide in 2,441 before glycine and 4 elsewhere.
_TURN_REACH: Final[int] = 2
_TURN_NEIGHBOUR_SPANS: Final[tuple[float, ...]] = (180.0, 60.0)
_TURN_JOINT_SPANS: Final[tuple[float, ...]] = (60.0, 30.0, 15.0, 8.0, 4.0)


def _turn_over_after_prolines(
    prolines: np.ndarray,
    swept: tuple[int, int],
    live_points: np.ndarray,
    azimuths: np.ndarray,
    *,
    turn: Callable[[int, float], None],
    sweep_units: Callable[[int, int, float], object],
    energy: Callable[[], float],
    tolerance: float,
) -> float:
    """Try the other face of the peptide after each proline, and keep it where it scores better.

    The sweeps turn one peptide at a time, and turning over the one after a proline is a move
    they cannot make: half way there, the proline or the residue after it is somewhere its map
    forbids, and only once the neighbours have followed is the other face the better one. It
    matters most before a glycine, which is at home on either side of phi = 0: half of real
    proline-glycine pairs have the glycine at phi > 0, as in a type II turn, and that is the
    face that got lost.

    So the move is made whole: the peptide is turned by 180 degrees, its neighbours settle round
    it, then all of them settle together. It is kept only if the WHOLE objective falls by more
    than ``tolerance``, so this can improve a refinement and never worsen it.

    MEASURED on 200 non-human AlphaFold models reduced to alpha carbons, pLDDT 70 or more:
    peptides more than 90 degrees of psi from the model's own, after 158 prolines that precede a
    glycine, 36 -> 3 (25 with no proline map at all); the N, C and O error of all 2,441 prolines,
    0.463 -> 0.399 A. On 101 other models, 20 -> 1 of 91 and 0.415 -> 0.339 A.

    Parameters
    ----------
    prolines
        Residue index of each proline. Unit ``i`` is the peptide after residue ``i``.
    swept
        The half-open range of units that may move.
    live_points, azimuths
        The refinement's live state, changed in place.
    turn
        ``turn(unit, azimuth)`` places one unit at an azimuth in degrees.
    sweep_units
        ``sweep_units(first, end, span)`` runs one sweep over a range of units.
    energy
        The whole region's objective, as it stands.
    tolerance
        The least improvement worth keeping, in the objective's units.

    Returns
    -------
    float
        The objective at the end.
    """
    first_unit, end_unit = swept
    best = energy()
    for unit in prolines[(prolines >= first_unit) & (prolines < end_unit)].tolist():
        points_before, azimuths_before = live_points.copy(), azimuths.copy()
        first = max(first_unit, unit - _TURN_REACH)
        end = min(end_unit, unit + 1 + _TURN_REACH)

        turn(unit, float(azimuths[unit]) + 180.0)
        for span in _TURN_NEIGHBOUR_SPANS:
            sweep_units(first, unit, span)
            sweep_units(unit + 1, end, span)
        for span in _TURN_JOINT_SPANS:
            sweep_units(first, end, span)

        turned = energy()
        if turned < best - tolerance:
            best = turned
        else:
            live_points[:] = points_before
            azimuths[:] = azimuths_before
    return best


def residue_classes(residue_names: Sequence[str] | np.ndarray) -> np.ndarray:
    """Return the Ramachandran class of each residue, from its name.

    Glycine and proline are classes of their own; everything else -- unknown names included -- is
    scored on the map made over every residue.

    Parameters
    ----------
    residue_names : sequence of str or numpy.ndarray
        ``(n_residues,)`` three-letter names, in either case.

    Returns
    -------
    numpy.ndarray
        ``(n_residues,)`` of :data:`RESIDUE_CLASS_ANY`, :data:`RESIDUE_CLASS_GLY` and
        :data:`RESIDUE_CLASS_PRO`.
    """
    names = np.char.upper(np.asarray(residue_names, dtype=str))
    classes = np.full(names.shape[0], RESIDUE_CLASS_ANY, dtype=np.int64)
    classes[names == "GLY"] = RESIDUE_CLASS_GLY
    classes[names == "PRO"] = RESIDUE_CLASS_PRO
    return classes


def _angles_batch(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
    """Angle a-b-c in degrees, broadcasting over leading axes."""
    v1 = _unit(a - b)
    v2 = _unit(c - b)
    degrees: np.ndarray = np.degrees(np.arccos(np.clip((v1 * v2).sum(-1), -1.0, 1.0)))
    return degrees


def _dihedrals_batch(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> np.ndarray:
    """Dihedral p0-p1-p2-p3 in degrees, broadcasting over leading axes."""
    b1 = _unit(p2 - p1)
    d0 = p0 - p1
    d3 = p3 - p2
    v = d0 - (d0 * b1).sum(-1, keepdims=True) * b1
    w = d3 - (d3 * b1).sum(-1, keepdims=True) * b1
    degrees: np.ndarray = np.degrees(np.arctan2((_cross(b1, v) * w).sum(-1), (v * w).sum(-1)))
    return degrees


def _place_units_batch(
    ca_a: np.ndarray,
    ca_b: np.ndarray,
    azimuths_degrees: np.ndarray,
    geometry: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Place C(i) and N(i+1) for one peptide unit at MANY azimuths at once.

    ``geometry`` is the unit's row from :func:`peptide_unit_geometry`; the trans unit when omitted.
    """
    axis, first, second = _azimuth_frame(ca_a, ca_b)
    psi = np.radians(np.asarray(azimuths_degrees, dtype=np.float64))[:, None]
    radial = np.cos(psi) * first + np.sin(psi) * second
    cos_c, sin_c, cos_n, sin_n = _TRANS_UNIT if geometry is None else geometry
    c = ca_a + CA_C_BOND_LENGTH * (cos_c * axis + sin_c * radial)
    n = ca_b + N_CA_BOND_LENGTH * (-cos_n * axis - sin_n * radial)
    return c, n


def _place_oxygen_batch(ca: np.ndarray, c: np.ndarray, n_next: np.ndarray) -> np.ndarray:
    """Vectorized :func:`_place_oxygen`."""
    to_ca = _unit(ca - c)
    to_n = _unit(n_next - c)
    normal = _cross(to_ca, to_n)
    norm = np.linalg.norm(normal, axis=-1, keepdims=True)
    safe = np.divide(normal, np.maximum(norm, 1e-12))
    normal = np.where(norm > 1e-9, safe, np.array([0.0, 0.0, 1.0]))
    angle = np.radians(CA_C_O_ANGLE)
    cos, sin = np.cos(-angle), np.sin(-angle)
    dotted = (normal * to_ca).sum(-1, keepdims=True)
    direction = to_ca * cos + _cross(normal, to_ca) * sin + normal * dotted * (1.0 - cos)
    placed: np.ndarray = c + C_O_BOND_LENGTH * direction
    return placed


def _load_kernel() -> Any:
    """Return the compiled kernel module, or None when numba is not importable.

    Cached on the function, so a missing numba costs one failed import per process rather than
    one per region. Deliberately tolerant: numba is a base dependency, but a platform without a
    wheel, or a numpy it has not caught up with, should fall back rather than fail a rebuild.
    """
    cached = getattr(_load_kernel, "_cached", "unset")
    if cached == "unset":
        try:
            from . import backbone_kernel
        except Exception as exc:
            cached = None
            # Kept, so that whoever reports the fallback can say WHY without importing again --
            # a second import would only show what happens now, not what happened then.
            _load_kernel._error = f"{type(exc).__name__}: {exc}"  # type: ignore[attr-defined]
        else:
            cached = backbone_kernel
        _load_kernel._cached = cached  # type: ignore[attr-defined]
    return cached


#: How the numpy path's cost is put to a user, kept in one place so that every note agrees.
#: MEASURED against the compiled kernel, same process, steady state: 47x on refinement alone (20
#: all-atom frames, 4,643 residues), 24x to 34x on a whole backbone pass (dnmt3a, arf19, p300),
#: and 14x and 32x on ``add-backbone`` (ten frames of a diffusion-model trajectory, where the
#: clash polish dominates; dnmt3a as a trace). It read "about ten times" until the kernel stopped
#: scanning the padded slots of its neighbour rows, which made the compiled path 2.2x faster and
#: this ratio that much larger.
NUMPY_PATH_COST: Final[str] = "tens of times slower than the compiled kernel (measured 14x to 47x)"

#: How :attr:`RefinementResult.fallback_reason` begins when the numpy path ran because the kernel
#: module could not be imported at all -- as opposed to one region overflowing its tables. A caller
#: summarising many regions tells the two apart by this prefix.
KERNEL_IMPORT_FALLBACK: Final[str] = "the compiled kernel could not be imported"


def _cap_fallback_reason(error: Exception) -> str:
    """Say, for a result's ``fallback_reason``, that a region overflowed the kernel's tables."""
    needed = getattr(error, "needed", None)
    held = getattr(_load_kernel(), "MAX_NEIGHBOURS", None)
    if needed is None or held is None:
        return f"a neighbour table of the compiled kernel overflowed ({error})"
    return (
        f"a peptide unit has {needed} neighbours within its clash shell and the compiled "
        f"kernel's tables hold {held}"
    )


def kernel_import_error() -> str | None:
    """Return why the compiled kernel failed to import in this process, if the loader knows.

    ``None`` both when the kernel imported and when the loader's verdict was set without an
    import having failed here (a test forcing the numpy path, say).
    """
    if getattr(_load_kernel, "_cached", "unset") is not None:
        return None
    reason: str | None = getattr(_load_kernel, "_error", None)
    return reason


def refine_backbone(
    ca_xyz: np.ndarray,
    n_xyz: np.ndarray,
    c_xyz: np.ndarray,
    *,
    obstacles: np.ndarray | None = None,
    clash_distance: float = DEFAULT_CLASH_DISTANCE,
    angle_weight: float = 0.124,
    clash_weight: float = 40.0,
    rama_weight: float = 20.0,
    max_sweeps: int = 30,
    tolerance: float = 0.25,
    candidates: int = 24,
    backend: str = "auto",
    o_xyz: np.ndarray | None = None,
    fixed_first: bool = False,
    fixed_last: bool = False,
    azimuth_prior: np.ndarray | None = None,
    residue_classes: np.ndarray | None = None,
    before_proline: np.ndarray | None = None,
) -> RefinementResult:
    """Refine N, C and O of a backbone, holding the alpha carbons fixed.

    Parameters
    ----------
    ca_xyz
        ``(n_residues, 3)`` alpha carbons. Not modified.
    n_xyz, c_xyz
        Starting backbone, as produced by
        :func:`~dodo.construct.ca_backbone.backbone_from_ca`. Used only to seed each azimuth.
    obstacles
        ``(n_obstacles, 3)`` coordinates of atoms DODO did not build -- folded-domain side chains
        especially -- which the refined backbone must avoid.
    clash_distance
        Separation, in Angstroms, inside which a refined backbone atom's overlap with any other
        atom starts to cost: squared overlap, weighted by ``clash_weight``. Pairs within three
        bonds of each other are close for covalent reasons and are not scored.

        Separately from that slope, two generated atoms -- or a generated atom and one of the
        region's alpha carbons -- that are closer than the validator's own limit for their two
        elements (:func:`contact_limits`) cost a fixed step, so that a contact ``dodo validate``
        would report is never the price of a better angle or dihedral. The step is off when
        ``clash_weight`` is zero. Obstacles carry no element here, so only the slope holds a
        generated atom off them.
    angle_weight, clash_weight, rama_weight
        Relative weights of the N-CA-C term, the clash term and the Ramachandran term. Clashes
        dominate by design: a steric overlap is a hard error, a strained angle a soft one.

        These defaults were TUNED against truth rather than chosen, and the balance matters more
        than it looks. ``angle_weight`` is 1/2.84**2, which expresses the angle deviation in units
        of its real measured spread. Getting it wrong in either direction makes the refinement
        worse than doing nothing:

        ===================  =====  =====  =====  =========
        weights              N      C      O      angle sd
        ===================  =====  =====  =====  =========
        unrefined            0.190  0.291  0.838  11.54
        angle=1.0 rama=1     0.250  0.349  1.075   1.32
        angle=0.124 rama=1   0.205  0.272  0.821   1.84
        **0.124 / 20**       0.170  0.217  0.634   3.37
        angle=0.05 rama=50   0.174  0.225  0.658   5.52
        ===================  =====  =====  =====  =========

        Errors in Angstroms against all-atom simulation, over 1,640 residues; the real N-CA-C
        spread in that data is 2.93 degrees.

        At ``angle=1.0`` the angle term dominates and drives the N-CA-C spread to 1.32 degrees --
        *tighter than the real 2.93* -- by moving every atom further from where it belongs. An
        over-tightened geometric term is not a better structure.
    max_sweeps, tolerance
        Coordinate-descent limits. Refinement stops after the first sweep that improves the
        objective by ``tolerance`` or less -- or that moves no azimuth at all -- and otherwise
        after ``max_sweeps`` sweeps.

        ``tolerance`` is in the OBJECTIVE's units, the same arbitrary units as
        ``energy_before``/``energy_after``, not in degrees: it is compared with the drop in the
        sum, over one sweep, of every unit's accepted score. (It cannot usefully be an angle. The
        candidate grid narrows as ``180 / (1 + sweep)`` degrees over ``candidates`` points, so the
        smallest non-zero move available is 15.65 degrees on the first sweep and still 0.52 on the
        thirtieth.) MEASURED on a 217-residue all-atom frame: 0.25 stops after 18 sweeps, 5.0
        after 9 and 30.0 after 7, with the final objective 0.6% and 1.0% higher.
    candidates
        Azimuths tried per unit per sweep, at least 2. Deterministic grid, refined around the
        incumbent.
    backend
        ``"auto"`` (the compiled kernel when it can be used, the numpy path when it cannot),
        ``"numba"`` (the kernel, or an error) or ``"numpy"``. Under ``"auto"`` the numpy path
        takes over for a region when the kernel module cannot be imported or when the region
        overflows one of the kernel's neighbour tables;
        :attr:`RefinementResult.backend` and :attr:`RefinementResult.fallback_reason` say which
        ran and why.
    fixed_first, fixed_last
        Say that the first (last) residue given is not part of the region at all but the FIXED
        residue the region is bonded to -- a folded residue at a seam -- and that the peptide
        joining the two is a boundary condition rather than something to refine.

        With ``fixed_first`` the first residue's N, C and O are the atoms given (``n_xyz[0]``,
        ``c_xyz[0]``, ``o_xyz[0]``), the N of the second residue (``n_xyz[1]``, bonded to that C)
        is fixed where it is given, and the first peptide unit is never turned. ``fixed_last``
        is the mirror: the last residue's N, C and O are as given, the C and O of the residue
        before it (``c_xyz[-2]``, ``o_xyz[-2]``) are fixed, and the last unit is never turned.

        Nothing else changes, and that is the point: the fixed atoms sit in the same arrays as
        the generated ones, so they have an element and a place in the chain. The units beside
        them are scored against them exactly as against any other atom of the region -- pairs
        within three bonds left out, a contact below the validator's limit priced as a step --
        and the region's first and last residues have an N-CA-C angle, a phi and a psi that are
        scored, where a region refined on its own leaves its two end residues unscored and has
        those three atoms patched on afterwards.
    o_xyz
        ``(n_residues, 3)``. Read only for the fixed rows above -- every other oxygen follows
        from its own C and the next N -- and required when either flag is set.
    residue_classes
        ``(n_residues,)`` of :data:`RESIDUE_CLASS_ANY`, :data:`RESIDUE_CLASS_GLY` and
        :data:`RESIDUE_CLASS_PRO` (see :func:`residue_classes`): which Ramachandran map each
        residue's phi and psi are scored on. ``None``, the default, scores every residue on the
        one map made over all residues
        together, which is what this did before the classes existed.
    before_proline
        ``(n_residues,)`` booleans: which residues have a proline bonded after them. A proline
        that does is scored on a map of its own (:data:`_RAMA_PENALTY_PRO_PRO`); for any other
        class it makes no difference. ``None``, the default, is no residue at all.
    azimuth_prior
        ``(n_residues - 1,)``, one non-negative strength per peptide unit, or ``None`` for no
        prior at all. A unit with strength ``k`` pays ``k * (1 - cos(a - a0))`` for sitting at
        azimuth ``a`` where ``a0`` is the azimuth it STARTED at -- the placement it was handed.
        It is how the refinement is told that some placements are known far better than others:
        the lookup table that makes them is nearly certain about a unit inside a helix and
        knows almost nothing about one in a disordered stretch, and without this the objective
        treats both starting points as equally disposable.

    Returns
    -------
    RefinementResult
        Refined coordinates and what happened.

    Raises
    ------
    ~dodo.exceptions.GeometryError
        If the inputs disagree in length, contain a non-finite coordinate (the obstacles
        included), or two consecutive alpha carbons coincide. Raised before either backend runs,
        so both refuse the same inputs with the same error.
    ~dodo.exceptions.InvalidParameterError
        If ``backend`` is not one of the three names or ``candidates`` is below 2.
    ~dodo.exceptions.MissingDependencyError
        If ``backend="numba"`` and the compiled kernel cannot be imported.
    """
    ca = np.asarray(ca_xyz, dtype=np.float64)
    n_start = np.asarray(n_xyz, dtype=np.float64)
    c_start = np.asarray(c_xyz, dtype=np.float64)
    if ca.ndim != 2 or ca.shape[1] != 3:
        raise GeometryError(f"Expected alpha carbons shaped (n_residues, 3), got {ca.shape}.")
    if n_start.shape != ca.shape or c_start.shape != ca.shape:
        raise GeometryError(
            f"N, C and CA arrays must have matching shapes; got {n_start.shape}, "
            f"{c_start.shape} and {ca.shape}."
        )
    if ca.shape[0] < 3:
        raise GeometryError(
            f"Refinement needs at least three residues to have an N-CA-C angle to refine, got "
            f"{ca.shape[0]}."
        )
    for name, array in (("ca_xyz", ca), ("n_xyz", n_start), ("c_xyz", c_start)):
        if not np.all(np.isfinite(array)):
            raise GeometryError(f"{name} contains a non-finite value.")
    classes = np.zeros(ca.shape[0], dtype=np.int64)
    if residue_classes is not None:
        classes = np.asarray(residue_classes, dtype=np.int64)
        if classes.shape != (ca.shape[0],):
            raise GeometryError(
                f"residue_classes must hold one class per residue, shape ({ca.shape[0]},); got "
                f"{classes.shape}."
            )
        if bool(np.any(classes < 0)) or bool(np.any(classes >= _RAMA_TABLES.shape[0])):
            raise InvalidParameterError(
                f"residue_classes must be RESIDUE_CLASS_ANY ({RESIDUE_CLASS_ANY}), "
                f"RESIDUE_CLASS_GLY ({RESIDUE_CLASS_GLY}) or "
                f"RESIDUE_CLASS_PRO ({RESIDUE_CLASS_PRO})."
            )
    # Which map each residue is scored on: its class's own, but for a proline before a proline.
    map_index = classes
    if before_proline is not None:
        precedes = np.asarray(before_proline, dtype=bool)
        if precedes.shape != (ca.shape[0],):
            raise GeometryError(
                f"before_proline must hold one flag per residue, shape ({ca.shape[0]},); got "
                f"{precedes.shape}."
            )
        map_index = np.where(precedes & (classes == RESIDUE_CLASS_PRO), _PRO_PRO_MAP, classes)
    prior: np.ndarray | None = None
    if azimuth_prior is not None:
        prior = np.asarray(azimuth_prior, dtype=np.float64)
        if prior.shape != (ca.shape[0] - 1,):
            raise GeometryError(
                f"azimuth_prior must hold one strength per peptide unit, shape "
                f"({ca.shape[0] - 1},); got {prior.shape}."
            )
        if not np.all(np.isfinite(prior)) or bool(np.any(prior < 0.0)):
            raise InvalidParameterError("azimuth_prior must be finite and non-negative.")
    # The units that are turned: all of them, less a fixed one at either end.
    first_unit = 1 if fixed_first else 0
    end_unit = ca.shape[0] - 1 - (1 if fixed_last else 0)
    o_given: np.ndarray | None = None
    if fixed_first or fixed_last:
        if o_xyz is None:
            raise InvalidParameterError(
                "fixed_first / fixed_last need o_xyz: a fixed residue's oxygen is an atom of the "
                "input and cannot be derived."
            )
        o_given = np.asarray(o_xyz, dtype=np.float64)
        if o_given.shape != ca.shape:
            raise GeometryError(
                f"o_xyz must be shaped like the alpha carbons, {ca.shape}; got {o_given.shape}."
            )
        fixed_rows = ([0] if fixed_first else []) + ([-2, -1] if fixed_last else [])
        if not np.all(np.isfinite(o_given[fixed_rows])):
            raise GeometryError("o_xyz contains a non-finite value in a fixed row.")
        if end_unit <= first_unit:
            raise GeometryError(
                f"Nothing to refine: {ca.shape[0]} residue(s) with "
                f"{int(fixed_first) + int(fixed_last)} fixed end(s) leave no peptide unit to turn."
            )
    # Everything below divides by a virtual bond's length. Refused here, for both backends alike:
    # left to them, the compiled path died on a bare ZeroDivisionError and the numpy path floored
    # the divisor and returned a backbone built on a frame that does not exist.
    spacing = np.linalg.norm(np.diff(ca, axis=0), axis=1)
    if np.any(spacing < 1e-9):
        raise GeometryError(
            "Two consecutive alpha carbons coincide, giving a zero-length virtual bond."
        )
    # A contact the validator would report, between two atoms this refinement places or between
    # one and an alpha carbon of the region, costs a step (see _CONTACT_PENALTY). Part of the
    # clash term, so switched off with it.
    contact2 = np.square(contact_limits() + _CONTACT_ROUNDING)
    contact_step = _CONTACT_PENALTY if clash_weight > 0.0 else 0.0
    # Each unit's rigid geometry: trans, or cis where its alpha carbons are too close to be trans.
    # Decided once, here, and handed to both backends, so they place every unit identically.
    geometry, is_cis = peptide_unit_geometry(spacing)

    n_res = ca.shape[0]
    n_units = n_res - 1
    obstacle_points = None if obstacles is None else np.asarray(obstacles, dtype=np.float64)
    if obstacle_points is not None:
        if obstacle_points.size == 0:
            obstacle_points = None
        elif obstacle_points.ndim != 2 or obstacle_points.shape[1] != 3:
            raise GeometryError(
                f"Expected obstacles shaped (n_obstacles, 3), got {obstacle_points.shape}."
            )
        elif not np.all(np.isfinite(obstacle_points)):
            # The compiled path used to carry such a row along without complaint and the numpy path
            # died inside scipy on "data must be finite"; neither is an answer.
            raise GeometryError("obstacles contains a non-finite value.")

    if backend not in ("auto", "numba", "numpy"):
        raise InvalidParameterError(f"Unknown backend {backend!r}. Use 'auto', 'numba' or 'numpy'.")
    if (
        isinstance(candidates, bool)
        or not isinstance(candidates, (int, np.integer))
        or candidates < 2
    ):
        # One candidate is no search, and the compiled grid divides by ``candidates - 1``.
        raise InvalidParameterError(
            f"candidates must be an integer of at least 2 (azimuths tried per unit per sweep), "
            f"got {candidates!r}."
        )
    kernel = None if backend == "numpy" else _load_kernel()
    if kernel is None and backend == "numba":
        # Only reachable by asking for the kernel BY NAME, which is a Python-API choice: the
        # default (and the command line, which exposes no backend) is "auto", and that refines
        # on the numpy path and says so instead of raising.
        raise MissingDependencyError(
            "numba",
            "refine_backbone(backend='numba') -- the compiled refinement kernel, tens of times "
            "faster than the pure-numpy path that gives the same result, which the default "
            "backend='auto' falls back to by itself and backend='numpy' selects by name --",
            extra="fast",
        )
    # Why the numpy path is about to run although the kernel was wanted, if it is. Reported on the
    # result rather than swallowed: the two paths agree to rounding, but one is far slower.
    fallback_reason: str | None = None
    if kernel is None and backend == "auto":
        detail = kernel_import_error()
        fallback_reason = KERNEL_IMPORT_FALLBACK + (f" ({detail})" if detail else "")

    # One object per region, holding the neighbour tables the compiled sweep AND the compiled energy
    # both read. Built here rather than inside either of them so the fixed tables -- a KD-tree over
    # every obstacle in the structure -- are built once for the region instead of once per use.
    #
    # Not built at all with no sweeps to run: there is then nothing for the kernel to do, so the
    # numpy path is the only path, for the energy as well. That keeps `max_sweeps=0` bit-comparable
    # between backends, which is what `test_zero_sweeps_behaves_the_same_either_way` asks for.
    compiled: Any | None = None
    # The one kernel failure that means "refine this region on the numpy path instead".
    cap_error: type[Exception] = GeometryError if kernel is None else kernel.NeighbourCapError
    if kernel is not None and max_sweeps > 0:
        try:
            compiled = kernel.RegionKernel(
                ca,
                obstacles=obstacle_points,
                clash_distance=clash_distance,
                angle_weight=angle_weight,
                clash_weight=clash_weight,
                rama_weight=rama_weight,
                rama_table=_ALL_RAMA_TABLES,
                rama_classes=map_index,
                geometry=geometry,
                contact_limits=np.sqrt(contact2),
                contact_step=contact_step,
                swept=(first_unit, end_unit),
            )
        except cap_error as exc:
            # The kernel's neighbour tables hold MAX_NEIGHBOURS rows per movable atom, and the
            # fixed-atom crowding around a region is set by the INPUT -- folded-domain atoms packed
            # however the structure packs them -- so no fixed cap is provably enough (measured:
            # p300's worst shell held 43, then corpus structure Q9C000 produced 54). A region past
            # the cap is not a failed rebuild; it is a region the compiled path cannot score without
            # silently truncating the objective. The numpy path scores the same objective with no
            # cap, so under ``backend="auto"`` degrade to it for this region. An explicit
            # ``backend="numba"`` keeps the loud error: the caller asked for the kernel by name.
            if backend == "numba":
                raise
            compiled = None
            fallback_reason = _cap_fallback_reason(exc)

    from scipy.spatial import cKDTree

    # Seed each azimuth from the starting placement, so refinement begins where the table put it.
    # Every unit at once: a unit's frame depends only on its own two alpha carbons.
    axes, firsts, seconds = _azimuth_frames(ca[:-1], ca[1:])
    offsets = c_start[:-1] - ca[:-1]
    radials = offsets - (offsets * axes).sum(-1, keepdims=True) * axes
    azimuths: np.ndarray = np.degrees(
        np.arctan2((radials * seconds).sum(-1), (radials * firsts).sum(-1))
    )
    # Where each unit was placed: the centre of its prior, if it has one.
    placed_azimuths = azimuths.copy()
    if prior is not None and compiled is not None:
        compiled.set_prior(placed_azimuths, prior)

    # Live state, updated in place. The objective is LOCAL -- changing one azimuth moves exactly
    # three atoms, C(i), N(i+1) and O(i) -- so a candidate is scored by recomputing only the terms
    # that touch them. Scoring the whole chain per candidate is O(sweeps x units x candidates x N)
    # and was measured at over ten minutes for ten chains; this is O(sweeps x units x candidates).
    # ONE buffer, with n/c/o as views into it rather than three separate arrays.
    #
    # This is the difference between a refinement that finishes and one that looks hung. The clash
    # term needs every movable atom as a single (3N, 3) block to index into, and it used to build
    # that block with np.vstack INSIDE the scoring function -- which runs three times per unit per
    # sweep. On p300 that is roughly 137,000 rebuilds of a 1,500-atom array for one structure, and
    # it was 21.5 of the 21.6 seconds `--backbone` added. Writing through views means the block is
    # always current and never rebuilt.
    live_points = np.empty((3 * n_res, 3), dtype=np.float64)
    n_live = live_points[:n_res]
    c_live = live_points[n_res : 2 * n_res]
    o_live = live_points[2 * n_res :]
    n_live[:] = n_start
    c_live[:] = c_start
    o_live[:] = c_start
    # Canonicalize onto the rigid unit at those azimuths -- :func:`_place_unit` and
    # :func:`_place_oxygen` for every unit in one pass, reusing the frames built for the seeding.
    seeded = np.radians(azimuths)[:, None]
    spokes = np.cos(seeded) * firsts + np.sin(seeded) * seconds
    # Only the units that turn are put on the rigid unit. A fixed end unit holds real atoms --
    # a folded residue's C and O, a seam N -- which stay exactly where they were given.
    turned = slice(first_unit, end_unit)
    next_residue = slice(first_unit + 1, end_unit + 1)
    c_live[turned] = (
        ca[:-1] + CA_C_BOND_LENGTH * (geometry[:, 0:1] * axes + geometry[:, 1:2] * spokes)
    )[turned]
    n_live[next_residue] = (
        ca[1:] + N_CA_BOND_LENGTH * (-geometry[:, 2:3] * axes + geometry[:, 3:4] * (-spokes))
    )[turned]
    o_live[turned] = _place_oxygen_batch(ca[turned], c_live[turned], n_live[next_residue])
    if fixed_first and o_given is not None:
        o_live[0] = o_given[0]
    if fixed_last and o_given is not None:
        o_live[-2:] = o_given[-2:]
    else:
        # Not _place_oxygen with an invented next N along CA->C: that N is collinear with the
        # bond, so the carbonyl plane is undefined. See
        # :func:`~dodo.construct.ca_backbone._terminal_oxygen`.
        o_live[-1] = _terminal_oxygen(
            ca[-1], c_live[-1], n_live[-1], _end_row(ca[-1], ca[-2], ca[-3])
        )

    # Per unit, the fixed atoms it could ever clash with. Precomputed ONCE: the movable atoms
    # travel on small circles (C 0.56 A radius, N 0.38, O further), so a generous local shell
    # covers every candidate azimuth and the inner loop needs no tree query at all. Atoms that are
    # close for covalent reasons are excluded by bond count; ignoring that entirely counted 14,859
    # "clashes" across 2,559 residues where the true number was 1.
    reach = clash_distance + NEIGHBOUR_SHELL
    # The backbone must also avoid ITSELF, which is a separate problem from avoiding the fixed
    # atoms above and was originally missed. The alpha carbons are guaranteed 3.2 A apart by the
    # engine that placed them, so a CA trace cannot self-intersect -- but the atoms hung off it
    # can, and a carbonyl oxygen points away from the chain by design. Measured on arf19, scoring
    # against fixed atoms alone left 15 steric clashes where the CA-only output had none, every
    # one of them between two generated backbone atoms 6 to 45 residues apart, the worst an N and
    # an O 1.362 A apart. Nothing in the objective was looking at them.
    #
    # These partners move as refinement proceeds, so unlike the fixed ones they cannot be
    # precomputed once. They are rebuilt once per sweep instead: one tree over 3N points plus
    # n_units queries, which is negligible beside the candidate scoring it guards.
    # The three atoms one azimuth moves, and which residue each belongs to. Every exclusion below
    # is computed per MOVABLE ATOM rather than per unit, because C(unit), N(unit+1) and O(unit) sit
    # at different points in the bond graph and so have genuinely different neighbours.
    movable_kinds: tuple[tuple[str, int], ...] = (("C", 0), ("N", 1), ("O", 0))
    # Each one's row of ``contact2`` (nitrogen, carbon, oxygen).
    own_kind = (1, 0, 2)
    movable_residue_of = np.tile(np.arange(n_res), 3)
    movable_kind_of = np.repeat(np.asarray(["N", "C", "O"]), n_res)

    # Fixed-atom neighbours, per unit and per movable atom. Obstacle points carry no residue, so
    # they are never excluded; the alpha carbons, which occupy the first n_res rows, are.
    #
    # Built only when the numpy path runs, because otherwise nothing reads them: the compiled
    # sweep and the compiled energy both use the equivalent padded tables inside `compiled`.
    # Building them anyway meant a KD-tree over 12,517 obstacles plus 3 x n_units Python
    # `_bond_separation` comprehensions per region, thrown away.
    fixed = ca
    fixed_neighbours: list[list[np.ndarray]] = []

    def build_fixed_neighbours() -> None:
        nonlocal fixed
        if obstacle_points is not None:
            fixed = np.vstack([ca, obstacle_points])
        fixed_tree = cKDTree(fixed)
        for unit in range(n_units):
            midpoint = 0.5 * (ca[unit] + ca[unit + 1])
            found = np.asarray(fixed_tree.query_ball_point(midpoint, reach), dtype=np.int64)
            # In row order, not the tree's traversal order. The clash term is a floating-point sum
            # over these, so its last bit depends on their order, and the tree's order depends on
            # every point it was built over -- including atoms far outside any shell. Sorted, the
            # result is a function of the atoms within reach alone: handing this function a
            # region's local obstacles or the whole structure's gives the same bits.
            found.sort()
            per_atom: list[np.ndarray] = []
            for kind, offset in movable_kinds:
                is_ca = found < n_res
                separation = np.array(
                    [
                        _bond_separation(kind, unit + offset, "CA", int(j))
                        if j < n_res
                        else _BONDED_SEPARATION + 1
                        for j in found
                    ],
                    dtype=np.int64,
                )
                per_atom.append(found[~(is_ca & (separation <= _BONDED_SEPARATION))])
            fixed_neighbours.append(per_atom)

    # The backbone must also avoid ITSELF, which is a separate problem from avoiding the fixed
    # atoms above and was originally missed. The alpha carbons are guaranteed 3.2 A apart by the
    # engine that placed them, so a CA trace cannot self-intersect -- but the atoms hung off it
    # can, and a carbonyl oxygen points away from the chain by design. Measured on arf19, scoring
    # against fixed atoms alone left 15 steric clashes where the CA-only output had none, every
    # one of them between two generated backbone atoms 6 to 45 residues apart, the worst an N and
    # an O 1.362 A apart. Nothing in the objective was looking at them.
    #
    # These partners move as refinement proceeds, so unlike the fixed ones they cannot be
    # precomputed once. They are rebuilt once per sweep instead: one tree over 3N points plus
    # n_units queries, which is negligible beside the candidate scoring it guards.
    movable_neighbours: list[list[np.ndarray]] = [
        [np.empty(0, dtype=np.int64)] * len(movable_kinds) for _ in range(n_units)
    ]

    def refresh_movable_neighbours(first: int, end: int) -> None:
        tree = cKDTree(live_points)
        for unit in range(first, end):
            midpoint = 0.5 * (ca[unit] + ca[unit + 1])
            found = np.asarray(tree.query_ball_point(midpoint, reach), dtype=np.int64)
            per_atom: list[np.ndarray] = []
            for kind, offset in movable_kinds:
                separation = np.array(
                    [
                        _bond_separation(
                            kind,
                            unit + offset,
                            str(movable_kind_of[j]),
                            int(movable_residue_of[j]),
                        )
                        for j in found
                    ],
                    dtype=np.int64,
                )
                per_atom.append(found[separation > _BONDED_SEPARATION])
            movable_neighbours[unit] = per_atom

    def clash_batch(points: np.ndarray, unit: int, which: int) -> np.ndarray:
        """Clash penalty for one movable atom at MANY candidate positions.

        ``which`` indexes :data:`movable_kinds`: 0 for this unit's C, 1 for its N, 2 for its O.
        """
        penalty = np.zeros(points.shape[0])
        # The validator's limits, squared, for this atom against a nitrogen, a carbon, an oxygen.
        contact_row = contact2[own_kind[which]]
        indices = fixed_neighbours[unit][which]
        if indices.size:
            squared = cdist(points, fixed[indices], metric="sqeuclidean")
            if contact_step:
                # Of the fixed atoms only the region's own alpha carbons have a known element.
                own_ca = indices < n_res
                if own_ca.any():
                    penalty += contact_step * np.count_nonzero(
                        squared[:, own_ca] < contact_row[1], axis=1
                    )
            penalty += _overlap_penalty(squared, clash_distance, clash_weight)
        moving = movable_neighbours[unit][which]
        if moving.size:
            squared = cdist(points, live_points[moving], metric="sqeuclidean")
            if contact_step:
                # The live buffer is every N, then every C, then every O: the block is the element.
                penalty += contact_step * np.count_nonzero(
                    squared < contact_row[moving // n_res][None, :], axis=1
                )
            penalty += _overlap_penalty(squared, clash_distance, clash_weight)
        return penalty

    def score_candidates(unit: int, azimuths_deg: np.ndarray) -> np.ndarray:
        """Everything a single azimuth can change, for every candidate at once."""
        c_new, n_new = _place_units_batch(ca[unit], ca[unit + 1], azimuths_deg, geometry[unit])
        o_new = _place_oxygen_batch(ca[unit], c_new, n_new)
        total = np.zeros(azimuths_deg.shape[0])

        # N-CA-C at residue `unit` uses N from the previous unit, which is fixed here.
        if 0 < unit < n_res - 1:
            observed = _angles_batch(n_live[unit][None, :], ca[unit][None, :], c_new)
            total += angle_weight * np.square(observed - N_CA_C_ANGLE)
            outside = (observed < N_CA_C_WINDOW_MIN) | (observed > N_CA_C_WINDOW_MAX)
            total += np.where(outside, _ANGLE_WINDOW_PENALTY, 0.0)
            phi = _dihedrals_batch(
                c_live[unit - 1][None, :], n_live[unit][None, :], ca[unit][None, :], c_new
            )
            psi = _dihedrals_batch(n_live[unit][None, :], ca[unit][None, :], c_new, n_new)
            total += rama_weight * np.square(
                _rama_penalty(phi, psi, _ALL_RAMA_TABLES[map_index[unit]])
            )

        # N-CA-C at residue `unit + 1` uses C from the next unit, also fixed here.
        if 0 < unit + 1 < n_res - 1:
            observed = _angles_batch(n_new, ca[unit + 1][None, :], c_live[unit + 1][None, :])
            total += angle_weight * np.square(observed - N_CA_C_ANGLE)
            outside = (observed < N_CA_C_WINDOW_MIN) | (observed > N_CA_C_WINDOW_MAX)
            total += np.where(outside, _ANGLE_WINDOW_PENALTY, 0.0)
            phi = _dihedrals_batch(c_new, n_new, ca[unit + 1][None, :], c_live[unit + 1][None, :])
            psi = _dihedrals_batch(
                n_new,
                ca[unit + 1][None, :],
                c_live[unit + 1][None, :],
                n_live[unit + 2][None, :] if unit + 2 < n_res else c_live[unit + 1][None, :],
            )
            total += rama_weight * np.square(
                _rama_penalty(phi, psi, _ALL_RAMA_TABLES[map_index[unit + 1]])
            )

        total += clash_batch(c_new, unit, 0)
        total += clash_batch(n_new, unit, 1)
        total += clash_batch(o_new, unit, 2)
        if prior is not None and prior[unit] != 0.0:
            total += prior[unit] * (1.0 - np.cos(np.radians(azimuths_deg - placed_azimuths[unit])))
        return total

    def apply(unit: int, azimuth: float) -> None:
        c_live[unit], n_live[unit + 1] = _place_unit(
            ca[unit], ca[unit + 1], azimuth, geometry[unit]
        )
        o_live[unit] = _place_oxygen(ca[unit], c_live[unit], n_live[unit + 1])
        if unit + 1 < end_unit:
            o_live[unit + 1] = _place_oxygen(ca[unit + 1], c_live[unit + 1], n_live[unit + 2])

    def turn(unit: int, azimuth: float) -> None:
        azimuths[unit] = azimuth
        apply(unit, azimuth)

    def numpy_sweep_units(first: int, end: int, span: float) -> tuple[float, float]:
        """Sweep the units ``first`` to ``end`` once. Returns the summed score and largest move."""
        # The generated atoms moved last sweep, so who each unit can hit has changed with them.
        refresh_movable_neighbours(first, end)
        largest_move = 0.0
        swept = 0.0
        for unit in range(first, end):
            incumbent = azimuths[unit]
            trials = incumbent + np.linspace(-span, span, candidates)
            trials = np.concatenate([[incumbent], trials])
            values = score_candidates(unit, trials)
            best = int(np.argmin(values))
            chosen = float(trials[best])
            swept += float(values[best])
            turn(unit, chosen)
            largest_move = max(largest_move, abs(chosen - incumbent))
        return swept, largest_move

    def numpy_total_energy() -> float:
        refresh_movable_neighbours(0, n_units)
        value = 0.0
        for unit in range(first_unit, end_unit):
            value += float(score_candidates(unit, np.asarray([azimuths[unit]]))[0])
        # Each unit's score covers the residues on both of its sides, so summing over units
        # double-counts the shared terms. Halving keeps the reported number comparable between
        # the before and after readings, which is all it is used for.
        return value / 2.0

    prolines = np.flatnonzero(classes == RESIDUE_CLASS_PRO)
    sweeps = 0
    converged = False
    ran = "numpy"
    before = after = float("nan")
    if compiled is not None:
        # ONLY the sweep loop and the objective it minimises are compiled. Everything around them --
        # the seeding, the terminal atoms, the notes, the non-ideal-spacing check, and the fact that
        # `before` and `after` are both real numbers read off the same scorer -- stays shared with
        # the numpy path, so a RefinementResult means the same thing whichever backend produced it.
        # Returning early from the kernel instead left energy_before/after as NaN and dropped the
        # non-ideal-spacing note, which three existing tests caught.
        #
        # The live views and `azimuths` are refined IN PLACE, which is also what removes the second
        # seeding: the kernel used to re-derive the same azimuths and the same canonicalized atoms
        # from `n_start`/`c_start` and hand them back to be copied over these arrays.
        #
        # The compiled objective is the same one the numpy scorer computes, established term by
        # term on byte-identical inputs rather than assumed (see
        # ``tests/unit/test_backbone_kernel.py``); it is compiled too because the numpy form was
        # measured costing 2.8x the sweep it reports on. Both readings come from the same scorer,
        # so they stay comparable with each other.
        seeded_points = live_points.copy()
        seeded_azimuths = azimuths.copy()
        try:
            before = float(compiled.energy(n_live, c_live, o_live, azimuths))
            sweeps, converged = compiled.sweep_to_convergence(
                n_live,
                c_live,
                o_live,
                azimuths,
                max_sweeps=max_sweeps,
                tolerance=tolerance,
                candidates=candidates,
            )
            region = compiled
            after = _turn_over_after_prolines(
                prolines,
                (first_unit, end_unit),
                live_points,
                azimuths,
                turn=turn,
                sweep_units=lambda first, end, span: region.sweep_units(
                    n_live,
                    c_live,
                    o_live,
                    azimuths,
                    units=(first, end),
                    span=span,
                    candidates=candidates,
                ),
                energy=lambda: float(region.energy(n_live, c_live, o_live, azimuths)),
                tolerance=tolerance,
            )
            ran = "numba"
        except cap_error as exc:
            # The SELF-avoidance table overflowed -- the region's own N, C and O crowded past the
            # cap, at the start or as the sweeps moved them. Same situation as the fixed table
            # overflowing when the kernel was built, so the same answer: the numpy path, which has
            # no cap, refines this region from the seeded state as though it had been chosen from
            # the start. This used to escape as an error telling an `add-backbone` user to pass a
            # backend no argument exposes, while a DENSER trace, whose fixed table tripped first,
            # was quietly refined.
            if backend == "numba":
                raise
            fallback_reason = _cap_fallback_reason(exc)
            live_points[:] = seeded_points
            azimuths[:] = seeded_azimuths
            sweeps = 0
            converged = False
            compiled = None
    if compiled is None:
        build_fixed_neighbours()
        before = numpy_total_energy()
        previous: float | None = None
        for sweep in range(max_sweeps):
            sweeps = sweep + 1
            swept, largest_move = numpy_sweep_units(first_unit, end_unit, 180.0 / (1.0 + sweep))
            # Converge on the OBJECTIVE, not on how far the azimuths moved.
            #
            # The move-size test this replaced could not fire. Candidates are drawn from a window
            # that narrows as 180/(1+sweep) across `candidates` points, so the smallest non-zero
            # move available is the candidate spacing -- 15.65 degrees on the first sweep and still
            # 0.52 on the thirtieth, against a 0.25 degree tolerance. `largest_move <= tolerance`
            # therefore meant `largest_move == 0`, so every long region ran the full sweep budget
            # and reported `converged` as False even once the geometry had stopped changing in any
            # way that mattered.
            #
            # `swept` is the sum of the accepted scores over the sweep. It double-counts terms
            # shared between neighbouring units, exactly as the reported energy does, which is why
            # it is only ever compared against itself.
            improvement = float("inf") if previous is None else previous - swept
            previous = swept
            if largest_move == 0.0 or improvement <= tolerance:
                converged = True
                break
        after = (
            _turn_over_after_prolines(
                prolines,
                (first_unit, end_unit),
                live_points,
                azimuths,
                turn=turn,
                sweep_units=numpy_sweep_units,
                energy=numpy_total_energy,
                tolerance=tolerance,
            )
            if max_sweeps > 0
            else numpy_total_energy()
        )
    # Three atoms belong to no peptide unit -- N of the first residue, C and O of the last -- so no
    # azimuth ever moved them, and they still sit where they were placed relative to neighbours
    # that have since been refined. Re-derive them, or they keep drifting out of geometry as
    # everything around them improves: measured on dnmt3a, N(0) and C(0) ended up 1.788 A apart
    # against a correct 2.459, because N(0) was aimed at where C(0) used to be.
    # Copies, not the views above: the caller must not hold a window onto a shared buffer.
    # A fixed end is not a terminus: its atoms are a neighbour's own and stay as given.
    n_final, c_final, o_final = n_live.copy(), c_live.copy(), o_live.copy()
    if n_res >= 2 and not fixed_first:
        n_final[0] = _terminal_nitrogen(
            ca[0], c_final[0], n_final[1], _end_row(ca[0], ca[1], ca[2])
        )
    if n_res >= 2 and not fixed_last:
        last_row = _end_row(ca[-1], ca[-2], ca[-3])
        c_final[-1] = _terminal_carbon(ca[-1], n_final[-1], c_final[-2], last_row)
        o_final[-1] = _terminal_oxygen(ca[-1], c_final[-1], n_final[-1], last_row)
    angles = _angles_batch(n_final[1:-1], ca[1:-1], c_final[1:-1])
    notes = [
        f"Refined {end_unit - first_unit} peptide unit(s) over {sweeps} sweep(s); objective "
        f"{before:.1f} -> {after:.1f}. N-CA-C angle now {np.mean(angles):.2f} "
        f"+/- {np.std(angles):.2f} deg against an ideal {N_CA_C_ANGLE}."
    ]
    # A trans unit flexes to span its own alpha carbons only so far (``trans_flex_range``); a
    # spacing beyond that lands in the peptide bond. Report it rather than returning stretched
    # bonds with no indication of why.
    peptide = np.linalg.norm(n_final[1:] - c_final[:-1], axis=1)
    drift = float(np.max(np.abs(peptide - C_N_PEPTIDE_BOND_LENGTH)))
    if drift > 0.01:
        shortest, longest = trans_flex_range()
        notes.append(
            f"Input alpha carbons span {spacing.min():.3f}-{spacing.max():.3f} A, beyond the "
            f"{shortest:.3f}-{longest:.3f} A a trans peptide spans with exact bonds, so the "
            f"peptide C-N bond absorbed the rest and now spans {peptide.min():.3f}-"
            f"{peptide.max():.3f} A against an ideal {C_N_PEPTIDE_BOND_LENGTH}. Regularize the "
            f"trace to fix this."
        )
    # Of the units this call turned: a fixed end unit was not built here, cis or otherwise.
    is_cis = is_cis.copy()
    is_cis[:first_unit] = False
    is_cis[end_unit:] = False
    n_cis = int(np.count_nonzero(is_cis))
    if n_cis:
        notes.append(
            f"{n_cis} peptide unit(s) have alpha carbons closer than {_cis_window()[1]:.2f} A, "
            f"too close for a trans peptide, and were built cis (omega 0) with exact bond lengths."
        )
    if max_sweeps > 0 and not converged:
        notes.append(
            f"Stopped at the limit of {max_sweeps} sweep(s) without converging: the last sweep "
            f"still improved the objective by more than the tolerance of {tolerance}."
        )
    if fallback_reason is not None:
        notes.append(
            f"Refined on the pure-numpy path, which is {NUMPY_PATH_COST} and agrees with it to "
            f"rounding: {fallback_reason}"
        )
    return RefinementResult(
        n_xyz=n_final,
        c_xyz=c_final,
        o_xyz=o_final,
        azimuths=azimuths,
        sweeps=sweeps,
        converged=converged,
        energy_before=before,
        energy_after=after,
        notes=tuple(notes),
        backend=ran,
        fallback_reason=fallback_reason,
        cis_units=tuple(int(unit) for unit in np.flatnonzero(is_cis)),
    )
