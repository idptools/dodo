"""Moving alpha carbons a backbone cannot be built on, as little as will do.

Why this exists
---------------
A backbone is three bonded atoms a residue, and where an alpha-carbon trace says two bonded
residues are 4.4 A apart, or 2.1, no peptide fits between them: the builder still places atoms
there and what comes out is not a protein backbone. Real structures do not do this. Models do:
a coarse-grained simulation holds its virtual bonds with a spring, so they scatter round 3.8 A
(MEASURED on a 768-frame, 1,909-residue trajectory: 3.02 to 4.79 A, and 15.2% of its 1,463,808
links a length no trans peptide spans), and a diffusion model holds them with nothing at all
(MEASURED on 20 frames of one: 0.26 to 8.46 A, 76.8% of links).

So before a backbone is placed the alpha carbons are **adjusted**: each one that some part of
a backbone could not be built on is moved, by the least that makes it buildable, and nothing
else is touched. This is a projection onto the nearest sound trace, not a rebuild -- the
conformation is the input's, and what must not change is its shape.

The levels
----------
``"repair"`` (the default of :func:`~dodo.construct.ca_trace.rebuild_backbone`)
    Move only what NO backbone can be built on:

    * a bonded pair whose spacing no peptide spans -- outside what a trans unit reaches with a
      peptide bond ``dodo validate`` accepts (:func:`~.backbone_refine.trans_span_range`,
      3.608 to 4.009 A, less the 0.002 A a coordinate file's rounding can carry a distance)
      and not a cis peptide's spacing either. It is brought to the nearer
      end of the range the unit spans with its bonds exact
      (:func:`~.backbone_refine.trans_flex_range`, 3.687 to 3.924 A), so a repaired link gets
      an ideal peptide bond and not one left on the validator's limit;
    * an alpha carbon whose two virtual bonds meet at an angle that leaves N-CA-C no way into
      the range real residues have (:func:`~.backbone_refine.n_ca_c_reach` against
      :func:`~.backbone_refine.n_ca_c_window`; at 3.81 A that is outside 59 to 163 degrees);
    * two alpha carbons that are not bonded and are closer than
      :data:`~dodo.constants.CA_CLASH_DISTANCE`, where two backbones cannot both go.

    A trace with none of these is returned AS THE SAME ARRAY, untouched. MEASURED: 6kn7 (cryo-EM,
    7,781 residues) and a real disordered frame come back identical, for a check that costs
    2 ms against the 0.90 s the backbone takes; the simulation trajectory above goes from
    5,407 of 38,120 peptide bonds outside the validator's window (20 frames) to none, for a
    root-mean-square movement of 0.07 A, with 4 of its 38,180 alpha carbons moved further than
    0.5 A.

``"strict"``
    For a model's output, where being buildable is not the same as looking like a protein.
    Every trans link is brought inside the exact-bond range and every angle inside
    :data:`STRICT_ANGLE_WINDOW`, the range real structures keep to -- a proline's no wider than
    :data:`STRICT_PROLINE_ANGLE_MAX`, because its ring leaves it less. A trans link that
    runs into a proline in a way no real one does is turned until it does (:data:`BEFORE_PROLINE`),
    which can take an alpha carbon a few Angstroms. It moves real structures too -- real links and
    angles do stray outside those ranges, a little and rarely -- which is why it is asked for and
    not the default: MEASURED on 6kn7, 595 of 7,781 alpha carbons moved, by up to 0.22 A (2,768, by
    up to 0.38 A, with the 88 to 140 degrees first tried), and none of its links into prolines
    turned.

``"off"``
    Nothing is moved, whatever the trace holds.

What it does not do
-------------------
It does not untangle a chain that passes through itself. Everything here moves an atom a
little, where it is; a strand through a strand needs one of them moved past the other, and the
sweeps jam instead. No real conformation tried does this, with up to 3 A of noise on every
coordinate; a random walk does. Such a model is reported as not converged
(:attr:`CAAdjustment.n_unconverged`) and built on as far as the adjustment got.

It does not give a trace a handedness, except at the links into prolines. MEASURED on the
diffusion model's frames: 19% of residues come out with a positive phi after ``"repair"`` and
14% after ``"strict"``, where a real disordered frame has none. Spacing and angles are
distances; chirality is not, and no adjustment of distances supplies it. The twist ``"strict"``
sets before a proline does have a hand, and can only be set there because the proline's phi, fixed
by its ring, says which. The report goes on saying so.

Cis peptides
------------
A bonded pair 2.89 to 3.05 A apart has the spacing of a real cis peptide
(:data:`~.backbone_refine.REAL_CIS_CA_CA`) and is left alone -- IF the links either side of it
are sound. Spacing alone cannot tell a cis peptide from noise that happens to land there, and
the neighbours can. MEASURED: of 176 cis-spaced links in 200 AlphaFold models, 164 have a sound
link on both sides (the 141 of them before a proline have a median pLDDT of 86); of 374 in the
20 diffusion-model frames, 2 do. A cis-spaced link with an unsound neighbour is treated as
what it almost always is and made trans.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Final, NamedTuple

import numpy as np
from scipy.spatial import cKDTree

from ..constants import CA_CLASH_DISTANCE
from ..exceptions import GeometryError, InvalidParameterError
from .backbone_refine import (
    LINK_REAL_CIS,
    LINK_TRANS_SPAN,
    REAL_CIS_CA_CA,
    RESIDUE_CLASS_ANY,
    RESIDUE_CLASS_GLY,
    RESIDUE_CLASS_PRO,
    _load_kernel,
    classify_links,
    n_ca_c_window,
    peptide_unit_geometry,
    trans_flex_range,
    trans_span_range,
)

__all__ = [
    "ADJUST_LEVELS",
    "ADJUST_OFF",
    "ADJUST_REPAIR",
    "ADJUST_STRICT",
    "BEFORE_PROLINE",
    "STRICT_ANGLE_WINDOW",
    "STRICT_PROLINE_ANGLE_MAX",
    "CAAdjustment",
    "ProlineApproach",
    "adjust_alpha_carbons",
    "check_adjust_level",
]

ADJUST_REPAIR: Final[str] = "repair"
ADJUST_STRICT: Final[str] = "strict"
ADJUST_OFF: Final[str] = "off"

#: The levels :func:`adjust_alpha_carbons` takes, the default first.
ADJUST_LEVELS: Final[tuple[str, ...]] = (ADJUST_REPAIR, ADJUST_STRICT, ADJUST_OFF)

#: CA-CA-CA angles, in degrees, the ``"strict"`` level holds every residue inside. MEASURED:
#: the 0.5th and 99.5th percentiles, 84.8 and 146.3, of 45,248 angles between sound links in
#: confident real structures -- 6kn7 (cryo-EM) and 200 AlphaFold models at pLDDT 90 or over,
#: which agree with each other to half a degree at both ends -- taken to the degree. The whole
#: of that range is 76 to 155; a disordered frame's is narrower still (93 to 135).
STRICT_ANGLE_WINDOW: Final[tuple[float, float]] = (85.0, 146.0)

#: The widest CA-CA-CA angle, in degrees, the ``"strict"`` level leaves at a proline. The ring
#: holds phi near -63, and a chain that can't turn about phi can't open that far: MEASURED, the
#: 99.5th percentile is 129.6 over 91,071 prolines after a trans peptide in 6,000 AlphaFold human
#: models at pLDDT 70 or over (129.7 at 90 or over; 111.7 after a cis one), and the widest of
#: 6kn7's 293 is 129.4. The bottom of the window needs no change: the 0.5th percentile is 84.4.
#:
#: A model that doesn't know which residues are prolines opens them as wide as any other, and no
#: backbone fits: at 146 degrees, only 13 in 100 of a STARLING ensemble's Pro-Pro pairs could be
#: given an allowed psi, an allowed phi and an N-CA-C of 98 to 123 at once, whatever the peptides'
#: azimuths. At 130 it's 57.
STRICT_PROLINE_ANGLE_MAX: Final[float] = 130.0


class ProlineApproach(NamedTuple):
    """How the alpha carbons of real chains run into a proline, in degrees.

    The TWIST is the dihedral of the four alpha carbons about the link into the proline, and the
    ANGLE is the CA-CA-CA angle at the residue before it. Real links come in two kinds, extended
    and helical, and each has its own twists AND its own angles: a helical twist at an extended
    angle is neither.

    Attributes
    ----------
    twist
        ``(low, high)`` twists of the extended kind. ``low`` may be under -180, to run through it.
    usual_twist
        ``(low, high)`` twists most of the extended kind have: where a link that is of neither
        kind is brought to.
    angle
        ``(low, high)`` angles of the extended kind.
    helix_twist
        ``(low, high)`` twists of the helical kind.
    helix_angle_max
        The widest angle of the helical kind.
    """

    twist: tuple[float, float]
    usual_twist: tuple[float, float]
    angle: tuple[float, float]
    helix_twist: tuple[float, float]
    helix_angle_max: float


#: What ``"strict"`` holds the link into each proline to, by what comes before it: a proline, a
#: glycine or anything else.
#:
#: A proline's phi is fixed by its ring, so the twist about the link into it IS the psi of the
#: residue before, near enough, and a twist real chains never have is a psi that puts that
#: residue's side chain in the ring. A trace from a model with no handedness has every twist
#: equally often: MEASURED on a STARLING ensemble, about half its Pro-Pro links had one that
#: real links never do, and no choice of peptide azimuths can make up for it.
#:
#: MEASURED on 5,471 Pro-Pro, 4,856 Gly-Pro and 77,820 other links into a proline, trans and at
#: pLDDT 70 or over, in 6,000 AlphaFold human models: the 0.1st and 99.9th percentiles, so that a
#: real link, however unusual, is left as it is. ``usual_twist`` is the 5th and 95th. 6% of the
#: Pro-Pro links are helical and 12% of the others. The two kinds nearly meet for a glycine, whose
#: extended twists are cut at the 99.5th percentile where the helical ones start.
#:
#: The windows are of TRANS links. A cis one turns the chain its own way and is left alone.
BEFORE_PROLINE: Final[dict[int, ProlineApproach]] = {
    RESIDUE_CLASS_ANY: ProlineApproach(
        (-218.0, -52.0), (-189.0, -81.0), (91.0, 145.0), (26.0, 111.0), 112.0
    ),
    RESIDUE_CLASS_GLY: ProlineApproach(
        (-198.0, 24.0), (-113.0, -2.0), (85.0, 146.0), (17.0, 103.0), 112.0
    ),
    RESIDUE_CLASS_PRO: ProlineApproach(
        (-161.0, -55.0), (-129.0, -73.0), (99.0, 130.0), (34.0, 94.0), 104.0
    ),
}

#: Spacings, in Angstroms, at which a link between two sound ones may be a real cis peptide, for the
#: one purpose of not judging its twist by :data:`BEFORE_PROLINE`. MEASURED: the 1st and 99th
#: percentiles of 247 cis peptides in 619 X-ray, cryo-EM and NMR chains. It's wider than
#: :data:`~.backbone_refine.REAL_CIS_CA_CA`, which holds 66% of them and decides what is BUILT cis.
_MAYBE_CIS: Final[tuple[float, float]] = (2.75, 3.30)

#: How far inside a spacing range a link moved into it is put, in Angstroms: enough that a
#: coordinate file's rounding (0.001 A a coordinate in PDB) cannot carry it back out.
_SPACING_MARGIN: Final[float] = 0.01

#: How far a distance between two atoms can change when their coordinates are written to a
#: file and read back, in Angstroms: 0.001 A a coordinate in PDB, so 0.0017 A at worst, taken
#: up. A link within this of the end of what a trans peptide spans has a peptide bond that
#: ``dodo validate`` accepts in memory and may not accept in the file, so ``"repair"`` treats
#: it as outside. MEASURED before this: one repaired link in 2,780 read back 0.00002 A over.
_FILE_ROUNDING: Final[float] = 0.002

#: Degrees inside its window an angle moved into it is put. A vertex left exactly on the edge
#: is carried back across it by the next spacing correction and the two never settle; MEASURED
#: on the regulariser this replaces, 4 of 20 frames converged with no margin and 20 with one.
_ANGLE_MARGIN: Final[float] = 1.0

#: Sweeps of the inner loop between two looks at the whole trace, and how many looks are
#: allowed. The windows of the angles depend, weakly, on the spacings, and which alpha carbons
#: are too close depends on where they all are, so both are worked out again after each run of
#: sweeps. MEASURED: the diffusion model's frames needed at most 40 sweeps in all and the
#: simulation's 14, and 480 of 480 real conformations -- folded, disordered, the diffusion
#: model's -- settled with up to 3 A of noise added to every coordinate. A trace still
#: unsettled after this many is reported as not converged, and more does not help it: a chain
#: laid down as a random walk passes through itself, its constraints jam, and 80 times the
#: sweeps settled one more such chain in sixteen.
_SWEEPS_PER_LOOK: Final[int] = 200
_MAX_LOOKS: Final[int] = 25

#: How far beyond the clash distance a pair of unbonded alpha carbons is WATCHED while the
#: inner loop runs, in Angstroms. The loop cannot search, so it is handed every pair that
#: could come too close before the next look and holds apart whichever of them do. Handed
#: only the pairs already too close, it parts them into their neighbours and the next look
#: finds as many again: MEASURED on a 120-residue random chain, 32 pairs too close after the
#: first look and still 19 after forty, against none after the third with this.
_CONTACT_SKIN: Final[float] = 2.0

#: Spacing below which two bonded alpha carbons are one point: the backbone pass's own figure
#: (:func:`~dodo.construct.ca_backbone.add_backbone_to_rebuilt` refuses the same pairs).
_COINCIDENT: Final[float] = 1.0e-9

_NO_PAIRS: Final[np.ndarray] = np.empty((0, 2), dtype=np.int64)


def check_adjust_level(level: object) -> str:
    """Return ``level`` if it is one of :data:`ADJUST_LEVELS`, and refuse it otherwise."""
    if not isinstance(level, str) or level not in ADJUST_LEVELS:
        allowed = ", ".join(repr(name) for name in ADJUST_LEVELS)
        raise InvalidParameterError(
            f"adjust_ca must be one of {allowed}, got {level!r}. 'repair' moves only alpha "
            f"carbons no backbone can be built on, 'strict' also brings spacings and angles "
            f"into the ranges real structures keep to, and 'off' moves nothing."
        )
    return level


@dataclass(frozen=True, slots=True)
class CAAdjustment:
    """What adjusting alpha carbons did, as counts that add over models.

    Attributes
    ----------
    level
        The level asked for: one of :data:`ADJUST_LEVELS`.
    n_models, n_models_moved
        Models looked at, and those in which anything moved.
    n_atoms, n_moved
        Alpha carbons looked at, and those that ended anywhere but where they started.
    sum_squared_shift
        Sum over every alpha carbon looked at of its squared displacement, in A^2. Kept as a
        sum so that two of these add; :attr:`rms_shift` is the figure to read.
    max_shift
        The largest displacement of any one alpha carbon, in Angstroms.
    n_over_half
        Alpha carbons moved further than 0.5 A.
    n_links, n_angles, n_contacts
        What was wrong with the trace AS GIVEN: bonded pairs outside their spacing window,
        alpha carbons whose angle was outside its window, and non-bonded pairs too close.
    n_cis_kept, n_cis_refused
        Bonded pairs at a cis peptide's spacing that were left as cis, and those made trans
        because a link beside them was unsound.
    n_unconverged
        Models still not satisfied when the sweeps ran out.
    n_twists
        Trans links into a proline that, as given, ran into it in a way no real one does.
        Only ``"strict"`` looks.
    """

    level: str = ADJUST_OFF
    n_models: int = 0
    n_models_moved: int = 0
    n_atoms: int = 0
    n_moved: int = 0
    sum_squared_shift: float = 0.0
    max_shift: float = 0.0
    n_over_half: int = 0
    n_links: int = 0
    n_angles: int = 0
    n_contacts: int = 0
    n_cis_kept: int = 0
    n_cis_refused: int = 0
    n_unconverged: int = 0
    n_twists: int = 0

    def __add__(self, other: CAAdjustment) -> CAAdjustment:
        """Add two tallies count by count; the level is the left one's."""
        if not isinstance(other, CAAdjustment):
            return NotImplemented
        return CAAdjustment(
            level=self.level,
            n_models=self.n_models + other.n_models,
            n_models_moved=self.n_models_moved + other.n_models_moved,
            n_atoms=self.n_atoms + other.n_atoms,
            n_moved=self.n_moved + other.n_moved,
            sum_squared_shift=self.sum_squared_shift + other.sum_squared_shift,
            max_shift=max(self.max_shift, other.max_shift),
            n_over_half=self.n_over_half + other.n_over_half,
            n_links=self.n_links + other.n_links,
            n_angles=self.n_angles + other.n_angles,
            n_contacts=self.n_contacts + other.n_contacts,
            n_cis_kept=self.n_cis_kept + other.n_cis_kept,
            n_cis_refused=self.n_cis_refused + other.n_cis_refused,
            n_unconverged=self.n_unconverged + other.n_unconverged,
            n_twists=self.n_twists + other.n_twists,
        )

    @property
    def moved(self) -> bool:
        """Whether any alpha carbon ended anywhere but where it started."""
        return self.n_moved > 0

    @property
    def rms_shift(self) -> float:
        """Root-mean-square displacement over every alpha carbon looked at, in Angstroms."""
        return float(np.sqrt(self.sum_squared_shift / self.n_atoms)) if self.n_atoms else 0.0


def _relax_function() -> Any:
    """Return the inner loop, compiled when numba is there to compile it.

    The loop is :func:`dodo.construct._ca_relax.relax`, one plain-Python source. Whether numba
    is usable is asked of the refinement's own loader
    (:func:`~.backbone_refine._load_kernel`), so the two agree about it and a run that says
    its refinement fell back to numpy is a run whose adjustment was interpreted too. Cached on
    the function: one decision a process.

    MEASURED, one frame, compiled against interpreted: 0.7 ms against 3.9 ms for the 140
    residues of a diffusion model's frame, 2.9 ms against 33 ms for the 1,909 of a simulation's
    -- where the backbone built on them takes 15 ms and about 0.2 s compiled, and tens of times
    that on the numpy path this follows.
    """
    cached = getattr(_relax_function, "_cached", None)
    if cached is None:
        from . import _ca_relax

        cached = _ca_relax.relax
        if _load_kernel() is not None:
            try:
                import numba

                cached = numba.njit(cache=True, fastmath=False)(_ca_relax.relax)
            except Exception:  # pragma: no cover - numba imported a moment ago
                cached = _ca_relax.relax
        _relax_function._cached = cached  # type: ignore[attr-defined]
    return cached


def _spacing_windows(
    spacing: np.ndarray, bonded: np.ndarray, level: str
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, int, int]:
    """Decide, from the trace as given, the window and the aim of every consecutive pair.

    Returns ``(low, high, aim_low, aim_high, n_cis_kept, n_cis_refused)``. A pair that is not
    bonded gets a window nothing is outside of.
    """
    classes = classify_links(spacing)
    sound = classes == LINK_TRANS_SPAN
    # A cis-spaced link is believed when the links either side of it are sound. An end of a
    # segment has no link there to doubt, which counts for it.
    before = np.ones(spacing.shape, dtype=bool)
    after = np.ones(spacing.shape, dtype=bool)
    before[1:] = sound[:-1] | ~bonded[:-1]
    after[:-1] = sound[1:] | ~bonded[1:]
    cis_spaced = bonded & (classes == LINK_REAL_CIS)
    cis = cis_spaced & before & after

    flex_low, flex_high = trans_flex_range()
    if level == ADJUST_STRICT:
        trigger_low, trigger_high = flex_low, flex_high
    else:
        span_low, span_high = trans_span_range()
        trigger_low, trigger_high = span_low + _FILE_ROUNDING, span_high - _FILE_ROUNDING
    low = np.zeros(spacing.shape, dtype=np.float64)
    high = np.full(spacing.shape, np.inf, dtype=np.float64)
    aim_low = np.zeros(spacing.shape, dtype=np.float64)
    aim_high = np.full(spacing.shape, np.inf, dtype=np.float64)
    trans = bonded & ~cis
    low[trans], high[trans] = trigger_low, trigger_high
    aim_low[trans], aim_high[trans] = flex_low + _SPACING_MARGIN, flex_high - _SPACING_MARGIN
    low[cis], high[cis] = REAL_CIS_CA_CA
    aim_low[cis] = REAL_CIS_CA_CA[0] + _SPACING_MARGIN
    aim_high[cis] = REAL_CIS_CA_CA[1] - _SPACING_MARGIN
    return (
        low,
        high,
        aim_low,
        aim_high,
        int(np.count_nonzero(cis)),
        int(np.count_nonzero(cis_spaced & ~cis)),
    )


def _maybe_cis(spacing: np.ndarray, bonded: np.ndarray) -> np.ndarray:
    """Say which links could be real cis peptides: :data:`_MAYBE_CIS` apart, beside sound links.

    An end of a segment has no link there to doubt, which counts for it, as in
    :func:`_spacing_windows`.
    """
    sound = (classify_links(spacing) == LINK_TRANS_SPAN) | ~bonded
    padded = np.concatenate([[True], sound, [True]])
    low, high = _MAYBE_CIS
    maybe: np.ndarray = bonded & (spacing >= low) & (spacing <= high) & padded[:-2] & padded[2:]
    return maybe


def _angle_windows(
    spacing: np.ndarray, bonded: np.ndarray, level: str, prolines: np.ndarray | None = None
) -> tuple[np.ndarray, np.ndarray]:
    """Return each residue's CA-CA-CA window in radians, from the spacings as they stand.

    A residue's N hangs off the unit before it and its C off the unit after, each at a fixed
    polar angle from the virtual bond, so N-CA-C can be anything within the two polar angles
    of the angle between the bonds and nothing else (:func:`~.backbone_refine.n_ca_c_reach`).
    N-CA-C can therefore reach its window exactly when that angle is within the two polar
    angles of the window -- which is this. The polar angles are the unit's, and the unit flexes
    with its spacing, so the window is worked out per residue.

    ``prolines`` says which residues are prolines; ``"strict"`` holds those to
    :data:`STRICT_PROLINE_ANGLE_MAX`, and ``"repair"`` takes no notice.

    A residue that is not between two bonded links gets a window nothing is outside of.
    """
    n = spacing.shape[0] + 1
    low = np.full(n, -1.0)
    high = np.full(n, 4.0)
    if n < 3:
        return low, high
    geometry, _ = peptide_unit_geometry(spacing)
    polar_n = np.degrees(np.arccos(np.clip(geometry[:-1, 2], -1.0, 1.0)))
    polar_c = np.degrees(np.arccos(np.clip(geometry[1:, 0], -1.0, 1.0)))
    widest = polar_n + polar_c
    window_low, window_high = n_ca_c_window()
    reach_low = window_low - widest
    reach_high = window_high + widest
    if level == ADJUST_STRICT:
        reach_low = np.maximum(reach_low, STRICT_ANGLE_WINDOW[0])
        reach_high = np.minimum(reach_high, STRICT_ANGLE_WINDOW[1])
        if prolines is not None:
            proline_high = np.minimum(reach_high, STRICT_PROLINE_ANGLE_MAX)
            reach_high = np.where(prolines[1:-1], proline_high, reach_high)
    constrained = bonded[:-1] & bonded[1:]
    interior_low = low[1:-1]
    interior_high = high[1:-1]
    interior_low[constrained] = np.radians(reach_low[constrained])
    interior_high[constrained] = np.radians(reach_high[constrained])
    return low, high


def _twists(x: np.ndarray) -> np.ndarray:
    """Return the dihedral over every four consecutive alpha carbons, in radians.

    ``(n - 3,)``; entry ``k`` is the twist about the pair ``k + 1``, ``k + 2``.
    """
    before = x[:-3] - x[1:-2]
    axis = x[1:-2] - x[2:-1]
    after = x[3:] - x[2:-1]
    normal_before = np.cross(before, axis)
    normal_after = np.cross(after, axis)
    length = np.linalg.norm(axis, axis=1)
    sine = np.einsum("ij,ij->i", np.cross(normal_after, normal_before), axis)
    cosine = np.einsum("ij,ij->i", normal_before, normal_after)
    twists: np.ndarray = np.arctan2(sine, cosine * length)
    return twists


@dataclass(frozen=True, slots=True)
class _ApproachWindows:
    """The windows :data:`BEFORE_PROLINE` puts on one trace, in radians.

    ``twist_centre`` and ``twist_reach`` are ``(n - 1,)``, one per consecutive pair;
    ``angle_low`` and ``angle_high`` are ``(n,)``, one per residue. Whatever is not held has a
    window nothing is outside of. ``n_turned`` is how many links were of neither kind.
    """

    n_turned: int
    twist_centre: np.ndarray
    twist_reach: np.ndarray
    angle_low: np.ndarray
    angle_high: np.ndarray

    def outside(self, x: np.ndarray) -> int:
        """Count the links of ``x`` whose twist is outside its window."""
        if x.shape[0] < 4:
            return 0
        off = _twists(x) - self.twist_centre[1:-1]
        off -= 2.0 * np.pi * np.floor(off / (2.0 * np.pi) + 0.5)
        return int(np.count_nonzero(np.abs(off) > self.twist_reach[1:-1]))


def _is_within(value: float, window: tuple[float, float]) -> bool:
    """Say whether an angle in degrees is inside a window that may run through -180."""
    low, high = window
    return (value - low) % 360.0 <= high - low


def _approach_windows(
    x: np.ndarray,
    trans: np.ndarray,
    prolines: np.ndarray | None,
    glycines: np.ndarray | None,
) -> _ApproachWindows:
    """Decide, from the trace as given, how the chain must run into each proline.

    A link that is helical, or extended, in both its twist and its angle is real and only has to
    stay so. One that is neither is made a usual extended one, as nearly nine in ten real ones are.
    Which it is gets decided once, here, so that a link can't change its mind while the sweeps run,
    and one that is turned goes all the way and doesn't stop at the edge of what real ones do.

    ``trans`` is ``(n - 1,)`` booleans: the bonded pairs there's no reason to think are cis. A link
    without one on each side has no twist :data:`BEFORE_PROLINE` speaks of and is left alone.
    ``prolines`` of ``None`` leaves them all alone.
    """
    n = x.shape[0]
    centre = np.zeros(max(n - 1, 0))
    reach = np.full(max(n - 1, 0), np.inf)
    angle_low = np.full(n, -np.inf)
    angle_high = np.full(n, np.inf)
    n_turned = 0
    if prolines is not None and n >= 4:
        twists = np.degrees(_twists(x))
        angles = np.degrees(_angles(x))
        has_twist = trans[:-2] & trans[1:-1] & trans[2:]
        for first in np.flatnonzero(has_twist & prolines[2:-1]) + 1:
            if prolines[first]:
                real = BEFORE_PROLINE[RESIDUE_CLASS_PRO]
            elif glycines is not None and glycines[first]:
                real = BEFORE_PROLINE[RESIDUE_CLASS_GLY]
            else:
                real = BEFORE_PROLINE[RESIDUE_CLASS_ANY]
            twist, angle = twists[first - 1], angles[first - 1]
            if _is_within(twist, real.helix_twist) and angle <= real.helix_angle_max:
                window = real.helix_twist
                angle_high[first] = np.radians(real.helix_angle_max)
            else:
                extended = _is_within(twist, real.twist)
                window = real.twist if extended else real.usual_twist
                n_turned += not extended
                angle_low[first], angle_high[first] = np.radians(real.angle)
            centre[first] = np.radians(0.5 * (window[0] + window[1]))
            reach[first] = np.radians(0.5 * (window[1] - window[0]))
    return _ApproachWindows(n_turned, centre, reach, angle_low, angle_high)


def _near_pairs(x: np.ndarray, bonded: np.ndarray, within: float = CA_CLASH_DISTANCE) -> np.ndarray:
    """Return the non-bonded pairs of alpha carbons closer than ``within``.

    ``(m, 2)`` int64, each pair lower index first, in index order. A pair one or two bonded
    links apart is left out: how far apart those are is the spacing's and the angle's business.
    """
    if x.shape[0] < 2:
        return _NO_PAIRS
    found = cKDTree(x).query_pairs(within, output_type="ndarray")
    if found.shape[0] == 0:
        return _NO_PAIRS
    pairs = np.sort(found.astype(np.int64, copy=False), axis=1)
    first, second = pairs[:, 0], pairs[:, 1]
    gap = second - first
    covalent = ((gap == 1) & bonded[first]) | (
        (gap == 2) & bonded[first] & bonded[np.minimum(first + 1, bonded.shape[0] - 1)]
    )
    pairs = pairs[~covalent]
    if pairs.shape[0] > 1:
        pairs = pairs[np.lexsort((pairs[:, 1], pairs[:, 0]))]
    return np.ascontiguousarray(pairs)


def _angles(x: np.ndarray) -> np.ndarray:
    """Return the angle at every interior alpha carbon between its neighbours, in radians."""
    back = x[:-2] - x[1:-1]
    ahead = x[2:] - x[1:-1]
    lengths = np.linalg.norm(back, axis=1) * np.linalg.norm(ahead, axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        cosine = np.einsum("ij,ij->i", back, ahead) / lengths
    # A vertex with a bond of no length has no angle; pi/2 is inside every window.
    cosine = np.where(lengths > 0.0, cosine, 0.0)
    angles: np.ndarray = np.arccos(np.clip(cosine, -1.0, 1.0))
    return angles


def _one_per_residue(flags: np.ndarray | None, n: int, name: str) -> np.ndarray | None:
    """Return ``flags`` as ``(n,)`` booleans, or ``None`` for ``None``; refuse any other shape."""
    if flags is None:
        return None
    checked = np.asarray(flags, dtype=bool)
    if checked.shape != (n,):
        raise InvalidParameterError(
            f"{name} must have one entry per alpha carbon, shape ({n},); got {checked.shape}."
        )
    return checked


def adjust_alpha_carbons(
    ca: np.ndarray,
    bonded_to_next: np.ndarray,
    *,
    level: str = ADJUST_REPAIR,
    prolines: np.ndarray | None = None,
    glycines: np.ndarray | None = None,
) -> tuple[np.ndarray, CAAdjustment]:
    """Move the alpha carbons of one model that a backbone cannot be built on.

    Parameters
    ----------
    ca
        ``(n, 3)`` alpha carbons of one model, in residue order, in Angstroms.
    bonded_to_next
        ``(n - 1,)`` booleans: whether each residue is bonded to the one after it
        (:attr:`~dodo.construct.ca_trace.CATrace.bonded_to_next`). Only bonded pairs have a
        spacing to keep, and only a residue between two of them has an angle.
    level
        ``"repair"``, ``"strict"`` or ``"off"``; see the module docstring.
    prolines
        ``(n,)`` booleans: which residues are prolines. ``"strict"`` keeps the angle at those to
        :data:`STRICT_PROLINE_ANGLE_MAX`, and the link into each to :data:`BEFORE_PROLINE`.
        ``None`` treats every residue the same.
    glycines
        ``(n,)`` booleans: which residues are glycines, which run into a proline in ways nothing
        else can. ``None`` means there are none.

    Returns
    -------
    coordinates
        The adjusted alpha carbons. When nothing needed moving this is ``ca`` ITSELF, the same
        object, so a caller can tell with ``is`` and a sound trace costs no copy.
    CAAdjustment
        What was found and how far things moved, for this one model.

    Raises
    ------
    ~dodo.exceptions.InvalidParameterError
        If ``level`` is not one of :data:`ADJUST_LEVELS`, or the shapes do not agree.
    ~dodo.exceptions.GeometryError
        If two bonded alpha carbons are at the same position (and ``level`` is not ``"off"``):
        there is no direction to part them along.
    """
    check_adjust_level(level)
    start = np.asarray(ca, dtype=np.float64)
    if start.ndim != 2 or start.shape[1] != 3:
        raise InvalidParameterError(f"ca must have shape (n, 3), got {start.shape}.")
    n = start.shape[0]
    bonded = np.asarray(bonded_to_next, dtype=bool)
    if bonded.shape != (max(n - 1, 0),):
        raise InvalidParameterError(
            f"bonded_to_next must have one entry per consecutive pair of the {n} alpha "
            f"carbons, shape ({max(n - 1, 0)},); got {bonded.shape}."
        )
    prolines = _one_per_residue(prolines, n, "prolines")
    glycines = _one_per_residue(glycines, n, "glycines")
    if level == ADJUST_OFF:
        return ca, CAAdjustment(level=level, n_models=1, n_atoms=n)
    if n < 2:
        return ca, CAAdjustment(level=level, n_models=1, n_atoms=n)

    spacing = np.linalg.norm(np.diff(start, axis=0), axis=1)
    if np.any(bonded & (spacing < _COINCIDENT)):
        # Two bonded alpha carbons on one point could be parted, but along what? Any direction
        # would be an invention, so this is refused in the words the backbone pass refuses it in
        # -- which is what happens with ``"off"``, and what ``prepare_ca_trace`` says first, with
        # the frame and the residues named, for anything that comes through it.
        raise GeometryError(
            "Two consecutive alpha carbons coincide, giving a zero-length virtual bond."
        )
    low, high, aim_low, aim_high, n_cis_kept, n_cis_refused = _spacing_windows(
        spacing, bonded, level
    )
    approach = _approach_windows(
        start,
        bonded & ~_maybe_cis(spacing, bonded),
        prolines if level == ADJUST_STRICT else None,
        glycines,
    )
    angle_low, angle_high = _angle_windows(spacing, bonded, level, prolines)
    angle_low = np.maximum(angle_low, approach.angle_low)
    angle_high = np.minimum(angle_high, approach.angle_high)
    angles = _angles(start)
    pairs = _near_pairs(start, bonded)
    bad_links = int(np.count_nonzero((spacing < low) | (spacing > high)))
    bad_angles = int(np.count_nonzero((angles < angle_low[1:-1]) | (angles > angle_high[1:-1])))
    found = CAAdjustment(
        level=level,
        n_models=1,
        n_atoms=n,
        n_links=bad_links,
        n_angles=bad_angles,
        n_contacts=int(pairs.shape[0]),
        n_cis_kept=n_cis_kept,
        n_cis_refused=n_cis_refused,
        n_twists=approach.n_turned,
    )
    if not (bad_links or bad_angles or pairs.shape[0] or found.n_twists):
        return ca, found

    relax = _relax_function()
    margin = np.radians(_ANGLE_MARGIN)
    x = np.ascontiguousarray(start).copy()
    converged = False
    for _ in range(_MAX_LOOKS):
        watched = _near_pairs(x, bonded, CA_CLASH_DISTANCE + _CONTACT_SKIN)
        relax(
            x,
            low,
            high,
            aim_low,
            aim_high,
            angle_low,
            angle_high,
            angle_low + margin,
            angle_high - margin,
            approach.twist_centre,
            approach.twist_reach,
            approach.twist_reach - margin,
            watched,
            CA_CLASH_DISTANCE,
            CA_CLASH_DISTANCE + _SPACING_MARGIN,
            _SWEEPS_PER_LOOK,
        )
        # Look at the whole trace again: the angle windows follow the spacings, which have
        # moved, and which alpha carbons are too close is only known by searching.
        spacing = np.linalg.norm(np.diff(x, axis=0), axis=1)
        angle_low, angle_high = _angle_windows(spacing, bonded, level, prolines)
        angle_low = np.maximum(angle_low, approach.angle_low)
        angle_high = np.minimum(angle_high, approach.angle_high)
        angles = _angles(x)
        pairs = _near_pairs(x, bonded)
        if not (
            np.any((spacing < low) | (spacing > high))
            or np.any((angles < angle_low[1:-1]) | (angles > angle_high[1:-1]))
            or pairs.shape[0]
            or approach.outside(x)
        ):
            converged = True
            break

    shift = np.linalg.norm(x - start, axis=1)
    n_moved = int(np.count_nonzero(shift))
    return x, CAAdjustment(
        level=level,
        n_models=1,
        n_models_moved=int(n_moved > 0),
        n_atoms=n,
        n_moved=n_moved,
        sum_squared_shift=float(np.sum(shift * shift)),
        max_shift=float(shift.max()),
        n_over_half=int(np.count_nonzero(shift > 0.5)),
        n_links=bad_links,
        n_angles=bad_angles,
        n_contacts=found.n_contacts,
        n_cis_kept=n_cis_kept,
        n_cis_refused=n_cis_refused,
        n_unconverged=int(not converged),
        n_twists=found.n_twists,
    )
