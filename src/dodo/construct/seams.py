"""Seam geometry: what a folded residue's own atoms say about the rebuilt residue bonded to it.

A peptide plane holds five atoms of two residues: ``CA(i)``, ``C(i)``, ``O(i)``, ``N(i+1)`` and
``CA(i+1)``. Where a rebuilt region meets a folded domain, some of those five belong to the
folded residue -- atoms DODO never moves -- and they constrain the rebuilt residue far more
tightly than "one virtual bond away":

* **After a folded residue** (the N-side seam). Its ``CA``, ``C`` and ``O`` are three of the
  five, and three points fix the plane. With ideal bond lengths and angles the other two follow
  outright: the next residue's ``N`` and ``CA`` are *dictated*, with no freedom at all. Measured
  on the AlphaFold fixtures the real ``CA(i+1)`` sits a median 0.19-0.25 A from that position
  over 3,582 peptides. See :func:`after_anchor`.
* **Before a folded residue** (the C-side seam). Its ``N`` and ``CA`` are two of the five, so
  one degree of freedom is left: the plane may turn about the ``N -> CA`` axis. That turn is the
  folded residue's own *phi* (its ``C`` is what phi is measured against), and it sweeps the
  previous residue's ``CA`` round a circle 2.43 A from the folded ``N`` and one virtual bond from
  the folded ``CA``. The circle is small -- about an Angstrom in radius -- so this is a real
  degree of freedom but not a large one. Given the phi the input actually has, the real
  ``CA(i-1)`` sits a median 0.17-0.22 A from the predicted one. See :func:`before_anchor`.

The pipeline *pins* the first and last alpha carbon of a rebuilt region to these positions
instead of asking the walk to land near them, and the backbone step places the seam residues'
``N``, ``C`` and ``O`` from the same functions, which is why they return those atoms too.

Pure geometry: arrays in, arrays out, no :class:`~dodo.structure.Structure`. Every bond length
and angle is one of the measured constants in :mod:`dodo.constants`; nothing here restates one.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Final

import numpy as np

from ..constants import (
    C_N_CA_ANGLE,
    C_N_PEPTIDE_BOND_LENGTH,
    C_O_BOND_LENGTH,
    CA_C_BOND_LENGTH,
    CA_C_N_ANGLE,
    CA_C_O_ANGLE,
    N_CA_BOND_LENGTH,
)
from ..exceptions import GeometryError

__all__ = [
    "CA_TO_NEXT_N",
    "C_TO_NEXT_CA",
    "PHI_ALLOWED",
    "PHI_PREFERRED",
    "TRANS_CA_CA",
    "NextResidue",
    "PreviousResidue",
    "after_anchor",
    "before_anchor",
    "dihedral",
    "enumerate_circle",
    "phi_class",
    "phi_in",
]

#: Omega of a *trans* peptide, in degrees. Not a tunable: it is what "trans" means.
_TRANS: Final[float] = 180.0


def _third_side(first: float, second: float, angle_degrees: float) -> float:
    """Length of the side opposite ``angle_degrees`` in a triangle with the two given sides."""
    return math.sqrt(
        first * first
        + second * second
        - 2.0 * first * second * math.cos(math.radians(angle_degrees))
    )


#: Distance from a residue's alpha carbon to the NEXT residue's nitrogen, in Angstroms: the
#: ``CA-C`` and ``C-N`` bonds meeting at the ``CA-C-N`` angle. 2.425 A. Every C-side pin sits
#: exactly this far from the folded residue's ``N``.
CA_TO_NEXT_N: Final[float] = _third_side(CA_C_BOND_LENGTH, C_N_PEPTIDE_BOND_LENGTH, CA_C_N_ANGLE)

#: Distance from a residue's carbonyl carbon to the NEXT residue's alpha carbon, in Angstroms:
#: the ``C-N`` and ``N-CA`` bonds meeting at the ``C-N-CA`` angle. 2.435 A. Every N-side pin sits
#: exactly this far from the folded residue's ``C``.
C_TO_NEXT_CA: Final[float] = _third_side(C_N_PEPTIDE_BOND_LENGTH, N_CA_BOND_LENGTH, C_N_CA_ANGLE)


def _trans_ca_ca() -> float:
    """CA-CA separation across an ideal *trans* peptide, from the same four numbers."""
    # In the peptide plane, with C at the origin and N along +x: CA(i) sits at the CA-C-N angle
    # off the C->N direction, CA(i+1) at the C-N-CA angle off the N->C direction, on the
    # opposite side of the bond.
    first = math.radians(CA_C_N_ANGLE)
    turn = math.radians(180.0 - C_N_CA_ANGLE)
    ca = (CA_C_BOND_LENGTH * math.cos(first), CA_C_BOND_LENGTH * math.sin(first))
    ca_next = (
        C_N_PEPTIDE_BOND_LENGTH + N_CA_BOND_LENGTH * math.cos(turn),
        -N_CA_BOND_LENGTH * math.sin(turn),
    )
    return math.hypot(ca_next[0] - ca[0], ca_next[1] - ca[1])


#: Alpha-carbon separation across an ideal *trans* peptide, in Angstroms: 3.80, within a
#: hundredth of an Angstrom of the 3.81 A virtual bond the walk builds with. A pin is this far
#: from the alpha carbon of the folded residue it is bonded to when that residue's own bond to
#: the shared peptide (``CA-C`` on the N side, ``N-CA`` on the C side) has its ideal length, and
#: a few hundredths of an Angstrom off when it does not: one of the two CA-to-peptide bonds
#: belongs to the folded residue and is taken as the input has it.
TRANS_CA_CA: Final[float] = _trans_ca_ca()

#: Phi ranges, in degrees, a C-side pin is drawn from FIRST, by residue class of the folded
#: residue whose phi it is. Inclusive ``(low, high)`` intervals.
#:
#: MEASURED on this repository's own fixtures: phi of every folded-domain residue with a bonded
#: predecessor in dnmt3a, arf19, p300 and 6kn7 -- 9,401 residues.
#:
#: * ``PRO`` (396): the ring fixes phi. 395 of 396 lie in -95..-45 (observed -94.7 to -42.1).
#: * ``GLY`` (569): no side chain, so both signs are populated -- 46% negative (-178 to -51) and
#:   54% positive (57 to 180). All 569 lie outside -45..45, and that gap is the only thing
#:   excluded.
#: * everything else (8,436): 97.1% (8,190) are negative, -180..-45, together with the few
#:   degrees of the same beta basin that wrap past 180.
PHI_PREFERRED: Final[dict[str, tuple[tuple[float, float], ...]]] = {
    "PRO": ((-95.0, -45.0),),
    "GLY": ((-180.0, -45.0), (45.0, 180.0)),
    "other": ((-180.0, -45.0), (165.0, 180.0)),
}

#: Phi ranges a C-side pin may take at all, when nothing in :data:`PHI_PREFERRED` can be used.
#:
#: The same measurement. For a residue that is neither glycine nor proline this adds the
#: left-handed basin, 45..95, which holds 2.5% of them (211 of 8,436) -- real, but rare enough
#: that drawing from it as readily as from the main basin would put one seam in four there. With
#: it, 99.6% (8,401) are covered; the 35 left over are scattered through -45..45 and above 95.
#: Glycine and proline have no second tier: their preferred ranges already hold all but one.
PHI_ALLOWED: Final[dict[str, tuple[tuple[float, float], ...]]] = {
    "PRO": PHI_PREFERRED["PRO"],
    "GLY": PHI_PREFERRED["GLY"],
    "other": (*PHI_PREFERRED["other"], (45.0, 95.0)),
}


@dataclass(frozen=True, slots=True)
class NextResidue:
    """The backbone atoms a folded residue dictates for the residue bonded AFTER it."""

    #: Backbone nitrogen, ``(3,)``.
    n: np.ndarray
    #: Alpha carbon, ``(3,)``. This is the N-side pin.
    ca: np.ndarray


@dataclass(frozen=True, slots=True)
class PreviousResidue:
    """The backbone atoms a folded residue allows the residue bonded BEFORE it, for some phi.

    Every array has one row per value of phi asked for -- ``(3,)`` for a single phi, ``(k, 3)``
    for ``k`` of them.
    """

    #: The folded residue's phi, in degrees, that each row corresponds to.
    phi: np.ndarray
    #: Alpha carbon. This is the C-side pin.
    ca: np.ndarray
    #: Carbonyl carbon, bonded to the folded residue's nitrogen.
    c: np.ndarray
    #: Carbonyl oxygen.
    o: np.ndarray


def _unit(vector: np.ndarray, what: str) -> np.ndarray:
    norm = float(np.linalg.norm(vector))
    if not math.isfinite(norm) or norm < 1e-9:
        raise GeometryError(
            f"Cannot place a seam: {what} is degenerate (two of the atoms defining it coincide "
            f"or are not finite)."
        )
    result: np.ndarray = vector / norm
    return result


def _place(
    a: np.ndarray,
    b: np.ndarray,
    c: np.ndarray,
    *,
    bond: float,
    angle: float,
    torsion: np.ndarray | float,
) -> np.ndarray:
    """Place atom ``d`` bonded to ``c``: ``|d - c|``, angle ``b-c-d`` and dihedral ``a-b-c-d``.

    The standard internal-to-Cartesian step. ``angle`` and ``torsion`` are in degrees, and the
    dihedral follows the IUPAC sign convention :func:`dihedral` measures. ``torsion`` may be an
    array, in which case one position per value is returned, ``(k, 3)``.
    """
    bc = _unit(c - b, "a bond direction")
    normal = _unit(np.cross(b - a, bc), "a reference plane")
    in_plane = np.cross(normal, bc)
    theta = math.radians(angle)
    tau = np.radians(np.asarray(torsion, dtype=np.float64))
    along = -bond * math.cos(theta)
    across = bond * math.sin(theta)
    offset = (
        along * bc
        + (across * np.cos(tau))[..., None] * in_plane
        + (across * np.sin(tau))[..., None] * normal
    )
    placed: np.ndarray = c + offset
    return placed


def _place_each(
    a: np.ndarray, b: np.ndarray, c: np.ndarray, *, bond: float, angle: float, torsion: float
) -> np.ndarray:
    """:func:`_place` for ``(k, 3)`` positions of ``c`` and one torsion: ``(k, 3)`` placed atoms.

    The same arithmetic as :func:`_place`, row by row, so the two agree to the last bit.
    """
    bc = c - b
    length = np.linalg.norm(bc, axis=1)
    if not np.all(np.isfinite(length)) or np.any(length < 1e-9):
        raise GeometryError(
            "Cannot place a seam: a bond direction is degenerate (two of the atoms defining "
            "it coincide or are not finite)."
        )
    bc = bc / length[:, None]
    normal = np.cross(b - a, bc)
    size = np.linalg.norm(normal, axis=1)
    if not np.all(np.isfinite(size)) or np.any(size < 1e-9):
        raise GeometryError(
            "Cannot place a seam: a reference plane is degenerate (two of the atoms defining "
            "it coincide or are not finite)."
        )
    normal = normal / size[:, None]
    in_plane = np.cross(normal, bc)
    theta = math.radians(angle)
    tau = np.radians(np.asarray(torsion, dtype=np.float64))
    along = -bond * math.cos(theta)
    across = bond * math.sin(theta)
    offset = along * bc + (across * np.cos(tau)) * in_plane + (across * np.sin(tau)) * normal
    placed: np.ndarray = c + offset
    return placed


def dihedral(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> float:
    """Dihedral angle ``a-b-c-d`` in degrees, IUPAC sign, in ``(-180, 180]``.

    ``dihedral(C(i-1), N(i), CA(i), C(i))`` is phi of residue ``i``, which is the parameter
    :func:`before_anchor` takes.
    """
    b0, b1, b2 = a - b, c - b, d - c
    axis = _unit(b1, "the central bond of a dihedral")
    v = b0 - float(b0 @ axis) * axis
    w = b2 - float(b2 @ axis) * axis
    return float(np.degrees(np.arctan2(float(np.cross(axis, v) @ w), float(v @ w))))


def after_anchor(anchor_ca: np.ndarray, anchor_c: np.ndarray, anchor_o: np.ndarray) -> NextResidue:
    """Return the ``N`` and ``CA`` a folded residue dictates for the residue after it.

    Parameters
    ----------
    anchor_ca, anchor_c, anchor_o
        Alpha carbon, carbonyl carbon and carbonyl oxygen of the folded residue, ``(3,)`` each.
        The three define the peptide plane; the oxygen is what says which side of the
        ``CA -> C`` line the next nitrogen is on.

    Returns
    -------
    NextResidue
        ``n`` at the ideal ``C-N`` bond length and ``CA-C-N`` angle, in the plane and opposite
        the oxygen; ``ca`` at the ideal ``N-CA`` bond length and ``C-N-CA`` angle, *trans* to
        ``anchor_ca``. By construction ``ca`` is :data:`C_TO_NEXT_CA` from ``anchor_c``.

    Raises
    ------
    ~dodo.exceptions.GeometryError
        If the three atoms are collinear or coincide, so they define no plane.
    """
    ca = np.asarray(anchor_ca, dtype=np.float64)
    c = np.asarray(anchor_c, dtype=np.float64)
    o = np.asarray(anchor_o, dtype=np.float64)
    # An sp2 carbon: N lies in the plane of CA, C and O, across the CA-C line from O.
    n = _place(o, ca, c, bond=C_N_PEPTIDE_BOND_LENGTH, angle=CA_C_N_ANGLE, torsion=_TRANS)
    next_ca = _place(ca, c, n, bond=N_CA_BOND_LENGTH, angle=C_N_CA_ANGLE, torsion=_TRANS)
    return NextResidue(n=n, ca=next_ca)


def before_anchor(
    anchor_n: np.ndarray,
    anchor_ca: np.ndarray,
    anchor_c: np.ndarray | None,
    phi: np.ndarray | float,
) -> PreviousResidue:
    """Return the ``CA``, ``C`` and ``O`` a folded residue allows the residue before it.

    Parameters
    ----------
    anchor_n, anchor_ca
        Backbone nitrogen and alpha carbon of the folded residue, ``(3,)`` each. They fix the
        axis the previous peptide plane turns about.
    anchor_c
        The folded residue's carbonyl carbon, which is what its phi is measured against. Pass
        ``None`` when the input does not contain it: the circle is the same circle, but the
        angle is then counted from an arbitrary (deterministic) direction and is NOT a phi, so
        no phi range can be applied to it.
    phi
        The folded residue's phi in degrees -- ``dihedral(C(prev), N, CA, C)`` -- as a single
        value or an array of them.

    Returns
    -------
    PreviousResidue
        For each phi: ``c`` at the ideal ``C-N`` bond length and ``C-N-CA`` angle from the
        folded ``N``; ``ca`` at the ideal ``CA-C`` bond length and ``CA-C-N`` angle, *trans* to
        ``anchor_ca``; ``o`` in the same plane at the ideal ``C=O`` length and ``CA-C-O`` angle.
        Every ``ca`` is exactly :data:`CA_TO_NEXT_N` from ``anchor_n``, and :data:`TRANS_CA_CA`
        from ``anchor_ca`` to within what the folded residue's own ``N-CA`` bond departs from
        ideal.

    Raises
    ------
    ~dodo.exceptions.GeometryError
        If the atoms given are collinear or coincide.
    """
    n = np.asarray(anchor_n, dtype=np.float64)
    ca = np.asarray(anchor_ca, dtype=np.float64)
    phis = np.asarray(phi, dtype=np.float64)
    reference = _phi_reference(n, ca, anchor_c)
    c = _place(reference, ca, n, bond=C_N_PEPTIDE_BOND_LENGTH, angle=C_N_CA_ANGLE, torsion=phis)

    # The rest of the plane follows from the folded N and CA and each C; each row has its own
    # reference plane. All rows at once: one position at a time, the 720-point circle used for
    # the shortest regions was 0.4 s of a 0.6 s rebuild.
    flat_c = c.reshape(-1, 3)
    previous_ca = _place_each(
        ca, n, flat_c, bond=CA_C_BOND_LENGTH, angle=CA_C_N_ANGLE, torsion=_TRANS
    )
    # The oxygen is cis to the folded CA across the C-N bond, and its angle to N is whatever
    # the other two angles about the planar carbon leave.
    oxygen = _place_each(
        ca,
        n,
        flat_c,
        bond=C_O_BOND_LENGTH,
        angle=360.0 - CA_C_N_ANGLE - CA_C_O_ANGLE,
        torsion=0.0,
    )
    shape = c.shape
    return PreviousResidue(phi=phis, ca=previous_ca.reshape(shape), c=c, o=oxygen.reshape(shape))


def _phi_reference(n: np.ndarray, ca: np.ndarray, anchor_c: np.ndarray | None) -> np.ndarray:
    """Return the atom phi is measured against: the folded residue's C, or a stand-in for it."""
    if anchor_c is not None:
        return np.asarray(anchor_c, dtype=np.float64)
    # No carbonyl carbon in the input. Any point off the N->CA axis defines a zero for the
    # angle; take the coordinate axis the bond is least aligned with, so the choice is stable.
    axis = _unit(ca - n, "the N -> CA axis of the folded residue")
    least = int(np.argmin(np.abs(axis)))
    offset = np.zeros(3, dtype=np.float64)
    offset[least] = 1.0
    stand_in: np.ndarray = ca + offset
    return stand_in


def enumerate_circle(
    anchor_n: np.ndarray,
    anchor_ca: np.ndarray,
    anchor_c: np.ndarray | None = None,
    *,
    step: float = 5.0,
) -> PreviousResidue:
    """Return the previous residue at every ``step`` degrees of phi, right round the circle.

    ``-180 + step, ..., 180`` -- 72 positions at the default 5 degrees, which moves the pinned
    alpha carbon under 0.1 A from one to the next (the circle is about an Angstrom in radius).
    """
    if not (math.isfinite(step) and 0.0 < step <= 360.0):
        raise GeometryError(f"step must be a positive number of degrees, got {step!r}.")
    count = max(1, round(360.0 / step))
    phis = -180.0 + (360.0 / count) * np.arange(1, count + 1)
    return before_anchor(anchor_n, anchor_ca, anchor_c, phis)


def phi_class(residue_name: str) -> str:
    """Return the key of :data:`PHI_PREFERRED` / :data:`PHI_ALLOWED` for a residue name."""
    name = str(residue_name).upper()
    return name if name in ("GLY", "PRO") else "other"


def phi_in(phi: np.ndarray | float, ranges: tuple[tuple[float, float], ...]) -> np.ndarray:
    """Return which of ``phi`` (degrees) fall inside any of the inclusive ``ranges``."""
    values = np.asarray(phi, dtype=np.float64)
    inside = np.zeros(values.shape, dtype=bool)
    for low, high in ranges:
        inside |= (values >= low) & (values <= high)
    return inside
