"""Closing a walk onto a fixed anchor: the free-chain propagators that guide it.

A region between two folded domains has to end exactly one bond from a fixed alpha carbon.
The walk engine used to get there with an extension schedule -- hold the remaining distance at
a constant fraction of the remaining reach -- and it arrived, but with the wrong shape:
MEASURED against a reference sampler of the same chain model, the pseudo-angle at the closing
residue was 19 to 26 degrees too sharp at every length and extension, the one before it up to
23 degrees, the one centred on the anchor 4 to 14, and on stretched loops the whole region was
bent the wrong way (first residue 8 to 13 degrees too sharp, mid-chain 4 to 5 too open).

What replaces the schedule is not another schedule. It is the one weight that makes a growing
chain end where it has to *without changing what kind of chain it is*: a candidate position is
weighted by the probability that a free chain continuing from it lands on the anchor in exactly
the bonds that are left. Growing with that weight draws from the free chain *conditioned on
closing* -- every residue, the last ones included, is then distributed as it would be in a free
chain that happened to end there. Nothing is tuned.

The model
---------
The free chain is the one the engine's growth step already draws: bonds of
:data:`~dodo.constants.CA_CA_BOND_LENGTH`; the pseudo-angle at each residue from
:func:`~dodo.constants.backbone_angle_grid` with the Gaussian weight of
:data:`~dodo.constants.BACKBONE_ANGLE_MEAN` and :data:`~dodo.constants.BACKBONE_ANGLE_SD`; the
pseudo-dihedral uniform. Its state is the last residue and the direction it was reached from,
so by symmetry the probability density of landing on a point ``n`` bonds later depends on that
point through two numbers only: its distance ``D`` and the angle ``alpha`` between the incoming
bond and the direction to it. That function, ``G_n(D, alpha)``, is the propagator.

Three regimes, one quantity
---------------------------
two bonds
    Closed form, and the only one that knows about the residue *beyond* the anchor: the last
    residue lies on a circle, and the weight integrates the vertex densities around it
    (:func:`closing_pair_weight`).
three to :data:`EXACT_BONDS` bonds
    Tabulated on a ``(D, alpha)`` grid by pushing the previous table through one free step.
more
    The stretched-chain (large-deviation) form: a chain that must cover ``D`` in ``n`` bonds
    behaves like a free chain under the constant force ``f`` at which its mean advance per bond
    is ``D / n``, and ``G_n ~ exp(n ln lambda(f) - f D) c_f(alpha)`` with ``lambda`` the growth
    rate and ``c_f`` the eigenfunction of one forced step. One small table serves every ``n``.

The tables are data, not code: :func:`build_tables` takes about ten seconds, so they are built
once (``python -m dodo.engines.closure``), shipped beside this module as
:data:`TABLE_FILE`, and checked on load against the angle model they were built for.
"""

from __future__ import annotations

import io
import math
import platform
import sys
import zipfile
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Final

import numpy as np

from ..constants import (
    BACKBONE_ANGLE_MAX,
    BACKBONE_ANGLE_MEAN,
    BACKBONE_ANGLE_MIN,
    BACKBONE_ANGLE_SD,
    CA_CA_BOND_LENGTH,
    backbone_angle_grid,
)
from ..exceptions import EngineError

__all__ = [
    "EXACT_BONDS",
    "TABLE_FILE",
    "VERTEX_DENSITY_CEILING",
    "ClosureTables",
    "build_environment",
    "build_tables",
    "closing_pair_weight",
    "log_propagator",
    "log_vertex_density",
    "tables",
    "write_tables",
]

#: Bonds from the far anchor within which the propagator is tabulated rather than taken in its
#: stretched-chain form.
#:
#: MEASURED against reference ensembles of the same chain (loops of 6 to 40 residues at 0.1 to
#: 0.9 of their reach, 3000 conformers each). With 6 the stretched form is in use where it is
#: still 10 to 26% off -- it is an expansion in one over the number of bonds -- and the last
#: three pseudo-angles of slack loops came out up to 2.8 degrees low; with 8 they were within
#: 1.6 degrees on every loop; 12 was no closer and needs twice the tables.
EXACT_BONDS: Final[int] = 8

#: The shipped tables. Regenerate with ``python -m dodo.engines.closure`` after any change to the
#: angle model in :mod:`dodo.constants`; loading refuses a file built for a different one.
TABLE_FILE: Final[Path] = Path(__file__).with_name("closure_tables.npz")

#: Points on each closure circle when a candidate's closures are integrated.
_RING_POINTS: Final[int] = 36

#: Grid of the tabulated propagators: distance step in Angstroms and angle nodes over [0, pi].
#: The tables are stored in single precision; see :func:`build_tables` for what that costs.
_NEAR_STEP: Final[float] = 0.15
_NEAR_ALPHA_NODES: Final[int] = 61

#: Angle nodes over [0, pi] of the stretched-chain eigenfunction.
_SHAPE_ALPHA_NODES: Final[int] = 61

#: Azimuth nodes over [0, pi] when one free step is integrated to build a table.
_BUILD_PHI_NODES: Final[int] = 32

#: Forces, in inverse Angstroms, at which the stretched-chain table is built. Linear where the
#: chain responds linearly, geometric beyond; the last node holds a chain at 99.5% of its
#: greatest possible advance per bond.
_FORCE_LINEAR: Final[tuple[float, float, int]] = (0.0, 1.0, 101)
_FORCE_GEOMETRIC: Final[tuple[float, float, int]] = (1.02, 60.0, 120)

_Z_HAT: Final[np.ndarray] = np.array([0.0, 0.0, 1.0])
_X_HAT: Final[np.ndarray] = np.array([1.0, 0.0, 0.0])


# ---------------------------------------------------------------------------
# The angle model
# ---------------------------------------------------------------------------


def _angle_law() -> tuple[np.ndarray, np.ndarray]:
    """Return the growth step's pseudo-angles in degrees and their probabilities."""
    grid = np.asarray(backbone_angle_grid(), dtype=np.float64)
    scaled = (grid - BACKBONE_ANGLE_MEAN) / BACKBONE_ANGLE_SD
    weight = np.exp(-0.5 * scaled * scaled)
    return grid, weight / weight.sum()


def log_vertex_density(theta_degrees: np.ndarray) -> np.ndarray:
    """Log density, per unit solid angle, of the next alpha carbon around a vertex.

    Parameters
    ----------
    theta_degrees
        Pseudo-angle at the vertex, in degrees.

    Returns
    -------
    np.ndarray
        ``log(w(theta) / sin(theta))`` with ``w`` the unnormalized Gaussian angle weight;
        ``-inf`` outside the angle window. Same shape as the input.

    Notes
    -----
    A free step draws the pseudo-angle with weight ``w`` and the dihedral uniformly, so a ring
    of the cone is as likely as its angle weight says however small its circumference is: per
    unit solid angle the density is ``w / sin``. That, not ``w``, is what a *position* is worth
    wherever positions rather than angles are being compared -- around a closure circle, say.
    """
    theta = np.asarray(theta_degrees, dtype=np.float64)
    inside = (theta >= BACKBONE_ANGLE_MIN - 1e-9) & (theta <= BACKBONE_ANGLE_MAX + 1e-9)
    scaled = (theta - BACKBONE_ANGLE_MEAN) / BACKBONE_ANGLE_SD
    with np.errstate(divide="ignore", invalid="ignore"):
        density: np.ndarray = np.where(
            inside, -0.5 * scaled * scaled - np.log(np.sin(np.radians(theta))), -np.inf
        )
    return density


def _vertex_density_ceiling() -> float:
    theta = np.linspace(BACKBONE_ANGLE_MIN, BACKBONE_ANGLE_MAX, 7001)
    return float(np.exp(np.max(log_vertex_density(theta))))


#: Largest value ``exp(log_vertex_density)`` takes inside the angle window. DERIVED.
VERTEX_DENSITY_CEILING: Final[float] = _vertex_density_ceiling()


# ---------------------------------------------------------------------------
# Two bonds: closed form
# ---------------------------------------------------------------------------


def closing_pair_weight(
    candidates: np.ndarray,
    apex: np.ndarray,
    end: np.ndarray,
    end_outer: np.ndarray | None,
    end_cone: tuple[np.ndarray, float, float] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Density of closing onto ``end`` in two bonds from each candidate position.

    Parameters
    ----------
    candidates
        ``(n_live, n_candidates, 3)`` positions offered for the second-to-last residue.
    apex
        ``(n_live, 3)`` residue each row's candidates are bonded to.
    end
        ``(3,)`` far anchor.
    end_outer
        ``(3,)`` fixed residue beyond the far anchor, or ``None``.
    end_cone
        ``(axis, low, high)``: a unit vector from the far anchor and the window in degrees
        that the angle between it and the bond from the anchor to the last residue must lie
        in; or ``None``. See :attr:`dodo.engines.base.IDRRequest.c_anchor_bonded_xyz`.

    Returns
    -------
    tuple
        ``(weight, without_junction)``, each ``(n_live, n_candidates)`` and zero where no
        closure exists inside the angle window. The first is the weight to draw with. The
        second leaves out everything at the far anchor -- the pseudo-angle centred on it and
        ``end_cone`` -- which is what the tabulated propagators continue; it is the same array
        when there is neither.

    Notes
    -----
    From a candidate ``c`` the last residue must sit one bond from both ``c`` and ``end``: a
    circle. The density of the whole closing pair is

        (1 / d) * j(theta_last) * mean over the circle of j(theta_c) * j(theta_end)

    with ``d = |end - c|``, ``j = w / sin`` (:func:`log_vertex_density`), ``theta_last`` the
    pseudo-angle at the last residue -- fixed by ``d`` alone -- ``theta_c`` the one at the
    candidate and ``theta_end`` the one at the far anchor, present only when ``end_outer`` is.
    The ``1 / d`` is the Jacobian of intersecting the two bond-length spheres. This is the
    candidate's exact weight: it counts the closures the candidate leaves, each at its own
    probability. ``end_cone`` enters as a zero-or-one factor beside ``j(theta_end)``: a point
    of the circle outside it is not a closure, so a candidate is worth only the closures
    that satisfy the pseudo-angle windows *and* the cone.

    Both are returned because their ratio, summed over a step's candidates, is the mean
    junction density over the closures open to the chain so far: the one factor a chain grown
    from the tables is missing. See :meth:`dodo.engines.walk.SelfAvoidingWalk._grow_steps`.
    """
    n_live, count, _ = candidates.shape
    bond = CA_CA_BOND_LENGTH
    to_end = end[None, None, :] - candidates
    separation = np.linalg.norm(to_end, axis=2)
    with np.errstate(invalid="ignore", divide="ignore"):
        last_angle = np.degrees(2.0 * np.arcsin(np.clip(separation / (2.0 * bond), 0.0, 1.0)))
        log_fixed = log_vertex_density(last_angle) - np.log(separation)
    feasible = np.isfinite(log_fixed)
    bare = np.zeros((n_live, count), dtype=np.float64)
    if not np.any(feasible):
        return bare, bare
    rows = np.nonzero(feasible)[0]
    here = candidates[feasible]
    reach = to_end[feasible]
    gap = separation[feasible]
    axis = reach / gap[:, None]
    reference = np.where(np.abs(axis[:, 2:3]) < 0.9, _Z_HAT, _X_HAT)
    first = np.cross(axis, reference)
    first /= np.linalg.norm(first, axis=1, keepdims=True)
    second = np.cross(axis, first)
    radius = np.sqrt(np.maximum(bond * bond - 0.25 * gap * gap, 0.0))
    psi = 2.0 * np.pi * (np.arange(_RING_POINTS, dtype=np.float64) / _RING_POINTS)
    # unit vectors from the candidate to each point of its closure circle
    out = (
        0.5 * reach[:, None, :]
        + radius[:, None, None]
        * (
            np.cos(psi)[None, :, None] * first[:, None, :]
            + np.sin(psi)[None, :, None] * second[:, None, :]
        )
    ) / bond
    back = (apex[rows] - here) / bond
    cosine = np.minimum(np.maximum(np.einsum("ij,ikj->ik", back, out), -1.0), 1.0)
    at_candidate = np.exp(log_vertex_density(np.degrees(np.arccos(cosine))))
    fixed = np.exp(log_fixed[feasible])
    bare[feasible] = fixed * np.mean(at_candidate, axis=1)
    if end_outer is None and end_cone is None:
        return bare, bare
    # unit vectors from the anchor to the same points of the circle: out - reach / bond
    from_anchor = out - (reach / bond)[:, None, :]
    at_anchor = np.ones(from_anchor.shape[:2], dtype=np.float64)
    if end_outer is not None:
        beyond = end_outer - end
        beyond = beyond / np.linalg.norm(beyond)
        cosine = np.minimum(np.maximum(np.einsum("ikj,j->ik", from_anchor, beyond), -1.0), 1.0)
        at_anchor = np.exp(log_vertex_density(np.degrees(np.arccos(cosine))))
    if end_cone is not None:
        axis_of_cone, low, high = end_cone
        cosine = np.minimum(
            np.maximum(np.einsum("ikj,j->ik", from_anchor, axis_of_cone), -1.0), 1.0
        )
        angle = np.degrees(np.arccos(cosine))
        at_anchor = at_anchor * ((angle >= low) & (angle <= high))
    weight = np.zeros((n_live, count), dtype=np.float64)
    weight[feasible] = fixed * np.mean(at_candidate * at_anchor, axis=1)
    return weight, bare


# ---------------------------------------------------------------------------
# The tables
# ---------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class ClosureTables:
    """The tabulated propagators; see the module docstring.

    Attributes
    ----------
    near
        ``near[k]`` is ``G_n`` for ``n = k + 3`` bonds on a grid of distance (rows,
        :attr:`near_step` Angstroms apart from zero) by ``alpha`` (columns, evenly over
        ``[0, pi]``). Zero where the point cannot be reached.
    near_step
        Distance between rows of :attr:`near`, in Angstroms.
    force
        ``(n_force,)`` forces of the stretched-chain table, in inverse Angstroms, increasing
        from zero.
    advance
        ``(n_force,)`` mean advance per bond along the force, in Angstroms: ``d ln lambda / df``.
    log_lambda
        ``(n_force,)`` log growth rate of one forced step.
    log_prefactor
        ``(n_force,)`` log of the slowly varying Gaussian prefactor of the stretched form.
    log_shape
        ``(n_force, n_alpha)`` log eigenfunction ``c_f(alpha)``: what the direction a chain
        arrives from is worth, at each force.
    force_nodes
        ``(n_force,)`` the indices ``0 .. n_force - 1`` as floats: what a distance per bond is
        interpolated onto to find its place between two forces.
    """

    near: tuple[np.ndarray, ...]
    near_step: float
    force: np.ndarray
    advance: np.ndarray
    log_lambda: np.ndarray
    log_prefactor: np.ndarray
    log_shape: np.ndarray
    force_nodes: np.ndarray


@lru_cache(maxsize=1)
def tables() -> ClosureTables:
    """Load :data:`TABLE_FILE`, once per process.

    Returns
    -------
    ClosureTables
        The shipped tables, read-only.

    Raises
    ------
    EngineError
        If the file is missing, or was built for a different bond length or angle model than
        :mod:`dodo.constants` now describes. Guiding a walk with the propagator of a different
        chain would bias every closure without failing anything, so this is refused loudly.
    """
    how = "Regenerate it with `python -m dodo.engines.closure`."
    if not TABLE_FILE.exists():
        raise EngineError(f"The closure tables are missing ({TABLE_FILE}). {how}")
    grid, law = _angle_law()
    with np.load(TABLE_FILE) as data:
        same_model = (
            float(data["bond_length"]) == CA_CA_BOND_LENGTH
            and data["angle_grid"].shape == grid.shape
            and np.array_equal(data["angle_grid"], grid)
            and np.allclose(data["angle_law"], law, rtol=1e-12, atol=0.0)
        )
        if not same_model or int(data["exact_bonds"]) < EXACT_BONDS:
            raise EngineError(
                f"The closure tables in {TABLE_FILE} were built for a different chain model "
                f"than dodo.constants now describes. {how}"
            )
        # Everything numeric; ``built_with`` is a note about where the file came from.
        loaded = {
            key: np.array(data[key], dtype=np.float64) for key in data.files if key != "built_with"
        }
    for array in loaded.values():
        array.setflags(write=False)
    return ClosureTables(
        near=tuple(loaded[f"near_{n}"] for n in range(3, EXACT_BONDS + 1)),
        near_step=float(loaded["near_step"]),
        force=loaded["force"],
        advance=loaded["advance"],
        log_lambda=loaded["log_lambda"],
        log_prefactor=loaded["log_prefactor"],
        log_shape=loaded["log_shape"],
        force_nodes=np.arange(loaded["force"].size, dtype=np.float64),
    )


def _bilinear(values: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Interpolate ``values[i, j]`` at fractional indices ``(x, y)``; zero outside the grid."""
    nx, ny = values.shape
    inside = (x >= 0.0) & (x <= nx - 1) & (y >= 0.0) & (y <= ny - 1)
    xi = np.clip(x, 0.0, nx - 1 - 1e-9)
    yi = np.clip(y, 0.0, ny - 1 - 1e-9)
    i0 = xi.astype(np.intp)
    j0 = yi.astype(np.intp)
    fx = xi - i0
    fy = yi - j0
    out: np.ndarray = (
        values[i0, j0] * (1.0 - fx) * (1.0 - fy)
        + values[i0 + 1, j0] * fx * (1.0 - fy)
        + values[i0, j0 + 1] * (1.0 - fx) * fy
        + values[i0 + 1, j0 + 1] * fx * fy
    )
    return np.where(inside, out, 0.0)


def log_propagator(n_bonds: int, distance: np.ndarray, alpha: np.ndarray) -> np.ndarray:
    """Log density that a free chain reaches a point in exactly ``n_bonds`` more bonds.

    Parameters
    ----------
    n_bonds
        Bonds still to be placed, at least 3.
    distance
        Distance from the current residue to the point, in Angstroms.
    alpha
        Angle in radians between the bond leading INTO the current residue and the direction
        from it to the point. Same shape as ``distance``.

    Returns
    -------
    np.ndarray
        Log density per unit volume at the point, up to a constant that depends on ``n_bonds``
        only; ``-inf`` where a table says the point cannot be reached. Same shape as
        ``distance``.

    Raises
    ------
    EngineError
        If ``n_bonds`` is below 3, or the shipped tables cannot be used; see :func:`tables`.

    Notes
    -----
    Up to :data:`EXACT_BONDS` bonds the value is interpolated from a table. Beyond, it is the
    stretched-chain form

        n ln lambda(f) - f D + ln c_f(alpha) + prefactor(f),     f such that advance(f) = D / n

    which is the saddle-point evaluation of the same density: exact as ``n`` grows, and
    MEASURED against the tables where both exist -- at 10 bonds its error over the states a
    chain visits has a standard deviation of 0.03 to 0.09 in the log, at 16 bonds 0.01 to 0.05.
    A caller must still exclude points beyond the chain's reach: the stretched form is finite
    everywhere.
    """
    if n_bonds < 3:
        raise EngineError(f"The propagator is tabulated from 3 bonds, not {n_bonds}.")
    held = tables()
    if n_bonds <= EXACT_BONDS:
        distance = np.asarray(distance, dtype=np.float64)
        alpha = np.asarray(alpha, dtype=np.float64)
        table = held.near[n_bonds - 3]
        a_step = np.pi / (table.shape[1] - 1)
        with np.errstate(divide="ignore"):
            near: np.ndarray = np.log(_bilinear(table, distance / held.near_step, alpha / a_step))
        return near

    # Every term below is written once and reused: this is evaluated for each candidate of
    # each residue of a long closing region, and at a few hundred elements an array expression
    # costs what its count of numpy calls costs.
    n_force = held.force.size
    position = np.interp(distance / n_bonds, held.advance, held.force_nodes)
    lower = np.minimum(position.astype(np.intp), n_force - 2)
    upper = lower + 1
    part = position - lower
    rest = 1.0 - part
    n_alpha = held.log_shape.shape[1]
    a_position = np.minimum(np.maximum(alpha / (np.pi / (n_alpha - 1)), 0.0), n_alpha - 1)
    a_lower = np.minimum(a_position.astype(np.intp), n_alpha - 2)
    a_upper = a_lower + 1
    a_part = a_position - a_lower
    a_rest = 1.0 - a_part
    shape = (
        held.log_shape[lower, a_lower] * rest * a_rest
        + held.log_shape[upper, a_lower] * part * a_rest
        + held.log_shape[lower, a_upper] * rest * a_part
        + held.log_shape[upper, a_upper] * part * a_part
    )
    force = held.force[lower] * rest + held.force[upper] * part
    far: np.ndarray = (
        n_bonds * (held.log_lambda[lower] * rest + held.log_lambda[upper] * part)
        - force * distance
        + held.log_prefactor[lower] * rest
        + held.log_prefactor[upper] * part
        + shape
    )
    return far


# ---------------------------------------------------------------------------
# Building the tables
# ---------------------------------------------------------------------------


def _greatest_reach(n_bonds: int) -> float:
    """Longest span of ``n_bonds`` bonds with every pseudo-angle at the top of the window."""
    half = math.radians(BACKBONE_ANGLE_MAX) / 2.0
    lateral = CA_CA_BOND_LENGTH * math.cos(half) if n_bonds % 2 else 0.0
    return math.hypot(n_bonds * CA_CA_BOND_LENGTH * math.sin(half), lateral)


def _ring_means() -> tuple[float, float, np.ndarray]:
    """Mean of ``j(theta_c)`` around the closure circle, by distance and incoming direction.

    Returns ``(d_low, d_step, values)``: the two-bond propagator without its far junction is
    ``j(theta_last) / d`` times ``values`` interpolated at ``(d, alpha)``.
    """
    bond = CA_CA_BOND_LENGTH
    d_low = 2.0 * bond * math.sin(math.radians(BACKBONE_ANGLE_MIN) / 2.0)
    d_high = 2.0 * bond * math.sin(math.radians(BACKBONE_ANGLE_MAX) / 2.0)
    n_d = 105
    d = np.linspace(d_low, d_high, n_d)
    alpha = np.linspace(0.0, np.pi, 2 * _NEAR_ALPHA_NODES - 1)
    psi = (np.arange(180, dtype=np.float64) + 0.5) * (np.pi / 180.0)
    cos_gamma = np.clip(d / (2.0 * bond), -1.0, 1.0)
    sin_gamma = np.sqrt(1.0 - cos_gamma * cos_gamma)
    cos_polar = (
        np.cos(alpha)[None, :, None] * cos_gamma[:, None, None]
        + np.sin(alpha)[None, :, None] * sin_gamma[:, None, None] * np.cos(psi)[None, None, :]
    )
    theta = 180.0 - np.degrees(np.arccos(np.clip(cos_polar, -1.0, 1.0)))
    values = np.mean(np.exp(log_vertex_density(theta)), axis=2)
    return d_low, (d_high - d_low) / (n_d - 1), values


def _two_bonds(
    distance: np.ndarray, alpha: np.ndarray, ring: tuple[float, float, np.ndarray]
) -> np.ndarray:
    """Return the two-bond propagator without its far junction, on the closed form's scale."""
    d_low, d_step, values = ring
    with np.errstate(invalid="ignore", divide="ignore"):
        last = np.degrees(2.0 * np.arcsin(np.clip(distance / (2.0 * CA_CA_BOND_LENGTH), 0.0, 1.0)))
        fixed = np.exp(log_vertex_density(last)) / distance
    fixed = np.where(np.isfinite(fixed), fixed, 0.0)
    a_step = np.pi / (values.shape[1] - 1)
    x = np.clip((distance - d_low) / d_step, 0.0, values.shape[0] - 1)
    two: np.ndarray = fixed * _bilinear(values, x, alpha / a_step)
    return two


def _one_more_bond(n_bonds: int, previous: np.ndarray | None) -> np.ndarray:
    """Tabulate ``G_n`` by taking one free step and continuing with ``G_{n-1}``.

    Parameters
    ----------
    n_bonds
        Bonds of the table to build, at least 3.
    previous
        The table for ``n_bonds - 1``, or ``None`` to continue with the closed form for two.

    Returns
    -------
    np.ndarray
        ``(n_distance, n_alpha)`` table on the grid :class:`ClosureTables` describes.

    Notes
    -----
    From a residue a distance ``D`` from the point, reached at angle ``alpha`` to it, a free
    step at pseudo-angle ``theta`` and azimuth ``phi`` leaves a new distance and a new angle;
    ``G_n(D, alpha)`` is the mean of ``G_{n-1}`` there over the step. The pseudo-angle is summed
    over the growth step's own grid and the azimuth integrated by the midpoint rule.
    """
    bond = CA_CA_BOND_LENGTH
    grid, law = _angle_law()
    polar = np.radians(180.0 - grid)
    phi = (np.arange(_BUILD_PHI_NODES, dtype=np.float64) + 0.5) * (np.pi / _BUILD_PHI_NODES)
    alpha = np.linspace(0.0, np.pi, _NEAR_ALPHA_NODES)
    a_step = np.pi / (_NEAR_ALPHA_NODES - 1)
    # (alpha, theta, phi): cosine of the next bond's angle to the direction of the point
    cos_gamma = (
        np.cos(polar)[None, :, None] * np.cos(alpha)[:, None, None]
        + np.sin(polar)[None, :, None] * np.sin(alpha)[:, None, None] * np.cos(phi)[None, None, :]
    )
    if previous is None:
        ring = _ring_means()

        def onward_from(next_d: np.ndarray, next_alpha: np.ndarray) -> np.ndarray:
            return _two_bonds(next_d, next_alpha, ring)

    else:
        table = previous

        def onward_from(next_d: np.ndarray, next_alpha: np.ndarray) -> np.ndarray:
            return _bilinear(table, next_d / _NEAR_STEP, next_alpha / a_step)

    d = np.arange(0.0, _greatest_reach(n_bonds) + 2.0 * _NEAR_STEP, _NEAR_STEP)
    values = np.zeros((d.size, alpha.size), dtype=np.float64)
    for i, here in enumerate(d):
        if here <= 0.0:
            continue
        next_d = np.sqrt(
            np.maximum(here * here + bond * bond - 2.0 * bond * here * cos_gamma, 1e-12)
        )
        next_alpha = np.arccos(np.clip((here * cos_gamma - bond) / next_d, -1.0, 1.0))
        values[i] = np.einsum("atp,t->a", onward_from(next_d, next_alpha), law) / phi.size
    return values


def _near_tables(up_to: int) -> list[np.ndarray]:
    """``G_n`` for ``n = 3 .. up_to``, each built from the one before."""
    built: list[np.ndarray] = []
    for n_bonds in range(3, up_to + 1):
        built.append(_one_more_bond(n_bonds, built[-1] if built else None))
    return built


def _forces() -> np.ndarray:
    return np.concatenate([np.linspace(*_FORCE_LINEAR), np.geomspace(*_FORCE_GEOMETRIC)])


def _forced_step(forces: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Growth rate and eigenfunction of one free step under each constant force.

    Parameters
    ----------
    forces
        ``(n_force,)`` forces in inverse Angstroms.

    Returns
    -------
    tuple
        ``(log_lambda, log_shape)``: ``(n_force,)`` and ``(n_force, n_alpha)``.

    Notes
    -----
    With ``Z_n(f, alpha)`` the mean of ``exp(f * advance along the force)`` over ``n`` free
    steps of a chain that arrived at angle ``alpha`` to the force, one more step gives
    ``Z_{n+1} = T_f Z_n``. Iterating from ``Z_0 = 1``, ``Z_n -> lambda^n c_f(alpha)``: the
    direction a chain arrived from is forgotten within a few bonds, so the iteration settles in
    tens of steps and is stopped when ``ln lambda`` has.

    ``Z`` is interpolated between angle nodes in the log. At the largest forces it falls by
    e^8 from one node to the next, which a straight line through the values gets wrong by tens
    of percent and a straight line through the logs does not.
    """
    bond = CA_CA_BOND_LENGTH
    grid, law = _angle_law()
    polar = np.radians(180.0 - grid)
    n_alpha, n_phi = _SHAPE_ALPHA_NODES, 48
    alpha = np.linspace(0.0, np.pi, n_alpha)
    phi = (np.arange(n_phi, dtype=np.float64) + 0.5) * (np.pi / n_phi)
    cos_gamma = np.clip(
        np.cos(polar)[None, :, None] * np.cos(alpha)[:, None, None]
        + np.sin(polar)[None, :, None] * np.sin(alpha)[:, None, None] * np.cos(phi)[None, None, :],
        -1.0,
        1.0,
    )
    position = np.arccos(cos_gamma) / (np.pi / (n_alpha - 1))
    lower = np.minimum(position.astype(np.intp), n_alpha - 2)
    part = position - lower
    log_lambda = np.zeros(forces.size, dtype=np.float64)
    log_shape = np.zeros((forces.size, n_alpha), dtype=np.float64)
    for k, force in enumerate(forces):
        # f b (cos - 1) keeps every exponent at or below zero; the f b is restored at the end
        tilt = force * bond * (cos_gamma - 1.0)
        log_current = np.zeros(n_alpha, dtype=np.float64)
        log_scale = 0.0
        log_growth = previous = math.inf
        steps = 0
        while steps < 400:
            onward = log_current[lower] * (1.0 - part) + log_current[lower + 1] * part
            stepped = np.einsum("atp,t->a", np.exp(tilt + onward), law) / n_phi
            log_growth = math.log(float(stepped.max()))
            log_scale += log_growth
            log_current = np.log(stepped) - log_growth
            steps += 1
            if abs(log_growth - previous) < 1e-13:
                break
            previous = log_growth
        log_lambda[k] = log_growth + force * bond
        log_shape[k] = log_scale + log_current - steps * log_growth
    return log_lambda, log_shape


def build_environment() -> str:
    """Name the platform, Python and numpy that tables built here would come from.

    Recorded in the file as ``built_with``. The engine never reads it. It is there because the
    double-precision tables come out of ``exp``, ``log`` and ``arccos``, which may differ in
    the last bit from one platform or numpy build to the next: a file can be expected to
    regenerate byte for byte only where this matches, and to a tolerance elsewhere. It names no
    machine and no user.
    """
    return (
        f"{platform.platform()} | python {sys.version_info.major}.{sys.version_info.minor} | "
        f"numpy {np.__version__}"
    )


def build_tables(exact_bonds: int = EXACT_BONDS) -> dict[str, np.ndarray]:
    """Compute everything :data:`TABLE_FILE` holds, from :mod:`dodo.constants` alone.

    Parameters
    ----------
    exact_bonds
        Largest number of bonds to tabulate exactly.

    Returns
    -------
    dict
        Arrays by the names :func:`tables` reads, plus the bond length and angle model they
        were built for and :func:`build_environment`.

    Notes
    -----
    The two-dimensional tables are rounded to single precision, which halves the shipped file
    and changes a weight in its eighth digit; the one-dimensional ones, which enter multiplied
    by the number of bonds, are kept in double.
    """
    grid, law = _angle_law()
    forces = _forces()
    log_lambda, log_shape = _forced_step(forces)
    # lambda is even in the force, so differentiate on the mirrored grid: f = 0 is then an
    # interior node and the advance there is exactly zero.
    mirrored_force = np.concatenate([-forces[:0:-1], forces])
    mirrored = np.concatenate([log_lambda[:0:-1], log_lambda])
    advance = np.gradient(mirrored, mirrored_force)[forces.size - 1 :]
    advance[0] = 0.0
    variance = np.gradient(np.concatenate([-advance[:0:-1], advance]), mirrored_force)[
        forces.size - 1 :
    ]
    with np.errstate(divide="ignore", invalid="ignore"):
        transverse = np.where(forces > 0.0, advance / forces, variance[0])
    out: dict[str, np.ndarray] = {
        "built_with": np.array(build_environment()),
        "bond_length": np.array(CA_CA_BOND_LENGTH),
        "angle_grid": grid,
        "angle_law": law,
        "exact_bonds": np.array(exact_bonds),
        "near_step": np.array(_NEAR_STEP),
        "force": forces,
        "advance": advance,
        "log_lambda": log_lambda,
        # Gaussian fluctuations about the saddle point: one longitudinal, two transverse
        "log_prefactor": -0.5 * np.log(variance) - np.log(transverse),
        "log_shape": log_shape.astype(np.float32),
    }
    for n_bonds, table in zip(range(3, exact_bonds + 1), _near_tables(exact_bonds), strict=True):
        out[f"near_{n_bonds}"] = table.astype(np.float32)
    return out


def write_tables(path: Path = TABLE_FILE, exact_bonds: int = EXACT_BONDS) -> Path:
    """Build the tables and write them to ``path``; see :func:`build_tables`.

    Parameters
    ----------
    path
        Where to write. Defaults to the shipped file.
    exact_bonds
        Largest number of bonds to tabulate exactly.

    Returns
    -------
    Path
        ``path``.

    Notes
    -----
    The file is an ``.npz`` that :func:`numpy.load` reads, but it is not written with
    :func:`numpy.savez`: that stamps every member with the time of writing, so two builds of the
    same tables would differ and nobody could tell a regenerated file from a changed one. Here
    the members are written in name order, uncompressed, with a fixed timestamp, so the same
    tables are the same bytes -- which is what the test that regenerates the file compares.
    Uncompressed costs little: the tables are single-precision noise as far as a compressor is
    concerned (272 kB stored against 229 kB deflated).
    """
    arrays = build_tables(exact_bonds)
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_STORED) as archive:
        for name in sorted(arrays):
            member = zipfile.ZipInfo(f"{name}.npy", date_time=(1980, 1, 1, 0, 0, 0))
            member.external_attr = 0o644 << 16
            payload = io.BytesIO()
            np.lib.format.write_array(payload, np.asanyarray(arrays[name]), allow_pickle=False)
            archive.writestr(member, payload.getvalue())
    tables.cache_clear()
    return path


if __name__ == "__main__":  # pragma: no cover - maintenance entry point
    print(f"wrote {write_tables()}")
