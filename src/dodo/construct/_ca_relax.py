"""Inner loop of the alpha-carbon adjustment.

Plain Python on purpose: it uses nothing but ``math`` and scalar indexing, so numba compiles
this very source when it is importable (:func:`dodo.construct.ca_adjust._relax_function`) and
the interpreter runs it when it is not. One source, two speeds, the same arithmetic -- there
is no second implementation to keep in step. See :mod:`dodo.construct.ca_adjust` for what the
constraints mean and where their numbers come from.
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

if TYPE_CHECKING:  # pragma: no cover - annotations only; the loop itself touches no numpy API
    import numpy as np

__all__ = ["relax"]

#: ``sin(theta)`` below which three alpha carbons count as collinear, so the plane an angle is
#: opened or closed in is undefined and a perpendicular has to be chosen for it.
_COLLINEAR_SINE = 1.0e-9

#: Squared area, in A^4, below which three alpha carbons span no plane, so that a twist measured
#: from it means nothing. The angle correction bends such a residue first.
_NO_PLANE = 1.0e-6

#: The most one correction turns a twist by, in radians: a little under 6 degrees.
_MAX_TURN = 0.1


def relax(
    x: np.ndarray,
    low: np.ndarray,
    high: np.ndarray,
    aim_low: np.ndarray,
    aim_high: np.ndarray,
    angle_low: np.ndarray,
    angle_high: np.ndarray,
    angle_aim_low: np.ndarray,
    angle_aim_high: np.ndarray,
    twist_centre: np.ndarray,
    twist_reach: np.ndarray,
    twist_aim: np.ndarray,
    pairs: np.ndarray,
    contact: float,
    contact_aim: float,
    max_sweeps: int,
) -> int:
    """Sweep the constraints over ``x`` in place until a sweep moves nothing.

    Gauss-Seidel: each correction is applied at once, so the next constraint in the same sweep
    sees it. Every correction is split between the atoms it involves so that it stays where the
    fault is instead of being carried down the chain, and only a constraint that is VIOLATED
    moves anything -- an atom whose links, angle and neighbours are all in range is never
    touched, which is what keeps the movement proportional to the damage.

    Parameters
    ----------
    x
        ``(n, 3)`` float64 alpha carbons, C-contiguous. Modified in place.
    low, high
        ``(n - 1,)`` float64: the spacing each consecutive pair must lie in. A pair that is not
        bonded has ``0`` and ``inf``.
    aim_low, aim_high
        ``(n - 1,)`` float64: where a pair below ``low`` or above ``high`` is put.
    angle_low, angle_high
        ``(n,)`` float64, radians: the window of the angle at each alpha carbon between its two
        neighbours. A residue with nothing to constrain has a ``low`` of 0 or less and a
        ``high`` of pi or more.
    angle_aim_low, angle_aim_high
        ``(n,)`` float64, radians: where an angle below or above its window is put.
    twist_centre, twist_reach
        ``(n - 1,)`` float64, radians: the dihedral of the four alpha carbons about each
        consecutive pair must lie within ``twist_reach`` of ``twist_centre``. A pair with
        nothing to constrain has a reach of pi or more.
    twist_aim
        ``(n - 1,)`` float64, radians: how far from the centre a twist outside is put.
    pairs
        ``(m, 2)`` int64: non-bonded pairs to hold at least ``contact`` apart.
    contact, contact_aim
        The distance below which a pair is moved, and the distance it is moved to.
    max_sweeps
        Sweeps allowed.

    Returns
    -------
    int
        Sweeps that moved something before one moved nothing, or ``-1`` when ``max_sweeps``
        were used up first.
    """
    n = x.shape[0]
    n_pairs = pairs.shape[0]
    for sweep in range(max_sweeps):
        moved = False

        # --- spacing of bonded pairs -------------------------------------------------------
        for i in range(n - 1):
            dx = x[i + 1, 0] - x[i, 0]
            dy = x[i + 1, 1] - x[i, 1]
            dz = x[i + 1, 2] - x[i, 2]
            length = math.sqrt(dx * dx + dy * dy + dz * dz)
            if length < low[i]:
                aim = aim_low[i]
            elif length > high[i]:
                aim = aim_high[i]
            else:
                continue
            moved = True
            if length > 0.0:
                scale = 0.5 * (length - aim) / length
            else:
                # Two alpha carbons on one point have no direction to part along; any will do,
                # and it must not depend on anything random.
                dx = 1.0
                dy = 0.0
                dz = 0.0
                scale = -0.5 * aim
            x[i, 0] += scale * dx
            x[i, 1] += scale * dy
            x[i, 2] += scale * dz
            x[i + 1, 0] -= scale * dx
            x[i + 1, 1] -= scale * dy
            x[i + 1, 2] -= scale * dz

        # --- angle at each alpha carbon ----------------------------------------------------
        for i in range(1, n - 1):
            a_low = angle_low[i]
            a_high = angle_high[i]
            if a_low <= 0.0 and a_high >= math.pi:
                continue
            ux = x[i - 1, 0] - x[i, 0]
            uy = x[i - 1, 1] - x[i, 1]
            uz = x[i - 1, 2] - x[i, 2]
            vx = x[i + 1, 0] - x[i, 0]
            vy = x[i + 1, 1] - x[i, 1]
            vz = x[i + 1, 2] - x[i, 2]
            p = math.sqrt(ux * ux + uy * uy + uz * uz)
            q = math.sqrt(vx * vx + vy * vy + vz * vz)
            if p == 0.0 or q == 0.0:
                continue
            ux /= p
            uy /= p
            uz /= p
            vx /= q
            vy /= q
            vz /= q
            cosine = ux * vx + uy * vy + uz * vz
            if cosine > 1.0:
                cosine = 1.0
            elif cosine < -1.0:
                cosine = -1.0
            theta = math.acos(cosine)
            if theta < a_low:
                aim = angle_aim_low[i]
            elif theta > a_high:
                aim = angle_aim_high[i]
            else:
                continue
            moved = True
            # The step along the gradient of the angle: the least movement, to first order,
            # that changes it by what is wanted. Projecting on the angle and not on the 1-3
            # distance matters near a straight line, where that distance stops responding.
            sine = math.sqrt(max(0.0, 1.0 - cosine * cosine))
            if sine < _COLLINEAR_SINE:
                # Collinear: the plane to bend in is undefined, so cross with whichever axis
                # the line is least along. Deterministic, like everything else here.
                ax = abs(ux)
                ay = abs(uy)
                az = abs(uz)
                if ax <= ay and ax <= az:
                    hx, hy, hz = 1.0, 0.0, 0.0
                elif ay <= az:
                    hx, hy, hz = 0.0, 1.0, 0.0
                else:
                    hx, hy, hz = 0.0, 0.0, 1.0
                px = uy * hz - uz * hy
                py = uz * hx - ux * hz
                pz = ux * hy - uy * hx
                norm = math.sqrt(px * px + py * py + pz * pz)
                px /= norm
                py /= norm
                pz /= norm
                gpx = px / p
                gpy = py / p
                gpz = pz / p
                # Opposed when folded back on itself, aligned when straight: the wrong sign
                # would translate the vertex and change no angle.
                sign = 1.0 if cosine < 0.0 else -1.0
                gnx = sign * px / q
                gny = sign * py / q
                gnz = sign * pz / q
            else:
                gpx = (cosine * ux - vx) / (sine * p)
                gpy = (cosine * uy - vy) / (sine * p)
                gpz = (cosine * uz - vz) / (sine * p)
                gnx = (cosine * vx - ux) / (sine * q)
                gny = (cosine * vy - uy) / (sine * q)
                gnz = (cosine * vz - uz) / (sine * q)
            gmx = -(gpx + gnx)
            gmy = -(gpy + gny)
            gmz = -(gpz + gnz)
            denominator = (
                gpx * gpx
                + gpy * gpy
                + gpz * gpz
                + gmx * gmx
                + gmy * gmy
                + gmz * gmz
                + gnx * gnx
                + gny * gny
                + gnz * gnz
            )
            if denominator == 0.0:
                continue
            step = (aim - theta) / denominator
            x[i - 1, 0] += step * gpx
            x[i - 1, 1] += step * gpy
            x[i - 1, 2] += step * gpz
            x[i, 0] += step * gmx
            x[i, 1] += step * gmy
            x[i, 2] += step * gmz
            x[i + 1, 0] += step * gnx
            x[i + 1, 1] += step * gny
            x[i + 1, 2] += step * gnz

        # --- twist of the chain about a bonded pair ----------------------------------------
        for i in range(1, n - 2):
            if twist_reach[i] >= math.pi:
                continue
            # The dihedral over alpha carbons i - 1 to i + 2 and its gradient at each of the
            # four, in the form that has no singularity at 0 or 180 degrees: Blondel & Karplus
            # (1996) J. Comput. Chem. 17, 1132, equations 26 and 27, with their F, G, H, A and B.
            fx = x[i - 1, 0] - x[i, 0]
            fy = x[i - 1, 1] - x[i, 1]
            fz = x[i - 1, 2] - x[i, 2]
            gx = x[i, 0] - x[i + 1, 0]
            gy = x[i, 1] - x[i + 1, 1]
            gz = x[i, 2] - x[i + 1, 2]
            hx = x[i + 2, 0] - x[i + 1, 0]
            hy = x[i + 2, 1] - x[i + 1, 1]
            hz = x[i + 2, 2] - x[i + 1, 2]
            ax = fy * gz - fz * gy
            ay = fz * gx - fx * gz
            az = fx * gy - fy * gx
            bx = hy * gz - hz * gy
            by = hz * gx - hx * gz
            bz = hx * gy - hy * gx
            aa = ax * ax + ay * ay + az * az
            bb = bx * bx + by * by + bz * bz
            gg = math.sqrt(gx * gx + gy * gy + gz * gz)
            if aa < _NO_PLANE or bb < _NO_PLANE or gg == 0.0:
                continue
            sine = (
                (by * az - bz * ay) * gx + (bz * ax - bx * az) * gy + (bx * ay - by * ax) * gz
            ) / gg
            twist = math.atan2(sine, ax * bx + ay * by + az * bz)
            off = twist - twist_centre[i]
            off -= 2.0 * math.pi * math.floor(off / (2.0 * math.pi) + 0.5)
            if abs(off) <= twist_reach[i]:
                continue
            moved = True
            turn = (twist_aim[i] if off > 0.0 else -twist_aim[i]) - off
            # A twist can be half a turn out, far beyond where one step along the gradient
            # holds, so it is turned a little a sweep and the spacings and angles keep up.
            turn = min(_MAX_TURN, max(-_MAX_TURN, turn))
            fg = (fx * gx + fy * gy + fz * gz) / (aa * gg)
            hg = (hx * gx + hy * gy + hz * gz) / (bb * gg)
            g1x = -gg / aa * ax
            g1y = -gg / aa * ay
            g1z = -gg / aa * az
            g4x = gg / bb * bx
            g4y = gg / bb * by
            g4z = gg / bb * bz
            sx = fg * ax - hg * bx
            sy = fg * ay - hg * by
            sz = fg * az - hg * bz
            g2x = sx - g1x
            g2y = sy - g1y
            g2z = sz - g1z
            g3x = -sx - g4x
            g3y = -sy - g4y
            g3z = -sz - g4z
            denominator = (
                g1x * g1x
                + g1y * g1y
                + g1z * g1z
                + g2x * g2x
                + g2y * g2y
                + g2z * g2z
                + g3x * g3x
                + g3y * g3y
                + g3z * g3z
                + g4x * g4x
                + g4y * g4y
                + g4z * g4z
            )
            step = turn / denominator
            x[i - 1, 0] += step * g1x
            x[i - 1, 1] += step * g1y
            x[i - 1, 2] += step * g1z
            x[i, 0] += step * g2x
            x[i, 1] += step * g2y
            x[i, 2] += step * g2z
            x[i + 1, 0] += step * g3x
            x[i + 1, 1] += step * g3y
            x[i + 1, 2] += step * g3z
            x[i + 2, 0] += step * g4x
            x[i + 2, 1] += step * g4y
            x[i + 2, 2] += step * g4z

        # --- alpha carbons that are not bonded and are too close ---------------------------
        for k in range(n_pairs):
            i = pairs[k, 0]
            j = pairs[k, 1]
            dx = x[j, 0] - x[i, 0]
            dy = x[j, 1] - x[i, 1]
            dz = x[j, 2] - x[i, 2]
            length = math.sqrt(dx * dx + dy * dy + dz * dz)
            if length >= contact:
                continue
            moved = True
            if length > 0.0:
                scale = 0.5 * (length - contact_aim) / length
            else:
                dx = 1.0
                dy = 0.0
                dz = 0.0
                scale = -0.5 * contact_aim
            x[i, 0] += scale * dx
            x[i, 1] += scale * dy
            x[i, 2] += scale * dz
            x[j, 0] -= scale * dx
            x[j, 1] -= scale * dy
            x[j, 2] -= scale * dz

        if not moved:
            return sweep
    return -1
