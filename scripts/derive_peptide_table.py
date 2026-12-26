#!/usr/bin/env python
"""Re-derive DODO's backbone placement tables and Ramachandran penalty from structures.

Everything measured that :mod:`dodo.construct.ca_backbone` and
:mod:`dodo.construct.backbone_refine` carry as constants comes out of this script:

* the peptide-plane lookup tables (``_C_BY_BIN`` / ``_N_BY_BIN``, the 2D ``_C_BY_BIN_2D`` /
  ``_N_BY_BIN_2D`` and the two marginals), which turn backbone placement into a lookup: given
  four or five alpha carbons, the peptide unit between the middle two has one degree of freedom,
  and the table predicts it;
* the confidence of each table cell (``_AZIMUTH_CONFIDENCE_BY_BIN`` and friends): how sharply
  the units that share a cell agree on that degree of freedom;
* the Ramachandran penalty (``_RAMA_PENALTY``) the refinement scores phi and psi with.

It is committed so that those numbers are reproducible rather than a one-off nobody can check.
``tests/unit/test_backbone_table.py`` runs :func:`derive` and :func:`verify` when the folded
dataset is present.

Data
----
Two sources, because a CA trace can be either kind of chain and the two do not agree:

* **Disordered**: the all-atom IDR simulation frames committed under
  ``tests/data/backbone/frames`` -- 100 frames, each of a different protein. The EVEN-indexed
  half (in sorted order) is used; the odd half is held out and is what the accuracy tests
  measure on.
* **Folded**: AlphaFold folded domains with pLDDT over 70, one PDB file per domain. This set is
  NOT in the repository; point ``--folded`` (or ``$DODO_FOLDED_DOMAINS``) at a directory of
  such files. :data:`FOLDED_TRAIN` of them are used, chosen by ranking the file names on
  ``sha256(FOLDED_SEED + ":" + name)`` -- a fixed pseudo-random order that depends on nothing
  but the names -- and only residues with pLDDT of at least :data:`FOLDED_MIN_PLDDT`. The next
  :data:`FOLDED_TRAIN` in that order are a disjoint sample to check stability against
  (``--stability``) and the :data:`FOLDED_HELD_OUT` after those are never trained on.

The tables were first derived from the disordered frames alone, and built helices out of real
proteins badly: the table cell that holds 72% of real helix units had been averaged from 27
disordered units pointing every way round the axis. MEASURED on 6kn7 reduced to alpha carbons,
3,825 helix units: DSSP kept the helix on 41% of its residues with those tables and on 94% with
these.

Pooling
-------
Each source is given the SAME TOTAL WEIGHT: a disordered unit counts for as many folded units
as it takes to make the two sums equal (about 63 here). Pooling every unit at weight one lets
the folded sample, sixty times larger, decide everything, and costs held-out disordered frames
6-10% in placement error; balanced, neither pays. MEASURED (refined backbone; helix and strand
residues DSSP still calls helix and strand; mean N / C / O error in Angstroms):

==========================  ==============  ===================  =====================
weights                     6kn7 H / E      6kn7 N / C / O       held-out frames
==========================  ==============  ===================  =====================
disordered only             39.5% / 70.0%   0.173 0.233 0.746    0.1415 0.1802 0.5130
folded only                 92.4% / 77.0%   0.123 0.160 0.495    0.1515 0.1961 0.5649
every unit weight 1         92.0% / 80.1%   0.123 0.161 0.496    0.1506 0.1952 0.5619
balanced                    91.6% / 73.2%   0.132 0.176 0.542    0.1432 0.1830 0.5212
balanced + placement prior  94.5% / 84.7%   0.118 0.157 0.471    0.1411 0.1773 0.5024
==========================  ==============  ===================  =====================

The last row is what ships: the same balanced tables, with the refinement told how confident
each placement is (see ``_AZIMUTH_CONFIDENCE_BY_BIN_2D`` in ``ca_backbone``).

Method (must match the placement in ``ca_backbone._backbone_atoms`` term for term)
----------------------------------------------------------------------------------
For a peptide unit ``i`` between residues ``i`` and ``i+1``:

* the frame is anchored at ``CA[i]``: x along ``CA[i+1]-CA[i]``, z along ``cross(reference,
  along)``, y = ``cross(z, x)``;
* the true carbonyl ``C(i)`` and amide ``N(i+1)`` are projected into that frame; their weighted
  per-bin means are the table.

Three predictors, by a unit's position in the chain, each with its own ``reference``:

* **interior** units (both flanking CAs plus a fourth ahead) use ``reference = CA[i]-CA[i-1]``
  (the incoming virtual bond) and are binned by the pseudo-dihedral ``CA[i-1..i+2]`` ->
  ``_C_BY_BIN``; with a fifth alpha carbon they are also binned by ``CA[i..i+3]`` ->
  ``_C_BY_BIN_2D``, and a 2D cell no unit populated is filled from the 1D row;
* the **trailing table** is the same incoming-reference projection, over every interior unit,
  binned by the angle between the two virtual bonds that meet at the unit's first residue,
  ``CA[i-1]-CA[i]-CA[i+1]``, in 10-degree bins from 80 -> ``_C_TRAILING_BY_ANGLE`` (used for
  the last unit, which has no fourth CA to make a pseudo-dihedral with). It replaced one mean
  pooled over every unit, which knew next to nothing: MEASURED on held-out units, mean
  distance of that mean from the true C, 0.50 A (disordered) and 0.54 (folded); by this
  angle, 0.28 and 0.19, against 0.23 and 0.17 for the pseudo-dihedral table an interior unit
  gets. (The pseudo-dihedral of the four alpha carbons BEFORE the unit, the other thing a
  last unit has, gives 0.44 and 0.32.);
* the **forward marginal** is for the first unit, which has no ``CA[i-1]``. It is measured in
  the forward-looking frame over every unit that has a ``CA[i+2]`` -> ``_C_FORWARD_MARGINAL``.

Only trans peptides inside a continuous run of residues count: consecutive residue numbers, N,
CA and C all present, and alpha carbons between 3.30 A (the builder's own cis threshold) and
4.20 A apart.

A cell's **confidence** is the mean resultant length of its units' azimuths -- the angle of the
local C about the x axis -- which is 1 when they all point one way and 0 when they point every
way, multiplied by ``n / (n + CONFIDENCE_PSEUDOCOUNT)`` for a cell of ``n`` units so that a
handful of units agreeing by chance is not believed.

The **Ramachandran penalty** is, for phi and psi of every residue with a trans peptide on both
sides: a weighted histogram in 30-degree bins, smoothed with a 3x3 box that wraps round at
+/-180, divided by its largest cell, and then ``-log10`` of that, capped at 3.0. (Base ten. The
table this replaces was made the same way from the disordered frames and its comment did not
say which logarithm; the natural one is 2.3 times steeper, which the refinement's weights were
not tuned for.) It is made once over every residue (``_RAMA_PENALTY``) and once over glycine
alone (``_RAMA_PENALTY_GLY``) and over proline alone (``_RAMA_PENALTY_PRO``).

Glycine and proline are the residues with a map of their own (``derive_rama`` makes a map for any
class; the numbers are beside ``_RAMA_PENALTY_GLY`` and ``_RAMA_PENALTY_PRO`` in
``backbone_refine``). An everything-else map adds nothing measurable on real traces, and on traces
that were not laid down as real backbones it widens the N-CA-C spread. Nor is a map shipped for the
residue before a proline, unless it's a proline too (see "The Pro-Pro map" below): it makes real
traces a little more accurate and all-atom models built on generated ones worse.

The proline map
---------------
``_RAMA_PENALTY_PRO`` was added after the other constants, when the folded-domain set was no
longer at hand. Its folded half is instead the first :data:`FOLDED_TRAIN` whole models, in the
same pseudo-random order, of the AlphaFold human proteome (UP000005640_9606_HUMAN, model_v1),
with the same pLDDT cut: 303 disordered and 61,183 folded prolines. Pointing ``--folded`` at that
directory with ``--emit`` prints the shipped map. MEASURED, how well that source stands in for the
domains: the general map it gives is within 0.03 of the shipped one in every cell, and the glycine
map within 0.11.

Its recipe differs in two ways, both because the ring holds a proline's phi so tightly (99% of
them between -90 and -30):

* **no smoothing along phi**, only along psi. The 3x3 box spans 90 degrees of phi, and leaked the
  populated bins into their neighbours: phi between -30 and 0, where 0.009% of prolines are, cost
  0.47;
* **a cap of 5.0**, not 3.0, so that a phi the ring can't close on outbids a strained N-CA-C.

Each was decided on all-atom energies, not on phi; the numbers are beside ``_RAMA_PENALTY_PRO``.

The Pro-Pro map
---------------
``_RAMA_PENALTY_PRO_PRO`` is for a proline followed by another, from the same source: 52 disordered
and 3,800 folded. :func:`derive_rama_pro_pro` makes it: no smoothing along either angle, because the
psi the next ring forbids (-90 to -60) lies right beside the helical one it allows; capped at 3.0;
and then nowhere below the proline map, so that a psi the next ring dislikes never costs as much as
a phi this one can't close on.

.. note::

   The forward marginal is measured with ``reference = CA[i+1]-CA[i+2]`` -- the sign
   ``_backbone_atoms`` places the first unit with. An earlier placement used the opposite sign
   and mis-placed the first peptide unit of every region -- ~1.06 A C error against the 0.31 A
   the marginal delivers. Keep the two in step: this derivation and the unit-0 ``reference`` in
   ``ca_backbone`` must use the same sign, guarded by ``tests/unit/test_backbone_table.py``.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import sys
from pathlib import Path
from typing import IO

import numpy as np

BIN_WIDTH_DEGREES = 20
N_BINS = 360 // BIN_WIDTH_DEGREES
RAMA_BIN_WIDTH_DEGREES = 30
RAMA_BINS = 360 // RAMA_BIN_WIDTH_DEGREES
RAMA_CAP = 3.0
#: The proline map's cap. Higher than the others' because a proline's ring rules a phi out where
#: an ordinary residue only avoids it (see "The proline map" above).
PROLINE_RAMA_CAP = 5.0
#: How far a re-derived proline map may be from the shipped one, in the map's own (log10) units,
#: with both clipped at RAMA_CAP: rarer cells hold a handful of prolines and vary by up to 0.6
#: between samples. Wider than for the other maps because the shipped one came from whole
#: AlphaFold models, not the folded-domain set; the glycine maps of the two sources differ by up
#: to 0.16 in a cell, so that is what a change of source is worth.
PROLINE_MAP_TOLERANCE = 0.2

#: Alpha-carbon separations a trans peptide of the training data may have, in Angstroms.
TRANS_CA_CA = (3.30, 4.20)

#: Seed the folded sample is ranked with, and how many domains each part of it takes.
FOLDED_SEED = "dodo-peptide-table-1"
FOLDED_TRAIN = 4000
FOLDED_HELD_OUT = 500
FOLDED_MIN_PLDDT = 70.0

#: Residue classes a Ramachandran penalty can be derived for separately (``derive_rama``).
#: Glycine's and proline's are shipped; the general one is here so the comparison that left it
#: out can be re-run.
CLASS_GENERAL = 1
CLASS_GLY = 2
CLASS_PRO = 3

#: The trailing table's bins of the alpha-carbon angle: below 90, six of 10 degrees, 150 and up.
#: Then the free torsions at a segment end: bin width of their penalty tables, the alpha-carbon
#: angles tried as the boundary between a helical turn and anything else, and the lever arm, in
#: Angstroms, each torsion moves its atom on -- N of the first residue about CA->C, C of the
#: last about CA->N (both 111 degrees off the axis), O of the last about C->CA (120.8).
TRAILING_ANGLE_START = 80
TRAILING_ANGLE_WIDTH = 10
TRAILING_BINS = 8
END_BIN_WIDTH_DEGREES = 20
END_BINS = 360 // END_BIN_WIDTH_DEGREES
END_TURN_ANGLES = tuple(range(85, 116))
END_LEVERS = {
    "first_psi": 1.458 * float(np.sin(np.radians(111.0))),
    "last_phi": 1.525 * float(np.sin(np.radians(111.0))),
    "last_psi": 1.231 * float(np.sin(np.radians(120.8))),
}
#: Which torsion and which side's alpha-carbon angle each end table is made from.
END_TABLES = {
    "first_psi": ("psi", "angle_ahead"),
    "last_phi": ("phi", "angle_behind"),
    "last_psi": ("psi", "angle_behind"),
}

#: Units added to a cell's count before its resultant length is believed.
CONFIDENCE_PSEUDOCOUNT = 10.0

#: Where the folded domains are looked for when neither ``--folded`` nor the variable is given.
FOLDED_ENVIRONMENT_VARIABLE = "DODO_FOLDED_DOMAINS"
DEFAULT_FOLDED_DIR = Path.home() / "Desktop" / "data" / "structures" / "human_af2_fds_plddt_over_70"

_BACKBONE_ATOMS = ("N", "CA", "C")
Units = dict[str, np.ndarray]


def _open(path: Path) -> IO[str]:
    """Open a PDB file, transparently decompressing a ``.gz``."""
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def read_backbone(path: Path) -> dict[str, list[dict[str, np.ndarray]]]:
    """Return, per chain, the residues (in file order) that carry all of N, CA and C.

    Only backbone atoms are read; a stripped N/CA/C(/O) frame is all this needs. Kept for the
    accuracy tests, which walk a frame residue by residue; the derivation itself reads through
    :func:`read_chains`, which also keeps residue numbers, names and B-factors.
    """
    per_residue: dict[tuple[str, int], dict[str, np.ndarray]] = {}
    order: dict[str, list[int]] = {}
    with _open(path) as handle:
        for line in handle:
            if not line.startswith("ATOM"):
                continue
            name = line[12:16].strip()
            if name not in _BACKBONE_ATOMS:
                continue
            chain = line[21]
            resseq = int(line[22:26])
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            per_residue.setdefault((chain, resseq), {})[name] = xyz
            seqs = order.setdefault(chain, [])
            if not seqs or seqs[-1] != resseq:
                seqs.append(resseq)
    chains: dict[str, list[dict[str, np.ndarray]]] = {}
    for chain, seqs in order.items():
        residues = [per_residue[(chain, s)] for s in seqs]
        chains[chain] = [r for r in residues if all(a in r for a in _BACKBONE_ATOMS)]
    return chains


def read_chains(path: Path) -> list[dict[str, np.ndarray]]:
    """Return every chain of a PDB file as arrays, one row per residue in file order.

    ``seq`` (residue number), ``name`` (residue name), ``b`` (B-factor, which is pLDDT in an
    AlphaFold model) and the ``N``, ``CA`` and ``C`` coordinates, NaN where an atom is absent.
    The first alternate location of an atom is the one kept.
    """
    rows: dict[tuple[str, str], tuple[str, float, dict[str, tuple[float, float, float]]]] = {}
    order: list[tuple[str, str]] = []
    with _open(path) as handle:
        for line in handle:
            if not line.startswith("ATOM"):
                continue
            name = line[12:16].strip()
            if name not in _BACKBONE_ATOMS or line[16] not in (" ", "A"):
                continue
            key = (line[21], line[22:27])
            if key not in rows:
                rows[key] = (line[17:20], float(line[60:66] or 0.0), {})
                order.append(key)
            rows[key][2].setdefault(
                name, (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            )
    by_chain: dict[str, list[tuple[str, str]]] = {}
    for key in order:
        by_chain.setdefault(key[0], []).append(key)
    chains = []
    for keys in by_chain.values():
        n = len(keys)
        chain: dict[str, np.ndarray] = {atom: np.full((n, 3), np.nan) for atom in _BACKBONE_ATOMS}
        chain["seq"] = np.array([int(key[1][:4]) for key in keys], dtype=np.int64)
        chain["name"] = np.array([rows[key][0] for key in keys])
        chain["b"] = np.array([rows[key][1] for key in keys])
        for row, key in enumerate(keys):
            for atom, xyz in rows[key][2].items():
                chain[atom][row] = xyz
        chains.append(chain)
    return chains


def _local(
    apex: np.ndarray, reference: np.ndarray, along: np.ndarray, point: np.ndarray
) -> np.ndarray:
    """Project each ``point`` into the peptide-unit frame anchored at its ``apex``.

    Mirrors ``ca_backbone._frames_rows``: x along ``along``, z along ``cross(reference, along)``,
    y = ``cross(z, x)``. Rows are units.
    """
    x = along / np.linalg.norm(along, axis=1, keepdims=True)
    normal = np.cross(reference, along)
    z = normal / np.linalg.norm(normal, axis=1, keepdims=True)
    y = np.cross(z, x)
    offset = point - apex
    return np.stack(
        [(offset * x).sum(axis=1), (offset * y).sum(axis=1), (offset * z).sum(axis=1)], axis=1
    )


def _pseudo_dihedral(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> np.ndarray:
    """Signed CA pseudo-dihedral in degrees, by row; mirrors ``ca_backbone._dihedral_rows``."""
    b0, b1, b2 = p1 - p0, p2 - p1, p3 - p2
    axis = b1 / np.linalg.norm(b1, axis=1, keepdims=True)
    v = b0 - (b0 * axis).sum(axis=1, keepdims=True) * axis
    w = b2 - (b2 * axis).sum(axis=1, keepdims=True) * axis
    degrees: np.ndarray = np.degrees(
        np.arctan2((np.cross(axis, v) * w).sum(axis=1), (v * w).sum(axis=1))
    )
    return degrees


def _dihedral(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> np.ndarray:
    """IUPAC dihedral in degrees, by row: 180 is trans. What phi and psi are measured with."""
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    axis = b1 / np.linalg.norm(b1, axis=1, keepdims=True)
    v = b0 - (b0 * axis).sum(axis=1, keepdims=True) * axis
    w = b2 - (b2 * axis).sum(axis=1, keepdims=True) * axis
    degrees: np.ndarray = np.degrees(
        np.arctan2((np.cross(axis, v) * w).sum(axis=1), (v * w).sum(axis=1))
    )
    return degrees


def _angle(a: np.ndarray, apex: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Angle a-apex-b in degrees, by row."""
    first, second = a - apex, b - apex
    cosine = (first * second).sum(axis=1) / (
        np.linalg.norm(first, axis=1) * np.linalg.norm(second, axis=1)
    )
    degrees: np.ndarray = np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))
    return degrees


def _bins(tau: np.ndarray) -> np.ndarray:
    return np.minimum(((tau + 180.0) // BIN_WIDTH_DEGREES).astype(np.int64), N_BINS - 1)


def units_of_chain(chain: dict[str, np.ndarray], min_plddt: float | None = None) -> Units:
    """Return every usable peptide unit, and every phi/psi pair, of one chain.

    Per unit with an alpha carbon ahead of it (``CA[i+2]``): ``forward_c`` / ``forward_n``, the
    local C and N in the forward frame. Where it also has one behind: ``local_c`` / ``local_n``
    in the incoming frame, ``bin_i`` and ``bin_angle`` (the trailing table's bin of the angle
    CA[i-1]-CA[i]-CA[i+1]); where it has a fifth as well, ``bin_j``. The bins are -1 where they
    do not apply and the incoming-frame rows are then NaN. Per
    residue with a trans peptide on both sides: ``phi``, ``psi``, its ``residue_class``, whether
    the next residue is a proline (``before_proline``), and
    the alpha-carbon angle at the next residue (``angle_ahead``, CA[i]-CA[i+1]-CA[i+2]) and at
    the previous one (``angle_behind``, CA[i-2]-CA[i-1]-CA[i]), NaN where the chain does not
    reach that far.
    """
    n_xyz, ca, c_xyz = chain["N"], chain["CA"], chain["C"]
    n = ca.shape[0]
    usable = (
        np.isfinite(n_xyz).all(axis=1)
        & np.isfinite(ca).all(axis=1)
        & np.isfinite(c_xyz).all(axis=1)
    )
    if min_plddt is not None:
        usable &= chain["b"] >= min_plddt
    # link[i]: residues i and i+1 are joined by a trans peptide of a continuous, usable run.
    link = np.zeros(n, dtype=bool)
    if n > 1:
        spacing = np.linalg.norm(ca[1:] - ca[:-1], axis=1)
        link[:-1] = (
            usable[:-1]
            & usable[1:]
            & (np.diff(chain["seq"]) == 1)
            & (spacing >= TRANS_CA_CA[0])
            & (spacing <= TRANS_CA_CA[1])
        )
    units = np.arange(max(n - 2, 0))
    units = units[link[units] & link[units + 1]]
    along = ca[units + 1] - ca[units]
    forward = ca[units + 1] - ca[units + 2]
    out: Units = {
        "forward_c": _local(ca[units], forward, along, c_xyz[units]),
        "forward_n": _local(ca[units], forward, along, n_xyz[units + 1]),
        "local_c": np.full((units.size, 3), np.nan),
        "local_n": np.full((units.size, 3), np.nan),
        "bin_i": np.full(units.size, -1, dtype=np.int64),
        "bin_j": np.full(units.size, -1, dtype=np.int64),
        "bin_angle": np.full(units.size, -1, dtype=np.int64),
    }
    has_back = np.zeros(units.size, dtype=bool)
    has_back[units >= 1] = link[units[units >= 1] - 1]
    rows = np.flatnonzero(has_back)
    inner = units[rows]
    back = ca[inner] - ca[inner - 1]
    out["local_c"][rows] = _local(ca[inner], back, along[rows], c_xyz[inner])
    out["local_n"][rows] = _local(ca[inner], back, along[rows], n_xyz[inner + 1])
    out["bin_i"][rows] = _bins(
        _pseudo_dihedral(ca[inner - 1], ca[inner], ca[inner + 1], ca[inner + 2])
    )
    out["bin_angle"][rows] = np.clip(
        (_angle(ca[inner - 1], ca[inner], ca[inner + 1]) - TRAILING_ANGLE_START)
        // TRAILING_ANGLE_WIDTH,
        0,
        TRAILING_BINS - 1,
    ).astype(np.int64)
    has_fifth = np.zeros(rows.size, dtype=bool)
    in_range = inner + 3 < n
    has_fifth[in_range] = link[inner[in_range] + 2]
    rows5 = rows[has_fifth]
    five = units[rows5]
    out["bin_j"][rows5] = _bins(
        _pseudo_dihedral(ca[five], ca[five + 1], ca[five + 2], ca[five + 3])
    )

    residues = np.arange(1, max(n - 1, 1))
    residues = residues[link[residues - 1] & link[residues]] if n > 2 else residues[:0]
    out["phi"] = _dihedral(c_xyz[residues - 1], n_xyz[residues], ca[residues], c_xyz[residues])
    out["psi"] = _dihedral(n_xyz[residues], ca[residues], c_xyz[residues], n_xyz[residues + 1])
    names = chain["name"][residues]
    out["residue_class"] = np.where(
        names == "GLY", CLASS_GLY, np.where(names == "PRO", CLASS_PRO, CLASS_GENERAL)
    ).astype(np.int64)
    out["before_proline"] = chain["name"][residues + 1] == "PRO"
    out["angle_ahead"] = np.full(residues.size, np.nan)
    out["angle_behind"] = np.full(residues.size, np.nan)
    ahead = np.flatnonzero(residues + 2 < n)
    ahead = ahead[link[residues[ahead] + 1]]
    at = residues[ahead]
    out["angle_ahead"][ahead] = _angle(ca[at], ca[at + 1], ca[at + 2])
    behind = np.flatnonzero(residues >= 2)
    behind = behind[link[residues[behind] - 2]]
    at = residues[behind]
    out["angle_behind"][behind] = _angle(ca[at - 2], ca[at - 1], ca[at])
    return out


def collect(paths: list[Path], min_plddt: float | None = None) -> Units:
    """Return the units and phi/psi pairs of every chain of every file, concatenated."""
    parts = [units_of_chain(chain, min_plddt) for path in paths for chain in read_chains(path)]
    return {key: np.concatenate([part[key] for part in parts]) for key in parts[0]}


def ranked(names: list[str], seed: str = FOLDED_SEED) -> list[str]:
    """Return ``names`` in a fixed pseudo-random order that depends only on them and the seed."""
    return sorted(names, key=lambda name: hashlib.sha256(f"{seed}:{name}".encode()).hexdigest())


def folded_samples(folded: Path) -> tuple[list[Path], list[Path], list[Path]]:
    """Return the training sample, the disjoint stability sample and the held-out sample."""
    names = ranked(sorted(name for name in os.listdir(folded) if name.endswith(".pdb")))
    needed = 2 * FOLDED_TRAIN + FOLDED_HELD_OUT
    if len(names) < needed:
        raise SystemExit(f"{folded} holds {len(names)} .pdb files; {needed} are needed.")
    paths = [folded / name for name in names[:needed]]
    return (
        paths[:FOLDED_TRAIN],
        paths[FOLDED_TRAIN : 2 * FOLDED_TRAIN],
        paths[2 * FOLDED_TRAIN :],
    )


def training_frames(frames: Path) -> list[Path]:
    """Return the disordered frames the tables are derived from: the even-indexed half."""
    paths = sorted([*frames.glob("*.pdb"), *frames.glob("*.pdb.gz")])
    return paths[0::2]


def held_out_frames(frames: Path) -> list[Path]:
    """Return the disordered frames nothing is derived from: the odd-indexed half."""
    paths = sorted([*frames.glob("*.pdb"), *frames.glob("*.pdb.gz")])
    return paths[1::2]


def _weighted(
    sources: list[tuple[Units, float]], key: str, cells: tuple[str, ...], shape: tuple[int, ...]
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Accumulate a per-cell weighted vector sum, resultant, weight and raw count over sources.

    ``cells`` names the bin arrays that index a unit's cell (none for a marginal); a unit takes
    part where every one of them, and ``bin_i`` for an incoming-frame ``key``, is not -1.
    """
    total = np.zeros((*shape, 3))
    resultant = np.zeros(shape, dtype=complex)
    weight = np.zeros(shape)
    count = np.zeros(shape)
    for units, each in sources:
        mask = np.ones(units["bin_i"].shape[0], dtype=bool)
        if key.startswith("local"):
            mask &= units["bin_i"] >= 0
        for name in cells:
            mask &= units[name] >= 0
        index = tuple(units[name][mask] for name in cells) or (
            np.zeros(int(mask.sum()), dtype=int),
        )
        values = units[key][mask]
        np.add.at(total, index, each * values)
        np.add.at(resultant, index, each * np.exp(1j * np.arctan2(values[:, 2], values[:, 1])))
        np.add.at(weight, index, each)
        np.add.at(count, index, 1.0)
    return total, resultant, weight, count


def _mean_and_confidence(
    sources: list[tuple[Units, float]], key: str, cells: tuple[str, ...], shape: tuple[int, ...]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    total, resultant, weight, count = _weighted(sources, key, cells, shape)
    safe = np.maximum(weight, 1e-300)
    mean = total / safe[..., None]
    confidence = np.abs(resultant) / safe * count / (count + CONFIDENCE_PSEUDOCOUNT)
    return mean, np.where(weight > 0.0, confidence, 0.0), count


def derive_rama(
    sources: list[tuple[Units, float]],
    residue_class: int | None = None,
    *,
    before_proline: bool = False,
    smooth_phi: bool = True,
    smooth_psi: bool = True,
    cap: float = RAMA_CAP,
) -> np.ndarray:
    """Return the ``(12, 12)`` Ramachandran penalty, indexed ``[phi bin][psi bin]``.

    Parameters
    ----------
    sources : list of (Units, float)
        Each source's units and the weight of one of them.
    residue_class : int or None
        Count only residues of this class; ``None`` counts every residue.
    before_proline : bool
        Count only residues with a proline bonded after them.
    smooth_phi : bool
        Smooth along phi as well as psi. Turn it off for a class whose phi is narrower than the
        three 30-degree bins the box spans.
    smooth_psi : bool
        Smooth along psi. Turn it off where a forbidden psi sits right beside a populated one.
    cap : float
        Largest penalty, in ``-log10`` units.

    Returns
    -------
    numpy.ndarray
        ``(12, 12)`` penalties, zero in the most populated cell.
    """
    histogram = np.zeros((RAMA_BINS, RAMA_BINS))
    for units, each in sources:
        phi, psi = units["phi"], units["psi"]
        if residue_class is not None:
            chosen = units["residue_class"] == residue_class
            if before_proline:
                chosen = chosen & units["before_proline"]
            phi, psi = phi[chosen], psi[chosen]
        i = np.clip(((phi + 180.0) // RAMA_BIN_WIDTH_DEGREES).astype(int), 0, RAMA_BINS - 1)
        j = np.clip(((psi + 180.0) // RAMA_BIN_WIDTH_DEGREES).astype(int), 0, RAMA_BINS - 1)
        np.add.at(histogram, (i, j), each)
    phi_shifts = (-1, 0, 1) if smooth_phi else (0,)
    psi_shifts = (-1, 0, 1) if smooth_psi else (0,)
    smoothed = np.zeros_like(histogram)
    for a in phi_shifts:
        for b in psi_shifts:
            smoothed += np.roll(np.roll(histogram, a, axis=0), b, axis=1)
    smoothed /= len(psi_shifts) * len(phi_shifts)
    relative = np.maximum(smoothed / smoothed.max(), 1e-12)
    penalty: np.ndarray = np.minimum(cap, -np.log10(relative))
    return penalty


def derive_rama_pro_pro(sources: list[tuple[Units, float]], proline_map: np.ndarray) -> np.ndarray:
    """Return the ``(12, 12)`` penalty for a proline that is followed by another.

    Parameters
    ----------
    sources : list of (Units, float)
        Each source's units and the weight of one of them.
    proline_map : numpy.ndarray
        The penalty over every proline, which this one is never below.

    Returns
    -------
    numpy.ndarray
        ``(12, 12)`` penalties, indexed ``[phi bin][psi bin]``.
    """
    own = derive_rama(sources, CLASS_PRO, before_proline=True, smooth_phi=False, smooth_psi=False)
    floored: np.ndarray = np.maximum(own, proline_map)
    return floored


def _end_histograms(sources: list[tuple[Units, float]], name: str, turn: float) -> np.ndarray:
    """Return the weighted histogram of one end torsion, ``(3, END_BINS)``.

    Row 0: residues whose alpha-carbon angle on the given side is under ``turn`` degrees; row
    1: the rest of those that have one; row 2: every residue, angle or none. Smoothed with a
    3-bin box that wraps round at +/-180.
    """
    torsion_key, angle_key = END_TABLES[name]
    histogram = np.zeros((3, END_BINS))
    for units, each in sources:
        torsion, angle = units[torsion_key], units[angle_key]
        column = np.clip(((torsion + 180.0) // END_BIN_WIDTH_DEGREES).astype(int), 0, END_BINS - 1)
        known = np.isfinite(angle)
        row = np.where(angle[known] < turn, 0, 1)
        np.add.at(histogram, (row, column[known]), each)
        np.add.at(histogram[2], column, each)
    smoothed: np.ndarray = sum(np.roll(histogram, shift, axis=1) for shift in (-1, 0, 1)) / 3.0
    return smoothed


def _end_error(sources: list[tuple[Units, float]], name: str, turn: float) -> float:
    """Mean distance, in A, an end atom is misplaced by the table's first choice at ``turn``.

    Each source counts the same, whatever its size. The first choice is the centre of the
    fullest bin of the residue's row; the distance is the chord its torsion error subtends.
    """
    torsion_key, angle_key = END_TABLES[name]
    histogram = _end_histograms(sources, name, turn)
    choice = -180.0 + END_BIN_WIDTH_DEGREES * (np.argmax(histogram, axis=1) + 0.5)
    total = 0.0
    for units, _ in sources:
        known = np.isfinite(units[angle_key])
        row = np.where(units[angle_key][known] < turn, 0, 1)
        off = np.radians(units[torsion_key][known] - choice[row])
        total += float(np.mean(2.0 * END_LEVERS[name] * np.abs(np.sin(off / 2.0))))
    return total / len(sources)


def derive_ends(sources: list[tuple[Units, float]]) -> dict[str, object]:
    """Return the turn angle and the three ``(3, END_BINS)`` penalty tables for segment ends.

    The turn angle is the whole number of degrees, among :data:`END_TURN_ANGLES`, at which the
    three first choices together misplace their atoms least. Each table row is ``-log10`` of
    its smoothed histogram over its own largest bin, capped at :data:`RAMA_CAP` -- the
    Ramachandran recipe in one dimension.
    """
    errors = [
        sum(_end_error(sources, name, turn) for name in END_TABLES) for turn in END_TURN_ANGLES
    ]
    turn = float(END_TURN_ANGLES[int(np.argmin(errors))])
    result: dict[str, object] = {"end_turn_angle": turn}
    for name in END_TABLES:
        histogram = _end_histograms(sources, name, turn)
        relative = np.maximum(histogram / histogram.max(axis=1, keepdims=True), 1e-12)
        result[name] = np.minimum(RAMA_CAP, -np.log10(relative))
        result[f"{name}_error"] = _end_error(sources, name, turn)
    return result


def balanced(disordered: Units, folded: Units) -> list[tuple[Units, float]]:
    """Weight the two sources so that each has the same total weight over interior units."""
    n_disordered = int(np.count_nonzero(disordered["bin_i"] >= 0))
    n_folded = int(np.count_nonzero(folded["bin_i"] >= 0))
    return [(disordered, n_folded / n_disordered), (folded, 1.0)]


def derive(frames: Path, folded: Path, *, sample: str = "train") -> dict[str, object]:
    """Derive every constant from the disordered frames and a folded sample.

    ``sample`` picks the folded sample: ``"train"``, the one the shipped constants come from, or
    ``"stability"``, the disjoint one of the same size.

    Returns the 1D ``c_by_bin`` / ``n_by_bin`` ``(N_BINS, 3)`` arrays, the 2D ``c_by_bin_2d`` /
    ``n_by_bin_2d`` ``(N_BINS, N_BINS, 3)`` arrays, the trailing and forward marginals, the
    matching ``confidence_*`` arrays, the ``rama`` penalty, and the raw unit counts behind them.
    """
    train, stability, _ = folded_samples(folded)
    disordered = collect(training_frames(frames))
    domains = collect(train if sample == "train" else stability, FOLDED_MIN_PLDDT)
    sources = balanced(disordered, domains)
    rama_pro = derive_rama(sources, CLASS_PRO, smooth_phi=False, cap=PROLINE_RAMA_CAP)

    c_1d, confidence_1d, counts_1d = _mean_and_confidence(sources, "local_c", ("bin_i",), (N_BINS,))
    n_1d, _, _ = _mean_and_confidence(sources, "local_n", ("bin_i",), (N_BINS,))
    shape_2d = (N_BINS, N_BINS)
    c_2d, confidence_2d, counts_2d = _mean_and_confidence(
        sources, "local_c", ("bin_i", "bin_j"), shape_2d
    )
    n_2d, _, _ = _mean_and_confidence(sources, "local_n", ("bin_i", "bin_j"), shape_2d)
    # A 2D cell no unit populated is placed from the 1D row for tau_i, and is as sure as it.
    empty = counts_2d == 0
    c_2d = np.where(empty[..., None], c_1d[:, None, :], c_2d)
    n_2d = np.where(empty[..., None], n_1d[:, None, :], n_2d)
    confidence_2d = np.where(empty, confidence_1d[:, None], confidence_2d)
    by_angle = (("bin_angle",), (TRAILING_BINS,))
    trailing_c, confidence_trailing, counts_trailing = _mean_and_confidence(
        sources, "local_c", *by_angle
    )
    trailing_n, _, _ = _mean_and_confidence(sources, "local_n", *by_angle)
    forward_c, confidence_forward, _ = _mean_and_confidence(sources, "forward_c", (), (1,))
    forward_n, _, _ = _mean_and_confidence(sources, "forward_n", (), (1,))
    return {
        "c_by_bin": c_1d,
        "n_by_bin": n_1d,
        "counts": counts_1d.astype(np.int64),
        "c_by_bin_2d": c_2d,
        "n_by_bin_2d": n_2d,
        "counts_2d": counts_2d.astype(np.int64),
        "trailing_c": trailing_c,
        "trailing_n": trailing_n,
        "counts_trailing": counts_trailing.astype(np.int64),
        "forward_c": forward_c[0],
        "forward_n": forward_n[0],
        "confidence": confidence_1d,
        "confidence_2d": confidence_2d,
        "confidence_trailing": confidence_trailing,
        "confidence_forward": float(confidence_forward[0]),
        "rama": derive_rama(sources),
        "rama_gly": derive_rama(sources, CLASS_GLY),
        "rama_pro": rama_pro,
        "rama_pro_pro": derive_rama_pro_pro(sources, rama_pro),
        **derive_ends(sources),
        "n_phi_psi_by_class": {
            name: (
                int(np.count_nonzero(disordered["residue_class"] == code)),
                int(np.count_nonzero(domains["residue_class"] == code)),
            )
            for name, code in (("general", CLASS_GENERAL), ("gly", CLASS_GLY), ("pro", CLASS_PRO))
        },
        "n_disordered": int(np.count_nonzero(disordered["bin_i"] >= 0)),
        "n_folded": int(np.count_nonzero(domains["bin_i"] >= 0)),
        "n_disordered_2d": int(np.count_nonzero(disordered["bin_j"] >= 0)),
        "n_folded_2d": int(np.count_nonzero(domains["bin_j"] >= 0)),
        "n_phi_psi_disordered": int(disordered["phi"].shape[0]),
        "n_phi_psi_folded": int(domains["phi"].shape[0]),
    }


def _fmt_triple(row: np.ndarray) -> str:
    return "(" + ", ".join(f"{v:+.4f}" for v in row) + ")"


def _fmt_rows(name: str, table: np.ndarray, counts: np.ndarray) -> list[str]:
    lines = [f"{name} = ("]
    lines += [
        f"    {_fmt_triple(row)},  # n={int(n)}" for row, n in zip(table, counts, strict=True)
    ]
    lines.append(")")
    return lines


def _fmt_2d_table(name: str, table: np.ndarray, counts: np.ndarray) -> list[str]:
    """Format a ``(N_BINS, N_BINS, 3)`` table as a nested tuple, 3 triples per line.

    One outer entry per ``tau_i`` bin. The ``# n=`` comment sums that row's populated units.
    """
    lines = [f"{name} = ("]
    for a in range(N_BINS):
        lo = -180 + a * BIN_WIDTH_DEGREES
        lines.append(
            f"    (  # tau_i bin {a} [{lo:+d}, {lo + BIN_WIDTH_DEGREES:+d}) deg, "
            f"n={int(counts[a].sum())}"
        )
        triples = [_fmt_triple(table[a, b]) for b in range(N_BINS)]
        for start in range(0, N_BINS, 3):
            lines.append("        " + ", ".join(triples[start : start + 3]) + ",")
        lines.append("    ),")
    lines.append(")")
    return lines


def _fmt_grid(name: str, grid: np.ndarray, decimals: int, per_line: int) -> list[str]:
    lines = [f"{name} = ("]
    for row in grid:
        cells = [f"{value + 0.0:.{decimals}f}" for value in row]  # + 0.0: no "-0.00"
        if len(cells) <= per_line:
            lines.append("    (" + ", ".join(cells) + "),")
        else:
            lines.append("    (")
            for start in range(0, len(cells), per_line):
                lines.append("        " + ", ".join(cells[start : start + per_line]) + ",")
            lines.append("    ),")
    lines.append(")")
    return lines


def emit(result: dict[str, object]) -> str:
    """Format the derived constants as the literals ``ca_backbone`` / ``backbone_refine`` hold."""
    r: dict = result  # type: ignore[type-arg]
    lines = [
        f"# disordered: {r['n_disordered']} interior units ({r['n_disordered_2d']} with a fifth "
        f"CA), {r['n_phi_psi_disordered']} phi/psi pairs",
        f"# folded: {r['n_folded']} interior units ({r['n_folded_2d']} with a fifth CA), "
        f"{r['n_phi_psi_folded']} phi/psi pairs",
    ]
    lines += _fmt_rows("_C_BY_BIN", r["c_by_bin"], r["counts"])
    lines += _fmt_rows("_N_BY_BIN", r["n_by_bin"], r["counts"])
    lines += _fmt_rows("_C_TRAILING_BY_ANGLE", r["trailing_c"], r["counts_trailing"])
    lines += _fmt_rows("_N_TRAILING_BY_ANGLE", r["trailing_n"], r["counts_trailing"])
    lines.append(f"_C_FORWARD_MARGINAL = {_fmt_triple(r['forward_c'])}")
    lines.append(f"_N_FORWARD_MARGINAL = {_fmt_triple(r['forward_n'])}")
    lines += _fmt_2d_table("_C_BY_BIN_2D", r["c_by_bin_2d"], r["counts_2d"])
    lines += _fmt_2d_table("_N_BY_BIN_2D", r["n_by_bin_2d"], r["counts_2d"])
    confidence = ", ".join(f"{value:.3f}" for value in r["confidence"])
    lines.append(f"_AZIMUTH_CONFIDENCE_BY_BIN = ({confidence})")
    lines += _fmt_grid("_AZIMUTH_CONFIDENCE_BY_BIN_2D", r["confidence_2d"], 3, 9)
    trailing = ", ".join(f"{value:.3f}" for value in r["confidence_trailing"])
    lines.append(f"_AZIMUTH_CONFIDENCE_TRAILING = ({trailing})")
    lines.append(f"_AZIMUTH_CONFIDENCE_FORWARD = {r['confidence_forward']:.3f}")
    lines += _fmt_grid("_RAMA_PENALTY", r["rama"], 2, 12)
    for name in ("general", "gly", "pro"):
        disordered, folded = r["n_phi_psi_by_class"][name]
        lines.append(f"# {name}: {disordered} disordered and {folded} folded phi/psi pairs")
    lines += _fmt_grid("_RAMA_PENALTY_GLY", r["rama_gly"], 2, 12)
    lines += _fmt_grid("_RAMA_PENALTY_PRO", r["rama_pro"], 2, 12)
    lines += _fmt_grid("_RAMA_PENALTY_PRO_PRO", r["rama_pro_pro"], 2, 12)
    lines.append(f"_END_TURN_ANGLE = {r['end_turn_angle']:.1f}")
    for name in END_TABLES:
        lines.append(f"# {name}: first choice misplaces its atom by {r[f'{name}_error']:.3f} A")
        lines += _fmt_grid(f"_{name.upper()}_PENALTY", r[name], 2, 9)
    return "\n".join(lines)


def verify(result: dict[str, object], tolerance: float = 1e-3) -> list[str]:
    """Compare a derived result to the shipped constants; return a list of mismatches.

    ``tolerance`` is for the tables, in Angstroms. Confidences are committed to three decimals
    and the Ramachandran penalty to two, and are held to half a unit in the last place more.
    """
    from dodo.construct import backbone_refine as br
    from dodo.construct import ca_backbone as cb

    problems: list[str] = []

    def check(name: str, got: object, want: object, within: float) -> None:
        deviation = float(np.max(np.abs(np.asarray(got) - np.asarray(want))))
        if deviation > within:
            problems.append(f"{name}: max|deviation| {deviation:.5f} > tolerance {within}")

    check("_C_BY_BIN", result["c_by_bin"], cb._C_TABLE, tolerance)
    check("_N_BY_BIN", result["n_by_bin"], cb._N_TABLE, tolerance)
    check("_C_TRAILING_BY_ANGLE", result["trailing_c"], cb._C_TRAILING_BY_ANGLE, tolerance)
    check("_N_TRAILING_BY_ANGLE", result["trailing_n"], cb._N_TRAILING_BY_ANGLE, tolerance)
    check("_C_FORWARD_MARGINAL", result["forward_c"], cb._C_FORWARD_MARGINAL, tolerance)
    check("_N_FORWARD_MARGINAL", result["forward_n"], cb._N_FORWARD_MARGINAL, tolerance)
    check("_C_BY_BIN_2D", result["c_by_bin_2d"], cb._C_TABLE_2D, tolerance)
    check("_N_BY_BIN_2D", result["n_by_bin_2d"], cb._N_TABLE_2D, tolerance)
    check("_AZIMUTH_CONFIDENCE_BY_BIN", result["confidence"], cb._AZIMUTH_CONFIDENCE, 1e-3)
    check("_AZIMUTH_CONFIDENCE_BY_BIN_2D", result["confidence_2d"], cb._AZIMUTH_CONFIDENCE_2D, 1e-3)
    check(
        "_AZIMUTH_CONFIDENCE_TRAILING",
        result["confidence_trailing"],
        cb._AZIMUTH_CONFIDENCE_TRAILING,
        1e-3,
    )
    check(
        "_AZIMUTH_CONFIDENCE_FORWARD",
        result["confidence_forward"],
        cb._AZIMUTH_CONFIDENCE_FORWARD,
        1e-3,
    )
    check("_RAMA_PENALTY", result["rama"], br._RAMA_TABLE, 1e-2)
    check("_RAMA_PENALTY_GLY", result["rama_gly"], br._RAMA_TABLES[br.RESIDUE_CLASS_GLY], 1e-2)
    check(
        "_RAMA_PENALTY_PRO",
        np.minimum(np.asarray(result["rama_pro"]), RAMA_CAP),
        np.minimum(br._RAMA_TABLES[br.RESIDUE_CLASS_PRO], RAMA_CAP),
        PROLINE_MAP_TOLERANCE,
    )
    check(
        "_RAMA_PENALTY_PRO_PRO",
        np.minimum(np.asarray(result["rama_pro_pro"]), RAMA_CAP),
        np.minimum(np.asarray(br._RAMA_PENALTY_PRO_PRO), RAMA_CAP),
        PROLINE_MAP_TOLERANCE,
    )
    check("_END_TURN_ANGLE", result["end_turn_angle"], cb._END_TURN_ANGLE, 1e-9)
    for name in END_TABLES:
        check(
            f"_{name.upper()}_PENALTY", result[name], getattr(cb, f"_{name.upper()}_PENALTY"), 1e-2
        )
    return problems


def folded_directory(given: Path | None = None) -> Path | None:
    """Return the directory of folded domains to use, or ``None`` if there is none to be found."""
    candidates = [given] if given is not None else []
    variable = os.environ.get(FOLDED_ENVIRONMENT_VARIABLE)
    if variable:
        candidates.append(Path(variable))
    candidates.append(DEFAULT_FOLDED_DIR)
    for candidate in candidates:
        if candidate is not None and candidate.is_dir():
            return candidate
    return None


def stability(frames: Path, folded: Path) -> str:
    """Describe how much the tables change between the two disjoint folded samples."""
    first, second = derive(frames, folded), derive(frames, folded, sample="stability")
    counts = np.asarray(first["counts_2d"])
    populated = (counts >= 30) & (np.asarray(second["counts_2d"]) >= 30)
    share = counts[populated] / counts[populated].sum()
    lines = []
    for label, key in (("C", "c_by_bin_2d"), ("N", "n_by_bin_2d")):
        change = np.linalg.norm(np.asarray(first[key]) - np.asarray(second[key]), axis=-1)[
            populated
        ]
        lines.append(
            f"2D {label} table, {int(populated.sum())} cells with 30 or more units in both "
            f"samples: unit-weighted change {float((change * share).sum()):.4f} A, "
            f"largest {float(change.max()):.4f} A"
        )
    rama = np.abs(np.asarray(first["rama"]) - np.asarray(second["rama"]))
    lines.append(f"Ramachandran penalty: largest change {float(rama.max()):.3f}")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    """Derive the constants; optionally emit literals, verify them or report stability."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("frames", type=Path, help="Directory of the disordered PDB frames.")
    parser.add_argument(
        "--folded",
        type=Path,
        default=None,
        help=f"Directory of folded-domain PDB files (default: ${FOLDED_ENVIRONMENT_VARIABLE}, "
        f"then {DEFAULT_FOLDED_DIR}).",
    )
    parser.add_argument("--emit", action="store_true", help="Print the constants as literals.")
    parser.add_argument(
        "--verify", action="store_true", help="Compare the result to the shipped constants."
    )
    parser.add_argument(
        "--stability",
        action="store_true",
        help="Report the change between the two disjoint folded samples.",
    )
    parser.add_argument("--tolerance", type=float, default=1e-3, help="Verify tolerance, in A.")
    args = parser.parse_args(argv)

    folded = folded_directory(args.folded)
    if folded is None:
        parser.error("no directory of folded domains found; pass --folded")
    result = derive(args.frames, folded)
    print(
        f"derived from {result['n_disordered']} disordered and {result['n_folded']} folded "
        f"interior peptide units",
        file=sys.stderr,
    )
    if args.emit:
        print(emit(result))
    if args.stability:
        print(stability(args.frames, folded), file=sys.stderr)
    if args.verify:
        problems = verify(result, args.tolerance)
        if problems:
            print("VERIFY FAILED:", file=sys.stderr)
            for problem in problems:
                print(f"  {problem}", file=sys.stderr)
            return 1
        print("VERIFY OK: the derived constants match the shipped ones", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
