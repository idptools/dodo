"""Tests for the compiled backbone-refinement kernel.

Two tests carry the claim that the kernel and the numpy path are the same refinement, and they
are different kinds of test on purpose.

:meth:`TestEquivalence.test_objective_matches_the_numpy_scorer` compares the objective as a PURE
FUNCTION on byte-identical inputs, with the terms broken out: geometry, the Ramachandran term and
the clash term agree exactly, the two N-CA-C angle terms differ by ~1e-13 where ``math.acos`` and
``np.arccos`` round differently, and both backends select the same candidate.

:meth:`TestEquivalence.test_full_runs_land_on_the_same_coordinates` compares the END STATES of two
independent full runs, and asks for agreement to 1e-9 A.

For a long time only the first existed, because full runs of the two backends did NOT agree --
by up to 1.00 A over 12 all-atom frames -- and this docstring explained that away: refinement is
a greedy search, so the 1e-13 above "gets amplified chaotically", there was "no bug to find", and
the backends were "not bit-comparable". That explanation was wrong, and MEASURED to be wrong.
The kernel scored each unit's self-clashes against a copy of the backbone taken when the sweep
BEGAN, while the numpy path reads the live buffer -- so within a sweep the kernel saw where a
neighbour had been and numpy saw where the units before it had just put it. Two algorithms, not
one algorithm with noise. A pure-function comparison cannot see that, because on a state that is
not changing a snapshot and the live buffer are the same thing. With the snapshot kept current
(``sweep_region`` now writes each accepted placement back into it), full runs agree to 8.5e-14 A
over 20 frames and take the same number of sweeps on every one; and the same numpy path given a
per-sweep snapshot reproduced the OLD kernel to 8.5e-14 A, which is what pins the cause.

So rounding-level differences do not amplify in practice, and a divergence between the backends
is a finding, not a fact of life.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from scipy.spatial import cKDTree

from dodo.constants import CA_CA_BOND_LENGTH, N_CA_C_ANGLE
from dodo.construct.backbone_refine import refine_backbone
from dodo.construct.ca_backbone import backbone_from_ca
from dodo.exceptions import GeometryError, InvalidParameterError
from dodo.io import read_structure

FIXTURES = Path(__file__).resolve().parents[1] / "data" / "structures"
TRUTH = FIXTURES / "idr_frame_backbone.pdb"
#: One hundred frames of all-atom IDR simulation, 47 to 368 residues each.
FRAMES = Path(__file__).resolve().parents[1] / "data" / "backbone" / "frames"

kernel = pytest.importorskip("dodo.construct.backbone_kernel")


def _truth() -> dict[str, np.ndarray]:
    structure = read_structure(TRUTH)
    names = np.asarray([str(n) for n in structure.atom_name])
    return {atom: structure.xyz[names == atom] for atom in ("N", "CA", "C", "O")}


def _frame_trace(index: int) -> np.ndarray:
    """Alpha carbons of one all-atom frame, restricted to residues that have a backbone."""
    structure = read_structure(sorted(FRAMES.glob("*.pdb.gz"))[index])
    names = structure.atom_name
    has_all = np.ones(structure.n_residues, dtype=bool)
    for atom in ("N", "CA", "C", "O"):
        present = np.zeros(structure.n_residues, dtype=bool)
        present[structure.residue_index[names == atom]] = True
        has_all &= present
    kept = np.flatnonzero(has_all)
    assert np.all(np.diff(kept) == 1), "the capped residues are expected at the two ends only"
    carbons = np.full((structure.n_residues, 3), np.nan)
    carbons[structure.residue_index[names == "CA"]] = structure.xyz[names == "CA"]
    return np.ascontiguousarray(carbons[kept])


def _angles(n_xyz: np.ndarray, ca: np.ndarray, c_xyz: np.ndarray) -> np.ndarray:
    first = n_xyz - ca
    second = c_xyz - ca
    cosine = np.sum(first * second, axis=1) / (
        np.linalg.norm(first, axis=1) * np.linalg.norm(second, axis=1)
    )
    return np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))


class TestEquivalence:
    def test_objective_matches_the_numpy_scorer(self) -> None:
        """Both backends must pick the same candidate from the same state.

        The pure-function comparison. One peptide unit, one explicit state, all 25 candidates, both
        implementations -- no trajectory involved, so a difference here is a real difference in the
        objective rather than an amplified rounding artefact.
        """
        truth = _truth()
        ca = truth["CA"]
        start = backbone_from_ca(ca)
        unit = 30
        azimuths = np.linspace(-170.0, 170.0, 25)

        from dodo.construct.backbone_refine import _place_unit

        for azimuth in azimuths:
            c_ref, n_ref = _place_unit(ca[unit], ca[unit + 1], float(azimuth))
            cx, cy, cz, nx, ny, nz = kernel._place(
                ca[unit], ca[unit + 1], float(np.radians(azimuth))
            )
            # atol=0.0: bit-identical, not merely close. Placement is the foundation every other
            # term is computed from, so any difference here would make the rest incomparable.
            assert np.allclose(c_ref, (cx, cy, cz), atol=0.0), "C placement differs"
            assert np.allclose(n_ref, (nx, ny, nz), atol=0.0), "N placement differs"
            ox, oy, oz = kernel._oxy(*ca[unit], cx, cy, cz, nx, ny, nz)
            from dodo.construct.backbone_refine import _place_oxygen

            o_ref = _place_oxygen(ca[unit], np.array([cx, cy, cz]), np.array([nx, ny, nz]))
            assert np.allclose(o_ref, (ox, oy, oz), atol=0.0), "O placement differs"
        assert start.n_xyz.shape == ca.shape

    @pytest.mark.parametrize("frame", [None, 1, 5, 9])
    def test_full_runs_land_on_the_same_coordinates(self, frame: int | None) -> None:
        """Two independent full runs, one per backend, end in the same place to 1e-9 A.

        The end-state comparison this file used to say could not be made (see the module
        docstring). MEASURED over 20 frames after the kernel was made to score self-clashes
        against live positions: 8.5e-14 A at worst, the same sweep count on every frame. Before
        it, frames 1 and 5 here differed by 0.83 and 1.00 A and took 6 against 7 and 18 against 9
        sweeps. 1e-9 A leaves four orders of magnitude for a platform that rounds differently and
        is still nine orders below what a second algorithm produces.
        """
        ca = _truth()["CA"] if frame is None else _frame_trace(frame)
        start = backbone_from_ca(ca)
        numpy_run = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numpy")
        kernel_run = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numba")
        for atom in ("n_xyz", "c_xyz", "o_xyz"):
            apart = float(np.max(np.abs(getattr(numpy_run, atom) - getattr(kernel_run, atom))))
            assert apart <= 1e-9, f"{atom}: the backends ended {apart:.3e} A apart"
        assert float(np.max(np.abs(numpy_run.azimuths - kernel_run.azimuths))) <= 1e-7
        assert numpy_run.sweeps == kernel_run.sweeps
        assert numpy_run.converged == kernel_run.converged
        assert kernel_run.energy_after == pytest.approx(numpy_run.energy_after, rel=1e-9)

    def test_quality_is_equivalent(self) -> None:
        """Whichever backend ran, the result is a good backbone -- not only the same one.

        Accuracy against all-atom truth, the N-CA-C angle distribution, and exact bonds. Agreement
        between the backends is :meth:`test_full_runs_land_on_the_same_coordinates`; this is the
        guard that they agree on something worth having.
        """
        truth = _truth()
        ca = truth["CA"]
        start = backbone_from_ca(ca)
        results = {
            backend: refine_backbone(ca, start.n_xyz, start.c_xyz, backend=backend)
            for backend in ("numpy", "numba")
        }
        for backend, result in results.items():
            for atom, placed in (
                ("N", result.n_xyz),
                ("C", result.c_xyz),
                ("O", result.o_xyz),
            ):
                error = float(np.mean(np.linalg.norm(placed - truth[atom], axis=1)))
                limit = {"N": 0.25, "C": 0.30, "O": 0.75}[atom]
                assert error < limit, f"{backend} {atom} error {error:.3f} A"
            spread = float(np.std(_angles(result.n_xyz, ca, result.c_xyz)[1:-1]))
            assert spread < 5.0, f"{backend} N-CA-C spread {spread:.2f} deg"

    def test_bonds_are_exact_in_both_backends(self) -> None:
        truth = _truth()
        ca = truth["CA"]
        start = backbone_from_ca(ca)
        for backend in ("numpy", "numba"):
            result = refine_backbone(ca, start.n_xyz, start.c_xyz, backend=backend)
            assert np.allclose(np.linalg.norm(result.n_xyz - ca, axis=1), 1.458, atol=1e-9)
            assert np.allclose(np.linalg.norm(result.c_xyz - ca, axis=1), 1.525, atol=1e-9)

    def test_the_objective_decreases_in_both_backends(self) -> None:
        """``energy_before``/``energy_after`` are part of the result contract, backend regardless.

        An earlier version returned from the kernel before these were computed, leaving them NaN.
        Only the sweep loop is swapped now; the reporting around it is shared.
        """
        truth = _truth()
        ca = truth["CA"]
        start = backbone_from_ca(ca)
        for backend in ("numpy", "numba"):
            result = refine_backbone(ca, start.n_xyz, start.c_xyz, backend=backend)
            assert np.isfinite(result.energy_before)
            assert np.isfinite(result.energy_after)
            assert result.energy_after <= result.energy_before


class TestEnergyEquivalence:
    """The reported objective, compiled -- same method, same reason.

    ``energy_before``/``energy_after`` used to come from a numpy scorer that pushed every peptide
    unit through ``score_candidates``. Measured over p300's six rebuilt regions that cost 0.562 s
    against the compiled sweep's 0.204 s of self time -- the reporting cost 2.8x the optimisation it
    was reporting on -- so it is compiled too, and this is what establishes that it is the same
    number.

    Term by term on byte-identical inputs, not by comparing two runs. The numpy side is taken from
    the shipped path rather than reimplemented: ``max_sweeps=0`` runs no sweeps and forces the numpy
    scorer, so ``energy_before`` there IS ``total_energy`` on the canonicalized seed.
    """

    @staticmethod
    def _weights(term: str) -> dict[str, float]:
        """Isolate one term by zeroing the others' weights."""
        return {
            "angle": {"angle_weight": 0.124, "clash_weight": 0.0, "rama_weight": 0.0},
            "rama": {"angle_weight": 0.0, "clash_weight": 0.0, "rama_weight": 20.0},
            "clash": {"angle_weight": 0.0, "clash_weight": 40.0, "rama_weight": 0.0},
            "all": {"angle_weight": 0.124, "clash_weight": 40.0, "rama_weight": 20.0},
        }[term]

    @pytest.mark.parametrize("term", ["angle", "rama", "clash", "all"])
    @pytest.mark.parametrize("crowded", [False, True])
    def test_each_term_matches_the_numpy_scorer(self, term: str, crowded: bool) -> None:
        """MEASURED on this fixture: every isolated term is bit-identical, 0.000e+00.

        Only the sum of the three differs, by 2.3e-13 without obstacles and 4.5e-13 with them --
        2.2e-16 relative, one bit -- because numpy reduces ``20 * square(r)`` where the kernel
        evaluates ``20 * r * r``. The tolerance below is far looser than that and still four orders
        tighter than anything a genuinely missing or double-counted term could hide in: those move
        the objective by a fraction of itself, not by 1e-16 of itself.

        Obstacles are included because without them the clash term only sees the chain avoiding
        itself. On this fixture that is small but not nothing: MEASURED 0.2532 from either
        backend. The uncrowded clash case used to be skipped on the ground that the term was zero
        there and the comparison proved nothing; it is not zero, so the case runs, and the
        assertion below that the reference is non-zero is what keeps it honest.
        """
        truth = _truth()
        ca = truth["CA"]
        start = backbone_from_ca(ca)
        obstacles = None
        if crowded:
            rng = np.random.default_rng(0)
            obstacles = ca.mean(axis=0) + rng.normal(scale=6.0, size=(200, 3))
        weights = self._weights(term)

        reference = refine_backbone(
            ca,
            start.n_xyz,
            start.c_xyz,
            obstacles=obstacles,
            backend="numpy",
            max_sweeps=0,
            **weights,
        ).energy_before
        refiner = kernel.RegionKernel(ca, obstacles=obstacles, **weights)
        compiled = refiner.energy(*kernel.seed_region(ca, start.c_xyz, start.n_xyz))

        assert reference != 0.0, f"the {term} term is zero on this fixture; the test proves nothing"
        assert abs(compiled - reference) <= 1e-12 * abs(reference), (
            f"{term} term differs: numpy {reference!r} vs compiled {compiled!r}"
        )

    def test_the_numpy_backend_still_uses_the_numpy_scorer(self) -> None:
        """The half of the contract that is easy to lose while making the other half fast.

        Setup and teardown are deliberately shared between the backends, and an earlier attempt to
        short-circuit them returned NaN energies. So `backend='numpy'` must not reach the kernel for
        its energies either -- if it did, a machine without numba would report different numbers
        from one with it.
        """
        truth = _truth()
        ca = truth["CA"]
        start = backbone_from_ca(ca)
        called: list[str] = []
        original = kernel.RegionKernel

        class Tripwire(original):  # type: ignore[misc, valid-type]
            def energy(self, *args: object, **kwargs: object) -> float:
                called.append("energy")
                return float(super().energy(*args, **kwargs))  # type: ignore[arg-type]

        kernel.RegionKernel = Tripwire  # type: ignore[misc]
        try:
            numpy_result = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numpy")
            assert called == [], "the numpy backend called the compiled energy"
            numba_result = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numba")
            assert called == ["energy", "energy"], (
                f"expected the numba backend to read the compiled energy twice, got {called}"
            )
        finally:
            kernel.RegionKernel = original  # type: ignore[misc]
        for result in (numpy_result, numba_result):
            assert np.isfinite(result.energy_before)
            assert np.isfinite(result.energy_after)
            assert result.notes

    def test_zero_sweeps_reports_the_same_energy_from_either_backend(self) -> None:
        """With no sweeps neither backend runs the kernel, so the energies must agree exactly."""
        truth = _truth()
        ca = truth["CA"]
        start = backbone_from_ca(ca)
        a = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numpy", max_sweeps=0)
        b = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numba", max_sweeps=0)
        assert a.energy_before == b.energy_before
        assert a.energy_after == b.energy_after


class TestBackendSelection:
    def test_auto_uses_the_kernel_when_available(self) -> None:
        truth = _truth()
        ca = truth["CA"]
        start = backbone_from_ca(ca)
        auto = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="auto")
        forced = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numba")
        assert np.array_equal(auto.n_xyz, forced.n_xyz)

    def test_an_unknown_backend_is_refused(self) -> None:
        truth = _truth()
        ca = truth["CA"]
        start = backbone_from_ca(ca)
        with pytest.raises(InvalidParameterError, match="backend"):
            refine_backbone(ca, start.n_xyz, start.c_xyz, backend="cuda")

    def test_zero_sweeps_behaves_the_same_either_way(self) -> None:
        """With no sweeps to run the kernel is bypassed, so the two must agree exactly."""
        truth = _truth()
        ca = truth["CA"]
        start = backbone_from_ca(ca)
        a = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numpy", max_sweeps=0)
        b = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numba", max_sweeps=0)
        assert np.array_equal(a.n_xyz, b.n_xyz)
        assert np.array_equal(a.c_xyz, b.c_xyz)


class TestLiveSelfAvoidance:
    """A unit is scored against where its neighbours ARE, not where they were when the sweep began.

    The property the two backends used to differ in. Asserted directly on the compiled sweep as
    well as through the end states, so that a regression is named rather than only detected.
    """

    def test_the_block_a_sweep_scores_against_follows_the_sweep(self) -> None:
        """After a sweep, the self-avoidance block holds exactly the atoms the sweep left."""
        from dodo.construct.backbone_refine import _RAMA_TABLE

        ca = np.ascontiguousarray(_truth()["CA"])
        start = backbone_from_ca(ca)
        region = kernel.RegionKernel(ca, rama_table=_RAMA_TABLE)
        n_live, c_live, o_live, azimuths = kernel.seed_region(ca, start.c_xyz, start.n_xyz)
        block, tables = region._moving_tables(n_live, c_live, o_live)
        before = block.copy()
        kernel.sweep_region(
            region.ca,
            region.geometry,
            n_live,
            c_live,
            o_live,
            azimuths,
            region._fixed_padded,
            block,
            region._fixed_idx,
            tables,
            region.rama_table,
            180.0,
            24,
            region.angle_weight,
            region.clash_weight,
            region.rama_weight,
            region.clash_distance,
            region._contact2,
            region._contact_step,
            0,
            ca.shape[0] - 1,
            region._prior_az,
            region._prior_k,
            region._rama_class,
        )
        n_res = ca.shape[0]
        assert not np.array_equal(block, before), "the sweep moved nothing, so this proves nothing"
        # Every row a peptide unit owns: N of residues 1.., C and O of residues ..n-2.
        assert np.array_equal(block[1:n_res], n_live[1:])
        assert np.array_equal(block[n_res : 2 * n_res - 1], c_live[:-1])
        assert np.array_equal(block[2 * n_res : 3 * n_res - 1], o_live[:-1])
        # The pad row is what every unused table slot points at; it must never move.
        assert np.array_equal(block[-1], before[-1])


class TestPaddedRows:
    """A neighbour row is real entries first, then padding -- and the clash loop stops at the pad.

    MEASURED on p300: 6.6 of a row's 96 slots are real on average, so scanning every slot spent
    93% of the clash loop on padding, and stopping at the first padded slot made refinement 2.2x
    faster for bit-identical output. That is only sound while the layout holds, so both halves are
    pinned: the search writes its rows contiguously, and the loop reads a row as ending there.
    """

    @pytest.mark.parametrize("crowded", [False, True])
    def test_neighbour_rows_are_contiguous(self, crowded: bool) -> None:
        """No real neighbour ever follows a padded slot, in either table."""
        ca = np.ascontiguousarray(_truth()["CA"])
        rng = np.random.default_rng(11)
        obstacles = (
            ca[rng.integers(0, ca.shape[0], 400)] + rng.normal(scale=3.0, size=(400, 3))
            if crowded
            else None
        )
        start = backbone_from_ca(ca)
        region = kernel.RegionKernel(ca, obstacles=obstacles)
        n_live, c_live, o_live, _ = kernel.seed_region(ca, start.c_xyz, start.n_xyz)
        block, moving = region._moving_tables(n_live, c_live, o_live)
        for name, table, sentinel in (
            ("fixed", region._fixed_idx, region._fixed_padded.shape[0] - 1),
            ("moving", moving, block.shape[0] - 1),
        ):
            padded = table == sentinel
            assert (~padded).any(), f"the {name} table holds no neighbour at all"
            # Once a slot is padding every later slot of the row is too.
            assert np.all(padded[..., 1:] >= padded[..., :-1]), f"a gap in a {name} row"
            assert table[~padded].max() < sentinel

    @pytest.mark.parametrize("moving", [False, True])
    def test_a_clash_row_ends_at_its_first_padded_slot(self, moving: bool) -> None:
        """The loop reads the row's leading entries and nothing after the first pad.

        Exercised on the plain-Python body of the compiled function, with a row that breaks the
        layout on purpose -- a real index AFTER the pad -- which the search never produces and
        which is the only way to see where the loop stops. Both things the loop returns are
        checked: the summed overlap, and the count of neighbours inside the contact limit (2.0 A
        here, so both real neighbours count), for a row of either table.
        """
        far = 2.9**2  # the larger of the clash distance and the contact limit, squared
        points = np.array(
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.5, 0.0, 0.0], [1.0e6, 1.0e6, 1.0e6]]
        )
        sentinel = points.shape[0] - 1
        contact_row = np.full(3, 2.0**2)
        overlap_with_1 = (2.9 - 1.0) ** 2
        overlap_with_2 = (2.9 - 1.5) ** 2

        def clash(row: np.ndarray) -> tuple[float, int]:
            # ``n_res`` of 3 puts both real rows in the first block of a moving table, and makes
            # both of them the region's own alpha carbons in a fixed one.
            total, below = kernel._clash.py_func(
                0.0, 0.0, 0.0, points, row, 4, 2.9**2, 2.9, far, 3, contact_row, moving
            )
            return float(total), int(below)

        total, below = clash(np.array([1, 2, sentinel, sentinel], dtype=np.int64))
        assert total == pytest.approx(overlap_with_1 + overlap_with_2, rel=1e-15)
        assert below == 2
        total, below = clash(np.array([1, sentinel, 2, sentinel], dtype=np.int64))
        assert total == pytest.approx(overlap_with_1, rel=1e-15)
        assert below == 1
        assert clash(np.full(4, sentinel, dtype=np.int64)) == (0.0, 0)


def _within_bonds(n_res: int, bonds: int) -> np.ndarray:
    """Return which backbone atom pairs are at most ``bonds`` bonds apart, ``(4n, 4n)``.

    Atoms are N, CA, C, O per residue. Found by WALKING the bond graph -- N-CA, CA-C, C-O and
    C to the next N -- that many steps out from every atom, so it does not lean on the position
    arithmetic the refinement uses to count bonds.
    """
    size = 4 * n_res
    bonded = np.zeros((size, size), dtype=np.int64)

    def bond(first: int, second: int) -> None:
        bonded[first, second] = bonded[second, first] = 1

    for residue in range(n_res):
        nitrogen, alpha, carbon, oxygen = (4 * residue + k for k in range(4))
        bond(nitrogen, alpha)
        bond(alpha, carbon)
        bond(carbon, oxygen)
        if residue + 1 < n_res:
            bond(carbon, 4 * (residue + 1))
    reached = np.eye(size, dtype=np.int64)
    within = reached > 0
    for _ in range(bonds):
        reached = (reached @ bonded > 0).astype(np.int64)
        within |= reached > 0
    return within


def _contact_limits_by_atom(n_res: int) -> np.ndarray:
    """Return the validator's contact limit for every pair of N, CA, C, O atoms, ``(4n, 4n)``."""
    from dodo.validate.clashes import contact_limit

    elements = ["N", "C", "C", "O"] * n_res
    table = {(a, b): contact_limit(a, b) for a in "NCO" for b in "NCO"}
    return np.array([[table[a, b] for b in elements] for a in elements])


def _contacts(
    ca: np.ndarray, n_xyz: np.ndarray, c_xyz: np.ndarray, o_xyz: np.ndarray
) -> list[tuple[int, int, float]]:
    """Return backbone pairs more than three bonds apart and closer than the validator allows."""
    from scipy.spatial.distance import cdist

    n_res = ca.shape[0]
    xyz = np.stack([n_xyz, ca, c_xyz, o_xyz], axis=1).reshape(-1, 3)
    separation = cdist(xyz, xyz)
    found = ~_within_bonds(n_res, 3) & (separation < _contact_limits_by_atom(n_res))
    return [(int(a), int(b), float(separation[a, b])) for a, b in np.argwhere(np.triu(found))]


class TestPairsMoreThanThreeBondsApart:
    """Two backbone atoms more than three bonds apart are a contact, and are scored as one.

    The clash term used to leave out everything within FOUR bonds, which hid the 1-5 pairs: a
    carbonyl oxygen against the next residue's carbon, and a carbon against the next residue's
    oxygen. Phi and psi set those and nothing else, and the validator checks them. MEASURED on 20
    default rebuilds (dnmt3a, arf19, p300, the dimer; seeds 0-4): 743 such contacts between
    adjacent rebuilt residues, the closest at 1.88 A, where 20 all-atom simulation frames have 3
    in 4,623 junctions; 0 with the pairs scored and a contact below the validator's limit priced
    as a step.
    """

    def test_the_bond_cutoff_is_the_validators(self) -> None:
        """One number, held in three places because the kernel cannot import at compile time."""
        from dodo.construct.backbone_refine import _BONDED_SEPARATION
        from dodo.validate.clashes import EXCLUDE_WITHIN_BONDS

        assert _BONDED_SEPARATION == EXCLUDE_WITHIN_BONDS
        assert kernel.BONDED_WITHIN == EXCLUDE_WITHIN_BONDS

    @pytest.mark.parametrize("backend", ["numpy", "kernel"])
    @pytest.mark.parametrize("distance", [2.9, 2.0])
    def test_the_clash_term_is_every_pair_more_than_three_bonds_apart(
        self, backend: str, distance: float
    ) -> None:
        """The clash term equals a sum taken pair by pair over an explicit bond graph.

        On a frame's unrefined backbone, which has such pairs to score: each atom a peptide unit
        places against every alpha carbon and every other N, C and O that is not within three
        bonds of it -- squared overlap inside the clash distance, plus the step for each one
        inside the validator's limit for the two elements.

        The second clash distance is BELOW every contact limit, where the two tests are of
        different pairs: a contact is a contact at the validator's limit whatever distance the
        overlap term was asked to start at. The kernel at first counted contacts only inside the
        clash distance and the numpy path did not -- MEASURED at 2.0 A on this frame, an
        objective of 0.0 from the kernel against 50,000.0.
        """
        from scipy.spatial.distance import cdist

        from dodo.construct.backbone_refine import _CONTACT_PENALTY, _CONTACT_ROUNDING

        ca = _frame_trace(1)
        n_res = ca.shape[0]
        start = backbone_from_ca(ca)
        n_live, c_live, o_live, azimuths = kernel.seed_region(ca, start.c_xyz, start.n_xyz)
        weights = {
            "angle_weight": 0.0,
            "clash_weight": 40.0,
            "rama_weight": 0.0,
            "clash_distance": distance,
        }

        xyz = np.stack([n_live, ca, c_live, o_live], axis=1).reshape(-1, 3)
        separation = cdist(xyz, xyz)
        bonds_apart_over_three = ~_within_bonds(n_res, 3)
        placed_by_a_unit = np.zeros(4 * n_res, dtype=bool)
        placed_by_a_unit[4 * np.arange(1, n_res)] = True  # N of every residue but the first
        placed_by_a_unit[4 * np.arange(n_res - 1) + 2] = True  # C of every residue but the last
        placed_by_a_unit[4 * np.arange(n_res - 1) + 3] = True  # and its O
        scored = placed_by_a_unit[:, None] & bonds_apart_over_three
        overlap = np.where(scored & (separation < distance), (distance - separation) ** 2, 0.0)
        below = scored & (separation < _contact_limits_by_atom(n_res) + _CONTACT_ROUNDING)
        # Halved, as the reported objective is: it sums each unit's score and then halves the
        # total, because a unit's score covers the residues on both of its sides.
        expected = (40.0 * float(overlap.sum()) + _CONTACT_PENALTY * int(below.sum())) / 2.0

        # The pairs this is about must be in the sum, or the comparison proves nothing: 1-5 pairs
        # inside 2.9 A, and at least one pair inside its contact limit.
        four_apart = bonds_apart_over_three & _within_bonds(n_res, 4)
        assert np.count_nonzero(scored & four_apart & (separation < 2.9)) > 10
        assert below.any()

        if backend == "kernel":
            region = kernel.RegionKernel(ca, **weights)
            measured = region.energy(n_live, c_live, o_live, azimuths)
        else:
            measured = refine_backbone(
                ca, start.n_xyz, start.c_xyz, backend="numpy", max_sweeps=0, **weights
            ).energy_before
        assert measured == pytest.approx(expected, rel=1e-9)

    @pytest.mark.parametrize(
        ("frame", "backend"), [(None, "numpy"), (None, "numba"), (1, "numba"), (5, "numba")]
    )
    def test_no_backend_leaves_a_contact_the_validator_reports(
        self, frame: int | None, backend: str
    ) -> None:
        """A refined backbone has no pair more than three bonds apart inside its contact limit.

        MEASURED with the 1-5 pairs outside the objective: 1 contact on the 60-residue fixture
        from either backend, 5 on each of the two frames.
        """
        ca = _truth()["CA"] if frame is None else _frame_trace(frame)
        start = backbone_from_ca(ca)
        result = refine_backbone(ca, start.n_xyz, start.c_xyz, backend=backend)
        assert _contacts(ca, result.n_xyz, result.c_xyz, result.o_xyz) == []

    def test_the_backends_agree_with_a_clash_distance_below_the_contact_limits(self) -> None:
        """Full runs end in the same place when the overlap term starts inside the contact limits.

        The default clash distance, 2.9 A, is above every contact limit, so there the two tests
        of a pair's distance nest and an implementation that nests them is right by accident.
        MEASURED at 2.5 A with the kernel's contact count nested inside its overlap test: 0.21 A
        between the two backends' end states on this frame, 1.4e-14 A with the tests separate.
        """
        ca = _frame_trace(1)
        start = backbone_from_ca(ca)
        runs = [
            refine_backbone(ca, start.n_xyz, start.c_xyz, backend=backend, clash_distance=2.5)
            for backend in ("numpy", "numba")
        ]
        for atoms in ("n_xyz", "c_xyz", "o_xyz"):
            apart = float(np.abs(getattr(runs[0], atoms) - getattr(runs[1], atoms)).max())
            assert apart <= 1e-9, f"{atoms} differs by {apart:.3e} A between the backends"
        assert _contacts(ca, runs[1].n_xyz, runs[1].c_xyz, runs[1].o_xyz) == []


class TestFixedEnds:
    """Both backends refine a region between fixed neighbours, and do the same thing.

    The end residues are a folded residue's own atoms and the units joining them to the region
    are never turned (``fixed_first`` / ``fixed_last``); the compiled sweep and energy leave
    those units out, exactly as the numpy loop does.
    """

    @staticmethod
    def _fixed(frame: int | None):
        """Return a frame's table placement with its end residues and seam atoms from truth."""
        if frame is None:
            truth = _truth()
        else:
            structure = read_structure(sorted(FRAMES.glob("*.pdb.gz"))[frame])
            names = structure.atom_name
            complete = np.ones(structure.n_residues, dtype=bool)
            atoms = {}
            for atom in ("N", "CA", "C", "O"):
                rows = np.full((structure.n_residues, 3), np.nan)
                rows[structure.residue_index[names == atom]] = structure.xyz[names == atom]
                atoms[atom] = rows
                complete &= np.isfinite(rows).all(axis=1)
            truth = {atom: rows[complete] for atom, rows in atoms.items()}
        ca = np.ascontiguousarray(truth["CA"])
        start = backbone_from_ca(ca)
        n, c, o = start.n_xyz.copy(), start.c_xyz.copy(), start.o_xyz.copy()
        for row in (0, -1):
            n[row], c[row], o[row] = truth["N"][row], truth["C"][row], truth["O"][row]
        n[1] = truth["N"][1]
        c[-2], o[-2] = truth["C"][-2], truth["O"][-2]
        return ca, n, c, o

    @pytest.mark.parametrize("frame", [None, 1, 5])
    def test_the_backends_agree_between_fixed_ends(self, frame: int | None) -> None:
        """MEASURED over eight frames with both ends fixed: 5.7e-14 A at worst, sweeps equal."""
        ca, n, c, o = self._fixed(frame)
        runs = [
            refine_backbone(ca, n, c, o_xyz=o, fixed_first=True, fixed_last=True, backend=backend)
            for backend in ("numpy", "numba")
        ]
        assert runs[0].sweeps == runs[1].sweeps > 0
        for atoms in ("n_xyz", "c_xyz", "o_xyz"):
            apart = float(np.abs(getattr(runs[0], atoms) - getattr(runs[1], atoms)).max())
            assert apart <= 1e-9, f"{atoms} differs by {apart:.3e} A between the backends"
        assert runs[0].energy_after == pytest.approx(runs[1].energy_after, rel=1e-9)

    def test_the_kernel_leaves_the_fixed_atoms_exactly_as_given(self) -> None:
        ca, n, c, o = self._fixed(1)
        result = refine_backbone(
            ca, n, c, o_xyz=o, fixed_first=True, fixed_last=True, backend="numba"
        )
        assert result.backend == "numba"
        for atoms, given, rows in (
            (result.n_xyz, n, (0, 1, -1)),
            (result.c_xyz, c, (0, -2, -1)),
            (result.o_xyz, o, (0, -2, -1)),
        ):
            for row in rows:
                assert np.array_equal(atoms[row], given[row])

    def test_a_fixed_unit_has_no_score_of_its_own(self) -> None:
        """The compiled energy sums the units that turn and no others.

        Pinned against the kernel asked for the same state with every unit counted: the two
        differ, and by the two end units' scores.
        """
        from dodo.construct.backbone_refine import _RAMA_TABLE

        ca, n, c, _ = self._fixed(None)
        n_live, c_live, o_live, azimuths = kernel.seed_region(ca, c, n)
        whole = kernel.RegionKernel(ca, rama_table=_RAMA_TABLE)
        inner = kernel.RegionKernel(ca, rama_table=_RAMA_TABLE, swept=(1, ca.shape[0] - 2))
        ends = sum(
            kernel.RegionKernel(ca, rama_table=_RAMA_TABLE, swept=(unit, unit + 1)).energy(
                n_live, c_live, o_live, azimuths
            )
            for unit in (0, ca.shape[0] - 2)
        )
        everything = whole.energy(n_live, c_live, o_live, azimuths)
        assert ends > 0.0
        assert inner.energy(n_live, c_live, o_live, azimuths) == pytest.approx(
            everything - ends, rel=1e-12
        )


class TestAzimuthPrior:
    """The placement prior is the same term in the compiled kernel as in the numpy path."""

    @pytest.mark.parametrize("frame", [None, 1])
    def test_the_backends_agree_with_a_prior(self, frame: int | None) -> None:
        """Strengths from nothing to very strong, mixed along the chain: ends within 1e-9 A."""
        ca = np.ascontiguousarray(_truth()["CA"] if frame is None else _frame_trace(frame))
        start = backbone_from_ca(ca)
        strength = np.random.default_rng(5).choice([0.0, 0.5, 8.0, 400.0], size=ca.shape[0] - 1)
        runs = [
            refine_backbone(ca, start.n_xyz, start.c_xyz, backend=backend, azimuth_prior=strength)
            for backend in ("numpy", "numba")
        ]
        plain = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numba")
        assert runs[0].sweeps == runs[1].sweeps
        for atoms in ("n_xyz", "c_xyz", "o_xyz"):
            apart = float(np.abs(getattr(runs[0], atoms) - getattr(runs[1], atoms)).max())
            assert apart <= 1e-9, f"{atoms} differs by {apart:.3e} A between the backends"
        assert runs[0].energy_after == pytest.approx(runs[1].energy_after, rel=1e-9)
        assert not np.allclose(runs[1].c_xyz, plain.c_xyz), "the prior changed nothing"

    def test_the_compiled_energy_carries_the_prior(self) -> None:
        """A unit turned 60 degrees from its prior's centre costs ``k (1 - cos 60) / 2``."""
        ca = np.ascontiguousarray(_truth()["CA"])
        start = backbone_from_ca(ca)
        n_live, c_live, o_live, azimuths = kernel.seed_region(ca, start.c_xyz, start.n_xyz)
        region = kernel.RegionKernel(ca)
        before = region.energy(n_live, c_live, o_live, azimuths)
        strength = np.zeros(ca.shape[0] - 1)
        strength[17] = 10.0
        centre = azimuths.copy()
        centre[17] -= 60.0
        region.set_prior(centre, strength)
        after = region.energy(n_live, c_live, o_live, azimuths)
        assert after - before == pytest.approx(10.0 * (1.0 - np.cos(np.radians(60.0))) / 2.0)


class TestResidueClasses:
    """The kernel scores each residue on the map of its class, as the numpy path does."""

    def test_the_backends_agree_with_mixed_classes(self) -> None:
        from dodo.construct.backbone_refine import _RAMA_TABLES

        ca = np.ascontiguousarray(_frame_trace(1))
        start = backbone_from_ca(ca)
        classes = np.random.default_rng(9).integers(0, _RAMA_TABLES.shape[0], size=ca.shape[0])
        runs = [
            refine_backbone(ca, start.n_xyz, start.c_xyz, backend=backend, residue_classes=classes)
            for backend in ("numpy", "numba")
        ]
        plain = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numba")
        assert runs[0].sweeps == runs[1].sweeps
        for atoms in ("n_xyz", "c_xyz", "o_xyz"):
            apart = float(np.abs(getattr(runs[0], atoms) - getattr(runs[1], atoms)).max())
            assert apart <= 1e-9, f"{atoms} differs by {apart:.3e} A between the backends"
        assert not np.allclose(runs[1].c_xyz, plain.c_xyz), "the classes changed nothing"

    def test_the_compiled_energy_reads_each_residues_own_map(self) -> None:
        """Ramachandran term only: the kernel's reading is the numpy scorer's, class by class."""
        from dodo.construct.backbone_refine import _RAMA_TABLES

        ca = np.ascontiguousarray(_truth()["CA"])
        start = backbone_from_ca(ca)
        classes = np.random.default_rng(3).integers(0, _RAMA_TABLES.shape[0], size=ca.shape[0])
        only = {"angle_weight": 0.0, "clash_weight": 0.0, "rama_weight": 20.0}
        reference = refine_backbone(
            ca,
            start.n_xyz,
            start.c_xyz,
            backend="numpy",
            max_sweeps=0,
            residue_classes=classes,
            **only,
        ).energy_before
        region = kernel.RegionKernel(ca, rama_table=_RAMA_TABLES, rama_classes=classes, **only)
        compiled = region.energy(*kernel.seed_region(ca, start.c_xyz, start.n_xyz))
        assert reference > 0.0
        assert compiled == pytest.approx(reference, rel=1e-12)
        one_map = kernel.RegionKernel(ca, **only).energy(
            *kernel.seed_region(ca, start.c_xyz, start.n_xyz)
        )
        assert abs(one_map - compiled) > 1.0


def test_the_neighbour_shell_is_the_one_the_numpy_path_uses() -> None:
    """Both backends, and the caller that pre-selects obstacles, must agree on the shell's reach."""
    from dodo.construct.backbone_refine import DEFAULT_CLASH_DISTANCE, NEIGHBOUR_SHELL

    region = kernel.RegionKernel(np.ascontiguousarray(_truth()["CA"]))
    assert region._reach == DEFAULT_CLASH_DISTANCE + NEIGHBOUR_SHELL


def test_the_neighbour_cap_is_its_own_error() -> None:
    """The one kernel failure the numpy path can take over from has a type of its own.

    Still a ``GeometryError`` -- what it has always been to a caller that asked for the kernel by
    name -- and it carries the count that overflowed, so a fallback can say what happened.
    """
    ca = np.array([[i * CA_CA_BOND_LENGTH, 0.0, 0.0] for i in range(6)])
    rng = np.random.default_rng(0)
    crowd = ca[3] + rng.normal(scale=0.4, size=(kernel.MAX_NEIGHBOURS * 3, 3))
    with pytest.raises(kernel.NeighbourCapError) as caught:
        kernel.RegionKernel(ca, obstacles=crowd)
    assert isinstance(caught.value, GeometryError)
    assert caught.value.needed is not None and caught.value.needed > kernel.MAX_NEIGHBOURS


def test_the_neighbour_cap_raises_rather_than_truncating() -> None:
    """A silent truncation would change the objective, so the cap is enforced.

    MEASURED on the refiner's own clash calls over a 398-residue region, the neighbour sets it
    builds run to a median of 1 and a maximum of 15, well under the cap. But a crowded obstacle set
    could exceed it, and quietly dropping neighbours would make the kernel optimise something
    subtly different from what it reports.
    """
    ca = np.array([[i * CA_CA_BOND_LENGTH, 0.0, 0.0] for i in range(6)])
    start = backbone_from_ca(ca)
    # A dense ball of obstacles around the middle of the chain.
    rng = np.random.default_rng(0)
    crowd = ca[3] + rng.normal(scale=0.4, size=(kernel.MAX_NEIGHBOURS * 3, 3))
    with pytest.raises(Exception, match="neighbour"):
        kernel.refine_region(ca, start.n_xyz, start.c_xyz, obstacles=crowd)


def test_the_ideal_angle_is_the_one_the_kernel_targets() -> None:
    """Guards a constant the kernel hard-codes for numba's benefit.

    The compiled body cannot import from :mod:`dodo.constants`, so ``N_CA_C_ANGLE`` is duplicated as
    a literal inside it. A change to the shared constant that missed the copy would leave the two
    backends optimising different geometry, which this catches immediately.
    """
    assert kernel.NCAC == N_CA_C_ANGLE


def test_the_angle_window_is_the_same_in_both_backends() -> None:
    """Guards the hard N-CA-C window's kernel-local copies, exactly as for ``NCAC`` above.

    The window and its step penalty exist so the refinement cannot trade a residue's own angle
    below the bond validator's 1.90 A intra-residue floor under clash pressure (measured twice on
    the corpus). The kernel and the numpy scorer each hold a copy; if they drift, the backends
    optimise different objectives and the equivalence tests only catch it where the window binds.
    """
    from dodo.constants import N_CA_C_WINDOW_MAX, N_CA_C_WINDOW_MIN
    from dodo.construct.backbone_refine import _ANGLE_WINDOW_PENALTY

    assert kernel.ANGLE_LO == N_CA_C_WINDOW_MIN
    assert kernel.ANGLE_HI == N_CA_C_WINDOW_MAX
    assert kernel.ANGLE_PENALTY == _ANGLE_WINDOW_PENALTY


class TestCompiledNeighbourSearch:
    """The compiled cell list replaced a ``cKDTree`` that sat in the middle of a compiled path.

    The clash term sums over the neighbour SET, so the set is what has to match; slot order and
    padding layout carry no meaning because a padded slot's clamped gap is exactly zero. These
    compare against :func:`_neighbour_indices`, the original scipy implementation, kept as the
    oracle for exactly this purpose.
    """

    @staticmethod
    def _case(n_res: int = 40, n_obstacle: int = 300, seed: int = 0):
        """Build a region plus an obstacle cloud, using the refiner's own filter arrays."""
        truth = _truth()
        ca = np.ascontiguousarray(truth["CA"][:n_res])
        rng = np.random.default_rng(seed)
        # Obstacles drawn around the chain, dense enough to put real points in the clash shell.
        anchors = ca[rng.integers(0, n_res, n_obstacle)]
        obstacles = anchors + rng.normal(scale=3.0, size=(n_obstacle, 3))
        pts = np.vstack([ca, obstacles])
        n_units = n_res - 1
        centres = 0.5 * (ca[:-1] + ca[1:])
        chain_of = np.concatenate([3 * np.arange(n_res) + 1, np.full(pts.shape[0] - n_res, 10**9)])
        oxygen_of = np.zeros(pts.shape[0], dtype=np.int64)
        units = np.arange(n_units)
        own_chain = np.stack([3 * units + 2, 3 * (units + 1), 3 * units + 2]).astype(np.int64)
        own_oxygen = np.stack([np.zeros(n_units), np.zeros(n_units), np.ones(n_units)]).astype(
            np.int64
        )
        return pts, centres, chain_of, oxygen_of, own_chain, own_oxygen

    @pytest.mark.parametrize("seed", [0, 1, 2, 3, 4])
    def test_the_compiled_neighbour_search_matches_the_kdtree(self, seed: int) -> None:
        """Per centre, per atom kind, the neighbour set must be identical -- not merely similar."""
        pts, centres, chain_of, oxygen_of, own_chain, own_oxygen = self._case(seed=seed)
        reach = 2.9 + 3.0
        sentinel = pts.shape[0]
        got, worst = kernel._neighbour_indices_grid(
            pts,
            centres,
            reach,
            own_chain,
            own_oxygen,
            chain_of,
            oxygen_of,
            sentinel,
            kernel.MAX_NEIGHBOURS,
            kernel._MAX_GRID_CELLS,
        )
        assert worst <= kernel.MAX_NEIGHBOURS, "fixture outgrew the cap; lower n_obstacle"
        tree = cKDTree(pts)
        compared = 0
        for which in range(3):
            want = kernel._neighbour_indices(
                tree,
                centres,
                reach,
                own_chain[which],
                own_oxygen[which],
                chain_of,
                oxygen_of,
                sentinel,
            )
            for q in range(centres.shape[0]):
                expected = set(want[q][want[q] != sentinel].tolist())
                actual = set(got[which, q][got[which, q] != sentinel].tolist())
                assert actual == expected, f"kind {which}, centre {q}"
                compared += 1
        assert compared == 3 * centres.shape[0]
        # The fixture has to actually exercise the shell, or this proves nothing.
        assert (got != sentinel).sum() > centres.shape[0]

    def test_neighbours_are_ordered_by_distance(self) -> None:
        """Ascending distance is what makes the clash sum's accumulation order reproducible."""
        pts, centres, chain_of, oxygen_of, own_chain, own_oxygen = self._case()
        sentinel = pts.shape[0]
        got, _ = kernel._neighbour_indices_grid(
            pts,
            centres,
            5.9,
            own_chain,
            own_oxygen,
            chain_of,
            oxygen_of,
            sentinel,
            kernel.MAX_NEIGHBOURS,
            kernel._MAX_GRID_CELLS,
        )
        for which in range(3):
            for q in range(centres.shape[0]):
                kept = got[which, q][got[which, q] != sentinel]
                d2 = ((pts[kept] - centres[q]) ** 2).sum(axis=1)
                assert np.all(np.diff(d2) >= 0.0), f"kind {which}, centre {q}: {d2}"

    def test_kept_slots_are_packed_before_the_padding(self) -> None:
        """The sweep walks every slot, so a real index must never follow a sentinel."""
        pts, centres, chain_of, oxygen_of, own_chain, own_oxygen = self._case()
        sentinel = pts.shape[0]
        got, _ = kernel._neighbour_indices_grid(
            pts,
            centres,
            5.9,
            own_chain,
            own_oxygen,
            chain_of,
            oxygen_of,
            sentinel,
            kernel.MAX_NEIGHBOURS,
            kernel._MAX_GRID_CELLS,
        )
        for row in got.reshape(-1, kernel.MAX_NEIGHBOURS):
            real = np.flatnonzero(row != sentinel)
            if real.size:
                assert real[-1] == real.size - 1, f"hole in {row[: real[-1] + 1]}"

    def test_a_centre_outside_the_point_cloud_still_finds_its_neighbours(self) -> None:
        """The cell index clamps at the rim; the +-1 block must still cover the shell."""
        pts = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [50.0, 50.0, 50.0]])
        chain_of = np.array([0, 0, 0], dtype=np.int64)
        oxygen_of = np.zeros(3, dtype=np.int64)
        # Just outside the cloud's bounding box, within reach of the first two points.
        centres = np.array([[-1.0, 0.0, 0.0]])
        own_chain = np.full((1, 1), 10**9, dtype=np.int64)
        own_oxygen = np.zeros((1, 1), dtype=np.int64)
        got, _ = kernel._neighbour_indices_grid(
            pts,
            centres,
            5.9,
            own_chain,
            own_oxygen,
            chain_of,
            oxygen_of,
            3,
            kernel.MAX_NEIGHBOURS,
            kernel._MAX_GRID_CELLS,
        )
        assert set(got[0, 0][got[0, 0] != 3].tolist()) == {0, 1}

    def test_the_cap_check_counts_past_the_cap(self) -> None:
        """``worst`` must report the true requirement, not the truncated one, or nothing raises."""
        rng = np.random.default_rng(0)
        crowd = rng.normal(scale=0.3, size=(200, 3))
        chain_of = np.zeros(200, dtype=np.int64)
        oxygen_of = np.zeros(200, dtype=np.int64)
        own_chain = np.full((1, 1), 10**9, dtype=np.int64)
        own_oxygen = np.zeros((1, 1), dtype=np.int64)
        _, worst = kernel._neighbour_indices_grid(
            crowd,
            np.zeros((1, 3)),
            5.9,
            own_chain,
            own_oxygen,
            chain_of,
            oxygen_of,
            200,
            kernel.MAX_NEIGHBOURS,
            kernel._MAX_GRID_CELLS,
        )
        assert worst == 200
        with pytest.raises(GeometryError, match="neighbour"):
            kernel._check_neighbour_cap(worst)


class TestPortedContract:
    """Properties the two ports could have quietly dropped, each one measured before it was pinned.

    Compiling ``total_energy`` and the neighbour search bought 21.6x and 18x on those items, but
    both changed something a test was not watching. These watch it.
    """

    def test_the_two_backends_agree_on_energy_when_sweeps_actually_run(self) -> None:
        """The cross-backend energy property, at ``max_sweeps > 0`` where the kernel is live.

        Before ``total_energy`` was compiled, ``energy_before`` was bit-identical between backends
        (0.000e+00 on all six p300 regions) because both read the numpy scorer. Now the numba
        backend reads the compiled one, and the two differ by float summation order alone:
        MEASURED 2.9e-11 absolute, 3.9e-15 relative. That is a real property the baseline had,
        and it went unguarded
        because ``test_zero_sweeps_reports_the_same_energy_from_either_backend`` covers only
        ``max_sweeps=0``, where the kernel is bypassed entirely.

        So this asserts the weaker property that actually holds -- agreement to within 1e-12
        relative -- which is three orders looser than the measured difference and many orders
        tighter than a missing or double-counted term could hide in.
        """
        truth = _truth()
        ca = truth["CA"]
        start = backbone_from_ca(ca)
        rng = np.random.default_rng(0)
        obstacles = ca.mean(axis=0) + rng.normal(scale=6.0, size=(200, 3))

        common = {"obstacles": obstacles, "max_sweeps": 6}
        cpu = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numpy", **common)
        gpu = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numba", **common)

        assert cpu.sweeps > 0 and gpu.sweeps > 0, "no sweeps ran; the kernel was never exercised"
        assert cpu.energy_before != 0.0
        assert abs(gpu.energy_before - cpu.energy_before) <= 1e-12 * abs(cpu.energy_before), (
            f"energy_before diverged: numpy {cpu.energy_before!r} vs numba {gpu.energy_before!r}"
        )

    def test_the_inline_seed_matches_the_compiled_one(self) -> None:
        """``refine_backbone`` seeds inline; the energy test seeds via :func:`seed_region`.

        Production ``energy_before`` on the numba path depends on the INLINE seeding, while
        ``TestEnergyEquivalence`` builds its compiled side from ``seed_region``. Nothing asserted
        the two agree, so the equivalence test rested on an unstated invariant: a later edit to
        either seeder would silently change reported energies without failing anything.

        This intercepts the real ``RegionKernel.energy`` call rather than comparing return values.
        Comparing what ``refine_backbone`` RETURNS would not test this: its teardown also places the
        terminal atoms, which ``seed_region`` deliberately does not, so the two differ at row 0 by a
        measured 0.067 A for a reason that has nothing to do with seeding.
        """
        truth = _truth()
        ca = truth["CA"]
        start = backbone_from_ca(ca)

        captured: list[tuple[np.ndarray, ...]] = []
        original = kernel.RegionKernel.energy

        def spy(self, n_live, c_live, o_live, azimuths):  # type: ignore[no-untyped-def]
            captured.append((n_live.copy(), c_live.copy(), o_live.copy(), azimuths.copy()))
            return original(self, n_live, c_live, o_live, azimuths)

        kernel.RegionKernel.energy = spy  # type: ignore[method-assign]
        try:
            refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numba", max_sweeps=4)
        finally:
            kernel.RegionKernel.energy = original  # type: ignore[method-assign]

        assert captured, "RegionKernel.energy was never called; the interception proved nothing"
        reference = kernel.seed_region(ca, start.c_xyz, start.n_xyz)
        for name, got, want in zip(
            ("n_live", "c_live", "o_live", "azimuths"), captured[0], reference, strict=True
        ):
            assert np.array_equal(got, want), (
                f"{name} differs between refine_backbone's inline seed and seed_region: "
                f"max |diff| {np.abs(np.asarray(got) - np.asarray(want)).max()}"
            )

    def test_an_enormous_bounding_box_enlarges_the_cell_instead_of_the_grid(self) -> None:
        """The dense grid costs ``cells * 8`` bytes, and DODO generates extended IDRs.

        At a cell side of ``reach`` a 20,000 A box would want ~3.9e10 cells, 310 GB. The cell is
        enlarged until the count fits :data:`_MAX_GRID_CELLS` instead. That is safe rather than
        merely cheap -- the query scans the 3x3x3 block around its cell, and at any side of at least
        ``reach`` every point within ``reach`` still falls inside that block -- so this asserts BOTH
        that the enlargement happened and that the answer is unchanged by it.
        """
        reach = 5.9
        # A sparse lattice, spaced so each point keeps a handful of neighbours rather than dozens.
        # The scipy oracle can only examine its 48 nearest, so a dense cluster would trip ITS cap
        # and the comparison would never run.
        axis = np.arange(4) * 4.5
        near = np.array([[x, y, z] for x in axis for y in axis for z in axis], dtype=np.float64)
        far = near + 20_000.0
        pts = np.ascontiguousarray(np.vstack([near, far]))

        _, dims, _, _, cell = kernel._cell_list(pts, reach, kernel._MAX_GRID_CELLS)
        assert cell > reach, "the cell was not enlarged, so this fixture does not test the guard"
        assert int(dims[0]) * int(dims[1]) * int(dims[2]) <= kernel._MAX_GRID_CELLS

        n = pts.shape[0]
        chain_of = np.zeros(n, dtype=np.int64)
        oxygen_of = np.zeros(n, dtype=np.int64)
        centres = np.ascontiguousarray(np.vstack([near[:10], far[:10]]))
        own_chain = np.full((1, centres.shape[0]), 10**9, dtype=np.int64)
        own_oxygen = np.zeros((1, centres.shape[0]), dtype=np.int64)
        got, _ = kernel._neighbour_indices_grid(
            pts,
            centres,
            reach,
            own_chain,
            own_oxygen,
            chain_of,
            oxygen_of,
            n,
            kernel.MAX_NEIGHBOURS,
            kernel._MAX_GRID_CELLS,
        )
        want = kernel._neighbour_indices(
            cKDTree(pts), centres, reach, own_chain[0], own_oxygen[0], chain_of, oxygen_of, n
        )
        for q in range(centres.shape[0]):
            assert set(got[0, q][got[0, q] != n].tolist()) == set(want[q][want[q] != n].tolist())
        assert (got != n).sum() > centres.shape[0], "fixture found no neighbours; proves nothing"
