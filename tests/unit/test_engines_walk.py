"""Tests for the engine interface and the self-avoiding walk.

Physical validity is the acceptance criterion here, not "it ran". The geometric
measurements below -- bond lengths, pseudo-angles, non-bonded approach distances -- are
computed with plain numpy rather than with DODO's own metrics, so that a bug shared
between the generator and the metric cannot hide from its own test.

Several tests are named for a specific confirmed defect in the builder being replaced:

* ``test_no_angle_below_the_window`` etc. -- the old walk sampled uniformly on the 3.8 A
  sphere with no angle constraint and produced measured pseudo-angles from 47 to 178
  degrees.
* ``TestClosureFollowsTheAnchors`` -- the old radius ramp was seeded from the residue
  count, so it fought its own anchors.
* ``TestClosingResiduesAreOrdinaryResidues`` -- the extension schedule that replaced the
  ramp arrived, but with a kink: the closing pseudo-angle was 19 to 26 degrees too sharp.
* ``TestJunctions`` -- the old builder wrote the first and last residues on top of the
  anchor CAs, giving 0.00 A coincident atoms at every junction.
* ``test_many_conformations`` -- the old code raised ValueError at a reshape for any
  ``n_conformations`` above 1.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import tracemalloc
import warnings
from importlib import resources
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial import cKDTree

from dodo.constants import (
    BACKBONE_ANGLE_MAX,
    BACKBONE_ANGLE_MEAN,
    BACKBONE_ANGLE_MIN,
    BACKBONE_ANGLE_SD,
    CA_CA_BOND_LENGTH,
    CA_CA_BOND_TOLERANCE,
    CA_CLASH_DISTANCE,
    CLASH_EXCLUDE_WITHIN_RESIDUES,
    MAX_ATTEMPTS_PER_REGION,
    WALK_BATCH_SIZE,
    backbone_angle_grid,
    flory_end_to_end,
)
from dodo.engines import closure
from dodo.engines.base import ConformationEngine, IDRRequest, IDRResult
from dodo.engines.walk import (
    _TAIL_TRIES,
    END_TO_END_TOLERANCE_FRACTION,
    MAX_TARGET_EXTENSION_FRACTION,
    SelfAvoidingWalk,
    _angle_grid,
    _angle_weights,
    _candidates_per_step,
    _closure_guidance,
    _given_bonds,
    _per_angle,
    _step_angle_weights,
    _target_steering_width,
    _targets_to_hold_to,
    _validate_conformer,
    _WalkPlan,
    max_reach,
    min_reach,
    reachability_tail,
    reachable_envelope,
    sample_end_to_end_targets,
)
from dodo.exceptions import (
    EngineError,
    ExhaustedAttemptsError,
    GeometryError,
    UnsatisfiableTargetError,
)
from dodo.geometry.sampling import cone_candidates_batch

# The CA(i)-CA(i+2) distance the old builder's 3.0 A clash cutoff permitted, expressed as
# the pseudo-angle it corresponds to: 2 * asin(3.0 / (2 * 3.8)) = 46.5 degrees.
OLD_BUILDER_WORST_ANGLE = 46.5

# The literal reachability table carried by the code being replaced, for n = 6..1 steps,
# measured against a 3.89 A bond length.
OLD_REACHABILITY_TABLE = (15.8868, 13.6407, 11.0914, 8.6688, 6.441, 3.89)
OLD_TABLE_BOND_LENGTH = 3.89


# ---------------------------------------------------------------------------
# Independent geometric measurements
# ---------------------------------------------------------------------------


def bond_lengths(trace: np.ndarray) -> np.ndarray:
    """Consecutive CA-CA distances along a trace."""
    return np.linalg.norm(np.diff(trace, axis=0), axis=1)


def pseudo_angles(trace: np.ndarray) -> np.ndarray:
    """CA(i-1)-CA(i)-CA(i+1) angles in degrees, one per interior point of the trace."""
    back = trace[:-2] - trace[1:-1]
    forward = trace[2:] - trace[1:-1]
    cosine = np.einsum("ij,ij->i", back, forward) / (
        np.linalg.norm(back, axis=1) * np.linalg.norm(forward, axis=1)
    )
    return np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))


def closest_non_bonded(trace: np.ndarray) -> float:
    """Smallest distance between two trace points more than two residues apart."""
    index = np.arange(trace.shape[0])
    separation = np.abs(np.subtract.outer(index, index))
    distances = np.linalg.norm(trace[:, None, :] - trace[None, :, :], axis=2)
    mask = separation > CLASH_EXCLUDE_WITHIN_RESIDUES
    if not np.any(mask):
        return float("inf")
    return float(np.min(distances[mask]))


def full_trace(
    coords: np.ndarray, n_anchor: np.ndarray | None, c_anchor: np.ndarray | None
) -> np.ndarray:
    """Stack anchors around a generated region, giving the trace a viewer would draw."""
    pieces = []
    if n_anchor is not None:
        pieces.append(np.asarray(n_anchor, dtype=np.float64)[None, :])
    pieces.append(coords)
    if c_anchor is not None:
        pieces.append(np.asarray(c_anchor, dtype=np.float64)[None, :])
    return np.concatenate(pieces, axis=0)


def build(
    n_residues: int,
    *,
    seed: int = 0,
    n_anchor: np.ndarray | None = None,
    c_anchor: np.ndarray | None = None,
    target: float | None = None,
    obstacles: np.ndarray | None = None,
    n_conformations: int = 1,
    engine: SelfAvoidingWalk | None = None,
) -> tuple[IDRRequest, IDRResult]:
    """Build a region and return the request beside the result."""
    request = IDRRequest(
        sequence="G" * n_residues,
        n_residues=n_residues,
        target_end_to_end=flory_end_to_end(n_residues) if target is None else target,
        n_anchor_xyz=n_anchor,
        c_anchor_xyz=c_anchor,
        n_conformations=n_conformations,
    )
    walk = SelfAvoidingWalk() if engine is None else engine
    return request, walk.generate(request, obstacles, np.random.default_rng(seed))


ORIGIN = np.zeros(3)


# ---------------------------------------------------------------------------
# The request and result contracts
# ---------------------------------------------------------------------------


class TestIDRRequest:
    def test_normalizes_anchors_to_float_arrays(self) -> None:
        request = IDRRequest("GG", 2, 5.0, n_anchor_xyz=np.array([1, 2, 3]))
        assert request.n_anchor_xyz is not None
        assert request.n_anchor_xyz.dtype == np.float64

    def test_sequence_length_must_match_residue_count(self) -> None:
        with pytest.raises(EngineError, match="sequence has 3 residues"):
            IDRRequest("GGG", 5, 10.0)

    def test_rejects_non_positive_target(self) -> None:
        with pytest.raises(EngineError, match="positive and finite"):
            IDRRequest("GGG", 3, 0.0)

    @pytest.mark.parametrize("bad", [float("nan"), float("inf"), 0.0, -50.0])
    def test_rejects_a_non_positive_or_non_finite_ensemble_mean(self, bad: float) -> None:
        # Confirmed defect: this field was the one number __post_init__ did not check. NaN made
        # the steering width NaN, switched steering off without a word, and a 200-residue
        # region then failed 40 rounds later with "no candidate for residue 156 of 200 survived
        # the clash, angle and reachability filters" -- an error about everything except the
        # argument that caused it.
        with pytest.raises(EngineError, match="ensemble_mean_end_to_end must be positive"):
            IDRRequest("G" * 20, 20, 30.0, ensemble_mean_end_to_end=bad)

    def test_a_valid_ensemble_mean_is_kept_as_a_float(self) -> None:
        request = IDRRequest("G" * 20, 20, 30.0, ensemble_mean_end_to_end=np.float32(42.5))
        assert request.ensemble_mean_end_to_end == 42.5
        assert type(request.ensemble_mean_end_to_end) is float

    def test_an_unset_ensemble_mean_stays_unset(self) -> None:
        assert IDRRequest("G" * 20, 20, 30.0).ensemble_mean_end_to_end is None

    def test_rejects_non_finite_anchor(self) -> None:
        with pytest.raises(GeometryError, match="non-finite"):
            IDRRequest("GGG", 3, 10.0, n_anchor_xyz=np.array([np.nan, 0.0, 0.0]))

    def test_rejects_wrong_shaped_anchor(self) -> None:
        with pytest.raises(GeometryError, match="3-vector"):
            IDRRequest("GGG", 3, 10.0, c_anchor_xyz=np.zeros(4))

    def test_rejects_zero_conformations(self) -> None:
        with pytest.raises(EngineError, match="n_conformations"):
            IDRRequest("GGG", 3, 10.0, n_conformations=0)

    def test_interior_when_both_anchors_present(self) -> None:
        interior = IDRRequest(
            "GGG", 3, 10.0, n_anchor_xyz=ORIGIN, c_anchor_xyz=np.array([9.0, 0, 0])
        )
        assert interior.is_interior
        assert interior.anchor_separation == pytest.approx(9.0)

    def test_anchor_separation_is_none_for_a_tail(self) -> None:
        tail = IDRRequest("GGG", 3, 10.0, n_anchor_xyz=ORIGIN)
        assert not tail.is_interior
        assert tail.anchor_separation is None


class TestIDRResult:
    def test_rejects_mismatched_success_length(self) -> None:
        with pytest.raises(EngineError, match="one entry per conformation"):
            IDRResult(np.zeros((2, 4, 3)), np.array([True]), "test", 1)

    def test_rejects_failed_conformer_holding_coordinates(self) -> None:
        # The old builder's exact failure mode: a full array of (0, 0, 0) rows with no
        # indication that anything went wrong. It cannot be expressed through this type.
        with pytest.raises(GeometryError, match="marked failed but hold finite coordinates"):
            IDRResult(np.zeros((2, 4, 3)), np.array([False, False]), "test", 1)

    def test_rejects_successful_conformer_holding_nan(self) -> None:
        coords = np.zeros((1, 4, 3))
        coords[0, 2, 1] = np.nan
        with pytest.raises(GeometryError, match="marked successful but contain non-finite"):
            IDRResult(coords, np.array([True]), "test", 1)

    def test_from_batch_blanks_failed_rows(self) -> None:
        coords = np.zeros((3, 4, 3))
        result = IDRResult.from_batch(coords, np.array([True, False, True]), "test", 2)
        assert np.all(np.isnan(result.ca_coords[1]))
        assert np.all(np.isfinite(result.ca_coords[0]))
        assert result.n_successful == 2
        assert not result.all_successful
        assert result.successful_coords.shape == (2, 4, 3)

    def test_derived_metrics_are_nan_for_failed_rows(self) -> None:
        coords = np.zeros((2, 4, 3))
        coords[:, :, 0] = np.arange(4)
        result = IDRResult.from_batch(coords, np.array([True, False]), "test", 1)
        assert np.isnan(result.end_to_end_distances[1])
        assert np.isnan(result.radii_of_gyration[1])
        assert result.end_to_end_distances[0] == pytest.approx(3.0)


class TestEngineProtocol:
    def test_walk_satisfies_the_protocol(self) -> None:
        assert isinstance(SelfAvoidingWalk(), ConformationEngine)

    def test_walk_is_always_available(self) -> None:
        # The dependency-light guarantee: numpy and scipy only.
        assert SelfAvoidingWalk().available() is True

    def test_name_is_recorded_on_the_result(self) -> None:
        engine = SelfAvoidingWalk()
        _, result = build(12, n_anchor=ORIGIN, engine=engine)
        assert result.engine == engine.name

    def test_rejects_a_bare_seed_instead_of_a_generator(self) -> None:
        request = IDRRequest("G" * 8, 8, 20.0, n_anchor_xyz=ORIGIN)
        with pytest.raises(TypeError, match=r"numpy\.random\.Generator"):
            SelfAvoidingWalk().generate(request, None, 7)  # type: ignore[arg-type]

    def test_engine_configuration_is_validated(self) -> None:
        with pytest.raises(EngineError, match="batch_size"):
            SelfAvoidingWalk(batch_size=0)
        with pytest.raises(EngineError, match="max_attempts"):
            SelfAvoidingWalk(max_attempts=0)
        with pytest.raises(EngineError, match="tolerance_fraction"):
            SelfAvoidingWalk(tolerance_fraction=0.0)


# ---------------------------------------------------------------------------
# Regression (a): the angle window
# ---------------------------------------------------------------------------

REGION_CASES = [
    pytest.param({"n_anchor": ORIGIN, "c_anchor": np.array([35.0, 0.0, 0.0])}, id="interior"),
    pytest.param({"n_anchor": ORIGIN}, id="c-terminal-tail"),
    pytest.param({"c_anchor": np.array([4.0, -7.0, 2.0])}, id="n-terminal-tail"),
    pytest.param({}, id="free"),
]


class TestAngleWindow:
    @pytest.mark.parametrize("case", REGION_CASES)
    def test_every_generated_angle_is_inside_the_window(self, case: dict) -> None:
        request, result = build(40, seed=3, **case)
        trace = full_trace(result.ca_coords[0], request.n_anchor_xyz, request.c_anchor_xyz)
        angles = pseudo_angles(trace)
        # Every vertex of this trace is a *generated* residue: an anchor sits at one end of
        # the trace and so is never a vertex. The pseudo-angle centred on an anchor is the
        # one angle the walk cannot constrain -- it needs the residue before the anchor,
        # which the request does not carry -- and it is not measured here because it does
        # not exist here.
        n_anchors = sum(x is not None for x in (request.n_anchor_xyz, request.c_anchor_xyz))
        assert angles.size == request.n_residues + n_anchors - 2
        assert angles.min() >= BACKBONE_ANGLE_MIN - 1e-6
        assert angles.max() <= BACKBONE_ANGLE_MAX + 1e-6

    def test_no_angle_below_the_window_across_many_conformers(self) -> None:
        # The old builder's uniform-sphere sampling with a 3.0 A clash cutoff permitted
        # 46.5 degrees and measured 47 in practice. Nothing here comes close: the window's
        # floor is 91.
        _, result = build(30, seed=11, n_anchor=ORIGIN, n_conformations=8)
        angles = np.concatenate(
            [pseudo_angles(full_trace(c, ORIGIN, None)) for c in result.ca_coords]
        )
        assert angles.min() > OLD_BUILDER_WORST_ANGLE
        assert angles.min() >= BACKBONE_ANGLE_MIN - 1e-6
        assert angles.max() <= BACKBONE_ANGLE_MAX + 1e-6

    def test_angle_distribution_is_not_uniform_over_the_window(self) -> None:
        # Candidates are weighted by the measured angle density (mean BACKBONE_ANGLE_MEAN, sd
        # BACKBONE_ANGLE_SD), so the generated angles must not be spread flat across the
        # window. Both bounds below are derived from the constants, not written down.
        _, result = build(60, seed=5, n_anchor=ORIGIN, n_conformations=6)
        angles = np.concatenate(
            [pseudo_angles(full_trace(c, ORIGIN, None)) for c in result.ca_coords]
        )
        # A uniform draw over the window has sd (high - low) / sqrt(12): 20.2 at the tuned
        # 91-161 window, 17.0 when the window was capped at 150. Measured here: 18.7.
        uniform_sd = (BACKBONE_ANGLE_MAX - BACKBONE_ANGLE_MIN) / np.sqrt(12.0)
        assert angles.std() < uniform_sd
        # The other half of the claim, which the sd alone does not make. It used to be asserted
        # as "the sample mean is closer to BACKBONE_ANGLE_MEAN than to the window's midpoint",
        # which only distinguishes anything while the window is lopsided: at 91-150 the
        # midpoint was 120.5 against a mean of 125, but at the tuned 91-161 the midpoint is
        # 126.0 and the two hypotheses are a degree apart -- indistinguishable, and the
        # measured mean (129.8) is above both, because the walk also steers for extension
        # toward its end-to-end target.
        #
        # Asserted instead where the density weighting and every other force in the engine
        # point the same way: the SHARP end of the window. A sharp turn is suppressed both by
        # the Gaussian weight and by self-avoidance (it folds residue i+1 back onto the chain),
        # so its share of the sample must fall short of the width share a flat draw would give
        # it. Measured over eight seeds: 0.04-0.07 of the sample against a flat 0.114.
        sharp = float(BACKBONE_ANGLE_MEAN - BACKBONE_ANGLE_SD)
        flat_share = (sharp - BACKBONE_ANGLE_MIN) / (BACKBONE_ANGLE_MAX - BACKBONE_ANGLE_MIN)
        assert float(np.mean(angles <= sharp)) < flat_share
        # And the window really is populated out to both ends, so the line above is describing
        # a shaped distribution rather than a truncated one.
        assert angles.min() < sharp < angles.max()


# ---------------------------------------------------------------------------
# Regression (c): the junctions
# ---------------------------------------------------------------------------


class TestJunctions:
    def test_first_residue_sits_one_bond_from_the_n_anchor(self) -> None:
        anchor = np.array([3.0, -4.0, 12.0])
        _, result = build(25, seed=1, n_anchor=anchor, c_anchor=anchor + np.array([20.0, 0, 0]))
        offset = float(np.linalg.norm(result.ca_coords[0, 0] - anchor))
        assert offset == pytest.approx(CA_CA_BOND_LENGTH, abs=1e-9)
        assert offset > 0.0

    def test_last_residue_sits_one_bond_from_the_c_anchor(self) -> None:
        c_anchor = np.array([20.0, 0.0, 0.0])
        _, result = build(25, seed=1, n_anchor=ORIGIN, c_anchor=c_anchor)
        offset = float(np.linalg.norm(result.ca_coords[0, -1] - c_anchor))
        # Solved analytically as a two-sphere intersection, so this is exact rather than
        # merely inside the bond tolerance.
        assert offset == pytest.approx(CA_CA_BOND_LENGTH, abs=1e-9)

    def test_n_terminal_tail_attaches_at_its_c_end(self) -> None:
        c_anchor = np.array([-6.0, 2.0, 1.0])
        _, result = build(20, seed=2, c_anchor=c_anchor)
        coords = result.ca_coords[0]
        # Growth runs outward from the anchor, but the output must be in sequence order:
        # the *last* residue is the one bonded to the C-terminal anchor.
        assert float(np.linalg.norm(coords[-1] - c_anchor)) == pytest.approx(
            CA_CA_BOND_LENGTH, abs=1e-9
        )
        assert float(np.linalg.norm(coords[0] - c_anchor)) > 2 * CA_CA_BOND_LENGTH

    @pytest.mark.parametrize("case", REGION_CASES)
    def test_nothing_is_coincident_anywhere_including_junctions(self, case: dict) -> None:
        request, result = build(35, seed=7, **case)
        trace = full_trace(result.ca_coords[0], request.n_anchor_xyz, request.c_anchor_xyz)
        assert closest_non_bonded(trace) >= CA_CLASH_DISTANCE
        # And no two atoms at all, bonded or not, are on top of each other.
        distances = np.linalg.norm(trace[:, None, :] - trace[None, :, :], axis=2)
        np.fill_diagonal(distances, np.inf)
        assert distances.min() > 1.0


class TestBondGeometry:
    @pytest.mark.parametrize("case", REGION_CASES)
    def test_every_bond_is_within_tolerance(self, case: dict) -> None:
        request, result = build(40, seed=4, **case)
        trace = full_trace(result.ca_coords[0], request.n_anchor_xyz, request.c_anchor_xyz)
        deviation = np.abs(bond_lengths(trace) - CA_CA_BOND_LENGTH)
        assert deviation.max() <= CA_CA_BOND_TOLERANCE

    def test_bonds_are_exact_to_machine_precision(self) -> None:
        # Nothing in the walk consumes the bond tolerance: every candidate is generated at
        # exactly one bond length and the closure is solved analytically. The tolerance
        # exists for other engines, not for this one.
        request, result = build(30, seed=8, n_anchor=ORIGIN, c_anchor=np.array([28.0, 0, 0]))
        trace = full_trace(result.ca_coords[0], request.n_anchor_xyz, request.c_anchor_xyz)
        assert np.abs(bond_lengths(trace) - CA_CA_BOND_LENGTH).max() < 1e-9


# ---------------------------------------------------------------------------
# Regression (b): the closure follows the anchors, not the residue count
# ---------------------------------------------------------------------------


def bridge(
    n_residues: int, separation: float, n_conformations: int = 1, seed: int = 0
) -> tuple[IDRRequest, IDRResult]:
    """Build a region between anchors ``separation`` apart on x, with both outer residues."""
    end = np.array([separation, 0.0, 0.0])
    request = IDRRequest(
        sequence="G" * n_residues,
        n_residues=n_residues,
        target_end_to_end=40.0,
        n_anchor_xyz=ORIGIN,
        c_anchor_xyz=end,
        n_anchor_prev_xyz=np.array([-2.2, 3.1, 0.0]),
        c_anchor_next_xyz=end + np.array([2.2, 3.1, 0.0]),
        n_conformations=n_conformations,
    )
    engine = SelfAvoidingWalk(require_all=False)
    return request, engine.generate(request, None, np.random.default_rng(seed))


def vertex_angles(request: IDRRequest, result: IDRResult) -> np.ndarray:
    """Pseudo-angles at N-anchor, every residue, C-anchor: ``(n_built, n_residues + 2)``."""
    rows = []
    for coords in result.successful_coords:
        trace = np.concatenate(
            [
                request.n_anchor_prev_xyz[None],
                request.n_anchor_xyz[None],
                coords,
                request.c_anchor_xyz[None],
                request.c_anchor_next_xyz[None],
            ]
        )
        rows.append(pseudo_angles(trace))
    return np.array(rows)


class TestClosureFollowsTheAnchors:
    def test_the_pull_toward_the_far_anchor_is_set_by_the_anchor_separation(self) -> None:
        # This used to compare `extension_fraction` and the schedule's `want` between two
        # plans. Both went with the schedule; what they stood for is the same and is measured
        # here on the weights the walk now draws with: the same 40 residues are pulled toward
        # their far anchor hard when it is 140 A away and not at all when it is 20 A away.
        outer = np.array([-CA_CA_BOND_LENGTH, 0.0, 0.0])
        candidates = cone_candidates_batch(
            outer[None], ORIGIN[None], angles=_angle_grid(), per_angle=_per_angle()
        )
        free = _step_angle_weights()[None, :]

        def advance(separation: float, weights: np.ndarray) -> float:
            end = np.array([separation, 0.0, 0.0])
            distance = np.linalg.norm(candidates - end, axis=2)
            return separation - float((weights * distance).sum() / weights.sum())

        def guided(separation: float) -> np.ndarray:
            end = np.array([separation, 0.0, 0.0])
            return free * _closure_guidance(end, candidates, ORIGIN[None], 40)

        # 140 A in 41 bonds needs 3.41 A of every bond; an unguided step advances 2.07 A.
        assert advance(140.0, free) == pytest.approx(2.07, abs=0.01)
        assert advance(140.0, guided(140.0)) > 3.2
        # 20 A in 41 bonds needs 0.49 A per bond: there is slack, and the step is left alone.
        assert advance(20.0, guided(20.0)) == pytest.approx(advance(20.0, free), abs=0.1)

    @pytest.mark.parametrize("separation", [60.0, 100.0])
    def test_the_extension_is_spent_evenly_along_the_chain(self, separation: float) -> None:
        # This used to pin the schedule's first value to the anchor separation scaled by the
        # reach left, i.e. to "progress is proportional". There is no schedule to read now, so
        # the same statement is measured on what is built: averaged over conformers, residue k
        # of n sits (k + 1) / (n + 1) of the way from one anchor to the other. MEASURED over
        # 400 conformers of 30 residues: within 0.9 A at 60 A and 0.12 A at 100 A; the schedule
        # this replaced lagged by 11.1 A and 5.2 A, reaching the far anchor in a late rush.
        _, result = bridge(30, separation, n_conformations=400, seed=5)
        assert result.n_successful >= 395
        along = result.successful_coords[:, :, 0].mean(axis=0)
        ideal = separation * (np.arange(30) + 1) / 31
        assert np.abs(along - ideal).max() < 2.0

    @pytest.mark.parametrize("separation", [20.0, 150.0])
    def test_every_residue_can_still_reach_the_far_anchor(self, separation: float) -> None:
        # The old ramp, asked to bridge 20 A, was steered to a distance that came from the
        # residue count, and nothing held it to its anchors. What holds a walk to them now is
        # the reach itself, at every single step: a residue with k bonds to go is never
        # further from the far anchor than k bonds span, nor closer than they can fold to.
        # (This used to test a narrower corridor, half the headroom above the schedule. That
        # corridor went with the schedule; the bound left is the one geometry sets.)
        c_anchor = np.array([separation, 0.0, 0.0])
        _, result = build(40, seed=13, n_anchor=ORIGIN, c_anchor=c_anchor)
        distances = np.linalg.norm(result.ca_coords[0] - c_anchor, axis=1)
        for index, distance in enumerate(distances):
            bonds_left = 40 - index
            assert min_reach(bonds_left) - 1e-9 <= distance <= max_reach(bonds_left) + 1e-9

    def test_closure_ignores_a_target_that_disagrees_with_the_anchors(self) -> None:
        # Asked to bridge 20 A while carrying a 200 A target, the anchors win and the
        # region still closes exactly. The old builder took the residue-count-derived
        # dimension as gospel and missed its anchor.
        c_anchor = np.array([20.0, 0.0, 0.0])
        _, result = build(40, seed=13, n_anchor=ORIGIN, c_anchor=c_anchor, target=200.0)
        assert result.all_successful
        assert float(np.linalg.norm(result.ca_coords[0, -1] - c_anchor)) == pytest.approx(
            CA_CA_BOND_LENGTH, abs=1e-9
        )

    def test_a_taut_bridge_is_extended_and_a_slack_one_is_not(self) -> None:
        compact = build(50, seed=14, n_anchor=ORIGIN, c_anchor=np.array([20.0, 0, 0]))[1]
        taut = build(50, seed=14, n_anchor=ORIGIN, c_anchor=np.array([150.0, 0, 0]))[1]
        assert taut.radii_of_gyration[0] > 2.0 * compact.radii_of_gyration[0]

    @pytest.mark.parametrize("separation", [10.0, 60.0, 150.0, 185.0])
    def test_bridges_close_across_the_whole_feasible_range(self, separation: float) -> None:
        c_anchor = np.array([separation, 0.0, 0.0])
        request, result = build(50, seed=15, n_anchor=ORIGIN, c_anchor=c_anchor)
        assert result.all_successful
        trace = full_trace(result.ca_coords[0], request.n_anchor_xyz, request.c_anchor_xyz)
        assert np.abs(bond_lengths(trace) - CA_CA_BOND_LENGTH).max() < 1e-9
        angles = pseudo_angles(trace)
        assert angles.min() >= BACKBONE_ANGLE_MIN - 1e-6
        assert angles.max() <= BACKBONE_ANGLE_MAX + 1e-6


# ---------------------------------------------------------------------------
# Reachability
# ---------------------------------------------------------------------------


class TestReachability:
    def test_one_bond_reaches_exactly_one_bond_length(self) -> None:
        assert max_reach(1) == pytest.approx(CA_CA_BOND_LENGTH)
        assert min_reach(1) == pytest.approx(CA_CA_BOND_LENGTH)

    def test_zero_bonds_reach_nowhere(self) -> None:
        assert max_reach(0) == 0.0
        assert min_reach(0) == 0.0

    def test_two_bond_bounds_come_from_the_angle_window(self) -> None:
        assert max_reach(2) == pytest.approx(
            2 * CA_CA_BOND_LENGTH * np.sin(np.radians(BACKBONE_ANGLE_MAX) / 2)
        )
        assert min_reach(2) == pytest.approx(
            2 * CA_CA_BOND_LENGTH * np.sin(np.radians(BACKBONE_ANGLE_MIN) / 2)
        )

    def test_reach_is_monotone_and_below_the_contour_length(self) -> None:
        values = np.array([max_reach(k) for k in range(1, 30)])
        assert np.all(np.diff(values) > 0)
        contour = np.arange(1, 30) * CA_CA_BOND_LENGTH
        assert np.all(values <= contour + 1e-12)

    def test_negative_bond_counts_are_rejected(self) -> None:
        with pytest.raises(ValueError, match="non-negative"):
            max_reach(-1)
        with pytest.raises(ValueError, match="non-negative"):
            min_reach(-1)

    def test_tail_is_ordered_longest_first(self) -> None:
        tail = reachability_tail(6)
        assert tail.shape == (6,)
        assert np.all(np.diff(tail) < 0)
        assert tail[-1] == pytest.approx(CA_CA_BOND_LENGTH)

    def test_derived_bound_is_looser_than_the_hardcoded_table_it_replaces(self) -> None:
        # The old literals were an empirical envelope, not a reachability bound: about
        # 0.69x the geometric maximum at six steps. A funnel built on them vetoes closures
        # that are perfectly achievable.
        derived = reachability_tail(6, OLD_TABLE_BOND_LENGTH)
        old = np.array(OLD_REACHABILITY_TABLE)
        assert np.all(derived >= old - 1e-9)
        assert derived[0] / old[0] > 1.4
        # Both agree on the one step where geometry leaves no freedom.
        assert derived[-1] == pytest.approx(old[-1])


# ---------------------------------------------------------------------------
# Skipping clash work that cannot change the answer
# ---------------------------------------------------------------------------


class TestReachableEnvelope:
    def test_no_anchor_leaves_the_region_unconstrained(self) -> None:
        assert reachable_envelope(20, None, None) is None

    def test_one_anchor_gives_the_walk_its_full_reach(self) -> None:
        assert reachable_envelope(20, ORIGIN, None) == pytest.approx(max_reach(20))
        assert reachable_envelope(20, None, ORIGIN) == pytest.approx(max_reach(20))

    def test_two_anchors_bound_the_sum_of_the_two_distances(self) -> None:
        # n + 1 bonds are shared between the two halves of the walk, so the sum of the two
        # anchor distances cannot exceed what n + 1 bonds span, plus the transverse slack
        # max_reach carries for odd bond counts.
        limit = reachable_envelope(20, ORIGIN, np.array([30.0, 0.0, 0.0]))
        assert limit is not None
        assert limit >= max_reach(21)
        assert limit < max_reach(21) + 2.0 * CA_CA_BOND_LENGTH

    def test_envelope_actually_contains_every_residue_it_builds(self) -> None:
        # The point of the bound. If a built region ever left the envelope, an obstacle
        # pruned by it could have been hit.
        n_anchor = ORIGIN
        c_anchor = np.array([28.0, 0.0, 0.0])
        limit = reachable_envelope(24, n_anchor, c_anchor)
        assert limit is not None
        for seed in range(6):
            _, result = build(24, seed=seed, n_anchor=n_anchor, c_anchor=c_anchor)
            trace = result.ca_coords[0]
            reach = np.linalg.norm(trace - n_anchor, axis=1) + np.linalg.norm(
                trace - c_anchor, axis=1
            )
            assert np.max(reach) <= limit + 1e-9

    def test_tail_envelope_contains_every_residue_it_builds(self) -> None:
        limit = reachable_envelope(40, ORIGIN, None)
        assert limit is not None
        for seed in range(6):
            _, result = build(40, seed=seed, n_anchor=ORIGIN)
            assert np.max(np.linalg.norm(result.ca_coords[0], axis=1)) <= limit + 1e-9

    def test_rejects_an_empty_region(self) -> None:
        with pytest.raises(ValueError, match="at least 1"):
            reachable_envelope(0, ORIGIN, None)


class TestObstaclePruning:
    @staticmethod
    def _request(n_residues: int, **anchors: np.ndarray | None) -> IDRRequest:
        return IDRRequest(
            sequence="G" * n_residues,
            n_residues=n_residues,
            target_end_to_end=flory_end_to_end(n_residues),
            **anchors,
        )

    def test_none_stays_none(self) -> None:
        request = self._request(10, n_anchor_xyz=ORIGIN)
        assert SelfAvoidingWalk._prune_unreachable(request, None) is None

    def test_an_obstacle_beyond_reach_is_dropped(self) -> None:
        request = self._request(4, n_anchor_xyz=ORIGIN)
        far = np.array([[1000.0, 0.0, 0.0]])
        pruned = SelfAvoidingWalk._prune_unreachable(request, far)
        assert pruned is not None
        assert pruned.shape[0] == 0

    def test_an_obstacle_just_inside_the_dilated_envelope_is_kept(self) -> None:
        request = self._request(4, n_anchor_xyz=ORIGIN)
        limit = reachable_envelope(4, ORIGIN, None)
        assert limit is not None
        edge = np.array([[limit + CA_CLASH_DISTANCE - 1e-6, 0.0, 0.0]])
        pruned = SelfAvoidingWalk._prune_unreachable(request, edge)
        assert pruned is not None
        assert pruned.shape[0] == 1

    def test_nothing_is_dropped_for_a_region_with_no_anchors(self) -> None:
        request = self._request(10)
        far = np.array([[500.0, 0.0, 0.0]])
        assert SelfAvoidingWalk._prune_unreachable(request, far) is far

    def test_a_long_region_keeps_everything_within_a_structure(self) -> None:
        # 150 residues reach far further than any AlphaFold model is wide, which is why this
        # pruning earns close to nothing end to end: it never fires on the regions that cost.
        request = self._request(150, n_anchor_xyz=ORIGIN)
        rng = np.random.default_rng(0)
        obstacles = rng.uniform(-100.0, 100.0, size=(500, 3))
        assert SelfAvoidingWalk._prune_unreachable(request, obstacles) is obstacles

    def test_a_non_finite_obstacle_still_reaches_the_guard_that_rejects_it(self) -> None:
        # NaN makes every comparison False, so a careless implementation drops the row and
        # silently disarms _obstacle_tree's non-finite check.
        request = self._request(12, n_anchor_xyz=ORIGIN)
        obstacles = np.array([[0.0, 0.0, 8.0], [np.nan, 0.0, 0.0]])
        with pytest.raises(GeometryError, match="non-finite"):
            SelfAvoidingWalk().generate(request, obstacles, np.random.default_rng(0))

    def test_pruning_does_not_change_what_gets_built(self) -> None:
        # An obstacle field spanning far beyond reach must give the identical trace to the
        # same field with the unreachable part removed by hand.
        rng = np.random.default_rng(3)
        obstacles = rng.uniform(-400.0, 400.0, size=(4000, 3))
        near = obstacles[np.linalg.norm(obstacles, axis=1) < 120.0]
        assert near.shape[0] < obstacles.shape[0]
        for seed in range(4):
            _, wide = build(20, seed=seed, n_anchor=ORIGIN, obstacles=obstacles)
            _, tight = build(20, seed=seed, n_anchor=ORIGIN, obstacles=near)
            assert np.array_equal(wide.ca_coords, tight.ca_coords)


class TestCandidateCullIsExact:
    """The cull replaces a 710-point clash query with a 1-point one when it cannot matter.

    It is only sound because every candidate for a residue sits *exactly* one bond length from a
    single centre. These tests pin that invariant and the identity of the output, since a wrong
    centre would silently let clashing candidates through rather than fail loudly.
    """

    def test_every_candidate_sits_one_bond_from_the_reported_centre(self) -> None:
        walk = SelfAvoidingWalk()
        plan = _WalkPlan.build(
            IDRRequest(
                sequence="G" * 12,
                n_residues=12,
                target_end_to_end=flory_end_to_end(12),
                n_anchor_xyz=ORIGIN,
                c_anchor_xyz=np.array([20.0, 0.0, 0.0]),
            ),
            0.2,
            np.random.default_rng(0),
        )
        rng = np.random.default_rng(1)
        coords = np.full((1, 12, 3), np.nan)
        live = np.array([0])
        for index in range(plan.n_grown):
            candidates, _, centres = walk._candidates_for(plan, coords, live, index, rng)
            distances = np.linalg.norm(candidates[0] - centres[0], axis=1)
            assert np.allclose(distances, CA_CA_BOND_LENGTH, atol=1e-9)
            coords[0, index] = candidates[0, 0]

    def test_a_clear_row_and_a_queried_row_agree_on_the_clash_predicate(self) -> None:
        rng = np.random.default_rng(0)
        obstacles = rng.uniform(-30.0, 30.0, size=(800, 3))
        tree = cKDTree(obstacles)
        centres = rng.uniform(-30.0, 30.0, size=(40, 3))
        directions = rng.normal(size=(40, 200, 3))
        directions /= np.linalg.norm(directions, axis=2, keepdims=True)
        candidates = centres[:, None, :] + CA_CA_BOND_LENGTH * directions

        culled = SelfAvoidingWalk._nearest_obstacle_distance(candidates, tree, centres)
        exact = SelfAvoidingWalk._nearest_obstacle_distance(candidates, tree, None)
        # Distances may differ (a culled row reports inf), the decision may not.
        assert np.array_equal(culled >= CA_CLASH_DISTANCE, exact >= CA_CLASH_DISTANCE)

    def test_a_culled_row_is_only_ever_one_that_could_not_clash(self) -> None:
        rng = np.random.default_rng(5)
        obstacles = rng.uniform(-30.0, 30.0, size=(600, 3))
        tree = cKDTree(obstacles)
        centres = rng.uniform(-30.0, 30.0, size=(60, 3))
        directions = rng.normal(size=(60, 150, 3))
        directions /= np.linalg.norm(directions, axis=2, keepdims=True)
        candidates = centres[:, None, :] + CA_CA_BOND_LENGTH * directions

        culled = SelfAvoidingWalk._nearest_obstacle_distance(candidates, tree, centres)
        looked_up = SelfAvoidingWalk._nearest_obstacle_distance(candidates, tree, None)
        # The true distances, from the tree directly. (This used to compare against the
        # method's own un-culled answer; that answer is now cut off at the clash distance
        # too, so it can no longer serve as the truth.)
        true = tree.query(candidates.reshape(-1, 3))[0].reshape(60, 150)
        skipped = np.all(np.isinf(culled), axis=1) & np.any(looked_up < np.inf, axis=1)
        assert not skipped.any()
        whole_rows = np.all(np.isinf(culled), axis=1)
        assert whole_rows.any(), "the fixture should exercise the cull at least once"
        assert np.all(true[whole_rows] >= CA_CLASH_DISTANCE)
        # Whatever is cut off -- by the cull or by the bound on the lookup -- the decision the
        # caller takes is the one the true distance gives, and a finite answer is the truth.
        for answer in (culled, looked_up):
            assert np.array_equal(answer >= CA_CLASH_DISTANCE, true >= CA_CLASH_DISTANCE)
            finite = np.isfinite(answer)
            assert finite.any() and np.array_equal(answer[finite], true[finite])

    def test_a_candidate_already_rejected_is_not_looked_up(self) -> None:
        rng = np.random.default_rng(6)
        tree = cKDTree(rng.uniform(-12.0, 12.0, size=(900, 3)))
        centres = rng.uniform(-8.0, 8.0, size=(5, 3))
        directions = rng.normal(size=(5, 80, 3))
        directions /= np.linalg.norm(directions, axis=2, keepdims=True)
        candidates = centres[:, None, :] + CA_CA_BOND_LENGTH * directions
        wanted = rng.random((5, 80)) < 0.4
        everything = SelfAvoidingWalk._nearest_obstacle_distance(candidates, tree, centres)
        some = SelfAvoidingWalk._nearest_obstacle_distance(candidates, tree, centres, wanted)
        assert np.array_equal(some[wanted], everything[wanted])
        assert np.all(np.isinf(some[~wanted]))
        assert np.any(everything[~wanted] < CA_CLASH_DISTANCE)

    def test_a_non_finite_centre_falls_back_to_querying_the_row(self) -> None:
        rng = np.random.default_rng(7)
        obstacles = rng.uniform(-10.0, 10.0, size=(200, 3))
        tree = cKDTree(obstacles)
        candidates = rng.uniform(-10.0, 10.0, size=(2, 30, 3))
        centres = np.array([[np.nan, np.nan, np.nan], [0.0, 0.0, 0.0]])
        culled = SelfAvoidingWalk._nearest_obstacle_distance(candidates, tree, centres)
        exact = SelfAvoidingWalk._nearest_obstacle_distance(candidates, tree, None)
        assert np.allclose(culled[0], exact[0])

    @pytest.mark.parametrize("n_residues", [12, 40])
    def test_output_is_unchanged_by_how_far_the_obstacles_sit(self, n_residues: int) -> None:
        # Obstacles hugging the region exercise the queried path; the same obstacles pushed
        # away exercise the culled path. Neither may differ from building with none at all.
        for seed in range(3):
            _, bare = build(n_residues, seed=seed, n_anchor=ORIGIN)
            _, far = build(
                n_residues,
                seed=seed,
                n_anchor=ORIGIN,
                obstacles=np.array([[0.0, 0.0, 900.0]]),
            )
            assert np.array_equal(bare.ca_coords, far.ca_coords)


# ---------------------------------------------------------------------------
# Hitting the target dimension
# ---------------------------------------------------------------------------


class TestTargetDimension:
    @pytest.mark.parametrize("n_residues", [10, 25, 60, 120])
    def test_tail_lands_within_tolerance_of_the_target(self, n_residues: int) -> None:
        request, result = build(n_residues, seed=n_residues, n_anchor=ORIGIN)
        achieved = float(result.end_to_end_distances[0])
        tolerance = max(0.1 * request.target_end_to_end, CA_CA_BOND_LENGTH)
        assert abs(achieved - request.target_end_to_end) <= tolerance

    def test_free_region_lands_within_tolerance_of_the_target(self) -> None:
        request, result = build(50, seed=21)
        tolerance = max(0.1 * request.target_end_to_end, CA_CA_BOND_LENGTH)
        assert abs(float(result.end_to_end_distances[0]) - request.target_end_to_end) <= tolerance

    def test_free_region_starts_at_the_origin(self) -> None:
        # Documented behaviour: with no anchor there is no frame, so the region is built at
        # the origin for the orchestrator to place.
        _, result = build(20, seed=22)
        assert np.allclose(result.ca_coords[0, 0], 0.0)

    def test_radius_of_gyration_tracks_the_ideal_chain_relation(self) -> None:
        # Re / Rg is sqrt(6) for an ideal chain and slightly larger for a self-avoiding
        # one, so Rg should sit just below sqrt(mean(Re ** 2) / 6) -- not far below it,
        # which would mean a collapsed blob, and not above, which would mean a rod.
        _, result = build(80, seed=23, n_anchor=ORIGIN, n_conformations=8)
        ideal = float(np.sqrt(np.mean(result.end_to_end_distances**2) / 6.0))
        measured = float(np.mean(result.radii_of_gyration))
        assert 0.80 * ideal <= measured <= 1.05 * ideal

    def test_interior_region_reports_what_the_anchors_dictate(self) -> None:
        # An interior region's end-to-end distance is set by its anchors, not by the
        # target. The result reports the achieved value so a caller can say so.
        separation = 100.0
        _, result = build(
            40, seed=24, n_anchor=ORIGIN, c_anchor=np.array([separation, 0, 0]), target=30.0
        )
        achieved = float(result.end_to_end_distances[0])
        assert abs(achieved - separation) < 3 * CA_CA_BOND_LENGTH


# ---------------------------------------------------------------------------
# Multiple conformations
# ---------------------------------------------------------------------------


class TestConformerBatches:
    def test_many_conformations(self) -> None:
        # The old code raised ValueError at a reshape for any value above 1, which killed
        # the multi-model pseudo-trajectory feature outright.
        _, result = build(20, seed=31, n_anchor=ORIGIN, n_conformations=9)
        assert result.ca_coords.shape == (9, 20, 3)
        assert result.all_successful
        assert result.success.dtype == np.bool_

    def test_conformers_are_distinct(self) -> None:
        _, result = build(20, seed=32, n_anchor=ORIGIN, n_conformations=5)
        for first in range(5):
            for second in range(first + 1, 5):
                assert not np.allclose(result.ca_coords[first], result.ca_coords[second])

    def test_batching_does_not_change_the_contract(self) -> None:
        # Exercise the chunking path: seven conformers in batches of two.
        _, result = build(
            18,
            seed=33,
            n_anchor=ORIGIN,
            c_anchor=np.array([25.0, 0, 0]),
            n_conformations=7,
            engine=SelfAvoidingWalk(batch_size=2),
        )
        assert result.n_successful == 7
        for coords in result.ca_coords:
            trace = full_trace(coords, ORIGIN, np.array([25.0, 0, 0]))
            assert np.abs(bond_lengths(trace) - CA_CA_BOND_LENGTH).max() < 1e-9

    def test_repeated_seeds_reproduce_exactly(self) -> None:
        first = build(25, seed=34, n_anchor=ORIGIN, n_conformations=3)[1]
        second = build(25, seed=34, n_anchor=ORIGIN, n_conformations=3)[1]
        assert np.array_equal(first.ca_coords, second.ca_coords)

    def test_different_seeds_differ(self) -> None:
        first = build(25, seed=35, n_anchor=ORIGIN)[1]
        second = build(25, seed=36, n_anchor=ORIGIN)[1]
        assert not np.allclose(first.ca_coords, second.ca_coords)


# ---------------------------------------------------------------------------
# Obstacles
# ---------------------------------------------------------------------------


def sphere_of_obstacles(centre: np.ndarray, radius: float, spacing: float = 1.5) -> np.ndarray:
    """Return a dense ball of points, standing in for an already-placed folded domain."""
    axis = np.arange(-radius, radius + spacing / 2, spacing)
    grid = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1).reshape(-1, 3)
    grid = grid[np.linalg.norm(grid, axis=1) <= radius]
    return grid + centre


class TestObstacles:
    def test_walk_routes_around_an_obstacle(self) -> None:
        obstacles = sphere_of_obstacles(np.array([20.0, 0.0, 0.0]), 8.0)
        _, result = build(
            45, seed=41, n_anchor=ORIGIN, c_anchor=np.array([40.0, 0, 0]), obstacles=obstacles
        )
        closest = float(
            np.min(np.linalg.norm(result.ca_coords[0][:, None, :] - obstacles[None, :, :], axis=2))
        )
        assert closest >= CA_CLASH_DISTANCE

    def test_a_gap_too_narrow_is_never_squeezed_through(self) -> None:
        # A wall whose gaps are too narrow for the clash distance. The engine used to be
        # allowed to squeeze through at a relaxed threshold provided it reported one; the
        # relaxation ladder is gone, so the only acceptable outcomes are a refusal or a path
        # that clears the wall at the full distance. There is no third branch to assert.
        wall = np.stack(
            np.meshgrid(
                np.array([18.0]), np.arange(-30, 30, 2.6), np.arange(-30, 30, 2.6), indexing="ij"
            ),
            axis=-1,
        ).reshape(-1, 3)
        try:
            _, result = build(
                40, seed=42, n_anchor=ORIGIN, c_anchor=np.array([36.0, 0, 0]), obstacles=wall
            )
        except ExhaustedAttemptsError:
            return
        closest = float(
            np.min(np.linalg.norm(result.ca_coords[0][:, None, :] - wall[None, :, :], axis=2))
        )
        assert closest >= CA_CLASH_DISTANCE

    def test_non_finite_obstacles_are_rejected(self) -> None:
        with pytest.raises(GeometryError, match="non-finite"):
            build(10, n_anchor=ORIGIN, obstacles=np.array([[np.nan, 0.0, 0.0]]))

    def test_wrongly_shaped_obstacles_are_rejected(self) -> None:
        with pytest.raises(GeometryError, match=r"shape \(n, 3\)"):
            build(10, n_anchor=ORIGIN, obstacles=np.zeros((4, 2)))

    def test_empty_obstacle_array_is_the_same_as_none(self) -> None:
        with_empty = build(20, seed=43, n_anchor=ORIGIN, obstacles=np.zeros((0, 3)))[1]
        with_none = build(20, seed=43, n_anchor=ORIGIN)[1]
        assert np.array_equal(with_empty.ca_coords, with_none.ca_coords)

    def test_free_region_refuses_an_occupied_origin(self) -> None:
        with pytest.raises(GeometryError, match="own frame starting at the origin"):
            build(10, obstacles=np.zeros((1, 3)))


# ---------------------------------------------------------------------------
# Failure is loud
# ---------------------------------------------------------------------------


class TestFailureIsLoud:
    def test_anchors_further_apart_than_the_chain_can_span(self) -> None:
        with pytest.raises(GeometryError, match="Cannot bridge anchors"):
            build(5, n_anchor=ORIGIN, c_anchor=np.array([100.0, 0, 0]))

    def test_anchors_too_close_for_the_angle_window(self) -> None:
        with pytest.raises(GeometryError, match="cannot double back"):
            build(1, n_anchor=ORIGIN, c_anchor=np.array([3.0, 0, 0]), target=3.8)

    def test_target_beyond_the_contour_length(self) -> None:
        with pytest.raises(UnsatisfiableTargetError) as info:
            build(10, n_anchor=ORIGIN, target=500.0)
        assert info.value.target == pytest.approx(500.0)
        assert info.value.achievable is not None

    def test_target_below_what_the_angle_window_allows(self) -> None:
        with pytest.raises(UnsatisfiableTargetError, match="cannot be that compact"):
            build(3, n_anchor=ORIGIN, target=0.5)

    def test_a_region_with_no_room_raises_rather_than_returning_zeros(self) -> None:
        # Bury the anchor in a solid block of obstacles finer than the loosest rung of the
        # relaxation ladder, so no candidate can be placed at any threshold.
        block = sphere_of_obstacles(ORIGIN, 9.0, spacing=1.4)
        block = block[np.linalg.norm(block - ORIGIN, axis=1) > 1.0]
        with pytest.raises(ExhaustedAttemptsError) as info:
            build(8, n_anchor=ORIGIN, obstacles=block)
        assert info.value.attempts == MAX_ATTEMPTS_PER_REGION

    def test_partial_batches_are_refused_by_default(self) -> None:
        # require_all is the default because a caller asking for ten models and silently
        # receiving seven is exactly the class of surprise this rewrite removes.
        assert SelfAvoidingWalk().require_all is True

    @staticmethod
    def _closure_batch() -> IDRRequest:
        """Return 24 conformers of a 12-residue hairpin; given one attempt, only some close.

        The anchors are 6 A apart with their outer residues pointing away from each other, so
        the chain has to leave, turn round and come back without touching itself. MEASURED at
        seeds 0 to 4: 14, 14, 11, 15 and 17 of 24 close in one round. (This used to be a 20 A
        bridge, of which a third failed per round; that was the closure kink, and with it
        gone all 24 close at seed 0.)
        """
        return IDRRequest(
            "G" * 12,
            12,
            20.0,
            n_anchor_xyz=ORIGIN,
            c_anchor_xyz=np.array([6.0, 0.0, 0.0]),
            n_anchor_prev_xyz=np.array([-CA_CA_BOND_LENGTH, 0.0, 0.0]),
            c_anchor_next_xyz=np.array([6.0 + CA_CA_BOND_LENGTH, 0.0, 0.0]),
            n_conformations=24,
        )

    def test_a_partial_batch_error_is_true_for_a_reader_with_no_python_api(self) -> None:
        # `dodo sequence --n-models 10` prints this message, and used to be told to "Pass
        # require_all=False", an option the command line does not have. The message now says
        # what happened -- nothing was returned, and why -- and names the Python-only way to
        # get the partial batch as Python-only.
        with pytest.raises(ExhaustedAttemptsError) as info:
            SelfAvoidingWalk(max_attempts=1).generate(
                self._closure_batch(), None, np.random.default_rng(0)
            )
        message = str(info.value)
        assert "built only" in message and "of 24 requested conformer(s)" in message
        assert "Pass require_all" not in message
        assert "None of them is returned" in message
        assert "From Python, an engine constructed with require_all=False" in message

    def test_what_that_message_says_about_require_all_is_so(self) -> None:
        # The same request, same seed, with the option the message names: the conformers that
        # were built come back, flagged, and the ones that were not are NaN.
        result = SelfAvoidingWalk(max_attempts=1, require_all=False).generate(
            self._closure_batch(), None, np.random.default_rng(0)
        )
        assert 0 < result.n_successful < 24
        assert np.all(np.isfinite(result.ca_coords[result.success]))
        assert np.all(np.isnan(result.ca_coords[~result.success]))

    def test_no_result_ever_contains_the_origin_placeholder_rows(self) -> None:
        _, result = build(30, seed=51, n_anchor=ORIGIN, n_conformations=4)
        # The old failure signature: rows of exact (0, 0, 0). The N-anchor here *is* the
        # origin, so a generated residue landing on it would be indistinguishable from the
        # old placeholder -- and is impossible, because it would be a coincident atom.
        assert not np.any(np.all(result.ca_coords == 0.0, axis=2))
        assert np.all(np.isfinite(result.ca_coords))


# ---------------------------------------------------------------------------
# "Cannot be that compact" gives the reason that is actually true
#
# Confirmed defect: the error said, for every length, that "the first and last CA are more
# than 2 residues apart, so they cannot approach closer than X A without overlapping". For a
# 2-residue region the ends are one residue apart and bonded (X = 3.81); for a 3-residue region
# they are two apart and held off by the pseudo-angle window (X = 5.43). Only from 4 residues
# up is the stated reason the real one.
# ---------------------------------------------------------------------------


class TestTooCompactIsExplainedCorrectly:
    @staticmethod
    def _refusal(n_residues: int) -> tuple[str, float]:
        """Return the error text for a hopelessly compact request, and the distance it names."""
        with pytest.raises(UnsatisfiableTargetError, match="cannot be that compact") as info:
            build(n_residues, target=0.5 * min_reach(n_residues - 1))
        text = str(info.value)
        # The reason is the sentence after the colon; it quotes its limit to two decimals.
        reason = text.split("cannot be that compact:")[1]
        stated = float(re.search(r"(\d+\.\d\d) A", reason).group(1))
        assert info.value.achievable == pytest.approx(stated, abs=0.005)
        return reason, stated

    @staticmethod
    def _built(n_residues: int, target: float, seeds: int = 40) -> list[np.ndarray]:
        """Return conformers of a free region of this length, built at a compact target."""
        conformers = []
        for seed in range(seeds):
            try:
                _, result = build(n_residues, seed=seed, target=target)
            except ExhaustedAttemptsError:
                continue
            conformers.append(result.ca_coords[0])
        assert conformers, "no conformer was built, so the geometry below was not checked"
        return conformers

    def test_two_residues_are_bonded(self) -> None:
        reason, stated = self._refusal(2)
        assert "bonded to each other" in reason
        assert "residues apart" not in reason and "pseudo-angle" not in reason
        # The geometry the sentence describes: one bond, one possible distance.
        for coords in self._built(2, CA_CA_BOND_LENGTH):
            assert np.linalg.norm(coords[1] - coords[0]) == pytest.approx(stated, abs=0.005)

    def test_three_residues_are_held_apart_by_the_pseudo_angle(self) -> None:
        reason, stated = self._refusal(3)
        assert f"cannot go below {BACKBONE_ANGLE_MIN:.0f} degrees" in reason
        assert "residues apart" not in reason and "overlapping" not in reason
        # The limit quoted is the one the quoted angle gives: 2 b sin(angle / 2).
        from_the_angle = 2.0 * CA_CA_BOND_LENGTH * np.sin(np.radians(BACKBONE_ANGLE_MIN) / 2.0)
        assert stated == pytest.approx(from_the_angle, abs=0.005)
        # And real conformers obey it: the angle at the middle residue never goes below the
        # window, so the ends never come closer than the stated distance -- though they do get
        # within a few hundredths of an Angstrom of it, so it is the limit and not just a bound.
        spans = []
        for coords in self._built(3, 1.02 * from_the_angle):
            assert pseudo_angles(coords)[0] >= BACKBONE_ANGLE_MIN - 1e-6
            spans.append(float(np.linalg.norm(coords[2] - coords[0])))
        assert min(spans) >= stated - 0.005
        assert min(spans) <= stated + 0.1

    def test_four_residues_are_held_apart_by_their_two_pseudo_angles(self) -> None:
        # Three bonds. This used to be explained, and bounded, by the clash distance; the two
        # angles between the bonds hold the ends further apart than that. See
        # TestTheSmallestSpanIsTheTrueOne.
        reason, stated = self._refusal(4)
        assert "3 bonds apart" in reason
        assert f"able to go below {BACKBONE_ANGLE_MIN:.0f} degrees" in reason
        assert "overlapping" not in reason and "bonded to each other" not in reason
        from_the_angles = CA_CA_BOND_LENGTH * (1.0 - 2.0 * np.cos(np.radians(BACKBONE_ANGLE_MIN)))
        assert stated == pytest.approx(from_the_angles, abs=0.005)
        assert stated > CA_CLASH_DISTANCE + 0.7
        spans = []
        for coords in self._built(4, from_the_angles):
            assert pseudo_angles(coords).min() >= BACKBONE_ANGLE_MIN - 1e-6
            spans.append(float(np.linalg.norm(coords[3] - coords[0])))
        assert min(spans) >= stated - 0.005

    @pytest.mark.parametrize("n_residues", [5, 6])
    def test_longer_regions_are_held_apart_by_their_size(self, n_residues: int) -> None:
        reason, stated = self._refusal(n_residues)
        # The ends are n - 1 residues apart, and the sentence has to say that number.
        assert f"are {n_residues - 1} residues apart along the chain" in reason
        assert n_residues - 1 > CLASH_EXCLUDE_WITHIN_RESIDUES
        assert f"more than the {CLASH_EXCLUDE_WITHIN_RESIDUES} within which" in reason
        assert "bonded to each other" not in reason and "pseudo-angle" not in reason
        assert stated == pytest.approx(CA_CLASH_DISTANCE, abs=0.005)
        # Real conformers, built as compact as this length allows, keep their ends at least
        # that far apart.
        for coords in self._built(n_residues, 4.3):
            assert np.linalg.norm(coords[-1] - coords[0]) >= stated - 0.005

    @pytest.mark.parametrize("n_residues", [2, 3, 4, 5])
    def test_the_sentence_never_claims_a_separation_the_region_does_not_have(
        self, n_residues: int
    ) -> None:
        # The old text said "more than 2 residues apart" for every length.
        reason, _ = self._refusal(n_residues)
        claimed = re.search(r"are (\d+) residues apart", reason)
        if claimed is not None:
            assert int(claimed.group(1)) == n_residues - 1
        assert "more than 2 residues apart" not in reason


# ---------------------------------------------------------------------------
# Small regions and edge cases
# ---------------------------------------------------------------------------


class TestSmallRegions:
    def test_single_residue_between_two_anchors(self) -> None:
        c_anchor = np.array([6.5, 0.0, 0.0])
        _, result = build(1, seed=61, n_anchor=ORIGIN, c_anchor=c_anchor, target=6.5)
        position = result.ca_coords[0, 0]
        assert float(np.linalg.norm(position - ORIGIN)) == pytest.approx(
            CA_CA_BOND_LENGTH, abs=1e-9
        )
        assert float(np.linalg.norm(position - c_anchor)) == pytest.approx(
            CA_CA_BOND_LENGTH, abs=1e-9
        )

    def test_single_residue_tail(self) -> None:
        _, result = build(1, seed=62, n_anchor=ORIGIN, target=CA_CA_BOND_LENGTH)
        assert result.all_successful
        assert np.isnan(result.end_to_end_distances[0])

    def test_two_residue_interior_region(self) -> None:
        c_anchor = np.array([9.0, 1.0, 0.0])
        request, result = build(2, seed=63, n_anchor=ORIGIN, c_anchor=c_anchor, target=4.0)
        trace = full_trace(result.ca_coords[0], request.n_anchor_xyz, request.c_anchor_xyz)
        assert np.abs(bond_lengths(trace) - CA_CA_BOND_LENGTH).max() < 1e-9
        angles = pseudo_angles(trace)
        assert angles.min() >= BACKBONE_ANGLE_MIN - 1e-6
        assert angles.max() <= BACKBONE_ANGLE_MAX + 1e-6

    def test_minimum_idr_length_builds(self) -> None:
        request, result = build(4, seed=64, n_anchor=ORIGIN, c_anchor=np.array([12.0, 0, 0]))
        assert result.all_successful
        trace = full_trace(result.ca_coords[0], request.n_anchor_xyz, request.c_anchor_xyz)
        assert np.abs(bond_lengths(trace) - CA_CA_BOND_LENGTH).max() < 1e-9


# ---------------------------------------------------------------------------
# Regression (d): the junction pseudo-angle, centred on the anchor itself
#
# Confirmed defect this section exists for: the CA-CA-CA angle centred on an anchor was
# neither constrained during generation nor measured afterwards. Measured over 480
# junctions of interior regions (n = 20/40/50, anchor separations 30-90 A, 20 seeds):
# range 38.62-176.76 deg, 41.2% below BACKBONE_ANGLE_MIN and 3.3% above
# BACKBONE_ANGLE_MAX, and IDRResult.success was True for every one. That is the same
# defect class (47-178 deg) the module docstring claims to fix by construction, merely
# relocated to the seams -- and validate_ca_trace on the spliced trace failed for 171 of
# those 480 conformers while the engine reported success.
# ---------------------------------------------------------------------------


def spliced_trace(
    coords: np.ndarray,
    *,
    n_prev: np.ndarray | None = None,
    n_anchor: np.ndarray | None = None,
    c_anchor: np.ndarray | None = None,
    c_next: np.ndarray | None = None,
) -> np.ndarray:
    """Return the trace a viewer draws once the region is written back into its chain."""
    pieces = [np.asarray(p, dtype=np.float64)[None, :] for p in (n_prev, n_anchor) if p is not None]
    pieces.append(coords)
    pieces.extend(
        np.asarray(p, dtype=np.float64)[None, :] for p in (c_anchor, c_next) if p is not None
    )
    return np.concatenate(pieces, axis=0)


def flanked_interior(
    n_residues: int,
    separation: float,
    *,
    seed: int,
    n_conformations: int = 4,
    with_outer: bool = True,
) -> tuple[dict[str, np.ndarray], np.ndarray]:
    """Build an interior region inside a chain that has residues beyond both anchors.

    Returns the fixed context (the four flanking CA positions) and the conformers. The
    outer residues are placed one bond length from their anchor at a 125 degree
    pseudo-angle, i.e. exactly the geometry a real backbone has there.
    """
    n_anchor = np.zeros(3)
    c_anchor = np.array([separation, 0.0, 0.0])
    lean = CA_CA_BOND_LENGTH * np.array([-np.cos(np.radians(55.0)), np.sin(np.radians(55.0)), 0.0])
    context = {
        "n_anchor": n_anchor,
        "c_anchor": c_anchor,
        "n_prev": n_anchor + lean,
        "c_next": c_anchor - np.array([lean[0], -lean[1], 0.0]),
    }
    request = IDRRequest(
        sequence="G" * n_residues,
        n_residues=n_residues,
        target_end_to_end=flory_end_to_end(n_residues),
        n_anchor_xyz=n_anchor,
        c_anchor_xyz=c_anchor,
        n_anchor_prev_xyz=context["n_prev"] if with_outer else None,
        c_anchor_next_xyz=context["c_next"] if with_outer else None,
        n_conformations=n_conformations,
    )
    result = SelfAvoidingWalk().generate(request, None, np.random.default_rng(seed))
    assert result.all_successful
    return context, result.ca_coords


class TestJunctionAngles:
    @pytest.mark.parametrize(
        ("n_residues", "separation"), [(20, 30.0), (50, 30.0), (40, 90.0), (20, 60.0)]
    )
    def test_junction_angles_are_inside_the_window(
        self, n_residues: int, separation: float
    ) -> None:
        # The angle centred on the N-anchor is (residue before the anchor, anchor, first
        # generated residue); on the C-anchor it is (last generated, anchor, residue
        # after). Both are angles of the output structure, so both must be in the window.
        for seed in range(6):
            context, conformers = flanked_interior(n_residues, separation, seed=seed)
            for coords in conformers:
                angles = pseudo_angles(spliced_trace(coords, **context))
                junctions = np.array([angles[0], angles[-1]])
                assert junctions.min() >= BACKBONE_ANGLE_MIN - 1e-6
                assert junctions.max() <= BACKBONE_ANGLE_MAX + 1e-6

    def test_spliced_trace_passes_the_package_wide_gate(self) -> None:
        # The region is written into a real chain, not consumed in isolation, so the gate
        # that matters is the one applied to the assembled trace -- including its
        # non-bonded steric check.
        from dodo.geometry.metrics import validate_ca_trace

        for seed in range(10):
            context, conformers = flanked_interior(30, 40.0, seed=seed, n_conformations=2)
            for coords in conformers:
                report = validate_ca_trace(spliced_trace(coords, **context))
                assert report.ok, report.describe()

    def test_terminal_tail_junction_is_constrained_too(self) -> None:
        anchor = np.array([2.0, 1.0, -3.0])
        prev = anchor + np.array([-2.2, 3.1, 0.0])
        request = IDRRequest(
            "G" * 25,
            25,
            flory_end_to_end(25),
            n_anchor_xyz=anchor,
            n_anchor_prev_xyz=prev,
            n_conformations=5,
        )
        result = SelfAvoidingWalk().generate(request, None, np.random.default_rng(2))
        for coords in result.ca_coords:
            angles = pseudo_angles(spliced_trace(coords, n_prev=prev, n_anchor=anchor))
            assert angles.min() >= BACKBONE_ANGLE_MIN - 1e-6
            assert angles.max() <= BACKBONE_ANGLE_MAX + 1e-6

    def test_n_terminal_tail_junction_is_constrained_at_its_c_end(self) -> None:
        anchor = np.array([-4.0, 0.0, 1.0])
        following = anchor + np.array([3.0, 2.33, 0.0])
        request = IDRRequest(
            "G" * 18,
            18,
            flory_end_to_end(18),
            c_anchor_xyz=anchor,
            c_anchor_next_xyz=following,
            n_conformations=4,
        )
        result = SelfAvoidingWalk().generate(request, None, np.random.default_rng(4))
        for coords in result.ca_coords:
            angles = pseudo_angles(spliced_trace(coords, c_anchor=anchor, c_next=following))
            assert angles.min() >= BACKBONE_ANGLE_MIN - 1e-6
            assert angles.max() <= BACKBONE_ANGLE_MAX + 1e-6

    def test_single_residue_junction_between_two_flanked_anchors(self) -> None:
        # Both junction angles are centred on anchors and the one generated residue is
        # placed by the analytic closure step, so this is the case where every angle in
        # the trace depends on the closure filter.
        context, conformers = flanked_interior(1, 6.6, seed=8, n_conformations=3)
        for coords in conformers:
            angles = pseudo_angles(spliced_trace(coords, **context))
            assert angles.min() >= BACKBONE_ANGLE_MIN - 1e-6
            assert angles.max() <= BACKBONE_ANGLE_MAX + 1e-6

    def test_missing_flanking_residues_are_reported_not_ignored(self) -> None:
        from dodo.engines.walk import UnconstrainedJunctionWarning

        request = IDRRequest(
            "G" * 12,
            12,
            flory_end_to_end(12),
            n_anchor_xyz=ORIGIN,
            c_anchor_xyz=np.array([20.0, 0.0, 0.0]),
        )
        with pytest.warns(UnconstrainedJunctionWarning, match="junction pseudo-angle") as caught:
            result = SelfAvoidingWalk().generate(request, None, np.random.default_rng(0))
        assert result.unconstrained_junctions == ("n_anchor", "c_anchor")
        # The text is printed by the command line as well as raised to Python callers, so it
        # must not tell the reader to "pass" a keyword the command line does not have. It says
        # what the engine was not given, names the engine-level field for those who can set
        # it, and covers the case a command-line user is actually in: no residue there at all.
        message = str(caught[0].message)
        # dodo.construct.pipeline silences this warning for junctions it knows to be loose by
        # matching exactly this opening; changing it here breaks that filter there.
        assert message.startswith(
            "The junction pseudo-angle centred on n_anchor and c_anchor cannot be"
        )
        assert "Pass " not in message
        assert "IDRRequest.n_anchor_prev_xyz / c_anchor_next_xyz" in message
        assert "Where the chain has no residue there, no such angle exists." in message

    def test_no_warning_when_both_flanking_residues_are_supplied(self) -> None:
        context, _ = flanked_interior(15, 25.0, seed=1, n_conformations=1)
        request = IDRRequest(
            "G" * 15,
            15,
            flory_end_to_end(15),
            n_anchor_xyz=context["n_anchor"],
            c_anchor_xyz=context["c_anchor"],
            n_anchor_prev_xyz=context["n_prev"],
            c_anchor_next_xyz=context["c_next"],
        )
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            result = SelfAvoidingWalk().generate(request, None, np.random.default_rng(1))
        assert result.unconstrained_junctions == ()

    def test_outer_residue_without_its_anchor_is_refused(self) -> None:
        with pytest.raises(EngineError, match="n_anchor_prev_xyz"):
            IDRRequest("GGG", 3, 10.0, n_anchor_prev_xyz=ORIGIN)


# ---------------------------------------------------------------------------
# Hitting -- or refusing -- a compact target
#
# Confirmed defect: compact targets were silently overshot by up to +658% with
# success=True (n=10 target 0.50 A -> Re 3.28-4.21 A; n=50 target 1.00 A -> 3.97-4.78 A),
# because the tolerance was floored at CA_CA_BOND_LENGTH and min_reach(k) returned 0.0
# for k >= 4, making both the pre-flight gate and the post-hoc audit unreachable.
# ---------------------------------------------------------------------------


class TestCompactTargets:
    @pytest.mark.parametrize(
        ("n_residues", "target"), [(10, 0.5), (50, 1.0), (20, 2.0), (200, 2.0), (10, 2.5)]
    )
    def test_a_target_below_the_steric_floor_raises(self, n_residues: int, target: float) -> None:
        # Two CA atoms three or more residues apart cannot be closer than
        # CA_CLASH_DISTANCE, so no residue count can produce these end-to-end distances.
        # The engine's own docstring promises UnsatisfiableTargetError here.
        with pytest.raises(UnsatisfiableTargetError):
            build(n_residues, target=target, n_anchor=ORIGIN, n_conformations=5)

    @pytest.mark.parametrize(
        ("n_residues", "target"), [(200, 5.0), (10, 3.5), (50, 6.0), (20, 5.0), (100, 10.0)]
    )
    def test_a_target_just_above_the_floor_is_hit_or_refused(
        self, n_residues: int, target: float
    ) -> None:
        # These are physically possible -- a long chain can bring its two ends together --
        # so the engine must either build them accurately or refuse. What it must not do is
        # what it used to: return 4 A for a 0.5 A request with success=True.
        try:
            _, result = build(n_residues, seed=5, target=target, n_anchor=ORIGIN, n_conformations=6)
        except UnsatisfiableTargetError:
            return
        achieved = result.end_to_end_distances[result.success]
        # Per conformer, against the ensemble mean the request named: an individual conformer
        # is steered to its own draw, so the ensemble is what carries the requested value.
        assert abs(float(achieved.mean()) - target) <= 0.25 * target
        assert float(achieved.min()) >= CA_CLASH_DISTANCE - 1e-9

    def test_min_reach_never_claims_two_atoms_can_coincide(self) -> None:
        for k in range(3, 40):
            assert min_reach(k) >= CA_CLASH_DISTANCE

    @pytest.mark.parametrize("n_residues", [8, 20, 60])
    def test_a_feasible_compact_target_is_actually_achieved(self, n_residues: int) -> None:
        # Half the Flory estimate: well above the steric floor, so it must be hit rather
        # than overshot. Previously n=10 at half the estimate came out +26% with no
        # warning, because the 3.8 A tolerance floor swallowed the miss.
        target = 0.5 * flory_end_to_end(n_residues)
        _, result = build(
            n_residues, seed=n_residues, n_anchor=ORIGIN, target=target, n_conformations=12
        )
        achieved = result.end_to_end_distances
        assert result.all_successful
        assert abs(float(achieved.mean()) - target) <= 0.1 * target

    def test_tolerance_is_not_floored_at_a_bond_length(self) -> None:
        plan = _WalkPlan.build(
            IDRRequest("G" * 12, 12, 12.0, n_anchor_xyz=ORIGIN), 0.1, np.random.default_rng(0)
        )
        assert plan.tolerance == pytest.approx(1.2)


# ---------------------------------------------------------------------------
# The ensemble: a predicted end-to-end distance is a mean, not a per-conformer pin
#
# Confirmed defect: CV(Re) across a requested batch measured 0.006-0.045 where a matched
# freely-rotating chain gives 0.35-0.48, so 60 models of a 200-residue IDR spanned 1.9 A
# of extension -- one conformation sampled sixty times. Separately, extended targets
# landed deterministically on the corridor floor: mean(Re)/target 0.962-0.966 for
# max_expansion at n = 50/100/200.
# ---------------------------------------------------------------------------

ENSEMBLE_CV_MIN = 0.20
ENSEMBLE_CV_MAX = 0.60


class TestEnsembleStatistics:
    @pytest.mark.parametrize("n_residues", [50, 100])
    @pytest.mark.parametrize("multiplier", [0.7, 1.0, 1.3])
    def test_ensemble_mean_matches_the_target(self, n_residues: int, multiplier: float) -> None:
        target = multiplier * flory_end_to_end(n_residues)
        _, result = build(n_residues, seed=7, n_anchor=ORIGIN, target=target, n_conformations=30)
        assert result.all_successful
        mean = float(result.end_to_end_distances.mean())
        assert abs(mean - target) <= 0.05 * target

    @pytest.mark.parametrize("n_residues", [50, 100, 200])
    def test_ensemble_is_as_wide_as_a_polymer_ensemble(self, n_residues: int) -> None:
        target = flory_end_to_end(n_residues)
        _, result = build(n_residues, seed=11, n_anchor=ORIGIN, target=target, n_conformations=30)
        achieved = result.end_to_end_distances
        cv = float(achieved.std() / achieved.mean())
        assert ENSEMBLE_CV_MIN <= cv <= ENSEMBLE_CV_MAX

    def test_extended_targets_are_not_pinned_to_the_corridor_floor(self) -> None:
        # mean(Re)/target was 0.9627-0.9656 for max_expansion, with every conformer within
        # 1.9 A of lo = target - 0.5 * tolerance. The bias was one-sided and systematic.
        for n_residues in (50, 100):
            target = 2.0 * flory_end_to_end(n_residues)
            _, result = build(
                n_residues, seed=13, n_anchor=ORIGIN, target=target, n_conformations=20
            )
            ratio = float(result.end_to_end_distances.mean()) / target
            assert 0.98 <= ratio <= 1.02

    def test_one_conformation_is_steered_straight_at_the_target(self) -> None:
        # A batch of one has no ensemble to spread, so its target is the requested value
        # exactly: the spread is around the mean, not a licence to miss.
        target = flory_end_to_end(40)
        plan = _WalkPlan.build(
            IDRRequest("G" * 40, 40, target, n_anchor_xyz=ORIGIN), 0.1, np.random.default_rng(0)
        )
        assert plan.targets.shape == (1,)
        assert float(plan.targets[0]) == pytest.approx(target)

    def test_per_conformer_targets_are_drawn_around_the_requested_mean(self) -> None:
        target = flory_end_to_end(100)
        plan = _WalkPlan.build(
            IDRRequest("G" * 100, 100, target, n_anchor_xyz=ORIGIN, n_conformations=200),
            0.1,
            np.random.default_rng(0),
        )
        assert float(plan.targets.mean()) == pytest.approx(target, rel=1e-6)
        cv = float(plan.targets.std() / plan.targets.mean())
        assert ENSEMBLE_CV_MIN <= cv <= ENSEMBLE_CV_MAX
        # Maxwell-Boltzmann-like: no mass at zero, a tail on the high side.
        assert float(plan.targets.min()) > 0.0
        assert float(np.median(plan.targets)) < target

    def test_targets_are_reproducible_from_the_seed(self) -> None:
        first = build(40, seed=99, n_anchor=ORIGIN, n_conformations=8)[1]
        second = build(40, seed=99, n_anchor=ORIGIN, n_conformations=8)[1]
        assert np.array_equal(first.ca_coords, second.ca_coords)


# ---------------------------------------------------------------------------
# Local shape
#
# Confirmed defect: with a flat TARGET_STEERING_WIDTH the radial preference and the
# pseudo-angle preference were sharp at the same time, and a bond direction satisfying both
# has only two solutions -- mirror images across a plane that turns slowly as the chain
# grows. Steered regions therefore came out as flat zig-zags: measured on p300's 583-residue
# terminal region, CA pseudo-dihedrals piled up at 0 and 180 degrees (planar order 0.618
# against 0.05-0.08 for a real coil) and the pseudo-angle mean was dragged to 131 degrees.
#
# Nothing in the suite caught it, and that is the point of these tests. Every existing check
# on a steered region measures a *global* observable -- the end-to-end distance, the ensemble
# CV, the scaling exponent -- and all of them stayed healthy, because each conformer picked a
# different plane. The defect lives in the local geometry, so it needs a local measurement.
# ---------------------------------------------------------------------------


def _pseudo_dihedrals(trace: np.ndarray) -> np.ndarray:
    """CA pseudo-dihedrals in degrees, ``(n - 3,)``."""
    b0 = trace[1:-2] - trace[:-3]
    b1 = trace[2:-1] - trace[1:-2]
    b2 = trace[3:] - trace[2:-1]
    n1 = np.cross(b0, b1)
    n2 = np.cross(b1, b2)
    m1 = np.cross(n1, b1 / np.linalg.norm(b1, axis=1, keepdims=True))
    return np.degrees(np.arctan2(np.sum(m1 * n2, axis=1), np.sum(n1 * n2, axis=1)))


def _planar_order(trace: np.ndarray) -> float:
    """``|<exp(2i * dihedral)>|``: 1.0 for a planar zig-zag, ~0 for free dihedrals.

    Doubling the angle before averaging is what makes this a *planarity* measure rather than
    a trans-content measure: 0 and 180 degrees are both in-plane and both map to the same
    point, so a chain alternating between them scores 1.0 just as a pure all-trans one does.
    That alternation is exactly the artifact, and an unsigned dihedral histogram misses it.
    """
    radians = np.radians(_pseudo_dihedrals(trace))
    return float(np.hypot(np.cos(2 * radians).mean(), np.sin(2 * radians).mean()))


#: Planar order of a freely-rotating chain carrying DODO's own angle distribution, measured
#: over 20 chains at each of n = 50, 120, 300 and 583: 0.127, 0.083, 0.047, 0.035. It falls
#: with length because the average runs over more dihedrals.
#:
#: Two ceilings rather than one, because a single conformer's planar order scatters: measured
#: at n = 120 over eight conformers the mean is 0.105 and the highest single value 0.258, so a
#: bound on the maximum tight enough to be meaningful would be flaky. The mean is the robust
#: statistic and carries the tight bound; the per-conformer bound only has to be tight enough
#: to catch the regression, whose *mean* was 0.46-0.62.
MAX_MEAN_PLANAR_ORDER = 0.20
MAX_ANY_PLANAR_ORDER = 0.40


class TestSteeredRegionsAreNotPlanar:
    @pytest.mark.parametrize("n_residues", [120, 300])
    def test_dihedrals_are_not_pinned_to_the_plane(self, n_residues: int) -> None:
        # p300's real terminal regions sit at 0.085-0.126 of the geometric reach, which is
        # where the artifact was worst; the predicted dimension lands in that band.
        target = flory_end_to_end(n_residues)
        _, result = build(n_residues, seed=5, n_anchor=ORIGIN, target=target, n_conformations=8)
        assert result.all_successful
        orders = np.array([_planar_order(trace) for trace in result.ca_coords])
        assert orders.mean() < MAX_MEAN_PLANAR_ORDER, (
            f"mean planar order {orders.mean():.3f} at n={n_residues}: the steered walk is "
            f"laying the chain out in a plane again. A real coil scores under 0.13 at this "
            f"length and the flat-width regression scored 0.46-0.60."
        )
        assert orders.max() < MAX_ANY_PLANAR_ORDER, (
            f"one conformer reached planar order {orders.max():.3f} at n={n_residues}, past "
            f"anything per-conformer scatter explains."
        )

    @pytest.mark.parametrize("n_residues", [120, 300])
    def test_dihedrals_avoid_the_perpendicular_hole(self, n_residues: int) -> None:
        # The sharper signature, and the one a summary statistic can hide: the two-solution
        # collapse does not merely favour 0 and 180, it *empties* +-90, because those are the
        # dihedrals that carry the chain out of the plane. Measured on the regression, the
        # +-60-to-120 band held 6% of dihedrals against 33% for a uniform distribution.
        target = flory_end_to_end(n_residues)
        _, result = build(n_residues, seed=6, n_anchor=ORIGIN, target=target, n_conformations=8)
        assert result.all_successful
        dihedrals = np.concatenate([_pseudo_dihedrals(t) for t in result.ca_coords])
        magnitude = np.abs(dihedrals)
        occupancy = float(((magnitude >= 60.0) & (magnitude <= 120.0)).mean())
        assert occupancy > 0.20, (
            f"only {occupancy:.1%} of pseudo-dihedrals are within 30 degrees of "
            f"perpendicular (uniform would be 33%); the out-of-plane directions are being "
            f"starved."
        )

    def test_the_angle_distribution_is_not_dragged_extended(self) -> None:
        # Same cause, separate symptom: rings with a larger cone radius sweep a wider range of
        # distances, so a sharp radial filter over-selects them and the realized pseudo-angle
        # mean rises. Measured at 131 deg on the regression against the 125 deg DODO samples.
        target = flory_end_to_end(200)
        _, result = build(200, seed=7, n_anchor=ORIGIN, target=target, n_conformations=8)
        assert result.all_successful
        angles = np.concatenate([np.degrees(_pseudo_angles(trace)) for trace in result.ca_coords])
        assert abs(float(angles.mean()) - BACKBONE_ANGLE_MEAN) < 3.0

    def test_closure_regions_were_never_affected(self) -> None:
        # The control. A region pinned between two anchors is not steered to a distance from
        # its first residue at all, so it never had the defect and must not acquire one from
        # any future change to the steered path. TestClosingRegionsAreNotPlanar looks at
        # closing regions properly.
        far = np.array([120.0, 0.0, 0.0])
        _, result = build(
            120, seed=8, n_anchor=ORIGIN, c_anchor=far, target=120.0, n_conformations=6
        )
        assert result.all_successful
        assert np.mean([_planar_order(trace) for trace in result.ca_coords]) < MAX_MEAN_PLANAR_ORDER


class TestClosingRegionsAreNotPlanar:
    """A closing region is weighted at every step too; it must not go flat the way steered ones did.

    The August defect came from two sharp preferences leaving two mirror-image choices per
    step, and no global statistic saw it. A closing region is now weighted at every residue by
    the density of landing on its far anchor, so the same local measures are applied to it.
    MEASURED against the reference ensembles (9 loops of 12 to 100 residues at 0.2 to 0.8 of
    their reach, 4000 conformers): planar order per region 0.246 / 0.181 / 0.139 / 0.088 at 12
    / 24 / 40 / 100 residues in the reference and within 0.003 of that guided (the value for
    free dihedrals is ``sqrt(pi / 4m)`` for ``m`` of them: 0.246 at 13); dihedrals within 30
    degrees of perpendicular 30.9-33.8% in the reference, 30.5-33.8% guided; zig-zag share
    13.8-28.0% against 13.6-28.1%, rising with tension in both. The schedule this replaced was
    the one with a local defect: across conformers, the dihedral next to the closure had a
    planar order of 0.11 to 0.31 where the reference has at most 0.09.
    """

    # (residues, anchor separation); fractions of reach 0.27, 0.78, 0.51, 0.86, 0.29.
    LOOPS = ((12, 13.0), (12, 38.0), (30, 60.0), (30, 100.0), (100, 110.0))

    @staticmethod
    def dihedrals(n_residues: int, separation: float) -> np.ndarray:
        """Pseudo-dihedrals in radians, ``(n_built, n_residues + 1)``, outer residues included."""
        request, result = bridge(n_residues, separation, n_conformations=400, seed=5)
        assert result.n_successful >= 390
        rows = []
        for coords in result.successful_coords:
            trace = np.concatenate(
                [
                    request.n_anchor_prev_xyz[None],
                    request.n_anchor_xyz[None],
                    coords,
                    request.c_anchor_xyz[None],
                    request.c_anchor_next_xyz[None],
                ]
            )
            rows.append(np.radians(_pseudo_dihedrals(trace)))
        return np.array(rows)

    @pytest.mark.parametrize(("n_residues", "separation"), LOOPS)
    def test_planar_order_is_that_of_free_dihedrals(
        self, n_residues: int, separation: float
    ) -> None:
        # MEASURED on these loops: 0.249, 0.247, 0.148, 0.182, 0.085, against a free-dihedral
        # value of 0.246, 0.246, 0.159, 0.159, 0.088. (The stretched 30-residue loop is above
        # it in the reference too: tension favours the extended dihedrals.)
        rotated = np.exp(2j * self.dihedrals(n_residues, separation))
        per_region = np.abs(rotated.mean(axis=1))
        free = np.sqrt(np.pi / (4 * rotated.shape[1]))
        assert per_region.mean() < 1.25 * free

    @pytest.mark.parametrize(("n_residues", "separation"), LOOPS)
    def test_no_position_along_the_loop_prefers_the_plane(
        self, n_residues: int, separation: float
    ) -> None:
        # The same measure taken across conformers at each position, which is where a defect
        # confined to a few residues shows. MEASURED, largest over positions at 400
        # conformers: 0.14, 0.13, 0.11, 0.16, 0.13 guided (sampling noise at this size); under
        # the schedule 0.22, 0.20, 0.27, 0.38, 0.24, always at the last or second-to-last
        # dihedral.
        rotated = np.exp(2j * self.dihedrals(n_residues, separation))
        assert np.abs(rotated.mean(axis=0)).max() < 0.20

    @pytest.mark.parametrize(("n_residues", "separation"), LOOPS)
    def test_the_perpendicular_band_is_not_starved(
        self, n_residues: int, separation: float
    ) -> None:
        # Uniform dihedrals put 33.3% within 30 degrees of perpendicular; the flat-zig-zag
        # defect left 6%. MEASURED here: 32.5, 32.2, 33.9, 28.6, 33.2%.
        magnitude = np.abs(np.degrees(self.dihedrals(n_residues, separation)))
        assert ((magnitude >= 60.0) & (magnitude <= 120.0)).mean() > 0.27

    @pytest.mark.parametrize(("n_residues", "separation"), LOOPS)
    def test_the_zig_zag_share_is_what_tension_explains(
        self, n_residues: int, separation: float
    ) -> None:
        # Share of dihedrals within 30 degrees of trans; 16.7% if uniform. MEASURED: 13.3,
        # 25.3, 18.4, 31.0, 17.3%. The two stretched loops are above uniform and should be --
        # the reference is at 27-28% at 0.8 of reach -- so the ceiling depends on the tension.
        magnitude = np.abs(np.degrees(self.dihedrals(n_residues, separation)))
        taut = separation > 0.7 * max_reach(n_residues + 1)
        assert (magnitude > 150.0).mean() < (0.35 if taut else 0.22)


class TestCompactDrawsInAMultiModelEnsemble:
    """The width cap keys on the region, not on one conformer's draw.

    Confirmed defect, and it only appeared at ``n_models > 1``. The pipeline draws a
    per-model end-to-end target for every terminal region and then calls the engine once per
    model with ``n_conformations=1``, so from inside the engine a compact draw is
    indistinguishable from a genuinely small region. The cap -- a fraction of the target,
    there to stop short regions paying accuracy for a benefit they cannot get -- therefore
    handed compact draws a near-floor width and they came out flat while their siblings did
    not. Measured on p300's 583-residue tail at twenty models: the two most compact draws
    (27.9 and 72.1 A against a mean of 186) scored 0.474 and 0.132, the other eighteen
    0.011-0.082, and width against planar order correlated at -0.96.

    Isolating width from target settles which one is responsible. Holding the target at 27.9 A
    and forcing the width by hand, planar order runs 0.476 / 0.144 / 0.055 / 0.034 at widths
    0.56 / 1.20 / 2.23 / 4.00 while the achieved ratio stays at 0.9935-1.0448. It is the
    width, and widening it costs the compact conformer essentially nothing.
    """

    def test_the_cap_reads_the_region_mean_not_the_conformer_draw(self) -> None:
        span, mean = 582, 186.0
        compact = np.array([[27.9]])
        from_mean = float(_target_steering_width(compact, span, mean)[0, 0])
        from_draw = float(_target_steering_width(compact, span, 27.9)[0, 0])
        assert from_draw == pytest.approx(0.02 * 27.9, rel=1e-6), (
            "capping on the draw is what produced the flat conformer; this documents it"
        )
        assert from_mean > 2.0, (
            f"a compact draw from a 186 A ensemble got width {from_mean:.2f}; the region is "
            f"583 residues long and its width must not collapse because one draw was compact"
        )

    def test_a_compact_draw_from_a_long_ensemble_is_not_planar(self) -> None:
        n = 400
        mean = flory_end_to_end(n)
        # 0.15 * mean is exactly the low clip dodo.construct.pipeline applies to its own draws,
        # so this is the most compact conformer the multi-model path can actually ask for.
        request = IDRRequest(
            sequence="G" * n,
            n_residues=n,
            target_end_to_end=0.15 * mean,
            n_anchor_xyz=ORIGIN,
            ensemble_mean_end_to_end=mean,
            n_conformations=6,
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = SelfAvoidingWalk().generate(request, None, np.random.default_rng(4))
        assert result.all_successful
        orders = np.array([_planar_order(trace) for trace in result.ca_coords])
        assert orders.mean() < MAX_MEAN_PLANAR_ORDER, (
            f"mean planar order {orders.mean():.3f} for the most compact draw a multi-model "
            f"run can produce; the regression scored 0.474 here."
        )
        assert orders.max() < MAX_ANY_PLANAR_ORDER

    def test_the_default_is_the_target_itself(self) -> None:
        # Left unset, the two are the same number, which is correct whenever the engine does
        # its own spreading -- then target_end_to_end already is the mean.
        target = flory_end_to_end(80)
        plan = _WalkPlan.build(
            IDRRequest("G" * 80, 80, target, n_anchor_xyz=ORIGIN),
            0.1,
            np.random.default_rng(0),
        )
        assert plan.mean_target == pytest.approx(target)


def _pseudo_angles(trace: np.ndarray) -> np.ndarray:
    """CA-CA-CA pseudo-angles in radians, ``(n - 2,)``."""
    first = trace[:-2] - trace[1:-1]
    second = trace[2:] - trace[1:-1]
    cosine = np.sum(first * second, axis=1) / (
        np.linalg.norm(first, axis=1) * np.linalg.norm(second, axis=1)
    )
    return np.arccos(np.clip(cosine, -1.0, 1.0))


# ---------------------------------------------------------------------------
# Nothing is relaxed
#
# Confirmed defect: _validate_conformer compared the measured closest non-bonded contact
# against the loosest rung the conformer had used rather than against CA_CLASH_DISTANCE,
# so the clash check could never reject what the ladder allowed. Interior regions with
# two flanking CAs in the obstacle set relaxed to 2.5-2.8 A and were returned successful.
# The ladder (3.20 -> 2.80 -> 2.50 -> 2.00 A) has since been removed outright; these tests
# hold the engine to the one threshold that is left.
# ---------------------------------------------------------------------------


class TestClashRelaxation:
    def test_with_no_obstacles_every_contact_clears_the_full_distance(self) -> None:
        # This used to assert that the result's ``relaxed_to`` was None. The field went with
        # the ladder; what it stood for is measured directly instead.
        for target_multiplier in (0.4, 1.0):
            request, result = build(
                60,
                seed=17,
                n_anchor=ORIGIN,
                target=target_multiplier * flory_end_to_end(60),
                n_conformations=10,
            )
            assert result.all_successful
            for coords in result.ca_coords:
                trace = full_trace(coords, request.n_anchor_xyz, None)
                assert closest_non_bonded(trace) >= CA_CLASH_DISTANCE

    def test_the_regions_own_trace_is_never_relaxed(self) -> None:
        # Even where relaxation is legitimate -- squeezing past a placed domain -- the
        # region's own CA trace, anchors and flanking residues included, is held to
        # CA_CLASH_DISTANCE. Relaxing that is not a concession, it is an overlap.
        wall = np.stack(
            np.meshgrid(
                np.array([18.0]), np.arange(-30, 30, 2.6), np.arange(-30, 30, 2.6), indexing="ij"
            ),
            axis=-1,
        ).reshape(-1, 3)
        try:
            request, result = build(
                40, seed=42, n_anchor=ORIGIN, c_anchor=np.array([36.0, 0, 0]), obstacles=wall
            )
        except ExhaustedAttemptsError:
            return
        for coords in result.successful_coords:
            trace = full_trace(coords, request.n_anchor_xyz, request.c_anchor_xyz)
            assert closest_non_bonded(trace) >= CA_CLASH_DISTANCE

    def test_obstacles_are_cleared_at_the_full_clash_distance(self) -> None:
        # The flanking CAs of a real chain, handed in as obstacles as well as through the
        # request -- the input that used to drive the engine down its relaxation ladder to
        # 2.5-2.8 A. With no ladder, every conformer it returns clears them at the full
        # distance and nothing is reported as relaxed.
        context, _ = flanked_interior(20, 30.0, seed=0, n_conformations=1)
        obstacles = np.vstack([context["n_prev"], context["c_next"]])
        request = IDRRequest(
            "G" * 20,
            20,
            flory_end_to_end(20),
            n_anchor_xyz=context["n_anchor"],
            c_anchor_xyz=context["c_anchor"],
            n_anchor_prev_xyz=context["n_prev"],
            c_anchor_next_xyz=context["c_next"],
            n_conformations=6,
        )
        result = SelfAvoidingWalk().generate(request, obstacles, np.random.default_rng(0))
        for coords in result.successful_coords:
            clearance = float(
                np.min(np.linalg.norm(coords[:, None, :] - obstacles[None, :, :], axis=2))
            )
            assert clearance >= CA_CLASH_DISTANCE
        assert result.n_successful > 0


# ---------------------------------------------------------------------------
# Impossible anchors are diagnosed at plan time
#
# Confirmed defect: min_reach(k) == 0.0 for k >= 4 made the "anchors too tight"
# GeometryError unreachable, so two anchors at the same coordinate -- two distinct
# residues on top of each other, an impossible input -- burned all 40 attempt rounds and
# then raised ExhaustedAttemptsError, blaming the attempt budget.
# ---------------------------------------------------------------------------


class TestImpossibleAnchors:
    @pytest.mark.parametrize("separation", [0.0, 1.0, 2.5])
    @pytest.mark.parametrize("n_residues", [5, 20])
    def test_anchors_too_close_are_refused_immediately(
        self, separation: float, n_residues: int
    ) -> None:
        with pytest.raises(GeometryError, match=r"double back|apart"):
            build(
                n_residues,
                n_anchor=ORIGIN,
                c_anchor=np.array([separation, 0.0, 0.0]),
                target=20.0,
                n_conformations=2,
            )

    def test_flanking_residues_that_clash_with_each_other_are_input_error(self) -> None:
        # Two fixed CAs the caller supplied, closer than two carbons can sit. The engine
        # cannot fix that by sampling, so it must not spend the attempt budget pretending.
        with pytest.raises(GeometryError, match="fixed"):
            request = IDRRequest(
                "G" * 6,
                6,
                20.0,
                n_anchor_xyz=ORIGIN,
                c_anchor_xyz=np.array([21.0, 0.0, 0.0]),
                n_anchor_prev_xyz=np.array([-3.8, 0.0, 0.0]),
                c_anchor_next_xyz=np.array([-3.8, 1.0, 0.0]),
            )
            SelfAvoidingWalk().generate(request, None, np.random.default_rng(0))


# ---------------------------------------------------------------------------
# The final audit is a real criterion, not an arithmetic ritual
#
# Confirmed defects: the end-to-end audit reused a tolerance floored at CA_CA_BOND_LENGTH,
# the same floored number the generator steered by, so it could never reject what the
# generator's corridor had allowed; and the clash audit compared against the loosest
# relaxation rung the conformer had used rather than against CA_CLASH_DISTANCE.
# ---------------------------------------------------------------------------


def plan_for(n_residues: int, target: float, *, n_anchor: np.ndarray | None = ORIGIN) -> _WalkPlan:
    """Return a resolved plan for a tail region, for testing the audit directly."""
    return _WalkPlan.build(
        IDRRequest("G" * n_residues, n_residues, target, n_anchor_xyz=n_anchor),
        0.1,
        np.random.default_rng(0),
    )


def zigzag(n_residues: int, angle: float = 125.0) -> np.ndarray:
    """Return a planar zig-zag CA trace with exact bonds and a constant pseudo-angle."""
    half = np.radians(angle) / 2.0
    coords = np.zeros((n_residues, 3))
    coords[:, 0] = CA_CA_BOND_LENGTH * np.sin(half) * np.arange(n_residues)
    coords[1::2, 1] = CA_CA_BOND_LENGTH * np.cos(half)
    return coords


class TestFinalAudit:
    def test_a_miss_smaller_than_a_bond_length_is_still_a_miss(self) -> None:
        # A valid 5-residue zig-zag spanning 10.84 A, offered against an 8.00 A target. The
        # miss is 2.84 A: larger than the 0.80 A tolerance the request implies, smaller than
        # the CA_CA_BOND_LENGTH floor the old audit applied -- so the old audit accepted it,
        # and that is exactly how a 10-residue region asked for 8.43 A returned 12.14 A with
        # success=True.
        coords = zigzag(5, angle=91.0)
        achieved = float(np.linalg.norm(coords[-1] - coords[0]))
        assert abs(achieved - 8.0) < CA_CA_BOND_LENGTH  # the old floor would have swallowed it
        plan = plan_for(5, 8.0, n_anchor=None)
        problem = _validate_conformer(coords, plan, 8.0, float("inf"))
        assert problem is not None
        assert "misses this conformer's" in problem
        # The same conformer against a target it actually meets is accepted.
        assert _validate_conformer(coords, plan, achieved, float("inf")) is None

    def test_an_internal_clash_the_old_ladder_allowed_is_rejected(self) -> None:
        # Found by random search over cone-generated traces: every bond is exactly one bond
        # length and every pseudo-angle is inside the window (measured 97-131 degrees), yet
        # residues 3 and 8 sit 0.66 bond lengths apart. The old audit compared that against
        # the loosest rung the conformer had used, so at 2.00 A it reported this as clean --
        # the clash check could not reject what the relaxation ladder had allowed.
        #
        # The search ran at whatever CA_CA_BOND_LENGTH was then, so the trace is rescaled
        # onto whatever it is now rather than carrying a fixed bond length in its literals: a
        # uniform scale leaves every pseudo-angle untouched, and the one contact that makes
        # this fixture a fixture scales with it.
        found = np.array(
            [
                [0.0000, 0.0000, 0.0000],
                [-0.5437, -2.9466, -2.3371],
                [1.9568, -5.6236, -3.3476],
                [-0.1202, -7.1716, -6.1278],
                [0.8624, -5.9305, -9.5823],
                [2.2451, -8.1633, -12.3287],
                [0.6214, -11.5207, -11.5993],
                [-0.9614, -11.1228, -8.1676],
                [0.2904, -9.3792, -5.0318],
            ]
        )
        coords = found * (CA_CA_BOND_LENGTH / float(np.median(bond_lengths(found))))
        assert np.allclose(bond_lengths(coords), CA_CA_BOND_LENGTH, atol=1e-3)
        angles = pseudo_angles(coords)
        assert angles.min() >= BACKBONE_ANGLE_MIN and angles.max() <= BACKBONE_ANGLE_MAX
        # The premise: the contact is closer than CA_CLASH_DISTANCE, so it is a clash, but it
        # is *further* apart than the loosest rung the removed ladder had -- which is what made
        # the two behaviours distinguishable at all. A contact below that rung would have been
        # rejected even by the audit this test replaced.
        loosest_rung_of_the_removed_ladder = 2.00
        contact = closest_non_bonded(coords)
        assert loosest_rung_of_the_removed_ladder < contact < CA_CLASH_DISTANCE
        target = float(np.linalg.norm(coords[-1] - coords[0]))
        plan = plan_for(9, target, n_anchor=None)
        problem = _validate_conformer(coords, plan, target, float("inf"))
        assert problem is not None, f"accepted a {contact:.3f} A contact"
        assert "clash distance" in problem

    def test_obstacle_clearance_is_audited_against_the_clash_distance(self) -> None:
        coords = zigzag(8)
        plan = plan_for(8, float(np.linalg.norm(coords[-1] - coords[0])), n_anchor=None)
        target = float(np.linalg.norm(coords[-1] - coords[0]))
        # Clean at the clash distance, and exactly on it.
        assert _validate_conformer(coords, plan, target, 3.5) is None
        assert _validate_conformer(coords, plan, target, CA_CLASH_DISTANCE) is None
        # A measured clearance below it is a failure, not a footnote.
        problem = _validate_conformer(coords, plan, target, 2.9)
        assert problem is not None and "already-placed atom" in problem


# ---------------------------------------------------------------------------
# A conformer is held to what was asked for
#
# Confirmed defect: a target is admitted when some reachable distance lies within tolerance of
# it, which lets in targets up to 10% beyond the geometric reach or inside the steric floor.
# The walk cannot steer there, so the per-conformer target was clipped into the steerable range
# -- and the finished conformer was then audited against the CLIPPED value. Measured, all with
# success=True: 12.1% short of a request at 1.09 of the reach, and 18.4% over a request at 0.92
# of the floor.
#
# Second confirmed defect, found while fixing the first: sample_end_to_end_targets promised
# targets "whose mean is target" and did not always deliver. When the mean had to come down it
# refused to move samples sitting on the ceiling, so if those were the only ones above the
# floor the mean stayed where clipping had left it -- up to 22% off for a 3-residue region.
# ---------------------------------------------------------------------------


def steerable_range(n_residues: int) -> tuple[float, float]:
    """Return the end-to-end range the engine will steer a free region of this length toward."""
    low = min_reach(n_residues - 1)
    return low, max(low, MAX_TARGET_EXTENSION_FRACTION * max_reach(n_residues - 1))


class TestHeldToTheRequest:
    @pytest.mark.parametrize("n_residues", [20, 60])
    def test_a_target_the_engine_cannot_come_within_tolerance_of_is_a_failure(
        self, n_residues: int
    ) -> None:
        # 1.09 of the reach is admitted (1.09 * 0.9 < 1), but the walk steers to 0.98 of the
        # reach at most and lands ~11-12% short. That used to be returned as a success.
        target = 1.09 * max_reach(n_residues - 1)
        with pytest.raises(ExhaustedAttemptsError, match="misses this conformer's"):
            build(n_residues, target=target)

    @pytest.mark.parametrize("fraction", [0.99, 1.0, 1.05])
    def test_a_target_just_past_the_reach_is_met_within_tolerance_of_itself(
        self, fraction: float
    ) -> None:
        # Still buildable, and still a success -- measured against the request, not a stand-in.
        target = fraction * max_reach(19)
        for seed in range(5):
            _, result = build(20, seed=seed, target=target)
            achieved = float(result.end_to_end_distances[0])
            assert abs(achieved - target) <= END_TO_END_TOLERANCE_FRACTION * target

    def test_a_target_inside_the_steric_floor_is_met_within_tolerance_of_itself(self) -> None:
        # Three residues cannot bring their ends closer than 5.43 A. A request for 5.00 A is
        # admitted (5.43 is within 10% of it) and used to come back as far out as 5.92 A.
        target = 0.92 * min_reach(2)
        built = 0
        for seed in range(30):
            try:
                _, result = build(3, seed=seed, target=target)
            except ExhaustedAttemptsError:
                continue
            built += 1
            achieved = float(result.end_to_end_distances[0])
            assert abs(achieved - target) <= END_TO_END_TOLERANCE_FRACTION * target
        assert built > 0

    def test_every_success_is_within_tolerance_of_the_request(self) -> None:
        # The contract, swept: for any admitted single-conformer request, success implies the
        # achieved distance is within tolerance of the distance requested.
        rng = np.random.default_rng(20261221)
        engine = SelfAvoidingWalk(max_attempts=4)
        outside_range = 0
        for seed in range(250):
            n = int(rng.choice([2, 3, 4, 5, 8, 15, 30]))
            floor, ceiling = min_reach(n - 1), max_reach(n - 1)
            target = float(rng.uniform(0.9 * floor, 1.11 * ceiling))
            low, high = steerable_range(n)
            try:
                _, result = build(n, seed=seed, target=target, engine=engine)
            except (ExhaustedAttemptsError, UnsatisfiableTargetError):
                continue
            outside_range += not low <= target <= high
            achieved = float(result.end_to_end_distances[0])
            assert abs(achieved - target) <= END_TO_END_TOLERANCE_FRACTION * target + 1e-9
        assert outside_range > 5, "the sweep never built a request outside the steerable range"

    def test_a_batch_answers_to_the_requested_mean(self) -> None:
        # Ten conformers asked for a mean 5% past the reach are all steered to the ceiling;
        # their achieved mean must still be within tolerance of what was asked.
        target = 1.05 * max_reach(29)
        _, result = build(30, seed=3, target=target, n_conformations=10)
        mean = float(result.end_to_end_distances.mean())
        assert abs(mean - target) <= END_TO_END_TOLERANCE_FRACTION * target

    def test_inside_the_steerable_range_the_audit_target_is_the_steering_target(self) -> None:
        # The same array object, not an equal one: nothing about an ordinary request changed.
        for n, target, k in (
            (40, 30.0, 1),
            (40, 30.0, 12),
            (5, 14.0, 6),
            (2, CA_CA_BOND_LENGTH, 3),
        ):
            request = IDRRequest("G" * n, n, target, n_conformations=k)
            plan = _WalkPlan.build(request, 0.1, np.random.default_rng(0))
            assert plan.held_to is plan.targets

    def test_outside_it_the_audit_target_is_the_request(self) -> None:
        low, high = steerable_range(20)
        above = _WalkPlan.build(
            IDRRequest("G" * 20, 20, 1.05 * max_reach(19)), 0.1, np.random.default_rng(0)
        )
        assert above.targets[0] == pytest.approx(high)
        assert above.held_to[0] == pytest.approx(1.05 * max_reach(19))
        below = _WalkPlan.build(IDRRequest("G" * 20, 20, 0.95 * low), 0.1, np.random.default_rng(0))
        assert below.targets[0] == pytest.approx(low)
        assert below.held_to[0] == pytest.approx(0.95 * low)

    def test_the_helper_shifts_by_exactly_the_part_of_the_mean_that_was_clipped(self) -> None:
        clipped = np.array([70.0, 70.0, 70.0])
        held = _targets_to_hold_to(clipped, 75.0)
        assert np.allclose(held, 75.0)
        restored = np.array([10.0, 20.0, 30.0])
        assert _targets_to_hold_to(restored, 20.0) is restored
        # Rounding in a restored mean is not a clip.
        assert _targets_to_hold_to(restored, 20.0 * (1.0 + 1e-13)) is restored


class TestTargetSamplerRestoresTheMean:
    def test_the_mean_is_the_request_anywhere_in_the_feasible_range(self) -> None:
        rng = np.random.default_rng(0)
        for n in (3, 4, 5, 8, 20, 200):
            low, high = steerable_range(n)
            for fraction in (0.0, 0.05, 0.2, 0.5, 0.8, 1.0):
                target = low + fraction * (high - low)
                for k in (1, 2, 3, 5, 20):
                    for _ in range(40):
                        targets = sample_end_to_end_targets(target, k, rng, low=low, high=high)
                        assert targets.shape == (k,)
                        assert np.all(targets >= low) and np.all(targets <= high)
                        assert float(targets.mean()) == pytest.approx(target, rel=1e-12)

    def test_samples_on_the_ceiling_can_be_brought_back_down(self) -> None:
        # The narrowest case there is: two samples in a range a quarter the width of their
        # spread, asked for a mean just above the floor. One clips up to the floor and the
        # other up against the ceiling, the mean is then too high, and the only sample that
        # can lower it is the one on the ceiling.
        low, high, target = 5.0, 7.0, 5.2
        stranded = 0
        for seed in range(200):
            targets = sample_end_to_end_targets(
                target, 2, np.random.default_rng(seed), low=low, high=high
            )
            stranded += abs(float(targets.mean()) - target) > 1e-9
        assert stranded == 0

    def test_a_request_outside_the_range_ends_on_the_nearer_bound(self) -> None:
        above = sample_end_to_end_targets(9.0, 6, np.random.default_rng(1), low=5.0, high=7.0)
        assert np.allclose(above, 7.0)
        below = sample_end_to_end_targets(4.0, 6, np.random.default_rng(1), low=5.0, high=7.0)
        assert np.allclose(below, 5.0)


# ---------------------------------------------------------------------------
# The result says what each conformer was held to
#
# The per-conformer targets existed only inside the engine's private plan, so the pipeline
# recovered them by re-running that plan against a copy of the generator. They are part of what
# a result means -- success is judged against them -- and the result now carries them.
# ---------------------------------------------------------------------------


class TestResultCarriesWhatItWasHeldTo:
    def test_one_conformer_is_held_to_the_request(self) -> None:
        _, result = build(40, seed=2, n_anchor=ORIGIN, target=33.0)
        assert result.held_to_end_to_end is not None
        assert result.held_to_end_to_end.shape == (1,)
        assert result.held_to_end_to_end[0] == pytest.approx(33.0, rel=1e-12)
        achieved = float(result.end_to_end_distances[0])
        assert abs(achieved - 33.0) <= END_TO_END_TOLERANCE_FRACTION * 33.0

    @pytest.mark.parametrize("kind", ["free", "c-terminal-tail", "n-terminal-tail"])
    def test_a_batch_is_held_to_its_own_draws_and_their_mean_is_the_request(
        self, kind: str
    ) -> None:
        anchors = {
            "free": {},
            "c-terminal-tail": {"n_anchor": ORIGIN},
            "n-terminal-tail": {"c_anchor": ORIGIN},
        }[kind]
        request, result = build(50, seed=9, target=40.0, n_conformations=12, **anchors)
        held = result.held_to_end_to_end
        assert held is not None and held.shape == (12,)
        assert float(held.mean()) == pytest.approx(40.0, rel=1e-9)
        assert held.std() > 5.0, "a batch is spread around its target, not copied"
        # Success means: within tolerance of the conformer's OWN entry, in conformer order.
        achieved = result.end_to_end_distances
        assert np.all(np.abs(achieved - held) <= END_TO_END_TOLERANCE_FRACTION * held)
        # And they are exactly the draws the plan made from this seed -- the numbers the
        # pipeline used to reconstruct by re-running the plan on a copy of the generator.
        plan = _WalkPlan.build(request, END_TO_END_TOLERANCE_FRACTION, np.random.default_rng(9))
        assert np.array_equal(held, plan.held_to)

    def test_a_failed_conformer_still_says_what_it_was_asked_for(self) -> None:
        # 1.07 of the reach: the walk can only steer to 0.98 of it, so each conformer has to
        # land in the top of its scatter to be within tolerance of the request, and with one
        # attempt about half of them do.
        asked = 1.07 * max_reach(29)
        result = SelfAvoidingWalk(max_attempts=1, require_all=False).generate(
            IDRRequest("G" * 30, 30, asked, n_conformations=40), None, np.random.default_rng(0)
        )
        assert 0 < result.n_successful < 40
        held = result.held_to_end_to_end
        assert held is not None and np.all(np.isfinite(held))
        assert np.allclose(held, asked)
        assert np.all(np.isnan(result.ca_coords[~result.success]))

    def test_an_interior_region_is_held_to_no_distance(self) -> None:
        _, result = build(
            20, seed=4, n_anchor=ORIGIN, c_anchor=np.array([25.0, 0.0, 0.0]), n_conformations=3
        )
        assert result.held_to_end_to_end is not None
        assert np.all(np.isnan(result.held_to_end_to_end))

    def test_a_single_residue_is_held_to_no_distance(self) -> None:
        _, result = build(1, seed=4, n_anchor=ORIGIN, target=5.0)
        assert result.held_to_end_to_end is not None
        assert np.all(np.isnan(result.held_to_end_to_end))

    def test_the_array_is_the_results_own(self) -> None:
        _, result = build(30, seed=1, target=25.0, n_conformations=4)
        held = result.held_to_end_to_end
        assert held is not None
        before = held.copy()
        held[:] = 0.0  # a caller scribbling on its result must not reach engine state
        _, again = build(30, seed=1, target=25.0, n_conformations=4)
        assert again.held_to_end_to_end is not None
        assert np.array_equal(again.held_to_end_to_end, before)

    def test_it_is_optional_and_shape_checked(self) -> None:
        coords = np.zeros((2, 4, 3))
        flags = np.array([True, True])
        assert IDRResult(coords, flags, "test", 1).held_to_end_to_end is None
        kept = IDRResult(coords, flags, "test", 1, held_to_end_to_end=np.array([7, 8]))
        assert kept.held_to_end_to_end is not None
        assert kept.held_to_end_to_end.dtype == np.float64
        with pytest.raises(EngineError, match="one entry per conformation"):
            IDRResult(coords, flags, "test", 1, held_to_end_to_end=np.zeros(3))
        partial = IDRResult.from_batch(
            coords, np.array([True, False]), "test", 1, held_to_end_to_end=np.array([7.0, 8.0])
        )
        assert partial.held_to_end_to_end is not None
        assert partial.held_to_end_to_end.tolist() == [7.0, 8.0]


# ---------------------------------------------------------------------------
# The audit measures against the fixed residues where they are
#
# Confirmed defect: the residue beyond an anchor was spliced into the audited trace as a copy
# moved to exactly one ideal bond length from the anchor, so that the input's own bond could
# not be reported as a violation. Growth had avoided the residue's REAL position. When the two
# differ -- a cis-proline neighbour sits near 2.9 A -- the audit rejected conformers for
# clashing with a point nothing occupies: 9.9% of finished conformers at 2.90 A.
# ---------------------------------------------------------------------------


def tail_with_neighbour_at(distance: float, n_residues: int = 12) -> tuple[IDRRequest, np.ndarray]:
    """Return a C-terminal tail request whose anchor has its neighbour ``distance`` A away.

    Also returns the point one ideal bond length out along the same direction: where the audit
    used to pretend the neighbour was.
    """
    neighbour = np.array([-distance, 0.0, 0.0])
    request = IDRRequest(
        "G" * n_residues, n_residues, 9.0, n_anchor_xyz=ORIGIN, n_anchor_prev_xyz=neighbour
    )
    return request, np.array([-CA_CA_BOND_LENGTH, 0.0, 0.0])


def audit_of(request: IDRRequest, coords: np.ndarray) -> str | None:
    """Audit a hand-made conformer of ``request`` with no obstacles and its own span as target."""
    plan = _WalkPlan.build(request, 0.1, np.random.default_rng(0))
    target = float(np.linalg.norm(coords[-1] - coords[0]))
    return _validate_conformer(coords, plan, target, float("inf"))


class TestAuditUsesTheRealNeighbour:
    @pytest.mark.parametrize("distance", [2.9, 4.8])
    def test_conformers_near_where_the_neighbour_is_not_are_kept(self, distance: float) -> None:
        # A compact tail folds back near its own junction often enough that, in 300 seeds, some
        # conformers come within the clash distance of the phantom position while staying clear
        # of the real one. They are valid and must be returned; the old audit discarded them.
        request, phantom = tail_with_neighbour_at(distance)
        engine = SelfAvoidingWalk(max_attempts=1, require_all=False)
        kept_near_the_phantom = 0
        for seed in range(300):
            try:
                result = engine.generate(request, None, np.random.default_rng(seed))
            except ExhaustedAttemptsError:
                continue
            coords = result.ca_coords[0]
            real_gap = float(np.linalg.norm(coords[1:] - request.n_anchor_prev_xyz, axis=1).min())
            assert real_gap >= CA_CLASH_DISTANCE
            phantom_gap = float(np.linalg.norm(coords[1:] - phantom, axis=1).min())
            kept_near_the_phantom += phantom_gap < CA_CLASH_DISTANCE
        assert kept_near_the_phantom > 0

    def test_a_contact_with_the_real_neighbour_is_reported(self) -> None:
        # Neighbour at 4.8 A; residue 5 planted 3.0 A beyond it, which is 3.99 A from the
        # phantom at 3.81 A. Only an audit that looks at the real position sees the clash.
        request, phantom = tail_with_neighbour_at(4.8)
        coords = zigzag(12) + np.array([CA_CA_BOND_LENGTH, 0.0, 0.0])
        coords[5] = request.n_anchor_prev_xyz + np.array([-3.0, 0.0, 0.0])
        assert np.linalg.norm(coords[5] - phantom) > CA_CLASH_DISTANCE
        problem = audit_of(request, coords)
        assert problem is not None
        assert "residues -2 and 5 are 3.000 A apart" in problem

    def test_no_contact_is_reported_with_a_position_nothing_occupies(self) -> None:
        # Neighbour at 2.9 A; residue 5 planted 3.3 A beyond it -- clear of it, but 2.39 A from
        # the phantom at 3.81 A, which is what the old audit reported.
        request, phantom = tail_with_neighbour_at(2.9)
        coords = zigzag(12) + np.array([CA_CA_BOND_LENGTH, 0.0, 0.0])
        coords[5] = request.n_anchor_prev_xyz + np.array([-3.3, 0.0, 0.0])
        assert np.linalg.norm(coords[5] - phantom) < CA_CLASH_DISTANCE
        problem = audit_of(request, coords)
        # Planting the residue broke the bonds either side of it, so there is a problem to
        # report -- but not this one.
        assert problem is not None and "residues -2 and" not in problem

    def test_the_inputs_own_bond_is_not_held_against_the_region(self) -> None:
        # A valid zig-zag continued from an anchor whose neighbour is 2.9 A away, in the
        # direction that keeps the junction angle at 125 degrees.
        chain = zigzag(14)
        anchor, ideal_neighbour, region = chain[1], chain[0], chain[2:]
        neighbour = anchor + (ideal_neighbour - anchor) * (2.9 / CA_CA_BOND_LENGTH)
        request = IDRRequest("G" * 12, 12, 9.0, n_anchor_xyz=anchor, n_anchor_prev_xyz=neighbour)
        assert audit_of(request, region) is None

    def test_a_bond_the_engine_made_is_still_held_to_tolerance(self) -> None:
        chain = zigzag(14)
        anchor, ideal_neighbour, region = chain[1], chain[0], chain[2:].copy()
        neighbour = anchor + (ideal_neighbour - anchor) * (2.9 / CA_CA_BOND_LENGTH)
        request = IDRRequest("G" * 12, 12, 9.0, n_anchor_xyz=anchor, n_anchor_prev_xyz=neighbour)
        # Stretch the junction bond itself, anchor to residue 0: one end is the engine's.
        stretched = region + (region[0] - anchor) * 0.2
        problem = audit_of(request, stretched)
        assert problem is not None and "residues -1-0: CA-CA bond" in problem
        # And a bond inside the region.
        broken = region.copy()
        broken[6:] += [1.0, 0.0, 0.0]
        problem = audit_of(request, broken)
        assert problem is not None and "residues 5-6: CA-CA bond" in problem

    def test_only_the_bonds_between_fixed_residues_are_exempt(self) -> None:
        both = _WalkPlan.build(
            IDRRequest(
                "G" * 6,
                6,
                12.0,
                n_anchor_xyz=ORIGIN,
                c_anchor_xyz=np.array([12.0, 0.0, 0.0]),
                n_anchor_prev_xyz=OUTER,
                c_anchor_next_xyz=np.array([12.0 + CA_CA_BOND_LENGTH, 0.0, 0.0]),
            ),
            0.1,
            np.random.default_rng(0),
        )
        assert _given_bonds(both) == {-2, 6}
        tail_without_neighbour = plan_for(6, 10.0)
        assert _given_bonds(tail_without_neighbour) == set()
        free = plan_for(6, 10.0, n_anchor=None)
        assert _given_bonds(free) == set()


# ---------------------------------------------------------------------------
# The obstacle set and the anchor residues
#
# base.py used to warn that leaving the anchor residues' own atoms in the obstacle set
# would "make every physically valid junction register as a clash", driving regions into
# the relaxation ladder or into ExhaustedAttemptsError. Measured, it costs no builds at
# all -- but it does make a chemically unremarkable 2.9 A CA-to-carbonyl approach consume a
# rung and be reported as relaxed geometry. This test is that measurement, so neither the
# docstring nor the reader has to guess.
# ---------------------------------------------------------------------------


class TestAnchorAtomsInTheObstacleSet:
    # Plausible N, CA, C, O for both anchor residues of an interior region spanning 40 A.
    ANCHOR_ATOMS = np.array(
        [
            [-1.2, 0.9, 0.3],
            [0.0, 0.0, 0.0],
            [1.4, 0.6, -0.2],
            [1.6, 1.8, -0.1],
            [38.8, 0.9, 0.3],
            [40.0, 0.0, 0.0],
            [41.4, 0.6, -0.2],
            [41.6, 1.8, -0.1],
        ]
    )

    @pytest.mark.parametrize("seed", [2, 5, 71])
    def test_including_them_costs_no_builds(self, seed: int) -> None:
        c_anchor = np.array([40.0, 0.0, 0.0])
        kwargs = {"n_anchor": ORIGIN, "c_anchor": c_anchor, "target": 60.0}
        with_atoms = build(20, seed=seed, obstacles=self.ANCHOR_ATOMS, n_conformations=5, **kwargs)[
            1
        ]
        without = build(20, seed=seed, n_conformations=5, **kwargs)[1]
        # The claim in the name: not one conformer is lost. The anchor's own N, C and O sit
        # ~1.5 A from its CA and the first generated residue is one 3.81 A bond from that CA,
        # so those atoms are inside the clash distance by construction -- and the cost of that
        # is a rung of the ladder (next test), never a build.
        assert with_atoms.n_successful == without.n_successful == 5
        # It is a FALSE positive, and this is what makes that word mean something: the trace
        # the relaxed build produced has no CA-CA contact inside the strict clash distance
        # anywhere, anchors included. It can be told apart from a real squeeze because there
        # is no squeeze in the CA trace at all.
        for coords in with_atoms.ca_coords:
            trace = full_trace(coords, ORIGIN, c_anchor)
            assert closest_non_bonded(trace) >= CA_CLASH_DISTANCE
        # Attempt counts are NOT equal between the two runs, and asserting that they were was
        # over-strong -- it held only for the seeds it was written against. Relaxing a rung
        # admits candidates the strict pass rejected, so the two searches diverge and the
        # restart count moves in either direction: measured over 200 seeds the difference spans
        # -2 to +4 restarts, with no build lost on either side at any seed. What must hold is
        # that neither search spends its restart budget on the difference -- over those 200
        # seeds the worst either side spent was 5 of the MAX_ATTEMPTS_PER_REGION it may spend,
        # so require a quarter of the budget to still be untouched.
        assert 4 * with_atoms.attempts <= MAX_ATTEMPTS_PER_REGION
        assert 4 * without.attempts <= MAX_ATTEMPTS_PER_REGION

    def test_including_them_biases_the_junction_away_from_real_geometry(self) -> None:
        """The real cost of including them, now that there is no ladder to absorb it.

        This test used to assert that including the anchor's own atoms consumed a rung of
        CLASH_RELAXATION_LADDER. That ladder is gone -- it was responsible for 69 of 79 steric
        clashes across the fixture sweep while preventing zero region failures -- so the cost
        moved. It is no longer a spurious relaxation report; it is a distorted junction.

        A residue bonded to the anchor legitimately comes closer to the anchor's backbone than
        the clash distance. Measured over 649,658 sequence-neighbour pairs from the human
        proteome, a CA sits at 2.379 A from the next residue's N at the 0.1st percentile and
        3.280 A at the median -- so the median real junction is INSIDE the 3.20 A clash
        distance. Feeding those atoms to the engine as ordinary obstacles therefore does not
        prevent a defect, it forbids the commonest real geometry.
        """
        kwargs = {"n_anchor": ORIGIN, "c_anchor": np.array([40.0, 0.0, 0.0]), "target": 60.0}
        anchor_backbone = self.ANCHOR_ATOMS[[0, 2, 3]]  # the N-terminal anchor's N, C, O

        def closest_first_ca_to_anchor_backbone(*, obstacles: np.ndarray | None) -> float:
            worst = np.inf
            for seed in (2, 5, 71):
                result = build(20, seed=seed, obstacles=obstacles, n_conformations=5, **kwargs)[1]
                for coords in result.ca_coords:
                    d = np.linalg.norm(anchor_backbone - coords[0], axis=1).min()
                    worst = min(worst, float(d))
            return worst

        excluded = closest_first_ca_to_anchor_backbone(obstacles=None)
        included = closest_first_ca_to_anchor_backbone(obstacles=self.ANCHOR_ATOMS)

        # Included: the engine is forced to hold the whole region off the anchor's backbone.
        assert included >= CA_CLASH_DISTANCE
        # Excluded: it is free to adopt the natural approach, and does.
        assert excluded < CA_CLASH_DISTANCE, (
            f"expected the first CA to approach the anchor backbone naturally, got {excluded:.2f}"
        )


class TestChainClearMask:
    """Lock the vectorized clash cull to the per-conformer KD-tree mask.

    The cull must reproduce, bit for bit, the mask the per-conformer
    ``cKDTree(chain_points).query(...) >= CA_CLASH_DISTANCE`` loop produced -- that is the
    invariant that lets it replace the walk's single hottest inner loop.
    """

    @staticmethod
    def _tree_mask(candidates: np.ndarray, chain_points: np.ndarray) -> np.ndarray:
        """Return the old per-conformer KD-tree clash mask, the reference oracle here."""
        n_live, count, _ = candidates.shape
        nearest = np.full((n_live, count), np.inf)
        if chain_points.shape[1] == 0:
            return nearest >= CA_CLASH_DISTANCE
        for row in range(n_live):
            valid = np.all(np.isfinite(candidates[row]), axis=1)
            if not np.any(valid):
                continue
            found, _ = cKDTree(chain_points[row]).query(candidates[row][valid])
            partial = np.full(count, np.inf)
            partial[valid] = found
            nearest[row] = partial
        return nearest >= CA_CLASH_DISTANCE

    def test_matches_the_kdtree_mask_including_the_clash_boundary(self) -> None:
        rng = np.random.default_rng(7)
        mismatches = 0
        for _ in range(120):
            n_live = int(rng.integers(1, 10))
            count = 355
            n_points = int(rng.integers(1, 50))
            centres = rng.normal(size=(n_live, 3)) * 10.0
            # Candidates exactly one bond length from the apex, as the real caller supplies.
            directions = rng.normal(size=(n_live, count, 3))
            directions /= np.linalg.norm(directions, axis=2, keepdims=True)
            candidates = centres[:, None, :] + CA_CA_BOND_LENGTH * directions
            chain = rng.normal(size=(n_live, n_points, 3)) * 12.0 + centres[:, None, :]
            # Plant a point a hair either side of the clash radius from a real candidate, so
            # the two code paths are forced to agree exactly on the >= boundary.
            for row in range(n_live):
                col = int(rng.integers(0, count))
                unit = rng.normal(size=3)
                unit /= np.linalg.norm(unit)
                offset = CA_CLASH_DISTANCE + rng.normal() * 1e-9
                chain[row, int(rng.integers(0, n_points))] = candidates[row, col] + unit * offset
            expected = self._tree_mask(candidates, chain)
            got = SelfAvoidingWalk._chain_clear_mask(candidates, chain, centres)
            mismatches += int(np.count_nonzero(expected != got))
        assert mismatches == 0

    def test_no_chain_points_is_all_clear(self) -> None:
        candidates = np.zeros((3, 355, 3))
        empty = np.zeros((3, 0, 3))
        assert np.all(SelfAvoidingWalk._chain_clear_mask(candidates, empty, np.zeros((3, 3))))

    def test_missing_centres_is_refused(self) -> None:
        candidates = np.zeros((2, 355, 3))
        chain = np.ones((2, 4, 3))
        with pytest.raises(EngineError, match="candidate centres"):
            SelfAvoidingWalk._chain_clear_mask(candidates, chain, None)


# ---------------------------------------------------------------------------
# Speed-ups that are not allowed to change one bit of output
#
# Each of these replaced work the engine was doing with less work, on the claim that nothing
# observable moves: not a coordinate, not an error message, not the position the caller's
# generator is left at. The claims are tested here; the end-to-end proof -- byte-identical PDB
# files against the pre-change package over five fixtures -- lives with the review artefacts.
# ---------------------------------------------------------------------------


def shell_of_obstacles(centre: np.ndarray, radius: float, n_points: int = 1500) -> np.ndarray:
    """Return points spread evenly over a sphere: an obstacle in every direction at one range."""
    k = np.arange(n_points) + 0.5
    polar = np.arccos(1.0 - 2.0 * k / n_points)
    azimuth = np.pi * (1.0 + 5.0**0.5) * k
    unit = np.stack(
        [np.sin(polar) * np.cos(azimuth), np.sin(polar) * np.sin(azimuth), np.cos(polar)], axis=1
    )
    return np.asarray(centre, dtype=np.float64) + radius * unit


#: Every position one bond length from the origin is under half an Angstrom from one of these,
#: so residue 0 of a region anchored at the origin has nowhere to go.
BLOCKING_SHELL = shell_of_obstacles(ORIGIN, CA_CA_BOND_LENGTH)

#: The residue beyond an anchor at the origin. Supplying it makes residue 0 a junction-cone step.
OUTER = np.array([-CA_CA_BOND_LENGTH, 0.0, 0.0])


def anchored_request(kind: str, n_conformations: int = 1, *, outer: bool = True) -> IDRRequest:
    """Return a 12-residue request anchored at the origin, of the given kind."""
    fields: dict = {
        "sequence": "G" * 12,
        "n_residues": 12,
        "target_end_to_end": 14.0,
        "n_conformations": n_conformations,
    }
    if kind == "n-terminal-tail":
        # Grown outward from its C-anchor, so that is the anchor the origin plays.
        fields["c_anchor_xyz"] = ORIGIN
        if outer:
            fields["c_anchor_next_xyz"] = OUTER
        return IDRRequest(**fields)
    fields["n_anchor_xyz"] = ORIGIN
    if outer:
        fields["n_anchor_prev_xyz"] = OUTER
    if kind == "interior":
        fields["target_end_to_end"] = 20.0
        fields["c_anchor_xyz"] = np.array([20.0, 0.0, 0.0])
        fields["c_anchor_next_xyz"] = np.array([20.0 + CA_CA_BOND_LENGTH, 0.0, 0.0])
    return IDRRequest(**fields)


class _EveryRound(SelfAvoidingWalk):
    """The engine with the blocked-start shortcut switched off: it runs every attempt round."""

    def _grow_batch(self, plan, targets, obstacle_tree, rng):  # type: ignore[no-untyped-def]
        *outcome, _ = super()._grow_batch(plan, targets, obstacle_tree, rng)
        return (*outcome, False)


class TestBlockedStart:
    """A start that provably cannot be placed is diagnosed once, and nothing else changes.

    MEASURED before the change: the pipeline's first pass over every anchored region ran 40
    attempt rounds that each died at residue 0 for the same reason, 5.8% of a default rebuild.
    """

    @staticmethod
    def _count_first_steps(monkeypatch: pytest.MonkeyPatch) -> list[int]:
        calls: list[int] = []
        original = SelfAvoidingWalk._candidates_for

        def counted(self, plan, coords, live, index, rng):  # type: ignore[no-untyped-def]
            if index == 0:
                calls.append(int(live.size))
            return original(self, plan, coords, live, index, rng)

        monkeypatch.setattr(SelfAvoidingWalk, "_candidates_for", counted)
        return calls

    def test_the_blocked_step_is_computed_once_per_batch_not_once_per_attempt(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        n_conformations = 2 * WALK_BATCH_SIZE + 20
        calls = self._count_first_steps(monkeypatch)
        with pytest.raises(ExhaustedAttemptsError):
            SelfAvoidingWalk().generate(
                anchored_request("c-terminal-tail", n_conformations),
                BLOCKING_SHELL,
                np.random.default_rng(0),
            )
        # One evaluation per batch of the first round. Before the shortcut this list had
        # MAX_ATTEMPTS_PER_REGION times as many entries.
        assert calls == [WALK_BATCH_SIZE, WALK_BATCH_SIZE, 20]

    @pytest.mark.parametrize("kind", ["c-terminal-tail", "n-terminal-tail", "interior"])
    @pytest.mark.parametrize(
        "options",
        [{}, {"batch_size": 16, "max_attempts": 7, "require_all": False}],
        ids=["defaults", "small-batches"],
    )
    def test_the_error_and_the_generator_are_what_running_every_round_gives(
        self, kind: str, options: dict
    ) -> None:
        request = anchored_request(kind, 40)
        outcomes = []
        for engine in (SelfAvoidingWalk(**options), _EveryRound(**options)):
            rng = np.random.default_rng(5)
            with pytest.raises(ExhaustedAttemptsError) as info:
                engine.generate(request, BLOCKING_SHELL, rng)
            # The next number the caller would draw: equal only if both engines consumed
            # exactly the same amount of the stream.
            outcomes.append((str(info.value), info.value.attempts, float(rng.random())))
        shortcut, every_round = outcomes
        assert shortcut == every_round
        assert shortcut[1] == options.get("max_attempts", MAX_ATTEMPTS_PER_REGION)
        assert "residue 0 of 12" in shortcut[0]

    def test_a_first_step_drawn_at_random_is_still_retried(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        # With no residue beyond the anchor, residue 0 is drawn on a sphere from the generator,
        # so one failed round says nothing about the next and the shortcut must not fire.
        calls = self._count_first_steps(monkeypatch)
        with pytest.raises(ExhaustedAttemptsError) as info:
            SelfAvoidingWalk(max_attempts=6).generate(
                anchored_request("c-terminal-tail", outer=False),
                BLOCKING_SHELL,
                np.random.default_rng(0),
            )
        assert len(calls) == 6
        assert info.value.attempts == 6

    def test_a_start_with_room_left_is_built(self) -> None:
        # Open the half of the shell the junction cone points into. Some first-step candidates
        # are still blocked, which is ordinary; the region must be built, not written off.
        half_shell = BLOCKING_SHELL[BLOCKING_SHELL[:, 0] <= 0.0]
        result = SelfAvoidingWalk().generate(
            anchored_request("c-terminal-tail", 8), half_shell, np.random.default_rng(1)
        )
        assert result.all_successful
        gaps = np.linalg.norm(result.ca_coords[:, :, None, :] - half_shell[None, None], axis=3)
        assert float(gaps.min()) >= CA_CLASH_DISTANCE


class TestChainClearMaskForOneConformer:
    """One live conformer takes a shorter path through the mask; it must decide identically."""

    @staticmethod
    def _as_a_batch(candidates: np.ndarray, chain: np.ndarray, centres: np.ndarray) -> np.ndarray:
        """Return row 0 of the mask computed for the same conformer twice over.

        Two rows take the general, padded path, so this is the reference for the single-row one.
        """
        doubled = SelfAvoidingWalk._chain_clear_mask(
            np.repeat(candidates, 2, axis=0), np.repeat(chain, 2, axis=0), np.repeat(centres, 2, 0)
        )
        assert np.array_equal(doubled[0], doubled[1])
        return doubled[:1]

    def test_matches_the_batched_path_and_brute_force(self) -> None:
        rng = np.random.default_rng(11)
        for trial in range(300):
            count = 355
            n_points = int(rng.integers(1, 60))
            centres = rng.normal(size=(1, 3)) * 10.0
            directions = rng.normal(size=(1, count, 3))
            directions /= np.linalg.norm(directions, axis=2, keepdims=True)
            candidates = centres[:, None, :] + CA_CA_BOND_LENGTH * directions
            # Every third trial keeps all chain points out of reach: the nothing-nearby exit.
            spread = 40.0 if trial % 3 == 0 else 6.0
            chain = centres[:, None, :] + rng.normal(size=(1, n_points, 3)) * spread
            if trial % 3 == 0:
                far = np.linalg.norm(chain[0] - centres[0], axis=1) > 8.0
                chain = chain[:, far, :]
            else:
                # A point a hair either side of the clash radius from a real candidate.
                unit = rng.normal(size=3)
                unit /= np.linalg.norm(unit)
                chain[0, 0] = candidates[0, 7] + unit * (CA_CLASH_DISTANCE + rng.normal() * 1e-9)
            if trial % 5 == 0:
                candidates[0, :9] = np.nan  # an unsolvable closure row hands these in
            got = SelfAvoidingWalk._chain_clear_mask(candidates, chain, centres)
            assert got.shape == (1, count)
            assert np.array_equal(got, self._as_a_batch(candidates, chain, centres))
            if chain.shape[1]:
                with np.errstate(invalid="ignore"):
                    gaps = np.linalg.norm(candidates[0][:, None, :] - chain[0][None], axis=2)
                    brute = (gaps.min(axis=1) >= CA_CLASH_DISTANCE) | np.isnan(gaps).any(axis=1)
                assert np.array_equal(got[0], brute)


class TestStepTables:
    """The per-step constants are computed once and shared; sharing must not corrupt them."""

    def test_the_cached_grid_is_the_constants_grid(self) -> None:
        assert np.array_equal(_angle_grid(), backbone_angle_grid())
        assert _angle_grid() is _angle_grid()

    def test_the_cached_weights_are_the_weights_of_that_grid(self) -> None:
        expected = _angle_weights(backbone_angle_grid(), _per_angle())
        assert np.array_equal(_step_angle_weights(), expected)
        assert _step_angle_weights().shape == (_candidates_per_step(),)

    def test_the_candidate_count_is_rings_times_ring_size(self) -> None:
        assert _candidates_per_step() == backbone_angle_grid().size * _per_angle()

    def test_the_shared_arrays_cannot_be_written_through(self) -> None:
        for shared in (_angle_grid(), _step_angle_weights()):
            with pytest.raises(ValueError, match="read-only"):
                shared[0] = 0.0

    def test_a_build_leaves_them_untouched(self) -> None:
        grid, weights = _angle_grid().copy(), _step_angle_weights().copy()
        build(60, seed=3, n_anchor=ORIGIN, c_anchor=np.array([40.0, 0.0, 0.0]), n_conformations=4)
        assert np.array_equal(_angle_grid(), grid)
        assert np.array_equal(_step_angle_weights(), weights)


class TestValidationCost:
    def test_auditing_a_long_conformer_builds_no_pair_matrix(self) -> None:
        # The audit used to finish with a dense (n, n, 3) difference array: 288 MB for 2,000
        # residues, 1.15 GB for 4,000. The validator it follows already checks the same pairs
        # with a KD-tree (tests/unit/test_geometry.py, TestValidateCaTraceStericCheck).
        coords = zigzag(2000)
        target = float(np.linalg.norm(coords[-1] - coords[0]))
        plan = plan_for(2000, target, n_anchor=None)
        tracemalloc.start()
        try:
            problem = _validate_conformer(coords, plan, target, float("inf"))
            _, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        assert problem is None
        assert peak < 16 * 1024 * 1024, f"auditing 2,000 residues allocated {peak / 1e6:.0f} MB"


# ---------------------------------------------------------------------------
# Closing onto a fixed anchor without a kink (review item A3)
# ---------------------------------------------------------------------------
#
# MEASURED against a reference sampler of the same chain model (crankshaft Metropolis on the
# closed chain, validated against brute-force rejection sampling), 13 loops of 6 to 40
# residues at 0.1 to 0.9 of their reach: under the extension schedule the pseudo-angle at
# the closing residue was 10 to 26 degrees too sharp, the one before it up to 23, the one
# centred on the far anchor 3 to 14, and on stretched loops the first residue was 8 to 13
# degrees too sharp with mid-chain 4 to 5 too open. The reference needs minutes per loop, so
# the tests below pin the same defect through properties the right ensemble has exactly and
# the old one violated grossly.


def free_chain_ends(n_bonds: int, n_chains: int, rng: np.random.Generator) -> np.ndarray:
    """End points of free chains grown from the origin, arriving there along +z.

    Plain numpy, sharing nothing with the engine but the angle model in ``dodo.constants``:
    each bond turns by a pseudo-angle drawn from the grid with its Gaussian weight and by a
    uniform dihedral.
    """
    grid = np.asarray(backbone_angle_grid(), dtype=np.float64)
    law = np.exp(-0.5 * ((grid - BACKBONE_ANGLE_MEAN) / BACKBONE_ANGLE_SD) ** 2)
    law /= law.sum()
    direction = np.tile([0.0, 0.0, 1.0], (n_chains, 1))
    position = np.zeros((n_chains, 3))
    for _ in range(n_bonds):
        theta = np.radians(rng.choice(grid, size=n_chains, p=law))
        phi = rng.uniform(0.0, 2.0 * np.pi, n_chains)
        reference = np.where(np.abs(direction[:, 2:3]) < 0.9, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
        first = np.cross(direction, reference)
        first /= np.linalg.norm(first, axis=1, keepdims=True)
        second = np.cross(direction, first)
        direction = -np.cos(theta)[:, None] * direction + np.sin(theta)[:, None] * (
            np.cos(phi)[:, None] * first + np.sin(phi)[:, None] * second
        )
        position += CA_CA_BOND_LENGTH * direction
    return position


class TestClosingResiduesAreOrdinaryResidues:
    # (residues, anchor separation): slack and stretched, short and long. Fractions of the
    # reach: 0.27, 0.78, 0.51, 0.86.
    LOOPS = ((12, 13.0), (12, 38.0), (30, 60.0), (30, 100.0))

    @pytest.mark.parametrize(("n_residues", "separation"), LOOPS)
    def test_the_last_residues_turn_like_the_ones_mid_chain(
        self, n_residues: int, separation: float
    ) -> None:
        # The kink itself. MEASURED on these four loops, 400 conformers, mean pseudo-angle at
        # the closing residue minus mid-chain: -21.8, -24.9, -24.9, -18.9 degrees before;
        # +1.6, +1.3, -0.0, +0.0 now. At the residue before it: -18.6, -8.3, -14.7, -7.1
        # before; +2.0, +1.3, -1.5, +0.1 now.
        request, result = bridge(n_residues, separation, n_conformations=400, seed=5)
        assert result.n_successful >= 395
        angles = vertex_angles(request, result).mean(axis=0)
        mid = angles[3 : n_residues - 2].mean()
        closing, before_it = angles[n_residues], angles[n_residues - 1]
        assert abs(closing - mid) < 4.0
        assert abs(before_it - mid) < 4.0

    @pytest.mark.parametrize(("n_residues", "separation"), LOOPS)
    def test_the_chain_reads_the_same_from_either_end(
        self, n_residues: int, separation: float
    ) -> None:
        # `bridge` is mirror-symmetric -- swap the anchors and their outer residues and it is
        # the same problem -- and the chain model has no direction, so the right ensemble is
        # symmetric too: the pseudo-angle at the k-th vertex from one end is distributed like
        # the k-th from the other. Growing from one end and steering by a schedule is not:
        # MEASURED, largest difference between mirrored vertices in the mean angle, 400
        # conformers: 22.7, 13.3, 22.1, 16.6 degrees before; 1.0, 1.9, 2.4, 3.6 now.
        request, result = bridge(n_residues, separation, n_conformations=400, seed=5)
        angles = vertex_angles(request, result).mean(axis=0)
        assert np.abs(angles - angles[::-1]).max() < 5.0
        # ... and positions: residue k and its mirror image sit at mirrored distances along
        # the anchor axis. Before: 0.9, 2.4, 18.2, 6.9 A out; now 1.1, 0.1, 1.5, 0.2. (The
        # 12-residue loops were never far out on this measure; the 30-residue ones were.)
        along = result.successful_coords[:, :, 0].mean(axis=0)
        assert np.abs(along + along[::-1] - separation).max() < 3.5

    def test_a_stretched_loop_is_not_bent_at_its_start(self) -> None:
        # The schedule held a taut loop back at its first residue and made up the distance
        # later: MEASURED at 0.86 of reach, mean pseudo-angle 124.6 at the first residue
        # against 142.3 mid-chain. A chain under tension is under the same tension at every
        # bond: 138.4 against 137.0 now.
        request, result = bridge(30, 100.0, n_conformations=400, seed=5)
        angles = vertex_angles(request, result).mean(axis=0)
        assert abs(angles[1] - angles[3:28].mean()) < 4.0

    @pytest.mark.parametrize("n_residues", [1, 2, 3, 4, 9, 20])
    def test_every_length_still_closes_exactly(self, n_residues: int) -> None:
        # One and two residues have no tabulated step at all, three has exactly one, nine is
        # the first length with a residue beyond the tables.
        nearest, furthest = min_reach(n_residues + 1), max_reach(n_residues + 1)
        separation = nearest + 0.55 * (furthest - nearest)
        request, result = bridge(n_residues, separation, n_conformations=20, seed=3)
        assert result.n_successful == 20
        for coords in result.successful_coords:
            trace = full_trace(coords, request.n_anchor_xyz, request.c_anchor_xyz)
            assert np.abs(bond_lengths(trace) - CA_CA_BOND_LENGTH).max() < 1e-9
        angles = vertex_angles(request, result)
        assert angles.min() >= BACKBONE_ANGLE_MIN - 1e-6
        assert angles.max() <= BACKBONE_ANGLE_MAX + 1e-6

    @pytest.mark.parametrize("fraction", [0.80, 0.88, 0.94, 0.97])
    def test_a_taut_bridge_still_builds(self, fraction: float) -> None:
        # The schedule needed a margin constant to keep a taut walk off the reachability
        # cliff, where the discrete candidate set runs out of moves, and built nothing above
        # 0.7 of reach when that constant was wrong. The propagator falls to zero toward the
        # cliff by itself. MEASURED over 20 seeds at each of these fractions: 78 of 80 built
        # in the first round and the other two in the second (77 and 3 under the schedule).
        separation = fraction * max_reach(51)
        for seed in range(5):
            _, result = bridge(50, separation, seed=seed)
            assert result.all_successful
            assert result.attempts <= 2


class TestClosureGuidance:
    def test_a_candidate_the_chain_cannot_close_from_gets_no_weight(self) -> None:
        # 6 bonds span at most 22.6 A. Offer positions around a point 24 A from the anchor:
        # the ones further than that must be dropped, not merely discouraged.
        end = np.array([24.0, 0.0, 0.0])
        outer = np.array([-CA_CA_BOND_LENGTH, 0.0, 0.0])
        candidates = cone_candidates_batch(
            outer[None], ORIGIN[None], angles=_angle_grid(), per_angle=_per_angle()
        )
        distance = np.linalg.norm(candidates - end, axis=2)
        for remaining in (6, 12):
            weight = _closure_guidance(end, candidates, ORIGIN[None], remaining)
            beyond = distance > max_reach(remaining)
            assert np.all(weight[beyond] == 0.0)
            assert np.any(beyond) == (remaining == 6)
            assert np.all(weight[~beyond] >= 0.0)
            assert weight.max() == pytest.approx(1.0)

    def test_the_tables_are_the_density_of_free_chains(self) -> None:
        # The tables against chains drawn directly, sharing only the angle model. A free
        # chain that arrives at the origin along +z ends, n bonds later, at distance D and at
        # angle alpha to +z with density G_n(D, alpha) * D^2 * sin(alpha). MEASURED with
        # 400,000 chains over the bins holding more than 0.5% of them each: the two agree to
        # an rms of 1.0% (3 bonds) to 1.8% (8 bonds), worst bin 2.4% to 5.2%.
        rng = np.random.default_rng(0)
        for n_bonds in (3, closure.EXACT_BONDS):
            ends = free_chain_ends(n_bonds, 400_000, rng)
            distance = np.linalg.norm(ends, axis=1)
            alpha = np.degrees(np.arccos(np.clip(ends[:, 2] / distance, -1.0, 1.0)))
            d_edges = np.arange(0.0, max_reach(n_bonds) + 1.0, 1.0)
            a_edges = np.arange(0.0, 181.0, 15.0)
            sampled, _, _ = np.histogram2d(distance, alpha, bins=(d_edges, a_edges))
            sampled /= sampled.sum()
            fine_d = np.arange(0.025, d_edges[-1], 0.05)
            fine_a = np.arange(0.25, 180.0, 0.5)
            d_grid, a_grid = np.meshgrid(fine_d, fine_a, indexing="ij")
            density = (
                np.exp(closure.log_propagator(n_bonds, d_grid, np.radians(a_grid)))
                * d_grid**2
                * np.sin(np.radians(a_grid))
            )
            tabulated = density.reshape(d_edges.size - 1, 20, a_edges.size - 1, 30).sum(axis=(1, 3))
            tabulated /= tabulated.sum()
            populated = tabulated > 0.005
            assert tabulated[populated].sum() > 0.6
            assert np.abs(sampled[populated] / tabulated[populated] - 1.0).max() < 0.09

    def test_the_stretched_form_continues_the_tables(self) -> None:
        # One bond past the last table the density is taken in its stretched-chain form.
        # Build the table that would have been next and compare: within any band of
        # extension the two differ by a constant, which a weight does not see, to a standard
        # deviation MEASURED at 0.03 to 0.10 in the log.
        held = closure.tables()
        n_bonds = closure.EXACT_BONDS + 1
        table = closure._one_more_bond(n_bonds, held.near[-1])
        distance, alpha = np.meshgrid(
            np.arange(table.shape[0]) * held.near_step,
            np.linspace(0.0, np.pi, table.shape[1]),
            indexing="ij",
        )
        stretched = closure.log_propagator(n_bonds, distance, alpha)
        extension = distance / max_reach(n_bonds)
        offsets = []
        for low, high in ((0.0, 0.2), (0.2, 0.4), (0.4, 0.6), (0.6, 0.75), (0.75, 0.9)):
            band = (extension >= low) & (extension < high) & (table > 0.0)
            visits = table[band] / table[band].sum()
            difference = stretched[band] - np.log(table[band])
            offset = float((visits * difference).sum())
            spread = float(np.sqrt((visits * (difference - offset) ** 2).sum()))
            assert spread < 0.16
            offsets.append(offset)
        # and the constant itself drifts by less than a third of a log unit from a slack
        # chain to one at nine tenths of its reach
        assert max(offsets) - min(offsets) < 0.35

    def test_the_shipped_tables_are_what_the_constants_give(self) -> None:
        # The tables are data. Recompute a sample of them from dodo.constants and compare,
        # so that neither the file nor the angle model can change without the other.
        held = closure.tables()
        rebuilt = closure._near_tables(4)
        for shipped, fresh in zip(held.near[:2], rebuilt, strict=True):
            assert shipped.shape == fresh.shape
            np.testing.assert_allclose(shipped, fresh, rtol=1e-5, atol=1e-9 * fresh.max())
        nodes = [0, 30, 150, held.force.size - 1]
        log_lambda, log_shape = closure._forced_step(held.force[nodes])
        np.testing.assert_allclose(held.log_lambda[nodes], log_lambda, rtol=0, atol=1e-9)
        np.testing.assert_allclose(held.log_shape[nodes], log_shape, rtol=0, atol=1e-4)
        assert len(held.near) == closure.EXACT_BONDS - 2
        assert held.advance[0] == 0.0
        assert np.all(np.diff(held.advance) > 0.0)
        # the last node holds a chain within 1% of the most a bond can advance
        assert held.advance[-1] > 0.99 * max_reach(1000) / 1000

    def test_tables_built_for_another_chain_are_refused(
        self, tmp_path: pytest.TempPathFactory, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        with np.load(closure.TABLE_FILE) as data:
            arrays = {key: np.array(data[key]) for key in data.files}
        arrays["angle_law"] = arrays["angle_law"][::-1].copy()
        wrong = tmp_path / "closure_tables.npz"  # type: ignore[operator]
        np.savez_compressed(wrong, **arrays)
        monkeypatch.setattr(closure, "TABLE_FILE", wrong)
        closure.tables.cache_clear()
        try:
            with pytest.raises(EngineError, match="different chain model"):
                closure.tables()
            monkeypatch.setattr(closure, "TABLE_FILE", tmp_path / "absent.npz")  # type: ignore[operator]
            with pytest.raises(EngineError, match="missing"):
                closure.tables()
        finally:
            monkeypatch.undo()
            closure.tables.cache_clear()
        assert len(closure.tables().near) == closure.EXACT_BONDS - 2


class TestClosingPairWeight:
    @staticmethod
    def setup() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        apex = np.array([[0.3, -0.2, 0.1]])
        outer = np.array([[-3.2, 0.9, 1.4]])
        outer = apex + CA_CA_BOND_LENGTH * (outer - apex) / np.linalg.norm(outer - apex)
        candidates = cone_candidates_batch(
            outer, apex, angles=_angle_grid(), per_angle=_per_angle()
        )
        end = np.array([8.4, 1.0, -0.6])
        end_outer = end + CA_CA_BOND_LENGTH * np.array([0.6, 0.64, 0.48])
        return candidates, apex, end, end_outer

    def test_a_candidate_out_of_range_of_the_anchor_gets_nothing(self) -> None:
        candidates, apex, end, end_outer = self.setup()
        weight, bare = closure.closing_pair_weight(candidates, apex, end, end_outer)
        separation = np.linalg.norm(candidates - end, axis=2)
        closable = (separation >= min_reach(2)) & (separation <= max_reach(2))
        assert 20 < closable.sum() < closable.size
        assert np.all(bare[~closable] == 0.0)
        assert np.all(weight[~closable] == 0.0)
        assert np.all(bare[closable] > 0.0)

    def test_the_junction_can_only_take_away_up_to_its_ceiling(self) -> None:
        # The weight with the far junction is the weight without it times a mean of the
        # junction density over the closures, so it is bounded by that density's maximum.
        # That bound is what makes the ratio a probability in _grow_steps.
        candidates, apex, end, end_outer = self.setup()
        weight, bare = closure.closing_pair_weight(candidates, apex, end, end_outer)
        assert np.all(weight <= bare * closure.VERTEX_DENSITY_CEILING * (1 + 1e-12))
        assert np.any(weight > 0.0)
        assert pytest.approx(1.3189, abs=1e-4) == closure.VERTEX_DENSITY_CEILING
        same, also = closure.closing_pair_weight(candidates, apex, end, None)
        assert same is also
        np.testing.assert_array_equal(same, bare)

    def test_the_weight_is_the_density_of_two_free_bonds(self) -> None:
        # Independent check of the closed form. Chains that arrive at the origin along +z and
        # take two more bonds: the fraction ending within 0.5 A of a point, against the
        # weight of the origin as a candidate for that point. Two points, so the unknown
        # constant cancels. MEASURED with 4,000,000 chains: 3633 and 3740 land within reach of
        # the two points, and the ratio of the two ratios is 1.019.
        ends = free_chain_ends(2, 4_000_000, np.random.default_rng(1))
        apex = np.array([[0.0, 0.0, -CA_CA_BOND_LENGTH]])
        candidate = np.zeros((1, 1, 3))
        points = (np.array([2.0, 1.0, 5.6]), np.array([5.5, -2.0, 3.0]))
        counted, weighed = [], []
        for point in points:
            counted.append(np.count_nonzero(np.linalg.norm(ends - point, axis=1) < 0.5))
            weighed.append(
                float(closure.closing_pair_weight(candidate, apex, point, None)[0][0, 0])
            )
        assert min(counted) > 1500
        assert (counted[0] / counted[1]) / (weighed[0] / weighed[1]) == pytest.approx(1.0, abs=0.08)


class TestTheTailOfAClosure:
    @staticmethod
    def count_growth_calls(monkeypatch: pytest.MonkeyPatch) -> list[tuple[int, int]]:
        calls: list[tuple[int, int]] = []
        original = SelfAvoidingWalk._grow_steps

        def counted(self, plan, coords, alive, targets, tree, rng, start, stop):  # type: ignore[no-untyped-def]
            calls.append((start, stop))
            return original(self, plan, coords, alive, targets, tree, rng, start, stop)

        monkeypatch.setattr(SelfAvoidingWalk, "_grow_steps", counted)
        return calls

    def test_the_keep_probability_is_a_probability(self) -> None:
        end = np.array([30.0, 0.0, 0.0])
        request = IDRRequest(
            "G" * 14,
            14,
            30.0,
            n_anchor_xyz=ORIGIN,
            c_anchor_xyz=end,
            n_anchor_prev_xyz=np.array([-2.2, 3.1, 0.0]),
            c_anchor_next_xyz=end + np.array([2.2, 3.1, 0.0]),
            n_conformations=200,
        )
        rng = np.random.default_rng(0)
        plan = _WalkPlan.build(request, 0.1, rng)
        coords = np.full((200, 14, 3), np.nan)
        alive = np.ones(200, dtype=bool)
        _, _, keep = SelfAvoidingWalk()._grow_steps(
            plan, coords, alive, plan.targets, None, rng, 0, plan.n_grown
        )
        assert alive.sum() > 150
        assert np.all(np.isfinite(keep[alive]))
        assert np.all((keep[alive] > 0.0) & (keep[alive] <= 1.0))
        # MEASURED at seeds 0, 1 and 2: the mean is 0.49, 0.48 and 0.51 -- about half the
        # tails of this loop are kept at the first draw.
        assert 0.35 < keep[alive].mean() < 0.65

    def test_without_a_residue_beyond_the_anchor_nothing_is_rejected(self) -> None:
        # No junction, so the tables are already the whole story and no tail may be thrown away.
        request = IDRRequest(
            "G" * 14, 14, 30.0, n_anchor_xyz=ORIGIN, c_anchor_xyz=np.array([30.0, 0.0, 0.0])
        )
        rng = np.random.default_rng(0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            plan = _WalkPlan.build(request, 0.1, rng)
        coords = np.full((1, 14, 3), np.nan)
        alive = np.ones(1, dtype=bool)
        _, _, keep = SelfAvoidingWalk()._grow_steps(
            plan, coords, alive, plan.targets, None, rng, 0, plan.n_grown
        )
        assert alive.all()
        assert np.all(np.isnan(keep))

    def test_a_rejected_tail_is_redrawn_a_bounded_number_of_times(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        # Make every tail unacceptable by raising the ceiling the keep probability is divided
        # by. Each round then grows the residues before the tail once and the tail up to
        # _TAIL_TRIES times -- from the same residues before it, not from scratch -- stopping
        # early only if a tail dead-ends before it can be judged.
        calls = self.count_growth_calls(monkeypatch)
        monkeypatch.setattr(closure, "VERTEX_DENSITY_CEILING", 1e12)
        engine = SelfAvoidingWalk(max_attempts=3)
        end = np.array([30.0, 0.0, 0.0])
        request = IDRRequest(
            "G" * 14,
            14,
            30.0,
            n_anchor_xyz=ORIGIN,
            c_anchor_xyz=end,
            n_anchor_prev_xyz=np.array([-2.2, 3.1, 0.0]),
            c_anchor_next_xyz=end + np.array([2.2, 3.1, 0.0]),
        )
        with pytest.raises(ExhaustedAttemptsError, match="junction at the far anchor"):
            engine.generate(request, None, np.random.default_rng(0))
        tail_start = 14 - closure.EXACT_BONDS
        assert set(calls) == {(0, tail_start), (tail_start, 13)}
        starts = [i for i, call in enumerate(calls) if call == (0, tail_start)]
        assert len(starts) == 3
        tails_per_round = np.diff([*starts, len(calls)]) - 1
        assert tails_per_round.max() == _TAIL_TRIES
        assert tails_per_round.min() >= 1
        assert _TAIL_TRIES >= 2

    def test_a_tail_that_dead_ends_is_not_redrawn(self, monkeypatch: pytest.MonkeyPatch) -> None:
        # A shell of obstacles around the far anchor: nothing can be placed within two bonds
        # of it, so every tail dead-ends. Redrawing the tail from the same residues before it
        # would be cheaper than starting again and is MEASURED to bias what is built (see
        # _grow_batch), so the round ends there: one draw of the tail, not _TAIL_TRIES.
        calls = self.count_growth_calls(monkeypatch)
        end = np.array([30.0, 0.0, 0.0])
        directions = np.random.default_rng(3).normal(size=(4000, 3))
        shell = end + 6.5 * directions / np.linalg.norm(directions, axis=1, keepdims=True)
        outer = end + np.array([2.2, 3.1, 0.0])
        shell = shell[np.linalg.norm(shell - outer, axis=1) > 3.3]
        request = IDRRequest(
            "G" * 14,
            14,
            30.0,
            n_anchor_xyz=ORIGIN,
            c_anchor_xyz=end,
            n_anchor_prev_xyz=np.array([-2.2, 3.1, 0.0]),
            c_anchor_next_xyz=outer,
        )
        with pytest.raises(ExhaustedAttemptsError):
            SelfAvoidingWalk(max_attempts=4).generate(request, shell, np.random.default_rng(0))
        tail_start = 14 - closure.EXACT_BONDS
        assert calls == [(0, tail_start), (tail_start, 13)] * 4

    def test_a_region_with_a_free_end_is_grown_in_one_go(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        calls = self.count_growth_calls(monkeypatch)
        _, result = build(25, seed=2, n_anchor=ORIGIN, target=30.0)
        assert result.all_successful
        assert calls == [(0, 25)] * result.attempts


# ---------------------------------------------------------------------------
# An atom bonded to an anchor: the cone the neighbouring residue must stay in
# ---------------------------------------------------------------------------
#
# The pipeline's anchors are rebuilt residues whose own backbone N (first) or C (last) is
# already placed. Where the walk puts the next alpha carbon decides whether N-CA-C at that
# residue can be 111 degrees at all. MEASURED on loops of 12 and 40 residues at 0.2 to 0.8 of
# their reach, with the atoms where a rigid trans peptide unit puts them and the windows that
# follow from it (90.6-131.4 and 96.1-125.9): an unconstrained walk lands inside the N-side
# window 57 to 67% of the time, the C-side one 19 to 42%, both 13 to 24%.


def off_axis(
    anchor: np.ndarray, toward: np.ndarray, polar_degrees: float, length: float, azimuth: float
) -> np.ndarray:
    """Return a point ``length`` from ``anchor``, ``polar_degrees`` off the direction ``toward``."""
    axis = (toward - anchor) / np.linalg.norm(toward - anchor)
    reference = np.array([0.0, 0.0, 1.0]) if abs(axis[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    first = np.cross(axis, reference)
    first /= np.linalg.norm(first)
    second = np.cross(axis, first)
    polar = np.radians(polar_degrees)
    return anchor + length * (
        np.cos(polar) * axis + np.sin(polar) * (np.cos(azimuth) * first + np.sin(azimuth) * second)
    )


def angle_between(first: np.ndarray, vertex: np.ndarray, second: np.ndarray) -> np.ndarray:
    """Angle in degrees at ``vertex``; ``second`` may be ``(k, 3)``."""
    one, other = first - vertex, second - vertex
    cosine = (one * other).sum(axis=-1) / (
        np.linalg.norm(one, axis=-1) * np.linalg.norm(other, axis=-1)
    )
    return np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))


class TestAnAtomBondedToAnAnchor:
    N_WINDOW = (90.6, 131.4)
    C_WINDOW = (96.1, 125.9)

    @classmethod
    def loop(cls, n_residues: int, separation: float, constrained: bool, **extra) -> IDRRequest:  # type: ignore[no-untyped-def]
        end = np.array([separation, 0.0, 0.0])
        n_outer = np.array([-2.2, 3.1, 0.0])
        c_outer = end + np.array([2.2, 3.1, 0.0])
        fields: dict = {
            "sequence": "G" * n_residues,
            "n_residues": n_residues,
            "target_end_to_end": separation,
            "n_anchor_xyz": ORIGIN,
            "c_anchor_xyz": end,
            "n_anchor_prev_xyz": n_outer,
            "c_anchor_next_xyz": c_outer,
        }
        if constrained:
            # where a rigid trans peptide unit puts the anchor residue's own N and C
            fields.update(
                n_anchor_bonded_xyz=off_axis(ORIGIN, n_outer, 14.89, 1.458, 0.7),
                n_anchor_bonded_window=cls.N_WINDOW,
                c_anchor_bonded_xyz=off_axis(end, c_outer, 20.41, 1.525, 2.1),
                c_anchor_bonded_window=cls.C_WINDOW,
            )
        fields.update(extra)
        return IDRRequest(**fields)

    def test_the_windows_follow_from_the_rigid_peptide_unit(self) -> None:
        # The engine takes a point and a window; these are the two the pipeline supplies, and
        # this is where they come from. With N placed, C lies on a cone about the direction to
        # the next alpha carbon, so N-CA-C can be 111 only if N-CA-CA(next) is within that
        # cone's half-angle of 111 -- and mirrored for a placed C.
        from dodo.constants import N_CA_C_ANGLE
        from dodo.construct.backbone_refine import _POLAR_C, _POLAR_N

        assert pytest.approx(self.N_WINDOW, abs=0.05) == (
            N_CA_C_ANGLE - _POLAR_C,
            N_CA_C_ANGLE + _POLAR_C,
        )
        assert pytest.approx(self.C_WINDOW, abs=0.05) == (
            N_CA_C_ANGLE - _POLAR_N,
            N_CA_C_ANGLE + _POLAR_N,
        )

    @pytest.mark.parametrize(
        ("n_residues", "separation"), [(1, 6.4), (2, 8.0), (12, 13.0), (12, 38.0)]
    )
    def test_both_cones_are_honoured(self, n_residues: int, separation: float) -> None:
        request = self.loop(n_residues, separation, True, n_conformations=60)
        result = SelfAvoidingWalk(require_all=False).generate(
            request, None, np.random.default_rng(4)
        )
        assert result.n_successful >= 50
        built = result.successful_coords
        at_n = angle_between(request.n_anchor_bonded_xyz, ORIGIN, built[:, 0])
        at_c = angle_between(request.c_anchor_bonded_xyz, request.c_anchor_xyz, built[:, -1])
        assert at_n.min() >= self.N_WINDOW[0] - 1e-6 and at_n.max() <= self.N_WINDOW[1] + 1e-6
        assert at_c.min() >= self.C_WINDOW[0] - 1e-6 and at_c.max() <= self.C_WINDOW[1] + 1e-6
        # and it is a constraint that binds: without it most conformers are outside
        free = SelfAvoidingWalk(require_all=False).generate(
            self.loop(n_residues, separation, False, n_conformations=60),
            None,
            np.random.default_rng(4),
        )
        outside = angle_between(
            request.c_anchor_bonded_xyz, request.c_anchor_xyz, free.successful_coords[:, -1]
        )
        assert np.mean((outside < self.C_WINDOW[0]) | (outside > self.C_WINDOW[1])) > 0.3

    def test_a_terminal_region_honours_the_cone_at_the_anchor_it_grows_from(self) -> None:
        # A C-terminal tail grows from its N-anchor; an N-terminal one from its C-anchor,
        # backwards. Either way the constrained residue is the one next to the anchor.
        outer = np.array([-2.2, 3.1, 0.0])
        atom = off_axis(ORIGIN, outer, 14.89, 1.458, 0.7)
        for side, other in (("n", "prev"), ("c", "next")):
            request = IDRRequest(
                "G" * 20,
                20,
                25.0,
                n_conformations=40,
                **{
                    f"{side}_anchor_xyz": ORIGIN,
                    f"{side}_anchor_{other}_xyz": outer,
                    f"{side}_anchor_bonded_xyz": atom,
                    f"{side}_anchor_bonded_window": self.N_WINDOW,
                },
            )
            result = SelfAvoidingWalk().generate(request, None, np.random.default_rng(2))
            neighbour = result.ca_coords[:, 0 if side == "n" else -1]
            at_anchor = angle_between(atom, ORIGIN, neighbour)
            assert at_anchor.min() >= self.N_WINDOW[0] - 1e-6
            assert at_anchor.max() <= self.N_WINDOW[1] + 1e-6

    def test_the_constrained_ensemble_is_the_free_one_kept_by_the_cones(self) -> None:
        # What "designed in" buys. Throwing away the unconstrained conformers that miss the
        # cones is the definition of the conditioned ensemble; the constrained walk has to
        # give the same thing without the waste. MEASURED, 12 residues at half their reach,
        # 4000 conformers each way (924 survive the rejection): largest difference in mean
        # pseudo-angle over the 14 vertices 1.7 degrees (2.7 standard errors).
        constrained = SelfAvoidingWalk(require_all=False).generate(
            self.loop(12, 24.0, True, n_conformations=1500), None, np.random.default_rng(1)
        )
        request = self.loop(12, 24.0, True, n_conformations=1500)
        free = SelfAvoidingWalk(require_all=False).generate(
            self.loop(12, 24.0, False, n_conformations=1500), None, np.random.default_rng(2)
        )
        coords = free.successful_coords
        at_n = angle_between(request.n_anchor_bonded_xyz, ORIGIN, coords[:, 0])
        at_c = angle_between(request.c_anchor_bonded_xyz, request.c_anchor_xyz, coords[:, -1])
        kept = (
            (at_n >= self.N_WINDOW[0])
            & (at_n <= self.N_WINDOW[1])
            & (at_c >= self.C_WINDOW[0])
            & (at_c <= self.C_WINDOW[1])
        )
        assert 150 < kept.sum() < 900
        by_rejection = IDRResult.from_batch(coords[kept], np.ones(int(kept.sum()), bool), "x", 1)
        ours = vertex_angles(request, constrained)
        theirs = vertex_angles(request, by_rejection)
        error = np.sqrt(
            ours.var(axis=0, ddof=1) / len(ours) + theirs.var(axis=0, ddof=1) / len(theirs)
        )
        assert np.abs((ours.mean(axis=0) - theirs.mean(axis=0)) / error).max() < 4.0

    def test_an_impossible_cone_is_a_blocked_start_not_forty_rounds(self) -> None:
        # The cone of the first residue runs 91 to 161 degrees from the outer residue; an atom
        # along the outer residue's direction with a window of 0 to 30 degrees leaves nothing.
        outer = np.array([-CA_CA_BOND_LENGTH, 0.0, 0.0])
        request = IDRRequest(
            "G" * 10,
            10,
            15.0,
            n_anchor_xyz=ORIGIN,
            n_anchor_prev_xyz=outer,
            n_anchor_bonded_xyz=np.array([-1.458, 0.0, 0.0]),
            n_anchor_bonded_window=(0.0, 30.0),
        )
        with pytest.raises(ExhaustedAttemptsError) as info:
            SelfAvoidingWalk().generate(request, None, np.random.default_rng(0))
        assert info.value.attempts == MAX_ATTEMPTS_PER_REGION

    def test_the_audit_measures_the_cone_itself(self) -> None:
        request = self.loop(12, 24.0, True)
        result = SelfAvoidingWalk().generate(request, None, np.random.default_rng(0))
        plan = _WalkPlan.build(request, 0.1, np.random.default_rng(0))
        assert _validate_conformer(result.ca_coords[0], plan, 24.0, float("inf")) is None
        # swing the first residue out of its cone by narrowing the window after the fact
        narrowed = self.loop(12, 24.0, True, n_anchor_bonded_window=(0.0, 20.0))
        plan = _WalkPlan.build(narrowed, 0.1, np.random.default_rng(0))
        problem = _validate_conformer(result.ca_coords[0], plan, 24.0, float("inf"))
        assert problem is not None and "atom bonded to the start anchor" in problem

    def test_the_request_refuses_half_a_constraint(self) -> None:
        with pytest.raises(EngineError, match="go together"):
            IDRRequest("GGG", 3, 8.0, n_anchor_xyz=ORIGIN, n_anchor_bonded_xyz=np.ones(3))
        with pytest.raises(EngineError, match="go together"):
            IDRRequest("GGG", 3, 8.0, c_anchor_xyz=ORIGIN, c_anchor_bonded_window=(90.0, 130.0))
        with pytest.raises(EngineError, match="without n_anchor_xyz"):
            IDRRequest(
                "GGG", 3, 8.0, n_anchor_bonded_xyz=np.ones(3), n_anchor_bonded_window=(90.0, 130.0)
            )
        for window in ((130.0, 90.0), (-5.0, 90.0), (90.0, 181.0), (90.0, 90.0)):
            with pytest.raises(EngineError, match="0 <= low < high <= 180"):
                IDRRequest(
                    "GGG",
                    3,
                    8.0,
                    n_anchor_xyz=ORIGIN,
                    n_anchor_bonded_xyz=np.ones(3),
                    n_anchor_bonded_window=window,
                )
        with pytest.raises(GeometryError, match="coincides"):
            IDRRequest(
                "GGG",
                3,
                8.0,
                n_anchor_xyz=ORIGIN,
                n_anchor_bonded_xyz=ORIGIN,
                n_anchor_bonded_window=(90.0, 130.0),
            )
        request = IDRRequest(
            "GGG",
            3,
            8.0,
            n_anchor_xyz=ORIGIN,
            n_anchor_bonded_xyz=[1, 0, 0],
            n_anchor_bonded_window=[90, 130],
        )
        assert request.n_anchor_bonded_window == (90.0, 130.0)
        assert request.n_anchor_bonded_xyz.dtype == np.float64


# ---------------------------------------------------------------------------
# A terminal region dimensioned from its anchor
# ---------------------------------------------------------------------------
#
# The pipeline's anchor is the first rebuilt residue, pinned, so the distance its prediction
# describes runs from the anchor to the free end. Steering first-generated-to-last instead
# leaves that distance one bond's worth of scatter off. MEASURED over 40 seeds at 20, 60 and
# 282 residues: the anchor-to-end distance was outside 2% of the target for 31, 26 and 22 of
# 40 walks, and the pipeline redrew the whole region until it was not.


class TestEndToEndMeasuredFromTheAnchor:
    OUTER = np.array([-2.2, 3.1, 0.0])

    def tail(self, n_residues: int, target: float, side: str = "n", **extra) -> IDRRequest:  # type: ignore[no-untyped-def]
        other = "prev" if side == "n" else "next"
        return IDRRequest(
            "G" * n_residues,
            n_residues,
            target,
            end_to_end_from_anchor=True,
            **{f"{side}_anchor_xyz": ORIGIN, f"{side}_anchor_{other}_xyz": self.OUTER},
            **extra,
        )

    @pytest.mark.parametrize("n_residues", [20, 60, 282])
    def test_one_conformer_lands_on_the_target_measured_from_the_anchor(
        self, n_residues: int
    ) -> None:
        # MEASURED over 40 seeds: anchor-to-end over target 0.961-1.041, 0.973-1.045 and
        # 0.955-1.026, every one in a single round. With the engine's tolerance set to 2% the
        # same holds at 2%: 40 of 40 inside, 1.00, 1.00 and 1.05 rounds.
        target = flory_end_to_end(n_residues + 1)
        for tolerance in (END_TO_END_TOLERANCE_FRACTION, 0.02):
            engine = SelfAvoidingWalk(tolerance_fraction=tolerance)
            for seed in range(4):
                result = engine.generate(
                    self.tail(n_residues, target), None, np.random.default_rng(seed)
                )
                reached = float(np.linalg.norm(result.ca_coords[0, -1] - ORIGIN))
                assert abs(reached - target) <= tolerance * target + 1e-9
                assert result.held_to_end_to_end[0] == pytest.approx(target, rel=1e-9)
                assert result.attempts <= 2

    def test_an_n_terminal_region_measures_from_its_c_anchor(self) -> None:
        target = flory_end_to_end(41)
        request = self.tail(40, target, side="c")
        result = SelfAvoidingWalk().generate(request, None, np.random.default_rng(3))
        # grown backwards from the C-anchor: the free end is the first residue
        reached = float(np.linalg.norm(result.ca_coords[0, 0] - ORIGIN))
        assert abs(reached - target) <= END_TO_END_TOLERANCE_FRACTION * target
        assert np.linalg.norm(result.ca_coords[0, -1] - ORIGIN) == pytest.approx(
            CA_CA_BOND_LENGTH, abs=1e-9
        )

    def test_a_batch_is_an_ensemble_about_the_target_and_each_member_hits_its_own(self) -> None:
        target = flory_end_to_end(61)
        result = SelfAvoidingWalk().generate(
            self.tail(60, target, n_conformations=120), None, np.random.default_rng(1)
        )
        assert result.all_successful
        held = result.held_to_end_to_end
        assert held.mean() == pytest.approx(target, rel=1e-9)
        reached = np.linalg.norm(result.ca_coords[:, -1] - ORIGIN, axis=1)
        assert np.all(np.abs(reached - held) <= END_TO_END_TOLERANCE_FRACTION * held + 1e-9)
        # first-to-last is NOT what was held: it differs by up to a bond either way
        first_to_last = np.linalg.norm(result.ca_coords[:, -1] - result.ca_coords[:, 0], axis=1)
        assert np.abs(first_to_last - reached).max() > 1.0

    def test_the_ensemble_matches_the_default_mode_over_the_same_bonds(self) -> None:
        # n residues from an anchor span n bonds; so do n + 1 free residues under the default
        # measure. Same target, so the two batches must be the same ensemble of that span.
        # MEASURED, 300 conformers at 60 residues: mean 53.21 against 53.34 A, spread 23.3
        # against 22.7 A, planar order 0.145 against 0.154.
        target = flory_end_to_end(61)
        anchored = SelfAvoidingWalk().generate(
            self.tail(60, target, n_conformations=300), None, np.random.default_rng(1)
        )
        free = SelfAvoidingWalk().generate(
            IDRRequest("G" * 61, 61, target, n_conformations=300), None, np.random.default_rng(2)
        )
        ours = np.linalg.norm(anchored.ca_coords[:, -1] - ORIGIN, axis=1)
        theirs = np.linalg.norm(free.ca_coords[:, -1] - free.ca_coords[:, 0], axis=1)
        assert ours.mean() == pytest.approx(theirs.mean(), rel=0.02)
        assert ours.std() == pytest.approx(theirs.std(), rel=0.12)
        flat_ours = np.mean(
            [_planar_order(np.concatenate([ORIGIN[None], c])) for c in anchored.ca_coords]
        )
        flat_theirs = np.mean([_planar_order(c) for c in free.ca_coords])
        assert flat_ours == pytest.approx(flat_theirs, abs=0.03)
        assert flat_ours < MAX_MEAN_PLANAR_ORDER

    def test_the_default_still_measures_first_to_last(self) -> None:
        target = flory_end_to_end(60)
        request = IDRRequest(
            "G" * 60, 60, target, n_anchor_xyz=ORIGIN, n_anchor_prev_xyz=self.OUTER
        )
        assert request.end_to_end_from_anchor is False
        result = SelfAvoidingWalk().generate(request, None, np.random.default_rng(0))
        first_to_last = float(np.linalg.norm(result.ca_coords[0, -1] - result.ca_coords[0, 0]))
        assert abs(first_to_last - target) <= END_TO_END_TOLERANCE_FRACTION * target

    def test_only_a_region_with_one_anchor_can_ask_for_it(self) -> None:
        with pytest.raises(EngineError, match="exactly one anchor"):
            IDRRequest("G" * 10, 10, 12.0, end_to_end_from_anchor=True)
        with pytest.raises(EngineError, match="exactly one anchor"):
            IDRRequest(
                "G" * 10,
                10,
                12.0,
                n_anchor_xyz=ORIGIN,
                c_anchor_xyz=np.array([12.0, 0.0, 0.0]),
                end_to_end_from_anchor=True,
            )

    def test_a_target_out_of_reach_is_judged_over_the_longer_span(self) -> None:
        # 10 residues from an anchor span 10 bonds, not 9: a target only 10 bonds can reach
        # is accepted with the option and refused without it.
        target = 0.5 * (max_reach(9) + max_reach(10))
        result = SelfAvoidingWalk(tolerance_fraction=0.01).generate(
            self.tail(10, target), None, np.random.default_rng(0)
        )
        assert result.all_successful
        with pytest.raises(UnsatisfiableTargetError):
            SelfAvoidingWalk(tolerance_fraction=0.01).generate(
                IDRRequest("G" * 10, 10, target, n_anchor_xyz=ORIGIN, n_anchor_prev_xyz=self.OUTER),
                None,
                np.random.default_rng(0),
            )

    def test_one_residue_has_no_distance_to_hold(self) -> None:
        result = SelfAvoidingWalk().generate(self.tail(1, 9.0), None, np.random.default_rng(0))
        assert result.all_successful
        assert np.isnan(result.held_to_end_to_end[0])


# ---------------------------------------------------------------------------
# The closure tables are data: they have to ship, and they have to be reproducible
# ---------------------------------------------------------------------------
#
# Nothing fails at import if the file is absent -- the tables are loaded when the first
# region that closes is built -- so a wheel without it would install, import and rebuild a
# structure with no interior region perfectly well. What ships it is hatchling's rule for the
# wheel target, ``packages = ["src/dodo"]``: every file under the package that git's ignore
# rules do not match, whatever its extension. The wheel-building tests in test_packaging.py
# need the network and look for subpackages and ``py.typed`` only, so these run offline.


@pytest.fixture(scope="module")
def regenerated(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Write what ``python -m dodo.engines.closure`` writes, somewhere else. Ten seconds."""
    try:
        return closure.write_tables(tmp_path_factory.mktemp("tables") / "closure_tables.npz")
    finally:
        closure.tables.cache_clear()


class TestTheClosureTablesShip:
    def test_the_loader_reads_the_file_the_package_carries(self) -> None:
        packaged = resources.files("dodo.engines").joinpath("closure_tables.npz")
        assert packaged.is_file()
        assert Path(str(packaged)).resolve() == closure.TABLE_FILE.resolve()
        assert closure.TABLE_FILE.parent == Path(closure.__file__).parent
        closure.tables.cache_clear()
        assert len(closure.tables().near) == closure.EXACT_BONDS - 2

    def test_nothing_tells_the_build_to_leave_the_file_out(self) -> None:
        repo = Path(__file__).resolve().parents[2]
        pyproject = repo / "pyproject.toml"
        if not pyproject.exists():
            pytest.skip("not running from a source checkout")
        configuration = pyproject.read_text()
        assert re.search(
            r"^\[tool\.hatch\.build\.targets\.wheel\]\npackages = \[\"src/dodo\"\]",
            configuration,
            re.M,
        ), "the wheel is no longer built from the whole of src/dodo"
        sdist = configuration.split("[tool.hatch.build.targets.sdist]", 1)[1].split("\n[", 1)[0]
        assert '"src/dodo"' in sdist
        try:
            relative = closure.TABLE_FILE.resolve().relative_to(repo)
        except ValueError:
            pytest.skip("the package under test is not the one in this checkout")
        git = shutil.which("git")
        if git is None or not (repo / ".git").exists():
            pytest.skip("not a git checkout, so there are no ignore rules to ask about")
        # hatchling honours gitignore: a pattern such as ``*.npz`` added one day for some
        # other reason would drop the tables from every wheel without a word.
        ignored = subprocess.run(
            [git, "check-ignore", "--no-index", "-q", str(relative)], cwd=repo, check=False
        )
        assert ignored.returncode == 1, f"{relative} is matched by an ignore rule"

    @pytest.mark.slow
    def test_regenerated_tables_are_the_shipped_ones(self, regenerated: Path) -> None:
        # Holds on every platform. If it fails after a deliberate change to the angle model or
        # the grids, regenerate the shipped file; if it fails with no such change, the tables
        # in the repository are not the ones this code builds.
        with np.load(regenerated) as file:
            fresh = {name: file[name] for name in file.files}
        with np.load(closure.TABLE_FILE) as file:
            shipped = {name: file[name] for name in file.files}
        assert sorted(fresh) == sorted(shipped)
        for name, array in shipped.items():
            assert fresh[name].shape == array.shape, name
            assert fresh[name].dtype == array.dtype, name
        # The stamp of the chain model, and the grids: no arithmetic in them, so exact.
        for name in ("bond_length", "angle_grid", "exact_bonds", "near_step", "force"):
            assert np.array_equal(fresh[name], shipped[name]), name
        # Everything else comes out of exp, log and arccos, which may differ in the last bit
        # between platforms and numpy builds. MEASURED by rebuilding with every one of those
        # functions randomly nudged one unit in the last place, three times over: the
        # single-precision tables did not move at all (rounding to single absorbs it; one
        # entry on a rounding boundary could move by one single-precision unit, hence two
        # of them here), log_lambda moved by at most 4e-14, advance -- one numerical
        # derivative of it -- by 2e-12, log_prefactor -- a second derivative -- by 8e-11, and
        # the angle probabilities by 4e-16 of themselves. Each bound below is about a
        # hundred times its measurement, and all are far below anything a weight notices.
        np.testing.assert_allclose(fresh["angle_law"], shipped["angle_law"], rtol=1e-12, atol=0)
        np.testing.assert_allclose(fresh["log_lambda"], shipped["log_lambda"], rtol=0, atol=1e-11)
        np.testing.assert_allclose(fresh["advance"], shipped["advance"], rtol=0, atol=1e-9)
        np.testing.assert_allclose(
            fresh["log_prefactor"], shipped["log_prefactor"], rtol=0, atol=1e-7
        )
        two_single_units = 2 * float(np.finfo(np.float32).eps)
        for name in [f"near_{n}" for n in range(3, closure.EXACT_BONDS + 1)]:
            np.testing.assert_allclose(fresh[name], shipped[name], rtol=two_single_units, atol=0)
        np.testing.assert_allclose(
            fresh["log_shape"], shipped["log_shape"], rtol=two_single_units, atol=1e-9
        )
        assert str(fresh["built_with"]) == closure.build_environment()

    @pytest.mark.slow
    def test_regenerating_is_byte_for_byte_where_the_shipped_file_was_built(
        self, regenerated: Path
    ) -> None:
        # The strict form, asserted only where it can hold: the file records the platform,
        # Python and numpy that built it, and the same three give the same bytes. Anywhere
        # else the last bit of a double may differ and the test above is the guarantee.
        with np.load(closure.TABLE_FILE) as file:
            built_with = str(file["built_with"])
        if built_with != closure.build_environment():
            pytest.skip(
                f"the shipped tables were built with [{built_with}] and this is "
                f"[{closure.build_environment()}]: equality to tolerance is asserted by "
                f"test_regenerated_tables_are_the_shipped_ones, byte identity only where built"
            )
        assert regenerated.read_bytes() == closure.TABLE_FILE.read_bytes()


# ---------------------------------------------------------------------------
# The smallest span of n bonds is what the constraints allow, no less
# ---------------------------------------------------------------------------
#
# Confirmed defect: min_reach(3) returned the steric 3.20 A, but three bonds whose two
# pseudo-angles cannot go below 91 degrees cannot bring their ends closer than
# b (1 - 2 cos 91) = 3.943 A. A four-residue tail asked for 3.2 A was therefore accepted and
# then built 0 times in 20 (5 in 20 at 3.6 A), and three proteome tails went unbuilt for it.


def _spans_by_search(n_bonds: int) -> tuple[float, float]:
    """Smallest and largest end-to-end distance of ``n_bonds`` bonds, found without dodo.

    Bond 3.81 A; every pseudo-angle in [91, 161] degrees; every pair of atoms more than two
    apart along the chain at least 3.20 A apart. The chain is built from its angles and
    dihedrals by plain vector algebra, and a constrained optimiser is started from the planar
    conformations at both ends of the window and from a few random ones.
    """
    from scipy.optimize import minimize

    bond, low, high, clash = 3.81, 91.0, 161.0, 3.20
    if n_bonds == 1:
        return bond, bond

    def chain(x: np.ndarray) -> np.ndarray:
        angles, dihedrals = np.radians(x[: n_bonds - 1]), np.radians(x[n_bonds - 1 :])
        points = [np.zeros(3), np.array([bond, 0.0, 0.0])]
        points.append(points[1] + bond * np.array([-np.cos(angles[0]), np.sin(angles[0]), 0.0]))
        for k in range(2, n_bonds):
            a, b, c = points[-3], points[-2], points[-1]
            along = (c - b) / np.linalg.norm(c - b)
            normal = np.cross(b - a, along)
            normal /= np.linalg.norm(normal)
            side = np.cross(normal, along)
            theta, phi = angles[k - 1], dihedrals[k - 2]
            points.append(
                c
                + bond
                * (
                    -np.cos(theta) * along
                    + np.sin(theta) * np.cos(phi) * side
                    + np.sin(theta) * np.sin(phi) * normal
                )
            )
        return np.array(points)

    first, second = np.triu_indices(n_bonds + 1, k=3)

    def clearance(x: np.ndarray) -> np.ndarray:
        points = chain(x)
        return np.linalg.norm(points[first] - points[second], axis=1) - clash

    def span(x: np.ndarray) -> float:
        points = chain(x)
        return float(np.linalg.norm(points[-1] - points[0]))

    rng = np.random.default_rng(n_bonds)
    bounds = [(low, high)] * (n_bonds - 1) + [(-180.0, 180.0)] * (n_bonds - 2)
    starts = [
        np.array([angle] * (n_bonds - 1) + [dihedral] * (n_bonds - 2))
        for angle in (low, high)
        for dihedral in (0.0, 180.0, 60.0)
    ]
    starts += [
        np.concatenate([rng.uniform(low, high, n_bonds - 1), rng.uniform(-180, 180, n_bonds - 2)])
        for _ in range(4)
    ]
    found = []
    for sign in (1.0, -1.0):
        best = None
        for start in starts:
            result = minimize(
                lambda x, sign=sign: sign * span(x),
                start,
                method="SLSQP",
                bounds=bounds,
                constraints=[{"type": "ineq", "fun": clearance}] if first.size else [],
                options={"maxiter": 200, "ftol": 1e-10},
            )
            x = np.clip(result.x, [b[0] for b in bounds], [b[1] for b in bounds])
            if first.size and clearance(x).min() < -1e-6:
                continue
            value = span(x)
            if best is None or sign * value < sign * best:
                best = value
        assert best is not None
        found.append(best)
    return found[0], found[1]


class TestTheSmallestSpanIsTheTrueOne:
    def test_three_bonds_are_held_apart_by_their_two_angles(self) -> None:
        expected = CA_CA_BOND_LENGTH * (1.0 - 2.0 * np.cos(np.radians(BACKBONE_ANGLE_MIN)))
        assert min_reach(3) == pytest.approx(expected, abs=1e-12)
        assert min_reach(3) == pytest.approx(3.943, abs=5e-4)
        # more than one bond, and well clear of the steric floor it used to be set to
        assert min_reach(3) > CA_CA_BOND_LENGTH > CA_CLASH_DISTANCE
        assert [min_reach(k) for k in range(4, 12)] == [CA_CLASH_DISTANCE] * 8

    def test_three_bonds_on_a_dense_grid(self) -> None:
        # Every conformation of three bonds: two angles and one dihedral, a degree apart
        # (half a degree for the dihedral). In closed form, with the first bond along x.
        bond = CA_CA_BOND_LENGTH
        angles = np.radians(np.arange(BACKBONE_ANGLE_MIN, BACKBONE_ANGLE_MAX + 0.5, 1.0))
        dihedral = np.radians(np.arange(-180.0, 180.0, 0.5))
        first, second, twist = np.meshgrid(angles, angles, dihedral, indexing="ij")
        third = np.stack(
            [bond - bond * np.cos(first), bond * np.sin(first), np.zeros_like(first)], axis=-1
        )
        along = np.stack([-np.cos(first), np.sin(first), np.zeros_like(first)], axis=-1)
        side = np.stack([-np.sin(first), -np.cos(first), np.zeros_like(first)], axis=-1)
        up = np.array([0.0, 0.0, 1.0])
        last = third + bond * (
            -np.cos(second)[..., None] * along
            + (np.sin(second) * np.cos(twist))[..., None] * side
            + (np.sin(second) * np.sin(twist))[..., None] * up
        )
        spans = np.linalg.norm(last, axis=-1)
        assert spans.size > 3_000_000
        assert spans.min() == pytest.approx(min_reach(3), abs=1e-9)
        assert spans.max() == pytest.approx(max_reach(3), abs=1e-9)

    @pytest.mark.slow
    @pytest.mark.parametrize("n_bonds", range(1, 9))
    def test_both_reaches_are_what_a_search_of_the_allowed_conformations_finds(
        self, n_bonds: int
    ) -> None:
        # MEASURED with a larger search of the same kind (200 restarts): 3.810, 5.435, 3.943
        # and then 3.200 at every length to eight bonds for the smallest; the largest agreed
        # with max_reach to four decimals at every length. Left to the angle window alone,
        # four bonds reach 0.190 A and five or more close a ring.
        smallest, largest = _spans_by_search(n_bonds)
        assert smallest == pytest.approx(min_reach(n_bonds), abs=2e-3)
        assert largest == pytest.approx(max_reach(n_bonds), abs=2e-3)

    @pytest.mark.parametrize("n_bonds", range(1, 9))
    def test_the_engine_builds_at_the_smallest_span(self, n_bonds: int) -> None:
        # The bound is a bound the walk can live at: asked for exactly min_reach, and for a
        # little more, every seed builds, and nothing built is inside the bound. MEASURED
        # over 20 seeds at each length: 20 of 20 both ways.
        for margin in (0.0, 0.3):
            target = min_reach(n_bonds) + margin
            for seed in range(5):
                _, result = build(n_bonds + 1, seed=seed, target=target)
                assert result.all_successful
                reached = float(np.linalg.norm(result.ca_coords[0, -1] - result.ca_coords[0, 0]))
                assert reached >= min_reach(n_bonds) - 1e-9
                assert abs(reached - target) <= END_TO_END_TOLERANCE_FRACTION * target + 1e-9

    def test_a_target_three_bonds_cannot_reach_is_refused_at_once(self) -> None:
        # 3.2 A for four residues used to be accepted -- it was "the minimum" -- and then
        # failed all forty rounds of every seed. It is refused before any growth now.
        for kind in ({}, {"n_anchor": ORIGIN}):
            with pytest.raises(UnsatisfiableTargetError, match="cannot be that compact") as info:
                build(4, target=CA_CLASH_DISTANCE, **kind)
            assert info.value.achievable == pytest.approx(min_reach(3))

    def test_two_residues_cannot_bridge_anchors_three_bonds_cannot_span(self) -> None:
        # Anchors 3.5 A apart with two residues between them: three bonds, which cannot fold
        # that tightly. It used to pass the check (3.5 > 3.2) and exhaust its attempts.
        with pytest.raises(GeometryError, match="Cannot bridge anchors only"):
            build(2, n_anchor=ORIGIN, c_anchor=np.array([3.5, 0.0, 0.0]), target=3.5)
        _, result = build(2, n_anchor=ORIGIN, c_anchor=np.array([4.2, 0.0, 0.0]), target=4.2)
        assert result.all_successful

    def test_no_built_residue_is_outside_the_reachable_envelope(self) -> None:
        # reachable_envelope against real conformers: for a region between two anchors, the
        # sum of a residue's distances to them never exceeds it; from one anchor, the distance.
        far = np.array([30.0, 0.0, 0.0])
        _, bridged = build(14, seed=3, n_anchor=ORIGIN, c_anchor=far, n_conformations=40)
        limit = reachable_envelope(14, ORIGIN, far)
        coords = bridged.ca_coords
        both = np.linalg.norm(coords - ORIGIN, axis=2) + np.linalg.norm(coords - far, axis=2)
        assert both.max() <= limit + 1e-9
        _, tail = build(14, seed=3, n_anchor=ORIGIN, target=30.0, n_conformations=40)
        assert np.linalg.norm(tail.ca_coords - ORIGIN, axis=2).max() <= reachable_envelope(
            14, ORIGIN, None
        )
