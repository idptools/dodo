"""Tests for the alpha-carbon adjustment: what it moves, what it leaves, and what it reports.

The claims being pinned, each with its own test:

* a trace a backbone can already be built on comes back as the SAME ARRAY, at ``"repair"``;
* what is moved ends up where the report's own definitions say a backbone fits -- no link
  :func:`~dodo.construct.backbone_refine.classify_links` calls unspanned, no residue
  :func:`~dodo.construct.backbone_refine.n_ca_c_reach` puts out of reach, no two unbonded
  alpha carbons inside the clash distance -- checked with those functions, not with the
  module's own;
* only the neighbourhood of a fault moves;
* a cis-spaced link is believed when its neighbours are sound and not otherwise;
* ``"off"`` moves nothing and ``"strict"`` holds the tighter ranges;
* :func:`~dodo.rebuild_backbone` builds on the adjusted trace, says what moved, and gives the
  same answer in a pool as in this process.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pytest

from dodo import rebuild_backbone
from dodo.cli import _ADJUST_CA_LEVELS, main
from dodo.constants import CA_CLASH_DISTANCE
from dodo.construct import _ca_relax, ca_adjust
from dodo.construct.backbone_refine import (
    LINK_REAL_CIS,
    LINK_TRANS_SPAN,
    LINK_UNSPANNED,
    REAL_CIS_CA_CA,
    RESIDUE_CLASS_ANY,
    RESIDUE_CLASS_GLY,
    RESIDUE_CLASS_PRO,
    classify_links,
    n_ca_c_reach,
    n_ca_c_window,
    trans_flex_range,
    trans_span_range,
)
from dodo.construct.ca_adjust import (
    ADJUST_LEVELS,
    BEFORE_PROLINE,
    STRICT_ANGLE_WINDOW,
    STRICT_PROLINE_ANGLE_MAX,
    CAAdjustment,
    adjust_alpha_carbons,
    check_adjust_level,
)
from dodo.construct.ca_trace import backbone_for_trace, prepare_ca_trace
from dodo.exceptions import GeometryError, InvalidParameterError
from dodo.io import read_structure
from dodo.structure import Structure
from dodo.validate.bonds import validate_bonds

FIXTURES = Path(__file__).resolve().parents[1] / "data" / "structures"
SYNUCLEIN = FIXTURES / "synuclein_ca.pdb"
SYNUCLEIN_XTC = FIXTURES / "synuclein_ca_20frames.xtc"
IDR_TRUTH = FIXTURES / "idr_frame_backbone.pdb"
DNMT3A = FIXTURES / "dnmt3a.pdb"
KN7 = FIXTURES / "6kn7.pdb"

needs_two_cpus = pytest.mark.skipif((os.cpu_count() or 1) < 2, reason="a pool needs two CPUs")


# ---------------------------------------------------------------------------
# Traces
# ---------------------------------------------------------------------------


def _helix(n: int) -> np.ndarray:
    """Alpha carbons of an ideal helix: 3.83 A apart, meeting at 91 degrees."""
    index = np.arange(n)
    angle = np.radians(100.0) * index
    return np.stack([2.3 * np.cos(angle), 2.3 * np.sin(angle), 1.5 * index], axis=1)


def _chain(spacings: list[float], angle: float = 110.0, dihedral: float = 200.0) -> np.ndarray:
    """Alpha carbons laid end to end with the given spacings, one angle and one dihedral."""
    points = [np.zeros(3), np.array([spacings[0], 0.0, 0.0])]
    theta = np.radians(angle)
    for k, length in enumerate(spacings[1:], start=1):
        back = points[-2] - points[-1]
        back /= np.linalg.norm(back)
        if k == 1:
            normal = np.array([0.0, 0.0, 1.0])
        else:
            normal = np.cross(points[-3] - points[-2], back)
            normal /= np.linalg.norm(normal)
        side = np.cross(normal, back)
        phi = np.radians(dihedral) if k > 1 else 0.0
        step = np.cos(theta) * back + np.sin(theta) * (np.cos(phi) * side + np.sin(phi) * normal)
        points.append(points[-1] + length * step)
    return np.array(points)


def _with_angle(ca: np.ndarray, vertex: int, angle: float) -> np.ndarray:
    """Return ``ca`` with the angle at ``vertex`` set, by turning everything after it."""
    out = ca.copy()
    back = out[vertex - 1] - out[vertex]
    ahead = out[vertex + 1] - out[vertex]
    axis = np.cross(back, ahead)
    axis /= np.linalg.norm(axis)
    now = np.arccos(np.dot(back, ahead) / (np.linalg.norm(back) * np.linalg.norm(ahead)))
    turn = np.radians(angle) - now
    rel = out[vertex + 1 :] - out[vertex]
    cos, sin = np.cos(turn), np.sin(turn)
    turned = rel * cos + np.cross(axis, rel) * sin + np.outer(rel @ axis, axis) * (1.0 - cos)
    out[vertex + 1 :] = out[vertex] + turned
    return out


def _scrambled(n: int, seed: int, noise: float = 1.5) -> np.ndarray:
    """Return a helix with every coordinate thrown off by ``noise`` A: nothing left sound.

    A real conformation under noise, not a random walk, on purpose. MEASURED: 480 of 480 real
    conformations (folded, disordered, a diffusion model's) settle with up to 3 A of noise on
    every coordinate, whereas a chain laid down as a random walk passes through itself and can
    jam -- that case is tested for being REPORTED, below, not for settling.
    """
    out: np.ndarray = _helix(n) + np.random.default_rng(seed).normal(0.0, noise, (n, 3))
    return out


def _bonded(n: int) -> np.ndarray:
    return np.ones(n - 1, dtype=bool)


def _spacing(x: np.ndarray) -> np.ndarray:
    return np.linalg.norm(np.diff(x, axis=0), axis=1)


def _angles(x: np.ndarray) -> np.ndarray:
    back, ahead = x[:-2] - x[1:-1], x[2:] - x[1:-1]
    cosine = np.einsum("ij,ij->i", back, ahead) / (
        np.linalg.norm(back, axis=1) * np.linalg.norm(ahead, axis=1)
    )
    return np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))


def _closest_unbonded(x: np.ndarray, bonded: np.ndarray) -> float:
    """Shortest distance between alpha carbons more than two bonded links apart, by brute force."""
    distance = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=2)
    n = x.shape[0]
    far = np.triu(np.ones((n, n), dtype=bool), k=1)
    for i in range(n - 1):
        if bonded[i]:
            far[i, i + 1] = False
            if i + 2 < n and bonded[i + 1]:
                far[i, i + 2] = False
    return float(distance[far].min())


def _buildable(x: np.ndarray, bonded: np.ndarray) -> tuple[int, int, float]:
    """Unspanned links, residues N-CA-C cannot reach its window at, closest unbonded pair.

    By the functions the REPORT counts with (``classify_links``, ``n_ca_c_reach``) and a
    brute-force distance matrix -- nothing of the adjustment's own.
    """
    spacing = _spacing(x)
    unspanned = int(np.count_nonzero((classify_links(spacing) == LINK_UNSPANNED) & bonded))
    lowest, highest = n_ca_c_reach(x)
    low, high = n_ca_c_window()
    between = bonded[:-1] & bonded[1:]
    forced = int(np.count_nonzero(((highest < low) | (lowest > high)) & between))
    return unspanned, forced, _closest_unbonded(x, bonded)


# ---------------------------------------------------------------------------
# adjust_alpha_carbons
# ---------------------------------------------------------------------------


class TestASoundTraceIsNotTouched:
    def test_it_comes_back_as_the_same_object(self) -> None:
        ca = _helix(60)
        ca.flags.writeable = False  # and is not written to on the way
        out, tally = adjust_alpha_carbons(ca, _bonded(60))
        assert out is ca
        assert tally == CAAdjustment(level="repair", n_models=1, n_atoms=60)
        assert not tally.moved and tally.rms_shift == 0.0

    @pytest.mark.parametrize("path", [IDR_TRUTH, KN7], ids=["simulation frame", "cryo-EM"])
    def test_real_structures_come_back_as_the_same_object(self, path: Path) -> None:
        trace = prepare_ca_trace(read_structure(path))
        ca = trace.reference.xyz
        out, tally = adjust_alpha_carbons(ca, trace.bonded_to_next)
        assert out is ca
        assert (tally.n_links, tally.n_angles, tally.n_contacts, tally.n_moved) == (0, 0, 0, 0)

    def test_off_returns_the_input_whatever_it_holds(self) -> None:
        ca = _scrambled(50, 0)
        out, tally = adjust_alpha_carbons(ca, _bonded(50), level="off")
        assert out is ca
        assert tally == CAAdjustment(level="off", n_models=1, n_atoms=50)


class TestWhatIsMovedEndsUpBuildable:
    @pytest.mark.parametrize("seed", range(6))
    def test_a_chain_with_nothing_right_about_it(self, seed: int) -> None:
        ca = _scrambled(120, seed)
        given = ca.copy()
        bonded = _bonded(120)
        assert _buildable(ca, bonded)[0] > 60  # most of its links are no peptide's
        out, tally = adjust_alpha_carbons(ca, bonded)
        assert np.array_equal(ca, given)  # the input is not written to
        assert out is not ca
        assert tally.n_unconverged == 0
        unspanned, forced, closest = _buildable(out, bonded)
        assert (unspanned, forced) == (0, 0)
        assert closest >= CA_CLASH_DISTANCE
        assert tally.n_moved == int(np.count_nonzero(np.linalg.norm(out - ca, axis=1)))
        assert tally.max_shift == pytest.approx(np.linalg.norm(out - ca, axis=1).max())
        assert tally.rms_shift == pytest.approx(np.sqrt(np.mean(np.sum((out - ca) ** 2, axis=1))))

    def test_a_diffusion_models_frames(self) -> None:
        """Every frame of the fixture: buildable afterwards, and still the same shape."""
        pytest.importorskip("xtclib")
        from dodo.io.xtc import read_xtc

        frames = read_xtc(SYNUCLEIN_XTC).xyz
        bonded = _bonded(frames.shape[1])
        total = CAAdjustment(level="repair")
        for frame in frames:
            out, tally = adjust_alpha_carbons(frame, bonded)
            total = total + tally
            unspanned, forced, closest = _buildable(out, bonded)
            assert (unspanned, forced) == (0, 0)
            assert closest >= CA_CLASH_DISTANCE

            def gyration(x: np.ndarray) -> float:
                return float(np.sqrt(np.mean(np.sum((x - x.mean(axis=0)) ** 2, axis=1))))

            # A projection, not a rebuild. MEASURED: +0.15% to +0.62% over the 20 frames.
            assert abs(gyration(out) / gyration(frame) - 1.0) < 0.01
        assert (total.n_models, total.n_models_moved, total.n_unconverged) == (20, 20, 0)
        # MEASURED 0.83 A; a rebuild from one end moves atoms by tens.
        assert total.rms_shift < 1.0
        # 1,134 links sit at a cis peptide's spacing by chance, and all but five have an unsound
        # link beside them.
        assert (total.n_cis_kept, total.n_cis_refused) == (5, 1129)

    def test_the_same_trace_gives_the_same_answer(self) -> None:
        ca = _scrambled(80, 3)
        first, _ = adjust_alpha_carbons(ca, _bonded(80))
        second, _ = adjust_alpha_carbons(ca.copy(), _bonded(80))
        assert np.array_equal(first, second)


class TestOnlyTheNeighbourhoodOfAFaultMoves:
    def _stretched(self) -> np.ndarray:
        ca = _helix(80)
        step = ca[40] - ca[39]
        ca[40:] += step / np.linalg.norm(step) * 0.9  # one link, 3.83 -> 4.73 A
        return ca

    def test_a_stretched_link_is_closed_where_it_is(self) -> None:
        ca = self._stretched()
        assert _spacing(ca)[39] == pytest.approx(4.73, abs=0.01)
        out, tally = adjust_alpha_carbons(ca, _bonded(80))
        assert (tally.n_links, tally.n_angles, tally.n_contacts) == (1, 0, 0)
        spacing = _spacing(out)
        low, high = trans_span_range()
        assert np.all((spacing >= low) & (spacing <= high))
        # The link that was wrong is put where its peptide bond is EXACT, not on the limit of
        # what the validator lets through.
        flex_low, flex_high = trans_flex_range()
        assert flex_low <= spacing[39] <= flex_high
        moved = np.flatnonzero(np.linalg.norm(out - ca, axis=1))
        assert moved.min() > 25 and moved.max() < 55  # MEASURED: residues 33 to 46
        assert np.array_equal(out[:25], ca[:25]) and np.array_equal(out[55:], ca[55:])
        # Split between the two sides, so neither end of the chain is dragged.
        assert tally.max_shift < 0.5

    def test_a_squeezed_link_is_opened_to_trans(self) -> None:
        ca = _helix(60)
        step = ca[30] - ca[29]
        ca[30:] -= step / np.linalg.norm(step) * 0.6  # 3.83 -> 3.23 A: no peptide's spacing
        assert classify_links(_spacing(ca))[29] == LINK_UNSPANNED
        out, tally = adjust_alpha_carbons(ca, _bonded(60))
        assert tally.n_links == 1
        assert classify_links(_spacing(out))[29] == LINK_TRANS_SPAN
        assert np.array_equal(out[:15], ca[:15]) and np.array_equal(out[45:], ca[45:])

    def test_a_break_in_the_chain_is_not_a_link(self) -> None:
        """Two residues that are not bonded may be any distance apart."""
        ca = self._stretched()
        bonded = _bonded(80)
        bonded[39] = False
        out, tally = adjust_alpha_carbons(ca, bonded)
        assert out is ca and tally.n_links == 0


class TestAnglesAndContacts:
    def test_the_angle_window_is_n_ca_cs_reach(self) -> None:
        """A residue is outside its window exactly when ``n_ca_c_reach`` says nothing fits.

        The adjustment works on the angle between two virtual bonds and the report on the N-CA-C
        that angle allows; this is that the two are one criterion, over trans links of every
        spannable length and cis ones, at every angle.
        """
        low, high = n_ca_c_window()
        rng = np.random.default_rng(1)
        checked = outside = 0
        for _ in range(4000):
            first, second = (
                rng.uniform(2.9, 3.04) if rng.random() < 0.2 else rng.uniform(3.62, 4.0)
                for _ in range(2)
            )
            angle = rng.uniform(20.0, 179.5)
            ca = _chain([first, second], angle=angle)
            lowest, highest = n_ca_c_reach(ca)
            unreachable = bool(highest[0] < low or lowest[0] > high)
            window_low, window_high = ca_adjust._angle_windows(_spacing(ca), _bonded(3), "repair")
            mine = not (window_low[1] <= np.radians(angle) <= window_high[1])
            # Skip the hair's breadth where the two round differently.
            edge = min(
                abs(np.radians(angle) - window_low[1]), abs(np.radians(angle) - window_high[1])
            )
            if edge < 1e-6:
                continue
            assert mine == unreachable, (first, second, angle)
            checked += 1
            outside += mine
        assert checked > 3900 and 400 < outside < 3600  # both sides of the line were exercised

    @pytest.mark.parametrize("angle", [40.0, 175.0])
    def test_an_angle_no_n_ca_c_fits_is_opened_or_closed(self, angle: float) -> None:
        trace = _with_angle(_chain([3.81] * 14, angle=110.0), 7, angle)
        bonded = _bonded(trace.shape[0])
        assert _buildable(trace, bonded)[1] == 1
        out, tally = adjust_alpha_carbons(trace, bonded)
        assert tally.n_angles == 1
        assert _buildable(out, bonded)[:2] == (0, 0)
        assert np.array_equal(out[:2], trace[:2]) and np.array_equal(out[-2:], trace[-2:])

    def test_two_unbonded_alpha_carbons_on_top_of_each_other_are_parted(self) -> None:
        first = _helix(30)
        second = _helix(30) + np.array([40.0, 0.0, 0.0])
        second[15] = first[15] + np.array([1.2, 0.9, 0.0])  # 1.5 A from a residue of the other
        # ...which leaves its own links and angle wrong too; put its neighbours with it.
        second = second - second[15] + first[15] + np.array([1.2, 0.9, 0.0])
        ca = np.concatenate([first, second])
        bonded = _bonded(60)
        bonded[29] = False
        assert _closest_unbonded(ca, bonded) < CA_CLASH_DISTANCE
        out, tally = adjust_alpha_carbons(ca, bonded)
        assert tally.n_contacts > 0
        unspanned, forced, closest = _buildable(out, bonded)
        assert (unspanned, forced) == (0, 0)
        assert closest >= CA_CLASH_DISTANCE


class TestCisPeptides:
    def _with_cis(self, neighbour: float) -> np.ndarray:
        return _chain([3.81] * 6 + [2.97, neighbour] + [3.81] * 6, angle=110.0)

    def test_a_cis_spaced_link_between_sound_links_is_left_alone(self) -> None:
        ca = self._with_cis(3.81)
        assert classify_links(_spacing(ca))[6] == LINK_REAL_CIS
        out, tally = adjust_alpha_carbons(ca, _bonded(ca.shape[0]))
        assert out is ca
        assert (tally.n_cis_kept, tally.n_cis_refused) == (1, 0)

    @pytest.mark.parametrize("level", ["repair", "strict"])
    @pytest.mark.parametrize("spacing", [2.72, 2.81, 2.88, 3.06, 3.12, 3.19])
    def test_the_whole_range_of_real_cis_peptides_is_left_alone(
        self, spacing: float, level: str
    ) -> None:
        """MEASURED: 243 of 247 cis peptides in 619 deposited chains are 2.70 to 3.20 A across."""
        ca = _chain([3.81] * 6 + [spacing] + [3.81] * 7, angle=110.0)
        out, tally = adjust_alpha_carbons(ca, _bonded(ca.shape[0]), level=level)
        assert out is ca
        assert (tally.n_cis_kept, tally.n_cis_refused) == (1, 0)

    @pytest.mark.parametrize("spacing", [2.65, 3.25])
    def test_a_link_just_outside_that_range_is_made_trans(self, spacing: float) -> None:
        ca = _chain([3.81] * 6 + [spacing] + [3.81] * 7, angle=110.0)
        out, tally = adjust_alpha_carbons(ca, _bonded(ca.shape[0]))
        assert tally.n_cis_kept == 0
        assert classify_links(_spacing(out))[6] == LINK_TRANS_SPAN

    def test_one_beside_an_unsound_link_is_made_trans(self) -> None:
        ca = self._with_cis(4.6)
        out, tally = adjust_alpha_carbons(ca, _bonded(ca.shape[0]))
        assert (tally.n_cis_kept, tally.n_cis_refused) == (0, 1)
        assert classify_links(_spacing(out))[6] == LINK_TRANS_SPAN
        assert _buildable(out, _bonded(ca.shape[0]))[0] == 0

    def test_the_end_of_a_segment_does_not_count_against_one(self) -> None:
        ca = _chain([2.97] + [3.81] * 8, angle=110.0)
        out, tally = adjust_alpha_carbons(ca, _bonded(ca.shape[0]))
        assert out is ca and tally.n_cis_kept == 1

    def test_a_real_models_cis_prolines_are_kept(self) -> None:
        """dnmt3a: 16 cis-spaced links, 15 with sound neighbours, all cis in the model itself."""
        trace = prepare_ca_trace(read_structure(DNMT3A))
        ca = trace.reference.xyz
        out, tally = adjust_alpha_carbons(ca, trace.bonded_to_next)
        assert (tally.n_cis_kept, tally.n_cis_refused) == (15, 1)
        before = classify_links(_spacing(ca)) == LINK_REAL_CIS
        after = classify_links(_spacing(out)) == LINK_REAL_CIS
        assert (int(before.sum()), int(after.sum())) == (16, 15)
        assert not np.any(after & ~before)
        assert REAL_CIS_CA_CA[0] <= _spacing(out)[after].min()


class TestATraceThatWillNotSettle:
    """Sweeps are finite. What is not finished is said, and what was reached is returned."""

    def test_the_tally_says_so(self, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setattr(ca_adjust, "_MAX_LOOKS", 1)
        monkeypatch.setattr(ca_adjust, "_SWEEPS_PER_LOOK", 1)
        ca = _scrambled(60, 0)
        out, tally = adjust_alpha_carbons(ca, _bonded(60))
        assert tally.n_unconverged == 1
        assert tally.moved and out is not ca
        assert _buildable(out, _bonded(60))[0] > 0  # one sweep was not enough, as arranged

    def test_the_report_notes_it(self, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setattr(ca_adjust, "_MAX_LOOKS", 1)
        monkeypatch.setattr(ca_adjust, "_SWEEPS_PER_LOOK", 1)
        report = rebuild_backbone(_ca_only(_scrambled(60, 0)), workers=1, progress=False)
        assert report.adjustment.n_unconverged == 1
        noted = [n for n in report.notes if "could not all be brought" in n]
        assert len(noted) == 1 and "1 of 1 model(s)" in noted[0]
        assert "adjust_ca='repair'" in noted[0]


class TestStrict:
    def test_every_spacing_and_angle_is_inside_the_tighter_ranges(self) -> None:
        ca = _scrambled(120, 7)
        bonded = _bonded(120)
        out, tally = adjust_alpha_carbons(ca, bonded, level="strict")
        assert tally.level == "strict" and tally.n_unconverged == 0
        low, high = trans_flex_range()
        spacing = _spacing(out)
        trans = classify_links(spacing) != LINK_REAL_CIS
        assert np.all((spacing[trans] >= low) & (spacing[trans] <= high))
        angles = _angles(out)
        assert STRICT_ANGLE_WINDOW[0] <= angles.min() and angles.max() <= STRICT_ANGLE_WINDOW[1]

    def test_it_moves_what_repair_leaves(self) -> None:
        """An angle of 155 degrees is buildable and is not one real structures have."""
        ca = _with_angle(_chain([3.81] * 14, angle=110.0), 7, 155.0)
        bonded = _bonded(ca.shape[0])
        assert adjust_alpha_carbons(ca, bonded, level="repair")[0] is ca
        out, tally = adjust_alpha_carbons(ca, bonded, level="strict")
        assert out is not ca and tally.n_angles == 1
        assert _angles(out).max() <= STRICT_ANGLE_WINDOW[1]

    def test_a_proline_is_held_to_a_narrower_angle(self) -> None:
        """140 degrees is an angle real residues have, and one no proline does."""
        ca = _with_angle(_chain([3.81] * 14, angle=110.0, dihedral=300.0), 7, 140.0)
        bonded = _bonded(ca.shape[0])
        proline = np.arange(ca.shape[0]) == 7
        elsewhere = np.arange(ca.shape[0]) == 3
        assert adjust_alpha_carbons(ca, bonded, level="strict")[0] is ca
        assert adjust_alpha_carbons(ca, bonded, level="strict", prolines=elsewhere)[0] is ca
        assert adjust_alpha_carbons(ca, bonded, level="repair", prolines=proline)[0] is ca
        out, tally = adjust_alpha_carbons(ca, bonded, level="strict", prolines=proline)
        assert tally.n_angles == 1 and tally.n_unconverged == 0
        assert _angles(out)[6] <= STRICT_PROLINE_ANGLE_MAX

    def test_the_build_says_which_residues_are_prolines(self) -> None:
        """``rebuild_backbone`` reads them off the residue names."""
        given = _ca_only(_with_angle(_chain([3.81] * 14, angle=110.0), 7, 140.0))
        plain = rebuild_backbone(given, adjust_ca="strict", workers=1, progress=False)
        assert plain.adjustment.n_angles == 0
        given.residue_name[7] = "PRO"
        report = rebuild_backbone(given, adjust_ca="strict", workers=1, progress=False)
        assert report.adjustment.n_angles == 1
        assert _angles(report.models[0].ca_xyz)[6] <= STRICT_PROLINE_ANGLE_MAX

    def test_prolines_of_the_wrong_shape_are_refused(self) -> None:
        with pytest.raises(InvalidParameterError, match="prolines"):
            adjust_alpha_carbons(_helix(8), _bonded(8), prolines=np.zeros(7, dtype=bool))

    def test_glycines_of_the_wrong_shape_are_refused(self) -> None:
        with pytest.raises(InvalidParameterError, match="glycines"):
            adjust_alpha_carbons(_helix(8), _bonded(8), glycines=np.zeros(7, dtype=bool))

    def test_a_helix_is_inside_it(self) -> None:
        ca = _helix(40)
        assert adjust_alpha_carbons(ca, _bonded(40), level="strict")[0] is ca


def _twist(x: np.ndarray, first: int) -> float:
    """Dihedral, in degrees, of the four alpha carbons about the link ``first`` to the next.

    By projecting the outer two bonds on the plane across the link: not the module's own formula.
    """
    axis = x[first + 1] - x[first]
    axis = axis / np.linalg.norm(axis)
    back = x[first - 1] - x[first]
    ahead = x[first + 2] - x[first + 1]
    back = back - (back @ axis) * axis
    ahead = ahead - (ahead @ axis) * axis
    return float(np.degrees(np.arctan2(np.cross(axis, back) @ ahead, back @ ahead)))


def _only(n: int, *residues: int) -> np.ndarray:
    return np.isin(np.arange(n), residues)


class TestTheLinkIntoAProline:
    """The twist about it is the psi of the residue before, which the ring limits.

    ``_chain`` counts its dihedral the other way round: it lays down a twist of 180 less it.
    """

    @pytest.mark.parametrize(
        ("before", "residue_class", "twist"),
        [
            ("ALA", RESIDUE_CLASS_ANY, -30.0),
            ("ALA", RESIDUE_CLASS_ANY, 0.0),
            ("ALA", RESIDUE_CLASS_ANY, 100.0),
            ("ALA", RESIDUE_CLASS_ANY, 130.0),
            ("GLY", RESIDUE_CLASS_GLY, 100.0),
            ("GLY", RESIDUE_CLASS_GLY, 130.0),
            ("PRO", RESIDUE_CLASS_PRO, -30.0),
            ("PRO", RESIDUE_CLASS_PRO, 0.0),
            ("PRO", RESIDUE_CLASS_PRO, 100.0),
            ("PRO", RESIDUE_CLASS_PRO, 130.0),
        ],
    )
    def test_a_twist_no_real_one_has_is_turned(
        self, before: str, residue_class: int, twist: float
    ) -> None:
        real = BEFORE_PROLINE[residue_class]
        ca = _chain([3.81] * 14, angle=115.0, dihedral=180.0 - twist)
        n = ca.shape[0]
        assert _twist(ca, 6) == pytest.approx(twist, abs=1e-6)
        prolines = _only(n, 7) | (_only(n, 6) if before == "PRO" else _only(n))
        glycines = _only(n, 6) if before == "GLY" else _only(n)
        # A coil this tight touches itself, which is another fault: keep the links near the proline.
        ca, prolines, glycines = ca[4:10], prolines[4:10], glycines[4:10]
        given = ca.copy()
        out, tally = adjust_alpha_carbons(
            ca, _bonded(6), level="strict", prolines=prolines, glycines=glycines
        )
        assert tally.n_twists >= 1 and tally.n_unconverged == 0
        centre = 0.5 * sum(real.twist)
        off = (_twist(out, 2) - centre + 180.0) % 360.0 - 180.0
        assert abs(off) <= 0.5 * (real.twist[1] - real.twist[0]) + 1e-6
        assert real.angle[0] - 1e-6 <= _angles(out)[1] <= real.angle[1] + 1e-6
        low, high = trans_flex_range()
        assert np.all((_spacing(out) >= low) & (_spacing(out) <= high))
        np.testing.assert_array_equal(ca, given)

    def test_it_is_turned_all_the_way_to_a_usual_twist(self) -> None:
        """Stopping at the edge of what real links do would leave every one of them unusual."""
        ca = _chain([3.81] * 5, angle=115.0, dihedral=180.0)
        out, _ = adjust_alpha_carbons(ca, _bonded(6), level="strict", prolines=_only(6, 3))
        low, high = BEFORE_PROLINE[RESIDUE_CLASS_ANY].usual_twist
        assert low <= _twist(out, 2) <= high

    @pytest.mark.parametrize("twist", [-60.0, -120.0, 160.0])
    def test_an_unusual_twist_real_links_have_is_left_alone(self, twist: float) -> None:
        ca = _chain([3.81] * 5, angle=115.0, dihedral=180.0 - twist)
        out, tally = adjust_alpha_carbons(ca, _bonded(6), level="strict", prolines=_only(6, 3))
        assert out is ca and tally.n_twists == 0

    def test_a_cis_proline_is_left_alone(self) -> None:
        """The windows are of trans links; a cis one turns the chain its own way."""
        spacings = [3.81, 3.81, 2.95, 3.81, 3.81]
        cis = _chain(spacings, angle=100.0, dihedral=50.0)
        out, tally = adjust_alpha_carbons(cis, _bonded(6), level="strict", prolines=_only(6, 3))
        assert out is cis and (tally.n_cis_kept, tally.n_twists) == (1, 0)
        trans = _chain([3.81] * 5, angle=100.0, dihedral=50.0)
        assert (
            adjust_alpha_carbons(trans, _bonded(6), level="strict", prolines=_only(6, 3))[
                1
            ].n_twists
            == 1
        )

    @pytest.mark.parametrize("spacing", [2.80, 3.20])
    def test_nor_is_one_at_the_edges_of_what_real_cis_links_measure(self, spacing: float) -> None:
        """A third of real cis links are outside the spacings one is BUILT cis at."""
        ca = _chain([3.81, 3.81, spacing, 3.81, 3.81], angle=100.0, dihedral=50.0)
        prolines = _only(6, 3)
        assert (
            adjust_alpha_carbons(ca, _bonded(6), level="strict", prolines=prolines)[1].n_twists == 0
        )
        # Beside a link that isn't sound, a spacing like that is noise and the twist is judged.
        ca = _chain([3.81, 3.30, spacing, 3.81, 3.81], angle=115.0, dihedral=50.0)
        assert (
            adjust_alpha_carbons(ca, _bonded(6), level="strict", prolines=prolines)[1].n_twists == 1
        )

    def test_repair_does_not_look(self) -> None:
        ca = _chain([3.81] * 5, angle=115.0, dihedral=50.0)
        prolines = _only(6, 2, 3)
        out, tally = adjust_alpha_carbons(ca, _bonded(6), level="repair", prolines=prolines)
        assert out is ca and tally.n_twists == 0

    def test_a_proline_in_a_helix_stays_there(self) -> None:
        ca = _helix(30)
        out, tally = adjust_alpha_carbons(
            ca, _bonded(30), level="strict", prolines=_only(30, 10, 20, 21)
        )
        assert out is ca and tally.n_twists == 0

    def test_a_helical_twist_at_an_extended_angle_is_not_a_helix(self) -> None:
        """Real links have the two together or not at all."""
        ca = _chain([3.81] * 5, angle=125.0, dihedral=130.0)
        prolines = _only(6, 2, 3)
        out, tally = adjust_alpha_carbons(ca, _bonded(6), level="strict", prolines=prolines)
        # Both links into a proline have it: the one before the pair and the one inside.
        assert tally.n_twists == 2 and tally.n_unconverged == 0
        low, high = BEFORE_PROLINE[RESIDUE_CLASS_PRO].twist
        assert low <= _twist(out, 2) <= high

    def test_a_link_with_no_twist_is_left_alone(self) -> None:
        """The first link, the last, and one beside a break have three alpha carbons or fewer."""
        ca = _chain([3.81] * 5, angle=115.0, dihedral=50.0)
        ends = adjust_alpha_carbons(ca, _bonded(6), level="strict", prolines=_only(6, 1, 5))
        assert ends[0] is ca
        broken = _bonded(6)
        broken[3] = False
        assert adjust_alpha_carbons(ca, broken, level="strict", prolines=_only(6, 3))[0] is ca

    def test_the_build_reads_the_residues_and_reports_it(self) -> None:
        given = _ca_only(_chain([3.81] * 5, angle=115.0, dihedral=180.0))
        given.residue_name[3] = "PRO"
        report = rebuild_backbone(given, adjust_ca="strict", workers=1, progress=False)
        assert report.adjustment.n_twists == 1
        assert "at 1 link(s) into a proline the chain was twisted" in report.summary()
        given.residue_name[2] = "GLY"
        report = rebuild_backbone(given, adjust_ca="strict", workers=1, progress=False)
        assert report.adjustment.n_twists == 0

    def test_two_tallies_add(self) -> None:
        assert (CAAdjustment(n_twists=2) + CAAdjustment(n_twists=3)).n_twists == 5

    def test_the_compiled_and_interpreted_loops_agree(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        pytest.importorskip("numba")
        ca = _scrambled(60, 11)
        prolines = _only(60, 8, 9, 20, 33, 34, 35, 50)
        assert ca_adjust._relax_function() is not _ca_relax.relax
        fast, tally = adjust_alpha_carbons(ca, _bonded(60), level="strict", prolines=prolines)
        assert tally.n_twists > 0 and tally.n_unconverged == 0
        monkeypatch.setattr(ca_adjust._relax_function, "_cached", _ca_relax.relax)
        slow, _ = adjust_alpha_carbons(ca, _bonded(60), level="strict", prolines=prolines)
        assert np.max(np.abs(fast - slow)) < 1e-9


class TestRefusals:
    @pytest.mark.parametrize("level", ["fix", "", "Repair", None, True, 1])
    def test_an_unknown_level(self, level: object) -> None:
        with pytest.raises(InvalidParameterError, match="adjust_ca must be one of 'repair'"):
            check_adjust_level(level)
        with pytest.raises(InvalidParameterError, match="adjust_ca must be one of"):
            adjust_alpha_carbons(_helix(5), _bonded(5), level=level)  # type: ignore[arg-type]

    def test_the_levels_and_the_command_lines_copy_of_them(self) -> None:
        assert ADJUST_LEVELS == ("repair", "strict", "off") == _ADJUST_CA_LEVELS
        for level in ADJUST_LEVELS:
            assert check_adjust_level(level) == level

    def test_shapes_that_do_not_agree(self) -> None:
        with pytest.raises(InvalidParameterError, match=r"shape \(n, 3\)"):
            adjust_alpha_carbons(np.zeros((5, 2)), _bonded(5))
        with pytest.raises(InvalidParameterError, match="one entry per consecutive pair"):
            adjust_alpha_carbons(_helix(5), np.ones(5, dtype=bool))

    def test_two_bonded_alpha_carbons_on_one_point(self) -> None:
        """No direction to part them along, so it is refused as the backbone pass refuses it."""
        ca = _helix(10)
        ca[5] = ca[4]
        with pytest.raises(GeometryError, match=r"^Two consecutive alpha carbons coincide"):
            adjust_alpha_carbons(ca, _bonded(10))
        assert adjust_alpha_carbons(ca, _bonded(10), level="off")[0] is ca
        unbonded = _bonded(10)
        unbonded[4] = False
        adjust_alpha_carbons(ca, unbonded)  # not a link, so not this refusal

    def test_one_residue_and_two(self) -> None:
        one = np.zeros((1, 3))
        assert adjust_alpha_carbons(one, np.zeros(0, dtype=bool))[0] is one
        two = np.array([[0.0, 0.0, 0.0], [5.0, 0.0, 0.0]])
        out, tally = adjust_alpha_carbons(two, _bonded(2))
        assert tally.n_links == 1
        assert trans_flex_range()[0] <= _spacing(out)[0] <= trans_flex_range()[1]
        assert np.allclose(out.mean(axis=0), two.mean(axis=0))  # split evenly between them


class TestTheTally:
    def test_two_add_count_by_count(self) -> None:
        first = CAAdjustment("repair", 1, 1, 10, 4, 2.0, 0.9, 1, 3, 2, 1, 5, 6, 0)
        second = CAAdjustment("repair", 1, 0, 10, 0, 0.0, 0.0, 0, 0, 0, 0, 1, 0, 1)
        both = first + second
        assert both == CAAdjustment("repair", 2, 1, 20, 4, 2.0, 0.9, 1, 3, 2, 1, 6, 6, 1)
        assert both.rms_shift == pytest.approx(np.sqrt(2.0 / 20))
        assert both.moved and not second.moved
        assert CAAdjustment().rms_shift == 0.0
        assert first.__add__(3) is NotImplemented  # type: ignore[arg-type]


class TestTheCompiledLoopAndTheInterpretedOne:
    def test_they_are_one_source_and_agree(self, monkeypatch: pytest.MonkeyPatch) -> None:
        pytest.importorskip("numba")
        compiled = ca_adjust._relax_function()
        assert compiled is not _ca_relax.relax, "numba is importable but the loop was not compiled"
        assert compiled.py_func is _ca_relax.relax
        ca = _scrambled(60, 11)
        fast, fast_tally = adjust_alpha_carbons(ca, _bonded(60))
        monkeypatch.setattr(ca_adjust._relax_function, "_cached", _ca_relax.relax)
        slow, slow_tally = adjust_alpha_carbons(ca, _bonded(60))
        assert np.max(np.abs(fast - slow)) < 1e-9
        assert fast_tally.n_moved == slow_tally.n_moved

    def test_without_the_kernel_the_interpreted_loop_is_used(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.delattr(ca_adjust._relax_function, "_cached", raising=False)
        monkeypatch.setattr(ca_adjust, "_load_kernel", lambda: None)
        try:
            assert ca_adjust._relax_function() is _ca_relax.relax
            out, tally = adjust_alpha_carbons(_scrambled(40, 2), _bonded(40))
            assert tally.n_unconverged == 0
            assert _buildable(out, _bonded(40))[:2] == (0, 0)
        finally:
            # Leave the next test to decide again with the real loader.
            if hasattr(ca_adjust._relax_function, "_cached"):
                del ca_adjust._relax_function._cached


# ---------------------------------------------------------------------------
# rebuild_backbone
# ---------------------------------------------------------------------------


def _ca_only(xyz: np.ndarray, numbers: list[int] | None = None) -> Structure:
    n = xyz.shape[0]
    return Structure.from_atom_records(
        xyz=xyz,
        atom_name=["CA"] * n,
        element=["C"] * n,
        residue_name=["ALA"] * n,
        residue_number=numbers or list(range(1, n + 1)),
        chain_id=["A"] * n,
    )


class TestRebuildBackboneAdjustsByDefault:
    @pytest.mark.parametrize("path", [IDR_TRUTH, KN7], ids=["simulation frame", "cryo-EM"])
    def test_a_sound_structure_is_built_on_exactly_as_given(self, path: Path) -> None:
        given = prepare_ca_trace(read_structure(path)).reference.xyz
        report = rebuild_backbone(path, workers=1, progress=False)
        assert report.adjustment.level == "repair"
        assert not report.adjustment.moved
        assert np.array_equal(report.models[0].ca_xyz, given)
        # ...and so the whole model is what "off" builds, to the last bit.
        left = rebuild_backbone(path, adjust_ca="off", workers=1, progress=False)
        assert np.array_equal(report.models[0].xyz, left.models[0].xyz)
        assert "no alpha carbon needed moving: every one is where it was given" in report.summary()
        assert "A as given" not in report.summary()

    def test_an_unbuildable_trace_is_repaired_and_the_report_says_so(self) -> None:
        given = read_structure(SYNUCLEIN).xyz
        left = rebuild_backbone(SYNUCLEIN, adjust_ca="off", workers=1, progress=False)
        assert left.n_peptide_bonds_outside == 38 and left.n_unspanned_links == 59
        report = rebuild_backbone(SYNUCLEIN, workers=1, progress=False)
        assert report.ok
        assert report.n_peptide_bonds_outside == 0
        assert report.n_unspanned_links == 0
        assert report.n_forced_angles == 0
        # The validator, reading the model, finds no peptide bond to report either.
        assert len(validate_bonds(report.models[0]).of_class("peptide")) == 0
        # The model is built on exactly what the adjustment returns.
        trace = prepare_ca_trace(read_structure(SYNUCLEIN))
        expected, tally = adjust_alpha_carbons(given, trace.bonded_to_next)
        assert np.array_equal(report.models[0].ca_xyz, expected)
        assert report.adjustment == tally
        assert tally.moved and tally.n_links > 100
        # The input's own figures are still the input's.
        assert (report.ca_ca_min, report.ca_ca_max) == (left.ca_ca_min, left.ca_ca_max)
        assert (report.n_short_bonds, report.n_long_bonds) == (27, 1)
        text = report.summary()
        assert (
            f"{tally.n_moved} of 140 alpha carbon(s) moved so that a backbone can be built on "
            f"them (adjust_ca='repair'): root-mean-square {tally.rms_shift:.2f} A"
        ) in text
        assert (
            f"As given, {tally.n_links} bonded pair(s) were a distance apart no peptide spans"
            in text
        )
        assert "adjust_ca='off' keeps every alpha carbon where it was given" in text
        assert "MORE THAN A TENTH" not in text

    def test_strict_gives_every_peptide_bond_its_ideal_length(self) -> None:
        report = rebuild_backbone(SYNUCLEIN, adjust_ca="strict", workers=1, progress=False)
        assert report.adjustment.level == "strict"
        assert report.n_peptide_bonds_outside == 0
        assert report.c_n_min == pytest.approx(1.329, abs=1e-6)
        assert report.c_n_max == pytest.approx(1.329, abs=1e-6)
        assert "moved into the spacings and angles real structures keep to" in report.summary()
        assert "(adjust_ca='strict')" in report.summary()

    def test_strict_is_suggested_when_repair_leaves_many_angles_out(self) -> None:
        text = rebuild_backbone(SYNUCLEIN, workers=1, progress=False).summary()
        assert "That is more than a tenth: adjust_ca='strict' moves the alpha carbons" in text
        strict = rebuild_backbone(SYNUCLEIN, adjust_ca="strict", workers=1, progress=False)
        assert "more than a tenth" not in strict.summary()

    def test_an_unknown_level_is_refused_before_anything_is_read(self) -> None:
        with pytest.raises(InvalidParameterError, match="adjust_ca must be one of"):
            rebuild_backbone("no/such/file.pdb", adjust_ca="fix", progress=False)
        with pytest.raises(InvalidParameterError, match="adjust_ca must be one of"):
            backbone_for_trace(prepare_ca_trace(_ca_only(_helix(8))), adjust_ca="fix")

    def test_backbone_for_trace_adjusts_too(self) -> None:
        trace = prepare_ca_trace(read_structure(SYNUCLEIN))
        expected, _ = adjust_alpha_carbons(trace.reference.xyz, trace.bonded_to_next)
        assert np.array_equal(backbone_for_trace(trace).ca_xyz, expected)
        assert np.array_equal(
            backbone_for_trace(trace, adjust_ca="off").ca_xyz, trace.reference.xyz
        )

    def test_a_break_in_the_chain_is_not_pulled_together(self) -> None:
        """Segments are cut first: 9 A between consecutive residues is a break, not a link."""
        first = _helix(12)
        second = _helix(12) + (first[-1] - first[0]) + np.array([9.0, 0.0, 0.0])
        xyz = np.concatenate([first, second])
        report = rebuild_backbone(_ca_only(xyz), workers=1, progress=False)
        assert len(report.segments) == 2
        assert not report.adjustment.moved
        assert np.array_equal(report.models[0].ca_xyz, xyz)

    def test_a_real_models_cis_prolines_are_still_cis(self) -> None:
        report = rebuild_backbone(DNMT3A, workers=1, progress=False)
        assert report.n_unspanned_links == 0 and report.n_peptide_bonds_outside == 0
        assert (report.n_real_cis_links, report.diagnosis.n_built_cis_real) == (15, 15)
        assert report.diagnosis.n_built_cis_fallback == 0
        assert report.adjustment.n_cis_kept == 15


@pytest.mark.usefixtures("_xtclib")
class TestATrajectory:
    @pytest.fixture
    def _xtclib(self) -> None:
        pytest.importorskip("xtclib")

    def test_every_frame_is_adjusted_and_the_tally_is_their_sum(self) -> None:
        from dodo.io.xtc import read_xtc

        report = rebuild_backbone(
            SYNUCLEIN, trajectory=SYNUCLEIN_XTC, frames=[0, 5, 9], workers=1, progress=False
        )
        frames = read_xtc(SYNUCLEIN_XTC, frames=[0, 5, 9]).xyz
        bonded = report.trace.bonded_to_next
        total = CAAdjustment(level="repair")
        for model, frame in zip(report.models, frames, strict=True):
            expected, tally = adjust_alpha_carbons(frame, bonded)
            assert np.array_equal(model.ca_xyz, expected)
            total = total + tally
        assert report.adjustment == total
        assert (total.n_models, total.n_atoms) == (3, 420)
        assert report.n_peptide_bonds_outside == 0 and report.n_unspanned_links == 0
        assert f"{total.n_moved} of 420 alpha carbon(s) over all frames moved" in report.summary()

    @needs_two_cpus
    def test_a_pool_builds_what_this_process_builds(self) -> None:
        here = rebuild_backbone(SYNUCLEIN, trajectory=SYNUCLEIN_XTC, workers=1, progress=False)
        pool = rebuild_backbone(SYNUCLEIN, trajectory=SYNUCLEIN_XTC, workers=2, progress=False)
        assert pool.workers == 2
        assert pool.adjustment == here.adjustment
        for a, b in zip(here.models, pool.models, strict=True):
            assert np.array_equal(a.xyz, b.xyz)

    def test_off_writes_the_frames_own_alpha_carbons(self) -> None:
        from dodo.io.xtc import read_xtc

        report = rebuild_backbone(
            SYNUCLEIN,
            trajectory=SYNUCLEIN_XTC,
            frames=[3],
            adjust_ca="off",
            workers=1,
            progress=False,
        )
        assert np.array_equal(report.models[0].ca_xyz, read_xtc(SYNUCLEIN_XTC, frames=[3]).xyz[0])
        assert report.adjustment == CAAdjustment(level="off", n_models=1, n_atoms=140)


class TestTheCommandLine:
    def test_the_default_moves_and_off_does_not(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        given = read_structure(SYNUCLEIN).xyz
        moved, kept = tmp_path / "moved.pdb", tmp_path / "kept.pdb"
        assert main(["add-backbone", str(SYNUCLEIN), "-o", str(moved)]) == 0
        said = capsys.readouterr().err
        # The library's adjust_ca='...' is said as the flag it is here.
        assert "moved so that a backbone can be built on them (--adjust-ca repair)" in said
        assert "--adjust-ca off keeps every alpha carbon where it was given" in said
        assert "adjust_ca" not in said
        assert main(["add-backbone", str(SYNUCLEIN), "-o", str(kept), "--adjust-ca", "off"]) == 0
        said = capsys.readouterr().err
        assert "every alpha carbon is exactly where it was given (--adjust-ca off)" in said
        assert "the default, --adjust-ca repair, moves the ones no backbone can be built on" in said
        assert np.array_equal(read_structure(kept).ca_xyz, given)
        assert np.max(np.linalg.norm(read_structure(moved).ca_xyz - given, axis=1)) > 0.5
        # What was written validates: no peptide bond outside the window, read back from PDB.
        assert len(validate_bonds(read_structure(moved)).of_class("peptide")) == 0
        assert len(validate_bonds(read_structure(kept)).of_class("peptide")) == 38

    def test_strict_is_accepted_and_anything_else_is_a_usage_error(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        out = tmp_path / "out.pdb"
        assert (
            main(["add-backbone", str(SYNUCLEIN), "-o", str(out), "--adjust-ca", "strict", "-q"])
            == 0
        )
        capsys.readouterr()
        with pytest.raises(SystemExit) as stopped:
            main(["add-backbone", str(SYNUCLEIN), "-o", str(out), "--adjust-ca", "fix", "-q"])
        assert stopped.value.code == 64
        assert "--adjust-ca" in capsys.readouterr().err
