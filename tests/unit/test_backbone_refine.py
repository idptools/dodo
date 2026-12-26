"""Tests for the backbone refinement pass.

Refinement holds every alpha carbon fixed and rotates each peptide unit about the CA-CA axis --
the single degree of freedom a rigid peptide unit has once both alpha carbons are pinned. It is
scored on four things at once: N-CA-C angle, steric clashes, phi/psi plausibility, and not
disturbing what was already good.

That "at once" is the whole difficulty, and the tests here exist because two separate attempts at
the weighting made things worse in ways that a single-criterion check would have called a success:

* the first weighting improved bond angles while pushing dihedrals *out* of their basins, from
  87.9% down to 68.4%;
* the clash term initially counted covalent bonds as clashes -- 14,859 fake contacts against one
  real one, because an N-CA bond at 1.458 A trivially fails a 1.0 A separation test. Any weighting
  tuned against that signal is tuned against noise.

So the central test is :meth:`TestRefinementHelps.test_every_criterion_improves_or_holds`: nothing
is allowed to regress in exchange for something else improving.
"""

from __future__ import annotations

from pathlib import Path
from typing import ClassVar

import numpy as np
import pytest

from dodo.constants import (
    C_N_CA_ANGLE,
    C_N_PEPTIDE_BOND_LENGTH,
    C_O_BOND_LENGTH,
    CA_C_BOND_LENGTH,
    CA_C_N_ANGLE,
    CA_CA_BOND_LENGTH,
    N_CA_BOND_LENGTH,
    N_CA_C_ANGLE,
)
from dodo.construct.backbone_refine import refine_backbone
from dodo.construct.ca_backbone import backbone_from_ca
from dodo.exceptions import GeometryError, InvalidParameterError
from dodo.io import read_structure

FIXTURES = Path(__file__).resolve().parents[1] / "data" / "structures"
TRUTH = FIXTURES / "idr_frame_backbone.pdb"


def _truth() -> dict[str, np.ndarray]:
    structure = read_structure(TRUTH)
    names = np.asarray([str(n) for n in structure.atom_name])
    return {atom: structure.xyz[names == atom] for atom in ("N", "CA", "C", "O")}


def _angles(n_xyz: np.ndarray, ca: np.ndarray, c_xyz: np.ndarray) -> np.ndarray:
    """N-CA-C bond angle at every residue, in degrees."""
    a = n_xyz - ca
    b = c_xyz - ca
    cosine = np.sum(a * b, axis=1) / (np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1))
    return np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))


def _dihedral(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> np.ndarray:
    """IUPAC dihedral p0-p1-p2-p3 in degrees: 180 for trans, 0 for cis.

    The first vector runs from p1 back to p0. It used to run forward, p0 to p1, which turns every
    dihedral by 180 degrees -- and :func:`_in_populated_region` then read phi near +70 and psi
    near -45 for an extended chain, found NOTHING in the populated regions (0.000 for truth, for
    the unrefined placement and for the refined one alike), and the criterion built on it
    compared zero with zero.
    """
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    axis = b1 / np.linalg.norm(b1, axis=1)[:, None]
    v = b0 - np.sum(b0 * axis, axis=1)[:, None] * axis
    w = b2 - np.sum(b2 * axis, axis=1)[:, None] * axis
    return np.degrees(np.arctan2(np.sum(np.cross(axis, v) * w, axis=1), np.sum(v * w, axis=1)))


def _phi_psi(n_xyz: np.ndarray, ca: np.ndarray, c_xyz: np.ndarray) -> tuple[np.ndarray, ...]:
    phi = _dihedral(c_xyz[:-1], n_xyz[1:], ca[1:], c_xyz[1:])
    psi = _dihedral(n_xyz[:-1], ca[:-1], c_xyz[:-1], n_xyz[1:])
    return phi, psi


def _in_populated_region(phi: np.ndarray, psi: np.ndarray) -> float:
    """Fraction of residues in the part of the map real IDRs actually occupy.

    Measured on 19,602 phi/psi pairs from all-atom IDR simulation: the distribution is dominated by
    extended and PPII geometry with a median around phi -107, psi +122 -- NOT the alpha-helical
    basin a folded-protein intuition reaches for. A generous box around that, plus the left-handed
    region glycine uses.
    """
    extended = (phi > -180) & (phi < -30) & ((psi > 60) | (psi < -150))
    helical = (phi > -160) & (phi < -30) & (psi > -80) & (psi < 10)
    left = (phi > 20) & (phi < 100) & (psi > 0) & (psi < 100)
    return float(np.mean(extended | helical | left))


def _contacts_beyond_three_bonds(
    ca: np.ndarray, n_xyz: np.ndarray, c_xyz: np.ndarray, o_xyz: np.ndarray
) -> list[tuple[int, int, float]]:
    """Return backbone pairs more than three bonds apart and closer than the validator allows.

    Atoms are N, CA, C, O per residue, and each pair is ``(atom, atom, separation)``. Bonds are
    counted by WALKING the graph -- N-CA, CA-C, C-O and C to the next N -- three steps out from
    every atom, so the answer does not lean on the arithmetic the refinement counts bonds with.
    """
    from dodo.validate.clashes import contact_limit

    n_res = ca.shape[0]
    size = 4 * n_res
    bonded = np.zeros((size, size), dtype=np.int64)
    for residue in range(n_res):
        nitrogen, alpha, carbon, oxygen = (4 * residue + k for k in range(4))
        pairs = [(nitrogen, alpha), (alpha, carbon), (carbon, oxygen)]
        if residue + 1 < n_res:
            pairs.append((carbon, 4 * (residue + 1)))
        for first, second in pairs:
            bonded[first, second] = bonded[second, first] = 1
    reached = np.eye(size, dtype=np.int64)
    within_three = reached > 0
    for _ in range(3):
        reached = (reached @ bonded > 0).astype(np.int64)
        within_three |= reached > 0

    elements = ["N", "C", "C", "O"] * n_res
    table = {(a, b): contact_limit(a, b) for a in "NCO" for b in "NCO"}
    limits = np.array([[table[a, b] for b in elements] for a in elements])
    xyz = np.stack([n_xyz, ca, c_xyz, o_xyz], axis=1).reshape(-1, 3)
    separation = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
    found = ~within_three & (separation < limits)
    return [(int(a), int(b), float(separation[a, b])) for a, b in np.argwhere(np.triu(found))]


@pytest.fixture(scope="module")
def initial() -> tuple[np.ndarray, ...]:
    """Alpha carbons plus the unrefined placement, which refinement is asked to improve."""
    truth = _truth()
    ca = truth["CA"]
    start = backbone_from_ca(ca)
    return ca, start.n_xyz, start.c_xyz, start.o_xyz


class TestInvariants:
    """What refinement is structurally forbidden to change."""

    def test_alpha_carbons_are_untouched(self, initial) -> None:
        """Alpha carbons are DODO's answer, and this pass is not allowed to revise them."""
        ca, n_xyz, c_xyz, _ = initial
        before = ca.copy()
        refine_backbone(ca, n_xyz, c_xyz)
        assert np.array_equal(ca, before), "refinement mutated the alpha carbons it was given"

    def test_inputs_are_not_mutated(self, initial) -> None:
        """Callers keep the unrefined placement to compare against, so it must survive the call."""
        ca, n_xyz, c_xyz, _ = initial
        n_before, c_before = n_xyz.copy(), c_xyz.copy()
        refine_backbone(ca, n_xyz, c_xyz)
        assert np.array_equal(n_xyz, n_before)
        assert np.array_equal(c_xyz, c_before)

    @pytest.mark.parametrize(
        ("bond", "ideal"),
        [
            ("N-CA", N_CA_BOND_LENGTH),
            ("CA-C", CA_C_BOND_LENGTH),
            ("C-O", C_O_BOND_LENGTH),
        ],
    )
    def test_bonds_to_alpha_carbons_stay_exact(self, initial, bond: str, ideal: float) -> None:
        """A rigid unit rotated about the CA-CA axis cannot change a bond length.

        So this is really a test that the rotation is a rotation. Trading bond length for a better
        angle would be the easiest way for this pass to "improve" its score while producing a worse
        structure.

        The peptide C-N bond is deliberately not in this list; see
        :meth:`test_peptide_bond_absorbs_non_ideal_input_spacing`.
        """
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz)
        observed = {
            "N-CA": np.linalg.norm(result.n_xyz - ca, axis=1),
            "CA-C": np.linalg.norm(result.c_xyz - ca, axis=1),
            "C-O": np.linalg.norm(result.o_xyz - result.c_xyz, axis=1),
        }[bond]
        assert np.allclose(observed, ideal, atol=1e-6), (
            f"{bond} drifted to {observed.min():.4f}-{observed.max():.4f} A"
        )

    def test_peptide_bond_is_exact_on_an_ideally_spaced_trace(self) -> None:
        """On the traces DODO actually produces, C-N comes out constant.

        The walk engine emits exactly 3.81 A and STARLING output is projected onto it, so this is
        the case that matters in practice: every unit is the 3.81 A design unit, whose C-N is
        1.3290 A by construction (the ideal bond angles alone would span 3.804 A; the unit's
        two angles are opened by 0.4 degrees to span 3.81).
        """
        import dodo

        ca = dodo.build_from_sequence("GRNQNGGGYQNYNNQGYQGHGGQHQNNYNQY", seed=0).models[0].ca_xyz
        assert np.allclose(np.linalg.norm(np.diff(ca, axis=0), axis=1), 3.81, atol=1e-6)
        start = backbone_from_ca(ca)
        result = refine_backbone(ca, start.n_xyz, start.c_xyz)
        peptide = np.linalg.norm(result.n_xyz[1:] - result.c_xyz[:-1], axis=1)
        assert peptide.std() < 1e-6, "C-N varies on a uniformly spaced trace"
        assert abs(float(peptide.mean()) - C_N_PEPTIDE_BOND_LENGTH) < 0.005

    def test_a_trans_peptide_spans_its_own_alpha_carbons(self, initial) -> None:
        """Real spacing is not 3.81 A, and the peptide bond no longer pays for the difference.

        This test used to assert the opposite: one rigid unit sized for 3.81 A, the discrepancy
        landing in the C-N bond one for one (r > 0.99 against the input spacing), and a note
        saying so. The ground-truth fixture is a real simulation frame spanning 3.747-3.877 A:
        MEASURED with that unit its peptide bonds ran 1.288-1.376 A. The unit now flexes its two
        bond angles to the spacing it is given, as real peptides do, so on spacing a trans
        peptide can span there is nothing to absorb and nothing to report.
        """
        from dodo.construct.backbone_refine import trans_flex_range

        ca, n_xyz, c_xyz, _ = initial
        spacing = np.linalg.norm(np.diff(ca, axis=0), axis=1)
        assert spacing.std() > 1e-3, "fixture no longer has non-uniform spacing; test is void"
        shortest, longest = trans_flex_range()
        assert shortest < spacing.min() and spacing.max() < longest

        for backend in ("numpy", "numba"):
            result = refine_backbone(ca, n_xyz, c_xyz, backend=backend)
            peptide = np.linalg.norm(result.n_xyz[1:] - result.c_xyz[:-1], axis=1)
            assert float(np.abs(peptide - C_N_PEPTIDE_BOND_LENGTH).max()) < 1e-9, backend
            assert not any("Regularize" in note for note in result.notes), result.notes

    def test_spacing_no_trans_peptide_spans_lands_in_the_bond_and_is_reported(
        self, initial
    ) -> None:
        """Beyond what the unit flexes to, the C-N bond takes the rest and the caller is told.

        Refinement is not free to fix it (the alpha carbons are fixed input), so the requirement
        is that it says so. Silently returning a 1.40 A peptide bond is the failure mode here.
        """
        from dodo.construct.backbone_refine import trans_flex_range

        ca, _, _, _ = initial
        ca = ca * 1.05  # every virtual bond 5% longer: 3.93-4.07 A
        spacing = np.linalg.norm(np.diff(ca, axis=0), axis=1)
        assert spacing.min() > trans_flex_range()[1]
        start = backbone_from_ca(ca)
        result = refine_backbone(ca, start.n_xyz, start.c_xyz)
        peptide = np.linalg.norm(result.n_xyz[1:] - result.c_xyz[:-1], axis=1)
        assert float(peptide.min()) > C_N_PEPTIDE_BOND_LENGTH + 0.001
        assert np.corrcoef(spacing, peptide)[0, 1] > 0.99
        assert any("Regularize" in note for note in result.notes), (
            f"non-ideal spacing was not reported; notes were {result.notes}"
        )

    def test_output_is_finite(self, initial) -> None:
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz)
        for name, array in (("N", result.n_xyz), ("C", result.c_xyz), ("O", result.o_xyz)):
            assert np.isfinite(array).all(), f"{name} contains non-finite coordinates"


class TestRefinementHelps:
    def test_the_objective_goes_down(self, initial) -> None:
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz)
        assert result.energy_after <= result.energy_before

    def test_every_criterion_improves_or_holds(self, initial) -> None:
        """The test the first two weightings would have failed.

        Refinement optimises four things at once, and a weighting that buys one with another is
        worse than not refining. Each criterion is checked separately against the unrefined
        placement, with a small tolerance so noise in an already-good measure is not a failure.
        """
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz)

        angle_before = float(np.std(_angles(n_xyz, ca, c_xyz)[1:-1]))
        angle_after = float(np.std(_angles(result.n_xyz, ca, result.c_xyz)[1:-1]))
        assert angle_after <= angle_before + 0.1, (
            f"N-CA-C spread worsened: {angle_before:.2f} -> {angle_after:.2f} deg"
        )

        before = _in_populated_region(*_phi_psi(n_xyz, ca, c_xyz))
        after = _in_populated_region(*_phi_psi(result.n_xyz, ca, result.c_xyz))
        # The measure has to be READING the chain for the comparison to mean anything: with the
        # dihedral turned by 180 degrees both sides were exactly zero and this passed regardless.
        truth = _truth()
        assert _in_populated_region(*_phi_psi(truth["N"], ca, truth["C"])) > 0.9
        assert before > 0.9, f"only {before:.3f} of the unrefined placement reads as populated"
        assert after >= before - 0.02, (
            f"fraction of residues in populated phi/psi regions fell: {before:.3f} -> {after:.3f}"
        )

    def test_bond_angles_approach_ideal(self, initial) -> None:
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz)
        after = _angles(result.n_xyz, ca, result.c_xyz)[1:-1]
        assert abs(float(np.mean(after)) - N_CA_C_ANGLE) < 2.0
        # Real IDR backbone holds this angle to about 2.8 degrees; allow a little more.
        assert float(np.std(after)) < 5.0

    @pytest.mark.parametrize("atom", ["N", "C", "O"])
    def test_accuracy_against_truth_improves(self, initial, atom: str) -> None:
        """Refinement is scored on physics, but it must not walk *away* from the real answer.

        Nothing in the objective mentions the true coordinates, so this could in principle come out
        either way. It is the check that the physical terms are proxies for something real.
        """
        ca, n_xyz, c_xyz, o_xyz = initial
        truth = _truth()
        result = refine_backbone(ca, n_xyz, c_xyz)
        start = {"N": n_xyz, "C": c_xyz, "O": o_xyz}[atom]
        end = {"N": result.n_xyz, "C": result.c_xyz, "O": result.o_xyz}[atom]
        before = float(np.mean(np.linalg.norm(start - truth[atom], axis=1)))
        after = float(np.mean(np.linalg.norm(end - truth[atom], axis=1)))
        assert after <= before + 0.02, f"{atom} error grew: {before:.3f} -> {after:.3f} A"


class TestClashes:
    def test_covalent_bonds_are_not_counted_as_clashes(self, initial) -> None:
        """The 14,859-fake-contacts bug.

        An N-CA bond is 1.458 A, so any clash test that does not exclude bonded and near-bonded
        atoms fires on every residue in the chain. The symptom was not a crash but a useless
        gradient: the clash term dominated the objective with signal that no rotation could reduce.

        A clean chain refined against itself should report essentially no clashes.
        """
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz)
        placed = np.vstack([result.n_xyz, ca, result.c_xyz, result.o_xyz])
        residue = np.tile(np.arange(ca.shape[0]), 4)
        gaps = np.linalg.norm(placed[:, None, :] - placed[None, :, :], axis=2)
        far_apart = np.abs(residue[:, None] - residue[None, :]) > 2
        assert int(np.sum((gaps < 2.5) & far_apart)) // 2 == 0

    def test_obstacles_are_avoided(self, initial) -> None:
        """An obstacle placed on an atom must move it.

        Obstacles are how a rebuilt region learns about the folded domains around it, so this
        failing means backbone placement inside a real structure ignores the protein it sits in.
        """
        ca, n_xyz, c_xyz, _ = initial
        target = 20
        obstacle = c_xyz[target][None, :].copy()
        result = refine_backbone(ca, n_xyz, c_xyz, obstacles=obstacle)
        moved = float(np.linalg.norm(result.c_xyz[target] - c_xyz[target]))
        assert moved > 0.5, f"atom sitting on an obstacle moved only {moved:.3f} A"
        assert float(np.linalg.norm(result.c_xyz[target] - obstacle[0])) > moved / 2

    def test_empty_obstacles_are_accepted(self, initial) -> None:
        """A region with nothing around it is normal, not an edge case to crash on."""
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz, obstacles=np.zeros((0, 3)))
        assert np.isfinite(result.n_xyz).all()

    def test_the_contact_limits_are_the_validators(self) -> None:
        """What the refinement will not go below is read from the validator, not restated."""
        from dodo.construct.backbone_refine import contact_limits
        from dodo.validate.clashes import contact_limit

        limits = contact_limits()
        elements = ("N", "C", "O")
        assert limits.shape == (3, 3)
        for row, first in enumerate(elements):
            for column, second in enumerate(elements):
                assert limits[row, column] == contact_limit(first, second)
        assert not limits.flags.writeable, "one shared table: nothing may write to it"

    def test_no_pair_more_than_three_bonds_apart_is_left_in_contact(self, initial) -> None:
        """The pairs that sit four and five bonds apart are contacts like any other.

        A carbonyl oxygen against the next residue's carbon or oxygen, a carbon against the next
        oxygen: set by phi and psi alone and checked by the validator, and for a long time not
        scored here because everything within four bonds was left out. MEASURED on this chain
        with them left out: one such pair inside the validator's limit after refinement. On the
        numpy path, so that it is checked where the compiled kernel is not installed too.
        """
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz, backend="numpy")
        assert _contacts_beyond_three_bonds(ca, result.n_xyz, result.c_xyz, result.o_xyz) == []


class TestControl:
    def test_zero_sweeps_still_canonicalizes(self, initial) -> None:
        """``max_sweeps=0`` runs no refinement but is not an identity.

        Entry re-places every unit from the canonical peptide geometry at the azimuth measured off
        the input, which is what makes the search one-parameter-per-unit. So zero sweeps gives
        "snapped to ideal geometry, not otherwise adjusted" rather than the input back. Worth
        pinning down, because it is the natural way to ask for an unrefined baseline and the
        distinction is invisible in the output file.
        """
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz, max_sweeps=0)
        assert result.sweeps == 0
        assert result.energy_after == result.energy_before
        # Snapped, so not identical -- but close, and with the alpha-carbon bonds now exact.
        assert not np.allclose(result.n_xyz, n_xyz)
        assert float(np.max(np.linalg.norm(result.n_xyz - n_xyz, axis=1))) < 0.5
        assert np.allclose(np.linalg.norm(result.n_xyz - ca, axis=1), N_CA_BOND_LENGTH, atol=1e-6)

    def test_convergence_is_reported(self, initial) -> None:
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz, max_sweeps=100)
        assert result.converged
        assert result.sweeps < 100

    def test_stopping_early_is_reported_as_unconverged(self, initial) -> None:
        """A caller must be able to tell a finished refinement from one that ran out of sweeps."""
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz, max_sweeps=1)
        assert not result.converged

    def test_is_deterministic(self, initial) -> None:
        """Coordinate descent over a fixed candidate set; two runs must agree exactly."""
        ca, n_xyz, c_xyz, _ = initial
        first = refine_backbone(ca, n_xyz, c_xyz)
        second = refine_backbone(ca, n_xyz, c_xyz)
        assert np.array_equal(first.n_xyz, second.n_xyz)
        assert np.array_equal(first.c_xyz, second.c_xyz)

    def test_notes_report_the_resulting_angle(self, initial) -> None:
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz)
        assert result.notes
        assert "N-CA-C" in result.notes[0]


def _with_fixed_ends(initial) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return the table placement with its two end residues made fixed neighbours.

    Residues 0 and n-1 get their true N, C and O; N of residue 1 and C and O of residue n-2 --
    the atoms bonded to them -- get theirs too. Everything else is as the table placed it.
    """
    ca, n_xyz, c_xyz, o_xyz = initial
    truth = _truth()
    n, c, o = n_xyz.copy(), c_xyz.copy(), o_xyz.copy()
    for row in (0, -1):
        n[row], c[row], o[row] = truth["N"][row], truth["C"][row], truth["O"][row]
    n[1] = truth["N"][1]
    c[-2], o[-2] = truth["C"][-2], truth["O"][-2]
    return ca, n, c, o


class TestFixedEnds:
    """A region can be refined between residues that do not move.

    Where a rebuilt region is bonded to a folded residue, that residue and the atoms bonded to
    it are not the refinement's to place. ``fixed_first`` / ``fixed_last`` say so: the end
    residue is a fixed neighbour, the peptide joining it to the region is never turned, and the
    region's own first and last residues are scored against real atoms. Before this a region
    was refined alone, its two end residues outside the objective, and the seam atoms were put
    on afterwards.
    """

    def test_the_fixed_atoms_come_back_exactly_as_given(self, initial) -> None:
        ca, n, c, o = _with_fixed_ends(initial)
        result = refine_backbone(
            ca, n, c, o_xyz=o, fixed_first=True, fixed_last=True, backend="numpy"
        )
        assert result.sweeps > 0
        for atoms, given, rows in (
            (result.n_xyz, n, (0, 1, -1)),
            (result.c_xyz, c, (0, -2, -1)),
            (result.o_xyz, o, (0, -2, -1)),
        ):
            for row in rows:
                assert np.array_equal(atoms[row], given[row])
        # ...and everything between them was refined: bonds exact, the angle near ideal.
        assert not np.allclose(result.c_xyz[1:-2], c[1:-2])
        assert np.allclose(np.linalg.norm(result.c_xyz[1:-2] - ca[1:-2], axis=1), CA_C_BOND_LENGTH)

    @pytest.mark.parametrize("end", ["first", "last"])
    def test_the_region_residue_beside_a_fixed_end_is_scored(self, initial, end: str) -> None:
        """Moving a fixed seam atom changes the objective by that residue's own angle term.

        Angle term only, no sweeps: the objective is half the sum over units of
        ``0.124 * (N-CA-C - 111)^2`` at the residues each unit touches, and the residue beside a
        fixed end is touched by one unit. With its end unscored, as it used to be, moving the
        atom would change nothing.
        """
        ca, n, c, o = _with_fixed_ends(initial)
        row = 1 if end == "first" else -2
        weights = {"angle_weight": 0.124, "clash_weight": 0.0, "rama_weight": 0.0}

        def reading(n_xyz: np.ndarray, c_xyz: np.ndarray) -> tuple[float, float]:
            result = refine_backbone(
                ca,
                n_xyz,
                c_xyz,
                o_xyz=o,
                fixed_first=True,
                fixed_last=True,
                backend="numpy",
                max_sweeps=0,
                **weights,
            )
            angle = float(_angles(result.n_xyz, ca, result.c_xyz)[row])
            return result.energy_before, angle

        before, angle_before = reading(n, c)
        moved_n, moved_c = n.copy(), c.copy()
        # Swing the fixed atom a little about its own alpha carbon, towards the next one.
        target = moved_n if end == "first" else moved_c
        toward = ca[row + (1 if end == "first" else -1)] - ca[row]
        bond = target[row] - ca[row]
        swung = bond + 0.4 * toward / np.linalg.norm(toward)
        target[row] = ca[row] + swung * np.linalg.norm(bond) / np.linalg.norm(swung)
        after, angle_after = reading(moved_n, moved_c)

        assert abs(angle_after - angle_before) > 5.0
        assert 80.0 < angle_before < 160.0 and 80.0 < angle_after < 160.0
        expected = 0.5 * 0.124 * ((angle_after - 111.0) ** 2 - (angle_before - 111.0) ** 2)
        assert after - before == pytest.approx(expected, rel=1e-9)

    def test_a_fixed_end_needs_its_oxygen(self, initial) -> None:
        ca, n, c, o = _with_fixed_ends(initial)
        with pytest.raises(InvalidParameterError, match="o_xyz"):
            refine_backbone(ca, n, c, fixed_first=True)
        broken = o.copy()
        broken[0] = np.nan
        with pytest.raises(GeometryError, match="o_xyz"):
            refine_backbone(ca, n, c, o_xyz=broken, fixed_first=True)
        with pytest.raises(GeometryError, match="o_xyz"):
            refine_backbone(ca, n, c, o_xyz=o[:-1], fixed_last=True)

    def test_nothing_between_two_fixed_ends_is_refused(self, initial) -> None:
        """Three residues with both ends fixed leave no unit to turn: said, not silently skipped."""
        ca, n, c, o = _with_fixed_ends(initial)
        with pytest.raises(GeometryError, match="no peptide unit to turn"):
            refine_backbone(ca[:3], n[:3], c[:3], o_xyz=o[:3], fixed_first=True, fixed_last=True)

    def test_one_fixed_end_leaves_the_other_a_free_terminus(self, initial) -> None:
        """Only the fixed end is held; the other is re-derived off its refined unit as before."""
        ca, n, c, o = _with_fixed_ends(initial)
        result = refine_backbone(ca, n, c, o_xyz=o, fixed_first=True, backend="numpy")
        assert np.array_equal(result.n_xyz[1], n[1])
        assert np.array_equal(result.c_xyz[0], c[0])
        assert not np.array_equal(result.c_xyz[-1], c[-1])
        assert _angles(result.n_xyz, ca, result.c_xyz)[-1] == pytest.approx(N_CA_C_ANGLE, abs=1e-6)


class TestAzimuthPrior:
    """The refinement can be told how sure each placement is, and holds the sure ones.

    A unit pays ``strength * (1 - cos(a - a0))`` for turning away from the azimuth ``a0`` it was
    handed. Without it every starting placement was equally disposable, and the refinement
    turned units the lookup table was nearly certain about: MEASURED on 6kn7 reduced to alpha
    carbons, strand residues still strand by DSSP went from 91% as placed to 73% once refined.
    """

    def test_no_prior_and_a_prior_of_zero_are_the_same_refinement(self, initial) -> None:
        ca, n_xyz, c_xyz, _ = initial
        plain = refine_backbone(ca, n_xyz, c_xyz, backend="numpy")
        zero = refine_backbone(
            ca, n_xyz, c_xyz, backend="numpy", azimuth_prior=np.zeros(ca.shape[0] - 1)
        )
        assert np.array_equal(plain.n_xyz, zero.n_xyz)
        assert np.array_equal(plain.c_xyz, zero.c_xyz)
        assert plain.energy_after == zero.energy_after

    def test_a_strong_prior_holds_the_units_it_is_given_for(self, initial) -> None:
        """Units held hard stay at the placement; the rest are refined as before."""
        ca, n_xyz, c_xyz, _ = initial
        placed = refine_backbone(ca, n_xyz, c_xyz, backend="numpy", max_sweeps=0)
        free = refine_backbone(ca, n_xyz, c_xyz, backend="numpy")
        strength = np.zeros(ca.shape[0] - 1)
        held = np.arange(20, 30)
        strength[held] = 1.0e6
        result = refine_backbone(ca, n_xyz, c_xyz, backend="numpy", azimuth_prior=strength)
        assert np.abs(free.azimuths[held] - placed.azimuths[held]).max() > 5.0, (
            "the free refinement left these units where they were, so this proves nothing"
        )
        assert np.array_equal(result.azimuths[held], placed.azimuths[held])
        assert np.array_equal(result.c_xyz[held], placed.c_xyz[held])
        moved = np.abs(result.azimuths - placed.azimuths) > 5.0
        assert moved.any() and not moved[held].any()

    def test_the_prior_costs_what_it_says(self, initial) -> None:
        """Half of ``strength * (1 - cos)`` per unit, the objective being half the unit sum.

        Angle, clash and Ramachandran terms off, so the prior is the whole objective: zero where
        the refinement starts, and after one sweep still zero -- nothing is gained by moving.
        """
        ca, n_xyz, c_xyz, _ = initial
        only = {"angle_weight": 0.0, "clash_weight": 0.0, "rama_weight": 0.0}
        strength = np.full(ca.shape[0] - 1, 3.0)
        result = refine_backbone(
            ca, n_xyz, c_xyz, backend="numpy", azimuth_prior=strength, max_sweeps=2, **only
        )
        assert result.energy_before == 0.0
        assert result.energy_after == 0.0
        placed = refine_backbone(ca, n_xyz, c_xyz, backend="numpy", max_sweeps=0)
        assert np.array_equal(result.azimuths, placed.azimuths)

    def test_a_malformed_prior_is_refused(self, initial) -> None:
        ca, n_xyz, c_xyz, _ = initial
        with pytest.raises(GeometryError, match="azimuth_prior"):
            refine_backbone(ca, n_xyz, c_xyz, azimuth_prior=np.zeros(ca.shape[0]))
        bad = np.zeros(ca.shape[0] - 1)
        bad[3] = -1.0
        with pytest.raises(InvalidParameterError, match="azimuth_prior"):
            refine_backbone(ca, n_xyz, c_xyz, azimuth_prior=bad)
        bad[3] = np.nan
        with pytest.raises(InvalidParameterError, match="azimuth_prior"):
            refine_backbone(ca, n_xyz, c_xyz, azimuth_prior=bad)


class TestResidueClasses:
    """Phi and psi are scored on the residue's own Ramachandran map when the refinement is told.

    One map for every residue made a glycine an L-amino acid. MEASURED on 6kn7 reduced to its
    alpha carbons: of 250 glycines whose true phi is positive, 53% were built with a positive
    phi on the one map and 87% on their own.
    """

    def test_classes_come_from_the_residue_names(self) -> None:
        """Glycine and proline each have a map of their own; everything else shares one."""
        from dodo.construct.backbone_refine import (
            RESIDUE_CLASS_ANY,
            RESIDUE_CLASS_GLY,
            RESIDUE_CLASS_PRO,
            residue_classes,
        )

        names = ["ALA", "GLY", "PRO", "gly", "pro", "UNK", "X", "MSE"]
        a, g, p = RESIDUE_CLASS_ANY, RESIDUE_CLASS_GLY, RESIDUE_CLASS_PRO
        assert residue_classes(names).tolist() == [a, g, p, g, p, a, a, a]
        assert residue_classes(np.array(names)).tolist() == [a, g, p, g, p, a, a, a]
        assert residue_classes([]).shape == (0,)

    def test_no_classes_is_the_one_map_for_every_residue(self, initial) -> None:
        from dodo.construct.backbone_refine import RESIDUE_CLASS_ANY

        ca, n_xyz, c_xyz, _ = initial
        plain = refine_backbone(ca, n_xyz, c_xyz, backend="numpy")
        same = refine_backbone(
            ca,
            n_xyz,
            c_xyz,
            backend="numpy",
            residue_classes=np.full(ca.shape[0], RESIDUE_CLASS_ANY),
        )
        assert np.array_equal(plain.n_xyz, same.n_xyz) and np.array_equal(plain.c_xyz, same.c_xyz)
        assert plain.energy_after == same.energy_after

    def test_each_residue_is_scored_on_its_own_map(self, initial) -> None:
        """The Ramachandran term alone equals ``20 * map[class][phi, psi]^2`` summed by residue.

        Every interior residue is seen by the unit on each side of it and the objective halves
        the sum over units, so each counts once. Classes mixed along the chain, so that a
        lookup in the wrong map cannot pass.
        """
        from dodo.construct.backbone_refine import _RAMA_TABLES

        ca, n_xyz, c_xyz, _ = initial
        classes = np.random.default_rng(3).integers(0, _RAMA_TABLES.shape[0], size=ca.shape[0])
        only = {"angle_weight": 0.0, "clash_weight": 0.0, "rama_weight": 20.0}
        result = refine_backbone(
            ca, n_xyz, c_xyz, backend="numpy", max_sweeps=0, residue_classes=classes, **only
        )
        phi, psi = _phi_psi(result.n_xyz, ca, result.c_xyz)
        expected = 0.0
        for residue in range(1, ca.shape[0] - 1):
            i = int((phi[residue - 1] + 180.0) // 30)
            j = int((psi[residue] + 180.0) // 30)
            expected += 20.0 * _RAMA_TABLES[classes[residue], min(i, 11), min(j, 11)] ** 2
        assert result.energy_before == pytest.approx(expected, rel=1e-9)
        one_map = refine_backbone(ca, n_xyz, c_xyz, backend="numpy", max_sweeps=0, **only)
        assert abs(one_map.energy_before - expected) > 1.0

    def test_the_proline_map_shuts_out_a_phi_the_ring_forbids(self) -> None:
        """Every phi outside -120 to -30 degrees costs a proline more than any other residue pays.

        The general map all but gives the -180 to -150 bin away, which is how prolines on a
        STARLING trace came out with a phi their ring can't close on.
        """
        from dodo.construct.backbone_refine import (
            _RAMA_TABLES,
            RESIDUE_CLASS_ANY,
            RESIDUE_CLASS_PRO,
        )

        proline = _RAMA_TABLES[RESIDUE_CLASS_PRO]
        assert proline[[0, 1, 5, 6, 7, 8, 9, 10, 11]].min() > _RAMA_TABLES[RESIDUE_CLASS_ANY].max()
        assert proline[3:5].min(axis=1).max() < 0.3  # -90 to -30, where real prolines are
        assert _RAMA_TABLES[RESIDUE_CLASS_ANY][0].min() < 0.5

    def test_a_proline_before_a_proline_has_a_map_of_its_own(self) -> None:
        """A psi the next ring forbids costs more there, but never as much as a phi of its own."""
        from dodo.construct.backbone_refine import (
            _RAMA_PENALTY_PRO_PRO,
            _RAMA_TABLES,
            RESIDUE_CLASS_PRO,
        )

        proline, pair = _RAMA_TABLES[RESIDUE_CLASS_PRO], np.asarray(_RAMA_PENALTY_PRO_PRO)
        assert np.all(pair >= proline)
        # phi -90 to -30, where the ring holds it; psi -120 to -60, where the next one's CD is.
        assert pair[3:5, 2:4].min() == 3.0 and proline[3:5, 2:4].max() < 2.0
        assert pair[3:5, 10:].max() < 1.0  # psi 120 to 180, where real ones are
        ring_forbids = pair[[0, 1, 5, 6, 7, 8, 9, 10, 11]]
        assert ring_forbids.min() > 3.0

    def test_only_a_proline_minds_a_proline_after_it(self, initial) -> None:
        """The Ramachandran term alone, with every residue flagged as before a proline."""
        from dodo.construct.backbone_refine import _ALL_RAMA_TABLES, RESIDUE_CLASS_PRO

        ca, n_xyz, c_xyz, _ = initial
        flagged = np.ones(ca.shape[0], dtype=bool)
        only = {"angle_weight": 0.0, "clash_weight": 0.0, "rama_weight": 20.0, "max_sweeps": 0}
        plain = refine_backbone(ca, n_xyz, c_xyz, backend="numpy", **only)
        same = refine_backbone(ca, n_xyz, c_xyz, backend="numpy", before_proline=flagged, **only)
        assert same.energy_before == plain.energy_before

        prolines = np.full(ca.shape[0], RESIDUE_CLASS_PRO)
        result = refine_backbone(
            ca,
            n_xyz,
            c_xyz,
            backend="numpy",
            residue_classes=prolines,
            before_proline=flagged,
            **only,
        )
        phi, psi = _phi_psi(result.n_xyz, ca, result.c_xyz)
        i = np.clip((phi[:-1] + 180.0) // 30, 0, 11).astype(int)
        j = np.clip((psi[1:] + 180.0) // 30, 0, 11).astype(int)
        expected = 20.0 * float(np.sum(_ALL_RAMA_TABLES[-1][i, j] ** 2))
        assert result.energy_before == pytest.approx(expected, rel=1e-9)

    def test_the_backends_agree_on_pairs_of_prolines(self, initial) -> None:
        from dodo.construct.backbone_refine import RESIDUE_CLASS_PRO

        ca, n_xyz, c_xyz, _ = initial
        proline = np.arange(ca.shape[0]) % 5 < 2
        classes = np.where(proline, RESIDUE_CLASS_PRO, 0)
        before = np.append(proline[1:], False)
        slow, fast = (
            refine_backbone(
                ca, n_xyz, c_xyz, backend=b, residue_classes=classes, before_proline=before
            )
            for b in ("numpy", "numba")
        )
        assert np.allclose(slow.c_xyz, fast.c_xyz, atol=1e-9)
        without = refine_backbone(ca, n_xyz, c_xyz, residue_classes=classes)
        assert not np.allclose(without.c_xyz, fast.c_xyz)

    def test_before_proline_of_the_wrong_shape_is_refused(self, initial) -> None:
        ca, n_xyz, c_xyz, _ = initial
        with pytest.raises(GeometryError, match="before_proline"):
            refine_backbone(ca, n_xyz, c_xyz, before_proline=np.zeros(ca.shape[0] - 1, dtype=bool))

    @pytest.mark.parametrize("backend", ["numba", "numpy"])
    def test_a_proline_before_a_glycine_keeps_its_turn(self, backend: str) -> None:
        """The peptide between a proline and a glycine comes out facing the way it really does.

        Residues 67-75 of UniProt Q59WG7 (AlphaFold model v6), LINQPGLTY. The model has the
        proline's psi at 138 degrees; one peptide at a time, the sweeps got stuck at -89.
        """
        from dodo.construct.backbone_refine import _dihedrals_batch, residue_classes

        ca = np.array(
            [
                [-7.234, -7.520, 1.524],
                [-5.564, -5.156, -0.971],
                [-4.842, -6.173, -4.561],
                [-2.641, -3.651, -6.421],
                [-2.178, -4.825, -10.059],
                [1.302, -4.035, -11.459],
                [2.843, -3.596, -7.937],
                [6.550, -4.516, -7.602],
                [8.861, -4.965, -4.575],
            ]
        )
        names = ["LEU", "ILE", "ASN", "GLN", "PRO", "GLY", "LEU", "THR", "TYR"]
        placed = backbone_from_ca(ca)
        built = refine_backbone(
            ca, placed.n_xyz, placed.c_xyz, residue_classes=residue_classes(names), backend=backend
        )
        psi = _dihedrals_batch(built.n_xyz[4:5], ca[4:5], built.c_xyz[4:5], built.n_xyz[5:6])[0]
        assert psi == pytest.approx(138.0, abs=30.0)

    def test_turning_peptides_over_never_worsens_the_objective(self, initial, monkeypatch) -> None:
        """Against the same refinement without the move, with every fourth residue a proline."""
        from dodo.construct import backbone_refine

        ca, n_xyz, c_xyz, _ = initial

        def energies() -> list[float]:
            """Return the objective reached with the prolines at each of the four offsets."""
            reached = []
            for offset in range(4):
                proline = np.arange(ca.shape[0]) % 4 == offset
                classes = np.where(proline, backbone_refine.RESIDUE_CLASS_PRO, 0)
                refined = refine_backbone(ca, n_xyz, c_xyz, residue_classes=classes)
                reached.append(refined.energy_after)
            return reached

        turned = energies()
        monkeypatch.setattr(
            backbone_refine, "_turn_over_after_prolines", lambda *_, energy, **__: energy()
        )
        swept_only = energies()
        assert all(a <= b for a, b in zip(turned, swept_only, strict=True))
        assert sum(turned) < sum(swept_only)  # at least one was worth turning

    def test_malformed_classes_are_refused(self, initial) -> None:
        ca, n_xyz, c_xyz, _ = initial
        with pytest.raises(GeometryError, match="residue_classes"):
            refine_backbone(ca, n_xyz, c_xyz, residue_classes=np.zeros(ca.shape[0] - 1))
        for bad in (-1, 3):
            with pytest.raises(InvalidParameterError, match="residue_classes"):
                refine_backbone(ca, n_xyz, c_xyz, residue_classes=np.full(ca.shape[0], bad))


def _phantom_globule(n: int, radius: float, seed: int) -> np.ndarray:
    """Return a 3.81 A random walk confined to a sphere, with no excluded volume.

    The kind of trace a diffusion model's raw output or an ideal-chain ensemble produces: sound
    virtual bonds, alpha carbons through one another. ``RandomState`` rather than ``default_rng``
    because its stream is frozen, so the same crowding is produced on every numpy.
    """
    rng = np.random.RandomState(seed)
    ca = np.zeros((n, 3))
    for i in range(1, n):
        while True:
            step = rng.normal(size=3)
            step *= 3.81 / np.linalg.norm(step)
            if np.linalg.norm(ca[i - 1] + step) <= radius:
                ca[i] = ca[i - 1] + step
                break
    return ca


class TestSeeding:
    """Seeding every unit at once must be seeding them one at a time.

    The per-unit loop was a third of the time refinement spent outside the compiled sweep on a
    140-residue chain. Replacing it is only free if nothing downstream can tell.
    """

    def test_all_frames_at_once_match_one_frame_at_a_time(self) -> None:
        from dodo.construct.backbone_refine import _azimuth_frame, _azimuth_frames

        ca = _truth()["CA"]
        # A unit along z takes the other seed axis; make sure both branches are compared.
        ca = np.vstack([ca, ca[-1] + [0.0, 0.0, 3.81], ca[-1] + [0.5, 0.0, 7.5]])
        axes, firsts, seconds = _azimuth_frames(ca[:-1], ca[1:])
        assert bool(np.any(np.abs(axes[:, 2]) > 0.9)) and bool(np.any(np.abs(axes[:, 2]) <= 0.9))
        for unit in range(ca.shape[0] - 1):
            axis, first, second = _azimuth_frame(ca[unit], ca[unit + 1])
            assert np.array_equal(axes[unit], axis)
            assert np.array_equal(firsts[unit], first)
            assert np.array_equal(seconds[unit], second)

    def test_the_seeded_state_is_the_per_unit_placement(self, initial) -> None:
        """With no sweeps, what comes back is each unit placed at the azimuth read off its C."""
        from dodo.construct.backbone_refine import (
            _place_oxygen,
            _place_unit,
            peptide_unit_geometry,
        )

        ca, n_xyz, c_xyz, _ = initial
        seeded = refine_backbone(ca, n_xyz, c_xyz, max_sweeps=0)
        # Each unit as the unit its own spacing makes it (the trace is a real one, 3.75-3.88 A).
        geometry, _ = peptide_unit_geometry(np.linalg.norm(np.diff(ca, axis=0), axis=1))
        for unit in range(ca.shape[0] - 1):
            c, n = _place_unit(ca[unit], ca[unit + 1], float(seeded.azimuths[unit]), geometry[unit])
            assert np.array_equal(seeded.c_xyz[unit], c)
            assert np.array_equal(seeded.n_xyz[unit + 1], n)
            assert np.array_equal(seeded.o_xyz[unit], _place_oxygen(ca[unit], c, n))
        # ...and that azimuth is the one the starting carbon sits at, to rounding.
        assert float(np.max(np.linalg.norm(seeded.c_xyz[:-1] - c_xyz[:-1], axis=1))) < 0.5


class TestObstacleSelection:
    """The result depends on the obstacles within reach, and on nothing else that is handed in.

    ``add_backbone_to_rebuilt`` gives each region only the obstacles near it rather than the
    whole structure -- which is where an assembly's quadratic cost went -- and that is only a
    speed-up if far-away atoms never mattered, down to the last bit.
    """

    @pytest.mark.parametrize("backend", ["numba", "numpy"])
    def test_far_obstacles_do_not_change_the_result(self, initial, backend: str) -> None:
        from dodo.construct.backbone_refine import DEFAULT_CLASH_DISTANCE, NEIGHBOUR_SHELL

        ca, n_xyz, c_xyz, _ = initial
        rng = np.random.default_rng(5)
        near = ca[rng.integers(0, ca.shape[0], 250)] + rng.normal(scale=3.0, size=(250, 3))
        far = ca.mean(axis=0) + 400.0 + rng.normal(scale=30.0, size=(600, 3))
        # Interleaved, so the near ones keep their order but sit at different rows.
        mixed = np.empty((850, 3))
        where_near = np.sort(rng.choice(850, size=250, replace=False))
        is_near = np.zeros(850, dtype=bool)
        is_near[where_near] = True
        mixed[is_near] = near
        mixed[~is_near] = far
        midpoints = 0.5 * (ca[:-1] + ca[1:])
        reach = DEFAULT_CLASH_DISTANCE + NEIGHBOUR_SHELL
        gaps = np.linalg.norm(near[:, None, :] - midpoints[None, :, :], axis=2)
        assert int(np.count_nonzero(gaps.min(axis=1) <= reach)) > 50, "no obstacle is in reach"
        local = refine_backbone(ca, n_xyz, c_xyz, obstacles=near, backend=backend)
        whole = refine_backbone(ca, n_xyz, c_xyz, obstacles=mixed, backend=backend)
        bare = refine_backbone(ca, n_xyz, c_xyz, backend=backend)
        assert not np.array_equal(local.c_xyz, bare.c_xyz), "the obstacles change nothing here"
        for atom in ("n_xyz", "c_xyz", "o_xyz", "azimuths"):
            assert np.array_equal(getattr(local, atom), getattr(whole, atom)), atom
        assert local.sweeps == whole.sweeps


class TestWhichBackendRan:
    """A result says which implementation produced it, and why if it was not the one wanted.

    The numpy path takes over under ``backend="auto"`` in three situations, and used to do so in
    silence in all of them -- tens of times slower with nothing to show why.
    """

    def test_the_result_names_its_backend(self, initial) -> None:
        pytest.importorskip("numba")
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz)
        assert result.backend == "numba"
        assert result.fallback_reason is None
        assert not any("numpy" in note for note in result.notes)

    def test_asking_for_numpy_is_not_a_fallback(self, initial) -> None:
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz, backend="numpy")
        assert result.backend == "numpy"
        assert result.fallback_reason is None

    def test_a_kernel_that_cannot_be_imported_is_a_reported_fallback(
        self, initial, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import dodo.construct.backbone_refine as refine_module

        monkeypatch.setattr(refine_module._load_kernel, "_cached", None, raising=False)
        monkeypatch.setattr(
            refine_module._load_kernel, "_error", "ImportError: no numba here", raising=False
        )
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz)
        assert result.backend == "numpy"
        assert result.fallback_reason is not None
        assert result.fallback_reason.startswith(refine_module.KERNEL_IMPORT_FALLBACK)
        assert "no numba here" in result.fallback_reason
        assert any("pure-numpy path" in note for note in result.notes)

    def test_an_overflowing_fixed_table_falls_back_and_says_so(self) -> None:
        """Obstacles crowded past the kernel's row capacity: the numpy path, with the reason."""
        kernel = pytest.importorskip("dodo.construct.backbone_kernel")
        ca = np.array([[i * 3.81, 0.0, 0.0] for i in range(6)])
        start = backbone_from_ca(ca)
        rng = np.random.default_rng(0)
        crowd = ca[3] + rng.normal(scale=0.4, size=(kernel.MAX_NEIGHBOURS * 3, 3))
        result = refine_backbone(ca, start.n_xyz, start.c_xyz, obstacles=crowd)
        assert result.backend == "numpy"
        assert result.fallback_reason is not None
        assert "neighbours within its clash shell" in result.fallback_reason
        assert str(kernel.MAX_NEIGHBOURS) in result.fallback_reason
        named = refine_backbone(ca, start.n_xyz, start.c_xyz, obstacles=crowd, backend="numpy")
        assert np.array_equal(result.c_xyz, named.c_xyz)
        with pytest.raises(kernel.NeighbourCapError):
            refine_backbone(ca, start.n_xyz, start.c_xyz, obstacles=crowd, backend="numba")

    def test_an_overflowing_self_avoidance_table_falls_back_the_same_way(self) -> None:
        """The region's OWN atoms crowded past the cap: the same fallback, not an error.

        This one used to escape. The fixed table is checked when the kernel is built, inside the
        ``try`` that falls back; the self-avoidance table is rebuilt every sweep, outside it. So a
        self-overlapping trace raised an error advising ``backend='numpy'`` -- which
        ``add-backbone`` has no argument for -- while a denser one, whose fixed table tripped
        first, was refined without a word.
        """
        kernel = pytest.importorskip("dodo.construct.backbone_kernel")
        ca = _phantom_globule(70, 11.0, 2)
        start = backbone_from_ca(ca)
        kernel.RegionKernel(ca)  # the FIXED table fits: this is not the case above
        result = refine_backbone(ca, start.n_xyz, start.c_xyz)
        assert result.backend == "numpy"
        assert result.fallback_reason is not None
        assert "neighbours within its clash shell" in result.fallback_reason
        # Refined from the seeded state as though numpy had been chosen from the start.
        named = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numpy")
        for atom in ("n_xyz", "c_xyz", "o_xyz", "azimuths"):
            assert np.array_equal(getattr(result, atom), getattr(named, atom)), atom
        assert (result.sweeps, result.converged) == (named.sweeps, named.converged)
        assert result.energy_after == named.energy_after
        with pytest.raises(kernel.NeighbourCapError):
            refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numba")

    def test_running_out_of_sweeps_is_noted(self, initial) -> None:
        ca, n_xyz, c_xyz, _ = initial
        short = refine_backbone(ca, n_xyz, c_xyz, max_sweeps=1)
        assert not short.converged
        assert any("without converging" in note for note in short.notes)
        finished = refine_backbone(ca, n_xyz, c_xyz)
        assert finished.converged
        assert not any("without converging" in note for note in finished.notes)


class TestTolerance:
    @pytest.mark.parametrize("backend", ["numba", "numpy"])
    def test_tolerance_is_compared_with_the_objective_not_with_an_angle(
        self, initial, backend: str
    ) -> None:
        """``tolerance`` is in the objective's units: the drop in the swept score that ends it.

        It was documented as degrees of azimuth. Were it one, a tolerance of 1000 "degrees" would
        stop after the first sweep, since no azimuth can move further than 180; compared with the
        objective it stops after the SECOND, the first sweep that has a previous one to improve
        on. And a larger tolerance stops sooner, at a higher objective.
        """
        ca, n_xyz, c_xyz, _ = initial
        loose = refine_backbone(ca, n_xyz, c_xyz, tolerance=1.0e12, backend=backend)
        assert (loose.sweeps, loose.converged) == (2, True)
        default = refine_backbone(ca, n_xyz, c_xyz, backend=backend)
        assert default.sweeps > loose.sweeps
        assert default.energy_after <= loose.energy_after


class TestRejectsDegenerateInput:
    """Both backends refuse the same inputs, with the same error, before either runs.

    Left to themselves they disagreed: the compiled path died on a bare ``ZeroDivisionError``
    where the numpy path returned a backbone, and carried a NaN obstacle along where the numpy
    path died inside scipy.
    """

    @pytest.mark.parametrize("backend", ["auto", "numba", "numpy"])
    def test_coincident_consecutive_alpha_carbons(self, initial, backend: str) -> None:
        ca, n_xyz, c_xyz, _ = initial
        broken = ca.copy()
        broken[6] = broken[5]
        with pytest.raises(GeometryError, match="zero-length virtual bond"):
            refine_backbone(broken, n_xyz, c_xyz, backend=backend)

    @pytest.mark.parametrize("backend", ["auto", "numba", "numpy"])
    @pytest.mark.parametrize("bad", [np.nan, np.inf])
    def test_a_non_finite_obstacle(self, initial, backend: str, bad: float) -> None:
        ca, n_xyz, c_xyz, _ = initial
        obstacles = np.array([[1.0, 2.0, 3.0], [bad, 0.0, 0.0]])
        with pytest.raises(GeometryError, match="obstacles contains a non-finite"):
            refine_backbone(ca, n_xyz, c_xyz, obstacles=obstacles, backend=backend)

    @pytest.mark.parametrize("backend", ["auto", "numba", "numpy"])
    def test_obstacles_of_the_wrong_shape(self, initial, backend: str) -> None:
        ca, n_xyz, c_xyz, _ = initial
        with pytest.raises(GeometryError, match="obstacles shaped"):
            refine_backbone(ca, n_xyz, c_xyz, obstacles=np.zeros((4, 2)), backend=backend)

    @pytest.mark.parametrize("backend", ["auto", "numba", "numpy"])
    @pytest.mark.parametrize("candidates", [1, 0, -3, 2.5, True])
    def test_fewer_than_two_candidates(self, initial, backend: str, candidates: object) -> None:
        ca, n_xyz, c_xyz, _ = initial
        with pytest.raises(InvalidParameterError, match="candidates"):
            refine_backbone(ca, n_xyz, c_xyz, candidates=candidates, backend=backend)  # type: ignore[arg-type]

    @pytest.mark.parametrize("backend", ["numba", "numpy"])
    def test_two_candidates_is_the_least_that_works(self, initial, backend: str) -> None:
        ca, n_xyz, c_xyz, _ = initial
        result = refine_backbone(ca, n_xyz, c_xyz, candidates=2, backend=backend)
        assert np.all(np.isfinite(result.c_xyz))


def _unit_angles(ca_a, c, n, ca_b) -> tuple[float, float, float, float]:
    """C-N length, CA-C-N and C-N-CA in degrees, and omega, of one placed peptide unit."""

    def angle(a, b, c_) -> float:
        first, second = a - b, c_ - b
        cosine = float(np.dot(first, second) / (np.linalg.norm(first) * np.linalg.norm(second)))
        return float(np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0))))

    omega = float(_dihedral(ca_a[None], c[None], n[None], ca_b[None])[0])
    return float(np.linalg.norm(c - n)), angle(ca_a, c, n), angle(c, n, ca_b), omega


class TestCisUnits:
    """Alpha carbons too close for a trans peptide get a cis unit, with exact bonds.

    MEASURED before this existed, on dnmt3a reduced to alpha carbons: GLY699-PRO700, a real cis
    peptide 2.978 A across, was built trans with a C-N bond of 0.917 A, and nothing reported it.
    """

    def test_the_window_runs_from_the_measured_boundary_down_as_far_as_it_reaches_up(self) -> None:
        from dodo.construct.backbone_refine import _cis_span, _cis_window
        from dodo.validate.reference import CA_CA_CIS_THRESHOLD

        shortest, longest, flex = _cis_window()
        assert longest == CA_CA_CIS_THRESHOLD
        assert float(_cis_span(flex)) == pytest.approx(longest, abs=1e-12)
        assert float(_cis_span(-flex)) == pytest.approx(shortest, abs=1e-12)
        assert flex == pytest.approx(8.075, abs=0.001)
        assert shortest == pytest.approx(2.600, abs=0.001)
        # The unit at zero flex is the measured cis peptide, inside what real ones span.
        assert 2.95 < float(_cis_span(0.0)) < 3.05

    @pytest.mark.parametrize("spacing", [2.60, 2.75, 2.978, 3.01, 3.041, 3.15, 3.2999])
    def test_a_cis_unit_has_exact_bonds_and_omega_zero(self, spacing: float) -> None:
        from dodo.construct.backbone_refine import _place_unit, peptide_unit_geometry

        geometry, is_cis = peptide_unit_geometry(np.array([spacing]))
        assert bool(is_cis[0])
        ca_a = np.array([0.3, -1.0, 2.0])
        direction = np.array([1.0, 2.0, -0.5]) / np.linalg.norm([1.0, 2.0, -0.5])
        ca_b = ca_a + spacing * direction
        for azimuth in (-170.0, -40.0, 0.0, 57.0, 133.0):
            c, n = _place_unit(ca_a, ca_b, azimuth, geometry[0])
            assert float(np.linalg.norm(c - ca_a)) == pytest.approx(CA_C_BOND_LENGTH, abs=1e-12)
            assert float(np.linalg.norm(n - ca_b)) == pytest.approx(N_CA_BOND_LENGTH, abs=1e-12)
            bond, first, second, omega = _unit_angles(ca_a, c, n, ca_b)
            assert bond == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-9)
            assert abs(omega) < 1e-6
            # Both angles flex together about the measured cis values, by at most the window's.
            assert first - 119.42 == pytest.approx(second - 127.29, abs=1e-6)
            assert abs(first - 119.42) <= 8.08

    @pytest.mark.parametrize("spacing", [2.59, 3.30, 3.66, 3.81, 3.97, 4.6])
    def test_everything_else_is_a_trans_unit(self, spacing: float) -> None:
        """Outside the cis window the unit is trans: N across the axis from C, omega 180.

        (This used to assert that it was the ONE trans unit, the same four numbers whatever the
        spacing. Which trans unit it is now depends on the spacing: ``TestFlexibleTransUnit``.)
        """
        from dodo.construct.backbone_refine import _place_unit, peptide_unit_geometry

        geometry, is_cis = peptide_unit_geometry(np.array([spacing]))
        assert not bool(is_cis[0])
        assert geometry[0, 3] > 0.0
        ca_a = np.zeros(3)
        ca_b = np.array([spacing, 0.0, 0.0])
        c, n = _place_unit(ca_a, ca_b, 33.0, geometry[0])
        _, _, _, omega = _unit_angles(ca_a, c, n, ca_b)
        assert abs(abs(omega) - 180.0) < 1e-6

    def test_the_unit_is_the_cis_peptides_this_repository_holds(self) -> None:
        """dnmt3a's three confident cis-prolines: the unit's angles against the real ones."""
        from dodo.construct.backbone_refine import _place_unit, peptide_unit_geometry

        structure = read_structure(FIXTURES / "dnmt3a.pdb")
        names = structure.atom_name
        atoms = {}
        for atom in ("N", "CA", "C"):
            xyz = np.full((structure.n_residues, 3), np.nan)
            xyz[structure.residue_index[names == atom]] = structure.xyz[names == atom]
            atoms[atom] = xyz
        for residue in (414, 578, 698):  # GLN415-PRO416, ASP579-PRO580, GLY699-PRO700
            ca_a, ca_b = atoms["CA"][residue], atoms["CA"][residue + 1]
            real = _unit_angles(ca_a, atoms["C"][residue], atoms["N"][residue + 1], ca_b)
            assert abs(real[3]) < 30.0, "the fixture's peptide is no longer cis"
            spacing = float(np.linalg.norm(ca_b - ca_a))
            geometry, is_cis = peptide_unit_geometry(np.array([spacing]))
            assert bool(is_cis[0])
            c, n = _place_unit(ca_a, ca_b, 0.0, geometry[0])
            built = _unit_angles(ca_a, c, n, ca_b)
            assert abs(built[1] - real[1]) < 3.0, "CA-C-N"
            assert abs(built[2] - real[2]) < 3.0, "C-N-CA"

    @staticmethod
    def _trace_with_a_cis_link() -> tuple[np.ndarray, int]:
        """Return an ideally spaced trace with one pair of alpha carbons drawn to 2.98 A apart."""
        ca = _truth()["CA"][:24].copy()
        unit = 11
        step = ca[unit + 1] - ca[unit]
        ca[unit + 1 :] += step * (2.98 / np.linalg.norm(step) - 1.0)
        return ca, unit

    @pytest.mark.parametrize("backend", ["numba", "numpy"])
    def test_refinement_builds_the_cis_unit_where_the_trace_says_so(self, backend: str) -> None:
        ca, unit = self._trace_with_a_cis_link()
        start = backbone_from_ca(ca)
        result = refine_backbone(ca, start.n_xyz, start.c_xyz, backend=backend)
        assert result.cis_units == (unit,)
        assert any("built cis" in note for note in result.notes)
        bond, _, _, omega = _unit_angles(
            ca[unit], result.c_xyz[unit], result.n_xyz[unit + 1], ca[unit + 1]
        )
        assert bond == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-9)
        assert abs(omega) < 1e-6
        # ...and it stays what it is through the sweeps: every other unit is still trans.
        others = np.delete(np.arange(ca.shape[0] - 1), unit)
        omegas = _dihedral(
            ca[others], result.c_xyz[others], result.n_xyz[others + 1], ca[others + 1]
        )
        assert np.all(np.abs(np.abs(omegas) - 180.0) < 1e-6)

    def test_both_backends_build_the_same_backbone_around_a_cis_unit(self) -> None:
        pytest.importorskip("numba")
        ca, _ = self._trace_with_a_cis_link()
        start = backbone_from_ca(ca)
        compiled = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numba")
        plain = refine_backbone(ca, start.n_xyz, start.c_xyz, backend="numpy")
        for atom in ("n_xyz", "c_xyz", "o_xyz"):
            assert float(np.max(np.abs(getattr(compiled, atom) - getattr(plain, atom)))) <= 1e-9

    def test_unrefined_placement_builds_the_cis_unit_too(self) -> None:
        ca, unit = self._trace_with_a_cis_link()
        placed = backbone_from_ca(ca)
        bond, _, _, omega = _unit_angles(
            ca[unit], placed.c_xyz[unit], placed.n_xyz[unit + 1], ca[unit + 1]
        )
        assert bond == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-9)
        assert abs(omega) < 1e-6
        assert any("cis" in note for note in placed.notes)
        assert not any("cis" in note for note in backbone_from_ca(_truth()["CA"]).notes)


class TestFlexibleTransUnit:
    """A trans unit spans its own alpha carbons by flexing its two bond angles, bonds exact.

    There used to be one trans unit, sized for 3.81 A, so any other spacing stretched or
    squeezed the C-N bond. MEASURED on real alpha carbons (6kn7; 100 simulation frames): 262 of
    7,750 and 249 of 19,502 peptide bonds outside the window ``dodo validate`` accepts, where
    the structures themselves have none. Real peptides keep C-N and open CA-C-N and C-N-CA
    together as CA-CA grows (+58.9 and +64.1 degrees per Angstrom over 29,009 links).
    """

    @staticmethod
    def _built(spacing: float, azimuth: float = 33.0) -> tuple[float, float, float, float]:
        from dodo.construct.backbone_refine import _place_unit, peptide_unit_geometry

        geometry, is_cis = peptide_unit_geometry(np.array([spacing]))
        assert not bool(is_cis[0])
        ca_a = np.array([0.3, -1.0, 2.0])
        direction = np.array([1.0, 2.0, -0.5]) / np.linalg.norm([1.0, 2.0, -0.5])
        ca_b = ca_a + spacing * direction
        c, n = _place_unit(ca_a, ca_b, azimuth, geometry[0])
        assert float(np.linalg.norm(c - ca_a)) == pytest.approx(CA_C_BOND_LENGTH, abs=1e-12)
        assert float(np.linalg.norm(n - ca_b)) == pytest.approx(N_CA_BOND_LENGTH, abs=1e-12)
        return _unit_angles(ca_a, c, n, ca_b)

    def test_the_range_is_what_the_capped_angles_span(self) -> None:
        from dodo.construct.backbone_refine import (
            _TRANS_FLEX_CLOSE,
            _TRANS_FLEX_OPEN,
            trans_flex_range,
        )

        shortest, longest = trans_flex_range()
        assert (_TRANS_FLEX_CLOSE, _TRANS_FLEX_OPEN) == (7.0, 8.0)
        assert shortest == pytest.approx(3.687, abs=0.001)
        assert longest == pytest.approx(3.924, abs=0.001)
        assert shortest < CA_CA_BOND_LENGTH < longest

    @pytest.mark.parametrize(
        "spacing", [3.688, 3.70, 3.747, 3.80, 3.8101, 3.85, 3.877, 3.90, 3.923]
    )
    def test_inside_the_range_every_bond_is_exact(self, spacing: float) -> None:
        """...whatever the azimuth, with the unit planar and both angles inside the cap."""
        for azimuth in (-170.0, -40.0, 0.0, 57.0, 133.0):
            bond, first, second, omega = self._built(spacing, azimuth)
            assert bond == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-9)
            assert abs(abs(omega) - 180.0) < 1e-6
            assert -7.0 - 1e-9 <= first - CA_C_N_ANGLE <= 8.0 + 1e-9
            assert -7.0 - 1e-9 <= second - C_N_CA_ANGLE <= 8.0 + 1e-9

    def test_the_two_angles_open_together_as_the_alpha_carbons_part(self) -> None:
        spacings = np.linspace(3.69, 3.92, 24)
        built = np.array([self._built(float(spacing)) for spacing in spacings])
        first, second = built[:, 1], built[:, 2]
        assert np.all(np.diff(first) > 0.0) and np.all(np.diff(second) > 0.0)
        # The same number of degrees each: their difference never changes.
        assert float(np.ptp(second - first)) < 1e-6
        # MEASURED on real peptides: +58.9 and +64.1 degrees per Angstrom.
        slope = float(np.polyfit(spacings, first, 1)[0])
        assert 55.0 < slope < 70.0

    def test_at_the_design_spacing_it_is_the_unit_it_always_was(self) -> None:
        """Bit for bit at 3.81 A, and continuous through it: no jump where the rule changes."""
        from dodo.construct.backbone_refine import (
            _DESIGN_SPACING_TOLERANCE,
            _TRANS_UNIT,
            _place_unit,
            peptide_unit_geometry,
        )

        nudge = 0.5 * _DESIGN_SPACING_TOLERANCE
        exact, _ = peptide_unit_geometry(
            np.array([CA_CA_BOND_LENGTH, CA_CA_BOND_LENGTH - nudge, CA_CA_BOND_LENGTH + nudge])
        )
        for row in exact:
            assert np.array_equal(row, _TRANS_UNIT)
        ca_a, ca_b = np.zeros(3), np.array([CA_CA_BOND_LENGTH, 0.0, 0.0])
        explicit = _place_unit(ca_a, ca_b, 33.0, exact[0])
        default = _place_unit(ca_a, ca_b, 33.0)
        assert np.array_equal(explicit[0], default[0]) and np.array_equal(explicit[1], default[1])
        beside, _ = peptide_unit_geometry(
            np.array([CA_CA_BOND_LENGTH - 3.0 * nudge, CA_CA_BOND_LENGTH + 3.0 * nudge])
        )
        for row in beside:
            assert not np.array_equal(row, _TRANS_UNIT)
            assert float(np.abs(row - _TRANS_UNIT).max()) < 1e-6

    def test_a_trace_built_at_the_design_spacing_gets_the_design_unit_throughout(self) -> None:
        """What makes the pipeline's own output bit-identical to before the unit could flex."""
        import dodo
        from dodo.construct.backbone_refine import _TRANS_UNIT, peptide_unit_geometry

        ca = dodo.build_from_sequence("GRNQNGGGYQNYNNQGYQGHGG" * 4, seed=3, backbone=False)
        spacing = np.linalg.norm(np.diff(ca.models[0].ca_xyz, axis=0), axis=1)
        assert float(np.abs(spacing - CA_CA_BOND_LENGTH).max()) < 1e-12
        assert float(np.abs(spacing - CA_CA_BOND_LENGTH).max()) > 0.0, "no rounding to absorb"
        geometry, _ = peptide_unit_geometry(spacing)
        assert np.array_equal(geometry, np.broadcast_to(_TRANS_UNIT, geometry.shape))

    @pytest.mark.parametrize("spacing", [3.31, 3.50, 3.66, 3.95, 4.05, 4.6])
    def test_beyond_the_range_it_is_the_unit_at_the_nearer_end(self, spacing: float) -> None:
        """The flex is capped; the C-N bond takes what is left, the right way round."""
        from dodo.construct.backbone_refine import peptide_unit_geometry, trans_flex_range

        shortest, longest = trans_flex_range()
        end = shortest if spacing < shortest else longest
        geometry, _ = peptide_unit_geometry(np.array([spacing, end]))
        assert np.allclose(geometry[0], geometry[1], atol=1e-12)
        bond = self._built(spacing)[0]
        assert (bond < C_N_PEPTIDE_BOND_LENGTH) == (spacing < shortest)
        assert abs(bond - C_N_PEPTIDE_BOND_LENGTH) > 1e-3

    def test_the_closed_form_is_the_span_of_the_unit_it_builds(self) -> None:
        """One arccos per unit instead of a bisection: check it against the built atoms."""
        from dodo.construct.backbone_refine import _trans_flex, _trans_span

        _, _, _, _, _, lowest, highest = _trans_flex()
        for flex in np.linspace(lowest, highest, 9):
            spacing = float(_trans_span(flex))
            assert self._built(spacing)[0] == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-9)

    def test_a_units_atoms_stay_inside_the_neighbour_shell(self) -> None:
        """C, N and O within NEIGHBOUR_SHELL of the CA-CA midpoint, for every unit there is.

        The shell is what lets a unit look only at nearby atoms, and its size was justified by
        the one rigid trans unit at 3.81 A. Not a regression test -- it held before the unit
        could flex -- but the margin is now a statement about every spacing a segment can hold
        and both kinds of unit. MEASURED: 1.81 A at most over the flex range and 2.76 for a cis
        unit, which is the most up to the 4.95 A a segment is cut at; 2.84 up to 8 A. (Past
        8.39 A the atoms do leave the shell: such a link is only ever built when the caller
        turned cutting off, and no peptide spans it.)
        """
        from dodo.construct.backbone_refine import (
            NEIGHBOUR_SHELL,
            _place_oxygen,
            _place_unit,
            peptide_unit_geometry,
        )
        from dodo.construct.ca_trace import DEFAULT_BREAK_DISTANCE

        spacings = np.arange(0.6, 8.0, 0.01)
        geometry, _ = peptide_unit_geometry(spacings)
        farthest = np.empty(spacings.shape[0])
        for index, (spacing, row) in enumerate(zip(spacings, geometry, strict=True)):
            ca_a, ca_b = np.zeros(3), np.array([spacing, 0.0, 0.0])
            c, n = _place_unit(ca_a, ca_b, 0.0, row)
            oxygen = _place_oxygen(ca_a, c, n)
            middle = 0.5 * (ca_a + ca_b)
            farthest[index] = max(float(np.linalg.norm(x - middle)) for x in (c, n, oxygen))
        assert float(farthest.max()) < NEIGHBOUR_SHELL
        kept = spacings <= DEFAULT_BREAK_DISTANCE
        assert 2.7 < float(farthest[kept].max()) < NEIGHBOUR_SHELL - 0.2


class TestLinkClasses:
    """What a pair of alpha carbons can be, from the distance between them alone.

    A backbone is built across every link, so "built" says nothing about whether a peptide
    could be there. MEASURED on every trustworthy link of the all-atom data (29,019): ten cis
    peptides 2.890 to 3.041 A across, no trans peptide under 3.50 A; and a trans unit keeps its
    C-N bond inside the validator's window from 3.608 to 4.009 A. A diffusion model's raw
    trajectory has 77% of its links in neither.
    """

    #: CA-CA of the ten trustworthy cis peptides (dnmt3a, arf19, p300 at pLDDT >= 70; frames).
    TRUSTED_CIS: ClassVar[tuple[float, ...]] = (
        2.8903, 2.9715, 2.9775, 3.0017, 3.0061, 3.0140, 3.0202, 3.0369, 3.0381, 3.0412
    )  # fmt: skip

    def test_the_classes_by_spacing(self) -> None:
        from dodo.construct.backbone_refine import (
            LINK_REAL_CIS,
            LINK_TRANS_SPAN,
            LINK_UNSPANNED,
            REAL_CIS_CA_CA,
            classify_links,
            trans_span_range,
        )

        cis, trans, neither = LINK_REAL_CIS, LINK_TRANS_SPAN, LINK_UNSPANNED
        assert len({cis, trans, neither}) == 3
        assert REAL_CIS_CA_CA == (2.89, 3.05)
        assert classify_links(np.array(self.TRUSTED_CIS)).tolist() == [cis] * 10
        shortest, longest = trans_span_range()
        below = [0.3, 2.60, 2.889, 2.89, 3.05, 3.051, 3.30, 3.50, shortest - 1e-6]
        spacing = np.array(
            [*below, shortest, 3.687, 3.81, 3.924, longest, longest + 1e-6, 4.95, 8.0]
        )
        expected = [neither] * 3 + [cis] * 2 + [neither] * 4 + [trans] * 5 + [neither] * 3
        assert classify_links(spacing).tolist() == expected
        assert classify_links(spacing.reshape(1, -1)).shape == (1, spacing.shape[0])

    def test_the_trans_span_is_where_the_built_bond_meets_the_validators_window(self) -> None:
        """Built at either end of the span, the unit's C-N sits exactly on the window's edge."""
        from dodo.construct.backbone_refine import (
            _place_unit,
            peptide_unit_geometry,
            trans_flex_range,
            trans_span_range,
        )
        from dodo.construct.ca_trace import peptide_bond_window

        shortest, longest = trans_span_range()
        assert (shortest, longest) == pytest.approx((3.608, 4.009), abs=0.001)
        flexed = trans_flex_range()
        assert shortest < flexed[0] < flexed[1] < longest
        for spacing, bond in zip((shortest, longest), peptide_bond_window(), strict=True):
            geometry, _ = peptide_unit_geometry(np.array([spacing]))
            ca_a, ca_b = np.zeros(3), np.array([spacing, 0.0, 0.0])
            c, n = _place_unit(ca_a, ca_b, 12.0, geometry[0])
            assert float(np.linalg.norm(n - c)) == pytest.approx(bond, abs=1e-9)

    def test_the_angle_window_is_the_validators_rule_on_the_measured_spread(self) -> None:
        from dodo.construct.backbone_refine import N_CA_C_SPREAD, n_ca_c_window
        from dodo.validate.bonds import DEFAULT_TOLERANCE_SIGMA

        low, high = n_ca_c_window()
        assert (low, high) == pytest.approx((93.96, 128.04), abs=1e-9)
        assert high - N_CA_C_ANGLE == pytest.approx(DEFAULT_TOLERANCE_SIGMA * N_CA_C_SPREAD)
        # Every residue of the all-atom fixture is inside it.
        truth = _truth()
        angles = _angles(truth["N"], truth["CA"], truth["C"])
        assert low < float(angles.min()) and float(angles.max()) < high

    def test_the_reach_is_what_the_two_units_beside_a_residue_can_make(self) -> None:
        """Against a scan of both azimuths, on a real trace with one link drawn in to cis."""
        from dodo.construct.backbone_refine import (
            _place_units_batch,
            n_ca_c_reach,
            peptide_unit_geometry,
        )

        ca = _truth()["CA"][:14].copy()
        step = ca[7] - ca[6]
        ca[7:] += step * (2.98 / np.linalg.norm(step) - 1.0)
        geometry, is_cis = peptide_unit_geometry(np.linalg.norm(np.diff(ca, axis=0), axis=1))
        assert is_cis.tolist().count(True) == 1
        lowest, highest = n_ca_c_reach(ca)
        assert lowest.shape == highest.shape == (12,)
        # Half a degree apart: an extreme that is a cusp (two atoms exactly opposite, or exactly
        # in line) is then found to within 0.4 degrees, a smooth one far closer.
        azimuths = np.arange(0.0, 360.0, 0.5)
        for residue in range(1, 13):
            _, n = _place_units_batch(ca[residue - 1], ca[residue], azimuths, geometry[residue - 1])
            c, _ = _place_units_batch(ca[residue], ca[residue + 1], azimuths, geometry[residue])
            to_n = (n - ca[residue])[:, None, :]
            to_c = (c - ca[residue])[None, :, :]
            cosine = (to_n * to_c).sum(-1) / (
                np.linalg.norm(to_n, axis=-1) * np.linalg.norm(to_c, axis=-1)
            )
            scanned = np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))
            assert float(scanned.min()) == pytest.approx(lowest[residue - 1], abs=0.4)
            assert float(scanned.max()) == pytest.approx(highest[residue - 1], abs=0.4)
            assert lowest[residue - 1] <= float(scanned.min()) + 1e-9
            assert highest[residue - 1] >= float(scanned.max()) - 1e-9

    def test_a_straight_stretch_cannot_be_given_a_sound_angle(self) -> None:
        """Three alpha carbons in a line: N-CA-C can be no less than 180 less the polar angles."""
        from dodo.construct.backbone_refine import n_ca_c_reach, n_ca_c_window

        ca = np.array([[0.0, 0.0, 0.0], [3.81, 0.0, 0.0], [7.62, 0.0, 0.0], [9.0, 3.5, 0.0]])
        lowest, highest = n_ca_c_reach(ca)
        assert lowest[0] == pytest.approx(180.0 - 20.4118 - 14.8941, abs=1e-3)
        assert highest[0] == pytest.approx(180.0 - (20.4118 - 14.8941), abs=1e-3)
        assert lowest[0] > n_ca_c_window()[1]


def test_runs_fast_enough_to_be_default_one_day() -> None:
    """Speed is a feature here, so it gets an assertion rather than a comment.

    An early version scored the whole chain for every candidate azimuth and took over ten minutes
    for ten chains; localising the objective and vectorising over candidates brought a 900-residue
    structure to a few seconds. This bound is loose enough for a slow machine but would catch a
    return to whole-chain scoring, which is orders of magnitude slower rather than marginally.
    """
    import time

    truth = _truth()
    ca = truth["CA"]
    start = backbone_from_ca(ca)
    began = time.perf_counter()
    refine_backbone(ca, start.n_xyz, start.c_xyz)
    elapsed = time.perf_counter() - began
    assert elapsed < 10.0, f"refining 60 residues took {elapsed:.1f} s"


class TestPolishIndexReuse:
    """The clash polish must not rebuild a whole-cloud spatial index per clash group.

    It used to. `try_polish` masked its three-to-six moved atoms out of the cloud and built a
    fresh `cKDTree` over what was left, once per group per round. MEASURED at nuclear-pore scale
    (5,795,040 points): 2,190 ms for the tree plus 58 ms of masking, 2.25 s per group -- more than
    an hour of a two-hour run, spent rebuilding the same index.

    Two facts make it avoidable, and both are asserted here rather than trusted: the moved atoms
    can be dropped from the query RESULTS instead of the tree's INPUT, and the first `n_fixed`
    rows of the cloud -- every folded-domain atom and every rebuilt alpha carbon -- never move at
    all, so that half is indexed once for the whole pass.
    """

    @staticmethod
    def _count_tree_builds(path: str) -> tuple[list[int], int, list[int]]:
        """Sizes of every spatial index the polish builds, and the clash groups it examined.

        And, third, the sizes of every index built anywhere in the backbone pass, the polish
        included.
        """
        import numpy as np
        import scipy.spatial

        from dodo.construct import ca_backbone
        from dodo.construct.pipeline import rebuild

        state = {"on": False, "in_pass": False, "builds": [], "groups": 0, "pass_builds": []}
        real_tree = scipy.spatial.cKDTree

        class Counting(real_tree):  # type: ignore[misc,valid-type]
            def __init__(self, data, *args, **kwargs):
                if state["on"] and len(data) > 500:
                    state["builds"].append(len(data))
                if state["in_pass"] and len(data) > 500:
                    state["pass_builds"].append(len(data))
                super().__init__(data, *args, **kwargs)

        real_polish = ca_backbone._polish_coupled_clashes
        real_pass = ca_backbone.add_backbone_to_rebuilt
        real_isin = np.isin

        def polish(*args, **kwargs):
            state["on"] = True
            try:
                return real_polish(*args, **kwargs)
            finally:
                state["on"] = False

        def whole_pass(*args, **kwargs):
            state["in_pass"] = True
            try:
                return real_pass(*args, **kwargs)
            finally:
                state["in_pass"] = False

        def counting_isin(a, b, **kwargs):
            # try_polish drops its own moved atoms with isin against a handful of indices.
            if state["on"] and isinstance(b, np.ndarray) and 0 < b.size <= 24:
                state["groups"] += 1
            return real_isin(a, b, **kwargs)

        scipy.spatial.cKDTree = Counting
        ca_backbone._polish_coupled_clashes = polish
        ca_backbone.add_backbone_to_rebuilt = whole_pass
        np.isin = counting_isin
        try:
            rebuild(path, seed=0, n_models=1, progress=False)
        finally:
            scipy.spatial.cKDTree = real_tree
            ca_backbone._polish_coupled_clashes = real_polish
            ca_backbone.add_backbone_to_rebuilt = real_pass
            np.isin = real_isin
        return state["builds"], state["groups"] // 3, state["pass_builds"]

    #: The polish's own round cap. The whole cloud is needed once per round to find the clashes,
    #: and must not be indexed again for each clash group inside a round.
    ROUNDS = 8

    def test_the_whole_cloud_is_not_indexed_per_clash_group(self) -> None:
        builds, groups, _ = self._count_tree_builds(str(FIXTURES / "p300.pdb"))
        assert groups > 0, "the fixture no longer reaches the joint search, so this proves nothing"
        cloud = max(builds)
        whole = sum(1 for n in builds if n == cloud)
        assert whole <= self.ROUNDS, (
            f"the whole {cloud}-point cloud was indexed {whole} times for {groups} clash "
            f"group(s); it should be at most once per round"
        )

    def test_accepted_moves_reindex_only_the_moving_suffix(self) -> None:
        """An accepted move must not rebuild the larger, immutable prefix index.

        A total-work ratio against ``groups * cloud`` is not a stable assertion here: when better
        input geometry reduces the number of clash groups, the fixed once-per-pass and
        once-per-round work dominates that ratio even though less indexing is done in absolute
        terms.  The exact implementation property is stronger and geometry-independent: the two
        component indexes partition the cloud, the larger fixed component is built once, and only
        the moving component can be rebuilt after accepted moves.

        The fixed component is the backbone pass's own index over its input -- the one its
        seams are vetoed against -- handed to the polish. The polish used to build a second
        over the same atoms, and this test counted that one; it now builds none, and the pass
        as a whole builds exactly one.
        """
        builds, groups, in_the_pass = self._count_tree_builds(str(FIXTURES / "p300.pdb"))
        cloud = max(builds)
        components = sorted({size for size in builds if size < cloud}, reverse=True)
        assert len(components) == 1, f"expected the moving index alone, observed {builds}"
        (moving,) = components
        fixed = cloud - moving
        assert fixed > moving, "the fixture no longer exercises a larger immutable prefix"
        assert builds.count(fixed) == 0, f"the polish indexed the fixed atoms itself: {builds}"
        assert in_the_pass.count(fixed) == 1, (
            f"the {fixed}-point fixed index was built {in_the_pass.count(fixed)} times in the "
            f"pass: {in_the_pass}"
        )
        assert builds.count(moving) <= groups
