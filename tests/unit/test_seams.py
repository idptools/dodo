"""Tests for seam geometry: what a folded residue dictates for the rebuilt residue bonded to it.

Two kinds of test, and both matter. The *exact* ones check that what comes out is an ideal trans
peptide -- bond lengths, bond angles and omega to rounding -- whatever goes in, because the
pipeline and the backbone step both take these positions as given. The *measured* ones check the
premise against real structures: that the alpha carbon an ideal peptide predicts is where the
next (or previous) alpha carbon of a real protein actually is.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from dodo.constants import (
    C_N_CA_ANGLE,
    C_N_PEPTIDE_BOND_LENGTH,
    C_O_BOND_LENGTH,
    CA_C_BOND_LENGTH,
    CA_C_N_ANGLE,
    CA_C_O_ANGLE,
    CA_CA_BOND_LENGTH,
    N_CA_BOND_LENGTH,
)
from dodo.construct import seams
from dodo.exceptions import GeometryError
from dodo.io import read_structure
from dodo.regions.identify import assign_regions
from dodo.structure import Structure

FIXTURES = Path(__file__).resolve().parents[1] / "data" / "structures"


def _distance(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.linalg.norm(a - b))


def _angle(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    """Angle ``a-b-c`` in degrees, computed independently of the module under test."""
    u, v = a - b, c - b
    cosine = float(u @ v) / (float(np.linalg.norm(u)) * float(np.linalg.norm(v)))
    return float(np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0))))


def _dihedral(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> float:
    """Dihedral ``a-b-c-d`` in degrees by the cross-product definition, independently."""
    n1 = np.cross(b - a, c - b)
    n2 = np.cross(c - b, d - c)
    axis = (c - b) / np.linalg.norm(c - b)
    return float(np.degrees(np.arctan2(float(np.cross(n1, n2) @ axis), float(n1 @ n2))))


def _atoms(structure: Structure, residue: int) -> dict[str, np.ndarray]:
    atoms = structure.atom_slice_for_residues(residue, residue + 1)
    return {str(name): structure.xyz[atoms][k] for k, name in enumerate(structure.atom_name[atoms])}


def _peptides(structure: Structure) -> list[tuple[dict[str, np.ndarray], dict[str, np.ndarray]]]:
    """Every pair of bonded residues with a full backbone and a trans-length virtual bond."""
    pairs = []
    for residue in range(structure.n_residues - 1):
        if structure.chain_index[residue] != structure.chain_index[residue + 1]:
            continue
        first, second = _atoms(structure, residue), _atoms(structure, residue + 1)
        if not {"N", "CA", "C", "O"} <= first.keys() or not {"N", "CA", "C"} <= second.keys():
            continue
        if abs(_distance(first["CA"], second["CA"]) - CA_CA_BOND_LENGTH) > 0.15:
            continue  # a cis peptide or a break: not what a trans pin models
        pairs.append((first, second))
    return pairs


#: Folded residues with some geometry to them: an ideal one, and three taken from a real file.
def _anchors() -> list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]:
    structure = read_structure(FIXTURES / "dnmt3a.pdb")
    real = [_atoms(structure, residue) for residue in (300, 500, 812)]
    return [(a["N"], a["CA"], a["C"], a["O"]) for a in real]


class TestDerivedDistances:
    def test_they_follow_from_the_measured_bond_lengths_and_angles(self) -> None:
        def third_side(p: float, q: float, angle: float) -> float:
            return float(np.sqrt(p * p + q * q - 2 * p * q * np.cos(np.radians(angle))))

        ca_to_n, c_to_ca = seams.CA_TO_NEXT_N, seams.C_TO_NEXT_CA
        assert ca_to_n == pytest.approx(
            third_side(CA_C_BOND_LENGTH, C_N_PEPTIDE_BOND_LENGTH, CA_C_N_ANGLE)
        )
        assert c_to_ca == pytest.approx(
            third_side(C_N_PEPTIDE_BOND_LENGTH, N_CA_BOND_LENGTH, C_N_CA_ANGLE)
        )
        assert ca_to_n == pytest.approx(2.425, abs=5e-4)
        assert c_to_ca == pytest.approx(2.435, abs=5e-4)

    def test_a_trans_peptide_spans_one_virtual_bond(self) -> None:
        trans = seams.TRANS_CA_CA
        assert trans == pytest.approx(CA_CA_BOND_LENGTH, abs=0.01)


class TestAfterAnchor:
    """The N-side seam: CA, C and O of the folded residue dictate the next N and CA."""

    @pytest.mark.parametrize("anchor", range(3))
    def test_the_peptide_it_builds_is_ideal_and_trans(self, anchor: int) -> None:
        _, ca, c, o = _anchors()[anchor]
        dictated = seams.after_anchor(ca, c, o)
        assert _distance(dictated.n, c) == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-9)
        assert _distance(dictated.ca, dictated.n) == pytest.approx(N_CA_BOND_LENGTH, abs=1e-9)
        assert _angle(ca, c, dictated.n) == pytest.approx(CA_C_N_ANGLE, abs=1e-7)
        assert _angle(c, dictated.n, dictated.ca) == pytest.approx(C_N_CA_ANGLE, abs=1e-7)
        assert abs(_dihedral(ca, c, dictated.n, dictated.ca)) == pytest.approx(180.0, abs=1e-6)

    @pytest.mark.parametrize("anchor", range(3))
    def test_the_nitrogen_is_in_the_plane_and_across_from_the_oxygen(self, anchor: int) -> None:
        _, ca, c, o = _anchors()[anchor]
        dictated = seams.after_anchor(ca, c, o)
        assert abs(_dihedral(o, ca, c, dictated.n)) == pytest.approx(180.0, abs=1e-6)
        # O ... N across a planar carbon is 2.2-2.3 A; anything near 1 A means the wrong side.
        assert _distance(o, dictated.n) > 2.1

    @pytest.mark.parametrize("anchor", range(3))
    def test_the_pin_is_the_ideal_distance_from_the_folded_carbon(self, anchor: int) -> None:
        _, ca, c, o = _anchors()[anchor]
        assert _distance(seams.after_anchor(ca, c, o).ca, c) == pytest.approx(
            seams.C_TO_NEXT_CA, abs=1e-9
        )

    def test_it_moves_rigidly_with_its_anchor(self) -> None:
        _, ca, c, o = _anchors()[0]
        rotation = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
        shift = np.array([12.0, -7.0, 3.5])
        moved = seams.after_anchor(
            ca @ rotation.T + shift, c @ rotation.T + shift, o @ rotation.T + shift
        )
        still = seams.after_anchor(ca, c, o)
        np.testing.assert_allclose(moved.ca, still.ca @ rotation.T + shift, atol=1e-9)
        np.testing.assert_allclose(moved.n, still.n @ rotation.T + shift, atol=1e-9)

    def test_collinear_atoms_define_no_plane(self) -> None:
        with pytest.raises(GeometryError, match="degenerate"):
            seams.after_anchor(np.zeros(3), np.array([1.5, 0, 0]), np.array([2.7, 0, 0]))

    @pytest.mark.parametrize(
        ("name", "bound"), [("dnmt3a.pdb", 0.30), ("arf19.pdb", 0.30), ("p300.pdb", 0.30)]
    )
    def test_real_alpha_carbons_are_where_it_says(self, name: str, bound: float) -> None:
        """The premise of pinning. MEASURED medians: 0.190, 0.221 and 0.251 A over 3,582 peptides.

        The bound is the measurement with headroom, not a target: a median above 0.3 A would mean
        the dictated position is no better than a guess, and the walk's own first residue -- which
        this replaces -- sat a median 1.72 A from it.
        """
        errors = [
            _distance(seams.after_anchor(first["CA"], first["C"], first["O"]).ca, second["CA"])
            for first, second in _peptides(read_structure(FIXTURES / name))
        ]
        assert len(errors) > 800
        assert float(np.median(errors)) < bound


class TestBeforeAnchor:
    """The C-side seam: N and CA of the folded residue, and one angle."""

    @pytest.mark.parametrize("anchor", range(3))
    @pytest.mark.parametrize("phi", [-150.0, -60.0, 0.0, 75.0, 180.0])
    def test_the_peptide_it_builds_is_ideal_and_trans(self, anchor: int, phi: float) -> None:
        n, ca, c, _ = _anchors()[anchor]
        previous = seams.before_anchor(n, ca, c, phi)
        assert _distance(previous.c, n) == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-9)
        assert _distance(previous.ca, previous.c) == pytest.approx(CA_C_BOND_LENGTH, abs=1e-9)
        assert _distance(previous.o, previous.c) == pytest.approx(C_O_BOND_LENGTH, abs=1e-9)
        assert _angle(previous.c, n, ca) == pytest.approx(C_N_CA_ANGLE, abs=1e-7)
        assert _angle(previous.ca, previous.c, n) == pytest.approx(CA_C_N_ANGLE, abs=1e-7)
        assert _angle(previous.ca, previous.c, previous.o) == pytest.approx(CA_C_O_ANGLE, abs=1e-7)
        assert abs(_dihedral(previous.ca, previous.c, n, ca)) == pytest.approx(180.0, abs=1e-6)

    @pytest.mark.parametrize("phi", [-150.0, -60.0, 75.0, 179.0])
    def test_phi_is_the_folded_residues_phi(self, phi: float) -> None:
        n, ca, c, _ = _anchors()[1]
        previous = seams.before_anchor(n, ca, c, phi)
        assert _dihedral(previous.c, n, ca, c) == pytest.approx(phi, abs=1e-6)
        assert seams.dihedral(previous.c, n, ca, c) == pytest.approx(phi, abs=1e-6)

    @pytest.mark.parametrize("phi", [-150.0, -60.0, 75.0])
    def test_the_oxygen_is_planar_and_cis_to_the_folded_alpha_carbon(self, phi: float) -> None:
        n, ca, c, _ = _anchors()[2]
        previous = seams.before_anchor(n, ca, c, phi)
        assert _dihedral(previous.o, previous.c, n, ca) == pytest.approx(0.0, abs=1e-6)
        assert abs(_dihedral(previous.ca, n, previous.c, previous.o)) == pytest.approx(
            180.0, abs=1e-6
        )

    def test_every_point_of_the_circle_is_the_same_distance_from_n_and_ca(self) -> None:
        n, ca, c, _ = _anchors()[0]
        circle = seams.enumerate_circle(n, ca, c)
        to_n = np.linalg.norm(circle.ca - n, axis=1)
        to_ca = np.linalg.norm(circle.ca - ca, axis=1)
        np.testing.assert_allclose(to_n, seams.CA_TO_NEXT_N, atol=1e-9)
        assert float(np.ptp(to_ca)) < 1e-9
        # One virtual bond, to within what this residue's own N-CA bond departs from ideal.
        assert float(to_ca[0]) == pytest.approx(CA_CA_BOND_LENGTH, abs=0.05)

    def test_the_circle_is_about_the_n_to_ca_axis(self) -> None:
        n, ca, c, _ = _anchors()[0]
        circle = seams.enumerate_circle(n, ca, c)
        axis = (ca - n) / np.linalg.norm(ca - n)
        along = (circle.ca - n) @ axis
        assert float(np.ptp(along)) < 1e-9
        radius = np.linalg.norm((circle.ca - n) - along[:, None] * axis, axis=1)
        assert float(np.ptp(radius)) < 1e-9
        assert 0.5 < float(radius[0]) < 1.5, "a real freedom, and a small one"

    def test_the_circle_covers_every_phi_once(self) -> None:
        n, ca, c, _ = _anchors()[0]
        circle = seams.enumerate_circle(n, ca, c, step=5.0)
        assert circle.ca.shape == circle.c.shape == circle.o.shape == (72, 3)
        np.testing.assert_allclose(circle.phi, np.arange(-175.0, 181.0, 5.0))
        coarse = seams.enumerate_circle(n, ca, c, step=90.0)
        np.testing.assert_allclose(coarse.phi, [-90.0, 0.0, 90.0, 180.0])

    def test_one_phi_and_an_array_of_phis_agree(self) -> None:
        n, ca, c, _ = _anchors()[0]
        many = seams.before_anchor(n, ca, c, np.array([-60.0, 120.0]))
        one = seams.before_anchor(n, ca, c, 120.0)
        assert one.ca.shape == (3,) and many.ca.shape == (2, 3)
        np.testing.assert_allclose(many.ca[1], one.ca, atol=1e-12)
        np.testing.assert_allclose(many.o[1], one.o, atol=1e-12)

    @pytest.mark.parametrize("anchor", [0, 1, 2])
    @pytest.mark.parametrize("step", [5.0, 0.5])
    def test_the_whole_circle_at_once_is_each_point_on_its_own(
        self, anchor: int, step: float
    ) -> None:
        """Placed all rows at once, to the last bit what placing them one by one gives.

        The circle was built a row at a time at first, and the 720-point one used for the
        shortest regions was two thirds of a rebuild. Bit-for-bit, not merely close: the pin a
        seed draws must not depend on how many candidates were enumerated with it.
        """
        n, ca, c, _ = _anchors()[anchor]
        circle = seams.enumerate_circle(n, ca, c, step=step)
        assert circle.ca.shape == circle.c.shape == circle.o.shape == (round(360 / step), 3)
        for row in range(0, circle.phi.size, 7):
            carbon = circle.c[row]
            alone = seams._place(
                ca, n, carbon, bond=CA_C_BOND_LENGTH, angle=CA_C_N_ANGLE, torsion=180.0
            )
            oxygen = seams._place(
                ca,
                n,
                carbon,
                bond=C_O_BOND_LENGTH,
                angle=360.0 - CA_C_N_ANGLE - CA_C_O_ANGLE,
                torsion=0.0,
            )
            assert np.array_equal(circle.ca[row], alone)
            assert np.array_equal(circle.o[row], oxygen)
            one = seams.before_anchor(n, ca, c, float(circle.phi[row]))
            assert np.array_equal(one.ca, circle.ca[row]) and np.array_equal(one.c, carbon)

    def test_a_degenerate_row_is_refused(self) -> None:
        """N and CA on top of each other: no axis, so no circle, said as a geometry error."""
        n, _, c, _ = _anchors()[0]
        with pytest.raises(GeometryError):
            seams.enumerate_circle(n, n.copy(), c)

    def test_without_the_folded_carbon_the_circle_is_the_same_circle(self) -> None:
        """No C in the input: the angle has no zero, but the set of positions does not change."""
        n, ca, c, _ = _anchors()[0]
        with_c = seams.enumerate_circle(n, ca, c, step=1.0).ca
        without = seams.enumerate_circle(n, ca, None, step=1.0).ca
        gaps = np.linalg.norm(without[:, None, :] - with_c[None, :, :], axis=2).min(axis=1)
        assert float(gaps.max()) < 0.02  # a 1-degree step moves the pin 0.017 A
        np.testing.assert_allclose(
            np.linalg.norm(without - n, axis=1), seams.CA_TO_NEXT_N, atol=1e-9
        )

    def test_a_bad_step_is_refused(self) -> None:
        n, ca, c, _ = _anchors()[0]
        with pytest.raises(GeometryError, match="step"):
            seams.enumerate_circle(n, ca, c, step=0.0)

    @pytest.mark.parametrize(
        ("name", "bound"), [("dnmt3a.pdb", 0.30), ("arf19.pdb", 0.30), ("p300.pdb", 0.30)]
    )
    def test_real_alpha_carbons_are_on_the_circle_at_the_real_phi(
        self, name: str, bound: float
    ) -> None:
        """MEASURED medians: 0.169, 0.200 and 0.222 A. The mirror of the N-side measurement."""
        errors = []
        for first, second in _peptides(read_structure(FIXTURES / name)):
            phi = seams.dihedral(first["C"], second["N"], second["CA"], second["C"])
            predicted = seams.before_anchor(second["N"], second["CA"], second["C"], phi)
            errors.append(_distance(predicted.ca, first["CA"]))
        assert len(errors) > 800
        assert float(np.median(errors)) < bound


class TestPhiRanges:
    """The ranges a C-side pin is drawn from are a measurement on this repository's fixtures."""

    @staticmethod
    def _folded_phi() -> dict[str, np.ndarray]:
        measured: dict[str, list[float]] = {"GLY": [], "PRO": [], "other": []}
        for name in ("dnmt3a.pdb", "arf19.pdb", "p300.pdb", "6kn7.pdb"):
            structure = read_structure(FIXTURES / name)
            assign_regions(structure)
            for domain in structure.folded_domains():
                in_loop = set()
                for loop in domain.loops:
                    in_loop.update(range(loop.start, loop.stop))
                for residue in range(domain.span.start + 1, domain.span.stop):
                    if residue in in_loop or residue - 1 in in_loop:
                        continue
                    first, second = _atoms(structure, residue - 1), _atoms(structure, residue)
                    if "C" not in first or not {"N", "CA", "C"} <= second.keys():
                        continue
                    if abs(_distance(first["C"], second["N"]) - C_N_PEPTIDE_BOND_LENGTH) > 0.1:
                        continue
                    measured[seams.phi_class(str(structure.residue_name[residue]))].append(
                        _dihedral(first["C"], second["N"], second["CA"], second["C"])
                    )
        return {key: np.array(values) for key, values in measured.items()}

    def test_the_preferred_ranges_hold_what_the_docstring_says_they_hold(self) -> None:
        phi = self._folded_phi()
        assert sum(len(v) for v in phi.values()) > 9000
        covered = {
            key: float(seams.phi_in(values, seams.PHI_PREFERRED[key]).mean())
            for key, values in phi.items()
        }
        assert covered["PRO"] > 0.99
        assert covered["GLY"] > 0.99
        assert 0.96 < covered["other"] < 0.98, "the main basin, without the left-handed one"

    def test_the_allowed_ranges_add_the_left_handed_basin_and_little_else(self) -> None:
        phi = self._folded_phi()["other"]
        allowed = float(seams.phi_in(phi, seams.PHI_ALLOWED["other"]).mean())
        preferred = float(seams.phi_in(phi, seams.PHI_PREFERRED["other"]).mean())
        assert allowed > 0.99
        assert 0.015 < allowed - preferred < 0.04, "about 2.5% of residues are left-handed"

    def test_nothing_real_sits_in_the_gap_glycine_is_denied(self) -> None:
        phi = self._folded_phi()["GLY"]
        assert not np.any((phi > -45.0) & (phi < 45.0))

    @pytest.mark.parametrize(
        ("name", "expected"),
        [("GLY", "GLY"), ("gly", "GLY"), ("PRO", "PRO"), ("ALA", "other"), ("UNK", "other")],
    )
    def test_residue_classes(self, name: str, expected: str) -> None:
        assert seams.phi_class(name) == expected

    def test_range_membership_is_inclusive(self) -> None:
        ranges = ((-95.0, -45.0),)
        np.testing.assert_array_equal(
            seams.phi_in(np.array([-95.0, -70.0, -45.0, -44.9, 60.0]), ranges),
            [True, True, True, False, False],
        )
        assert bool(seams.phi_in(-60.0, ranges))
