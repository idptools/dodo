"""Tests for steric clash validation.

Two halves. The first is synthetic and exhaustive: one hand-placed structure per defect
class and per exclusion, so that a regression names the thing it broke. The second is
calibration against the six real fixtures in ``tests/data/structures/`` and against fresh
``dodo.rebuild()`` output, which is the only way to know whether the limits are set
somewhere useful. A clash validator that has never been pointed at a real structure is a
guess, and the specific way it fails -- thousands of findings on perfectly good input --
is invisible in synthetic tests because synthetic structures have no hydrogen bonds, no
disulfides, no cis-prolines and no unresolved side chains.

Every calibration number asserted here was measured, and the measurement is in the
assertion message so a future reader can tell drift from breakage.
"""

from __future__ import annotations

import time
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path

import numpy as np
import pytest

from dodo.constants import CA_CLASH_DISTANCE, CLASH_EXCLUDE_WITHIN_RESIDUES
from dodo.exceptions import EmptyStructureError, GeometryError
from dodo.io import read_structure
from dodo.structure import Structure
from dodo.validate.clashes import (
    ALLOWED_OVERLAP,
    DISULFIDE_MAX_DISTANCE,
    HBOND_ALLOWED_OVERLAP,
    VDW_RADII,
    ca_only_residue_mask,
    contact_limit,
    covalent_bond_pairs,
    validate_clashes,
)
from dodo.validate.reference import RESIDUE_BONDS

DATA = Path(__file__).resolve().parents[1] / "data" / "structures"

# ---------------------------------------------------------------------------
# Synthetic structure builder
# ---------------------------------------------------------------------------

#: One residue's worth of atoms: name -> coordinate.
AtomSpec = Mapping[str, Sequence[float]]

#: One residue: (residue name, atoms, chain id, residue number).
ResidueSpec = tuple[str, AtomSpec, str, int]


def build(residues: Sequence[ResidueSpec]) -> Structure:
    """Assemble a structure from explicitly placed atoms.

    Every coordinate in these tests is written out by hand rather than generated, because
    the whole point is to control exactly which pairs are close and by how much.
    """
    xyz: list[Sequence[float]] = []
    names: list[str] = []
    elements: list[str] = []
    residue_names: list[str] = []
    residue_numbers: list[int] = []
    chain_ids: list[str] = []
    for residue_name, atoms, chain_id, residue_number in residues:
        for atom_name, coordinate in atoms.items():
            xyz.append(coordinate)
            names.append(atom_name)
            # Element from the first character of the atom name, which is how the PDB
            # format works for every atom these tests use.
            elements.append("SE" if atom_name == "SE" else atom_name[0])
            residue_names.append(residue_name)
            residue_numbers.append(residue_number)
            chain_ids.append(chain_id)
    return Structure.from_atom_records(
        xyz=np.array(xyz, dtype=np.float64),
        atom_name=names,
        element=elements,
        residue_name=residue_names,
        residue_number=residue_numbers,
        chain_id=chain_ids,
        source="synthetic",
    )


def alanine(origin: Sequence[float]) -> dict[str, list[float]]:
    """Build an ALA residue whose bonds are exactly the measured lengths.

    Bond *angles* are not realistic and deliberately so: every intra-ALA atom pair is
    within three bonds of every other, so no intra-residue pair is ever contact-checked
    and the angles cannot influence any result. What matters is that each bonded pair sits
    at its :data:`~dodo.validate.reference.RESIDUE_BONDS` length, so the bond graph finds
    it.
    """
    table = RESIDUE_BONDS["ALA"]
    x, y, z = origin
    ca_n = table[("CA", "N")][0]
    ca_c = table[("C", "CA")][0]
    ca_cb = table[("CA", "CB")][0]
    c_o = table[("C", "O")][0]
    return {
        "N": [x + ca_n, y, z],
        "CA": [x, y, z],
        "C": [x - ca_c, y, z],
        "O": [x - ca_c, y + c_o, z],
        "CB": [x, y + ca_cb, z],
    }


def ca_only(origin: Sequence[float]) -> dict[str, list[float]]:
    """Build a rebuilt residue: an alpha carbon and nothing else."""
    return {"CA": list(origin)}


#: Spectator residues inserted between each pair by :func:`spaced`. Three, so that the
#: residues either side are four indices apart -- clear of ``CLASH_EXCLUDE_WITHIN_RESIDUES``,
#: which is 2 and is the wider of the two sequence exclusions.
SPACERS_PER_GAP = 3


def spaced(*residues: ResidueSpec) -> list[ResidueSpec]:
    """Interleave far-away spectator residues between the ones given.

    A test that means "these two residues are far apart in sequence" says so by putting
    something between them. The positional exemption around a lone alpha carbon counts
    residues along the chain, so with nothing in between the pair could be excused as a
    neighbour and the test would pass for the wrong reason.

    The spacers are spread out rather than stacked, because three residues at the same
    point would themselves be the loudest clash in the structure.
    """
    assert SPACERS_PER_GAP > CLASH_EXCLUDE_WITHIN_RESIDUES
    out: list[ResidueSpec] = []
    spacer = 0
    for i, residue in enumerate(residues):
        if i:
            for _ in range(SPACERS_PER_GAP):
                spacer += 1
                out.append(("UNK", {"C": [1000.0 + 20.0 * spacer, 1000.0, 0.0]}, "A", 900 + spacer))
        out.append(residue)
    return out


def isolated_pair(
    element_a: str,
    element_b: str,
    separation: float,
    *,
    chain_b: str = "A",
) -> Structure:
    """Build two single-atom residues at a controlled separation, with nothing else nearby.

    Each residue is named ``UNK`` so it has no bond table, and carries one atom, so the two
    atoms cannot be bonded, 1-3 or 1-4 related.

    Spectator residues sit between them, 1000 A away; see :func:`spaced` for why.
    """
    return build(
        spaced(
            ("UNK", {element_a: [0.0, 0.0, 0.0]}, "A", 1),
            ("UNK", {element_b: [separation, 0.0, 0.0]}, chain_b, 3),
        )
    )


def sulfur_pair(separation: float) -> Structure:
    """Build two cysteine gamma sulfurs at a controlled separation."""
    return build(
        spaced(
            ("CYS", {"SG": [0.0, 0.0, 0.0]}, "A", 1),
            ("CYS", {"SG": [separation, 0.0, 0.0]}, "A", 3),
        )
    )


def pairs_within_three_bonds(
    structure: Structure, bonds: np.ndarray | Sequence[Sequence[int]]
) -> dict[tuple[int, int], int]:
    """Every atom pair joined by one, two or three bonds, mapped to that number.

    A plain breadth-first search from each atom. Deliberately the slow, obvious way: the
    validator builds the same relation from closed forms over an adjacency table, and a test
    of that needs an answer worked out some other way.
    """
    neighbours: dict[int, set[int]] = {atom: set() for atom in range(structure.n_atoms)}
    for a, b in np.asarray(bonds).tolist():
        neighbours[a].add(b)
        neighbours[b].add(a)
    found: dict[tuple[int, int], int] = {}
    for start in range(structure.n_atoms):
        reached = {start}
        frontier = {start}
        for n_bonds in (1, 2, 3):
            frontier = {n for atom in frontier for n in neighbours[atom]} - reached
            reached |= frontier
            for other in frontier:
                if other > start:
                    found[(start, other)] = n_bonds
    return found


def residues_from(
    structure: Structure,
    first: int,
    count: int,
    *,
    chains: Sequence[str] | None = None,
    numbers: Sequence[int] | None = None,
) -> list[ResidueSpec]:
    """Lift ``count`` consecutive residues out of a real structure, as specs for :func:`build`.

    Real geometry matters for the junction tests: whether a 1-3 pair across a peptide bond
    is legitimately close is a fact about real backbones, and a hand-placed dipeptide would
    only be asserting its own arithmetic.
    """
    out: list[ResidueSpec] = []
    for k in range(count):
        index = first + k
        atoms = structure.atom_slice_for_residues(index, index + 1)
        out.append(
            (
                str(structure.residue_name[index]),
                {
                    str(name): xyz.tolist()
                    for name, xyz in zip(
                        structure.atom_name[atoms], structure.xyz[atoms], strict=True
                    )
                },
                chains[k] if chains is not None else "A",
                numbers[k] if numbers is not None else int(structure.residue_number[index]),
            )
        )
    return out


# ---------------------------------------------------------------------------
# Limits
# ---------------------------------------------------------------------------


class TestContactLimit:
    def test_carbon_carbon_limit_is_radius_sum_less_allowance(self) -> None:
        assert contact_limit("C", "C") == pytest.approx(2.0 * VDW_RADII["C"] - ALLOWED_OVERLAP)
        assert contact_limit("C", "C") == pytest.approx(2.80)

    def test_polar_pairs_get_the_hydrogen_bond_allowance(self) -> None:
        expected = VDW_RADII["N"] + VDW_RADII["O"] - HBOND_ALLOWED_OVERLAP
        assert contact_limit("N", "O") == pytest.approx(expected)
        assert contact_limit("N", "O") == pytest.approx(2.17)

    def test_polar_limit_is_looser_than_ordinary_limit(self) -> None:
        """Otherwise every hydrogen bond in the input is a finding."""
        assert contact_limit("N", "O") < contact_limit("C", "O")

    def test_sulfur_does_not_get_the_polar_allowance(self) -> None:
        """Measured: sulfur contacts never need it. See POLAR_ELEMENTS."""
        assert contact_limit("S", "O") == pytest.approx(
            VDW_RADII["S"] + VDW_RADII["O"] - ALLOWED_OVERLAP
        )

    def test_case_insensitive(self) -> None:
        assert contact_limit("se", "c") == contact_limit("SE", "C")

    def test_unknown_element_falls_back_to_carbon(self) -> None:
        assert contact_limit("XX", "C") == pytest.approx(contact_limit("C", "C"))


# ---------------------------------------------------------------------------
# CA-only detection
# ---------------------------------------------------------------------------


class TestCaOnlyResidueMask:
    def test_single_ca_residue_is_ca_only(self) -> None:
        structure = build([("ALA", ca_only([0.0, 0.0, 0.0]), "A", 1)])
        assert ca_only_residue_mask(structure).tolist() == [True]

    def test_all_atom_residue_is_not_ca_only(self) -> None:
        structure = build([("ALA", alanine([0.0, 0.0, 0.0]), "A", 1)])
        assert ca_only_residue_mask(structure).tolist() == [False]

    def test_backbone_only_residue_is_not_ca_only(self) -> None:
        """``rebuild(all_atom=True)`` places N, C and O but no side chain.

        That residue has real backbone atoms, so element-aware limits apply to it and are
        strictly more informative than one CA exclusion sphere. Treating it as CA-only
        would silently coarsen the check on exactly the output DODO is moving towards.
        """
        atoms = alanine([0.0, 0.0, 0.0])
        del atoms["CB"]
        structure = build([("ALA", atoms, "A", 1)])
        assert ca_only_residue_mask(structure).tolist() == [False]

    def test_single_atom_residue_that_is_not_a_ca_is_not_ca_only(self) -> None:
        """A lone heteroatom is not a rebuilt residue and must not borrow its limit."""
        structure = build([("UNK", {"ZN": [0.0, 0.0, 0.0]}, "A", 1)])
        assert ca_only_residue_mask(structure).tolist() == [False]

    def test_mixed_structure_reports_per_residue(self) -> None:
        structure = build(
            [
                ("ALA", alanine([0.0, 0.0, 0.0]), "A", 1),
                ("ALA", ca_only([20.0, 0.0, 0.0]), "A", 2),
                ("ALA", alanine([40.0, 0.0, 0.0]), "A", 3),
            ]
        )
        assert ca_only_residue_mask(structure).tolist() == [False, True, False]


# ---------------------------------------------------------------------------
# The bond graph, which is what every exclusion rests on
# ---------------------------------------------------------------------------


class TestCovalentBondPairs:
    def test_intra_residue_bonds_come_from_the_measured_table(self) -> None:
        structure = build([("ALA", alanine([0.0, 0.0, 0.0]), "A", 1)])
        bonds = covalent_bond_pairs(structure)
        found = {
            tuple(sorted((str(structure.atom_name[a]), str(structure.atom_name[b]))))
            for a, b in bonds
        }
        # C-OXT is in the table too, but this residue has no OXT.
        assert found == {pair for pair in RESIDUE_BONDS["ALA"] if "OXT" not in pair}

    def test_ca_only_structure_has_no_covalent_bonds(self) -> None:
        """A CA-CA virtual bond is not a covalent bond.

        A CA-CA virtual bond is not a covalent bond, and pretending otherwise would
        exclude everything within three virtual bonds -- six residues of real trace.
        """
        structure = build([("ALA", ca_only([3.81 * i, 0.0, 0.0]), "A", i + 1) for i in range(5)])
        bonds = covalent_bond_pairs(structure)
        assert bonds.shape == (0, 2)

    def test_peptide_bond_is_found(self) -> None:
        first = alanine([0.0, 0.0, 0.0])
        # Place the next residue's N 1.34 A from this residue's C, along -x.
        second = alanine([-6.0, 0.0, 0.0])
        second["N"] = [first["C"][0] - 1.3394, 0.0, 0.0]
        structure = build([("ALA", first, "A", 1), ("ALA", second, "A", 2)])
        bonds = covalent_bond_pairs(structure)
        pairs = {
            tuple(sorted((int(structure.residue_index[a]), int(structure.residue_index[b]))))
            for a, b in bonds
        }
        assert (0, 1) in pairs

    def test_no_peptide_bond_across_a_chain_break(self) -> None:
        """Residues adjacent in index because the ones between are unmodelled.

        Inventing a bond there would exempt everything within three bonds of it at the far
        end of a gap tens of Angstroms wide, which is a silent hole in the check.
        """
        structure = build(
            [
                ("ALA", alanine([0.0, 0.0, 0.0]), "A", 1),
                ("ALA", alanine([40.0, 0.0, 0.0]), "A", 25),
            ]
        )
        bonds = covalent_bond_pairs(structure)
        crossing = [
            (a, b) for a, b in bonds if structure.residue_index[a] != structure.residue_index[b]
        ]
        assert crossing == []

    def test_no_peptide_bond_across_a_chain_boundary(self) -> None:
        first = alanine([0.0, 0.0, 0.0])
        second = alanine([-6.0, 0.0, 0.0])
        second["N"] = [first["C"][0] - 1.3394, 0.0, 0.0]
        structure = build([("ALA", first, "A", 1), ("ALA", second, "B", 1)])
        bonds = covalent_bond_pairs(structure)
        crossing = [
            (a, b) for a, b in bonds if structure.residue_index[a] != structure.residue_index[b]
        ]
        assert crossing == [], "two chains that happen to touch are not covalently joined"

    def test_disulfide_is_a_bond(self) -> None:
        structure = build(
            [
                (
                    "CYS",
                    {"CA": [0.0, 0.0, 0.0], "CB": [1.53, 0.0, 0.0], "SG": [3.33, 0.0, 0.0]},
                    "A",
                    1,
                ),
                (
                    "CYS",
                    {"CA": [10.0, 0.0, 0.0], "CB": [8.47, 0.0, 0.0], "SG": [5.38, 0.0, 0.0]},
                    "A",
                    20,
                ),
            ]
        )
        bonds = covalent_bond_pairs(structure)
        names = {
            tuple(sorted((str(structure.atom_name[a]), str(structure.atom_name[b]))))
            for a, b in bonds
        }
        assert ("SG", "SG") in names

    def test_terminal_oxt_is_bonded_by_the_distance_fallback(self) -> None:
        """A terminal OXT must be bonded to its own carbonyl carbon.

        OXT is in no residue's bond table. Left unbonded it sits 1.23 A from its own C
        and is the closest contact in the structure -- one false finding per chain, 32
        across the fixtures.
        """
        atoms = alanine([0.0, 0.0, 0.0])
        atoms["OXT"] = [atoms["C"][0], atoms["C"][1] - 1.25, atoms["C"][2]]
        structure = build([("ALA", atoms, "A", 1)])
        bonds = covalent_bond_pairs(structure)
        names = {
            tuple(sorted((str(structure.atom_name[a]), str(structure.atom_name[b]))))
            for a, b in bonds
        }
        assert ("C", "OXT") in names
        assert validate_clashes(structure).ok

    def test_unknown_residue_is_bonded_by_distance(self) -> None:
        """A residue with no bond table still gets its bonds, by distance.

        A modified residue with no table -- here a selenomethionine -- still needs its
        bonds, and the C-SE bond at 1.95 A is longer than the light-atom cutoff allows.
        """
        structure = build(
            [
                (
                    "MSE",
                    {"CG": [0.0, 0.0, 0.0], "SE": [1.95, 0.0, 0.0], "CE": [3.90, 0.0, 0.0]},
                    "A",
                    1,
                )
            ]
        )
        bonds = covalent_bond_pairs(structure)
        assert bonds.shape[0] == 2
        assert validate_clashes(structure).ok

    def test_bonds_are_sorted_deduplicated_and_low_index_first(self) -> None:
        structure = build([("ALA", alanine([0.0, 0.0, 0.0]), "A", 1)])
        bonds = covalent_bond_pairs(structure)
        assert np.all(bonds[:, 0] < bonds[:, 1])
        assert len(np.unique(bonds, axis=0)) == len(bonds)


# ---------------------------------------------------------------------------
# What must not be flagged
# ---------------------------------------------------------------------------


class TestExclusions:
    def test_bonded_atoms_are_not_clashes(self) -> None:
        """Every bond in an ALA is 1.2-1.5 A, far inside every limit."""
        structure = build([("ALA", alanine([0.0, 0.0, 0.0]), "A", 1)])
        assert validate_clashes(structure).ok

    def test_one_three_pair_at_the_measured_minimum_is_not_a_clash(self) -> None:
        """A 1-3 pair at the measured minimum separation is legitimate geometry.

        Measured, 1-3 pairs start at 2.096 A -- inside every limit and fixed by bond
        angles, so nothing can be done about them and nothing should be said.
        """
        atoms = {
            "CA": [0.0, 0.0, 0.0],
            "CB": [1.53, 0.0, 0.0],
            # CG is bonded to CB and 2.10 A from CA: a 1-3 pair at the observed minimum.
            "CG": [1.53 + 1.42, 0.0, 0.0],
        }
        atoms["CG"] = [2.10, 0.0, 0.0]
        structure = build([("LEU", atoms, "A", 1)])
        report = validate_clashes(structure)
        assert report.ok, report.describe()

    def test_one_four_pair_in_a_cis_conformation_is_not_a_clash(self) -> None:
        """A 1-4 pair reaching 2.40 A means its dihedral is near cis, which is legitimate.

        Measured, 1-4 pairs in the fixtures start at 2.404 A, below the 2.80 A C-C limit,
        so without this exclusion the four fixtures report 2,016 of them.
        """
        atoms = {
            "CA": [0.0, 0.0, 0.0],
            "CB": [1.53, 0.0, 0.0],
            "CG": [2.10, 1.42, 0.0],
            # CD is bonded to CG and 2.40 A from CA.
            "CD": [0.9, 2.2, 0.0],
        }
        structure = build([("LYS", atoms, "A", 1)])
        bonds = covalent_bond_pairs(structure)
        assert bonds.shape[0] == 3, "CA-CB, CB-CG, CG-CD"
        distance = float(np.linalg.norm(structure.xyz[0] - structure.xyz[3]))
        assert 2.3 < distance < 2.5, f"the test's own geometry: CA-CD is {distance:.3f} A"
        assert validate_clashes(structure).ok

    def test_disulfide_at_two_angstroms_is_not_a_clash(self) -> None:
        report = validate_clashes(sulfur_pair(2.05))
        assert report.ok, report.describe()

    def test_two_sulfurs_too_far_apart_to_be_a_disulfide_are_a_clash(self) -> None:
        """The exemption is a distance window, not a blanket pass for sulfur."""
        report = validate_clashes(sulfur_pair(DISULFIDE_MAX_DISTANCE + 0.2))
        assert not report.ok
        assert report.violations[0].kind == "atom_contact"

    def test_hydrogen_bond_at_two_point_eight_is_not_a_clash(self) -> None:
        """The single commonest false positive. There are 12,063 of these in the fixtures."""
        report = validate_clashes(isolated_pair("N", "O", 2.80))
        assert report.ok, report.describe()

    def test_short_hydrogen_bond_at_the_measured_minimum_is_not_a_clash(self) -> None:
        """The tightest hydrogen bond in the fixture set is not a clash.

        2.293 A, the ASN611 ND2 to HIS613 NE2 bond in dnmt3a. Real, and the tightest
        polar contact in the fixture set.
        """
        assert validate_clashes(isolated_pair("N", "N", 2.293)).ok

    def test_polar_pair_below_the_polar_limit_is_still_a_clash(self) -> None:
        """The allowance is a relaxation, not an exemption."""
        report = validate_clashes(isolated_pair("N", "O", 2.00))
        assert not report.ok

    def test_consecutive_residues_are_checked_against_each_other(self) -> None:
        """Being next to each other in sequence excuses nothing.

        Two beta carbons of consecutive residues are five bonds apart, and 2.0 A between them
        is a collision. This test used to assert the opposite -- "sequence neighbours are
        exempt from the all-atom rule" -- and that exemption is what was removed: it hid 39,
        12 and 77 real contacts on rebuilt arf19, dnmt3a and p300.
        """
        structure = build(
            [
                ("ALA", {"CB": [0.0, 0.0, 0.0]}, "A", 1),
                ("ALA", {"CB": [2.0, 0.0, 0.0]}, "A", 2),
            ]
        )
        report = validate_clashes(structure)
        assert [(v.atom_name_a, v.atom_name_b) for v in report.violations] == [("CB", "CB")]
        assert report.violations[0].separation == pytest.approx(2.0)

    def test_residues_two_apart_are_checked(self) -> None:
        """Two apart was always checked; now it is no different from one apart."""
        structure = build(
            [
                ("ALA", {"CB": [0.0, 0.0, 0.0]}, "A", 1),
                ("ALA", {"CB": [50.0, 0.0, 0.0]}, "A", 2),
                ("ALA", {"CB": [2.0, 0.0, 0.0]}, "A", 3),
            ]
        )
        report = validate_clashes(structure)
        assert not report.ok
        assert {report.violations[0].residue_a, report.violations[0].residue_b} == {0, 2}

    def test_sequence_exclusion_does_not_cross_chains(self) -> None:
        """Nothing is excused across a chain boundary, even when asked for by position.

        Index adjacency between two different chains means nothing; a collision there is
        a collision. ``atom_exclude_within=1`` is the old reading of "adjacent", and it does
        not reach across the boundary either.
        """
        structure = build(
            [
                ("ALA", {"CB": [0.0, 0.0, 0.0]}, "A", 1),
                ("ALA", {"CB": [2.0, 0.0, 0.0]}, "B", 1),
            ]
        )
        assert not validate_clashes(structure).ok
        assert not validate_clashes(structure, atom_exclude_within=1).ok

    def test_hydrogens_are_skipped(self) -> None:
        """Hydrogens take no part in the check.

        An explicit-H input names hydrogens H, HB2 and so on, none of which are in the
        measured bond tables, so each would be an unbonded atom 1 A from its parent.
        """
        atoms = alanine([0.0, 0.0, 0.0])
        atoms["H"] = [atoms["N"][0] + 1.0, 0.0, 0.0]
        structure = build([("ALA", atoms, "A", 1)])
        report = validate_clashes(structure)
        assert report.ok
        assert report.n_atoms_skipped == 1


# ---------------------------------------------------------------------------
# What must be flagged
# ---------------------------------------------------------------------------


class TestDetection:
    def test_two_carbons_on_top_of_each_other(self) -> None:
        report = validate_clashes(isolated_pair("C", "C", 0.4))
        assert not report.ok
        assert report.violations[0].separation == pytest.approx(0.4)
        assert report.violations[0].limit == pytest.approx(2.80)

    def test_coincident_atoms(self) -> None:
        """0.000 A. The defect the pre-rewrite output fixture is full of."""
        report = validate_clashes(isolated_pair("C", "O", 0.0))
        assert len(report.violations) == 1
        assert report.violations[0].separation == pytest.approx(0.0)

    def test_contact_just_inside_the_limit_is_flagged(self) -> None:
        assert not validate_clashes(isolated_pair("C", "C", 2.79)).ok

    def test_contact_just_outside_the_limit_is_not(self) -> None:
        assert validate_clashes(isolated_pair("C", "C", 2.81)).ok

    def test_element_awareness_changes_the_verdict(self) -> None:
        """2.5 A is a clash between two carbons and a hydrogen bond between an N and an O.

        A single-number cutoff cannot express that, which is the entire argument for
        element-aware limits.
        """
        assert not validate_clashes(isolated_pair("C", "C", 2.50)).ok
        assert validate_clashes(isolated_pair("N", "O", 2.50)).ok

    def test_rebuilt_ca_driven_through_a_folded_side_chain(self) -> None:
        """The CA rule reaches into all-atom geometry, not only CA-to-CA.

        The defect measured in real ``rebuild()`` output: a rebuilt CA 0.121 A from a
        folded domain's glutamate. The CA rule has to reach into all-atom geometry, not
        only CA-to-CA, or this is invisible.
        """
        structure = build(
            spaced(
                ("ALA", ca_only([0.0, 0.0, 0.0]), "A", 1),
                ("GLU", alanine([30.0, 0.0, 0.0]), "A", 12),
            )
        )
        # Put the folded residue's CB right on top of the rebuilt CA.
        structure.xyz[structure.atom_name == "CB"] = [0.12, 0.0, 0.0]
        report = validate_clashes(structure)
        assert len(report.violations) == 1
        violation = report.violations[0]
        assert violation.kind == "ca_contact"
        assert violation.limit == pytest.approx(CA_CLASH_DISTANCE)
        assert "alpha-carbon only" in violation.message


class TestCaOnlyRule:
    def test_two_rebuilt_cas_closer_than_the_clash_distance(self) -> None:
        structure = build(
            [
                ("ALA", ca_only([0.0, 0.0, 0.0]), "A", 1),
                ("ALA", ca_only([100.0, 0.0, 0.0]), "A", 2),
                ("ALA", ca_only([200.0, 0.0, 0.0]), "A", 3),
                ("ALA", ca_only([3.0, 0.0, 0.0]), "A", 4),
            ]
        )
        report = validate_clashes(structure)
        assert len(report.violations) == 1
        assert report.violations[0].kind == "ca_contact"
        assert report.violations[0].limit == pytest.approx(CA_CLASH_DISTANCE)

    def test_cas_at_the_clash_distance_are_fine(self) -> None:
        structure = build(
            [
                ("ALA", ca_only([0.0, 0.0, 0.0]), "A", 1),
                ("ALA", ca_only([100.0, 0.0, 0.0]), "A", 2),
                ("ALA", ca_only([200.0, 0.0, 0.0]), "A", 3),
                ("ALA", ca_only([CA_CLASH_DISTANCE + 0.01, 0.0, 0.0]), "A", 4),
            ]
        )
        assert validate_clashes(structure).ok

    def test_sequence_neighbours_within_the_exclusion_are_not_checked(self) -> None:
        """A CA trace's own near neighbours are exempt.

        A CA trace's own bonded neighbours sit at 3.81 A and its next-nearest at
        5.0-7.5 A; a tight turn brings i and i+2 closer still. Checking them reports every
        peptide bond, which is what the pre-rewrite whole-structure check did.
        """
        structure = build(
            [
                ("ALA", ca_only([0.0, 0.0, 0.0]), "A", 1),
                ("ALA", ca_only([1.0, 0.0, 0.0]), "A", 2),
                ("ALA", ca_only([2.0, 0.0, 0.0]), "A", 3),
            ]
        )
        assert CLASH_EXCLUDE_WITHIN_RESIDUES == 2
        assert validate_clashes(structure).ok

    def test_rebuilt_to_folded_boundary_is_not_a_false_positive(self) -> None:
        """THE regression test for this module.

        At the join between a rebuilt region and a folded domain, the rebuilt CA(i) sits
        about 2.43 A from N(i+1) of the folded residue it connects to -- correct backbone
        geometry, and closer than the 3.20 A CA rule. Residue i is CA-only so there is no
        C(i) and therefore no bond path to exclude the pair by. Only the sequence
        exclusion saves it, and without that every rebuilt region in every DODO structure
        reports a clash at each of its two ends.
        """
        folded = alanine([2.43 + 1.4561, 0.0, 0.0])
        folded["N"] = [2.43, 0.0, 0.0]
        structure = build([("ALA", ca_only([0.0, 0.0, 0.0]), "A", 41), ("ALA", folded, "A", 42)])
        distance = float(
            np.linalg.norm(structure.xyz[0] - structure.xyz[structure.atom_name == "N"][0])
        )
        assert distance == pytest.approx(2.43), "the test's own geometry"
        report = validate_clashes(structure)
        assert report.ok, report.describe()

    def test_ca_rule_applies_even_when_the_other_residue_is_all_atom(self) -> None:
        structure = build(
            spaced(
                ("ALA", ca_only([0.0, 0.0, 0.0]), "A", 1),
                # Two atoms, so this residue is all-atom rather than CA-only.
                ("ALA", {"CA": [2.9, 0.0, 0.0], "CB": [2.9, 1.5337, 0.0]}, "A", 20),
            )
        )
        report = validate_clashes(structure)
        assert not report.ok
        assert all(v.kind == "ca_contact" for v in report.violations)
        assert all(v.limit == pytest.approx(CA_CLASH_DISTANCE) for v in report.violations)

    def test_all_atom_pair_at_the_same_distance_is_not_flagged(self) -> None:
        """The all-atom rule is more permissive than the CA rule, deliberately.

        The counterpart of the previous test: 2.9 A between two carbons of two all-atom
        residues is tight packing, not a clash. The CA rule is stricter on purpose, because
        one atom is standing in for a whole residue.
        """
        structure = build(
            spaced(
                ("ALA", {"CA": [0.0, 0.0, 0.0], "CB": [0.0, 1.5337, 0.0]}, "A", 1),
                ("ALA", {"CA": [2.9, 0.0, 0.0], "CB": [2.9, 1.5337, 0.0]}, "A", 20),
            )
        )
        assert validate_clashes(structure).ok


# ---------------------------------------------------------------------------
# Report surface
# ---------------------------------------------------------------------------


class TestClashReport:
    def test_clean_report_is_truthy_and_ok(self) -> None:
        report = validate_clashes(isolated_pair("C", "C", 5.0))
        assert report.ok
        assert bool(report) is True
        assert report.violations == ()
        assert report.worst is None

    def test_dirty_report_is_falsy(self) -> None:
        report = validate_clashes(isolated_pair("C", "C", 1.0))
        assert not report.ok
        assert bool(report) is False

    def test_message_names_both_residues_the_value_and_the_limit(self) -> None:
        structure = build(
            spaced(
                ("GLU", {"OE1": [0.0, 0.0, 0.0]}, "A", 142),
                ("LYS", {"NZ": [1.5, 0.0, 0.0]}, "B", 300),
            )
        )
        message = validate_clashes(structure).violations[0].message
        assert "A:GLU142" in message
        assert "B:LYS300" in message
        assert "1.500" in message
        assert "2.17" in message
        assert message.endswith(".")

    def test_messages_are_the_structures_own_residue_labels(self) -> None:
        structure = build(
            spaced(
                ("ALA", ca_only([0.0, 0.0, 0.0]), "A", 7),
                ("ALA", ca_only([1.0, 0.0, 0.0]), "A", 99),
            )
        )
        violation = validate_clashes(structure).violations[0]
        assert violation.label_a == structure.residue_label(violation.residue_a)
        assert violation.label_b == structure.residue_label(violation.residue_b or 0)

    def test_worst_ranks_by_overlap_not_by_raw_distance(self) -> None:
        """``worst`` ranks by overlap depth rather than by raw separation.

        A 2.30 A N-O contact is 0.13 A inside its limit; a 2.30 A CA-CA contact is 0.90 A
        inside its. Ranking by distance alone would call them equally bad.
        """
        structure = build(
            spaced(
                ("ALA", ca_only([0.0, 0.0, 0.0]), "A", 1),
                ("ALA", ca_only([2.30, 0.0, 0.0]), "A", 10),
                ("UNK", {"N": [100.0, 0.0, 0.0]}, "A", 20),
                ("UNK", {"O": [102.15, 0.0, 0.0]}, "A", 30),
            )
        )
        report = validate_clashes(structure)
        assert len(report.violations) == 2
        worst = report.worst
        assert worst is not None
        assert worst.kind == "ca_contact"
        assert worst.overlap > 0.8

    def test_of_kind_partitions_the_violations(self) -> None:
        structure = build(
            spaced(
                ("ALA", ca_only([0.0, 0.0, 0.0]), "A", 1),
                ("ALA", ca_only([2.0, 0.0, 0.0]), "A", 10),
                ("UNK", {"C": [100.0, 0.0, 0.0]}, "A", 20),
                ("UNK", {"C": [101.0, 0.0, 0.0]}, "A", 30),
            )
        )
        report = validate_clashes(structure)
        assert len(report.of_kind("ca_contact")) == 1
        assert len(report.of_kind("atom_contact")) == 1
        assert len(report.of_kind("ca_contact")) + len(report.of_kind("atom_contact")) == len(
            report.violations
        )

    def test_violating_residues_covers_both_ends(self) -> None:
        structure = build(
            spaced(
                ("UNK", {"C": [0.0, 0.0, 0.0]}, "A", 1),
                ("UNK", {"C": [1.0, 0.0, 0.0]}, "A", 20),
            )
        )
        assert validate_clashes(structure).violating_residues == (0, 1 + SPACERS_PER_GAP)

    def test_describe_truncates_and_says_how_many_remain(self) -> None:
        structure = build(
            spaced(*[("UNK", {"C": [0.4 * i, 0.0, 0.0]}, "A", 10 * (i + 1)) for i in range(8)])
        )
        report = validate_clashes(structure)
        assert len(report.violations) > 3
        described = report.describe(max_violations=3)
        assert described.count("  - ") == 4  # three violations plus the "and N more" line
        assert "more clash(es)" in described

    def test_describe_lists_the_worst_first(self) -> None:
        structure = build(
            spaced(
                ("UNK", {"C": [0.0, 0.0, 0.0]}, "A", 1),
                ("UNK", {"C": [2.70, 0.0, 0.0]}, "A", 20),
                ("UNK", {"C": [0.0, 2.75, 0.0]}, "A", 40),
            )
        )
        report = validate_clashes(structure)
        assert len(report.violations) == 2
        first_line = report.describe().splitlines()[1]
        assert "2.700" in first_line, "the 2.70 A pair is the deeper overlap"

    def test_summary_reports_what_was_checked(self) -> None:
        structure = isolated_pair("C", "C", 5.0)
        summary = validate_clashes(structure).summary()
        assert f"{structure.n_atoms} atoms" in summary
        assert "no clashes" in summary

    def test_raise_if_invalid_is_silent_when_clean(self) -> None:
        validate_clashes(isolated_pair("C", "C", 5.0)).raise_if_invalid()

    def test_raise_if_invalid_raises_geometry_error(self) -> None:
        report = validate_clashes(isolated_pair("C", "C", 0.5))
        with pytest.raises(GeometryError, match="Steric clashes detected"):
            report.raise_if_invalid()

    def test_report_is_hashable_and_comparable(self) -> None:
        """Two reports compare and hash without raising.

        ``eq=False`` exists so that comparing two reports does not raise "truth value of
        an array is ambiguous".
        """
        a = validate_clashes(isolated_pair("C", "C", 5.0))
        b = validate_clashes(isolated_pair("C", "C", 5.0))
        assert a != b
        assert len({a, b}) == 2

    def test_pair_accounting_shows_the_exclusions_are_load_bearing(self) -> None:
        structure = build([("ALA", alanine([0.0, 0.0, 0.0]), "A", 1)])
        report = validate_clashes(structure)
        assert report.n_pairs_excluded == 8, (
            "every intra-ALA pair inside the search radius is within three bonds; the two "
            "that are not counted here are further apart than the largest limit"
        )
        assert report.n_pairs_checked == 0


# ---------------------------------------------------------------------------
# Unusable input
# ---------------------------------------------------------------------------


class TestUnusableInput:
    def test_empty_structure_raises(self) -> None:
        structure = build([("ALA", ca_only([0.0, 0.0, 0.0]), "A", 1)])
        structure.xyz = np.zeros((0, 3))
        with pytest.raises(EmptyStructureError):
            validate_clashes(structure)

    @pytest.mark.parametrize(
        "kwargs",
        [
            {"allowed_overlap": -0.1},
            {"hbond_allowed_overlap": float("nan")},
            {"ca_clash_distance": float("inf")},
            {"ca_exclude_within": -1},
            {"atom_exclude_within": -1},
        ],
    )
    def test_bad_arguments_raise(self, kwargs: dict[str, float]) -> None:
        with pytest.raises(GeometryError):
            validate_clashes(isolated_pair("C", "C", 5.0), **kwargs)

    def test_single_atom_structure_is_a_clean_report_not_an_error(self) -> None:
        report = validate_clashes(build([("ALA", ca_only([0.0, 0.0, 0.0]), "A", 1)]))
        assert report.ok
        assert report.n_pairs_checked == 0

    def test_non_finite_coordinate_is_reported_not_raised(self) -> None:
        """A non-finite coordinate is reported rather than raised.

        A NaN coordinate makes cKDTree raise something opaque. Reporting it against its
        residue is the whole reason this returns a report.
        """
        structure = isolated_pair("C", "C", 5.0)
        structure.xyz[1] = [np.nan, 0.0, 0.0]
        report = validate_clashes(structure)
        assert len(report.of_kind("non_finite")) == 1
        violation = report.of_kind("non_finite")[0]
        assert violation.atom_b is None
        assert violation.label_a in violation.message
        assert not report.ok

    def test_finite_atoms_are_still_checked_around_a_non_finite_one(self) -> None:
        structure = build(
            [
                ("UNK", {"C": [0.0, 0.0, 0.0]}, "A", 1),
                ("UNK", {"C": [np.nan, 0.0, 0.0]}, "A", 20),
                ("UNK", {"C": [1.0, 0.0, 0.0]}, "A", 40),
            ]
        )
        report = validate_clashes(structure)
        assert len(report.of_kind("non_finite")) == 1
        assert len(report.of_kind("atom_contact")) == 1

    def test_worst_falls_back_to_a_non_finite_violation(self) -> None:
        structure = isolated_pair("C", "C", 5.0)
        structure.xyz[1] = [np.nan, 0.0, 0.0]
        worst = validate_clashes(structure).worst
        assert worst is not None
        assert worst.kind == "non_finite"


# ---------------------------------------------------------------------------
# Calibration against the real fixtures
# ---------------------------------------------------------------------------

#: Read each fixture once; 6kn7 is 5 MB of PDB.
_CACHE: dict[str, Structure] = {}


def fixture_structure(name: str) -> Structure:
    if name not in _CACHE:
        _CACHE[name] = read_structure(DATA / name)
    return _CACHE[name]


class TestFixtureCalibration:
    """The six unmodified fixtures.

    Four are real deposited or predicted structures and should be essentially clean. Two
    -- ``test.pdb`` and ``testing_translation.pdb`` -- are pre-rewrite DODO output and are
    the positive controls: ``test.pdb``'s CA-CA bonds run 1.23 to 562 A, and
    ``testing_translation.pdb`` still has the orphaned non-CA atoms fixed in commit
    026c4f1, some of them coincident to 0.000 A. If the validator ever reports those two
    as clean it has stopped working.
    """

    def test_alphafold_dnmt3a_is_clean(self) -> None:
        report = validate_clashes(fixture_structure("dnmt3a.pdb"))
        assert report.violations == (), report.describe()

    def test_alphafold_arf19_is_clean(self) -> None:
        report = validate_clashes(fixture_structure("arf19.pdb"))
        assert report.violations == (), report.describe()

    def test_alphafold_p300_reports_only_its_own_broken_patch(self) -> None:
        """Measured: 15 violations, 13 of which are MET121 superimposed on PRO659.

        That is genuinely in the input -- both residues have pLDDT near 30, and AlphaFold
        piled two low-confidence stretches 538 residues apart on top of each other, CA to
        CA at 2.336 A. It is not DODO's doing and it is not this module's error; it is a
        defect in the file, and reporting it is correct.
        """
        report = validate_clashes(fixture_structure("p300.pdb"))
        assert len(report.violations) <= 20, report.describe(20)
        labels = {(v.label_a, v.label_b) for v in report.violations}
        assert ("A:MET121", "A:PRO659") in labels
        broken_patch = [v for v in report.violations if v.label_a == "A:MET121"]
        assert len(broken_patch) >= 10

    def test_em_assembly_findings_are_sparse_and_real(self) -> None:
        """Findings on the EM assembly are sparse, and real.

        6kn7 is a 6.60 A electron microscopy model: its side chains are not resolved by the
        data at all, and the deposited coordinates contain real overlaps.

        Measured, 143 violations over 61,511 atoms -- one per 430 atoms -- at 83 distinct
        sequence positions, each repeated across up to 9 of the 29 NCS copies. That
        repetition is the evidence they are features of the model rather than artefacts of
        this check: a validator bug would not land on the same residue pair in nine
        independent chains.
        """
        structure = fixture_structure("6kn7.pdb")
        report = validate_clashes(structure)
        assert len(report.violations) <= 160, report.describe(20)
        assert len(report.violations) < structure.n_atoms / 300
        positions = {
            (v.atom_name_a, v.atom_name_b, int(structure.residue_number[v.residue_a]))
            for v in report.violations
        }
        assert len(positions) < len(report.violations), "findings recur across the NCS copies"

    @pytest.mark.parametrize("stem", ["arf19", "p300", "6kn7"])
    def test_the_same_structure_read_two_ways_gives_the_same_answer(
        self, stem: str, cif_from_pdb: Callable[[str], Path]
    ) -> None:
        """The findings must be properties of the coordinates, not of the reader.

        The temporary mmCIF comes from the raw PDB records. Measured, the counts agree exactly
        (0, 15 and 143), which is worth asserting: an exclusion that depended on atom ordering, on
        chain-id spelling or on how altLocs were resolved would diverge here and nowhere
        else in this file.
        """
        from_pdb = validate_clashes(fixture_structure(f"{stem}.pdb"))
        from_cif = validate_clashes(read_structure(cif_from_pdb(stem)))
        assert len(from_pdb.violations) == len(from_cif.violations)
        assert {round(v.separation, 3) for v in from_pdb.violations} == {
            round(v.separation, 3) for v in from_cif.violations
        }

    def test_pre_rewrite_ca_trace_fixture_is_caught(self) -> None:
        report = validate_clashes(fixture_structure("test.pdb"))
        assert len(report.violations) > 1000
        assert report.n_ca_only_residues == report.n_residues

    def test_pre_rewrite_output_with_orphaned_atoms_is_caught(self) -> None:
        """The v1 output fixture with orphaned atoms is caught.

        Measured: 1,302 violations, including atoms at 0.000 A. This fixture is v1
        output from before the orphaned-atom fix, so it contains both regimes at once and
        exercises the CA rule and the all-atom rule in the same structure.
        """
        report = validate_clashes(fixture_structure("testing_translation.pdb"))
        assert len(report.violations) > 500
        assert report.of_kind("ca_contact")
        assert report.of_kind("atom_contact")
        worst = report.worst
        assert worst is not None
        assert worst.separation < 1.0

    @pytest.mark.parametrize(
        "name", ["dnmt3a.pdb", "arf19.pdb", "p300.pdb", "6kn7.pdb", "testing_translation.pdb"]
    )
    def test_every_finding_is_actionable(self, name: str) -> None:
        """Every finding names the residues, the value and the limit.

        A finding a user cannot act on is noise: it must name both residues, both atoms,
        the measured distance and the limit, in one sentence.
        """
        structure = fixture_structure(name)
        for violation in validate_clashes(structure).violations:
            assert violation.label_a == structure.residue_label(violation.residue_a)
            assert violation.residue_b is not None
            assert violation.label_b == structure.residue_label(violation.residue_b)
            assert violation.label_a in violation.message
            assert violation.label_b in violation.message
            assert f"{violation.separation:.3f}" in violation.message
            assert violation.message.endswith(".")
            assert violation.separation < violation.limit

    def test_no_finding_is_within_three_bonds(self) -> None:
        """The exclusions have to hold on real structures, not only on synthetic ones.

        This used to assert that no finding lay between adjacent residues of one chain, which
        was the positional exemption's signature rather than a property worth having. What
        must hold is narrower and exact: no finding is a pair within three bonds, counted by
        a breadth-first search that shares nothing with the validator's own bookkeeping.
        """
        structure = fixture_structure("6kn7.pdb")
        report = validate_clashes(structure)
        within = pairs_within_three_bonds(structure, covalent_bond_pairs(structure))
        for violation in report.violations:
            assert violation.atom_b is not None
            assert (violation.atom_a, violation.atom_b) not in within, violation.message

    def test_the_em_assembly_has_twelve_contacts_between_adjacent_residues(self) -> None:
        """What dropping the positional exemption surfaced on unmodified input, in full.

        Measured: 12 on 6kn7 and none on any other all-atom fixture. Nine are a carbonyl
        oxygen against the next residue's carbonyl carbon (2.524-2.602 A, limit 2.62), two a
        beta carbon against the next proline's CD (2.675 and 2.680 A, limit 2.80) and one a
        CG2 against the next nitrogen (2.640 A, limit 2.65). All four bonds apart or more, all
        in a 6.60 A EM model, and each sequence position repeated across NCS copies -- which
        is the evidence that they are the model's and not this check's.
        """
        structure = fixture_structure("6kn7.pdb")
        report = validate_clashes(structure)
        adjacent = [
            v
            for v in report.violations
            if v.residue_b is not None
            and v.chain_a == v.chain_b
            and abs(v.residue_a - v.residue_b) == 1
        ]
        names = sorted(f"{v.atom_name_a}-{v.atom_name_b}" for v in adjacent)
        assert names == ["CB-CD"] * 2 + ["CG2-N"] + ["O-C"] * 9, names
        assert min(v.separation for v in adjacent) == pytest.approx(2.524, abs=5e-4)
        assert len(report.violations) == 143, "131 under the positional rule, and these 12"

    @pytest.mark.parametrize("name", ["dnmt3a.pdb", "arf19.pdb", "p300.pdb"])
    def test_alphafold_models_have_no_contact_between_adjacent_residues(self, name: str) -> None:
        """Measured: 0 over 4,409 junctions. The rule costs nothing on good input."""
        structure = fixture_structure(name)
        for violation in validate_clashes(structure).violations:
            assert violation.residue_b is not None
            assert abs(violation.residue_a - violation.residue_b) > 1, violation.message


class TestMeasuredClaims:
    """Locks in the numbers the module's own docstrings quote as justification.

    If someone widens or narrows an allowance, these fail and point at the sentence that
    is now wrong.
    """

    def test_disabling_the_hydrogen_bond_allowance_costs_findings(self) -> None:
        structure = fixture_structure("dnmt3a.pdb")
        assert validate_clashes(structure).ok
        without = validate_clashes(structure, hbond_allowed_overlap=ALLOWED_OVERLAP)
        assert len(without.violations) == 1, (
            "measured: treating polar pairs like any other adds 1 finding on dnmt3a, "
            "which is a real hydrogen bond"
        )

    def test_molprobity_strictness_reports_ordinary_packing(self) -> None:
        """A crystallographer's strictness reports ordinary packing here.

        0.40 A of allowed overlap is MolProbity's clash criterion. It is right for
        re-refined crystal structures and wrong here: measured, it reports 21 contacts in
        dnmt3a and 16 in arf19, both of which are clean AlphaFold models.
        """
        strict = validate_clashes(
            fixture_structure("dnmt3a.pdb"), allowed_overlap=0.40, hbond_allowed_overlap=0.40
        )
        assert 10 <= len(strict.violations) <= 40

    def test_fixtures_contain_the_disulfides_the_exemption_is_for(self) -> None:
        for name in ("dnmt3a.pdb", "arf19.pdb", "p300.pdb"):
            structure = fixture_structure(name)
            bonds = covalent_bond_pairs(structure)
            sulfur_bridges = [
                (a, b)
                for a, b in bonds
                if structure.atom_name[a] == "SG" and structure.atom_name[b] == "SG"
            ]
            assert len(sulfur_bridges) == 1, f"{name} has one disulfide"
            distance = float(
                np.linalg.norm(
                    structure.xyz[sulfur_bridges[0][0]] - structure.xyz[sulfur_bridges[0][1]]
                )
            )
            assert 2.0 <= distance <= 2.1


class TestPerformance:
    def test_scales_to_a_sixty_thousand_atom_assembly(self) -> None:
        """The check scales to a 61,511-atom assembly.

        6kn7 has 61,511 atoms. Measured on this machine: 0.178 s median over 5 runs,
        of which 0.067 s is building the covalent bond graph. The generous bound here is
        for slower CI hardware; anything that regresses to nested loops takes minutes.
        """
        structure = fixture_structure("6kn7.pdb")
        start = time.perf_counter()
        report = validate_clashes(structure)
        elapsed = time.perf_counter() - start
        assert structure.n_atoms == 61511
        assert elapsed < 10.0, f"took {elapsed:.2f} s"
        assert report.n_pairs_checked + report.n_pairs_excluded > 100_000


# ---------------------------------------------------------------------------
# Against freshly rebuilt output
# ---------------------------------------------------------------------------


class TestRebuiltOutput:
    """Validation of what ``dodo.rebuild()`` actually produces today.

    Not asserted clean, because it is not: measured on dnmt3a with ``seed=7`` the output
    contains 13 clashes, all of them a rebuilt CA driven into the side chain of the folded
    residue that anchors the region (A:ALA274 CA is 0.121 A from A:GLU283 CD, and GLU283
    is the IDR's own C-terminal anchor). That is a real DODO defect and this module's job
    is to surface it, so these tests assert the *shape* of the report rather than a clean
    bill of health.
    """

    @staticmethod
    def rebuilt(name: str, **kwargs: object) -> Structure:
        import dodo

        # These pin the CA-only rebuild's clash regime; opt out of the now-default backbone unless
        # a test asks for it.
        kwargs.setdefault("backbone", False)
        report = dodo.rebuild(DATA / name, seed=7, **kwargs)
        model: Structure = report.models[0]
        return model

    @pytest.mark.slow
    def test_rebuilt_output_is_a_mix_of_both_regimes(self) -> None:
        model = self.rebuilt("dnmt3a.pdb")
        report = validate_clashes(model)
        assert 0 < report.n_ca_only_residues < report.n_residues, (
            "rebuild() must produce CA-only regions and all-atom folded domains in one "
            "structure; if it does not, this module's two-regime handling is untested"
        )
        assert report.n_pairs_excluded > report.n_pairs_checked

    @pytest.mark.slow
    def test_findings_on_rebuilt_output_are_few_and_local_to_region_boundaries(self) -> None:
        model = self.rebuilt("dnmt3a.pdb")
        report = validate_clashes(model)
        # Measured: 13. A regression that makes every rebuilt residue clash would blow
        # past this bound immediately, and so would a broken exclusion.
        assert len(report.violations) < 0.05 * model.n_residues, report.describe(10)
        for violation in report.violations:
            assert violation.label_a in violation.message
            assert violation.separation < violation.limit

    @pytest.mark.slow
    def test_no_clash_is_reported_inside_an_untouched_folded_domain(self) -> None:
        """Nothing inside an untouched folded domain is ever reported.

        Folded domains move as rigid bodies, so their internal geometry is exactly the
        input's. dnmt3a's input is clean, therefore every finding on its rebuilt output
        must involve at least one rebuilt residue. A finding between two folded residues
        would mean the rigid-body move was not rigid.
        """
        model = self.rebuilt("dnmt3a.pdb")
        ca_only_residues = ca_only_residue_mask(model)
        for violation in validate_clashes(model).violations:
            assert violation.residue_b is not None
            touched = ca_only_residues[violation.residue_a] or ca_only_residues[violation.residue_b]
            assert touched, f"two folded residues clash after a rigid-body move: {violation}"

    @pytest.mark.slow
    @pytest.mark.parametrize("mode", ["compact", "predicted", "expanded"])
    def test_every_mode_produces_a_usable_report(self, mode: str) -> None:
        model = self.rebuilt("dnmt3a.pdb", mode=mode)
        report = validate_clashes(model)
        assert report.n_pairs_checked > 0
        assert not report.of_kind("non_finite"), "a rebuild must never emit NaN coordinates"


# ---------------------------------------------------------------------------
# Regressions from the December 2026 review
# ---------------------------------------------------------------------------


def _neighbour_table_by_loop(bonds: np.ndarray, n_atoms: int) -> tuple[np.ndarray, np.ndarray]:
    """Build the adjacency table one bond at a time: the definition the fast one must match."""
    degree = np.zeros(n_atoms, dtype=np.int64)
    for atom_a, atom_b in bonds.tolist():
        degree[atom_a] += 1
        degree[atom_b] += 1
    table = np.full((n_atoms, max(int(degree.max()) if n_atoms else 0, 1)), -1, dtype=np.int64)
    cursor = np.zeros(n_atoms, dtype=np.int64)
    for atom_a, atom_b in bonds.tolist():
        table[atom_a, cursor[atom_a]] = atom_b
        cursor[atom_a] += 1
        table[atom_b, cursor[atom_b]] = atom_a
        cursor[atom_b] += 1
    return table, degree


def _inter_residue_bonds_by_loop(structure: Structure) -> set[tuple[int, int]]:
    """Peptide and disulfide bonds found residue by residue, with no vectorisation."""
    from dodo.validate.reference import BOND_CUTOFF

    bonds: set[tuple[int, int]] = set()
    names = structure.atom_name.tolist()
    offsets = structure.residue_atom_offsets.tolist()

    def first(residue: int, name: str) -> int | None:
        for atom in range(offsets[residue], offsets[residue + 1]):
            if names[atom] == name:
                return atom
        return None

    for residue in range(structure.n_residues - 1):
        if structure.chain_index[residue] != structure.chain_index[residue + 1]:
            continue
        carbon, nitrogen = first(residue, "C"), first(residue + 1, "N")
        if carbon is None or nitrogen is None:
            continue
        if np.linalg.norm(structure.xyz[carbon] - structure.xyz[nitrogen]) <= BOND_CUTOFF:
            bonds.add((min(carbon, nitrogen), max(carbon, nitrogen)))
    sulfurs = [atom for atom, name in enumerate(names) if name == "SG"]
    for i, atom_a in enumerate(sulfurs):
        for atom_b in sulfurs[i + 1 :]:
            if (
                np.linalg.norm(structure.xyz[atom_a] - structure.xyz[atom_b])
                <= DISULFIDE_MAX_DISTANCE
            ):
                bonds.add((atom_a, atom_b))
    return bonds


def _intra_residue_bonds_by_loop(structure: Structure) -> set[tuple[int, int]]:
    """Return the intra-residue bonds worked out one residue at a time: the definition.

    This is the loop ``_intra_residue_bonds`` used to be, kept verbatim as the thing the
    table-driven version has to agree with.
    """
    from dodo.validate.clashes import HEAVY_BOND_CUTOFF, LARGE_ATOM_BOND_CUTOFF

    bonds: set[tuple[int, int]] = set()
    names = structure.atom_name
    offsets = structure.residue_atom_offsets
    elements = structure.element
    for residue in range(structure.n_residues):
        start = int(offsets[residue])
        stop = int(offsets[residue + 1])
        if stop - start < 2:
            continue
        table = RESIDUE_BONDS.get(str(structure.residue_name[residue]))
        local: dict[str, int] = {}
        for atom in range(start, stop):
            local.setdefault(str(names[atom]), atom)
        bonded = np.zeros(stop - start, dtype=bool)
        if table is not None:
            for atom_a, atom_b in table:
                index_a = local.get(atom_a)
                index_b = local.get(atom_b)
                if index_a is not None and index_b is not None:
                    bonds.add((min(index_a, index_b), max(index_a, index_b)))
                    bonded[index_a - start] = True
                    bonded[index_b - start] = True
        unbonded = np.flatnonzero(~bonded) + start
        if unbonded.size:
            coords = structure.xyz[start:stop]
            distances = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=-1)
            large = np.array(
                [str(e).upper() in {"S", "SE", "P"} for e in elements[start:stop]], dtype=bool
            )
            cutoff = np.where(
                large[:, None] | large[None, :], LARGE_ATOM_BOND_CUTOFF, HEAVY_BOND_CUTOFF
            )
            candidate = (distances < cutoff) & (distances > 0.0)
            for orphan in unbonded:
                for other in np.flatnonzero(candidate[orphan - start]) + start:
                    bonds.add((int(min(orphan, other)), int(max(orphan, other))))
    return bonds


class TestBondGraphHelpersMatchTheirDefinitions:
    """Two per-item Python loops were replaced by array operations; the results must not move."""

    @pytest.mark.parametrize("name", ["dnmt3a.pdb", "testing_translation.pdb", "6kn7.pdb"])
    def test_neighbour_table_is_identical_to_the_loop(self, name: str) -> None:
        from dodo.validate.clashes import _neighbour_table

        structure = fixture_structure(name)
        bonds = covalent_bond_pairs(structure)
        expected_table, expected_degree = _neighbour_table_by_loop(bonds, structure.n_atoms)

        table, degree = _neighbour_table(bonds, structure.n_atoms)

        assert table.dtype == expected_table.dtype == np.int64
        assert np.array_equal(table, expected_table)
        assert np.array_equal(degree, expected_degree)

    @pytest.mark.parametrize(
        "name",
        ["dnmt3a.pdb", "arf19.pdb", "p300.pdb", "6kn7.pdb", "testing_translation.pdb", "test.pdb"],
    )
    def test_intra_residue_bonds_are_identical_to_the_loop(self, name: str) -> None:
        from dodo.validate.clashes import _intra_residue_bonds

        structure = fixture_structure(name)
        found_ = _intra_residue_bonds(structure)
        assert found_.dtype == np.int64 and found_.ndim == 2 and found_.shape[1] == 2
        assert (found_[:, 0] < found_[:, 1]).all()
        assert {(int(a), int(b)) for a, b in found_} == _intra_residue_bonds_by_loop(structure)

    def test_intra_residue_bonds_agree_on_the_awkward_residues(self) -> None:
        """The cases the fixtures do not have, each of which takes a different path.

        A repeated atom name (two conformers kept), a residue type with no table, a
        selenomethionine deposited as MET, a residue missing atoms its table bonds, a
        one-atom residue, and atom names the tables have never heard of.
        """
        from dodo.validate.clashes import _intra_residue_bonds

        twice = alanine([0.0, 0.0, 0.0])
        structure = build(
            [
                ("ALA", twice, "A", 1),
                (
                    "XYZ",
                    {"C1": [20.0, 0.0, 0.0], "C2": [21.5, 0.0, 0.0], "O1": [20.0, 1.2, 0.0]},
                    "A",
                    2,
                ),
                (
                    "MET",
                    {
                        "N": [41.46, 0.0, 0.0],
                        "CA": [40.0, 0.0, 0.0],
                        "C": [38.5, 0.0, 0.0],
                        "CB": [40.0, 1.53, 0.0],
                        "CG": [40.0, 3.05, 0.0],
                        "SE": [40.0, 5.0, 0.0],
                        "CE": [41.9, 5.3, 0.0],
                    },
                    "A",
                    3,
                ),
                ("LEU", {"CA": [60.0, 0.0, 0.0], "CD1": [61.2, 0.0, 0.0]}, "A", 4),
                ("ALA", ca_only([80.0, 0.0, 0.0]), "A", 5),
            ]
        )
        # A second CB in the first alanine, 0.4 A from the first: an alternate conformer.
        extra = Structure.from_atom_records(
            xyz=np.vstack([structure.xyz[:5], [[0.4, 1.5337, 0.0]], structure.xyz[5:]]),
            atom_name=[*structure.atom_name[:5], "CB", *structure.atom_name[5:]],
            element=[*structure.element[:5], "C", *structure.element[5:]],
            residue_name=[
                str(structure.residue_name[i]) for i in [0] * 6 + list(structure.residue_index[5:])
            ],
            residue_number=[
                int(structure.residue_number[i])
                for i in [0] * 6 + list(structure.residue_index[5:])
            ],
            chain_id=["A"] * (structure.n_atoms + 1),
        )
        for case in (structure, extra):
            found_ = _intra_residue_bonds(case)
            expected = _intra_residue_bonds_by_loop(case)
            assert {(int(a), int(b)) for a, b in found_} == expected
            assert expected, "the loop must find bonds here, or the comparison is empty"
        # The duplicate CB is bonded by distance to its real neighbours, not left out.
        assert any(5 in pair for pair in _intra_residue_bonds_by_loop(extra))

    @pytest.mark.parametrize("name", ["arf19.pdb", "6kn7.pdb", "testing_translation.pdb"])
    def test_covalent_bonds_are_sorted_and_unique_exactly_as_by_rows(self, name: str) -> None:
        """Deduplicating through one key per bond gives the rows ``np.unique(axis=0)`` gives."""
        from dodo.validate.clashes import _inter_residue_bonds, _intra_residue_bonds

        structure = fixture_structure(name)
        raw = np.concatenate([_intra_residue_bonds(structure), _inter_residue_bonds(structure)])
        by_rows = np.unique(raw, axis=0) if raw.size else np.zeros((0, 2), dtype=np.int64)
        bonds = covalent_bond_pairs(structure)
        assert bonds.dtype == np.int64
        assert np.array_equal(bonds, by_rows)

    def test_element_symbols_are_read_as_before(self) -> None:
        """Lower case, mixed case and unknown symbols get the limits their upper case gets."""
        base = isolated_pair("C", "O", 2.0)
        for spelling in (("c", "o"), ("C", "o"), ("c", "O")):
            other = Structure.from_atom_records(
                xyz=base.xyz.copy(),
                atom_name=list(base.atom_name),
                element=[spelling[0], *base.element[1:-1], spelling[1]],
                residue_name=[str(base.residue_name[i]) for i in base.residue_index],
                residue_number=[int(base.residue_number[i]) for i in base.residue_index],
                chain_id=["A"] * base.n_atoms,
            )
            report = validate_clashes(other)
            assert [(v.separation, v.limit) for v in report.violations] == [
                (v.separation, v.limit) for v in validate_clashes(base).violations
            ]
            assert "non-bonded C-O contact" in report.violations[0].message
        selenium = build(
            spaced(
                ("UNK", {"SE": [0.0, 0.0, 0.0]}, "A", 1), ("UNK", {"C": [2.9, 0.0, 0.0]}, "A", 3)
            )
        )
        report = validate_clashes(selenium)
        assert report.violations[0].limit == pytest.approx(VDW_RADII["SE"] + VDW_RADII["C"] - 0.60)

    def test_neighbour_table_keeps_bond_order_within_a_row(self) -> None:
        """Hand-checked: atom 1 is bonded to 0, then 3, then 2, in the order the bonds list them."""
        from dodo.validate.clashes import _neighbour_table

        bonds = np.array([[0, 1], [1, 3], [1, 2], [2, 3]], dtype=np.int64)
        table, degree = _neighbour_table(bonds, 5)
        assert degree.tolist() == [1, 3, 2, 2, 0]
        assert table.tolist() == [[1, -1, -1], [0, 3, 2], [1, 3, -1], [1, 2, -1], [-1, -1, -1]]

    @pytest.mark.parametrize("name", ["dnmt3a.pdb", "testing_translation.pdb", "6kn7.pdb"])
    def test_inter_residue_bonds_are_identical_to_the_loop(self, name: str) -> None:
        from dodo.validate.clashes import _inter_residue_bonds

        structure = fixture_structure(name)
        found = _inter_residue_bonds(structure)

        assert found.dtype == np.int64 and found.shape[1] == 2
        assert np.all(found[:, 0] < found[:, 1])
        assert {(int(a), int(b)) for a, b in found} == _inter_residue_bonds_by_loop(structure)

    def test_first_of_two_same_named_atoms_is_the_one_bonded(self) -> None:
        """A residue that kept two alternate conformers has two C atoms; the first is used."""
        from dodo.validate.clashes import _inter_residue_bonds

        structure = Structure.from_atom_records(
            xyz=np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [1.5, 0.4, 0.0], [2.8, 0.0, 0.0]]),
            atom_name=["CA", "C", "C", "N"],
            element=["C", "C", "C", "N"],
            residue_name=["ALA"] * 4,
            residue_number=[1, 1, 1, 2],
            chain_id=["A"] * 4,
        )
        assert _inter_residue_bonds(structure).tolist() == [[1, 3]]

    def test_no_bond_across_a_chain_boundary_or_a_gap(self) -> None:
        from dodo.validate.clashes import _inter_residue_bonds

        structure = Structure.from_atom_records(
            xyz=np.array([[0.0, 0.0, 0.0], [1.3, 0.0, 0.0], [10.0, 0.0, 0.0], [40.0, 0.0, 0.0]]),
            atom_name=["C", "N", "C", "N"],
            element=["C", "N", "C", "N"],
            residue_name=["ALA"] * 4,
            residue_number=[1, 1, 1, 2],
            chain_id=["A", "B", "B", "B"],
        )
        # A:1 C to B:1 N is 1.3 A apart but across chains; B:1 C to B:2 N is 30 A apart.
        assert _inter_residue_bonds(structure).shape == (0, 2)

    def test_a_structure_with_no_bonds_at_all(self) -> None:
        structure = build([("UNK", {"C": [0.0, 0.0, 0.0]}, "A", 1)])
        assert covalent_bond_pairs(structure).shape == (0, 2)


def _pile(n_coincident: int) -> Structure:
    """Single-atom residues, ``n_coincident`` of them on one point, 5 indices apart each.

    Spread out in residue index so no two are sequence neighbours: every pair in the pile is a
    checked pair, and so a finding.
    """
    n = n_coincident * 5
    xyz = np.zeros((n, 3))
    xyz[:, 0] = 100.0 + 10.0 * np.arange(n)
    xyz[::5] = [0.0, 0.0, 0.0]
    return Structure.from_atom_records(
        xyz=xyz,
        atom_name=["C"] * n,
        element=["C"] * n,
        residue_name=["UNK"] * n,
        residue_number=list(range(1, n + 1)),
        chain_id=["A"] * n,
    )


class TestDescribedFindingsAreBounded:
    """The count is exact; only the list of described findings is capped."""

    def test_below_the_cap_everything_is_listed(self) -> None:
        report = validate_clashes(_pile(30))
        assert report.n_violations == len(report.violations) == 30 * 29 // 2

    def test_above_the_cap_the_count_stays_exact(self) -> None:
        from dodo.validate.clashes import DEFAULT_MAX_VIOLATIONS

        k = 160
        assert k * (k - 1) // 2 > DEFAULT_MAX_VIOLATIONS

        report = validate_clashes(_pile(k))

        assert report.n_violations == k * (k - 1) // 2 == 12_720
        assert len(report.violations) == DEFAULT_MAX_VIOLATIONS
        assert not report.ok
        assert "12720 clashes" in report.summary()
        assert f"and {12_720 - 3} more clash(es)" in report.describe(3)

    def test_an_explicit_cap_keeps_the_deepest_overlaps(self) -> None:
        """Three pairs at 0.5, 1.0 and 2.0 A; a cap of two keeps the two closest."""
        structure = build(
            spaced(
                ("UNK", {"C": [0.0, 0.0, 0.0]}, "A", 1),
                ("UNK", {"C": [0.5, 0.0, 0.0]}, "A", 2),
                ("UNK", {"C": [50.0, 0.0, 0.0]}, "A", 3),
                ("UNK", {"C": [51.0, 0.0, 0.0]}, "A", 4),
                ("UNK", {"C": [90.0, 0.0, 0.0]}, "A", 5),
                ("UNK", {"C": [92.0, 0.0, 0.0]}, "A", 6),
            )
        )
        everything = validate_clashes(structure)
        capped = validate_clashes(structure, max_violations=2)

        assert sorted(v.separation for v in everything.violations) == pytest.approx([0.5, 1.0, 2.0])
        assert capped.n_violations == 3
        assert sorted(v.separation for v in capped.violations) == pytest.approx([0.5, 1.0])

    def test_no_limit_lists_everything(self) -> None:
        report = validate_clashes(_pile(160), max_violations=None)
        assert len(report.violations) == report.n_violations == 12_720

    def test_a_cap_of_zero_still_fails_the_structure(self) -> None:
        report = validate_clashes(_pile(10), max_violations=0)
        assert report.violations == ()
        assert report.n_violations == 45
        assert not report.ok
        assert "45 clashes" in repr(report)

    def test_a_negative_cap_is_rejected(self) -> None:
        from dodo.exceptions import InvalidParameterError

        with pytest.raises(InvalidParameterError, match="max_violations"):
            validate_clashes(_pile(4), max_violations=-1)

    def test_a_report_built_without_a_count_counts_its_list(self) -> None:
        from dataclasses import replace

        report = validate_clashes(_pile(6))
        rebuilt = replace(report, n_violations=-1)
        assert rebuilt.n_violations == len(report.violations) == 15


class TestClashDescribeLimit:
    def test_the_remainder_is_what_was_not_listed(self) -> None:
        report = validate_clashes(_pile(5))
        total = report.n_violations
        assert total == 10
        for shown in (0, 1, 9, 10, 11):
            described = report.describe(max_violations=shown)
            listed = sum(1 for line in described.splitlines() if line.startswith("  - A:"))
            assert listed == min(shown, total)
            assert (f"and {total - listed} more clash(es)" in described) == (listed < total)

    def test_none_lists_everything_and_negative_is_rejected(self) -> None:
        from dodo.exceptions import InvalidParameterError

        report = validate_clashes(_pile(5))
        assert "more clash(es)" not in report.describe(max_violations=None)
        with pytest.raises(InvalidParameterError, match="max_violations"):
            report.describe(max_violations=-1)


# ---------------------------------------------------------------------------
# The bond graph, not sequence position, decides what is a neighbour
# ---------------------------------------------------------------------------

#: A:ILE317 and A:SER318 of arf19: an ordinary trans peptide in a folded domain, with a side
#: chain on both sides. Measured there: C-N 1.333, CA-N 2.445, O-N 2.241, C-CA 2.479 A -- all
#: four inside their van der Waals limits, which is why the exclusion has to exist -- and
#: O-C 4.285, O-CB 3.210 A, which are not.
JUNCTION = 316


def dipeptide(**kwargs: object) -> list[ResidueSpec]:
    """Return the two residues either side of :data:`JUNCTION`, untouched."""
    specs = residues_from(fixture_structure("arf19.pdb"), JUNCTION, 2, **kwargs)  # type: ignore[arg-type]
    assert [spec[0] for spec in specs] == ["ILE", "SER"], "the junction this file documents"
    return specs


def moved(
    specs: list[ResidueSpec], residue: int, atom: str, position: Sequence[float]
) -> list[ResidueSpec]:
    """Copy ``specs`` with one atom of one residue put somewhere else."""
    out = [(name, dict(atoms), chain, number) for name, atoms, chain, number in specs]
    out[residue][1][atom] = [float(x) for x in position]
    return out


def towards(origin: Sequence[float], target: Sequence[float], distance: float) -> list[float]:
    """Return the point ``distance`` from ``target`` on the line back towards ``origin``."""
    start = np.asarray(origin, dtype=float)
    end = np.asarray(target, dtype=float)
    point: list[float] = (end + distance * (start - end) / np.linalg.norm(start - end)).tolist()
    return point


def found(report: object) -> set[tuple[str, str, str, str]]:
    """Return the findings of a report as (label, atom, label, atom)."""
    return {
        (v.label_a, v.atom_name_a, v.label_b, v.atom_name_b)
        for v in report.violations  # type: ignore[attr-defined]
    }


class TestAdjacentResiduesAreJudgedByTheBondGraph:
    """Pairs across a peptide bond: exempt within three bonds, checked beyond.

    Every test here that asserts a finding fails on the code before this change, which
    exempted every atom pair between residues ``i`` and ``i + 1`` and so reported nothing.
    """

    def test_a_real_peptide_is_clean(self) -> None:
        """The control: four cross-peptide pairs are inside their limits, and none is a finding."""
        structure = build(dipeptide())
        first, second = dipeptide()
        close = {
            (a, b): float(np.linalg.norm(np.subtract(first[1][a], second[1][b])))
            for a, b in (("C", "N"), ("CA", "N"), ("O", "N"), ("C", "CA"))
        }
        assert close[("C", "N")] < contact_limit("C", "N")
        assert close[("CA", "N")] < contact_limit("C", "N")
        assert close[("C", "CA")] < contact_limit("C", "C")
        assert close[("O", "N")] > contact_limit("O", "N"), "polar, and clear of its own limit"
        assert validate_clashes(structure).violations == ()

    def test_a_carbonyl_oxygen_pressed_into_the_next_carbonyl_carbon_is_flagged(self) -> None:
        """O(i) to C(i+1) is four bonds -- O, C, N, CA, C -- and 2.2 A is a collision.

        This is the contact the positional exemption hid most often: 9 of the 12 it hid on
        the 6kn7 assembly are this pair.
        """
        first, second = dipeptide()
        specs = moved(dipeptide(), 0, "O", towards(first[1]["O"], second[1]["C"], 2.2))
        report = validate_clashes(build(specs))

        hits = [v for v in report.violations if (v.atom_name_a, v.atom_name_b) == ("O", "C")]
        assert len(hits) == 1, report.describe()
        assert (hits[0].label_a, hits[0].label_b) == ("A:ILE317", "A:SER318")
        assert hits[0].separation == pytest.approx(2.2)
        assert hits[0].limit == pytest.approx(contact_limit("O", "C"))

    def test_a_carbonyl_oxygen_inside_the_next_beta_carbon_is_flagged(self) -> None:
        """O(i) to CB(i+1) is four bonds as well, and 1.5 A is deep inside it."""
        first, second = dipeptide()
        specs = moved(dipeptide(), 0, "O", towards(first[1]["O"], second[1]["CB"], 1.5))
        report = validate_clashes(build(specs))

        hits = [v for v in report.violations if (v.atom_name_a, v.atom_name_b) == ("O", "CB")]
        assert len(hits) == 1, report.describe()
        assert hits[0].separation == pytest.approx(1.5)
        assert hits[0].kind == "atom_contact"

    @pytest.mark.parametrize(
        "pair", [("ALA", "ALA"), ("LEU", "PRO"), ("GLY", "GLY"), ("PHE", "THR")]
    )
    def test_exactly_the_pairs_beyond_three_bonds_are_flagged(self, pair: tuple[str, str]) -> None:
        """Crush two bonded residues into one small blob and compare against the definition.

        Every atom pair is then far inside its limit, so what the validator reports is purely
        a statement about which pairs it exempts. The expected answer is worked out here from
        the bond graph -- a breadth-first search over the bonds -- and not from a list of
        atom names, so nothing about which pairs straddle a peptide bond is assumed: the
        C-N bond, the 1-3 pairs either side of it, the 1-4 pairs, and for a proline the extra
        ones through the ring's CD all come out of the search.

        The coordinates are drawn rather than written out, unlike the rest of this file,
        because there are up to 153 pairs and the point is that none is special. They are
        drawn from a fixed seed, and the peptide bond is then set by hand.
        """
        rng = np.random.default_rng(20261222)
        residues: list[ResidueSpec] = []
        for number, name in enumerate(pair, start=1):
            atoms = sorted({atom for bond in RESIDUE_BONDS[name] for atom in bond} - {"OXT"})
            residues.append(
                (name, {atom: rng.uniform(0.0, 1.5, 3).tolist() for atom in atoms}, "A", number)
            )
        carbon = np.asarray(residues[0][1]["C"])
        residues[1][1]["N"] = (carbon + np.array([1.33, 0.0, 0.0])).tolist()  # type: ignore[index]
        structure = build(residues)

        bonds = covalent_bond_pairs(structure)
        within = pairs_within_three_bonds(structure, bonds)
        crossing = {
            pair_: n
            for pair_, n in within.items()
            if structure.residue_index[pair_[0]] != structure.residue_index[pair_[1]]
        }
        assert sorted(set(crossing.values())) == [1, 2, 3], "1-2, 1-3 and 1-4 all straddle it"

        elements = [str(e) for e in structure.element]
        expected = set()
        for a in range(structure.n_atoms):
            for b in range(a + 1, structure.n_atoms):
                separation = float(np.linalg.norm(structure.xyz[a] - structure.xyz[b]))
                if separation < contact_limit(elements[a], elements[b]) and (a, b) not in within:
                    expected.add((a, b))
        report = validate_clashes(structure, max_violations=None)
        reported = {(v.atom_a, v.atom_b) for v in report.violations}

        assert reported == expected
        between = {
            p for p in expected if structure.residue_index[p[0]] != structure.residue_index[p[1]]
        }
        assert between, (
            "there must be cross-residue pairs beyond three bonds, or this shows nothing"
        )
        assert not reported & set(crossing), "nothing within three bonds across the peptide"

    def test_the_old_reading_can_still_be_asked_for(self) -> None:
        """``atom_exclude_within=1`` is the exemption that used to be the default."""
        first, second = dipeptide()
        specs = moved(dipeptide(), 0, "O", towards(first[1]["O"], second[1]["C"], 2.2))
        structure = build(specs)

        assert not validate_clashes(structure).ok
        assert validate_clashes(structure, atom_exclude_within=1).ok

    def test_the_default_is_the_bond_graph_alone(self) -> None:
        import inspect

        parameters = inspect.signature(validate_clashes).parameters
        assert parameters["atom_exclude_within"].default == 0
        assert parameters["ca_exclude_within"].default == CLASH_EXCLUDE_WITHIN_RESIDUES


class TestANumberingGapIsNotAdjacency:
    """Two residues next to each other in the arrays are not thereby neighbours.

    Index adjacency is what the exemptions used to test, and it holds across a stretch of
    unmodelled residues exactly as it holds across a peptide bond.
    """

    @staticmethod
    def interpenetrating(chains: Sequence[str], numbers: Sequence[int]) -> Structure:
        """Two complete alanines, the second dropped 0.9 A off the first in every direction."""
        return build(
            [
                ("ALA", alanine([0.0, 0.0, 0.0]), chains[0], numbers[0]),
                ("ALA", alanine([0.9, 0.9, 0.9]), chains[1], numbers[1]),
            ]
        )

    def test_the_geometry_is_what_the_test_says(self) -> None:
        structure = self.interpenetrating("AB", (100, 150))
        first = structure.xyz[structure.residue_index == 0]
        second = structure.xyz[structure.residue_index == 1]
        distances = np.linalg.norm(first[:, None, :] - second[None, :, :], axis=-1)
        assert distances.min() > 1.0, "interpenetrating, not coincident"
        assert np.count_nonzero(distances < 2.0) >= 5
        carbon = structure.xyz[(structure.residue_index == 0) & (structure.atom_name == "C")][0]
        nitrogen = structure.xyz[(structure.residue_index == 1) & (structure.atom_name == "N")][0]
        assert np.linalg.norm(carbon - nitrogen) > 1.90, "and not accidentally a peptide bond"

    def test_residues_100_and_150_of_one_chain_clash_like_two_chains_do(self) -> None:
        """The acceptance case. It validated as clean in one chain and INVALID in two."""
        one_chain = validate_clashes(self.interpenetrating("AA", (100, 150)))
        two_chains = validate_clashes(self.interpenetrating("AB", (100, 150)))

        assert two_chains.n_violations >= 5
        assert [(v.atom_a, v.atom_b, v.separation) for v in one_chain.violations] == [
            (v.atom_a, v.atom_b, v.separation) for v in two_chains.violations
        ]

    def test_asking_for_the_positional_exemption_does_not_bridge_the_gap(self) -> None:
        """``atom_exclude_within`` counts joined residues, so the gap stops it too."""
        structure = self.interpenetrating("AA", (100, 150))
        asked = validate_clashes(structure, atom_exclude_within=1)
        assert asked.n_violations >= 5
        assert asked.n_violations == validate_clashes(structure).n_violations

    def test_two_lone_alpha_carbons_either_side_of_a_gap_are_checked(self) -> None:
        """The CA rule's exemption is the one that still goes by position, and it must not.

        2.5 A between two alpha carbons is a collision unless they are neighbours, and
        residues 10 and 30 are not.
        """
        structure = build(
            [("ALA", ca_only([0.0, 0.0, 0.0]), "A", 10), ("ALA", ca_only([2.5, 0.0, 0.0]), "A", 30)]
        )
        report = validate_clashes(structure)
        assert [v.kind for v in report.violations] == ["ca_contact"]
        assert report.violations[0].separation == pytest.approx(2.5)

    def test_the_same_two_numbered_consecutively_are_neighbours(self) -> None:
        """The control for the test above: only the numbering differs."""
        structure = build(
            [("ALA", ca_only([0.0, 0.0, 0.0]), "A", 10), ("ALA", ca_only([2.5, 0.0, 0.0]), "A", 11)]
        )
        assert validate_clashes(structure).ok

    def test_the_pre_rewrite_fixture_has_exactly_this_defect(self) -> None:
        """Real data: v1 grafted a region onto the wrong anchor, 0.000 A from it.

        A:GLU392 and A:TYR432 of ``testing_translation.pdb`` are adjacent in the file, forty
        residues apart in numbering, and on the same point. The positional exemption excused
        them as neighbours; it is the one finding this change adds to that fixture
        (1,301 to 1,302).
        """
        report = validate_clashes(fixture_structure("testing_translation.pdb"))
        hits = [v for v in report.violations if (v.label_a, v.label_b) == ("A:GLU392", "A:TYR432")]
        assert [(v.atom_name_a, v.atom_name_b, v.kind) for v in hits] == [
            ("CA", "CA", "ca_contact")
        ]
        assert hits[0].separation == pytest.approx(0.0, abs=1e-9)


class TestWhichResiduesAreJoined:
    """``_bonded_junctions``: the positional exemption's idea of "next to"."""

    @staticmethod
    def trace(
        positions: Sequence[Sequence[float]], numbers: Sequence[int], chains: str | None = None
    ) -> Structure:
        chains = chains or "A" * len(numbers)
        return build(
            [
                ("ALA", ca_only(position), chain, number)
                for position, number, chain in zip(positions, numbers, chains, strict=True)
            ]
        )

    def test_consecutive_numbers_are_joined_whatever_the_distance(self) -> None:
        from dodo.validate.clashes import _bonded_junctions

        structure = self.trace([[0, 0, 0], [3.81, 0, 0], [50, 0, 0]], (1, 2, 3))
        assert _bonded_junctions(structure).tolist() == [True, True]

    def test_a_chain_end_is_never_joined(self) -> None:
        from dodo.validate.clashes import _bonded_junctions

        structure = self.trace([[0, 0, 0], [3.81, 0, 0]], (1, 2), "AB")
        assert _bonded_junctions(structure).tolist() == [False]

    @pytest.mark.parametrize(
        ("separation", "joined"),
        [
            (3.81, True),  # a trans virtual bond
            (3.62, True),  # 3.81 less the bond validator's 0.20 tolerance, just inside
            (3.60, False),
            (4.02, True),  # 3.8317 plus 0.20, just inside
            (4.04, False),
            (3.10, False),  # a cis bond or a collision: indistinguishable, so not assumed
            (2.50, False),
            (40.0, False),
        ],
    )
    def test_across_a_numbering_gap_only_a_trans_virtual_bond_joins(
        self, separation: float, joined: bool
    ) -> None:
        from dodo.validate.clashes import _bonded_junctions

        structure = self.trace([[0, 0, 0], [separation, 0, 0]], (10, 30))
        assert _bonded_junctions(structure).tolist() == [joined]

    def test_the_window_is_the_bond_validators_own(self) -> None:
        from dodo.constants import CA_CA_BOND_LENGTH
        from dodo.validate.bonds import DEFAULT_CA_CA_TOLERANCE
        from dodo.validate.clashes import _bonded_junctions
        from dodo.validate.reference import CA_CA_TRANS_LENGTH

        low = CA_CA_BOND_LENGTH - DEFAULT_CA_CA_TOLERANCE
        high = CA_CA_TRANS_LENGTH + DEFAULT_CA_CA_TOLERANCE
        assert low > CA_CLASH_DISTANCE, "so a pair that close can never vouch for itself"
        for separation, joined in (
            (low, True),
            (low - 1e-6, False),
            (high, True),
            (high + 1e-6, False),
        ):
            structure = self.trace([[0, 0, 0], [separation, 0, 0]], (10, 30))
            assert _bonded_junctions(structure).tolist() == [joined], separation

    def test_an_insertion_code_is_a_consecutive_number(self) -> None:
        from dodo.validate.clashes import _bonded_junctions

        structure = Structure.from_atom_records(
            xyz=np.array([[0.0, 0, 0], [30.0, 0, 0]]),
            atom_name=["CA", "CA"],
            element=["C", "C"],
            residue_name=["ALA", "ALA"],
            residue_number=[10, 10],
            insertion_code=["", "A"],
            chain_id=["A", "A"],
        )
        assert _bonded_junctions(structure).tolist() == [True]

    def test_numbering_that_skips_without_a_break_keeps_the_exemption(self) -> None:
        """Antibody and protease numbering skip numbers along an unbroken chain.

        Residues 10, 30 and 31 with every alpha carbon one virtual bond from the next: the
        first and the last are two joined residues apart, and 3.0 A between them is a tight
        turn, not a collision.
        """
        bend = [3.0 - 3.81 * 0.3937, 3.81 * 0.9192, 0.0]  # 3.81 A from both ends
        structure = self.trace([[0, 0, 0], bend, [3.0, 0, 0]], (10, 30, 31))
        assert np.linalg.norm(np.subtract(bend, [0, 0, 0])) == pytest.approx(3.81, abs=1e-3)
        assert np.linalg.norm(np.subtract(bend, [3.0, 0, 0])) == pytest.approx(3.81, abs=1e-3)
        assert validate_clashes(structure).ok

    def test_a_real_break_between_them_removes_it(self) -> None:
        """The same two alpha carbons 3.0 A apart, with the residue between them elsewhere.

        Residue 10 is then not joined to residue 30, so 10 and 31 are not two residues apart
        along anything, and the pair is a collision. Under the index rule it was excused.
        """
        structure = self.trace([[0, 0, 0], [50.0, 0, 0], [3.0, 0, 0]], (10, 30, 31))
        report = validate_clashes(structure)
        assert [(v.residue_a, v.residue_b) for v in report.violations] == [(0, 2)]

    def test_a_lone_alpha_carbon_beside_a_folded_residue_across_a_real_gap_is_checked(self) -> None:
        """The boundary exemption is for the residue a rebuilt region is joined to.

        ``test_rebuilt_to_folded_boundary_is_not_a_false_positive`` excuses 2.43 A between a
        lone CA and the nitrogen of the folded residue numbered after it. Here the folded
        residue is numbered 90 instead of 42 and its alpha carbon is 4.5 A away, outside the
        virtual-bond window, so the two are not joined and the same 2.43 A is a collision.
        """
        folded = alanine([4.5, 0.0, 0.0])
        folded["N"] = [2.43, 0.0, 0.0]
        structure = build([("ALA", ca_only([0.0, 0.0, 0.0]), "A", 41), ("ALA", folded, "A", 90)])
        report = validate_clashes(structure)
        assert ("A:ALA41", "CA", "A:ALA90", "N") in found(report)

        folded = alanine([4.5, 0.0, 0.0])
        folded["N"] = [2.43, 0.0, 0.0]
        joined = build([("ALA", ca_only([0.0, 0.0, 0.0]), "A", 41), ("ALA", folded, "A", 42)])
        assert validate_clashes(joined).ok, "numbered consecutively, the same atoms are neighbours"


class TestAStrainedJunctionIsStillABond:
    """``_chain_bonds``: a seam that did not quite close does not turn its neighbours into clashes.

    Where a rebuilt region meets a folded domain the alpha carbons are one virtual bond apart
    whether or not the peptide bond between them closed, so the atoms either side of it are as
    close as they are across any peptide. Dropping the positional exemption must not start
    reporting them: the junction is the bond validator's finding, made once.
    """

    @staticmethod
    def strained(c_n: float, **kwargs: object) -> list[ResidueSpec]:
        """Return the real dipeptide with C(i) and O(i) pulled back until C-N is ``c_n``.

        Only those two atoms move, together, along the bond. Both alpha carbons and the whole
        of the second residue stay where they were, so CA(i)-N(i+1) is unchanged -- which is
        the point.
        """
        first, second = dipeptide(**kwargs)
        carbon = np.asarray(first[1]["C"])
        nitrogen = np.asarray(second[1]["N"])
        direction = (carbon - nitrogen) / np.linalg.norm(carbon - nitrogen)
        shift = (c_n - np.linalg.norm(carbon - nitrogen)) * direction
        specs = moved([first, second], 0, "C", carbon + shift)
        return moved(specs, 0, "O", np.asarray(first[1]["O"]) + shift)

    @pytest.mark.parametrize("c_n", [1.95, 2.3, 2.6])
    def test_the_pairs_across_a_strained_junction_are_not_collisions(self, c_n: float) -> None:
        """CA(i)-N(i+1) is 2.445 A before and after; it must not become a clash at 1.95.

        Passes on the code before this change too, which excused everything between
        neighbours. What it pins is the new rule: with only real bonds in the graph (C-N up
        to 1.90 A), this reports CA-N at 2.445 A and C-N itself as "non-bonded" contacts.
        """
        specs = self.strained(c_n)
        structure = build(specs)
        gap = np.linalg.norm(np.subtract(specs[0][1]["C"], specs[1][1]["N"]))
        unchanged = np.linalg.norm(np.subtract(specs[0][1]["CA"], specs[1][1]["N"]))
        assert gap == pytest.approx(c_n)
        assert unchanged == pytest.approx(2.445, abs=1e-3)
        assert unchanged < contact_limit("C", "N"), "it would be a finding if it were checked"

        assert validate_clashes(structure).violations == ()

    def test_the_strained_bond_is_not_called_a_covalent_bond(self) -> None:
        """``covalent_bond_pairs`` lists bonds that exist; the exclusion graph is wider."""
        from dodo.validate.clashes import _chain_bonds

        structure = build(self.strained(2.3))
        carbon = int(
            np.flatnonzero((structure.residue_index == 0) & (structure.atom_name == "C"))[0]
        )
        nitrogen = int(
            np.flatnonzero((structure.residue_index == 1) & (structure.atom_name == "N"))[0]
        )

        assert [carbon, nitrogen] not in covalent_bond_pairs(structure).tolist()
        assert [carbon, nitrogen] in _chain_bonds(structure).tolist()

    def test_a_contact_beyond_three_bonds_across_it_is_still_flagged(self) -> None:
        """The strained junction excuses what a bond excuses and nothing more."""
        specs = self.strained(2.3)
        specs = moved(specs, 0, "O", towards(specs[0][1]["O"], specs[1][1]["C"], 2.2))
        report = validate_clashes(build(specs))
        assert ("A:ILE317", "O", "A:SER318", "C") in found(report)

    def test_past_the_seam_bound_it_is_a_break_and_nothing_is_excused(self) -> None:
        """Beyond ``SEAM_MAX_LENGTH`` the bond validator calls it a break, and so does this.

        The two residues are pulled 5.2 A apart at the bond and then one beta carbon is put
        2.0 A from the other residue's nitrogen. Through a bond that would be a 1-4 pair --
        CB, CA, C, N -- and exempt; with no bond it is a collision.
        """
        from dodo.validate.bonds import SEAM_MAX_LENGTH
        from dodo.validate.clashes import _chain_bonds

        specs = self.strained(SEAM_MAX_LENGTH + 0.25)
        specs = moved(specs, 0, "CB", towards(specs[0][1]["CB"], specs[1][1]["N"], 2.0))
        structure = build(specs)

        assert _chain_bonds(structure).tolist() == covalent_bond_pairs(structure).tolist()
        assert ("A:ILE317", "CB", "A:SER318", "N") in found(validate_clashes(structure))

        inside = self.strained(SEAM_MAX_LENGTH - 0.25)
        inside = moved(inside, 0, "CB", towards(inside[0][1]["CB"], inside[1][1]["N"], 2.0))
        assert ("A:ILE317", "CB", "A:SER318", "N") not in found(validate_clashes(build(inside)))

    def test_a_numbering_gap_is_never_a_strained_junction(self) -> None:
        """Nothing expects a bond between residues 317 and 400, so 2.3 A there is a contact."""
        structure = build(self.strained(2.3, numbers=(317, 400)))
        assert ("A:ILE317", "C", "A:SER400", "N") in found(validate_clashes(structure))


class TestClashProvenance:
    """Whose geometry a clash is: the input's, DODO's, or not known."""

    @staticmethod
    def three_residues() -> Structure:
        """Residues 0 and 1 clash (2.0 A), and so do residues 1 and 2; all far apart in sequence."""
        return build(
            spaced(
                ("UNK", {"C": [0.0, 0.0, 0.0]}, "A", 1),
                ("UNK", {"C": [2.0, 0.0, 0.0]}, "A", 5),
                ("UNK", {"C": [4.0, 0.0, 0.0]}, "A", 9),
            )
        )

    @staticmethod
    def annotate(structure: Structure, domains: Sequence[tuple[int, int, str, bool]]) -> Structure:
        from dodo.structure import Domain, DomainKind, Span

        structure.chains[0].domains = [
            Domain(
                structure,
                Span(start, stop),
                DomainKind.IDR if kind == "idr" else DomainKind.FOLDED,
                rebuilt=rebuilt,
                placed=True,
            )
            for start, stop, kind, rebuilt in domains
        ]
        return structure

    def test_without_regions_nothing_is_attributed(self) -> None:
        report = validate_clashes(self.three_residues())
        assert report.n_violations == 2
        assert {v.provenance for v in report.violations} == {"unknown"}
        assert not report.provenance_known
        assert report.n_inherited == 0
        assert "inherited" not in report.summary()

    def test_a_clash_inside_one_folded_domain_is_the_inputs(self) -> None:
        """Residues 0-4 are one folded domain: it moved as a body, so the contact is inherited."""
        structure = self.annotate(
            self.three_residues(), [(0, 5, "folded", False), (5, 9, "idr", True)]
        )
        report = validate_clashes(structure)

        by_pair = {(v.residue_a, v.residue_b): v.provenance for v in report.violations}
        assert by_pair == {(0, 4): "input", (4, 8): "rebuilt"}
        assert report.provenance_known
        assert report.n_inherited == 1
        assert [v.residue_a for v in report.of_provenance("input")] == [0]
        assert "2 clashes (1 inherited from the input)" in report.summary()

    def test_a_clash_between_two_folded_domains_is_not_called_inherited(self) -> None:
        """Neither residue was rebuilt, and it still may be DODO's doing.

        Folded domains are repositioned relative to each other. Two of them in contact is
        exactly what a bad placement looks like, so it is not attributed to the input.
        """
        structure = self.annotate(
            self.three_residues(), [(0, 4, "folded", False), (4, 9, "folded", False)]
        )
        report = validate_clashes(structure)

        by_pair = {(v.residue_a, v.residue_b): v.provenance for v in report.violations}
        assert by_pair == {(0, 4): "unknown", (4, 8): "input"}
        assert report.n_inherited == 1

    def test_a_region_whose_build_failed_is_input_geometry(self) -> None:
        """An IDR that was not regenerated kept its input coordinates."""
        structure = self.annotate(self.three_residues(), [(0, 9, "idr", False)])
        report = validate_clashes(structure)
        assert {v.provenance for v in report.violations} == {"input"}
        assert report.n_inherited == 2

    def test_the_inherited_count_is_exact_when_the_list_is_capped(self) -> None:
        structure = self.annotate(self.three_residues(), [(0, 9, "folded", False)])
        report = validate_clashes(structure, max_violations=1)
        assert len(report.violations) == 1
        assert report.n_violations == 2
        assert report.n_inherited == 2

    def test_a_finding_says_which_chains_it_is_between(self) -> None:
        within = validate_clashes(isolated_pair("C", "C", 2.0)).violations[0]
        across = validate_clashes(isolated_pair("C", "C", 2.0, chain_b="B")).violations[0]
        assert (within.chain_a, within.chain_b) == (0, 0)
        assert (across.chain_a, across.chain_b) == (0, 1)

    def test_a_non_finite_atom_is_attributed_too(self) -> None:
        structure = self.annotate(self.three_residues(), [(0, 9, "folded", False)])
        structure.xyz[0] = np.nan
        report = validate_clashes(structure)
        broken = report.of_kind("non_finite")
        assert len(broken) == 1
        assert broken[0].provenance == "input"
        assert (broken[0].chain_a, broken[0].chain_b) == (0, None)
        assert report.n_inherited == 2, "the NaN atom and the one measurable clash"

    def test_a_report_built_without_the_count_counts_its_list(self) -> None:
        from dataclasses import replace

        structure = self.annotate(self.three_residues(), [(0, 9, "folded", False)])
        report = validate_clashes(structure)
        rebuilt = replace(report, n_inherited=-1)
        assert rebuilt.n_inherited == 2
