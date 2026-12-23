"""Tests for step 3: moving folded domains so linkers can reach their predicted dimensions.

There was no test module for this before rigid units were added, which is how the two covalent
defects in :mod:`test_assembly` survived. The assertions here are mostly *differential* -- what
the structure looked like going in against what it looks like coming out -- because that is the
only form in which the invariant can be stated: a unit's internal geometry is unchanged, and
everything else is allowed to move.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from scipy.spatial import cKDTree

from dodo.constants import CA_CLASH_DISTANCE
from dodo.construct import place
from dodo.construct.assembly import find_rigid_units
from dodo.construct.place import (
    PlacementReport,
    reposition_folded_domains,
    verify_rigid,
)
from dodo.engines.walk import min_reach
from dodo.exceptions import BuildError, GeometryError
from dodo.io import read_structure
from dodo.regions.identify import assign_regions, assign_regions_from_spec
from dodo.structure import DomainKind

FIXTURES = Path(__file__).resolve().parents[1] / "data" / "structures"
COMPLEX_FIXTURES = Path(__file__).resolve().parents[1] / "data" / "complexes_full_sequences_modeled"


def _assigned(name: str):
    structure = read_structure(FIXTURES / name)
    assign_regions(structure)
    return structure


def _unit_contacts(structure, assembly, cutoff: float = 5.0):
    """Distances between atoms of one rigid unit that are in contact. The thing that must hold."""
    out = []
    for unit in assembly.units:
        if len(unit) < 2:
            continue
        coords = unit.xyz
        pairs = cKDTree(coords).query_pairs(cutoff, output_type="ndarray")
        if pairs.size:
            out.append(np.linalg.norm(coords[pairs[:, 0]] - coords[pairs[:, 1]], axis=1))
    return np.concatenate(out) if out else np.zeros(0)


class TestSingleChain:
    def test_the_first_folded_domain_holds_the_frame(self) -> None:
        structure = _assigned("dnmt3a.pdb")
        first = min(
            (d for d in structure.domains if d.kind is DomainKind.FOLDED),
            key=lambda d: d.span.start,
        )
        before = first.xyz.copy()
        reposition_folded_domains(structure, rng=np.random.default_rng(0))
        assert np.array_equal(first.xyz, before)

    def test_a_linker_lands_on_its_predicted_separation(self) -> None:
        structure = _assigned("dnmt3a.pdb")
        report = reposition_folded_domains(structure, rng=np.random.default_rng(0))
        moved = [p for p in report.placements if p.moved]
        assert moved
        for placement in moved:
            assert placement.target_separation is not None
            assert placement.achieved_separation == pytest.approx(
                placement.target_separation, abs=0.5
            ), str(placement)

    def test_every_domain_moves_rigidly(self) -> None:
        structure = _assigned("p300.pdb")
        before = {d.span.start: d.xyz.copy() for d in structure.domains}
        reposition_folded_domains(structure, rng=np.random.default_rng(1))
        for domain in structure.domains:
            verify_rigid(before[domain.span.start], domain.xyz)

    def test_the_same_seed_gives_the_same_answer(self) -> None:
        first, second = _assigned("dnmt3a.pdb"), _assigned("dnmt3a.pdb")
        reposition_folded_domains(first, rng=np.random.default_rng(7))
        reposition_folded_domains(second, rng=np.random.default_rng(7))
        assert np.array_equal(first.xyz, second.xyz)

    def test_unassigned_regions_are_refused(self) -> None:
        structure = read_structure(FIXTURES / "dnmt3a.pdb")
        with pytest.raises(BuildError, match="no assigned regions"):
            reposition_folded_domains(structure, rng=np.random.default_rng(0))


class TestComplexes:
    """The interface must survive, exactly, and the report must say so."""

    def test_a_locked_interface_is_preserved_to_machine_precision(self) -> None:
        structure = _assigned("dnmt3a_dimer.pdb")
        assembly = find_rigid_units(structure)
        before = _unit_contacts(structure, assembly)
        assert before.size > 1000, "the fixture has no interface to preserve"
        reposition_folded_domains(structure, rng=np.random.default_rng(0), assembly=assembly)
        after = _unit_contacts(structure, assembly)
        assert np.abs(after - before).max() < 1e-9

    @pytest.mark.parametrize("seed", [0, 1, 2])
    def test_the_interface_survives_at_every_seed(self, seed: int) -> None:
        structure = _assigned("dnmt3a_dimer.pdb")
        assembly = find_rigid_units(structure)
        before = _unit_contacts(structure, assembly)
        reposition_folded_domains(structure, rng=np.random.default_rng(seed), assembly=assembly)
        assert np.abs(_unit_contacts(structure, assembly) - before).max() < 1e-9

    def test_without_locking_the_interface_is_destroyed(self) -> None:
        """The control, and it has to measure the SAME atom pairs.

        Without it the test above could pass for the wrong reason -- an assertion that
        distances are preserved proves nothing unless something is capable of changing them.
        Measured here: the interface goes from 5,540 atom contacts within 5 A to none.
        """
        structure = _assigned("dnmt3a_dimer.pdb")
        chain_of = np.repeat(structure.chain_index, np.diff(structure.residue_atom_offsets))
        pairs = np.array(sorted(cKDTree(structure.xyz).query_pairs(5.0)), dtype=np.int64)
        across = pairs[chain_of[pairs[:, 0]] != chain_of[pairs[:, 1]]]
        assert across.shape[0] > 1000, "the fixture has no inter-chain interface"
        reposition_folded_domains(
            structure,
            rng=np.random.default_rng(0),
            assembly=find_rigid_units(structure, lock_interfaces=False),
        )
        after = np.linalg.norm(structure.xyz[across[:, 0]] - structure.xyz[across[:, 1]], axis=1)
        surviving = int((after <= 5.0).sum())
        assert surviving < 0.5 * across.shape[0], (
            f"{surviving} of {across.shape[0]} inter-chain contacts survived without locking, "
            f"so the locked test above is not proving anything"
        )

    def test_a_unit_reached_by_two_linkers_satisfies_both(self) -> None:
        """The multi-constraint path. Each chain's middle domain is held on both sides."""
        structure = _assigned("dnmt3a_dimer.pdb")
        report = reposition_folded_domains(structure, rng=np.random.default_rng(0))
        multi = [u for u in report.units if u.moved and u.n_constraints > 1]
        assert multi, "the fixture no longer exercises the multi-constraint placer"
        for unit in multi:
            assert unit.worst_residual is not None
            assert unit.worst_residual < 2.0, str(unit)

    def test_a_fully_locked_assembly_moves_nothing(self) -> None:
        structure = _assigned("6kn7.pdb")
        before = structure.xyz.copy()
        report = reposition_folded_domains(structure, rng=np.random.default_rng(0))
        assert np.array_equal(structure.xyz, before)
        assert not report.moved

    def test_other_chains_are_obstacles(self) -> None:
        """Every moved unit must clear every already-final atom of every chain.

        Step 3 used to reset its obstacle set per chain, so two chains could be placed straight
        through each other and nothing would notice.
        """
        structure = _assigned("dnmt3a_dimer.pdb")
        assembly = find_rigid_units(structure)
        reposition_folded_domains(structure, rng=np.random.default_rng(0), assembly=assembly)
        folded = np.zeros(structure.n_atoms, dtype=bool)
        owner = np.full(structure.n_atoms, -1)
        for unit in assembly.units:
            mask = unit.atom_mask
            folded |= mask
            owner[mask] = unit.index
        index = np.flatnonzero(folded)
        pairs = np.array(sorted(cKDTree(structure.xyz[index]).query_pairs(1.0)))
        if pairs.size:
            cross = owner[index[pairs[:, 0]]] != owner[index[pairs[:, 1]]]
            assert not cross.any(), "a unit was placed through another unit"

    def test_cycle_closing_cannot_introduce_inter_unit_clashes(self) -> None:
        """A cycle move is subject to the same clash contract as its initial placement."""
        structure = read_structure(COMPLEX_FIXTURES / "fold_yeast_med2_med3_med15_model_0.cif")
        assign_regions(structure)
        assembly = find_rigid_units(structure)
        report = reposition_folded_domains(
            structure,
            rng=np.random.default_rng(5),
            assembly=assembly,
        )

        for unit in assembly.units:
            obstacles = np.concatenate(
                [other.xyz for other in assembly.units if other.index != unit.index], axis=0
            )
            if obstacles.size:
                assert (
                    not cKDTree(obstacles)
                    .query_ball_point(unit.xyz, CA_CLASH_DISTANCE, return_length=True)
                    .any()
                )
        assert report.ok, report.summary()
        assert not [unit for unit in report.units if unit.clashing]


class TestReporting:
    def test_a_dictated_linker_says_so(self) -> None:
        """A linker inside one rigid unit has a span DODO did not choose; that has to be said."""
        structure = _assigned("dnmt3a_dimer.pdb")
        report = reposition_folded_domains(
            structure,
            rng=np.random.default_rng(0),
            assembly=find_rigid_units(structure, lock_chains=True),
        )
        dictated = [linker for linker in report.linkers if linker.dictated]
        assert dictated
        assert "dictated by the complex" in str(dictated[0])

    def test_interfaces_are_reported_whether_or_not_they_locked(self) -> None:
        structure = _assigned("dnmt3a_dimer.pdb")
        report = reposition_folded_domains(structure, rng=np.random.default_rng(0))
        assert any(i.locked for i in report.interfaces)
        assert any(not i.locked for i in report.interfaces)
        assert report.broken_interfaces == [i for i in report.interfaces if not i.preserved]

    def test_summary_names_the_multi_domain_units(self) -> None:
        structure = _assigned("dnmt3a_dimer.pdb")
        report = reposition_folded_domains(structure, rng=np.random.default_rng(0))
        assert "rigid unit(s) hold more than one folded domain" in report.summary()

    def test_ok_is_true_on_a_clean_run(self) -> None:
        structure = _assigned("dnmt3a.pdb")
        assert reposition_folded_domains(structure, rng=np.random.default_rng(0)).ok

    def test_an_empty_report_is_ok(self) -> None:
        assert PlacementReport().ok


class TestVerifyRigid:
    def test_a_scaled_copy_is_caught(self) -> None:
        before = np.random.default_rng(0).normal(size=(50, 3))
        with pytest.raises(GeometryError, match="deformed rather than moved"):
            verify_rigid(before, before * 1.01)

    def test_a_translation_and_rotation_pass(self) -> None:
        from dodo.geometry.transforms import rotation_from_axis_angle

        before = np.random.default_rng(0).normal(size=(50, 3))
        rotation = rotation_from_axis_angle(np.array([1.0, 2.0, 3.0]), 0.7)
        verify_rigid(before, before @ rotation.T + np.array([10.0, 0.0, -4.0]))

    def test_mismatched_shapes_are_refused(self) -> None:
        with pytest.raises(GeometryError, match="shapes differ"):
            verify_rigid(np.zeros((3, 3)), np.zeros((4, 3)))

    def test_equal_centroid_radii_do_not_hide_a_rearrangement(self) -> None:
        before_angles = np.deg2rad([0.0, 90.0, 180.0, 270.0])
        after_angles = np.deg2rad([30.0, -30.0, 150.0, 210.0])
        before = np.column_stack(
            [np.cos(before_angles), np.sin(before_angles), np.zeros(before_angles.size)]
        )
        after = np.column_stack(
            [np.cos(after_angles), np.sin(after_angles), np.zeros(after_angles.size)]
        )
        assert np.allclose(
            np.linalg.norm(before - before.mean(axis=0), axis=1),
            np.linalg.norm(after - after.mean(axis=0), axis=1),
        )
        with pytest.raises(GeometryError, match="deformed rather than moved"):
            verify_rigid(before, after)


def _bond(structure, first_number: int) -> float:
    """CA-CA distance between the residue numbered ``first_number`` and the one after it."""
    index = int(np.flatnonzero(structure.residue_number == first_number)[0])
    ca = structure.ca_xyz
    return float(np.linalg.norm(ca[index + 1] - ca[index]))


class TestKeptRegionsAreNotLeftBehind:
    """Step 3 must carry along every region that will keep its input coordinates."""

    def test_a_skipped_tail_stays_bonded_to_the_domain_that_moved(self) -> None:
        """arf19, ``min_length=50``: 1041|1042 was 3.86 A in the input and 165.2 A afterwards."""
        structure = _assigned("arf19.pdb")
        before = _bond(structure, 1041)
        report = reposition_folded_domains(
            structure,
            rng=np.random.default_rng(0),
            assembly=find_rigid_units(structure, min_length=50),
        )
        assert any(unit.moved for unit in report.units), "nothing moved, so nothing was tested"
        assert _bond(structure, 1041) == pytest.approx(before, abs=1e-6)

    def test_a_skipped_link_stays_bonded_at_both_ends(self) -> None:
        """p300, ``min_length=51``: both ends of linker 1528-1577 were 125-132 A adrift."""
        structure = _assigned("p300.pdb")
        before = (_bond(structure, 1527), _bond(structure, 1577))
        report = reposition_folded_domains(
            structure,
            rng=np.random.default_rng(0),
            assembly=find_rigid_units(structure, min_length=51),
        )
        merged = next(unit for unit in report.units if len(unit.domains) == 2)
        assert merged.moved, "the unit holding the skipped link has to move for this to test it"
        assert _bond(structure, 1527) == pytest.approx(before[0], abs=1e-6)
        assert _bond(structure, 1577) == pytest.approx(before[1], abs=1e-6)

    def test_a_carried_region_is_an_obstacle_for_units_placed_later(self) -> None:
        structure = _assigned("arf19.pdb")
        assembly = find_rigid_units(structure, min_length=50)
        anchor = assembly.units[0]
        assert anchor.passengers, "fixture: the first unit carries the skipped N-terminal tail"
        tail_atoms = anchor.passengers[0].atom_slice
        assert anchor.atom_mask[tail_atoms].all()


class TestExhaustedPlacement:
    def test_it_leaves_the_arrangement_it_scored(self) -> None:
        """When every attempt clashes, the best one found is what must be left in place.

        It used to keep only that attempt's direction and rebuild from it without the random
        perturbation the attempt was scored with -- a different orientation, and usually a worse
        one: 199 clashing atoms scored and 257 left, 251 scored and 353 left.
        """
        structure = _assigned("dnmt3a.pdb")
        assembly = find_rigid_units(structure)
        (constraint,) = place._constraints(structure, assembly, mode="predicted")
        unit = assembly.units[constraint.hi_unit]
        centre = constraint.anchor(structure, unit.index)
        # A crowded neighbourhood: points all round the anchor, so every orientation overlaps
        # some of them and each by a different amount.
        cloud = np.random.default_rng(1).normal(size=(6000, 3))
        cloud /= np.linalg.norm(cloud, axis=1)[:, None]
        cloud = cloud * np.random.default_rng(2).uniform(20, 130, size=(6000, 1)) + centre
        obstacles = cKDTree(cloud)
        start = place._snapshot(unit)
        for seed in range(4):
            place._restore(unit, start)
            attempts, scored = place._place_one_constraint(
                structure,
                unit,
                constraint,
                rng=np.random.default_rng(seed),
                perturb=True,
                obstacles=obstacles,
                max_attempts=30,
                clash_distance=CA_CLASH_DISTANCE,
            )
            assert attempts == 30 and scored > 0, "every attempt must clash for this to test it"
            left = place._clash_count(unit, obstacles, CA_CLASH_DISTANCE)
            assert left == scored, f"seed {seed}: scored {scored} clashing atoms, left {left}"
            assert constraint.separation(structure) == pytest.approx(constraint.target, abs=1e-6)


class TestLinkerTargetBounds:
    def test_a_short_linker_cannot_put_its_anchors_on_top_of_each_other(self) -> None:
        """A 2-residue linker's own end-to-end distance is one bond; its anchors span three.

        The stored floor was never applied, so the two attachment carbons were placed 1.50 A
        apart -- closer than any two alpha carbons can be -- and both units clashed.
        """
        structure = read_structure(FIXTURES / "dnmt3a.pdb")
        assign_regions_from_spec(
            structure,
            {
                "A": [
                    ("idr", 1, 282),
                    ("folded", 283, 432),
                    ("idr", 433, 434),
                    ("folded", 435, 912),
                ]
            },
        )
        report = reposition_folded_domains(
            structure,
            rng=np.random.default_rng(0),
            assembly=find_rigid_units(structure, min_length=1),
        )
        (linker,) = report.linkers
        assert linker.n_residues == 2
        assert linker.target >= min_reach(3)
        assert linker.achieved >= min_reach(3) - 1e-6

    def test_an_ordinary_linker_target_is_untouched(self) -> None:
        from dodo.construct.dimensions import target_dimensions

        structure = _assigned("dnmt3a.pdb")
        linker = next(d for d in structure.idrs() if not d.span.is_terminal)
        report = reposition_folded_domains(structure, rng=np.random.default_rng(0))
        assert report.linkers[0].target == target_dimensions(linker.sequence).end_to_end


class TestFinalClashCount:
    """Only contacts DODO made are clashes. Two units nobody moved are as the input had them."""

    def test_units_that_never_moved_are_not_flagged(self) -> None:
        """6kn7 with a raised locking threshold: no unit moves, and every one used to be flagged."""
        structure = _assigned("6kn7.pdb")
        before = structure.xyz.copy()
        assembly = find_rigid_units(structure, lock_chains=True, min_residue_pairs=40)
        assert len(assembly.units) > 1
        report = reposition_folded_domains(
            structure, rng=np.random.default_rng(0), assembly=assembly
        )
        np.testing.assert_array_equal(structure.xyz, before)
        assert not any(unit.moved for unit in report.units)
        assert [unit.index for unit in report.units if unit.clashing] == []
        assert report.ok

    def test_units_in_contact_would_have_been_flagged_by_a_blind_count(self) -> None:
        """The guard for the test above: those units really are within the clash distance."""
        structure = _assigned("6kn7.pdb")
        assembly = find_rigid_units(structure, lock_chains=True, min_residue_pairs=40)
        touching = [
            place._unit_clash_count(unit, assembly, CA_CLASH_DISTANCE) for unit in assembly.units
        ]
        assert all(count > 0 for count in touching)

    def test_with_every_unit_moved_it_equals_the_per_unit_count(self) -> None:
        """Same numbers as building one tree per unit, which is what it replaced."""
        structure = _assigned("6kn7.pdb")
        assembly = find_rigid_units(structure, lock_chains=True, min_residue_pairs=40)
        everyone = {unit.index for unit in assembly.units}
        shared = place._final_clash_counts(assembly, everyone, CA_CLASH_DISTANCE)
        for unit in assembly.units:
            assert shared[unit.index] == place._unit_clash_count(unit, assembly, CA_CLASH_DISTANCE)

    def test_an_unmoved_unit_counts_only_contacts_with_moved_ones(self) -> None:
        structure = _assigned("6kn7.pdb")
        assembly = find_rigid_units(structure, lock_chains=True, min_residue_pairs=40)
        mover = assembly.units[1].index
        counts = place._final_clash_counts(assembly, {mover}, CA_CLASH_DISTANCE)
        tree = cKDTree(assembly.units[1].xyz)
        for unit in assembly.units:
            if unit.index == mover:
                assert counts[mover] == place._unit_clash_count(unit, assembly, CA_CLASH_DISTANCE)
            else:
                near = tree.query_ball_point(unit.xyz, CA_CLASH_DISTANCE, return_length=True)
                assert counts[unit.index] == int(np.count_nonzero(near))

    def test_nothing_moved_means_nothing_counted(self) -> None:
        structure = _assigned("dnmt3a_dimer.pdb")
        assembly = find_rigid_units(structure)
        counts = place._final_clash_counts(assembly, set(), CA_CLASH_DISTANCE)
        assert set(counts.values()) == {0}


class TestAttachmentLookup:
    def test_a_constraint_reads_the_same_atoms_the_structure_reports(self) -> None:
        """The cached atom index must be the alpha carbon ``Structure.ca_xyz`` would give."""
        structure = _assigned("dnmt3a_dimer.pdb")
        assembly = find_rigid_units(structure)
        constraints = place._constraints(structure, assembly, mode="predicted")
        assert constraints
        ca = structure.ca_xyz
        for constraint in constraints:
            np.testing.assert_array_equal(
                constraint.point_lo(structure), ca[constraint.lo.span.stop - 1]
            )
            np.testing.assert_array_equal(
                constraint.point_hi(structure), ca[constraint.hi.span.start]
            )

    def test_a_point_is_a_copy_not_a_view(self) -> None:
        structure = _assigned("dnmt3a.pdb")
        assembly = find_rigid_units(structure)
        (constraint,) = place._constraints(structure, assembly, mode="predicted")
        point = constraint.point_hi(structure)
        point += 100.0
        assert not np.allclose(point, constraint.point_hi(structure))


def _named(structure, residue: int) -> dict[str, np.ndarray]:
    atoms = structure.atom_slice_for_residues(residue, residue + 1)
    return {str(structure.atom_name[k]): structure.xyz[k] for k in range(atoms.start, atoms.stop)}


def _residue(structure, number: int) -> int:
    return int(np.flatnonzero(structure.residue_number == number)[0])


class TestPinSites:
    """Where residues are about to be pinned against a unit, and that they move with it.

    arf19: two folded domains, 21-355 and 960-1041, each its own unit. Each has a disordered
    region before it (whose last residue will go on a circle about the domain's first residue)
    and one after it (whose first residue the domain's last residue dictates).
    """

    @staticmethod
    def _arf19():
        structure = _assigned("arf19.pdb")
        assembly = find_rigid_units(structure)
        return structure, assembly, place._pin_sites(structure, assembly, cutoff=CA_CLASH_DISTANCE)

    def test_each_unit_has_the_site_after_it_and_the_circle_before_it(self) -> None:
        from dodo.construct import seams

        structure, _, sites = self._arf19()
        assert sorted(sites) == [0, 1] and all(s.n_sites == 2 for s in sites.values())
        for unit, last, first in ((0, 355, 21), (1, 1041, 960)):
            found = sites[unit]
            points = found.points(structure.xyz)
            per_site = np.bincount(found.site)
            # One dictated option (its N and CA), and the open points of the circle (CA, C, O).
            assert sorted(per_site.tolist())[0] == 1 and 1 < max(per_site) <= 72
            anchor = _named(structure, _residue(structure, last))
            dictated = seams.after_anchor(anchor["CA"], anchor["C"], anchor["O"])
            single = int(np.flatnonzero(per_site == 1)[0])
            option = int(np.flatnonzero(found.site == single)[0])
            np.testing.assert_allclose(
                points[found.option == option], [dictated.n, dictated.ca], atol=1e-9
            )
            entry = _named(structure, _residue(structure, first))
            ring = points[np.isin(found.option, np.flatnonzero(found.site != single))]
            alpha = ring.reshape(-1, 3, 3)[:, 0]
            np.testing.assert_allclose(
                np.linalg.norm(alpha - entry["N"], axis=1), seams.CA_TO_NEXT_N, atol=1e-9
            )

    def test_points_the_units_own_atoms_cover_are_not_offered(self) -> None:
        """They are not options: the pipeline will not draw them, so they cannot be 'left'."""
        structure, assembly, sites = self._arf19()
        for unit in assembly.units:
            found = sites[unit.index]
            points = found.points(structure.xyz)
            ring = np.isin(found.option, np.flatnonzero(np.bincount(found.site)[found.site] > 1))
            first = unit.domains[0].span.start
            own = unit.atom_mask
            own[structure.atom_slice_for_residues(first, first + 1)] = False
            near = cKDTree(structure.xyz[own]).query_ball_point(
                points[ring], CA_CLASH_DISTANCE, return_length=True
            )
            assert near.max() == 0
            assert 0 < len(set(found.option[ring])) < 72, "some of the circle is the unit's own"

    def test_the_sites_move_with_the_unit(self) -> None:
        from dodo.construct import seams
        from dodo.geometry.transforms import rotation_from_axis_angle

        structure, assembly, sites = self._arf19()
        unit, found = assembly.units[1], sites[1]
        before = found.points(structure.xyz)
        rotation = rotation_from_axis_angle(np.array([0.3, -1.0, 0.5]), 1.1)
        unit.rotate(rotation, about=unit.centroid())
        unit.translate(np.array([40.0, -15.0, 22.0]))
        after = found.points(structure.xyz)
        assert np.abs(after - before).max() > 10.0
        anchor = _named(structure, _residue(structure, 1041))
        dictated = seams.after_anchor(anchor["CA"], anchor["C"], anchor["O"])
        single = int(np.flatnonzero(np.bincount(found.site) == 1)[0])
        option = int(np.flatnonzero(found.site == single)[0])
        np.testing.assert_allclose(
            after[found.option == option], [dictated.n, dictated.ca], atol=1e-9
        )
        # Rigidly: every distance between site points is what it was.
        pairs = np.random.default_rng(0).integers(0, len(before), size=(500, 2))
        np.testing.assert_allclose(
            np.linalg.norm(after[pairs[:, 0]] - after[pairs[:, 1]], axis=1),
            np.linalg.norm(before[pairs[:, 0]] - before[pairs[:, 1]], axis=1),
            atol=1e-9,
        )

    def test_a_region_that_keeps_its_coordinates_has_no_site(self) -> None:
        """With a minimum length above every tail's, only the long linker is rebuilt."""
        structure = _assigned("arf19.pdb")
        assembly = find_rigid_units(structure, min_length=100)
        sites = place._pin_sites(structure, assembly, cutoff=CA_CLASH_DISTANCE)
        assert {k: s.n_sites for k, s in sites.items()} == {0: 1, 1: 1}

    def test_a_ca_only_model_has_none(self) -> None:
        structure = read_structure(FIXTURES / "arf19.pdb")
        structure = structure.select_atoms(structure.atom_name == "CA")
        assign_regions(structure)
        assembly = find_rigid_units(structure)
        assert place._pin_sites(structure, assembly, cutoff=CA_CLASH_DISTANCE) == {}

    def test_a_site_is_blocked_only_when_no_option_is_left(self) -> None:
        # Two sites. Site 0 has one option of two points; site 1 has three options of one each.
        found = place._PinSites(
            unit=0,
            frame=(0, 1, 2),
            local=np.zeros((5, 3)),
            option=np.array([0, 0, 1, 2, 3]),
            site=np.array([0, 1, 1, 1]),
            n_sites=2,
        )

        def blocked(*hit: bool) -> int:
            return found.blocked(np.array(hit))

        assert blocked(False, False, False, False, False) == 0
        assert blocked(False, True, False, False, False) == 1, "either atom loses the option"
        assert blocked(False, False, True, True, False) == 0, "one option of three is left"
        assert blocked(False, False, True, True, True) == 1
        assert blocked(True, False, True, True, True) == 2


class TestPinWatch:
    """A unit put on another unit's pin site, or with its own site put into another unit."""

    @staticmethod
    def _setup():
        structure = _assigned("arf19.pdb")
        assembly = find_rigid_units(structure)
        sites = place._pin_sites(structure, assembly, cutoff=CA_CLASH_DISTANCE)
        fixed, moving = assembly.units
        obstacles = cKDTree(fixed.xyz)
        watch = place._PinWatch(structure, sites, CA_CLASH_DISTANCE)
        watch.start([fixed], obstacles)
        return structure, sites, fixed, moving, obstacles, watch

    @staticmethod
    def _dictated(structure, sites, unit) -> np.ndarray:
        found = sites[unit.index]
        single = int(np.flatnonzero(np.bincount(found.site) == 1)[0])
        option = int(np.flatnonzero(found.site == single)[0])
        return found.points(structure.xyz)[found.option == option][1]

    def test_apart_there_is_no_conflict(self) -> None:
        _, _, _, moving, obstacles, watch = self._setup()
        moving.translate(np.array([500.0, 0.0, 0.0]))
        assert watch.conflicts(moving, obstacles) == 0

    def test_an_atom_on_a_placed_units_dictated_site_is_a_conflict(self) -> None:
        structure, sites, fixed, moving, obstacles, watch = self._setup()
        target = self._dictated(structure, sites, fixed)
        # Bring the far tip of the moving unit onto the site, its body pointing away.
        tip = int(np.linalg.norm(moving.xyz - moving.centroid(), axis=1).argmax())
        outward = target - fixed.centroid()
        moving.translate(target + 200.0 * outward / np.linalg.norm(outward) - moving.centroid())
        assert watch.conflicts(moving, obstacles) == 0
        moving.translate(target - moving.xyz[tip])
        assert watch.conflicts(moving, obstacles) >= 1

    def test_its_own_dictated_site_inside_a_placed_unit_is_a_conflict(self) -> None:
        structure, sites, fixed, moving, obstacles, watch = self._setup()
        moving.translate(np.array([500.0, 0.0, 0.0]))
        assert watch.conflicts(moving, obstacles) == 0
        moving.translate(fixed.xyz[100] - self._dictated(structure, sites, moving))
        own = sites[moving.index]
        near = obstacles.query_ball_point(
            own.points(structure.xyz), CA_CLASH_DISTANCE, return_length=True
        )
        assert own.blocked(near > 0) >= 1
        assert watch.conflicts(moving, obstacles) >= own.blocked(near > 0)

    def test_settling_a_unit_makes_its_sites_count_for_the_next(self) -> None:
        """Once it is in place, a third unit landing on ITS site is a conflict too."""
        structure = _assigned("p300.pdb")
        assembly = find_rigid_units(structure)
        sites = place._pin_sites(structure, assembly, cutoff=CA_CLASH_DISTANCE)
        first, second, third = assembly.units[:3]
        watch = place._PinWatch(structure, sites, CA_CLASH_DISTANCE)
        watch.start([first], cKDTree(first.xyz))
        target = self._dictated(structure, sites, second)
        tip = int(np.linalg.norm(third.xyz - third.centroid(), axis=1).argmax())
        third.translate(target - third.xyz[tip])
        placed = cKDTree(first.xyz)
        assert watch.conflicts(third, placed) == 0, "the second unit is not in place yet"
        watch.settle(second, placed)
        assert watch.conflicts(third, cKDTree(np.vstack([first.xyz, second.xyz]))) >= 1

    def test_the_search_turns_down_an_arrangement_that_blocks_a_site(self) -> None:
        """Clear of every atom, but with obstacle atoms on the unit's own site: not accepted."""
        structure = _assigned("dnmt3a.pdb")
        assembly = find_rigid_units(structure)
        (constraint,) = place._constraints(structure, assembly, mode="predicted")
        unit = assembly.units[constraint.hi_unit]
        sites = place._pin_sites(structure, assembly, cutoff=CA_CLASH_DISTANCE)
        start = place._snapshot(unit)

        def run(pins: object) -> tuple[int, np.ndarray, object]:
            place._restore(unit, start)
            rng = np.random.default_rng(3)
            # First, where an unwatched search puts the unit, and its circle there.
            place._place_one_constraint(
                structure,
                unit,
                constraint,
                rng=np.random.default_rng(3),
                perturb=True,
                obstacles=None,
                max_attempts=5,
                clash_distance=CA_CLASH_DISTANCE,
            )
            cloud = sites[unit.index].points(structure.xyz)
            obstacles = cKDTree(cloud)  # atoms sitting on every point of its sites, there
            place._restore(unit, start)
            attempts, _ = place._place_one_constraint(
                structure,
                unit,
                constraint,
                rng=rng,
                perturb=True,
                obstacles=obstacles,
                max_attempts=50,
                clash_distance=CA_CLASH_DISTANCE,
                pins=pins,  # type: ignore[arg-type]
            )
            return attempts, sites[unit.index].points(structure.xyz), obstacles

        # Unwatched: the first arrangement is "clear" -- no ATOM of the unit is near the cloud
        # only if the cloud is off its atoms, which it is not guaranteed to be, so compare
        # like with like: the watched search must end with no site blocked.
        watch = place._PinWatch(structure, sites, CA_CLASH_DISTANCE)
        watch.start([assembly.units[constraint.lo_unit]], None)
        attempts, cloud, obstacles = run(watch)
        near = obstacles.query_ball_point(cloud, CA_CLASH_DISTANCE, return_length=True)
        assert sites[unit.index].blocked(near > 0) == 0
        assert attempts > 1, "the arrangement an unwatched search took was turned down"


class TestUnitsHeldByTwoLinkers:
    """A unit that closes a cycle and cannot be placed clear at its linkers' target lengths.

    The dnmt3a dimer in super_compact mode: each chain's middle domain is held by two linkers
    to a core it cannot fit beside at 0.4 of their predicted lengths. Before, every one of the
    20 restarts left it inside the core -- 150 to 210 atoms in contact at seeds 0-4 -- and the
    regions built from it were pinned into the core as well.
    """

    @staticmethod
    def _placed(seed: int, mode: str = "super_compact"):
        structure = _assigned("dnmt3a_dimer.pdb")
        assembly = find_rigid_units(structure)
        report = reposition_folded_domains(
            structure, mode=mode, rng=np.random.default_rng(seed), assembly=assembly
        )
        return structure, assembly, report

    @pytest.mark.parametrize("seed", [0, 1, 2])
    def test_no_unit_is_left_in_contact(self, seed: int) -> None:
        _, assembly, report = self._placed(seed)
        assert [u.index for u in report.units if u.n_constraints == 2] == [1, 2]
        assert not [u for u in report.units if u.clashing], [str(u) for u in report.units]
        assert report.ok
        # ...by the count that does not know about pin sites, either.
        moved = {u.index for u in report.units if u.moved}
        atoms_only = place._final_clash_counts(assembly, moved, CA_CLASH_DISTANCE)
        assert sum(atoms_only.values()) == 0

    @pytest.mark.parametrize("seed", [0, 1, 2])
    def test_no_pin_site_is_left_blocked(self, seed: int) -> None:
        structure, assembly, _ = self._placed(seed)
        sites = place._pin_sites(structure, assembly, cutoff=CA_CLASH_DISTANCE)
        assert sum(found.n_sites for found in sites.values()) >= 8
        for unit in assembly.units:
            if unit.index not in sites:
                continue
            others = np.vstack([other.xyz for other in assembly.units if other is not unit])
            near = cKDTree(others).query_ball_point(
                sites[unit.index].points(structure.xyz), CA_CLASH_DISTANCE, return_length=True
            )
            assert sites[unit.index].blocked(near > 0) == 0, unit.index

    def test_the_linkers_were_lengthened_and_the_report_says_by_how_much(self) -> None:
        _, _, report = self._placed(1)
        eased = [u for u in report.units if u.reason and "lengthened by" in u.reason]
        assert [u.index for u in eased] == [1, 2]
        for unit in eased:
            assert unit.worst_residual > 2.0
            assert "reported per linker" in unit.reason
        # As a number as well as a sentence: on the unit, on each linker that holds it, and on
        # the domain whose line quotes that linker -- which used to give the two separations
        # and nothing to explain them.
        assert [u.index for u in report.units if u.lengthened] == [1, 2]
        for unit in eased:
            assert f"lengthened by {unit.lengthened:.0f} A" in unit.reason
            assert f"its linkers were lengthened by {unit.lengthened:.0f} A" in str(unit)
            (chain,) = unit.chains
            held = [x for x in report.linkers if x.chain_id == chain and not x.dictated]
            assert len(held) == 2
            for linker in held:
                assert linker.lengthened == pytest.approx(unit.lengthened)
                assert linker.achieved - linker.target == pytest.approx(linker.lengthened, abs=1.5)
                assert f"lengthened by {linker.lengthened:.0f} A" in str(linker)
            (domain,) = [p for p in report.placements if p.unit == unit.index]
            assert domain.lengthened == pytest.approx(unit.lengthened)
            assert f"its linker was lengthened by {domain.lengthened:.0f} A" in str(domain)
            assert "to place a rigid unit clear of its neighbours" in str(domain)
        # Longer than asked, never shorter, and never past what the linker can still span.
        long = [l for l in report.linkers if not l.dictated and l.achieved - l.target > 2.0]
        assert len(long) >= 2
        assert not [l for l in report.linkers if l.achieved < l.target - 1.5]
        assert not report.unbridgeable_linkers
        assert all(l.achieved < l.ceiling for l in report.linkers)

    def test_a_unit_that_can_be_placed_at_its_targets_is_not_eased(self) -> None:
        """Predicted mode: both middle domains fit, and nothing is lengthened."""
        _, _, report = self._placed(0, mode="predicted")
        assert not [u for u in report.units if u.clashing]
        assert not [u for u in report.units if u.lengthened]
        assert not [x for x in report.linkers if x.lengthened]
        assert not [p for p in report.placements if p.lengthened]
        assert "lengthened" not in " ".join(str(p) for p in report.placements)
        assert not [u for u in report.units if u.reason and "lengthened" in u.reason]
        assert max(abs(l.achieved - l.target) for l in report.linkers if not l.dictated) < 1.5

    def test_it_is_the_same_every_time(self) -> None:
        first, _, _ = self._placed(1)
        second, _, _ = self._placed(1)
        assert np.array_equal(first.xyz, second.xyz)

    def test_easing_gives_back_what_it_cannot_improve(self) -> None:
        """Nothing in reach is better: the unit is put back exactly and ``None`` returned."""
        structure = _assigned("dnmt3a_dimer.pdb")
        assembly = find_rigid_units(structure)
        constraints = [
            c for c in place._constraints(structure, assembly, mode="super_compact") if c.inter_unit
        ]
        unit = assembly.units[1]
        held = [c for c in constraints if unit.index in (c.lo_unit, c.hi_unit)]
        assert len(held) == 2
        before = unit.xyz
        # Obstacles everywhere the unit can get to: a 3 A grid, which leaves no point of space
        # further than 2.6 A from one, over a box the linkers -- allowed 20 A more -- cannot
        # take the unit out of.
        from dataclasses import replace

        held = [replace(c, ceiling=c.target + 20.0) for c in held]
        axis = np.arange(-90.0, 90.1, 3.0)
        grid = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1).reshape(-1, 3)
        obstacles = cKDTree(grid + unit.centroid())
        clashes = place._clash_count(unit, obstacles, CA_CLASH_DISTANCE)
        assert clashes == unit.n_atoms, "every atom has an obstacle within reach, wherever it goes"
        eased = place._ease_off(
            structure,
            unit,
            held,
            obstacles=obstacles,
            clash_distance=CA_CLASH_DISTANCE,
            tolerance=0.01,
            pins=None,
            clashes=clashes,
        )
        assert eased is None
        assert np.array_equal(unit.xyz, before)
