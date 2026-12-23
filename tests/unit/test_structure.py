"""Tests for the struct-of-arrays structure core.

A number of these are explicit regression tests for bugs confirmed in the pre-rewrite
object-graph implementation. Each is named for the failure it prevents, because the
whole justification for the SoA rewrite is that it makes these impossible by
construction -- and that claim is worth holding to.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from dodo.constants import CA_CA_BOND_LENGTH
from dodo.exceptions import EmptyStructureError, GeometryError, InvalidRegionError
from dodo.structure import Domain, DomainKind, Span, Structure

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


def make_structure(
    n_residues: int = 10,
    *,
    chain_id: str = "A",
    first_residue_number: int = 1,
    all_atom: bool = True,
    spacing: float = CA_CA_BOND_LENGTH,
) -> Structure:
    """Build a straight-line poly-alanine structure for testing.

    Deliberately parameterised on ``first_residue_number``: several confirmed bugs only
    appeared on structures not numbered from 1, which is to say on every crystal and EM
    structure, so tests need to exercise both.
    """
    atom_names = ["N", "CA", "C", "O"] if all_atom else ["CA"]
    elements = ["N", "C", "C", "O"] if all_atom else ["C"]

    xyz, names, els, resnames, resnums, chains = [], [], [], [], [], []
    for i in range(n_residues):
        for offset, (name, element) in enumerate(zip(atom_names, elements, strict=True)):
            # CA sits exactly on the residue's lattice point; other atoms are nudged so
            # they are distinguishable but do not collide.
            jitter = 0.0 if name == "CA" else 0.4 * (offset + 1)
            xyz.append([i * spacing, jitter, 0.0])
            names.append(name)
            els.append(element)
            resnames.append("ALA")
            resnums.append(first_residue_number + i)
            chains.append(chain_id)

    return Structure.from_atom_records(
        xyz=np.array(xyz),
        atom_name=names,
        element=els,
        residue_name=resnames,
        residue_number=resnums,
        chain_id=chains,
        b_factor=[85.0] * len(names),
        source="test-fixture",
    )


@pytest.fixture
def structure() -> Structure:
    return make_structure(10)


# ---------------------------------------------------------------------------
# Span
# ---------------------------------------------------------------------------


class TestSpan:
    def test_length_is_half_open(self) -> None:
        assert len(Span(3, 7)) == 4

    def test_membership_excludes_stop(self) -> None:
        span = Span(3, 7)
        assert 3 in span
        assert 6 in span
        assert 7 not in span

    def test_iterates_residue_indices(self) -> None:
        assert list(Span(2, 5)) == [2, 3, 4]

    def test_empty_span_is_allowed(self) -> None:
        # A zero-length span is meaningful: a folded domain with no loops has none.
        assert len(Span(4, 4)) == 0

    def test_inverted_span_rejected(self) -> None:
        with pytest.raises(InvalidRegionError, match="precedes start"):
            Span(7, 3)

    def test_negative_start_rejected(self) -> None:
        with pytest.raises(InvalidRegionError, match="non-negative"):
            Span(-1, 5)

    def test_terminal_when_missing_an_anchor(self) -> None:
        assert Span(0, 5, c_anchor=5).is_terminal
        assert Span(5, 9, n_anchor=4).is_terminal
        assert not Span(5, 9, n_anchor=4, c_anchor=9).is_terminal

    def test_overlap_detection(self) -> None:
        assert Span(0, 5).overlaps(Span(4, 8))
        # Adjacent half-open spans do not overlap. This is the property that lets
        # regions tile a chain without the shared-boundary-residue convention the
        # pre-rewrite code used, which needed three different fixups to resolve.
        assert not Span(0, 5).overlaps(Span(5, 8))


# ---------------------------------------------------------------------------
# Structure construction and invariants
# ---------------------------------------------------------------------------


class TestConstruction:
    def test_shape(self, structure: Structure) -> None:
        assert structure.n_residues == 10
        assert structure.n_atoms == 40

    def test_sequence(self, structure: Structure) -> None:
        assert structure.sequence == "A" * 10

    def test_offsets_are_consistent(self, structure: Structure) -> None:
        assert structure.residue_atom_offsets[0] == 0
        assert structure.residue_atom_offsets[-1] == structure.n_atoms
        assert np.all(np.diff(structure.residue_atom_offsets) == 4)

    def test_validate_passes_on_well_formed(self, structure: Structure) -> None:
        structure.validate()  # must not raise

    def test_insertion_codes_keep_residues_distinct(self) -> None:
        """Residues 10 and 10A are two residues, not one.

        The pre-rewrite reader keyed residues on ``int(resSeq)`` alone, so an insertion
        code merged two residues into one object holding two N atoms and two CAs, and
        silently discarded 10A's identity.
        """
        s = Structure.from_atom_records(
            xyz=np.arange(24, dtype=float).reshape(8, 3),
            atom_name=["N", "CA", "C", "O"] * 2,
            element=["N", "C", "C", "O"] * 2,
            residue_name=["GLY"] * 4 + ["ALA"] * 4,
            residue_number=[10] * 8,
            insertion_code=[""] * 4 + ["A"] * 4,
            chain_id=["A"] * 8,
        )
        assert s.n_residues == 2
        assert s.residue_number.tolist() == [10, 10]
        assert s.insertion_code.tolist() == ["", "A"]

    def test_modified_residues_map_to_parent_amino_acid(self) -> None:
        """MSE is a methionine, not an unknown.

        The pre-rewrite reader selected only records starting with 'ATAM'/'ATOM', so a
        mid-chain selenomethionine (which is a HETATM) vanished entirely and fabricated
        a phantom chain break where the polymer is in fact continuous.
        """
        s = Structure.from_atom_records(
            xyz=np.zeros((2, 3)),
            atom_name=["CA", "CA"],
            element=["C", "C"],
            residue_name=["MSE", "SEC"],
            residue_number=[1, 2],
            chain_id=["A", "A"],
        )
        assert s.sequence == "MU"

    def test_multiple_chains_are_split(self) -> None:
        s = Structure.from_atom_records(
            xyz=np.zeros((4, 3)),
            atom_name=["CA"] * 4,
            element=["C"] * 4,
            residue_name=["ALA"] * 4,
            residue_number=[1, 2, 1, 2],
            chain_id=["A", "A", "B", "B"],
        )
        assert [c.chain_id for c in s.chains] == ["A", "B"]
        assert s.chain_index.tolist() == [0, 0, 1, 1]

    def test_interleaved_chain_records_keep_all_atoms(self) -> None:
        """An A,B,A,B interleaved file must not lose atoms.

        The pre-rewrite reader assigned ``chain_dict[id] = lines`` rather than
        extending, so the second run of each chain overwrote the first -- roughly half
        the atoms gone, with no warning. Here every atom survives, the repeated
        identifiers are treated as distinct residues, and the anomaly is recorded in
        ``notes`` so it is visible rather than silent.
        """
        s = Structure.from_atom_records(
            xyz=np.zeros((4, 3)),
            atom_name=["CA"] * 4,
            element=["C"] * 4,
            residue_name=["ALA"] * 4,
            residue_number=[1, 1, 2, 2],
            chain_id=["A", "B", "A", "B"],
        )
        assert s.n_atoms == 4, "no atoms may be dropped"
        assert len(s.chains) == 4, "each run becomes its own chain span"

    def test_repeated_residue_identifier_is_noted(self) -> None:
        s = Structure.from_atom_records(
            xyz=np.zeros((3, 3)),
            atom_name=["CA"] * 3,
            element=["C"] * 3,
            residue_name=["ALA"] * 3,
            residue_number=[1, 2, 1],
            chain_id=["A"] * 3,
        )
        assert any("more than one run" in note for note in s.notes)

    def test_empty_input_rejected(self) -> None:
        with pytest.raises(EmptyStructureError):
            Structure.from_atom_records(
                xyz=np.zeros((0, 3)),
                atom_name=[],
                element=[],
                residue_name=[],
                residue_number=[],
                chain_id=[],
            )

    def test_mismatched_array_lengths_rejected(self) -> None:
        with pytest.raises(GeometryError, match="entries but xyz has"):
            Structure.from_atom_records(
                xyz=np.zeros((3, 3)),
                atom_name=["CA", "CA"],  # one short
                element=["C"] * 3,
                residue_name=["ALA"] * 3,
                residue_number=[1, 2, 3],
                chain_id=["A"] * 3,
            )

    def test_validate_catches_corrupted_offsets(self, structure: Structure) -> None:
        structure.residue_atom_offsets[3] = 999
        with pytest.raises(GeometryError):
            structure.validate()

    def test_missing_ca_reports_which_residues(self) -> None:
        # One residue without a CA in a chain that otherwise has them. This used to be a chain
        # with no CA at all, which is now a different message -- "the chain is not protein",
        # see TestResiduesWithoutAnAlphaCarbon -- so the fixture gained a complete residue to
        # stay the case its name describes.
        s = Structure.from_atom_records(
            xyz=np.zeros((3, 3)),
            atom_name=["CA", "N", "C"],  # residue 2 has no CA
            element=["C", "N", "C"],
            residue_name=["SER", "ALA", "ALA"],
            residue_number=[1, 2, 2],
            chain_id=["A", "A", "A"],
        )
        with pytest.raises(EmptyStructureError, match="no CA atom") as raised:
            _ = s.ca_xyz
        assert str(raised.value) == (
            "1 residue(s) have no CA atom: ALA2. DODO needs an alpha carbon for every residue."
        )


# ---------------------------------------------------------------------------
# The bug class the SoA design is meant to eliminate
# ---------------------------------------------------------------------------


class TestViewsCannotGoStale:
    """Regression tests for the pre-rewrite cache-invalidation bugs.

    Six confirmed bugs existed only because coordinates were duplicated across four
    cache levels and exactly one of the four containment links participated in
    invalidation. These tests assert the property that replaces the whole protocol.
    """

    def test_domain_xyz_is_a_view(self, structure: Structure) -> None:
        domain = Domain(structure, Span(0, 4), DomainKind.FOLDED)
        assert np.shares_memory(domain.xyz, structure.xyz)
        assert domain.xyz.flags["OWNDATA"] is False

    def test_parent_write_visible_through_domain(self, structure: Structure) -> None:
        domain = Domain(structure, Span(0, 4), DomainKind.FOLDED)
        structure.xyz[0] = [1.0, 2.0, 3.0]
        # No refresh, no invalidation call. There is one copy of the coordinate.
        assert domain.xyz[0].tolist() == [1.0, 2.0, 3.0]

    def test_domain_write_visible_through_parent(self, structure: Structure) -> None:
        domain = Domain(structure, Span(0, 4), DomainKind.FOLDED)
        domain.translate([10.0, 0.0, 0.0])
        assert structure.xyz[0][0] == pytest.approx(10.0)

    def test_two_overlapping_views_agree(self, structure: Structure) -> None:
        """Two views covering the same residue see the same coordinates.

        In the object-graph version, ``Domain.translate`` updated the domain's cache
        while the ``Monomer`` and ``Complex`` caches kept reporting the old position.
        """
        wide = Domain(structure, Span(0, 8), DomainKind.FOLDED)
        narrow = Domain(structure, Span(2, 4), DomainKind.FOLDED)
        wide.translate([5.0, 5.0, 5.0])
        assert np.array_equal(wide.ca_xyz[2:4], narrow.ca_xyz)

    def test_anchor_is_read_from_the_anchor_residue(self, structure: Structure) -> None:
        """Anchors come from the named anchor residue, not "the domain's last atom".

        The pre-rewrite ``get_end_coord()`` returned the last atom of the monomer dict,
        which broke once rebuilt loop residues were appended out of order: it returned
        an interior loop residue, and the next region was anchored 36 A from where it
        belonged, producing two atoms 0.00 A apart.
        """
        idr = Domain(structure, Span(4, 7), DomainKind.IDR)
        idr.span = Span(4, 7, n_anchor=3, c_anchor=7)
        assert idr.n_terminal_ca is not None
        assert np.array_equal(idr.n_terminal_ca, structure.ca_xyz[3])
        assert idr.c_terminal_ca is not None
        assert np.array_equal(idr.c_terminal_ca, structure.ca_xyz[7])

    def test_terminal_span_has_no_anchor_on_the_free_side(self, structure: Structure) -> None:
        tail = Domain(structure, Span(0, 3), DomainKind.IDR)
        tail.span = Span(0, 3, c_anchor=3)
        assert tail.n_terminal_ca is None
        assert tail.c_terminal_ca is not None

    def test_copy_is_independent(self, structure: Structure) -> None:
        chain = structure.chains[0]
        chain.domains.append(Domain(structure, Span(0, 10), DomainKind.FOLDED))
        clone = structure.copy()
        clone.xyz[0] = [99.0, 99.0, 99.0]
        assert structure.xyz[0][0] != pytest.approx(99.0)
        # Views in the clone must be rebound, or mutating the clone silently mutates
        # the original through a dangling reference.
        assert clone.chains[0].structure is clone
        assert clone.chains[0].domains[0].structure is clone
        clone.validate()


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------


class TestGeometry:
    def test_translate_preserves_internal_distances(self, structure: Structure) -> None:
        before = np.linalg.norm(structure.ca_xyz[0] - structure.ca_xyz[5])
        structure.translate([13.0, -4.0, 7.5])
        after = np.linalg.norm(structure.ca_xyz[0] - structure.ca_xyz[5])
        assert after == pytest.approx(before)

    def test_rotation_preserves_internal_distances(self, structure: Structure) -> None:
        rotation = Rotation.from_euler("xyz", [17.0, 43.0, 88.0], degrees=True).as_matrix()
        before = np.linalg.norm(structure.ca_xyz[0] - structure.ca_xyz[9])
        structure.rotate(rotation)
        after = np.linalg.norm(structure.ca_xyz[0] - structure.ca_xyz[9])
        assert after == pytest.approx(before)

    def test_rotation_about_centroid_leaves_centroid_fixed(self, structure: Structure) -> None:
        rotation = Rotation.from_euler("z", 90.0, degrees=True).as_matrix()
        before = structure.xyz.mean(axis=0)
        structure.rotate(rotation)
        assert structure.xyz.mean(axis=0) == pytest.approx(before)

    def test_domain_rotation_defaults_to_its_own_centroid(self, structure: Structure) -> None:
        """A domain rotates about itself, not about the world origin.

        The pre-rewrite ``Chain.rotate`` and ``Complex.rotate`` applied
        ``coords @ R.T`` with no centring, so they translated as well as rotated -- and
        were inconsistent with ``Domain.rotate``, which did centre.
        """
        domain = Domain(structure, Span(0, 5), DomainKind.FOLDED)
        before = domain.centroid()
        domain.rotate(Rotation.from_euler("y", 45.0, degrees=True).as_matrix())
        assert domain.centroid() == pytest.approx(before)

    def test_non_3x3_rotation_rejected(self, structure: Structure) -> None:
        with pytest.raises(GeometryError, match=r"\(3, 3\)"):
            structure.rotate(np.eye(4))

    def test_mass_weighted_centroid_differs_from_geometric(self, structure: Structure) -> None:
        """The two are distinct quantities and must not be conflated.

        The pre-rewrite code had one method computing a mass-weighted centre of mass and
        another computing an unweighted centroid, both named as if they did the same
        thing, and rotated domains about whichever it happened to call.
        """
        domain = Domain(structure, Span(0, 10), DomainKind.FOLDED)
        assert domain.centroid(mass_weighted=True) != pytest.approx(
            domain.centroid(mass_weighted=False)
        )

    def test_empty_domain_centroid_raises(self, structure: Structure) -> None:
        domain = Domain(structure, Span(4, 4), DomainKind.FOLDED)
        with pytest.raises(GeometryError, match="empty domain"):
            domain.centroid()

    def test_end_to_end_distance_of_a_straight_chain(self) -> None:
        s = make_structure(11, all_atom=False)
        assert s.end_to_end_distance() == pytest.approx(10 * CA_CA_BOND_LENGTH)

    def test_radius_of_gyration_is_positive(self, structure: Structure) -> None:
        assert structure.radius_of_gyration() > 0

    def test_metrics_need_two_residues(self) -> None:
        s = make_structure(1, all_atom=False)
        with pytest.raises(GeometryError, match="at least 2"):
            s.end_to_end_distance()


# ---------------------------------------------------------------------------
# Clash detection
# ---------------------------------------------------------------------------


class TestClashDetection:
    def test_empty_obstacle_set_means_no_clash(self, structure: Structure) -> None:
        """The state at the start of every rebuild must not raise.

        The pre-rewrite equivalent built a KD-tree over an empty coordinate list and
        raised ``ValueError: data must be of shape (n, m)`` -- which is precisely the
        state before anything has been placed.
        """
        empty = np.zeros(structure.n_atoms, dtype=bool)
        result = structure.clash_mask(np.zeros((3, 3)), obstacle_atom_mask=empty)
        assert result.tolist() == [False, False, False]

    def test_detects_a_real_clash(self, structure: Structure) -> None:
        query = structure.ca_xyz[5] + np.array([0.1, 0.0, 0.0])
        assert structure.clash_mask(query[None, :])[0]

    def test_distant_point_does_not_clash(self, structure: Structure) -> None:
        assert not structure.clash_mask(np.array([[1000.0, 1000.0, 1000.0]]))[0]

    def test_bonded_neighbours_are_not_clashes(self, structure: Structure) -> None:
        """Adjacent residues sit at 3.8 A by construction and are not a collision.

        Without this exclusion every peptide bond registers as a clash, which is exactly
        what the pre-rewrite whole-structure clash check reported.
        """
        query = structure.ca_xyz[[5]]
        clashing = structure.clash_mask(
            query, query_residue_index=[5], cutoff=4.5, exclude_within=2
        )
        assert not clashing[0]

    def test_without_exclusion_neighbours_do_register(self, structure: Structure) -> None:
        query = structure.ca_xyz[[5]]
        assert structure.clash_mask(query, cutoff=4.5)[0]

    def test_exclusion_still_catches_distant_residues(self) -> None:
        """A residue folding back onto one far away in sequence is a real clash."""
        s = make_structure(20, all_atom=False)
        # Move residue 19 on top of residue 0.
        s.set_ca_xyz([19], s.ca_xyz[[0]] + 0.2)
        clashing = s.clash_mask(
            s.ca_xyz[[19]], query_residue_index=[19], cutoff=3.2, exclude_within=2
        )
        assert clashing[0]

    def test_placed_mask_selects_only_placed_domains(self, structure: Structure) -> None:
        """Keyed on ``placed``, not ``rebuilt``. The two are different questions.

        A folded domain is placed but never generated, and a region whose build FAILED is
        placed but not generated either -- it keeps its input coordinates, which nothing will
        move again, so a later region still has to avoid it.
        """
        chain = structure.chains[0]
        placed = Domain(structure, Span(0, 5), DomainKind.FOLDED, placed=True)
        pending = Domain(structure, Span(5, 10), DomainKind.IDR, placed=False)
        chain.domains = [placed, pending]
        mask = structure.placed_atom_mask()
        assert mask[:20].all()
        assert not mask[20:].any()

    def test_a_failed_region_is_placed_but_not_generated(self, structure: Structure) -> None:
        """The combination that did not exist while one flag served both purposes."""
        chain = structure.chains[0]
        failed = Domain(structure, Span(0, 5), DomainKind.IDR, placed=True, rebuilt=False)
        chain.domains = [failed]
        assert structure.placed_atom_mask()[:20].all(), "a failed region must be an obstacle"
        assert failed.generated_spans() == (), "a failed region generated nothing"

    def test_query_index_length_must_match(self, structure: Structure) -> None:
        with pytest.raises(GeometryError, match="query points"):
            structure.clash_mask(np.zeros((3, 3)), query_residue_index=[1])

    def test_malformed_query_shape_rejected(self, structure: Structure) -> None:
        with pytest.raises(GeometryError, match=r"\(n, 3\)"):
            structure.clash_mask(np.zeros((3, 2)))


# ---------------------------------------------------------------------------
# Domain bookkeeping
# ---------------------------------------------------------------------------


class TestChainDomainValidation:
    def test_tiling_chain_validates(self, structure: Structure) -> None:
        chain = structure.chains[0]
        chain.domains = [
            Domain(structure, Span(0, 4), DomainKind.FOLDED),
            Domain(structure, Span(4, 7), DomainKind.IDR),
            Domain(structure, Span(7, 10), DomainKind.FOLDED),
        ]
        chain.validate_domains()

    def test_gap_rejected(self, structure: Structure) -> None:
        chain = structure.chains[0]
        chain.domains = [
            Domain(structure, Span(0, 4), DomainKind.FOLDED),
            Domain(structure, Span(6, 10), DomainKind.FOLDED),
        ]
        with pytest.raises(InvalidRegionError, match="unassigned residues"):
            chain.validate_domains()

    def test_overlap_rejected(self, structure: Structure) -> None:
        chain = structure.chains[0]
        chain.domains = [
            Domain(structure, Span(0, 6), DomainKind.FOLDED),
            Domain(structure, Span(4, 10), DomainKind.FOLDED),
        ]
        with pytest.raises(InvalidRegionError, match="overlapping"):
            chain.validate_domains()

    def test_no_domains_rejected(self, structure: Structure) -> None:
        with pytest.raises(InvalidRegionError, match="no domains"):
            structure.chains[0].validate_domains()

    def test_loop_outside_its_domain_rejected(self, structure: Structure) -> None:
        chain = structure.chains[0]
        chain.domains = [Domain(structure, Span(0, 10), DomainKind.FOLDED, loops=(Span(8, 12),))]
        with pytest.raises(InvalidRegionError, match="outside its domain"):
            chain.validate_domains()

    def test_an_out_of_bounds_span_is_reported_not_crashed_on(self, structure: Structure) -> None:
        """The message must survive formatting a span that runs off the end.

        These branches exist to report exactly that, and labelling residues by their file
        numbering means indexing the residue arrays -- so an unguarded labeller turns the
        intended InvalidRegionError into an IndexError from inside the error path.
        """
        chain = structure.chains[0]
        chain.domains = [Domain(structure, Span(0, 10), DomainKind.FOLDED, loops=(Span(8, 99),))]
        with pytest.raises(InvalidRegionError, match="outside this structure's 10 residues"):
            chain.validate_domains()

    def test_domain_lookup_by_residue(self, structure: Structure) -> None:
        chain = structure.chains[0]
        folded = Domain(structure, Span(0, 5), DomainKind.FOLDED)
        idr = Domain(structure, Span(5, 10), DomainKind.IDR)
        chain.domains = [folded, idr]
        assert chain.domain_at(2) is folded
        assert chain.domain_at(7) is idr
        assert chain.domain_at(99) is None


# ---------------------------------------------------------------------------
# The index convention
# ---------------------------------------------------------------------------


class TestIndexConvention:
    """PDB numbering is data; positional indices are indices. They never cross.

    Crossing these two spaces was the single largest bug generator in the pre-rewrite
    code: region bounds were positional while the residue container was keyed on PDB
    ``resSeq``, so selection was off by one on an ordinary AF2 file and matched nothing
    at all on any structure not numbered from 1.
    """

    @pytest.mark.parametrize("first", [1, 0, 42, -5, 1000])
    def test_positional_indexing_is_independent_of_pdb_numbering(self, first: int) -> None:
        s = make_structure(10, first_residue_number=first, all_atom=False)
        domain = Domain(s, Span(2, 5), DomainKind.IDR)
        # Three residues selected regardless of how the file numbers them.
        assert len(domain) == 3
        assert domain.ca_xyz.shape == (3, 3)
        # And PDB numbering is preserved for output.
        assert s.residue_number[2] == first + 2

    def test_numbering_gaps_do_not_shift_selection(self) -> None:
        """A structure with missing residues still selects by position correctly."""
        resnums = [1, 2, 3, 50, 51, 52]  # a 46-residue gap
        s = Structure.from_atom_records(
            xyz=np.arange(18, dtype=float).reshape(6, 3),
            atom_name=["CA"] * 6,
            element=["C"] * 6,
            residue_name=["ALA"] * 6,
            residue_number=resnums,
            chain_id=["A"] * 6,
        )
        domain = Domain(s, Span(3, 6), DomainKind.FOLDED)
        assert len(domain) == 3
        assert s.residue_number[domain.span.slice].tolist() == [50, 51, 52]

    def test_out_of_range_span_rejected(self, structure: Structure) -> None:
        with pytest.raises(InvalidRegionError, match="outside this structure"):
            structure.atom_slice_for_residues(0, 999)

    def test_residue_label_includes_insertion_code(self) -> None:
        s = Structure.from_atom_records(
            xyz=np.zeros((2, 3)),
            atom_name=["CA", "CA"],
            element=["C", "C"],
            residue_name=["GLU", "GLU"],
            residue_number=[142, 142],
            insertion_code=["", "B"],
            chain_id=["A", "A"],
        )
        assert s.residue_label(0) == "A:GLU142"
        assert s.residue_label(1) == "A:GLU142B"


# ---------------------------------------------------------------------------
# Regressions from the December 2026 review
# ---------------------------------------------------------------------------


def two_chains(n_a: int = 8, n_b: int = 10) -> Structure:
    """Two straight CA-only chains, each numbered from 1, with chain B 50 A off the axis."""
    n = n_a + n_b
    xyz = np.zeros((n, 3))
    xyz[:, 0] = CA_CA_BOND_LENGTH * np.arange(n)
    xyz[n_a:, 1] = 50.0
    return Structure.from_atom_records(
        xyz=xyz,
        atom_name=["CA"] * n,
        element=["C"] * n,
        residue_name=["GLY"] * n,
        residue_number=list(range(1, n_a + 1)) + list(range(1, n_b + 1)),
        chain_id=["A"] * n_a + ["B"] * n_b,
    )


def with_a_loop(structure: Structure) -> Domain:
    """Give the first chain one folded domain holding one loop, and return that domain."""
    chain = structure.chains[0]
    domain = Domain(
        structure,
        Span(chain.span.start, chain.span.stop),
        DomainKind.FOLDED,
        loops=(Span(3, 6, n_anchor=2, c_anchor=6),),
    )
    chain.domains = [domain]
    return domain


class TestCopiesShareNoMutableState:
    """A copy of a structure must not share a domain's ``rebuilt_loops`` set with its source.

    ``dataclasses.replace`` copies references, so every copy held the *same* set. In a
    multi-model ``rebuild`` each model works on a copy of one base structure: model 1 marking a
    loop rebuilt marked it in the base and in every later model, so a loop that then failed in
    model 2 was still stripped to a backbone and labelled as DODO's work.
    """

    def test_copy_gives_each_domain_its_own_set(self, structure: Structure) -> None:
        original = with_a_loop(structure)
        clone = structure.copy().chains[0].domains[0]
        assert clone.rebuilt_loops is not original.rebuilt_loops

    def test_marking_a_loop_in_a_copy_does_not_reach_the_original(
        self, structure: Structure
    ) -> None:
        original = with_a_loop(structure)
        clone = structure.copy().chains[0].domains[0]
        clone.rebuilt_loops.add(0)
        assert original.rebuilt_loops == set()
        assert original.generated_spans() == (), "the original generated nothing"
        assert clone.generated_spans() == (Span(3, 6, n_anchor=2, c_anchor=6),)

    def test_marking_a_loop_in_the_original_does_not_reach_an_earlier_copy(
        self, structure: Structure
    ) -> None:
        original = with_a_loop(structure)
        clone = structure.copy().chains[0].domains[0]
        original.rebuilt_loops.add(0)
        assert clone.rebuilt_loops == set()

    def test_a_copy_keeps_what_was_already_marked(self, structure: Structure) -> None:
        """Independent, not emptied: the state at the time of the copy travels with it."""
        original = with_a_loop(structure)
        original.rebuilt_loops.add(0)
        assert structure.copy().chains[0].domains[0].rebuilt_loops == {0}

    def test_select_atoms_gives_each_domain_its_own_set(self, structure: Structure) -> None:
        original = with_a_loop(structure)
        kept = structure.select_atoms(np.ones(structure.n_atoms, dtype=bool))
        selected = kept.chains[0].domains[0]
        assert selected.rebuilt_loops is not original.rebuilt_loops
        selected.rebuilt_loops.add(0)
        assert original.rebuilt_loops == set()


class TestSelectResiduesKeepsAnchorsInTheirChain:
    """Dropping residues must never hand a region an anchor in another chain.

    An anchor is the fixed residue a region is built from. Residue indices run on across
    chains, so "the residue before this one" at the start of a chain is the last residue of the
    chain before it -- which the region is not bonded to.
    """

    def test_idr_left_at_its_chain_start_becomes_terminal(self) -> None:
        s = two_chains(8, 10)
        s.chains[0].domains = [Domain(s, Span(0, 8), DomainKind.FOLDED)]
        s.chains[1].domains = [
            Domain(s, Span(8, 11), DomainKind.FOLDED),
            Domain(s, Span(11, 15, n_anchor=10, c_anchor=15), DomainKind.IDR),
            Domain(s, Span(15, 18), DomainKind.FOLDED),
        ]
        keep = np.ones(s.n_residues, dtype=bool)
        keep[8:11] = False  # everything N-terminal of the IDR in ITS chain

        kept = s.select_residues(keep)

        chain_b = kept.chains[1]
        idr = chain_b.domains[0]
        assert idr.kind is DomainKind.IDR
        assert idr.span.start == chain_b.span.start == 8
        assert idr.span.n_anchor is None, "index 7 is chain A's last residue, not an anchor"
        assert idr.span.c_anchor == 12
        assert idr.span.is_terminal

    def test_idr_left_at_its_chain_end_becomes_terminal(self) -> None:
        s = two_chains(8, 10)
        s.chains[0].domains = [
            Domain(s, Span(0, 3), DomainKind.FOLDED),
            Domain(s, Span(3, 6, n_anchor=2, c_anchor=6), DomainKind.IDR),
            Domain(s, Span(6, 8), DomainKind.FOLDED),
        ]
        s.chains[1].domains = [Domain(s, Span(8, 18), DomainKind.FOLDED)]
        keep = np.ones(s.n_residues, dtype=bool)
        keep[6:8] = False  # everything C-terminal of the IDR in chain A

        kept = s.select_residues(keep)

        idr = kept.chains[0].domains[1]
        assert idr.span.n_anchor == 2
        assert idr.span.c_anchor is None, "index 6 is now chain B's first residue"

    def test_loop_anchor_stays_in_its_chain(self) -> None:
        s = two_chains(8, 12)
        s.chains[0].domains = [Domain(s, Span(0, 8), DomainKind.FOLDED)]
        s.chains[1].domains = [
            Domain(
                s,
                Span(8, 20),
                DomainKind.FOLDED,
                loops=(Span(10, 14, n_anchor=9, c_anchor=14),),
            )
        ]
        keep = np.ones(s.n_residues, dtype=bool)
        keep[8:10] = False  # the loop now starts its chain

        loop = s.select_residues(keep).chains[1].domains[0].loops[0]

        assert loop.n_anchor is None
        assert loop.c_anchor == 12

    def test_an_anchor_dropped_inside_the_chain_still_moves_to_its_neighbour(self) -> None:
        """The behaviour that was right must stay: the nearest survivor in the SAME chain."""
        s = two_chains(8, 10)
        s.chains[0].domains = [
            Domain(s, Span(0, 3), DomainKind.FOLDED),
            Domain(s, Span(3, 6, n_anchor=2, c_anchor=6), DomainKind.IDR),
            Domain(s, Span(6, 8), DomainKind.FOLDED),
        ]
        s.chains[1].domains = [Domain(s, Span(8, 18), DomainKind.FOLDED)]
        keep = np.ones(s.n_residues, dtype=bool)
        keep[2] = False  # the IDR's own N anchor

        idr = s.select_residues(keep).chains[0].domains[1]

        assert (idr.span.start, idr.span.stop) == (2, 5)
        assert idr.span.n_anchor == 1
        assert idr.span.c_anchor == 5


class TestClashMaskRespectsChainBoundaries:
    def test_neighbouring_index_in_another_chain_is_not_exempt(self) -> None:
        """Chain B's first residue sitting on chain A's last is a clash, not a bonded pair."""
        s = two_chains(6, 6)
        query = s.ca_xyz[[5]] + np.array([1.0, 0.0, 0.0])  # 1 A from A's last alpha carbon
        chain_a = np.zeros(s.n_atoms, dtype=bool)
        chain_a[:6] = True

        clashing = s.clash_mask(
            query, query_residue_index=[6], obstacle_atom_mask=chain_a, exclude_within=2
        )

        assert clashing.tolist() == [True]

    def test_neighbouring_index_in_the_same_chain_is_still_exempt(self) -> None:
        s = two_chains(6, 6)
        query = s.ca_xyz[[4]] + np.array([1.0, 0.0, 0.0])
        chain_a = np.zeros(s.n_atoms, dtype=bool)
        chain_a[:6] = True

        clashing = s.clash_mask(
            query, query_residue_index=[5], obstacle_atom_mask=chain_a, exclude_within=2
        )

        assert clashing.tolist() == [False]

    def test_a_residue_index_outside_the_structure_is_rejected(self, structure: Structure) -> None:
        with pytest.raises(GeometryError, match="must name residues of this structure"):
            structure.clash_mask(np.zeros((1, 3)), query_residue_index=[structure.n_residues])


class TestIdentifiersAreNeverSilentlyClipped:
    """numpy clips a string to its dtype without a word; ``from_atom_records`` must not."""

    @staticmethod
    def build(**overrides: object) -> Structure:
        fields: dict[str, object] = {
            "xyz": np.zeros((4, 3)),
            "atom_name": ["CA"] * 4,
            "element": ["C"] * 4,
            "residue_name": ["ALA"] * 4,
            "residue_number": [1, 2, 3, 4],
            "chain_id": ["A"] * 4,
        }
        fields.update(overrides)
        return Structure.from_atom_records(**fields)  # type: ignore[arg-type]

    def test_chain_ids_sharing_their_first_four_characters_stay_two_chains(self) -> None:
        """'AAAAA' and 'AAAAB' used to be stored as 'AAAA' twice, which merged the chains."""
        s = self.build(chain_id=["AAAAA", "AAAAA", "AAAAB", "AAAAB"])
        assert [(c.chain_id, len(c)) for c in s.chains] == [("AAAAA", 2), ("AAAAB", 2)]
        assert s.chain_index.tolist() == [0, 0, 1, 1]
        assert s.notes == []

    def test_a_long_chain_id_is_kept_whole(self) -> None:
        s = self.build(chain_id=["Nup98_copy_17"] * 4)
        assert [c.chain_id for c in s.chains] == ["Nup98_copy_17"]

    def test_a_clipped_residue_name_is_noted(self) -> None:
        """'GLYX' stored as 'GLY' reads as a different, real residue; say that it happened."""
        s = self.build(residue_name=["GLYX", "ALA", "ALA", "ALA"])
        assert s.residue_name.tolist() == ["GLY", "ALA", "ALA", "ALA"]
        notes = [note for note in s.notes if "residue name" in note]
        assert len(notes) == 1
        assert "GLYX->GLY" in notes[0]

    def test_a_clipped_atom_name_is_noted(self) -> None:
        s = self.build(atom_name=["CA", "CA", "CA", "CA_ALT"])
        assert s.atom_name.tolist() == ["CA", "CA", "CA", "CA_A"]
        assert any("atom name" in note and "CA_ALT->CA_A" in note for note in s.notes)

    def test_a_clipped_element_is_noted(self) -> None:
        s = self.build(element=["C", "C", "C", "CAL"])
        assert s.element.tolist() == ["C", "C", "C", "CA"]
        assert any("element" in note and "CAL->CA" in note for note in s.notes)

    def test_insertion_codes_differing_past_the_first_character_stay_two_residues(self) -> None:
        """Clipped to one character both read 'A'; decided before clipping they are two."""
        s = self.build(
            residue_number=[10, 10, 10, 10],
            insertion_code=["AB", "AB", "AC", "AC"],
        )
        assert s.n_residues == 2
        assert any("insertion code" in note for note in s.notes)

    def test_values_that_fit_produce_no_note(self) -> None:
        s = self.build(
            atom_name=["N", "CA", "C", "OXT"],
            element=["N", "C", "C", "O"],
            residue_name=["ALA"] * 4,
            residue_number=[1, 1, 1, 1],
            insertion_code=["A"] * 4,
            chain_id=["AAAA"] * 4,
        )
        assert s.notes == []
        assert s.atom_name.dtype == np.dtype("<U4")
        assert s.element.dtype == np.dtype("<U2")
        assert s.residue_name.dtype == np.dtype("<U3")
        assert s.insertion_code.dtype == np.dtype("<U1")

    def test_arrays_are_accepted_as_well_as_lists(self) -> None:
        s = self.build(
            atom_name=np.array(["CA"] * 4),
            element=np.array(["C"] * 4),
            residue_name=np.array(["ALA"] * 4),
            residue_number=np.array([1, 2, 3, 4]),
            chain_id=np.array(["A"] * 4),
            b_factor=np.array([1.0, 2.0, 3.0, 4.0]),
            occupancy=np.ones(4),
        )
        assert s.n_residues == 4
        assert s.b_factor.tolist() == [1.0, 2.0, 3.0, 4.0]


class TestRepeatedIdentifierScan:
    def test_repeats_are_reported_once_each_in_first_repeat_order(self) -> None:
        """The note names each repeated identifier once, in the order it first repeated."""
        numbers = [1, 2, 3, 2, 1, 2, 3]
        s = Structure.from_atom_records(
            xyz=np.zeros((7, 3)),
            atom_name=["CA"] * 7,
            element=["C"] * 7,
            residue_name=["ALA"] * 7,
            residue_number=numbers,
            chain_id=["A"] * 7,
        )
        note = next(note for note in s.notes if "more than one run" in note)
        assert note.startswith("3 residue identifier(s)")
        assert "(A:2, A:1, A:3)" in note

    def test_many_repeated_identifiers_do_not_cost_quadratic_time(self) -> None:
        """40,000 repeated residues: a list scan makes 800 million comparisons, a set none.

        Bounded by a generous wall-clock ceiling -- measured on one machine, the list version
        took 6.45 s for this and the set version 0.034 s -- so the test fails on the quadratic
        form, by a factor of four, without being a benchmark of the linear one.
        """
        import time

        n = 40_000
        numbers = list(range(n)) * 2
        started = time.perf_counter()
        s = Structure.from_atom_records(
            xyz=np.zeros((2 * n, 3)),
            atom_name=["CA"] * (2 * n),
            element=["C"] * (2 * n),
            residue_name=["ALA"] * (2 * n),
            residue_number=numbers,
            chain_id=["A"] * (2 * n),
        )
        elapsed = time.perf_counter() - started
        assert any(note.startswith(f"{n} residue identifier(s)") for note in s.notes)
        assert elapsed < 1.5, f"from_atom_records took {elapsed:.2f} s on {n} repeated residues"


class TestSequencesAreSlicedBeforeTheyAreBuilt:
    def test_chain_and_domain_sequences_match_the_structure_sequence(self) -> None:
        s = Structure.from_atom_records(
            xyz=np.zeros((7, 3)),
            atom_name=["CA"] * 7,
            element=["C"] * 7,
            residue_name=["MET", "GLY", "MSE", "ALA", "TRP", "XYZ", "LYS"],
            residue_number=[1, 2, 3, 1, 2, 3, 4],
            chain_id=["A"] * 3 + ["B"] * 4,
        )
        whole = s.sequence
        assert whole == "MGMAWXK"
        assert [chain.sequence for chain in s.chains] == ["MGM", "AWXK"]
        for start in range(s.n_residues):
            for stop in range(start, s.n_residues + 1):
                domain = Domain(s, Span(start, stop), DomainKind.IDR)
                assert domain.sequence == whole[start:stop]

    def test_a_domain_sequence_does_not_read_the_whole_structure(self) -> None:
        """A domain's sequence must cost the domain, not the structure.

        Counted, not timed: residue names are wrapped so every name that gets converted is
        tallied, and a 5-residue domain of a 400-residue structure must convert 5.
        """
        s = make_structure(400, all_atom=False)
        domain = Domain(s, Span(100, 105), DomainKind.IDR)
        chain = s.chains[0]
        converted: list[int] = []

        class Counting(np.ndarray):
            def __iter__(self):  # type: ignore[no-untyped-def]
                converted.append(self.shape[0])
                return super().__iter__()

        s.residue_name = s.residue_name.view(Counting)

        assert domain.sequence == "AAAAA"
        assert converted == [5]
        converted.clear()
        assert chain.sequence == "A" * 400
        assert converted == [400]


def _all_dodo_errors() -> list[type]:
    """Every DodoError subclass defined anywhere in the package, by importing all of it."""
    import importlib
    import pkgutil

    import dodo
    from dodo.exceptions import DodoError

    for module in pkgutil.walk_packages(dodo.__path__, "dodo."):
        try:
            importlib.import_module(module.name)
        except ImportError:  # an optional dependency; its exceptions cannot be raised either
            continue

    found: dict[str, type] = {}

    def collect(cls: type) -> None:
        for sub in cls.__subclasses__():
            found[f"{sub.__module__}.{sub.__qualname__}"] = sub
            collect(sub)

    collect(DodoError)
    return [found[name] for name in sorted(found)]


def _an_instance(cls: type) -> BaseException:
    """Build one instance of an exception class, exercising its own constructor arguments."""
    from dodo import exceptions as E

    special = {
        E.MalformedRecordError: lambda: E.MalformedRecordError("bad field", 12, "ATOM  ..."),
        E.UnsatisfiableTargetError: lambda: E.UnsatisfiableTargetError(
            "too far", target=10.0, achievable=5.0
        ),
        E.ExhaustedAttemptsError: lambda: E.ExhaustedAttemptsError("gave up", attempts=7),
        E.MissingDependencyError: lambda: E.MissingDependencyError(
            "xtclib", "Reading XTC trajectories", extra="xtc"
        ),
    }
    if cls in special:
        return special[cls]()
    return cls("something went wrong")  # type: ignore[no-any-return]


class TestExceptionsSurviveAProcessBoundary:
    """Every DodoError must pickle and unpickle, because that is how one leaves a worker.

    ``add-backbone`` builds frames in a process pool, and an exception raised in a worker
    reaches the caller by pickle. One that cannot be rebuilt arrives as a broken pool and a
    misleading "workers could not start" instead of as itself.
    """

    @pytest.mark.parametrize("cls", _all_dodo_errors(), ids=lambda cls: cls.__name__)
    def test_round_trip_keeps_type_message_and_attributes(self, cls: type) -> None:
        import pickle

        original = _an_instance(cls)
        restored = pickle.loads(pickle.dumps(original))
        assert type(restored) is cls
        assert str(restored) == str(original)
        assert restored.args == original.args
        assert vars(restored) == vars(original)

    def test_the_list_of_exceptions_is_not_empty(self) -> None:
        """Guard the parametrisation: an empty list would make the test above pass vacuously."""
        names = {cls.__name__ for cls in _all_dodo_errors()}
        assert {"GeometryError", "MissingDependencyError", "StructureFileError"} <= names

    def test_missing_dependency_keeps_its_fields(self) -> None:
        import pickle

        from dodo.exceptions import MissingDependencyError

        original = MissingDependencyError("xtclib", "Reading XTC trajectories", extra="xtc")
        restored = pickle.loads(pickle.dumps(original))
        assert (restored.package, restored.purpose, restored.extra) == (
            "xtclib",
            "Reading XTC trajectories",
            "xtc",
        )
        assert "pip install 'idptools-dodo[xtc]'" in str(restored)


class TestUnsatisfiableTargetMessage:
    """The limit that was hit is named for what it is."""

    def test_a_target_beyond_the_limit_names_a_maximum(self) -> None:
        from dodo.exceptions import UnsatisfiableTargetError

        message = str(UnsatisfiableTargetError("too extended", target=100.0, achievable=38.1))
        assert "requested 100.0 A, maximum achievable 38.1 A" in message

    def test_a_target_below_the_limit_names_a_minimum(self) -> None:
        """A request that is too COMPACT hits a floor; calling it a maximum was wrong."""
        from dodo.exceptions import UnsatisfiableTargetError

        message = str(UnsatisfiableTargetError("too compact", target=1.0, achievable=5.0))
        assert "requested 1.0 A, minimum achievable 5.0 A" in message
        assert "maximum" not in message

    def test_no_numbers_no_suffix(self) -> None:
        from dodo.exceptions import UnsatisfiableTargetError

        assert str(UnsatisfiableTargetError("no numbers")) == "no numbers"


def protein_and_dna() -> Structure:
    """Build a three-residue peptide (chain A) beside three nucleotides (chain B)."""
    protein = [
        (name, res, "A", i + 1)
        for i, res in enumerate(["GLY", "SER", "ALA"])
        for name in ("N", "CA", "C", "O")
    ]
    dna = [
        (name, res, "B", i + 1)
        for i, res in enumerate(["DA", "DT", "DG"])
        for name in ("P", "O5'", "C5'", "N1")
    ]
    atoms = protein + dna
    xyz = np.zeros((len(atoms), 3))
    xyz[:, 0] = 1.5 * np.arange(len(atoms))
    return Structure.from_atom_records(
        xyz=xyz,
        atom_name=[a[0] for a in atoms],
        element=[a[0][0] for a in atoms],
        residue_name=[a[1] for a in atoms],
        residue_number=[a[3] for a in atoms],
        chain_id=[a[2] for a in atoms],
    )


class TestResiduesWithoutAnAlphaCarbon:
    """A chain with no alpha carbon anywhere is not a protein, and the error says so.

    The refusal used to read "3 residue(s) have no CA atom: DA1, DT2, DG3", which lists the
    symptom residue by residue without saying what the chain is or what to do about it.
    """

    def test_a_chain_with_none_is_named_and_called_not_protein(self) -> None:
        structure = protein_and_dna()
        with pytest.raises(EmptyStructureError) as raised:
            _ = structure.ca_xyz
        message = str(raised.value)
        assert message.startswith("Chain 'B' is not protein: none of its 3 residue(s)")
        assert "DA x1" in message and "DT x1" in message and "DG x1" in message
        assert "DNA, RNA or a lipid" in message
        assert "Chain 'A'" not in message, "the protein chain is not the problem"
        assert "have no CA atom" not in message, "no stray residues to report here"

    def test_it_says_what_to_do_and_what_it_says_works(self) -> None:
        """The message names a call. Run that call: the result must be usable."""
        import re

        structure = protein_and_dna()
        with pytest.raises(EmptyStructureError) as raised:
            _ = structure.ca_indices
        message = str(raised.value)
        assert "Remove the chain from the file" in message
        call = re.search(r"structure\.select_residues\((.+)\)\.$", message)
        assert call is not None, message

        protein_only = structure.select_residues(
            eval(call.group(1), {"structure": structure, "np": np})
        )

        assert [chain.chain_id for chain in protein_only.chains] == ["A"]
        assert protein_only.ca_xyz.shape == (3, 3)

    def test_several_non_protein_chains_are_all_named_and_all_removed_by_the_advice(self) -> None:
        import re

        base = protein_and_dna()
        chain_of_atom = base.chain_index[base.residue_index]
        ids = np.array(["B", "A", "C"])  # DNA, protein, DNA
        order = np.concatenate([np.flatnonzero(chain_of_atom == 1), np.arange(base.n_atoms)])
        structure = Structure.from_atom_records(
            xyz=base.xyz[order],
            atom_name=base.atom_name[order],
            element=base.element[order],
            residue_name=base.residue_name[base.residue_index[order]],
            residue_number=base.residue_number[base.residue_index[order]],
            chain_id=np.repeat(ids, [12, 12, 12]),
        )
        with pytest.raises(EmptyStructureError) as raised:
            _ = structure.ca_xyz
        message = str(raised.value)
        assert "Chain 'B' is not protein" in message and "Chain 'C' is not protein" in message
        call = re.search(r"structure\.select_residues\((.+)\)\.$", message)
        assert call is not None, message
        kept = structure.select_residues(eval(call.group(1), {"structure": structure, "np": np}))
        assert [chain.chain_id for chain in kept.chains] == ["A"]
        assert kept.ca_xyz.shape == (3, 3)

    def test_the_error_and_the_readers_note_say_the_same_thing(self) -> None:
        """Read from a file, the reader's note and the refusal open with the same sentence."""
        from dodo.io import parse_pdb_lines

        # ATOM records throughout, which is how RCSB writes a nucleic-acid chain. (DODO's own
        # writer would emit HETATM for them, and the reader drops non-polymer HETATM.)
        source = protein_and_dna()
        lines = []
        for atom in range(source.n_atoms):
            residue = int(source.residue_index[atom])
            chain = source.chains[int(source.chain_index[residue])].chain_id
            x, y, z = source.xyz[atom]
            number = int(source.residue_number[residue])
            lines.append(
                f"ATOM  {atom + 1:5d} {source.atom_name[atom]!s:<4} "
                f"{source.residue_name[residue]!s:>3} {chain}{number:4d}"
                f"    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {source.element[atom]!s:>2}"
            )
        structure = parse_pdb_lines(lines)
        assert [(c.chain_id, len(c)) for c in structure.chains] == [("A", 3), ("B", 3)]
        note = next(note for note in structure.notes if "is not protein" in note)
        with pytest.raises(EmptyStructureError) as raised:
            _ = structure.ca_xyz

        first_sentence = note.split(" DODO models")[0]
        assert first_sentence.startswith("Chain 'B' is not protein: none of its 3 residue(s)")
        assert first_sentence.endswith("as for DNA, RNA or a lipid.")
        assert str(raised.value).startswith(first_sentence)
        assert "DODO models polypeptides only -- one alpha carbon per residue --" in note
        assert "DODO models polypeptides only -- one alpha carbon per residue --" in str(
            raised.value
        )

    def test_a_structure_with_no_alpha_carbons_at_all_is_not_told_to_keep_its_protein(self) -> None:
        structure = protein_and_dna()
        dna_only = structure.select_residues(structure.chain_index == 1)
        with pytest.raises(EmptyStructureError) as raised:
            _ = dna_only.ca_xyz
        message = str(raised.value)
        assert "Chain 'B' is not protein" in message
        assert "No chain of this structure has alpha carbons at all." in message
        assert "select_residues" not in message

    def test_a_stray_residue_beside_a_non_protein_chain_is_reported_as_well(self) -> None:
        structure = protein_and_dna()
        keep = np.ones(structure.n_atoms, dtype=bool)
        keep[5] = False  # the CA of A:SER2
        assert str(structure.atom_name[5]) == "CA"
        with pytest.raises(EmptyStructureError) as raised:
            _ = structure.select_atoms(keep).ca_xyz
        message = str(raised.value)
        assert message.startswith("Chain 'B' is not protein")
        assert "In addition, 1 residue(s) have no CA atom: A:SER2." in message

    def test_a_single_residue_without_ca_in_a_protein_chain_keeps_the_plain_message(self) -> None:
        """An incomplete residue is not a non-protein chain, and is not described as one."""
        structure = make_structure(6)
        keep = structure.atom_name != "CA"
        keep |= structure.residue_index != 3
        with pytest.raises(EmptyStructureError) as raised:
            _ = structure.select_atoms(keep).ca_xyz
        assert str(raised.value) == (
            "1 residue(s) have no CA atom: ALA4. DODO needs an alpha carbon for every residue."
        )
        assert "protein" not in str(raised.value)

    def test_a_structure_without_chain_views_keeps_the_plain_message(self) -> None:
        structure = protein_and_dna()
        structure.chains = []
        with pytest.raises(
            EmptyStructureError, match=r"3 residue\(s\) have no CA atom: DA1, DT2, DG3"
        ):
            _ = structure.ca_xyz

    def test_alpha_carbons_everywhere_is_still_no_error(self) -> None:
        assert make_structure(5).ca_indices.tolist() == [1, 5, 9, 13, 17]
