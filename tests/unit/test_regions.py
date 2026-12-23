"""Tests for region identification.

The merge tests are the important ones. v1 and the first v2 attempt shared a block-merging
routine with two reproducible defects that between them could dissolve a real folded domain
or swallow a whole IDR, and both were masked by a noisy score -- so improving the metric is
what exposes them. Each has a named test here.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from dodo.constants import (
    CA_CONTACT_SCORE_THRESHOLD,
    CONTACT_SCORE_THRESHOLD,
    LOOP_CONTACT_CUTOFF,
    MIN_LOOP_LENGTH,
    PLDDT_DISORDER_THRESHOLD,
)
from dodo.exceptions import InvalidRegionError
from dodo.regions.contact import contact_profile, loop_contact_counts, smooth
from dodo.regions.identify import (
    Strategy,
    _absorb_short_gaps,
    assign_regions,
    assign_regions_from_spec,
    find_runs,
    merge_blocks,
)
from dodo.structure import DomainKind, Structure

from .test_structure import make_structure

# ---------------------------------------------------------------------------
# Block merging: the two v1 bugs
# ---------------------------------------------------------------------------


class TestMergeBlocks:
    def test_single_block_survives(self) -> None:
        """A lone candidate block must not vanish.

        v1 iterated ``range(0, len(bounds) - 1)``, whose body never executes for one block,
        so ``final_fds`` stayed empty and a protein with one clean folded domain came out
        classified as entirely disordered -- meaning its real domain was replaced by a
        random walk.
        """
        assert merge_blocks([(40, 100)], max_gap=25) == [(40, 100)]

    def test_gap_before_the_last_block_is_tested(self) -> None:
        """The final gap is not exempt from the merge test.

        v1 guarded with ``if fd_ind < len(bounds) - 2``, so the gap before the last block
        was never examined. These exact bounds collapsed to ``[(40, 433)]``: a 393-residue
        "folded domain" containing a 120-residue IDR that consequently never got rebuilt.
        """
        blocks = [(40, 100), (103, 163), (283, 433)]
        assert merge_blocks(blocks, max_gap=25) == [(40, 163), (283, 433)]

    @pytest.mark.parametrize(
        ("blocks", "expected"),
        [
            ([], []),
            ([(0, 10)], [(0, 10)]),
            ([(0, 10), (12, 20)], [(0, 20)]),
            ([(0, 10), (50, 60)], [(0, 10), (50, 60)]),
            ([(0, 5), (6, 10), (11, 15), (100, 110)], [(0, 15), (100, 110)]),
        ],
    )
    def test_every_cardinality(
        self, blocks: list[tuple[int, int]], expected: list[tuple[int, int]]
    ) -> None:
        """Zero, one and many blocks all behave. Both v1 bugs were cardinality bugs."""
        assert merge_blocks(blocks, max_gap=25) == expected

    def test_gap_exactly_at_the_threshold_merges(self) -> None:
        # 25 residues between blocks, max_gap 25: inclusive, so it merges.
        assert merge_blocks([(0, 10), (35, 45)], max_gap=25) == [(0, 45)]

    def test_gap_one_over_the_threshold_does_not(self) -> None:
        assert merge_blocks([(0, 10), (36, 46)], max_gap=25) == [(0, 10), (36, 46)]

    def test_overlapping_blocks_rejected(self) -> None:
        """Out-of-order input is a caller bug and must not be silently mangled."""
        with pytest.raises(InvalidRegionError, match="sorted and non-overlapping"):
            merge_blocks([(10, 20), (5, 15)], max_gap=25)

    def test_negative_gap_rejected(self) -> None:
        with pytest.raises(ValueError, match="non-negative"):
            merge_blocks([(0, 10)], max_gap=-1)


class TestFindRuns:
    @pytest.mark.parametrize(
        ("mask", "expected"),
        [
            ([], []),
            ([False, False], []),
            ([True, True, True], [(0, 3)]),
            ([False, True, True, False, True], [(1, 3), (4, 5)]),
            ([True, False, True], [(0, 1), (2, 3)]),
            ([True, True, False, True], [(0, 2), (3, 4)]),
        ],
    )
    def test_runs(self, mask: list[bool], expected: list[tuple[int, int]]) -> None:
        """Runs touching either array boundary are found correctly.

        The padding trick removes the boundary special cases that index-based
        implementations habitually get wrong.
        """
        assert find_runs(np.array(mask, dtype=bool)) == expected

    def test_min_length_filter(self) -> None:
        mask = np.array([True, False, True, True, True])
        assert find_runs(mask, min_length=2) == [(2, 5)]


# ---------------------------------------------------------------------------
# Contact scoring
# ---------------------------------------------------------------------------


class TestSmooth:
    def test_window_below_two_is_a_passthrough(self) -> None:
        values = np.array([1.0, 5.0, 2.0])
        assert np.array_equal(smooth(values, 1), values)

    def test_constant_input_is_unchanged(self) -> None:
        values = np.full(20, 3.0)
        assert np.allclose(smooth(values, 7), 3.0)

    def test_edges_are_not_dragged_toward_zero(self) -> None:
        """Edge handling shrinks the window rather than zero-padding.

        The first and last residues of a chain are exactly the terminal-IDR boundaries the
        package cares most about. Zero-padding would depress their scores and manufacture
        disorder that is not in the structure.
        """
        values = np.full(10, 4.0)
        result = smooth(values, 5)
        assert result[0] == pytest.approx(4.0)
        assert result[-1] == pytest.approx(4.0)

    def test_smoothing_reduces_variance(self) -> None:
        rng = np.random.default_rng(0)
        noisy = rng.normal(10.0, 3.0, size=200)
        assert smooth(noisy, 7).std() < noisy.std()

    def test_even_window_is_rounded_up_to_stay_centred(self) -> None:
        values = np.arange(11, dtype=float)
        # A centred average of a linear ramp returns the ramp itself.
        assert smooth(values, 4)[5] == pytest.approx(5.0)


class TestContactProfile:
    def test_counts_neighbouring_residues_not_atom_pairs(self) -> None:
        """The score counts residues via their alpha carbons, so composition cannot bias it.

        A raw atom-pair count scales with the residue's own atom count: measured on a real
        model, within one folded domain, glycine (4 heavy atoms) averaged 292 against a 480
        threshold while Trp/Phe/Tyr (12-14) averaged 943. Every residue has exactly one CA,
        so counting CAs removes the bias by construction.
        """
        structure = make_structure(12)
        profile = contact_profile(structure)
        assert profile.raw.shape == (12,)
        # A straight extended chain has few non-local contacts.
        assert np.all(profile.raw < 5.0)

    def test_score_is_invariant_to_side_chains(self) -> None:
        """The same structure, all-atom or CA-only, must score identically.

        An all-atom score is not comparable across inputs: measured on arf19, the CA-only
        form scored 0.26x the all-atom value, so one threshold could not serve both. DODO has
        to handle full AlphaFold models, experimental structures with unmodelled side chains,
        and its own partly-CA-only output, so invariance here is a correctness requirement,
        not a nicety.
        """
        all_atom = make_structure(30, all_atom=True)
        ca_only = make_structure(30, all_atom=False)
        assert np.allclose(contact_profile(all_atom).raw, contact_profile(ca_only).raw)

    def test_compact_scores_higher_than_extended(self) -> None:
        """The signal must actually distinguish packed from extended."""
        extended = make_structure(30, all_atom=False, spacing=3.8)
        compact = make_structure(30, all_atom=False, spacing=3.8)
        # Collapse the compact one into a tight 3D cluster.
        rng = np.random.default_rng(1)
        compact.xyz[:] = rng.normal(0.0, 4.0, size=compact.xyz.shape)
        assert contact_profile(compact).raw.mean() > contact_profile(extended).raw.mean()

    def test_empty_structure_is_handled(self) -> None:
        structure = make_structure(1, all_atom=False)
        profile = contact_profile(structure)
        assert len(profile) == 1

    def test_sequence_neighbours_are_excluded(self) -> None:
        """Sequence neighbours are in contact by covalent geometry, not by folding."""
        structure = make_structure(10, all_atom=False)
        with_exclusion = contact_profile(structure, exclude_within=2).raw.sum()
        without = contact_profile(structure, exclude_within=0).raw.sum()
        assert with_exclusion < without


class TestLoopContactCounts:
    def test_defaults_to_including_sequence_neighbours(self) -> None:
        """The loop measure keeps the offset the tuned threshold was calibrated against.

        Excluding sequence neighbours drops the folded-domain median from 7-8 to 4, at which
        point the tuned cutoff of 6 flags roughly three quarters of a real folded domain as
        loop -- handing genuine secondary structure to the rebuilder. Discrimination is
        identical either way; only the scale moves. So the default keeps the offset.
        """
        structure = make_structure(20, all_atom=False)
        default = loop_contact_counts(structure)
        excluded = loop_contact_counts(structure, exclude_within=2)
        assert default.sum() > excluded.sum()

    def test_extended_chain_has_only_sequence_neighbours(self) -> None:
        """A straight chain at 3.8 A spacing sees only i+-1 within 7 A.

        i+-2 sits at 7.6 A, just outside the 7 A loop radius -- which is a useful sanity
        check on the radius itself: it is tight enough that an extended backbone registers
        almost no packing.
        """
        structure = make_structure(20, all_atom=False, spacing=3.8)
        counts = loop_contact_counts(structure)
        assert counts[10] == 2, "interior residue sees only i-1 and i+1"
        assert counts[0] == 1, "terminal residue sees only i+1"

    def test_extended_chain_is_loop_like(self) -> None:
        structure = make_structure(20, all_atom=False, spacing=3.8)
        counts = loop_contact_counts(structure)
        assert np.all(counts < LOOP_CONTACT_CUTOFF)


# ---------------------------------------------------------------------------
# Assignment
# ---------------------------------------------------------------------------


#: Phenylalanine's heavy atoms, in PDB order. Used to give the all-atom fixture real side
#: chains: :data:`~dodo.constants.CONTACT_SCORE_THRESHOLD` counts all-atom PAIRS within 8 A, so
#: a backbone-only structure cannot reach it however tightly it is packed -- and a structure
#: with no atom outside N/CA/C/O is CA-only as far as strategy selection is concerned, which is
#: the distinction :meth:`TestAssignRegions.test_auto_picks_density_for_all_atom_input` turns on.
PHE_ATOMS = ("N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ")


def _atom_shell(n_atoms: int, radius: float = 1.5) -> np.ndarray:
    """``n_atoms`` offsets spread evenly over a sphere of ``radius``, deterministically.

    A Fibonacci lattice. The point is only that a residue's non-CA atoms do not sit on top of
    each other or all in one direction, so that pair counts in the fixture's cores behave like
    a packed core's rather than like a line of beads.
    """
    index = np.arange(n_atoms)
    z = 1.0 - 2.0 * (index + 0.5) / n_atoms
    ring = np.sqrt(np.maximum(1.0 - z * z, 0.0))
    phi = np.pi * (3.0 - np.sqrt(5.0)) * index
    return radius * np.stack([ring * np.cos(phi), ring * np.sin(phi), z], axis=1)


def make_two_domain_structure(
    fd1: int = 40,
    idr: int = 60,
    fd2: int = 40,
    *,
    seed: int = 0,
    all_atom: bool = False,
    first_residue_number: int = 1,
) -> Structure:
    """Build a structure with two compact blobs joined by an extended linker.

    Built geometrically rather than mocked, so the whole scoring path is exercised.

    With ``all_atom`` every residue carries phenylalanine's eleven heavy atoms instead of a
    lone CA, on the same alpha-carbon layout. That is what the density strategy needs to be
    exercised at all: it counts all-atom pairs against a threshold tuned on packed cores.

    ``first_residue_number`` shifts the author numbering the way a crystal structure does,
    which is what separates a real residue number from a positional index.
    """
    rng = np.random.default_rng(seed)
    coords = []
    # First compact domain: a tight cluster.
    coords.extend(rng.normal(0.0, 5.0, size=(fd1, 3)))
    # Extended linker marching away along +x.
    start = np.array([40.0, 0.0, 0.0])
    coords.extend(start + np.arange(idr)[:, None] * np.array([3.8, 0.0, 0.0]))
    # Second compact domain, far away.
    centre = start + np.array([idr * 3.8 + 40.0, 0.0, 0.0])
    coords.extend(centre + rng.normal(0.0, 5.0, size=(fd2, 3)))

    ca_xyz = np.array(coords)
    n = fd1 + idr + fd2
    per_residue_b = [90.0] * fd1 + [30.0] * idr + [90.0] * fd2

    if not all_atom:
        return Structure.from_atom_records(
            xyz=ca_xyz,
            atom_name=["CA"] * n,
            element=["C"] * n,
            residue_name=["ALA"] * n,
            residue_number=list(range(first_residue_number, first_residue_number + n)),
            chain_id=["A"] * n,
            b_factor=per_residue_b,
            source="synthetic-two-domain",
        )

    offsets = np.zeros((len(PHE_ATOMS), 3))
    offsets[[i for i, name in enumerate(PHE_ATOMS) if name != "CA"]] = _atom_shell(
        len(PHE_ATOMS) - 1
    )
    elements = ["N" if name[0] == "N" else "O" if name[0] == "O" else "C" for name in PHE_ATOMS]
    return Structure.from_atom_records(
        xyz=(ca_xyz[:, None, :] + offsets[None, :, :]).reshape(-1, 3),
        atom_name=list(PHE_ATOMS) * n,
        element=elements * n,
        residue_name=["PHE"] * (n * len(PHE_ATOMS)),
        residue_number=[
            i for i in range(first_residue_number, first_residue_number + n) for _ in PHE_ATOMS
        ],
        chain_id=["A"] * (n * len(PHE_ATOMS)),
        b_factor=[b for b in per_residue_b for _ in PHE_ATOMS],
        source="synthetic-two-domain-all-atom",
    )


class TestAssignRegions:
    def test_finds_two_domains_and_a_linker(self) -> None:
        structure = make_two_domain_structure()
        assignment = assign_regions(structure, strategy=Strategy.CONTACT)[0]
        assert assignment.n_folded == 2
        assert assignment.n_idrs == 1
        kinds = [d.kind for d in assignment.domains]
        assert kinds == [DomainKind.FOLDED, DomainKind.IDR, DomainKind.FOLDED]

    def test_plddt_strategy_uses_b_factors(self) -> None:
        """Explicitly requested pLDDT still works -- and asking by name is now the only route.

        AUTO never selects it (see the two tests below), so this is the whole of pLDDT's
        remaining route into a build and it has to keep working: the fixture's B-factor column
        is 90 over the domains and 30 over the linker, and thresholding it at
        PLDDT_DISORDER_THRESHOLD must recover both domains.
        """
        structure = make_two_domain_structure()
        assignment = assign_regions(structure, strategy=Strategy.PLDDT)[0]
        assert assignment.strategy is Strategy.PLDDT
        assert assignment.threshold == PLDDT_DISORDER_THRESHOLD
        assert assignment.n_folded == 2

    def test_auto_picks_density_for_all_atom_input(self) -> None:
        """AUTO resolves to the author's density metric when there are side chains to count.

        This replaces an assertion that AUTO prefers pLDDT when the B-factor column looks like
        pLDDT. That preference is reversed: DENSITY -- all-atom pairs within
        CONTACT_RADIUS against CONTACT_SCORE_THRESHOLD -- is the metric DODO was built and
        validated on, and the author reports it outperforms sequence-based disorder predictors,
        so it is the default and pLDDT is an explicit opt-in.

        The fixture's B-factor column still reads exactly like pLDDT (90 over the domains, 30
        over the linker), which is the point: that is no longer evidence for anything.
        """
        structure = make_two_domain_structure(all_atom=True)
        assert structure.b_factor.max() <= 100.0  # premise: still looks like pLDDT
        assignment = assign_regions(structure, strategy=Strategy.AUTO)[0]
        assert assignment.strategy is Strategy.DENSITY
        assert assignment.threshold == CONTACT_SCORE_THRESHOLD
        # Deliberately NOT noted. Density on all-atom input is the expected, validated path that
        # almost every run takes, and announcing it every time trained people to skip the notes --
        # so the note now fires only when auto does something surprising, which is the CA-only
        # fallback to `contact`. Pinned here so it does not creep back.
        assert not any("auto-selected" in note for note in assignment.notes)
        # Resolved to it *and* it works: the density metric draws the two domains and the
        # linker, with the scored profile either side of its own threshold.
        assert [d.kind for d in assignment.domains] == [
            DomainKind.FOLDED,
            DomainKind.IDR,
            DomainKind.FOLDED,
        ]
        idr = next(d for d in assignment.domains if d.kind is DomainKind.IDR)
        assert assignment.score[idr.span.slice].max() < CONTACT_SCORE_THRESHOLD

    def test_auto_picks_contact_for_ca_only_input_and_never_plddt(self) -> None:
        """AUTO falls back to the CA-only score on CA-only input -- not to pLDDT.

        A pair count is not comparable to CONTACT_SCORE_THRESHOLD once the side chains that
        produced those pairs are missing (measured: the same structure stripped to CA-only
        scores 0.26x), so the density metric is not applicable here. The alternative is the
        composition-free CA neighbour count, thresholded at CA_CONTACT_SCORE_THRESHOLD -- not
        pLDDT, however pLDDT-shaped the B-factor column looks.

        "Never pLDDT" is asserted so that it cannot pass by coincidence: the B-factor column is
        INVERTED, confident over the linker and unconfident over the two blobs. Read as pLDDT
        that column calls the linker the folded domain, which is the opposite of the truth and
        of what the geometry says -- so if AUTO were still consulting it, the answer here would
        differ, and it does not.
        """
        structure = make_two_domain_structure()
        structure.b_factor[:] = np.where(structure.b_factor > 50.0, 30.0, 90.0)
        assert structure.b_factor.max() <= 100.0  # premise: still shaped like pLDDT

        misled = assign_regions(structure, strategy=Strategy.PLDDT)[0]
        assert misled.n_folded == 1  # premise: the column, if read, says something else

        assignment = assign_regions(structure, strategy=Strategy.AUTO)[0]
        assert assignment.strategy is Strategy.CONTACT
        assert assignment.threshold == CA_CONTACT_SCORE_THRESHOLD
        # This one IS noted, and it is the only auto case that is. Falling back to `contact`
        # means the validated density threshold could not be applied, which changes where the
        # boundaries land, so a reader needs to know. Contrast
        # :meth:`test_auto_picks_density_for_all_atom_input`, where the note would be noise.
        assert any("auto-selected" in note for note in assignment.notes)
        assert any("no side chains" in note for note in assignment.notes)
        assert assignment.n_folded == 2
        assert [d.kind for d in assignment.domains] == [
            DomainKind.FOLDED,
            DomainKind.IDR,
            DomainKind.FOLDED,
        ]

    def test_auto_picks_contact_when_b_factors_are_crystallographic(self) -> None:
        structure = make_two_domain_structure()
        # Crystallographic B-factors: a plausible range that never approaches 100.
        structure.b_factor[:] = np.linspace(8.0, 45.0, structure.n_residues)
        assignment = assign_regions(structure, strategy=Strategy.AUTO)[0]
        assert assignment.strategy is Strategy.CONTACT

    def test_auto_does_not_claim_plddt_for_a_constant_column(self) -> None:
        """A constant B-factor column carries no information and must not be read as pLDDT."""
        structure = make_two_domain_structure()
        structure.b_factor[:] = 0.0
        assert assign_regions(structure, strategy=Strategy.AUTO)[0].strategy is Strategy.CONTACT

    def test_domains_tile_the_chain_without_gaps(self) -> None:
        structure = make_two_domain_structure()
        assign_regions(structure, strategy=Strategy.CONTACT)
        chain = structure.chains[0]
        chain.validate_domains()  # raises on any gap or overlap
        covered = sum(len(d) for d in chain.domains)
        assert covered == structure.n_residues

    def test_idr_anchors_point_at_the_flanking_residues(self) -> None:
        """An IDR's anchors are the neighbouring fixed residues, outside its own span."""
        structure = make_two_domain_structure()
        assignment = assign_regions(structure, strategy=Strategy.CONTACT)[0]
        idr = next(d for d in assignment.domains if d.kind is DomainKind.IDR)
        assert idr.span.n_anchor == idr.span.start - 1
        assert idr.span.c_anchor == idr.span.stop
        assert not idr.span.is_terminal

    def test_terminal_idr_has_one_free_end(self) -> None:
        structure = make_two_domain_structure(fd1=0, idr=40, fd2=40)
        assignment = assign_regions(structure, strategy=Strategy.CONTACT)[0]
        first = assignment.domains[0]
        if first.kind is DomainKind.IDR:
            assert first.span.n_anchor is None
            assert first.span.is_terminal

    def test_fully_disordered_chain_is_reported(self) -> None:
        structure = make_structure(60, all_atom=False, spacing=3.8)
        assignment = assign_regions(structure, strategy=Strategy.CONTACT)[0]
        assert assignment.fully_disordered
        assert any("no folded domain" in note for note in assignment.notes)
        # Still a valid tiling: one IDR covering everything.
        assert sum(len(d) for d in assignment.domains) == 60

    def test_short_interior_gap_never_becomes_an_idr(self) -> None:
        """A 2-residue gap between domains is not rebuilt.

        With the default knobs this is handled upstream, by the ``max_internal_gap`` merge
        (25 >= 2), rather than by short-gap absorption -- so no absorption note is expected
        here. The outcome is what matters: two residues do not become an IDR.
        """
        structure = make_two_domain_structure(fd1=40, idr=2, fd2=40)
        assignment = assign_regions(structure, strategy=Strategy.CONTACT)[0]
        assert assignment.n_idrs == 0
        assert assignment.n_folded == 1, "the two blocks merge across a 2-residue gap"

    def test_absorption_helper_handles_tails_and_interior_gaps(self) -> None:
        """Short-gap absorption, tested directly on the helper.

        Tested at the unit level rather than end to end because the path is genuinely hard
        to reach through real geometry: a 2-residue tail hanging off a domain is *in contact*
        with that domain, so scoring it folded is correct, and interior gaps are already
        merged upstream by ``max_internal_gap`` (25 >= ``min_idr_length`` 4). The helper still
        has to be right for callers who tighten ``max_internal_gap`` below
        ``min_idr_length``, and for genuinely distant terminal residues.
        """
        blocks, notes = _absorb_short_gaps(
            [(3, 40), (60, 100)],
            chain_start=0,
            chain_stop=102,
            min_idr_length=4,
            label=lambda i: str(i + 1),
        )
        # 3-residue N-terminal tail and 2-residue C-terminal tail both absorbed;
        # the 20-residue interior gap is left alone as a real IDR.
        assert blocks == [(0, 40), (60, 102)]
        assert any("N-terminal tail" in note for note in notes)
        assert any("C-terminal tail" in note for note in notes)
        assert not any("interior gap" in note for note in notes)

    def test_absorption_leaves_rebuildable_gaps_alone(self) -> None:
        blocks, notes = _absorb_short_gaps(
            [(0, 40), (60, 100)],
            chain_start=0,
            chain_stop=100,
            min_idr_length=4,
            label=lambda i: str(i + 1),
        )
        assert blocks == [(0, 40), (60, 100)]
        assert notes == []

    def test_rejected_short_folded_block_is_recorded(self) -> None:
        structure = make_two_domain_structure(fd1=40, idr=60, fd2=40)
        assignment = assign_regions(structure, strategy=Strategy.CONTACT, min_folded_length=200)[0]
        assert assignment.fully_disordered
        # One summary line for all rejected blocks, not one line each: a structure with a dozen
        # short folded-looking patches used to print a dozen near-identical notes.
        matching = [n for n in assignment.notes if "minimum for a folded domain" in n]
        assert len(matching) == 1, assignment.notes
        assert "treated as disordered" in matching[0]

    def test_describe_uses_the_files_own_numbering(self) -> None:
        """Display is the file's ``residue_number``; internals are 0-based positional."""
        structure = make_two_domain_structure()
        assignment = assign_regions(structure, strategy=Strategy.CONTACT)[0]
        assert assignment.describe().startswith("chain A: FD 1-")

    def test_describe_follows_an_offset_author_numbering(self) -> None:
        """The reported range is the file's numbering, not a positional index.

        describe() used to print ``span.start + 1``, so a structure numbered from
        anything but 1 was reported wrong -- and silently, because the string still
        looked plausible. Renumbering the same coordinates must move the output by
        exactly the offset.
        """
        offset = 19
        plain = assign_regions(make_two_domain_structure(), strategy=Strategy.CONTACT)[0]
        shifted = assign_regions(
            make_two_domain_structure(first_residue_number=1 + offset), strategy=Strategy.CONTACT
        )[0]

        # Identical coordinates, so identical positional spans: only the numbering moved.
        assert [(d.kind, d.span.start, d.span.stop) for d in shifted.domains] == [
            (d.kind, d.span.start, d.span.stop) for d in plain.domains
        ]
        assert plain.describe() == "chain A: FD 1-41; IDR 42-99; FD 100-140"
        assert shifted.describe() == "chain A: FD 20-60; IDR 61-118; FD 119-159"

    def test_describe_numbers_each_chain_from_its_own_numbering(self) -> None:
        """Chain B must not continue chain A's count.

        Both chains here are numbered 1..50, so both must report 1..50. The positional
        version reported chain B as 51-100, which is neither a PDB number nor a valid
        ``assign_regions_from_spec`` bound.
        """
        rng = np.random.default_rng(3)
        n_per = 50
        structure = Structure.from_atom_records(
            xyz=np.concatenate(
                [rng.normal(0.0, 5.0, (n_per, 3)), rng.normal(200.0, 5.0, (n_per, 3))]
            ),
            atom_name=["CA"] * 2 * n_per,
            element=["C"] * 2 * n_per,
            residue_name=["ALA"] * 2 * n_per,
            residue_number=list(range(1, n_per + 1)) * 2,
            chain_id=["A"] * n_per + ["B"] * n_per,
        )
        described = [a.describe() for a in assign_regions(structure, strategy=Strategy.CONTACT)]
        assert described == [f"chain A: FD 1-{n_per}", f"chain B: FD 1-{n_per}"]

    def test_describe_carries_insertion_codes(self) -> None:
        """``residue_number`` alone does not identify a residue when 10 and 10A coexist."""
        n = 6
        structure = Structure.from_atom_records(
            xyz=np.arange(n * 3, dtype=float).reshape(n, 3) * 4.0,
            atom_name=["CA"] * n,
            element=["C"] * n,
            residue_name=["ALA"] * n,
            residue_number=[10, 10, 10, 11, 12, 13],
            insertion_code=["", "A", "B", "", "", ""],
            chain_id=["A"] * n,
        )
        assignment = assign_regions(structure, strategy=Strategy.CONTACT)[0]
        assert assignment.describe() == "chain A: IDR 10-13"

        # The insertion-coded residue is reachable as an endpoint, not silently collapsed.
        assert structure.residue_id(1) == "10A"
        assert structure.residue_id(2) == "10B"

    def test_score_and_threshold_are_retained_for_audit(self) -> None:
        structure = make_two_domain_structure()
        assignment = assign_regions(structure, strategy=Strategy.CONTACT)[0]
        assert assignment.score.shape == (structure.n_residues,)
        assert assignment.folded_mask.shape == (structure.n_residues,)
        assert np.isfinite(assignment.threshold)

    def test_every_chain_of_a_multi_chain_structure_is_assigned(self) -> None:
        rng = np.random.default_rng(3)
        n_per = 50
        coords = np.concatenate(
            [rng.normal(0.0, 5.0, (n_per, 3)), rng.normal(200.0, 5.0, (n_per, 3))]
        )
        structure = Structure.from_atom_records(
            xyz=coords,
            atom_name=["CA"] * 2 * n_per,
            element=["C"] * 2 * n_per,
            residue_name=["ALA"] * 2 * n_per,
            residue_number=list(range(1, n_per + 1)) * 2,
            chain_id=["A"] * n_per + ["B"] * n_per,
        )
        assignments = assign_regions(structure, strategy=Strategy.CONTACT)
        assert [a.chain_id for a in assignments] == ["A", "B"]


class TestLoopDetection:
    def test_loops_are_strictly_interior(self) -> None:
        """A run touching a domain boundary is a tail, not an anchored loop."""
        structure = make_two_domain_structure()
        assign_regions(structure, strategy=Strategy.CONTACT)
        for domain in structure.domains:
            for loop in domain.loops:
                assert loop.start > domain.span.start
                assert loop.stop < domain.span.stop
                assert loop.span_anchors_present if hasattr(loop, "span_anchors_present") else True
                assert loop.n_anchor is not None
                assert loop.c_anchor is not None

    def test_min_loop_length_uses_inclusive_comparison(self) -> None:
        """``>=``, not ``>``.

        v1 compared with strict ``>``, so the effective minimum was 11 while the
        documentation said 10. The constant now means what it says.
        """
        assert MIN_LOOP_LENGTH == 10
        mask = np.array([False] * 5 + [True] * 10 + [False] * 5)
        assert find_runs(mask, min_length=MIN_LOOP_LENGTH) == [(5, 15)]


class TestManualSpec:
    def test_explicit_regions_are_used_verbatim(self) -> None:
        structure = make_structure(100, all_atom=False)
        assignments = assign_regions_from_spec(
            structure, {"A": [("folded", 1, 40), ("idr", 41, 70), ("folded", 71, 100)]}
        )
        assignment = assignments[0]
        assert [d.kind for d in assignment.domains] == [
            DomainKind.FOLDED,
            DomainKind.IDR,
            DomainKind.FOLDED,
        ]
        # Inclusive residue numbers in -> 0-based half-open positional spans internally.
        assert assignment.domains[0].span.start == 0
        assert assignment.domains[0].span.stop == 40
        assert assignment.domains[1].span.start == 40

    def test_unknown_chain_is_rejected(self) -> None:
        structure = make_structure(10, all_atom=False)
        with pytest.raises(InvalidRegionError, match="not in this structure"):
            assign_regions_from_spec(structure, {"Z": [("folded", 1, 10)]})

    def test_unknown_kind_is_rejected(self) -> None:
        structure = make_structure(10, all_atom=False)
        with pytest.raises(InvalidRegionError, match="Unknown region kind"):
            assign_regions_from_spec(structure, {"A": [("squishy", 1, 10)]})

    def test_out_of_range_is_rejected(self) -> None:
        """Now a "no such residue" error: bounds name residues, so 50 does not exist here."""
        structure = make_structure(10, all_atom=False)
        with pytest.raises(InvalidRegionError, match="has no residue '50'"):
            assign_regions_from_spec(structure, {"A": [("folded", 1, 50)]})

    def test_gap_in_the_spec_is_rejected(self) -> None:
        """All four of these were accepted silently by the pre-rewrite override path."""
        structure = make_structure(100, all_atom=False)
        with pytest.raises(InvalidRegionError, match="unassigned residues"):
            assign_regions_from_spec(structure, {"A": [("folded", 1, 40), ("folded", 61, 100)]})

    def test_overlap_in_the_spec_is_rejected(self) -> None:
        structure = make_structure(100, all_atom=False)
        with pytest.raises(InvalidRegionError, match="overlapping"):
            assign_regions_from_spec(structure, {"A": [("folded", 1, 60), ("folded", 40, 100)]})

    def test_bounds_are_the_files_residue_numbers(self) -> None:
        """Bounds name residues, not offsets from the chain start.

        They used to be a count from the chain start, so on a chain numbered from 20 the
        spec ``("idr", 1, 40)`` silently selected file residues 20-59 -- wrong residues, no
        error, and no way for the caller to tell.
        """
        structure = make_structure(100, all_atom=False, first_residue_number=20)
        assignment = assign_regions_from_spec(
            structure, {"A": [("idr", 20, 59), ("folded", 60, 119)]}
        )[0]

        assert assignment.describe() == "chain A: IDR 20-59; FD 60-119"
        # Resolved against the file's numbering, so the positional spans start at 0.
        assert (assignment.domains[0].span.start, assignment.domains[0].span.stop) == (0, 40)
        assert (assignment.domains[1].span.start, assignment.domains[1].span.stop) == (40, 100)

    def test_a_residue_the_chain_does_not_have_is_rejected(self) -> None:
        """The old code accepted any in-range offset; a residue number can simply not exist."""
        structure = make_structure(100, all_atom=False, first_residue_number=20)
        with pytest.raises(InvalidRegionError, match="has no residue '1'"):
            assign_regions_from_spec(structure, {"A": [("idr", 1, 40), ("folded", 41, 119)]})

    def test_each_chain_uses_its_own_numbering(self) -> None:
        """Two chains both numbered 1..50 take the same bounds, not 1-50 and 51-100."""
        rng = np.random.default_rng(3)
        n_per = 50
        structure = Structure.from_atom_records(
            xyz=np.concatenate(
                [rng.normal(0.0, 5.0, (n_per, 3)), rng.normal(200.0, 5.0, (n_per, 3))]
            ),
            atom_name=["CA"] * 2 * n_per,
            element=["C"] * 2 * n_per,
            residue_name=["ALA"] * 2 * n_per,
            residue_number=list(range(1, n_per + 1)) * 2,
            chain_id=["A"] * n_per + ["B"] * n_per,
        )
        spec = {
            "A": [("idr", 1, 10), ("folded", 11, 50)],
            "B": [("idr", 1, 10), ("folded", 11, 50)],
        }
        described = [a.describe() for a in assign_regions_from_spec(structure, spec)]
        assert described == ["chain A: IDR 1-10; FD 11-50", "chain B: IDR 1-10; FD 11-50"]
        # Chain B's domains must land in chain B's half of the structure.
        chain_b = structure.chains[1]
        assert all(d.span.start >= chain_b.span.start for d in chain_b.domains)

    def test_insertion_codes_are_addressable(self) -> None:
        """A residue number alone cannot name 10A, so bounds accept the label as a string."""
        n = 6
        structure = Structure.from_atom_records(
            xyz=np.arange(n * 3, dtype=float).reshape(n, 3) * 4.0,
            atom_name=["CA"] * n,
            element=["C"] * n,
            residue_name=["ALA"] * n,
            residue_number=[10, 10, 10, 11, 12, 13],
            insertion_code=["", "A", "B", "", "", ""],
            chain_id=["A"] * n,
        )
        assignment = assign_regions_from_spec(
            structure, {"A": [("idr", "10", "10B"), ("folded", 11, 13)]}
        )[0]
        assert assignment.describe() == "chain A: IDR 10-10B; FD 11-13"
        assert (assignment.domains[0].span.start, assignment.domains[0].span.stop) == (0, 3)

    def test_declared_loops_survive_the_round_trip(self) -> None:
        """A describe() -> spec -> describe() round trip used to silently drop loops.

        The spec had no syntax for a loop, so a folded domain's loop became ordinary folded
        interior and ``strategy="preset"`` would not rebuild it.
        """
        structure = make_two_domain_structure(fd1=40, idr=60, fd2=40)
        assignment = assign_regions_from_spec(
            structure,
            {"A": [("folded", 1, 40, [(10, 25)]), ("idr", 41, 100), ("folded", 101, 140)]},
        )[0]

        loops = assignment.domains[0].loops
        assert len(loops) == 1
        # Same contract the detector produces: half-open, and anchored on both sides.
        assert (loops[0].start, loops[0].stop) == (9, 25)
        assert (loops[0].n_anchor, loops[0].c_anchor) == (8, 25)
        assert "(loops: 10-25)" in assignment.describe()

    def test_a_loop_must_lie_strictly_inside_its_domain(self) -> None:
        """A loop is rebuilt between two fixed residues, so it needs one on each side."""
        structure = make_two_domain_structure(fd1=40, idr=60, fd2=40)
        with pytest.raises(InvalidRegionError, match="strictly inside"):
            assign_regions_from_spec(
                structure,
                {"A": [("folded", 1, 40, [(1, 25)]), ("idr", 41, 100), ("folded", 101, 140)]},
            )

    def test_an_idr_cannot_declare_loops(self) -> None:
        structure = make_two_domain_structure(fd1=40, idr=60, fd2=40)
        with pytest.raises(InvalidRegionError, match="only a folded domain"):
            assign_regions_from_spec(
                structure,
                {"A": [("folded", 1, 40), ("idr", 41, 100, [(50, 60)]), ("folded", 101, 140)]},
            )

    def test_overlapping_loops_are_rejected(self) -> None:
        structure = make_two_domain_structure(fd1=40, idr=60, fd2=40)
        with pytest.raises(InvalidRegionError, match="overlap"):
            assign_regions_from_spec(
                structure,
                {
                    "A": [
                        ("folded", 1, 40, [(5, 20), (15, 30)]),
                        ("idr", 41, 100),
                        ("folded", 101, 140),
                    ]
                },
            )

    def test_a_malformed_entry_says_what_the_forms_are(self) -> None:
        structure = make_structure(100, all_atom=False)
        with pytest.raises(InvalidRegionError, match="has 2 elements"):
            assign_regions_from_spec(structure, {"A": [("folded", 1)]})

    def test_reversed_bounds_are_rejected(self) -> None:
        structure = make_structure(100, all_atom=False)
        with pytest.raises(InvalidRegionError, match="ends before it starts"):
            assign_regions_from_spec(structure, {"A": [("folded", 100, 1)]})

    def test_a_spec_assignment_reports_no_evidence(self) -> None:
        """Nothing was measured, so score and threshold must not read as measurements."""
        structure = make_structure(100, all_atom=False)
        assignment = assign_regions_from_spec(
            structure, {"A": [("idr", 1, 40), ("folded", 41, 100)]}
        )[0]

        assert assignment.strategy is Strategy.PRESET
        assert np.isnan(assignment.threshold)
        assert np.isnan(assignment.score).all()
        # folded_mask, by contrast, is a fact about what the caller declared.
        assert int(assignment.folded_mask.sum()) == 60

    def test_tiling_errors_name_residues_the_caller_can_find(self) -> None:
        """The messages used to quote internal positional indices, which appear nowhere."""
        structure = make_structure(100, all_atom=False, first_residue_number=20)
        with pytest.raises(InvalidRegionError, match=r"unassigned residues 60-79"):
            assign_regions_from_spec(structure, {"A": [("folded", 20, 59), ("folded", 80, 119)]})


class TestWholeStructureScoringHappensOnce:
    """Burial is a whole-structure property, so it must be measured once, not once per chain.

    The comment in :func:`assign_regions` said "one structure-wide contact pass, reused across
    chains" while the code called ``density_profile(structure)`` from inside the per-chain loop,
    so an N-chain structure paid for N passes over every atom in it. Invisible on a single
    AlphaFold chain and quadratic on an assembly: measured on the 29-chain, 61,511-atom 6kn7,
    29 passes and 2.10 s against 0.08 s for the one pass it needs. On an 808-chain nuclear pore
    it was a wait of hours with no output, which is how it was found.
    """

    @staticmethod
    def _count_passes(structure, monkeypatch, strategy="auto") -> int:
        from dodo.regions import identify

        calls = [0]
        for name in ("density_profile", "contact_profile"):
            real = getattr(identify, name)

            def counted(structure, _real=real, **kwargs):
                calls[0] += 1
                return _real(structure, **kwargs)

            monkeypatch.setattr(identify, name, counted)
        identify.assign_regions(structure, strategy=strategy)
        return calls[0]

    def test_one_pass_however_many_chains(self, monkeypatch: pytest.MonkeyPatch) -> None:
        import dodo

        structure = dodo.read_structure(
            Path(__file__).resolve().parents[1] / "data" / "structures" / "6kn7.pdb"
        )
        assert len(structure.chains) > 20, "the fixture must have many chains to be a test at all"
        assert self._count_passes(structure, monkeypatch) == 1

    def test_a_single_chain_still_takes_one(self, monkeypatch: pytest.MonkeyPatch) -> None:
        import dodo

        structure = dodo.read_structure(
            Path(__file__).resolve().parents[1] / "data" / "structures" / "dnmt3a.pdb"
        )
        assert self._count_passes(structure, monkeypatch) == 1

    def test_the_assignment_is_unchanged_by_the_hoist(self) -> None:
        """Hoisting must not move a single boundary; it is the same function on the same input."""
        import dodo
        from dodo.regions.contact import density_profile
        from dodo.regions.identify import assign_regions

        path = Path(__file__).resolve().parents[1] / "data" / "structures" / "6kn7.pdb"
        structure = dodo.read_structure(path)
        assignments = assign_regions(structure)
        # Recompute each chain's mask straight from a fresh whole-structure profile and check the
        # folded/disordered call agrees residue for residue.
        profile = density_profile(dodo.read_structure(path))
        for assignment, chain in zip(assignments, structure.chains, strict=True):
            expected = profile.smoothed[chain.span.slice] >= CONTACT_SCORE_THRESHOLD
            assert np.array_equal(assignment.folded_mask, expected)


# ---------------------------------------------------------------------------
# Regressions from the December 2026 review: everything sequential stops at a chain boundary
# ---------------------------------------------------------------------------

_STRUCTURES = Path(__file__).resolve().parents[1] / "data" / "structures"


def _records(structure: Structure, chain_id: str) -> dict[str, object]:
    """One structure's atoms as flat ``from_atom_records`` arguments, under one chain id."""
    return {
        "xyz": structure.xyz.copy(),
        "atom_name": structure.atom_name.tolist(),
        "element": structure.element.tolist(),
        "residue_name": structure.residue_name[structure.residue_index].tolist(),
        "residue_number": structure.residue_number[structure.residue_index].tolist(),
        "chain_id": [chain_id] * structure.n_atoms,
        "b_factor": structure.b_factor[structure.residue_index].tolist(),
    }


def _joined(first: dict[str, object], second: dict[str, object]) -> Structure:
    """Two sets of records, one after the other, as one structure."""
    merged = {
        key: (
            np.vstack([first[key], second[key]])  # type: ignore[list-item]
            if key == "xyz"
            else [*first[key], *second[key]]  # type: ignore[misc]
        )
        for key in first
    }
    return Structure.from_atom_records(**merged)  # type: ignore[arg-type]


@pytest.fixture(scope="module")
def chain_and_far_neighbour() -> tuple[Structure, dict[str, object], dict[str, object]]:
    """dnmt3a alone, its records as chain A, and a copy as chain B 5000 A away."""
    import dodo

    alone = dodo.read_structure(_STRUCTURES / "dnmt3a.pdb")
    chain = _records(alone, "A")
    # A second, densely packed chain placed where no atom of it is within reach of the
    # first: it cannot change a single contact, only what sits next to chain A in the file.
    neighbour = _records(alone, "B")
    neighbour["xyz"] = alone.xyz + np.array([5000.0, 0.0, 0.0])
    return alone, chain, neighbour


class TestSmoothingStopsAtChainBoundaries:
    """A chain's scores must not depend on which chain happens to come next in the file.

    The profile was smoothed over the whole structure and sliced per chain afterwards, so the
    seven-residue window averaged a chain's last three residues with the next chain's first
    three. Measured: the terminus of dnmt3a scored 700.6 alone and 586.9 with an unrelated
    chain 5000 A away following it, and three chains of 6kn7 got different regions.
    """

    @pytest.mark.parametrize("profile_name", ["density_profile", "contact_profile"])
    @pytest.mark.parametrize("order", ["chain first", "chain second"])
    def test_scores_are_identical_alone_and_beside_a_far_chain(
        self,
        chain_and_far_neighbour: tuple[Structure, dict[str, object], dict[str, object]],
        profile_name: str,
        order: str,
    ) -> None:
        from dodo.regions import contact

        alone, chain, neighbour = chain_and_far_neighbour
        profile = getattr(contact, profile_name)
        if order == "chain first":
            both, position = _joined(chain, neighbour), 0
        else:
            both, position = _joined(neighbour, chain), 1
        span = both.chains[position].span

        expected = profile(alone)
        got = profile(both)

        # The premise: the far chain really changes no contact of this one.
        assert np.array_equal(got.raw[span.slice], expected.raw)
        assert np.array_equal(got.smoothed[span.slice], expected.smoothed)

    def test_region_call_is_identical_alone_and_beside_a_far_chain(
        self, chain_and_far_neighbour: tuple[Structure, dict[str, object], dict[str, object]]
    ) -> None:
        alone, chain, neighbour = chain_and_far_neighbour
        expected = assign_regions(alone)[0]
        for both, position in ((_joined(chain, neighbour), 0), (_joined(neighbour, chain), 1)):
            got = assign_regions(both)[position]
            assert got.describe().split(": ", 1)[1] == expected.describe().split(": ", 1)[1]
            assert np.array_equal(got.score, expected.score)
            assert got.notes == expected.notes

    @pytest.mark.parametrize("profile_name", ["density_profile", "contact_profile"])
    def test_identical_chains_of_a_dimer_get_identical_profiles(self, profile_name: str) -> None:
        """The two chains of dnmt3a_dimer have the same contacts, so the same scores.

        They used to differ at six residues -- the three either side of the A/B boundary --
        and chain A alone carried a note about its last residue being absorbed.
        """
        import dodo
        from dodo.regions import contact

        dimer = dodo.read_structure(_STRUCTURES / "dnmt3a_dimer.pdb")
        chain_a, chain_b = dimer.chains
        profile = getattr(contact, profile_name)(dimer)

        assert np.array_equal(profile.raw[chain_a.span.slice], profile.raw[chain_b.span.slice])
        assert np.array_equal(
            profile.smoothed[chain_a.span.slice], profile.smoothed[chain_b.span.slice]
        )

    def test_identical_chains_of_a_dimer_get_identical_regions_and_notes(self) -> None:
        import dodo

        dimer = dodo.read_structure(_STRUCTURES / "dnmt3a_dimer.pdb")
        first, second = assign_regions(dimer)
        assert first.describe().split(": ", 1)[1] == second.describe().split(": ", 1)[1]
        assert first.notes == second.notes

    def test_each_chain_is_smoothed_exactly_as_if_it_were_alone(self) -> None:
        """Chain by chain, the smoothed profile is ``smooth`` applied to that chain's raw one."""
        import dodo
        from dodo.constants import CONTACT_SCORE_SMOOTHING_WINDOW
        from dodo.regions.contact import density_profile

        structure = dodo.read_structure(_STRUCTURES / "6kn7.pdb")
        profile = density_profile(structure)
        for chain in structure.chains:
            expected = smooth(profile.raw[chain.span.slice], CONTACT_SCORE_SMOOTHING_WINDOW)
            assert np.array_equal(profile.smoothed[chain.span.slice], expected), chain.chain_id

    def test_the_three_6kn7_chains_that_depended_on_their_neighbours(self) -> None:
        """Pinned: the calls that changed when the window stopped crossing chain boundaries.

        Before the fix these read ``FD 11-284`` (Q and X) and
        ``IDR 41-44; FD 45-189; IDR 190-210`` (b). Chains Q and X had their first residues
        lifted over the threshold by the end of the chain before them; chain b had its last
        residues pulled under it by the start of the chain after, which dropped the seed that
        kept its C-terminal stretch inside the folded domain. Every other chain is unchanged.
        """
        import dodo

        structure = dodo.read_structure(_STRUCTURES / "6kn7.pdb")
        calls = {a.chain_id: a.describe().split(": ", 1)[1] for a in assign_regions(structure)}
        assert calls["Q"] == "IDR 11-14; FD 15-284"
        assert calls["X"] == "IDR 11-14; FD 15-284"
        assert calls["b"] == "IDR 41-44; FD 45-210"


class TestSequenceExclusionStopsAtChainBoundaries:
    def test_a_contact_across_a_chain_boundary_is_counted(self) -> None:
        """Chain B's first residues are not sequence neighbours of chain A's last.

        Two 6-residue chains laid end to end, 1 A apart at the join. With ``exclude_within=2``
        the residues either side of the join differ by 1 to 2 in index and used to be excluded
        as if bonded.
        """
        from dodo.regions.contact import ca_neighbour_counts

        spacing = 3.8
        first = np.array([[spacing * i, 0.0, 0.0] for i in range(6)])
        second = first + np.array([spacing * 5 + 1.0, 0.0, 0.0])
        structure = Structure.from_atom_records(
            xyz=np.vstack([first, second]),
            atom_name=["CA"] * 12,
            element=["C"] * 12,
            residue_name=["GLY"] * 12,
            residue_number=list(range(1, 7)) * 2,
            chain_id=["A"] * 6 + ["B"] * 6,
        )

        counts = ca_neighbour_counts(structure, radius=12.0, exclude_within=2)

        # By hand: within 12 A, more than 2 apart in the SAME chain, or anything in the other.
        assert counts.tolist() == [1, 1, 1, 2, 3, 4, 4, 3, 2, 1, 1, 1]

    def test_a_single_chain_is_unaffected(self) -> None:
        from dodo.regions.contact import ca_neighbour_counts

        structure = make_structure(12, all_atom=False, spacing=3.8)
        counts = ca_neighbour_counts(structure, radius=12.0, exclude_within=2)
        assert counts.tolist() == [1, 1, 1, 2, 2, 2, 2, 2, 2, 1, 1, 1]


class TestAutoChoosesPerChain:
    """``auto`` asks each chain whether it has side chains, not the structure as a whole."""

    @staticmethod
    def mixed() -> tuple[Structure, Structure]:
        """dnmt3a_dimer, and the same with chain B reduced to its alpha carbons."""
        import dodo

        dimer = dodo.read_structure(_STRUCTURES / "dnmt3a_dimer.pdb")
        in_chain_b = dimer.chain_index[dimer.residue_index] == 1
        return dimer, dimer.select_atoms(~in_chain_b | (dimer.atom_name == "CA"))

    def test_a_ca_only_chain_beside_an_all_atom_chain_is_scored_by_contact(self) -> None:
        """It used to be scored against the all-atom threshold and come out fully disordered.

        A CA-only chain peaks at 185 on a scale thresholded at 480, so its two folded domains
        -- 589 residues -- were handed to the rebuilder as one IDR.
        """
        _, mixed = self.mixed()
        all_atom, ca_only = assign_regions(mixed)

        assert all_atom.strategy is Strategy.DENSITY
        assert ca_only.strategy is Strategy.CONTACT
        assert ca_only.threshold == CA_CONTACT_SCORE_THRESHOLD
        assert ca_only.n_folded >= 2
        assert not ca_only.fully_disordered
        assert any("for this chain" in note for note in ca_only.notes)
        assert not any("auto-selected" in note for note in all_atom.notes)

    def test_each_chain_matches_an_explicit_request_for_its_own_strategy(self) -> None:
        _, mixed = self.mixed()
        auto = assign_regions(mixed)
        by_density = assign_regions(mixed.copy(), strategy=Strategy.DENSITY)
        by_contact = assign_regions(mixed.copy(), strategy=Strategy.CONTACT)

        assert auto[0].describe() == by_density[0].describe()
        assert np.array_equal(auto[0].score, by_density[0].score)
        assert auto[1].describe() == by_contact[1].describe()
        assert np.array_equal(auto[1].score, by_contact[1].score)

    def test_an_all_atom_structure_is_still_all_density(self) -> None:
        dimer, _ = self.mixed()
        assert [a.strategy for a in assign_regions(dimer)] == [Strategy.DENSITY, Strategy.DENSITY]

    def test_hydrogens_alone_do_not_make_a_chain_all_atom(self) -> None:
        """A backbone-free CA trace with a hydrogen on each carbon has no side chains."""
        base = make_two_domain_structure()
        n = base.n_residues
        structure = Structure.from_atom_records(
            xyz=np.repeat(base.xyz, 2, axis=0)
            + np.tile([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], (n, 1)),
            atom_name=["CA", "HA"] * n,
            element=["C", "H"] * n,
            residue_name=["ALA"] * (2 * n),
            residue_number=[i for i in range(1, n + 1) for _ in range(2)],
            chain_id=["A"] * (2 * n),
        )
        assert assign_regions(structure)[0].strategy is Strategy.CONTACT

    def test_the_side_chain_test_runs_once_not_once_per_chain(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """One scan of the structure's atoms, however many chains it has.

        It was ``np.isin`` over every atom, inside the per-chain loop: 66% of the call at 696
        chains. Counted here on 6kn7's 29 chains.
        """
        import dodo
        from dodo.regions import identify

        structure = dodo.read_structure(_STRUCTURES / "6kn7.pdb")
        whole_structure_scans = [0]
        real_isin = np.isin

        def counting_isin(element, test_elements, *args, **kwargs):  # type: ignore[no-untyped-def]
            if element is structure.atom_name:
                whole_structure_scans[0] += 1
            return real_isin(element, test_elements, *args, **kwargs)

        monkeypatch.setattr(identify.np, "isin", counting_isin)
        identify.assign_regions(structure)

        assert len(structure.chains) == 29
        assert whole_structure_scans[0] == 1


class TestHydrogensAreNotDensity:
    """The 480 threshold was tuned on heavy atoms; hydrogens must not move a residue across it."""

    @staticmethod
    def with_hydrogens(structure: Structure) -> Structure:
        """One hydrogen 1 A from every heavy atom, interleaved so residues stay contiguous."""
        rng = np.random.default_rng(0)
        direction = rng.normal(size=(structure.n_atoms, 3))
        direction /= np.linalg.norm(direction, axis=1, keepdims=True)
        n = structure.n_atoms
        order = np.argsort(np.concatenate([np.arange(n), np.arange(n) + 0.5]), kind="stable")
        residue = np.concatenate([structure.residue_index, structure.residue_index])[order]
        return Structure.from_atom_records(
            xyz=np.vstack([structure.xyz, structure.xyz + direction])[order],
            atom_name=np.concatenate([structure.atom_name, np.full(n, "H")])[order],
            element=np.concatenate([structure.element, np.full(n, "H")])[order],
            residue_name=structure.residue_name[residue],
            residue_number=structure.residue_number[residue],
            chain_id=["A"] * (2 * n),
        )

    def test_counts_are_the_same_with_and_without_hydrogens(self) -> None:
        from dodo.regions.contact import atom_pair_counts

        heavy = make_two_domain_structure(all_atom=True)
        protonated = self.with_hydrogens(heavy)
        assert protonated.n_atoms == 2 * heavy.n_atoms
        assert np.array_equal(atom_pair_counts(protonated), atom_pair_counts(heavy))

    def test_the_region_call_is_the_same_with_and_without_hydrogens(self) -> None:
        heavy = make_two_domain_structure(all_atom=True)
        protonated = self.with_hydrogens(heavy)
        expected = assign_regions(heavy)[0]
        got = assign_regions(protonated)[0]
        assert got.strategy is Strategy.DENSITY
        assert got.describe() == expected.describe()
        assert np.array_equal(got.score, expected.score)

    def test_the_counting_path_ignores_hydrogens_too(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """Both implementations of the count leave hydrogens out, not just the default one."""
        from dodo.regions import contact

        heavy = make_two_domain_structure(all_atom=True)
        protonated = self.with_hydrogens(heavy)
        expected = contact.atom_pair_counts(heavy)
        monkeypatch.setattr(contact, "PAIR_LIST_MAX_ATOMS", 0)
        assert np.array_equal(contact.atom_pair_counts(protonated), expected)

    def test_deuterium_is_hydrogen(self) -> None:
        from dodo.regions.contact import atom_pair_counts

        heavy = make_two_domain_structure(all_atom=True)
        deuterated = self.with_hydrogens(heavy)
        deuterated.element[deuterated.element == "H"] = "D"
        assert np.array_equal(atom_pair_counts(deuterated), atom_pair_counts(heavy))

    def test_a_structure_of_only_hydrogens_scores_zero(self) -> None:
        from dodo.regions.contact import atom_pair_counts

        structure = Structure.from_atom_records(
            xyz=np.zeros((3, 3)),
            atom_name=["H"] * 3,
            element=["H"] * 3,
            residue_name=["ALA"] * 3,
            residue_number=[1, 2, 3],
            chain_id=["A"] * 3,
        )
        assert atom_pair_counts(structure).tolist() == [0, 0, 0]


class TestPairCountsWithoutThePairList:
    """Above a size limit the density score is counted without materialising the pairs.

    Both forms must give the same integers, so the limit is lowered here to send ordinary
    fixtures down the large-structure path and the two are compared directly.
    """

    @pytest.mark.parametrize("name", ["dnmt3a.pdb", "dnmt3a_dimer.pdb", "testing_translation.pdb"])
    def test_both_paths_count_the_same_on_a_fixture(
        self, name: str, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import dodo
        from dodo.regions import contact

        structure = dodo.read_structure(_STRUCTURES / name)
        by_pair_list = contact.atom_pair_counts(structure)
        monkeypatch.setattr(contact, "PAIR_LIST_MAX_ATOMS", 0)
        by_counting = contact.atom_pair_counts(structure)

        assert by_counting.dtype == by_pair_list.dtype == np.int64
        assert np.array_equal(by_counting, by_pair_list)

    def test_both_paths_agree_with_a_brute_force_count(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        from dodo.regions import contact

        structure = make_two_domain_structure(all_atom=True)
        xyz, residue = structure.xyz, structure.residue_index
        distance = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
        close = (distance <= 8.0) & (residue[:, None] != residue[None, :])
        expected = np.bincount(residue, weights=close.sum(axis=1), minlength=structure.n_residues)

        assert np.array_equal(contact.atom_pair_counts(structure), expected.astype(np.int64))
        monkeypatch.setattr(contact, "PAIR_LIST_MAX_ATOMS", 0)
        assert np.array_equal(contact.atom_pair_counts(structure), expected.astype(np.int64))

    def test_a_same_residue_pair_exactly_at_the_radius_is_counted_by_the_tree(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The one comparison the counting path makes itself is handed back when it is a tie.

        Two atoms of one residue exactly 8.0 A apart, a third residue's atom in range of both.
        Whichever way the tree rounds that tie, the two paths must agree, because the counting
        path re-counts a residue with a tie from the tree's own neighbour lists.
        """
        from dodo.regions import contact

        structure = Structure.from_atom_records(
            xyz=np.array([[0.0, 0.0, 0.0], [8.0, 0.0, 0.0], [4.0, 1.0, 0.0], [4.0, -1.0, 0.0]]),
            atom_name=["CA", "CB", "CA", "CA"],
            element=["C"] * 4,
            residue_name=["ALA"] * 4,
            residue_number=[1, 1, 2, 3],
            chain_id=["A"] * 4,
        )
        by_pair_list = contact.atom_pair_counts(structure)
        monkeypatch.setattr(contact, "PAIR_LIST_MAX_ATOMS", 0)
        assert np.array_equal(contact.atom_pair_counts(structure), by_pair_list)
        assert by_pair_list.tolist() == [4, 3, 3]

    def test_the_limit_keeps_every_single_chain_fixture_on_the_pair_list(self) -> None:
        """The pair list is the faster form on one core, so ordinary inputs must stay on it."""
        import dodo
        from dodo.regions.contact import PAIR_LIST_MAX_ATOMS

        for name in ("dnmt3a.pdb", "arf19.pdb", "p300.pdb", "6kn7.pdb"):
            assert dodo.read_structure(_STRUCTURES / name).n_atoms <= PAIR_LIST_MAX_ATOMS, name


class TestSpecCannotBeAmbiguous:
    def test_a_chain_id_carried_by_two_chains_is_rejected(self) -> None:
        """A spec keyed on chain id cannot say which of two same-named chains it means.

        It used to take the last and leave the first unassigned, reporting success.
        """
        n = 20
        xyz = np.zeros((2 * n, 3))
        xyz[:, 0] = 3.8 * np.arange(2 * n)
        structure = Structure.from_atom_records(
            xyz=xyz,
            atom_name=["CA"] * (2 * n),
            element=["C"] * (2 * n),
            residue_name=["ALA"] * (2 * n),
            residue_number=list(range(1, n + 1)) * 2,
            chain_id=["A"] * n + ["B"] * n,
        )
        structure.chains[1].chain_id = "A"  # as a TER-separated second run of 'A' is read

        with pytest.raises(InvalidRegionError, match="carried by 2 chains"):
            assign_regions_from_spec(structure, {"A": [("idr", 1, n)]})

        assert all(not chain.domains for chain in structure.chains), "nothing was half-assigned"

    def test_distinct_ids_are_still_addressed_normally(self) -> None:
        n = 20
        xyz = np.zeros((2 * n, 3))
        xyz[:, 0] = 3.8 * np.arange(2 * n)
        structure = Structure.from_atom_records(
            xyz=xyz,
            atom_name=["CA"] * (2 * n),
            element=["C"] * (2 * n),
            residue_name=["ALA"] * (2 * n),
            residue_number=list(range(1, n + 1)) * 2,
            chain_id=["A"] * n + ["B"] * n,
        )
        assignments = assign_regions_from_spec(
            structure, {"A": [("idr", 1, n)], "B": [("folded", 1, n)]}
        )
        assert [a.describe() for a in assignments] == ["chain A: IDR 1-20", "chain B: FD 1-20"]

    def test_adjacent_idr_entries_are_rejected(self) -> None:
        """Two IDRs side by side leave no fixed residue between them to build against.

        Measured before this was rejected: dnmt3a split at 150/151 came back with the alpha
        carbons 3.81 A apart and the peptide bond across the split at 2.225 A.
        """
        structure = make_structure(40, all_atom=False)
        spec = {"A": [("idr", 1, 10), ("idr", 11, 20), ("folded", 21, 40)]}

        with pytest.raises(InvalidRegionError, match="are adjacent") as raised:
            assign_regions_from_spec(structure, spec)

        message = str(raised.value)
        assert "idr 1-10" in message
        assert "idr 11-20" in message
        assert "('idr', '1', '20')" in message, "it must say what to write instead"

    def test_adjacent_idr_entries_are_rejected_whatever_order_they_are_given_in(self) -> None:
        structure = make_structure(40, all_atom=False)
        spec = {"A": [("folded", 21, 40), ("idr", 11, 20), ("idr", 1, 10)]}
        with pytest.raises(InvalidRegionError, match="are adjacent"):
            assign_regions_from_spec(structure, spec)

    def test_idrs_separated_by_a_folded_domain_are_fine(self) -> None:
        structure = make_structure(40, all_atom=False)
        spec = {"A": [("idr", 1, 10), ("folded", 11, 30), ("idr", 31, 40)]}
        assert assign_regions_from_spec(structure, spec)[0].describe() == (
            "chain A: IDR 1-10; FD 11-30; IDR 31-40"
        )

    def test_adjacent_folded_entries_are_still_allowed(self) -> None:
        """Two folded domains side by side move as rigid bodies; nothing is rebuilt between."""
        structure = make_structure(40, all_atom=False)
        spec = {"A": [("folded", 1, 20), ("folded", 21, 40)]}
        assert assign_regions_from_spec(structure, spec)[0].describe() == (
            "chain A: FD 1-20; FD 21-40"
        )
