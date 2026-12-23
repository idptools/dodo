"""Tests for filling in the residues a structure did not model.

The strongest test available here is a **round trip**: take a complete structure, delete known
residues, hand back the original sequence, and check that exactly those residues come back, in
the right places, with the right numbering. Anything the mapping gets wrong shows up as a
sequence that does not match, and the fixtures carve out one of each case the splicer has to
handle -- a leading tail, an internal gap inside a disordered region, an internal gap inside a
folded domain, and a trailing tail.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from dodo.constants import CA_CA_BOND_LENGTH
from dodo.construct.unmodelled import (
    MAX_REFERENCE_MISMATCH_FRACTION,
    _numbering_shift_guess,
    _placeholder_coordinates,
    _trailing_window_min,
    insert_unmodelled_residues,
    kept_as_input,
    map_to_reference,
    numbering_breaks,
    region_break,
    skipped_for_length,
)
from dodo.exceptions import InvalidRegionError
from dodo.io import read_structure
from dodo.regions.identify import assign_regions
from dodo.structure import Domain, DomainKind, Span, Structure

FIXTURES = Path(__file__).resolve().parents[1] / "data" / "structures"

#: One of each case the splicer has to handle, as residue index ranges into dnmt3a.pdb:
#: a leading tail, a gap inside a disordered linker, a gap strictly inside a folded domain,
#: and a trailing tail.
CARVED = ((0, 40), (440, 460), (600, 612), (887, 912))


def _carved():
    """dnmt3a with CARVED removed, plus the sequence it should be restored to."""
    full = read_structure(FIXTURES / "dnmt3a.pdb")
    drop = np.zeros(full.n_residues, dtype=bool)
    for start, stop in CARVED:
        drop[start:stop] = True
    partial = full.select_residues(~drop)
    assign_regions(partial)
    return partial, full.sequence


class TestMapping:
    def test_repeated_sequence_keeps_matching_author_numbering(self) -> None:
        mapping = map_to_reference("ACDEFG", np.arange(1, 7), "ACDEFGACDEFG")
        assert mapping.shift == 0
        np.testing.assert_array_equal(mapping.positions, np.arange(6))

    def test_author_numbering_is_used_when_it_explains_the_mapping(self) -> None:
        partial, reference = _carved()
        mapping = map_to_reference(partial.sequence, partial.residue_number, reference)
        assert mapping.method == "author numbering"
        assert mapping.mismatches == 0
        assert mapping.shift == 0
        # The mapping IS the numbering, so it can be checked independently of the code above.
        assert np.array_equal(mapping.positions, partial.residue_number - 1)

    def test_a_constant_offset_is_found(self) -> None:
        """A cleaved tag numbers the construct from something other than 1."""
        partial, reference = _carved()
        shifted = partial.residue_number + 1000
        mapping = map_to_reference(partial.sequence, shifted, reference)
        assert mapping.method == "author numbering"
        assert mapping.shift == 1000

    def test_alignment_takes_over_when_the_numbering_is_meaningless(self) -> None:
        partial, reference = _carved()
        nonsense = np.arange(1, partial.n_residues + 1) * 3
        mapping = map_to_reference(partial.sequence, nonsense, reference)
        assert mapping.method == "alignment"
        assert mapping.mismatches == 0
        assert "".join(reference[p] for p in mapping.positions) == partial.sequence

    def test_alignment_reports_a_genuine_mismatch(self) -> None:
        partial, reference = _carved()
        mutated = list(reference)
        target = int(partial.residue_number[100]) - 1
        mutated[target] = "W" if mutated[target] != "W" else "A"
        nonsense = np.arange(1, partial.n_residues + 1) * 3
        mapping = map_to_reference(partial.sequence, nonsense, "".join(mutated))
        assert mapping.mismatches >= 1

    def test_a_reference_shorter_than_the_structure_is_refused(self) -> None:
        partial, _ = _carved()
        with pytest.raises(InvalidRegionError, match="at least as long"):
            map_to_reference(partial.sequence, partial.residue_number, "MKV")


class TestRoundTrip:
    def test_repeated_reference_adds_the_missing_tail_at_the_correct_end(self) -> None:
        partial = Structure.from_atom_records(
            xyz=np.column_stack([np.arange(6) * 3.81, np.zeros((6, 2))]),
            atom_name=["CA"] * 6,
            element=["C"] * 6,
            residue_name=["ALA", "CYS", "ASP", "GLU", "PHE", "GLY"],
            residue_number=np.arange(1, 7),
            chain_id=["A"] * 6,
        )
        partial.chains[0].domains = [
            Domain(structure=partial, span=Span(0, 6), kind=DomainKind.FOLDED)
        ]
        filled, report = insert_unmodelled_residues(partial, {"A": "ACDEFGACDEFG"})
        assert report.chains[0].leading == 0
        assert report.chains[0].trailing == 6
        np.testing.assert_array_equal(filled.residue_number, np.arange(1, 13))
        np.testing.assert_array_equal(filled.inserted, [False] * 6 + [True] * 6)
        np.testing.assert_array_equal(filled.ca_xyz[:6], partial.ca_xyz)

    def test_every_carved_residue_comes_back(self) -> None:
        partial, reference = _carved()
        filled, report = insert_unmodelled_residues(partial, {"A": reference})
        assert filled.sequence == reference
        assert int(filled.inserted.sum()) == sum(stop - start for start, stop in CARVED)
        assert report.n_inserted == int(filled.inserted.sum())

    def test_the_original_numbering_is_kept(self) -> None:
        partial, reference = _carved()
        filled, _ = insert_unmodelled_residues(partial, {"A": reference})
        assert np.array_equal(filled.residue_number, np.arange(1, len(reference) + 1))

    def test_observed_atoms_are_untouched(self) -> None:
        """Insertion adds; it must not disturb a single observed coordinate."""
        partial, reference = _carved()
        filled, _ = insert_unmodelled_residues(partial, {"A": reference})
        observed = ~filled.inserted
        counts = np.diff(filled.residue_atom_offsets)
        assert int(counts[observed].sum()) == partial.n_atoms
        atom_observed = np.repeat(observed, counts)
        assert np.array_equal(filled.xyz[atom_observed], partial.xyz)

    def test_structure_metadata_survives_insertion(self) -> None:
        partial, reference = _carved()
        partial.experimental_method = "X-RAY DIFFRACTION"
        partial.notes = ["source note"]
        filled, _ = insert_unmodelled_residues(partial, {"A": reference})
        assert filled.experimental_method == partial.experimental_method
        assert filled.notes == partial.notes
        assert filled.notes is not partial.notes

    def test_an_inserted_residue_carries_one_placeholder_alpha_carbon(self) -> None:
        partial, reference = _carved()
        filled, _ = insert_unmodelled_residues(partial, {"A": reference})
        counts = np.diff(filled.residue_atom_offsets)
        assert set(counts[filled.inserted].tolist()) == {1}
        atom_inserted = np.repeat(filled.inserted, counts)
        assert set(filled.atom_name[atom_inserted].tolist()) == {"CA"}
        # Occupancy zero is the crystallographic way of saying "not observed".
        assert float(filled.occupancy[filled.inserted].max()) == 0.0

    def test_nothing_to_do_is_not_an_error(self) -> None:
        structure = read_structure(FIXTURES / "dnmt3a.pdb")
        assign_regions(structure)
        filled, report = insert_unmodelled_residues(structure, {"A": structure.sequence})
        assert report.n_inserted == 0
        assert filled.n_residues == structure.n_residues


class TestSplicing:
    def test_a_gap_inside_a_folded_domain_becomes_a_loop(self) -> None:
        """It must not split the domain: the two halves would then be free to move apart."""
        partial, reference = _carved()
        filled, _ = insert_unmodelled_residues(partial, {"A": reference})
        folded = [d for d in filled.chains[0].domains if d.kind is DomainKind.FOLDED]
        assert folded
        covered = np.zeros(filled.n_residues, dtype=bool)
        for domain in folded:
            for loop in domain.loops:
                covered[loop.slice] = True
        inside = filled.inserted & _inside_any(folded, filled.n_residues)
        assert inside.any()
        assert bool(np.all(covered[inside])), "an inserted run inside a domain is not a loop"

    def test_every_loop_has_two_anchors(self) -> None:
        """A loop is built between two FIXED residues, so its span must carry both anchors.

        Without them the builder rejects it outright: "needs two anchors but only has one; not
        a loop".
        """
        partial, reference = _carved()
        filled, _ = insert_unmodelled_residues(partial, {"A": reference})
        for domain in filled.chains[0].domains:
            for loop in domain.loops:
                assert loop.n_anchor == loop.start - 1
                assert loop.c_anchor == loop.stop

    def test_terminal_runs_extend_the_disordered_regions(self) -> None:
        partial, reference = _carved()
        filled, _ = insert_unmodelled_residues(partial, {"A": reference})
        domains = sorted(filled.chains[0].domains, key=lambda d: d.span.start)
        assert domains[0].kind is DomainKind.IDR
        assert domains[0].span.start == 0
        assert domains[-1].kind is DomainKind.IDR
        assert domains[-1].span.stop == filled.n_residues

    def test_the_tiling_stays_valid(self) -> None:
        partial, reference = _carved()
        filled, _ = insert_unmodelled_residues(partial, {"A": reference})
        filled.validate()
        for chain in filled.chains:
            chain.validate_domains()

    def test_regions_are_never_identified_from_placeholders(self) -> None:
        """Insertion needs regions already assigned, and refuses to run without them.

        Burial is scored from coordinates, and a placeholder is a straight line -- through a
        protein core it scores as buried, so letting it be scored would let fiction decide which
        residues are folded.
        """
        partial, reference = _carved()
        for chain in partial.chains:
            chain.domains = []
        with pytest.raises(InvalidRegionError, match="assigned regions"):
            insert_unmodelled_residues(partial, {"A": reference})


class TestRefusals:
    def test_the_wrong_protein_is_declined(self) -> None:
        partial, reference = _carved()
        scrambled = "".join("W" if r != "W" else "A" for r in reference)
        _filled, report = insert_unmodelled_residues(partial, {"A": scrambled})
        assert report.n_inserted == 0
        assert any("disagree with the reference" in note for note in report.notes)
        assert MAX_REFERENCE_MISMATCH_FRACTION < 1.0

    def test_a_shorter_reference_is_declined_with_a_reason(self) -> None:
        partial, _ = _carved()
        _filled, report = insert_unmodelled_residues(partial, {"A": "MKVLA"})
        assert report.n_inserted == 0
        assert any("not this chain's sequence" in note for note in report.notes)

    def test_an_unbridgeable_gap_is_reported_not_attempted(self) -> None:
        """An impossible gap is named, not filled.

        One residue cannot span 60 A, so inserting it would only turn a fact about the input
        into a build failure. The gap is left empty and reported instead.
        """
        from dodo.engines.walk import max_reach

        full = read_structure(FIXTURES / "dnmt3a.pdb")
        cut_start, cut_stop = 440, 470
        drop = np.zeros(full.n_residues, dtype=bool)
        drop[cut_start:cut_stop] = True
        partial = full.select_residues(~drop)
        assign_regions(partial)

        separation = float(np.linalg.norm(full.ca_xyz[cut_stop] - full.ca_xyz[cut_start - 1]))
        # A reference claiming exactly ONE missing residue where thirty were removed: two bonds
        # to cross a distance two bonds cannot cross.
        assert separation > max_reach(2), "the fixture no longer makes an impossible gap"
        reference = full.sequence[:cut_start] + "G" + full.sequence[cut_stop:]

        filled, report = insert_unmodelled_residues(partial, {"A": reference})
        assert report.impossible_gaps, "an impossible gap was filled instead of being reported"
        for _chain_id, (_first, _last, span, ceiling) in report.impossible_gaps:
            assert span > ceiling
        assert int(filled.inserted.sum()) == 0
        assert "no conformation exists" in report.summary()

    def test_a_too_close_gap_reports_the_minimum_reach(self) -> None:
        from dodo.construct.unmodelled import ChainInsertion, InsertionReport

        report = InsertionReport(
            chains=[
                ChainInsertion(
                    chain_id="A",
                    observed=2,
                    reference=3,
                    inserted=0,
                    leading=0,
                    trailing=0,
                    internal_gaps=1,
                    method="probe",
                    mismatches=0,
                    impossible_gaps=((10, 12, 1.0, 5.4),),
                )
            ]
        )
        summary = report.summary()
        assert "span at least 5.4 A" in summary
        assert "span at most 5.4 A" not in summary


class TestSkipPredicate:
    def test_a_short_observed_region_is_skipped(self) -> None:
        structure = read_structure(FIXTURES / "dnmt3a.pdb")
        assert skipped_for_length(structure, Span(10, 12), 4)
        assert not skipped_for_length(structure, Span(10, 20), 4)

    def test_an_inserted_region_is_never_skipped(self) -> None:
        """It has no input coordinates to leave alone, only a placeholder."""
        structure = read_structure(FIXTURES / "dnmt3a.pdb")
        structure.inserted[10:12] = True
        assert not skipped_for_length(structure, Span(10, 12), 4)


def _inside_any(domains, n_residues: int) -> np.ndarray:
    mask = np.zeros(n_residues, dtype=bool)
    for domain in domains:
        mask[domain.span.start + 1 : domain.span.stop - 1] = True
    return mask


def _dnmt3a_sequence() -> str:
    return read_structure(FIXTURES / "dnmt3a.pdb").sequence


def _mutated(observed: str, index: int) -> str:
    """Change one residue, to something it was not."""
    return observed[:index] + ("A" if observed[index] != "A" else "G") + observed[index + 1 :]


def _alignment_scenarios() -> dict[str, tuple[np.ndarray, str, str, np.ndarray]]:
    """``name -> (author numbers, observed sequence, reference, true reference positions)``.

    Five ways a real file leaves the exact-numbering path, each built from dnmt3a so the truth is
    known by construction. In every one the observed residues are a contiguous stretch of the
    reference apart from the one real gap stated, so any other gap the mapping opens is wrong.
    """
    full = _dnmt3a_sequence()
    fragment = np.array(list(range(300, 400)) + list(range(411, 621)))  # one real gap, 400-410
    observed = "".join(full[n - 1] for n in fragment)
    with_icode = np.array([*range(300, 350), 349, *range(350, 399), *range(411, 621)])
    icode_truth = np.array(list(range(299, 399)) + list(range(410, 620)))
    jump_reference = full[300:660]
    from_one = np.array(list(range(1, 200)) + list(range(230, 400)))
    return {
        # The file is numbered as the reference is, from 300, and carries one point mutation.
        "S1 reference numbering, one point mutation": (
            fragment,
            _mutated(observed, 200),
            full,
            fragment - 1,
        ),
        # Same file, but the reference is the expression construct: a tag, then residues 290-650.
        "S2 construct reference, one point mutation": (
            fragment,
            _mutated(observed, 200),
            "GSHM" + full[289:650],
            fragment - 290 + 4,
        ),
        # No mutation at all: one insertion-coded residue (349A) makes the numbering repeat.
        "S3 one insertion code, no mutation": (
            with_icode,
            "".join(full[p] for p in icode_truth),
            full,
            icode_truth,
        ),
        # Numbered from 1, which the old shift guess happened to get right. Must stay right.
        "S4 numbered from 1, one point mutation": (
            from_one,
            _mutated("".join(full[n - 1] for n in from_one), 100),
            full,
            from_one - 1,
        ),
        # No mutation and nothing missing: the numbering jumps by 100 at residue 200, as it does
        # at a fusion boundary. 60 reference residues past the end are unmodelled.
        "S5 numbering jump with nothing missing": (
            np.array(list(range(1, 201)) + list(range(301, 401))),
            jump_reference[:300],
            jump_reference,
            np.arange(300),
        ),
    }


class TestAlignmentFallback:
    """The fallback has to keep a chain contiguous wherever the reference lets it.

    It used to match the observed residues as a free subsequence, with one global offset as the
    only tie-break -- and that offset was wrong for any chain not numbered from 1. Measured
    before the fix: 15 of 310 residues mapped to the wrong reference position in S1 and S3, 1 in
    S2, 5 of 300 in S5; 12 fictitious gaps opened between bonded residues in S1.
    """

    @pytest.mark.parametrize("name", sorted(_alignment_scenarios()))
    def test_no_residue_is_mapped_to_the_wrong_position(self, name: str) -> None:
        numbers, observed, reference, truth = _alignment_scenarios()[name]
        mapping = map_to_reference(observed, numbers, reference)
        assert mapping.method == "alignment", "the scenario must reach the fallback to test it"
        wrong = np.flatnonzero(mapping.positions != truth)
        assert wrong.size == 0, f"{wrong.size} residue(s) misplaced, first at index {wrong[:5]}"

    @pytest.mark.parametrize("name", sorted(_alignment_scenarios()))
    def test_no_gap_is_opened_that_the_structure_does_not_have(self, name: str) -> None:
        numbers, observed, reference, truth = _alignment_scenarios()[name]
        mapping = map_to_reference(observed, numbers, reference)
        opened = int(np.count_nonzero(np.diff(mapping.positions) > 1))
        assert opened == int(np.count_nonzero(np.diff(truth) > 1))

    def test_a_point_mutation_does_not_change_what_is_inserted(self) -> None:
        """End to end through the splicer: L500A must give the unmutated case's insertions."""
        full = read_structure(FIXTURES / "dnmt3a.pdb")
        keep = np.array([(300 <= n <= 399) or (411 <= n <= 620) for n in full.residue_number])

        def insertion(mutate: bool):
            cut = full.select_residues(keep)
            if mutate:
                index = int(np.flatnonzero(cut.residue_number == 500)[0])
                assert cut.residue_name[index] == "LEU"
                cut.residue_name[index] = "ALA"
            assign_regions(cut)
            filled, report = insert_unmodelled_residues(cut, {"A": full.sequence})
            return filled, report.chains[0], report

        clean, clean_chain, _ = insertion(False)
        mutant, mutant_chain, mutant_report = insertion(True)
        assert clean_chain.method == "author numbering"
        assert mutant_chain.method == "alignment"
        assert mutant_chain.mismatches == 1
        for field in ("observed", "reference", "inserted", "leading", "trailing", "internal_gaps"):
            assert getattr(mutant_chain, field) == getattr(clean_chain, field), field
        assert (mutant_chain.leading, mutant_chain.internal_gaps, mutant_chain.trailing) == (
            299,
            1,
            292,
        )
        np.testing.assert_array_equal(mutant.inserted, clean.inserted)
        np.testing.assert_array_equal(mutant.residue_number, clean.residue_number)
        assert not any("renumbered" in note for note in mutant_report.notes)

    def test_a_lone_residue_after_a_gap_goes_where_its_number_says(self) -> None:
        """Spacing is matched in BOTH directions, not only against over-long skips.

        The observed E numbered 16 matches the reference at position 11 (in the gap) and at 16.
        Nothing but the size of the numbering gap can tell those apart.
        """
        reference = "MKTAYIAKQR" + "ESGDE" + "E" + "VLKWFGHNPQ"
        numbers = np.array([*range(6, 11), 16])
        observed = "IAKQA" + "E"  # one mismatch (R10 -> A) forces the fallback
        mapping = map_to_reference(observed, numbers, reference)
        assert mapping.method == "alignment"
        np.testing.assert_array_equal(mapping.positions, numbers - 1)

    def test_consecutive_numbering_still_yields_to_a_real_gap(self) -> None:
        """A model renumbered 1..n over a real gap: contiguity is a preference, not a rule."""
        reference = "MKTAYIAKQRESGDEEVLKWFGHNPQ"
        observed = reference[:8] + reference[14:]  # six residues missing, numbering unbroken
        mapping = map_to_reference(observed, np.arange(101, 101 + len(observed)), reference)
        assert mapping.mismatches == 0
        assert "".join(reference[p] for p in mapping.positions) == observed
        assert int(np.count_nonzero(np.diff(mapping.positions) > 1)) == 1

    @pytest.mark.parametrize(
        "numbers, m, expected",
        [
            ([300, 620], 912, 0),  # numbering is the reference position: no offset
            ([1, 400], 912, 0),
            ([1300, 1620], 912, 708),  # cannot fit unshifted: the smallest shift that does
            ([-1, 29], 31, -2),  # numbered from -1: the only shift that fits
            ([5, 8], 3, 4),  # numbering spans more than the reference: anchor on the first
        ],
    )
    def test_the_shift_guess_is_the_feasible_shift_nearest_zero(
        self, numbers: list[int], m: int, expected: int
    ) -> None:
        assert _numbering_shift_guess(np.array(numbers), len(numbers), m) == expected


class TestTrailingWindowMin:
    @pytest.mark.parametrize("width", [1, 2, 3, 7, 16, 40, 500])
    def test_it_matches_a_direct_scan(self, width: int) -> None:
        rng = np.random.default_rng(width)
        # Few distinct values, so ties are everywhere and the earliest-index rule is exercised.
        values = rng.integers(0, 6, size=37).astype(np.int64)
        minimum, argmin = _trailing_window_min(values, width)
        for k in range(values.size):
            window = values[max(0, k - width + 1) : k + 1]
            assert minimum[k] == window.min()
            assert argmin[k] == max(0, k - width + 1) + int(np.argmin(window))  # earliest


class TestPlaceholderCoordinates:
    """The placeholders are fiction, but the splicer relies on exactly this fiction."""

    @staticmethod
    def _walked(structure, chain, mapping, positions) -> np.ndarray:
        """Apply the definition, one inserted residue at a time."""
        ca = structure.ca_xyz[chain.span.slice]
        observed = {int(p): k for k, p in enumerate(mapping.positions)}
        first, last = int(mapping.positions[0]), int(mapping.positions[-1])
        out = np.empty((len(positions), 3))
        for row, position in enumerate(positions):
            if position < first:
                direction = ca[0] - ca[1]
                unit = direction / np.linalg.norm(direction)
                out[row] = ca[0] + unit * CA_CA_BOND_LENGTH * (first - position)
            elif position > last:
                direction = ca[-1] - ca[-2]
                unit = direction / np.linalg.norm(direction)
                out[row] = ca[-1] + unit * CA_CA_BOND_LENGTH * (position - last)
            else:
                before = max(p for p in observed if p < position)
                after = min(p for p in observed if p > position)
                start, stop = ca[observed[before]], ca[observed[after]]
                out[row] = start + (position - before) / (after - before) * (stop - start)
        return out

    def test_every_case_at_once_is_bit_identical_to_the_definition(self) -> None:
        partial, reference = _carved()
        chain = partial.chains[0]
        mapping = map_to_reference(partial.sequence, partial.residue_number, reference)
        positions = sorted(set(range(len(reference))) - {int(p) for p in mapping.positions})
        assert len(positions) == sum(stop - start for start, stop in CARVED)
        got = _placeholder_coordinates(partial, chain, mapping, positions)
        np.testing.assert_array_equal(got, self._walked(partial, chain, mapping, positions))

    def test_a_tail_walks_outward_one_bond_at_a_time(self) -> None:
        partial, reference = _carved()
        chain = partial.chains[0]
        mapping = map_to_reference(partial.sequence, partial.residue_number, reference)
        trailing = list(range(int(mapping.positions[-1]) + 1, len(reference)))
        placed = _placeholder_coordinates(partial, chain, mapping, trailing)
        chain_end = partial.ca_xyz[chain.span.stop - 1]
        steps = np.linalg.norm(np.diff(np.vstack([chain_end, placed]), axis=0), axis=1)
        np.testing.assert_allclose(steps, CA_CA_BOND_LENGTH)


class TestFilledGapCount:
    def test_an_unbridgeable_gap_is_not_counted_as_filled(self) -> None:
        """Two internal gaps, one of them impossible: one was filled, so one is reported.

        Used to read "10 inserted (2 internal gap(s)) ...; 1 gap(s) left empty".
        """
        full = read_structure(FIXTURES / "dnmt3a.pdb")
        keep = np.array(
            [480 <= n <= 600 or 611 <= n <= 700 or 711 <= n <= 900 for n in full.residue_number]
        )
        cut = full.select_residues(keep)
        far = np.flatnonzero(cut.residue_number >= 711)
        # Pull the last segment 300 A away: ten residues cannot bridge that.
        cut.xyz[cut.atom_slice_for_residues(int(far[0]), int(far[-1]) + 1)] += [300.0, 0.0, 0.0]
        assign_regions(cut)
        _, report = insert_unmodelled_residues(cut, {"A": full.sequence[479:900]})
        chain = report.chains[0]
        assert chain.inserted == 10
        assert len(chain.impossible_gaps) == 1
        assert chain.internal_gaps == 1
        assert "(1 internal gap(s))" in str(chain)


def _arf19_without(first: int, last: int) -> Structure:
    """arf19 with residues numbered ``first..last`` removed and the numbering left as it was."""
    full = read_structure(FIXTURES / "arf19.pdb")
    keep = (full.residue_number < first) | (full.residue_number > last)
    return full.select_residues(keep)


class TestNumberingBreaks:
    """A numbering gap whose flanking alpha carbons cannot bond is a break in the chain."""

    def test_an_excised_stretch_is_found(self) -> None:
        gapped = _arf19_without(500, 520)
        (found,) = numbering_breaks(gapped)
        assert (found.chain_id, found.before_id, found.after_id) == ("A", "499", "521")
        assert found.n_missing == 21
        assert gapped.residue_number[found.before] == 499
        ca = gapped.ca_xyz
        assert found.separation == pytest.approx(
            float(np.linalg.norm(ca[found.before + 1] - ca[found.before]))
        )
        assert "499" in str(found) and "521" in str(found)

    def test_a_complete_file_has_none(self) -> None:
        assert numbering_breaks(read_structure(FIXTURES / "arf19.pdb")) == ()

    def test_a_numbering_jump_between_bonded_residues_is_not_a_break(self) -> None:
        """Numbering alone is not evidence: the alpha carbons are still one bond apart."""
        full = read_structure(FIXTURES / "arf19.pdb")
        full.residue_number[500:] += 100
        assert numbering_breaks(full) == ()

    def test_a_long_bond_with_unbroken_numbering_is_not_a_break(self) -> None:
        """Geometry alone is not evidence either: that is a strained junction, not a gap."""
        full = read_structure(FIXTURES / "arf19.pdb")
        full.xyz[full.atom_slice_for_residues(500, full.n_residues)] += [50.0, 0.0, 0.0]
        assert numbering_breaks(full) == ()

    def test_it_uses_the_distance_add_backbone_cuts_on(self) -> None:
        from dodo.construct.ca_trace import DEFAULT_BREAK_DISTANCE

        full = read_structure(FIXTURES / "arf19.pdb")
        keep = np.ones(full.n_residues, dtype=bool)
        keep[500] = False  # one residue out: its neighbours are ~5.5-7.5 A apart
        gapped = full.select_residues(keep)
        separation = float(np.linalg.norm(gapped.ca_xyz[500] - gapped.ca_xyz[499]))
        assert (len(numbering_breaks(gapped)) == 1) == (separation > DEFAULT_BREAK_DISTANCE)

    def test_a_chain_boundary_is_not_a_break(self) -> None:
        assert numbering_breaks(read_structure(FIXTURES / "dnmt3a_dimer.pdb")) == ()

    def test_only_the_region_containing_the_break_is_kept(self) -> None:
        gapped = _arf19_without(500, 520)
        assign_regions(gapped)
        breaks = numbering_breaks(gapped)
        spans = {
            (
                int(gapped.residue_number[d.span.start]),
                int(gapped.residue_number[d.span.stop - 1]),
            ): d
            for d in gapped.idrs()
        }
        linker = next(d for (first, last), d in spans.items() if first < 500 < last)
        assert region_break(gapped, linker.span, breaks) is breaks[0]
        assert region_break(gapped, linker.span) == breaks[0], "computed on demand when not given"
        assert kept_as_input(gapped, linker.span, 4, breaks)
        assert not skipped_for_length(gapped, linker.span, 4), "kept for the break, not for length"
        for domain in gapped.idrs():
            if domain is not linker:
                assert region_break(gapped, domain.span, breaks) is None
                assert not kept_as_input(gapped, domain.span, 4, breaks)

    def test_a_break_at_the_anchor_junction_counts(self) -> None:
        """Between the last folded residue and the first disordered one is still across it."""
        from dodo.regions.identify import assign_regions_from_spec

        gapped = _arf19_without(1042, 1046)  # the first five residues of the C-terminal tail
        assign_regions_from_spec(
            gapped,
            {
                "A": [
                    ("idr", 1, 20),
                    ("folded", 21, 355),
                    ("idr", 356, 959),
                    ("folded", 960, 1041),
                    ("idr", 1047, 1086),
                ]
            },
        )
        (found,) = numbering_breaks(gapped)
        tail = gapped.idrs()[-1]
        assert tail.span.n_anchor == found.before, "the break must sit on the anchor junction"
        assert region_break(gapped, tail.span) == found
        linker = gapped.idrs()[1]
        assert linker.span.c_anchor is not None and linker.span.c_anchor < found.before
        assert region_break(gapped, linker.span) is None, "a break beyond the far anchor is not its"


class TestASingleMissingResidue:
    """One residue missing between two residues that have their backbone is not the walk's to build.

    It is placed from its two neighbours, so what the walk can span is not what decides whether
    it can be bridged. Removing each residue of dnmt3a's folded domain in turn (640-899), 40 of
    the 260 one-residue gaps were refused as unbridgeable for being narrower than the 5.43 A the
    walk needs -- a helix puts residues ``i`` and ``i + 2`` about 5.4 A apart -- where the
    residue that had been removed bridged them.
    """

    @staticmethod
    def _without(numbers: tuple[int, ...], *, ca_only: bool = False) -> tuple[Structure, str]:
        full = read_structure(FIXTURES / "dnmt3a.pdb")
        keep = (full.residue_number >= 480) & ~np.isin(full.residue_number, numbers)
        cut = full.select_residues(keep)
        if ca_only:
            cut = cut.select_atoms(cut.atom_name == "CA")
        assign_regions(cut)
        return cut, full.sequence[479:]

    def test_a_residue_missing_from_a_helix_is_inserted(self) -> None:
        from dodo.engines.walk import min_reach

        cut, reference = self._without((640,))
        index = int(np.flatnonzero(cut.residue_number == 639)[0])
        separation = float(np.linalg.norm(cut.ca_xyz[index + 1] - cut.ca_xyz[index]))
        assert separation < min_reach(2), "this gap is no longer narrower than the walk's reach"
        filled, report = insert_unmodelled_residues(cut, {"A": reference})
        assert report.n_inserted == 1 and not report.impossible_gaps
        assert filled.n_residues == 433 and filled.sequence == reference

    def test_every_single_residue_gap_in_the_folded_domain_is(self) -> None:
        refused = []
        for number in range(640, 900, 5):
            cut, reference = self._without((number,))
            _, report = insert_unmodelled_residues(cut, {"A": reference})
            if report.n_inserted != 1:
                refused.append(number)
        assert not refused

    def test_the_range_is_what_real_backbones_show(self) -> None:
        from dodo.constants import BACKBONE_ANGLE_OBSERVED_MAX, BACKBONE_ANGLE_OBSERVED_MIN
        from dodo.construct.unmodelled import _bridgeable_range

        cut, _ = self._without((640,))
        index = int(np.flatnonzero(cut.residue_number == 639)[0])
        low, high = _bridgeable_range(cut, index, index + 1, 1)
        for angle, bound in (
            (BACKBONE_ANGLE_OBSERVED_MIN, low),
            (BACKBONE_ANGLE_OBSERVED_MAX, high),
        ):
            assert bound == pytest.approx(2 * CA_CA_BOND_LENGTH * np.sin(np.radians(angle) / 2))
        assert low == pytest.approx(4.639, abs=1e-3) and high == pytest.approx(7.620, abs=1e-3)

    def test_longer_gaps_and_ca_only_neighbours_keep_the_walks_range(self) -> None:
        """Those ARE built by the walk, so what it can span is still what decides."""
        from dodo.construct.unmodelled import _bridgeable_range
        from dodo.engines.walk import max_reach, min_reach

        cut, _ = self._without((640, 641))
        index = int(np.flatnonzero(cut.residue_number == 639)[0])
        assert _bridgeable_range(cut, index, index + 1, 2) == (min_reach(3), max_reach(3))

        bare, reference = self._without((640,), ca_only=True)
        index = int(np.flatnonzero(bare.residue_number == 639)[0])
        assert _bridgeable_range(bare, index, index + 1, 1) == (min_reach(2), max_reach(2))
        _, report = insert_unmodelled_residues(bare, {"A": reference})
        assert report.n_inserted == 0 and len(report.impossible_gaps) == 1

    @pytest.mark.parametrize("missing", ["C", "O"])
    def test_a_neighbour_without_its_carbonyl_keeps_the_walks_range(self, missing: str) -> None:
        from dodo.construct.unmodelled import _bridgeable_range
        from dodo.engines.walk import max_reach, min_reach

        cut, _ = self._without((640,))
        index = int(np.flatnonzero(cut.residue_number == 639)[0])
        atoms = cut.atom_slice_for_residues(index, index + 1)
        keep = np.ones(cut.n_atoms, dtype=bool)
        keep[atoms] = cut.atom_name[atoms] != missing
        stripped = cut.select_atoms(keep)
        assert _bridgeable_range(stripped, index, index + 1, 1) == (min_reach(2), max_reach(2))
