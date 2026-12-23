"""Tests for reading FASTA and deciding which chain each record belongs to.

The format is trivial; the mapping is not. A FASTA downloaded from the RCSB names each chain
twice -- once as the mmCIF ``label_asym_id`` and once as the author's ``auth_asym_id`` -- and a
biological assembly then renames every chain again for each symmetry copy. DODO keys chains on
the author id, so that is the name that has to win, and a chain no header names has to be
matched on the one thing renaming cannot touch: its sequence.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from dodo.exceptions import InvalidParameterError, StructureFileError
from dodo.io.fasta import FastaRecord, match_chains, parse_fasta, read_fasta

DATA = Path(__file__).resolve().parents[1] / "data" / "complexes_missing_residues"
REAL_FASTA = DATA / "7R5J_chain_sequences.fasta"


class TestParsing:
    def test_a_bare_header_names_its_chain(self) -> None:
        (record,) = parse_fasta(">A\nMKVLA\n")
        assert record.chain_ids == ("A",)
        assert record.sequence == "MKVLA"

    def test_a_description_after_the_id_is_not_part_of_it(self) -> None:
        (record,) = parse_fasta(">A my favourite protein\nMKV\n")
        assert record.chain_ids == ("A",)
        assert record.description == "my favourite protein"

    def test_the_author_id_wins_over_the_label_id(self) -> None:
        (record,) = parse_fasta(">7R5J_1|Chain WC[auth W0]|Nup88|Homo sapiens\nMKV\n")
        assert record.chain_ids[0] == "W0"
        assert "WC" in record.chain_ids

    def test_a_multi_chain_header_names_every_chain(self) -> None:
        (record,) = parse_fasta(
            ">7R5J_11|Chains TA[auth I0], UA[auth I1], VA[auth I2]|p58|Homo sapiens\nMKV\n"
        )
        assert record.chain_ids[:3] == ("I0", "I1", "I2")
        assert record.description == "p58"

    def test_chains_without_auth_ids_still_parse(self) -> None:
        (record,) = parse_fasta(">1ABC_1|Chains A, B|Thing|Org\nMKV\n")
        assert record.chain_ids == ("A", "B")

    def test_a_database_header_names_no_chain(self) -> None:
        """Reject a database header.

        ``>sp|P04637|P53_HUMAN`` is a UniProt accession, not a chain id, and guessing that it is
        one would silently assign the wrong reference to a chain called 'sp'.
        """
        (record,) = parse_fasta(">sp|P04637|P53_HUMAN Cellular tumor antigen p53\nMKV\n")
        assert record.chain_ids == ()

    def test_sequences_are_joined_and_cleaned(self) -> None:
        (record,) = parse_fasta(">A\nMKV\nLA-\nGG*\n")
        assert record.sequence == "MKVLAGG"

    def test_a_file_with_no_header_is_refused(self) -> None:
        with pytest.raises(StructureFileError, match="No FASTA records"):
            parse_fasta("MKVLA\n")

    def test_a_header_with_no_sequence_is_refused(self) -> None:
        with pytest.raises(StructureFileError, match="no sequence"):
            parse_fasta(">A\n>B\nMKV\n")

    def test_the_real_file_parses(self) -> None:
        records = read_fasta(REAL_FASTA)
        assert len(records) == 25
        assert all(record.chain_ids for record in records)
        assert all(record.sequence.isalpha() for record in records)


class TestMatching:
    @pytest.mark.parametrize("reverse_records", [False, True])
    @pytest.mark.parametrize("suffix", ["", "-2"])
    def test_author_ids_win_over_other_records_label_aliases(
        self, reverse_records: bool, suffix: str
    ) -> None:
        records = parse_fasta(
            ">demo_1|Chain A[auth B]|First\nACDEFG\n>demo_2|Chain B[auth A]|Second\nHIKLMN\n"
        )
        if reverse_records:
            records.reverse()
        sequences, _ = match_chains(records, [f"A{suffix}", f"B{suffix}"])
        assert sequences == {f"A{suffix}": "HIKLMN", f"B{suffix}": "ACDEFG"}

    def test_conflicting_author_ids_are_still_refused(self) -> None:
        records = parse_fasta(
            ">demo_1|Chain X[auth A]|First\nACDEFG\n>demo_2|Chain Y[auth A]|Second\nHIKLMN\n"
        )
        with pytest.raises(StructureFileError, match="claimed by two records"):
            match_chains(records, ["A"])

    def test_manually_constructed_records_still_claim_their_chain_ids(self) -> None:
        records = [FastaRecord(header="A", sequence="ACDEFG", chain_ids=("A",))]
        sequences, _ = match_chains(records, ["A"])
        assert sequences == {"A": "ACDEFG"}

    def _records(self) -> list[FastaRecord]:
        return parse_fasta(
            ">1ABC_1|Chains A[auth X], B[auth Y]|First|Org\nMKVLAGGWW\n"
            ">1ABC_2|Chain C[auth Z]|Second|Org\nQQQPPPRRR\n"
        )

    def test_an_exact_author_id_matches(self) -> None:
        sequences, notes = match_chains(self._records(), ["X", "Z"])
        assert sequences == {"X": "MKVLAGGWW", "Z": "QQQPPPRRR"}
        assert notes == []

    def test_a_label_id_matches_too(self) -> None:
        sequences, _ = match_chains(self._records(), ["B"])
        assert sequences == {"B": "MKVLAGGWW"}

    def test_an_assembly_copy_suffix_is_stripped(self) -> None:
        """A biological assembly numbers its symmetry copies ``X-2``, ``X-3``, ..."""
        sequences, notes = match_chains(self._records(), ["X-3"])
        assert sequences == {"X-3": "MKVLAGGWW"}
        assert any("copy suffix" in note for note in notes)

    def test_an_unnamed_chain_matches_on_its_sequence(self) -> None:
        """The fallback that renaming cannot defeat.

        The chain models residues 1-5 and 8-9 of ``MKVLAGGWW``; its numbering says where the gap
        is. (The observed sequence here used to be ``MKLGW`` with no numbering -- five letters
        scattered along the record, which is exactly the match the old rule should never have
        made: see ``TestSequenceFallback``.)
        """
        sequences, notes = match_chains(
            self._records(),
            ["whatever"],
            {"whatever": "MKVLAWW"},
            numbering={"whatever": [1, 2, 3, 4, 5, 8, 9]},
        )
        assert sequences == {"whatever": "MKVLAGGWW"}
        assert any("by sequence" in note for note in notes)

    def test_an_ambiguous_sequence_is_left_unmatched(self) -> None:
        """Between two DIFFERENT references, guessing would rebuild against the wrong one.

        (Was ``MKV`` against ``MKVLA``/``MKVQQ``. Three residues are now too few to match on
        sequence at all, so the chain and the records are longer; the behaviour is the same.)
        """
        records = parse_fasta(">1|Chain A|x|o\nMKVLAGG\n>2|Chain B|y|o\nMKVLAQQ\n")
        sequences, notes = match_chains(records, ["Q"], {"Q": "MKVLA"})
        assert sequences == {}
        assert any("two or more DIFFERENT" in note for note in notes)

    def test_identical_references_are_interchangeable(self) -> None:
        """Two chains of the same entity carry the same sequence, so either answer is right.

        (The observed chain was ``MKV``; it is ``MKVLA`` for the reason given above.)
        """
        records = parse_fasta(">1|Chain A|x|o\nMKVLA\n>2|Chain B|y|o\nMKVLA\n")
        sequences, _ = match_chains(records, ["Q"], {"Q": "MKVLA"})
        assert sequences == {"Q": "MKVLA"}

    def test_conflicting_duplicate_chain_ids_are_refused(self) -> None:
        records = parse_fasta(">Chain A\nMAAA\n>Chain A\nMAAT\n")
        with pytest.raises(StructureFileError, match="claimed by two records"):
            match_chains(records, ["A"], {"A": "MAA"})

    def test_duplicate_chain_ids_with_the_same_sequence_are_allowed(self) -> None:
        records = parse_fasta(">1|Chain A|first\nMAAA\n>2|Chain A|second\nMAAA\n")
        sequences, notes = match_chains(records, ["A"], {"A": "MAA"})
        assert sequences == {"A": "MAAA"}
        assert notes == []

    def test_an_unmatched_chain_is_named(self) -> None:
        sequences, notes = match_chains(self._records(), ["nope"], {"nope": "CCCCC"})
        assert sequences == {}
        assert any("no matching FASTA record" in note for note in notes)

    @pytest.mark.skipif(
        not (DATA / "7R5J_subset.cif").exists(),
        reason="7R5J_subset.cif is generated by scripts/make_npc_subset.py from a 597 MB download",
    )
    def test_the_real_file_matches_the_real_structure(self) -> None:
        """Every chain of a real, renamed, biological-assembly slice finds its reference."""
        from dodo.io import read_structure

        structure = read_structure(DATA / "7R5J_subset.cif")
        observed = {chain.chain_id: chain.sequence for chain in structure.chains}
        sequences, _ = match_chains(read_fasta(REAL_FASTA), observed.keys(), observed)
        assert set(sequences) == set(observed)
        for chain_id, reference in sequences.items():
            assert len(reference) >= len(observed[chain_id])


STRUCTURES = Path(__file__).resolve().parents[1] / "data" / "structures"


class TestSequenceFallback:
    """What it takes for a chain no header names to be matched to a record on its sequence."""

    def test_an_unrelated_peptide_is_not_matched_to_its_partners_record(self) -> None:
        """The defect: residues found in order, with any gaps at all, counted as a match.

        A bound ten-residue peptide passes that test against a 279-residue protein nine times in
        ten. Given a FASTA holding only the protein, this one was matched to it, renumbered
        1..279 along it and rebuilt as that protein.
        """
        from dodo.io import read_structure

        protein = read_structure(STRUCTURES / "dnmt3a.pdb").sequence[633:912]
        records = parse_fasta(f">DNMT3A catalytic domain construct\n{protein}\n")
        peptide = "QSQLQQQSML"
        position = 0
        for residue in peptide:  # it IS a scattered subsequence, which is all the old rule asked
            position = protein.index(residue, position) + 1
        assert peptide not in protein
        sequences, notes = match_chains(
            records, ["B"], {"B": peptide}, numbering={"B": list(range(555, 565))}
        )
        assert sequences == {}
        assert any("no matching FASTA record" in note and "B" in note for note in notes)

    def test_scattered_letters_do_not_match_without_numbering_either(self) -> None:
        sequences, _ = match_chains(
            parse_fasta(">record\nMKVLAGGWWQERTY\n"), ["B"], {"B": "MKLGWQRY"}
        )
        assert sequences == {}

    def test_a_chain_with_a_gap_needs_its_numbering(self) -> None:
        """Without numbering a chain is one stretch and has to occur in the record as it stands."""
        records = parse_fasta(">record\nMKVLAGGWWQERTY\n")
        observed = {"B": "MKVLAQERTY"}  # residues 1-5 and 10-14
        assert match_chains(records, ["B"], observed)[0] == {}
        numbered = match_chains(
            records, ["B"], observed, numbering={"B": [1, 2, 3, 4, 5, 10, 11, 12, 13, 14]}
        )
        assert numbered[0] == {"B": "MKVLAGGWWQERTY"}

    def test_the_stretches_must_come_in_the_records_order(self) -> None:
        records = parse_fasta(">record\nMKVLAGGWWQERTY\n")
        sequences, _ = match_chains(
            records,
            ["B"],
            {"B": "QERTYMKVLA"},
            numbering={"B": [10, 11, 12, 13, 14, 21, 22, 23, 24, 25]},
        )
        assert sequences == {}

    def test_residues_that_share_a_number_are_neighbours(self) -> None:
        """52, 52A, 52B: one number, three insertion codes, no residue missing between them."""
        records = parse_fasta(">record\nMKVLAGGWWQERTY\n")
        sequences, _ = match_chains(
            records, ["B"], {"B": "KVLAGG"}, numbering={"B": [51, 52, 52, 52, 53, 54]}
        )
        assert sequences == {"B": "MKVLAGGWWQERTY"}

    @pytest.mark.parametrize("observed", ["MKV", "KVLA"])
    def test_a_chain_too_short_to_match_on_is_left_alone_and_named(self, observed: str) -> None:
        """Three or four residues occur in an unrelated protein too often to be evidence.

        Measured, an unrelated stretch against one 3,000-residue record: 44% for three residues,
        3.6% for four, 0.27% for five.
        """
        records = parse_fasta(">record\nMKVLAGGWWQERTY\n")
        sequences, notes = match_chains(records, ["B"], {"B": observed})
        assert sequences == {}
        assert any("too little to match on sequence" in note and "B" in note for note in notes)

    def test_a_short_chain_a_header_names_still_gets_its_record(self) -> None:
        sequences, notes = match_chains(parse_fasta(">B\nMKVLAGGWW\n"), ["B"], {"B": "MKV"})
        assert sequences == {"B": "MKVLAGGWW"}
        assert notes == []

    def test_numbering_that_does_not_fit_the_sequence_is_refused(self) -> None:
        with pytest.raises(InvalidParameterError, match=r"3 residue number\(s\).*5 residue\(s\)"):
            match_chains(
                parse_fasta(">record\nMKVLAGG\n"), ["B"], {"B": "MKVLA"}, numbering={"B": [1, 2, 3]}
            )

    @pytest.mark.skipif(
        not (DATA / "7R5J_subset.cif").exists(),
        reason="7R5J_subset.cif is generated by scripts/make_npc_subset.py from a 597 MB download",
    )
    def test_every_real_chain_finds_its_record_with_the_headers_ignored(self) -> None:
        """Five chains of 241 to 818 residues, one of them in two stretches, among 25 records."""
        from dodo.io import read_structure

        structure = read_structure(DATA / "7R5J_subset.cif")
        named = read_fasta(REAL_FASTA)
        anonymous = [
            FastaRecord(header=f"record {i}", sequence=record.sequence, chain_ids=())
            for i, record in enumerate(named)
        ]
        observed = {chain.chain_id: chain.sequence for chain in structure.chains}
        numbering = {
            chain.chain_id: structure.residue_number[chain.span.slice].tolist()
            for chain in structure.chains
        }
        sequences, notes = match_chains(anonymous, observed.keys(), observed, numbering=numbering)
        by_name, _ = match_chains(named, observed.keys(), observed)
        assert sequences == by_name
        assert any("5 chain(s) matched a FASTA record by sequence" in note for note in notes)


class TestSequenceContent:
    def test_numbered_lines_are_refused_not_read_as_residues(self) -> None:
        """A sequence pasted from a GenBank or UniProt flat-file view has a number on every line.

        ``1MKVLAAGIVGALSGCSALAA21GSHM`` was accepted as the sequence.
        """
        text = ">A my protein\n        1 mkvlaagivg alsgcsalaa\n       21 gshm\n"
        with pytest.raises(StructureFileError) as excinfo:
            parse_fasta(text, source="ref.fasta")
        message = str(excinfo.value)
        assert "'A my protein'" in message and "ref.fasta" in message
        assert "'1'" in message and "line 2" in message
        assert "position numbers" in message

    @pytest.mark.parametrize("character", [".", "?", "!", "/", "_", "é"])
    def test_punctuation_and_non_ascii_letters_are_refused(self, character: str) -> None:
        with pytest.raises(StructureFileError, match="not an amino-acid letter") as excinfo:
            parse_fasta(f">A\nMKV\nLA{character}GG\n")
        assert repr(character) in str(excinfo.value) and "line 3" in str(excinfo.value)

    def test_a_stop_inside_the_sequence_is_refused(self) -> None:
        with pytest.raises(StructureFileError, match="translation stopped"):
            parse_fasta(">A\nMKV*LA\n")

    def test_what_a_sequence_may_hold(self) -> None:
        """Lowercase, a final stop, alignment gaps, Windows line endings, blank lines."""
        (record,) = parse_fasta(">A\r\nmkv-la\r\n\r\n  gg ww*\r\n")
        assert record.sequence == "MKVLAGGWW"

    def test_non_standard_letters_are_sequence(self) -> None:
        """X, U, B, Z, O and J are legal here; what a predictor makes of them is its business."""
        (record,) = parse_fasta(">A\nMKXUBZOJ\n")
        assert record.sequence == "MKXUBZOJ"


class TestFileHandling:
    TEXT = ">A first\nMKVLAAGIVG\n>B second\nGSHMSEQ\n"

    def test_a_byte_order_mark_does_not_cost_the_first_record(self, tmp_path: Path) -> None:
        """With a BOM in front of the first ``>`` the first record was dropped without a word.

        A two-record file came back as one record; a one-record file as "No FASTA records".
        """
        path = tmp_path / "bom.fasta"
        path.write_bytes(b"\xef\xbb\xbf" + self.TEXT.encode())
        assert [record.chain_ids for record in read_fasta(path)] == [("A",), ("B",)]
        assert [record.chain_ids for record in parse_fasta("\ufeff" + self.TEXT)] == [
            ("A",),
            ("B",),
        ]

    def test_gzip_is_recognised_by_its_bytes(self, tmp_path: Path) -> None:
        """Compressed under a plain name, and plain under a ``.gz`` name: both read."""
        packed = tmp_path / "packed.fasta"
        packed.write_bytes(gzip.compress(self.TEXT.encode()))
        plain = tmp_path / "plain.fasta.gz"
        plain.write_text(self.TEXT)
        assert len(read_fasta(packed)) == len(read_fasta(plain)) == 2

    def test_a_missing_file_is_a_dodo_error(self, tmp_path: Path) -> None:
        with pytest.raises(StructureFileError, match="Could not read"):
            read_fasta(tmp_path / "absent.fasta")
