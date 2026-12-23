"""Tests for the mmCIF writer.

The writer exists because DODO's ``.cif`` output was never mmCIF: it was PDB records in a
file named ``.cif``, which a viewer that trusts the extension hands to its mmCIF parser
and which then fails to open. So the load-bearing assertions here are the ones proving the
output is *real* mmCIF -- parseable by DODO's own reader (which explicitly rejects PDB
text) and, where the parser is installed, by biotite -- and that several conformers are
expressed the mmCIF way, as one ``_atom_site`` loop keyed by ``pdbx_PDB_model_num`` rather
than PDB's ``MODEL``/``ENDMDL`` frames.
"""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import ClassVar

import numpy as np
import pytest

from dodo.constants import BETA_DISORDERED, BETA_FOLDED, DEFAULT_BOX_DIMENSIONS, THREE_TO_ONE
from dodo.exceptions import (
    EmptyStructureError,
    GeometryError,
    InvalidRegionError,
    StructureFileError,
    UnsupportedFormatError,
)
from dodo.io import read_cif, write_cif, write_structure
from dodo.io.cif import parse_cif_text
from dodo.io.cif_write import structure_to_cif_text
from dodo.structure import Domain, DomainKind, Span, Structure

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


def make_structure(
    n_residues: int = 5,
    *,
    all_atom: bool = True,
    chain_id: str = "A",
    first_residue_number: int = 1,
    residue_name: str = "ALA",
    base_offset: float = 0.0,
) -> Structure:
    """Build a straight-line poly-alanine chain with CA-CA 3.80 A and C-N 1.30 A.

    Same geometry as the PDB writer's fixture, so the connectivity a reader infers from
    the coordinates is the connectivity the writer is meant to record.
    """
    names = ("N", "CA", "C", "O") if all_atom else ("CA",)
    elements = ("N", "C", "C", "O") if all_atom else ("C",)
    offsets = ((-1.0, 0.3), (0.0, 0.0), (1.5, 0.3), (1.6, 1.5)) if all_atom else ((0.0, 0.0),)

    xyz: list[list[float]] = []
    atom_name: list[str] = []
    element: list[str] = []
    resname: list[str] = []
    resnum: list[int] = []
    chain: list[str] = []
    for i in range(n_residues):
        base = base_offset + i * 3.8
        for name, symbol, (dx, dy) in zip(names, elements, offsets, strict=True):
            xyz.append([base + dx, dy, 0.0])
            atom_name.append(name)
            element.append(symbol)
            resname.append(residue_name)
            resnum.append(first_residue_number + i)
            chain.append(chain_id)
    return Structure.from_atom_records(
        xyz=np.array(xyz),
        atom_name=atom_name,
        element=element,
        residue_name=resname,
        residue_number=resnum,
        chain_id=chain,
        source="cif-write-fixture",
    )


def atom_site_rows(text: str) -> list[str]:
    """Return the ``_atom_site`` data rows of a rendered mmCIF document."""
    return [line for line in text.splitlines() if line.startswith(("ATOM", "HETATM"))]


def model_numbers(text: str) -> list[str]:
    """Return the ``pdbx_PDB_model_num`` value (last column) of every atom row."""
    return [line.split()[-1] for line in atom_site_rows(text)]


# ---------------------------------------------------------------------------
# The output is real mmCIF -- the regression that motivated the writer
# ---------------------------------------------------------------------------


class TestOutputIsRealMmcif:
    def test_read_cif_accepts_it_rather_than_calling_it_pdb(self, tmp_path: Path) -> None:
        # The exact failure that started this: PDB-in-a-.cif is rejected by the mmCIF
        # reader with "is PDB format". Real mmCIF must parse.
        path = tmp_path / "out.cif"
        write_cif([make_structure(4, all_atom=False), make_structure(4, all_atom=False)], path)
        structure = read_cif(path)
        assert structure.n_residues == 4

    def test_it_has_the_star_constructs_a_pdb_file_never_has(self) -> None:
        text = structure_to_cif_text(make_structure(3))
        assert text.startswith("data_")
        assert "loop_" in text
        assert "_atom_site.Cartn_x" in text

    def test_parse_cif_text_round_trips_the_coordinates(self) -> None:
        original = make_structure(5)
        parsed = parse_cif_text(structure_to_cif_text(original))
        assert np.allclose(parsed.xyz, original.xyz)


# ---------------------------------------------------------------------------
# Several conformers as pdbx_PDB_model_num, not MODEL/ENDMDL
# ---------------------------------------------------------------------------


class TestMultiModel:
    def test_all_models_share_one_atom_site_loop(self) -> None:
        text = structure_to_cif_text([make_structure(3, all_atom=False) for _ in range(3)])
        assert text.count("_atom_site.Cartn_x") == 1, "one loop, not one per model"

    def test_model_column_numbers_every_frame(self) -> None:
        frames = [make_structure(3, all_atom=False) for _ in range(4)]
        nums = model_numbers(structure_to_cif_text(frames))
        # 3 atoms per frame, four frames, numbered 1..4.
        assert nums == ["1", "1", "1", "2", "2", "2", "3", "3", "3", "4", "4", "4"]

    def test_serials_are_globally_unique_across_models(self) -> None:
        frames = [make_structure(3, all_atom=False) for _ in range(3)]
        serials = [int(line.split()[1]) for line in atom_site_rows(structure_to_cif_text(frames))]
        assert serials == list(range(1, 10))

    def test_no_model_or_endmdl_records(self) -> None:
        text = structure_to_cif_text([make_structure(2, all_atom=False) for _ in range(2)])
        assert "MODEL" not in text and "ENDMDL" not in text

    def test_each_model_reads_back_at_its_own_number(self, tmp_path: Path) -> None:
        frames = [
            make_structure(3, all_atom=False, base_offset=offset) for offset in (0.0, 10.0, 20.0)
        ]
        path = tmp_path / "ensemble.cif"
        write_cif(frames, path)
        assert np.allclose(read_cif(path).xyz[0], [0.0, 0.0, 0.0])
        assert np.allclose(read_cif(path, model=2).xyz[0], [10.0, 0.0, 0.0])
        assert np.allclose(read_cif(path, model=3).xyz[0], [20.0, 0.0, 0.0])

    def test_a_single_structure_is_model_one(self) -> None:
        assert set(model_numbers(structure_to_cif_text(make_structure(3)))) == {"1"}

    def test_frames_that_disagree_on_topology_are_refused(self) -> None:
        with pytest.raises(StructureFileError, match="frames of one file"):
            structure_to_cif_text([make_structure(3), make_structure(4)])

    def test_models_as_frames_false_writes_one_file_each(self, tmp_path: Path) -> None:
        frames = [make_structure(2, all_atom=False, base_offset=o) for o in (0.0, 5.0)]
        write_cif(frames, tmp_path / "conf.cif", models_as_frames=False)
        assert (tmp_path / "conf_1.cif").is_file()
        assert (tmp_path / "conf_2.cif").is_file()
        assert not (tmp_path / "conf.cif").exists()
        assert np.allclose(read_cif(tmp_path / "conf_2.cif").xyz[0], [5.0, 0.0, 0.0])


# ---------------------------------------------------------------------------
# Connectivity: _struct_conn, mirroring the PDB writer's CONECT
# ---------------------------------------------------------------------------


class TestConnectivity:
    def test_ca_only_writes_one_virtual_bond_per_junction(self) -> None:
        text = structure_to_cif_text(make_structure(6, all_atom=False))
        covales = [line for line in text.splitlines() if line.startswith("covale")]
        assert len(covales) == 5, "n_residues - 1 CA-CA bonds"

    def test_all_atom_writes_backbone_and_peptide_bonds(self) -> None:
        text = structure_to_cif_text(make_structure(3))
        covales = [line for line in text.splitlines() if line.startswith("covale")]
        # 3 intra-residue bonds (N-CA, CA-C, C-O) x 3 residues + 2 peptide C-N junctions.
        assert len(covales) == 11

    def test_conect_false_writes_no_struct_conn(self) -> None:
        text = structure_to_cif_text(make_structure(4, all_atom=False), conect=False)
        assert "_struct_conn" not in text

    def test_connectivity_is_written_once_for_all_models(self) -> None:
        text = structure_to_cif_text([make_structure(4, all_atom=False) for _ in range(3)])
        assert text.count("_struct_conn.id") == 1

    def test_a_single_residue_has_no_bonds_and_no_empty_loop(self) -> None:
        text = structure_to_cif_text(make_structure(1, all_atom=False))
        assert "_struct_conn" not in text


# ---------------------------------------------------------------------------
# Feature parity with the PDB writer
# ---------------------------------------------------------------------------


class TestFeatureParity:
    def test_ca_only_writes_exactly_one_ca_per_residue(self, tmp_path: Path) -> None:
        path = tmp_path / "ca.cif"
        write_cif(make_structure(5, all_atom=True), path, ca_only=True)
        structure = read_cif(path)
        assert structure.n_atoms == 5
        assert {str(a) for a in structure.atom_name} == {"CA"}

    def test_annotate_regions_encodes_folded_and_disordered(self, tmp_path: Path) -> None:
        structure = make_structure(6)
        structure.chains[0].domains = [
            Domain(structure, Span(0, 3), DomainKind.FOLDED),
            Domain(structure, Span(3, 6), DomainKind.IDR),
        ]
        path = tmp_path / "annot.cif"
        write_cif(structure, path, annotate_regions=True)
        back = read_cif(path)
        assert back.b_factor[0] == BETA_FOLDED
        assert back.b_factor[-1] == BETA_DISORDERED

    def test_box_writes_a_cell_and_symmetry(self) -> None:
        text = structure_to_cif_text(make_structure(2), box=DEFAULT_BOX_DIMENSIONS)
        assert "_cell.length_a" in text
        assert "_symmetry.space_group_name_H-M" in text

    def test_box_rejects_non_positive_dimensions(self) -> None:
        with pytest.raises(GeometryError, match="positive and finite"):
            structure_to_cif_text(make_structure(2), box=(0.0, 10.0, 10.0))

    def test_seqres_writes_entity_poly_seq_for_written_residues(self) -> None:
        text = structure_to_cif_text(make_structure(4, all_atom=False), seqres=True)
        assert "_entity_poly_seq.mon_id" in text
        mon_rows = [
            line for line in text.splitlines() if line.split()[:2] == ["1", "1"] and "ALA" in line
        ]
        assert mon_rows, "entity 1, residue 1 should be present"


# ---------------------------------------------------------------------------
# What mmCIF can represent that PDB cannot
# ---------------------------------------------------------------------------


class TestMmcifOnlyCapabilities:
    def test_multi_character_chain_ids_survive_without_remapping(self, tmp_path: Path) -> None:
        # The PDB writer must remap "AAA" onto a single-character column; mmCIF keeps it.
        path = tmp_path / "wide_chain.cif"
        write_cif(make_structure(3, all_atom=False, chain_id="AAA"), path)
        assert [c.chain_id for c in read_cif(path).chains] == ["AAA"]

    def test_coordinates_beyond_the_pdb_range_are_written(self, tmp_path: Path) -> None:
        # 12345.678 overflows the PDB %8.3f field; mmCIF has no such limit.
        structure = Structure.from_atom_records(
            xyz=np.array([[12345.678, 0.0, 0.0], [12349.478, 0.0, 0.0]]),
            atom_name=["CA", "CA"],
            element=["C", "C"],
            residue_name=["ALA", "GLY"],
            residue_number=[1, 2],
            chain_id=["A", "A"],
        )
        path = tmp_path / "far.cif"
        write_cif(structure, path, ca_only=True)
        assert np.allclose(read_cif(path).xyz[0], [12345.678, 0.0, 0.0])

    def test_atom_names_with_a_prime_are_quoted_and_round_trip(self, tmp_path: Path) -> None:
        structure = Structure.from_atom_records(
            xyz=np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]]),
            atom_name=["O5'", "CA"],
            element=["O", "C"],
            residue_name=["ALA", "ALA"],
            residue_number=[1, 1],
            chain_id=["A", "A"],
        )
        path = tmp_path / "prime.cif"
        write_cif(structure, path)
        assert '"O5\'"' in path.read_text()
        assert "O5'" in [str(a) for a in read_cif(path).atom_name]


# ---------------------------------------------------------------------------
# Failure modes
# ---------------------------------------------------------------------------


class TestLongChainIds:
    """A biological assembly names its copies ``I0-10``, ``I0-11``: five characters."""

    def assembly(self) -> Structure:
        return Structure.from_atom_records(
            xyz=np.arange(12, dtype=float).reshape(4, 3) * 2.0,
            atom_name=["CA"] * 4,
            element=["C"] * 4,
            residue_name=["ALA"] * 4,
            residue_number=[1, 2, 1, 2],
            chain_id=["I0-10", "I0-10", "I0-11", "I0-11"],
        )

    def test_they_are_written_as_they_are_and_read_back(self, tmp_path: Path) -> None:
        s = self.assembly()
        path = tmp_path / "assembly.cif"
        write_cif(s, path)
        back = read_cif(path)
        assert [(chain.chain_id, len(chain)) for chain in back.chains] == [
            ("I0-10", 2),
            ("I0-11", 2),
        ]
        assert not any("share a chain id" in note for note in s.notes)

    def test_gemmi_reads_the_same_two_chains(self, tmp_path: Path) -> None:
        gemmi = pytest.importorskip("gemmi")
        path = tmp_path / "assembly.cif"
        write_cif(self.assembly(), path)
        assert [chain.name for chain in gemmi.read_structure(str(path))[0]] == ["I0-10", "I0-11"]


class TestFailureModes:
    def test_non_finite_coordinates_are_refused(self, tmp_path: Path) -> None:
        structure = Structure.from_atom_records(
            xyz=np.array([[0.0, 0.0, 0.0], [np.nan, 0.0, 0.0]]),
            atom_name=["CA", "CA"],
            element=["C", "C"],
            residue_name=["ALA", "GLY"],
            residue_number=[1, 2],
            chain_id=["A", "A"],
        )
        with pytest.raises(GeometryError, match="non-finite"):
            write_cif(structure, tmp_path / "nan.cif", ca_only=True)

    def test_empty_sequence_is_refused(self, tmp_path: Path) -> None:
        with pytest.raises(EmptyStructureError):
            write_cif([], tmp_path / "empty.cif")

    def test_a_missing_directory_is_reported(self, tmp_path: Path) -> None:
        with pytest.raises(StructureFileError, match="does not exist"):
            write_cif(make_structure(2), tmp_path / "nope" / "out.cif")

    def test_a_directory_path_is_reported(self, tmp_path: Path) -> None:
        with pytest.raises(StructureFileError, match="existing directory"):
            write_cif(make_structure(2), tmp_path)

    def test_a_bare_relative_filename_works(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.chdir(tmp_path)
        write_cif(make_structure(2, all_atom=False), "bare.cif")
        assert (tmp_path / "bare.cif").is_file()


# ---------------------------------------------------------------------------
# write_structure dispatch
# ---------------------------------------------------------------------------


class TestWriteStructureDispatch:
    def test_cif_extension_writes_mmcif(self, tmp_path: Path) -> None:
        path = tmp_path / "out.cif"
        write_structure(make_structure(3, all_atom=False), path)
        assert path.read_text().startswith("data_")

    def test_mmcif_extension_writes_mmcif(self, tmp_path: Path) -> None:
        path = tmp_path / "out.mmcif"
        write_structure(make_structure(3, all_atom=False), path)
        assert path.read_text().startswith("data_")

    def test_pdb_extension_writes_pdb(self, tmp_path: Path) -> None:
        path = tmp_path / "out.pdb"
        write_structure(make_structure(3, all_atom=False), path)
        first = path.read_text().splitlines()[0]
        assert first.startswith(("ATOM", "MODEL", "SEQRES", "CRYST"))

    def test_dispatch_forwards_ca_only(self, tmp_path: Path) -> None:
        path = tmp_path / "out.cif"
        write_structure(make_structure(4, all_atom=True), path, ca_only=True)
        assert read_cif(path).n_atoms == 4

    def test_gz_suffix_dispatches_on_the_inner_extension(self, tmp_path: Path) -> None:
        # "out.cif.gz" must write mmCIF, not PDB records under a .cif.gz name -- and it must
        # write gzip. This test used to assert ``path.read_text().startswith("data_")``: the
        # writers did not compress, so a ``.gz`` name held plain text that ``gunzip`` rejects
        # and that ``read_structure`` could not read back for ``.pdb.gz``. A ``.gz`` name now
        # holds gzip, so the mmCIF is what is inside it.
        path = tmp_path / "out.cif.gz"
        write_structure(make_structure(3, all_atom=False), path)
        assert path.read_bytes()[:2] == b"\x1f\x8b"
        assert gzip.decompress(path.read_bytes()).startswith(b"data_")
        from dodo.io import read_structure

        assert read_structure(path).n_residues == 3

    def test_one_file_per_structure_keeps_the_format_extension_last(self, tmp_path: Path) -> None:
        """``out.cif.gz`` numbers as ``out_1.cif.gz``, which a reader still recognises by name."""
        frames = [make_structure(2), make_structure(3)]
        write_cif(frames, tmp_path / "out.cif.gz", models_as_frames=False)
        assert sorted(p.name for p in tmp_path.iterdir()) == ["out_1.cif.gz", "out_2.cif.gz"]
        assert read_cif(tmp_path / "out_2.cif.gz").n_residues == 3


# ---------------------------------------------------------------------------
# label_seq_id semantics -- the confirmed review findings
# ---------------------------------------------------------------------------


def _atom_columns(text: str) -> list[list[str]]:
    return [line.split() for line in atom_site_rows(text)]


class TestLabelSeqId:
    """``label_seq_id`` is the 1-based monomer index, not the author number.

    Using the author number silently drops connectivity: two residues sharing an author
    number but differing by insertion code get the same key, and a reader resolving
    ``_struct_conn`` on ``(asym, seq, atom)`` then cannot tell them apart.
    """

    def test_label_seq_id_is_a_contiguous_1_based_index(self) -> None:
        text = structure_to_cif_text(make_structure(3, all_atom=False, first_residue_number=100))
        rows = _atom_columns(text)
        assert [r[8] for r in rows] == ["1", "2", "3"], "label_seq_id counts from 1"
        assert [r[15] for r in rows] == ["100", "101", "102"], "auth_seq_id keeps the author number"

    def test_insertion_codes_get_distinct_label_seq_ids(self) -> None:
        structure = Structure.from_atom_records(
            xyz=np.array([[0.0, 0, 0], [3.8, 0, 0], [7.6, 0, 0]]),
            atom_name=["CA", "CA", "CA"],
            element=["C", "C", "C"],
            residue_name=["ALA", "GLY", "SER"],
            residue_number=[1, 1, 2],
            chain_id=["A", "A", "A"],
            insertion_code=["", "A", ""],
        )
        rows = _atom_columns(structure_to_cif_text(structure))
        assert [r[8] for r in rows] == ["1", "2", "3"], "distinct label_seq_id per residue"
        assert [r[15] for r in rows] == ["1", "1", "2"], "author number repeats, as it should"

    def test_entity_poly_seq_num_equals_label_seq_id(self) -> None:
        text = structure_to_cif_text(
            make_structure(3, all_atom=False, first_residue_number=100), seqres=True
        )
        label_seq = [r[8] for r in _atom_columns(text)]
        nums = [
            line.split()[1]
            for line in text.splitlines()
            if line.split()[:1] == ["1"] and line.strip().endswith(" n")
        ]
        assert label_seq == nums == ["1", "2", "3"]

    def test_struct_conn_partners_resolve_under_insertion_codes(self, tmp_path: Path) -> None:
        gemmi = pytest.importorskip("gemmi")
        structure = Structure.from_atom_records(
            xyz=np.array([[0.0, 0, 0], [3.8, 0, 0], [7.6, 0, 0]]),
            atom_name=["CA", "CA", "CA"],
            element=["C", "C", "C"],
            residue_name=["ALA", "GLY", "SER"],
            residue_number=[1, 1, 2],
            chain_id=["A", "A", "A"],
            insertion_code=["", "A", ""],
        )
        path = tmp_path / "ins.cif"
        write_cif(structure, path)
        model = gemmi.read_structure(str(path))[0]
        connections = gemmi.read_structure(str(path)).connections
        assert len(connections) == 2
        unresolved = sum(
            model.find_cra(c.partner1).atom is None or model.find_cra(c.partner2).atom is None
            for c in connections
        )
        assert unresolved == 0, "every _struct_conn partner must resolve to exactly one atom"


class TestSubstitutionNote:
    def _missing_occ_and_b(self, n_residues: int) -> Structure:
        names = ("N", "CA", "C", "O")
        offs = ((-1.0, 0.3), (0.0, 0.0), (1.5, 0.3), (1.6, 1.5))
        xyz, atom_name, element, resname, resnum, chain = [], [], [], [], [], []
        for i in range(n_residues):
            for name, (dx, dy) in zip(names, offs, strict=True):
                xyz.append([i * 3.8 + dx, dy, 0.0])
                atom_name.append(name)
                element.append(name[0])
                resname.append("ALA")
                resnum.append(i + 1)
                chain.append("A")
        return Structure.from_atom_records(
            xyz=np.array(xyz),
            atom_name=atom_name,
            element=element,
            residue_name=resname,
            residue_number=resnum,
            chain_id=chain,
            b_factor=[np.nan] * len(atom_name),
            occupancy=[np.nan] * len(atom_name),
        )

    def test_counted_per_residue_not_per_atom(self) -> None:
        structure = self._missing_occ_and_b(1)
        structure.notes.clear()
        structure_to_cif_text(structure)
        note = next(n for n in structure.notes if "occupancy/B-factor" in n)
        # One residue missing both -> 2, not 8 (would be 4 atoms x 2 fields).
        assert note.startswith("2 "), note

    def test_not_multiplied_by_model_count(self) -> None:
        frames = [self._missing_occ_and_b(1) for _ in range(3)]
        frames[0].notes.clear()
        structure_to_cif_text(frames)
        note = next(n for n in frames[0].notes if "occupancy/B-factor" in n)
        assert note.startswith("2 "), note  # not 6


# ---------------------------------------------------------------------------
# Independent validation with a third-party mmCIF parser, when installed
# ---------------------------------------------------------------------------


class TestExternalParser:
    def test_biotite_reads_every_model_and_atom(self, tmp_path: Path) -> None:
        pdbx = pytest.importorskip("biotite.structure.io.pdbx")
        frames = [
            make_structure(4, all_atom=False, base_offset=offset) for offset in (0.0, 7.0, 14.0)
        ]
        path = tmp_path / "biotite.cif"
        write_cif(frames, path, ca_only=True)
        cif = pdbx.CIFFile.read(str(path))
        stack = pdbx.get_structure(cif)
        assert stack.stack_depth() == 3
        assert stack.array_length() == 4
        assert np.allclose(stack.coord[1][0], [7.0, 0.0, 0.0])

    def test_a_pdb_named_cif_is_not_mmcif(self, tmp_path: Path) -> None:
        # Guards the premise: the old behaviour -- PDB records in a .cif -- really is not
        # readable as mmCIF, which is why this writer had to exist.
        from dodo.io import write_pdb

        path = tmp_path / "fake.cif"
        write_pdb(make_structure(3, all_atom=False), path)
        with pytest.raises(UnsupportedFormatError, match="PDB format, not mmCIF"):
            read_cif(path)


# ---------------------------------------------------------------------------
# Chains that share a chain id
# ---------------------------------------------------------------------------


def two_chains_named_a() -> Structure:
    """Two five-residue CA traces, both called ``A``, as a PDB keeps apart with a TER record."""
    from dodo.io import parse_pdb_lines

    lines: list[str] = []
    for copy in range(2):
        for i in range(1, 6):
            lines.append(
                f"ATOM  {5 * copy + i:>5}  CA  ALA A{i:>4}    "
                f"{3.8 * i:8.3f}{30.0 * copy:8.3f}{0.0:8.3f}  1.00  0.00           C"
            )
        lines.append("TER")
    return parse_pdb_lines(lines)


class TestChainsThatShareAnId:
    """mmCIF has no TER: two chains written under one id are one chain to every reader.

    DODO read its own output back as one ten-residue chain, gemmi merged the two chains'
    residues into five, and biotite refused the file -- "The covalent bond in the 'struct_conn'
    category at index 0 cannot be unambiguously assigned" -- because the two chains' bonds were
    written as identical rows.
    """

    def test_each_chain_gets_an_id_of_its_own(self) -> None:
        s = two_chains_named_a()
        assert [chain.chain_id for chain in s.chains] == ["A", "A"]
        rows = [line.split() for line in atom_site_rows(structure_to_cif_text(s))]
        label_asym, auth_asym = {row[6] for row in rows[:5]}, {row[17] for row in rows[:5]}
        assert label_asym == auth_asym == {"A"}, "the first chain keeps its id"
        assert {row[6] for row in rows[5:]} == {row[17] for row in rows[5:]} == {"A-2"}
        assert any("A->A-2" in note for note in s.notes)

    def test_struct_conn_rows_are_all_different(self) -> None:
        text = structure_to_cif_text(two_chains_named_a())
        bonds = [line.split()[2:] for line in text.splitlines() if line.startswith("covale")]
        assert len(bonds) == 8
        assert len({tuple(bond) for bond in bonds}) == 8

    def test_dodo_reads_two_chains(self, tmp_path: Path) -> None:
        path = tmp_path / "two.cif"
        write_cif(two_chains_named_a(), path)
        back = read_cif(path)
        assert [(chain.chain_id, len(chain)) for chain in back.chains] == [("A", 5), ("A-2", 5)]
        assert not any("more than one run" in note for note in back.notes)

    def test_gemmi_reads_two_chains(self, tmp_path: Path) -> None:
        gemmi = pytest.importorskip("gemmi")
        path = tmp_path / "two.cif"
        write_cif(two_chains_named_a(), path)
        structure = gemmi.read_structure(str(path))
        assert [(chain.name, len(chain)) for chain in structure[0]] == [("A", 5), ("A-2", 5)]
        assert len(structure.connections) == 8

    def test_biotite_reads_two_chains_and_every_bond(self, tmp_path: Path) -> None:
        pdbx = pytest.importorskip("biotite.structure.io.pdbx")
        struc = pytest.importorskip("biotite.structure")
        path = tmp_path / "two.cif"
        write_cif(two_chains_named_a(), path)
        atoms = pdbx.get_structure(pdbx.CIFFile.read(str(path)), model=1, include_bonds=True)
        assert struc.get_chain_count(atoms) == 2
        assert struc.get_residue_count(atoms) == 10
        assert atoms.bonds.get_bond_count() == 8

    def test_a_copy_number_never_collides_with_a_real_chain(self) -> None:
        """A structure that already has a chain called ``A-2`` gets ``A-3`` for the second ``A``."""
        s = Structure.from_atom_records(
            xyz=np.arange(18, dtype=float).reshape(6, 3) * 2.0,
            atom_name=["CA"] * 6,
            element=["C"] * 6,
            residue_name=["ALA"] * 6,
            residue_number=[1, 2, 1, 2, 1, 2],
            chain_id=["A", "A", "A-2", "A-2", "Q", "Q"],
        )
        s.chains[2].chain_id = "A"
        rows = [line.split() for line in atom_site_rows(structure_to_cif_text(s))]
        assert [row[17] for row in rows[::2]] == ["A", "A-2", "A-3"]

    def test_distinct_ids_are_written_as_they_are(self) -> None:
        s = make_structure(2, chain_id="A")
        assert {line.split()[17] for line in atom_site_rows(structure_to_cif_text(s))} == {"A"}
        assert not any("share a chain id" in note for note in s.notes)


# ---------------------------------------------------------------------------
# STAR placeholders, entity tables, and what round-trips because of them
# ---------------------------------------------------------------------------


class TestPlaceholdersAreQuoted:
    @pytest.mark.parametrize("chain_id", [".", "?"])
    def test_a_chain_id_that_is_a_star_placeholder_survives(self, chain_id: str) -> None:
        """Bare, ``.`` and ``?`` mean "inapplicable" and "unknown", not the characters.

        A chain called ``.`` was written as a chain with no id: DODO refused its own output
        ("auth_asym_id is a placeholder") and gemmi read the id as empty.
        """
        text = structure_to_cif_text(make_structure(2, chain_id=chain_id))
        assert f"'{chain_id}'" in atom_site_rows(text)[0].split()
        assert [chain.chain_id for chain in parse_cif_text(text).chains] == [chain_id]


class TestEntityTables:
    def test_every_chain_is_declared_a_polymer_entity(self) -> None:
        s = Structure.from_atom_records(
            xyz=np.arange(12, dtype=float).reshape(4, 3) * 2.0,
            atom_name=["CA"] * 4,
            element=["C"] * 4,
            residue_name=["ALA"] * 4,
            residue_number=[1, 2, 1, 2],
            chain_id=["A", "A", "BB", "BB"],
        )
        blocks = structure_to_cif_text(s).split("#\n")
        entity = next(block for block in blocks if "_entity.id" in block)
        entity_poly = next(block for block in blocks if "_entity_poly.entity_id" in block)
        assert entity.splitlines()[-2:] == ["1 polymer", "2 polymer"]
        assert [line.split() for line in entity_poly.splitlines()[-2:]] == [
            ["1", "polypeptide(L)", "A"],
            ["2", "polypeptide(L)", "BB"],
        ]

    def test_seqres_round_trips_the_sequence(self, tmp_path: Path) -> None:
        """``seqres=True`` wrote ``_entity_poly_seq`` and nothing that tied it to a chain.

        DODO read the file back with ``full_sequence = None`` (the PDB writer's SEQRES did
        round-trip), and gemmi found the entity had a sequence of length zero.
        """
        path = tmp_path / "seqres.cif"
        s = make_structure(6)
        write_cif(s, path, seqres=True)
        back = read_cif(path)
        assert back.chains[0].full_sequence == s.sequence == "AAAAAA"

    def test_gemmi_finds_the_entity_sequence(self, tmp_path: Path) -> None:
        gemmi = pytest.importorskip("gemmi")
        path = tmp_path / "seqres.cif"
        write_cif(make_structure(6), path, seqres=True)
        structure = gemmi.read_structure(str(path))
        assert [len(entity.full_sequence) for entity in structure.entities] == [6]
        assert structure.entities[0].entity_type == gemmi.EntityType.Polymer

    def test_a_modified_residue_dodo_kept_comes_back_from_its_own_output(self) -> None:
        """Written as HETATM, as a modified residue should be, and read back as a residue.

        The residue is one DODO has no one-letter code for (sulfotyrosine; this used KCX until
        KCX was given one). Without the entity table nothing in the file says the row is
        polymer; the reader would fall back to the component id and drop it.
        """
        assert "TYS" not in THREE_TO_ONE
        s = make_structure(3)
        s.residue_name[1] = "TYS"
        text = structure_to_cif_text(s)
        assert [row.split()[0] for row in atom_site_rows(text)[4:8]] == ["HETATM"] * 4
        back = parse_cif_text(text)
        assert back.residue_name.tolist() == ["ALA", "TYS", "ALA"]
        assert back.sequence == "AXA"

    def test_a_modified_residue_in_the_table_keeps_its_record_type_and_its_letter(self) -> None:
        """KCX is HETATM in a deposited file, and HETATM in what DODO writes; it reads ``K``.

        Residues in the table used to be written as ATOM -- MSE and SEP always were -- so KCX
        changed record type the day it was given a letter.
        """
        assert THREE_TO_ONE["KCX"] == "K"
        s = make_structure(3)
        s.residue_name[1] = "KCX"
        text = structure_to_cif_text(s, seqres=True)
        groups = [row.split()[0] for row in atom_site_rows(text)]
        assert groups == ["ATOM"] * 4 + ["HETATM"] * 4 + ["ATOM"] * 4
        back = parse_cif_text(text)
        assert back.residue_name.tolist() == ["ALA", "KCX", "ALA"]
        assert back.sequence == back.chains[0].full_sequence == "AKA"

    @pytest.mark.parametrize("name", ["MSE", "SEP", "TPO", "PTR", "HYP"])
    def test_every_modified_residue_is_a_hetatm_row(self, name: str) -> None:
        text = structure_to_cif_text(make_structure(2, residue_name=name))
        assert {row.split()[0] for row in atom_site_rows(text)} == {"HETATM"}
        assert parse_cif_text(text).n_residues == 2


class TestForceFieldResidueNames:
    @pytest.mark.parametrize(
        "name", ["HIE", "HID", "HIP", "HSD", "HSE", "HSP", "CYX", "ASH", "GLH"]
    )
    def test_they_are_written_as_atom_records_and_read_back(self, name: str) -> None:
        """These used to be written as HETATM -- and then dropped when DODO read its own file."""
        text = structure_to_cif_text(make_structure(3, residue_name=name))
        assert {row.split()[0] for row in atom_site_rows(text)} == {"ATOM"}
        assert parse_cif_text(text).n_residues == 3


# ---------------------------------------------------------------------------
# A multi-model file is written a model at a time
# ---------------------------------------------------------------------------


def frames_at(base: Structure, coordinates: list[list[float]]) -> list[Structure]:
    """Return one copy of ``base`` per row of ``coordinates``, every atom at x = y = z = value."""
    frames = []
    for row in coordinates:
        frame = base.copy()
        frame.xyz[:] = np.asarray(row, dtype=np.float64)[:, None]
        frames.append(frame)
    return frames


def atom_site_cells(text: str) -> list[list[tuple[int, str]]]:
    """Return, for every ``_atom_site`` row, each cell with the column it starts at in the line."""
    import re

    return [
        [(match.start(), match.group()) for match in re.finditer(r"\S+", line)]
        for line in atom_site_rows(text)
    ]


class TestAnEnsembleIsWrittenAModelAtATime:
    """Every row of every model used to be built, twice over, before any was written.

    MEASURED on 200 models of 9,656 atoms: 2.3 GB beyond the models to write a 169 MB file,
    and 7.7 s; 46 MB and 1.8 s now, for the same bytes. Padding a column needs its widest cell,
    which is why every row was wanted at once; the widths are now worked out without the rows.
    """

    @pytest.mark.parametrize("name", ["out.cif", "out.cif.gz"])
    def test_memory_does_not_grow_with_the_number_of_models(
        self, tmp_path: Path, name: str
    ) -> None:
        import tracemalloc

        def peak(n_models: int) -> int:
            frames = frames_at(make_structure(40), [[0.1 * k] * 160 for k in range(n_models)])
            tracemalloc.start()
            try:
                write_cif(frames, tmp_path / name)
                return tracemalloc.get_traced_memory()[1]
            finally:
                tracemalloc.stop()

        # Four times the models: four times the memory before, the same now.
        assert peak(160) < 1.5 * peak(40)

    #: Coordinates chosen for the width of what they print as: a negative zero and a negative
    #: that rounds to zero both print with a sign, 9.9996 rounds up into another digit, and the
    #: widest value of all is in the LAST model only.
    AWKWARD: ClassVar[list[list[float]]] = [
        [0.0, -0.0, 1.5, 9.9994],
        [-0.0004, 0.0004, 9.9996, -9.9996],
        [99.9996, -1.5, 0.5, 2.25],
        [3.0, -123456.789, 1234.5, 0.001],
    ]

    def test_columns_are_aligned_over_all_models_and_no_wider_than_their_widest_cell(self) -> None:
        """What padding a loop means, checked on the text without knowing how it was produced."""
        base = make_structure(4, all_atom=False)
        text = structure_to_cif_text(frames_at(base, self.AWKWARD))
        rows = atom_site_cells(text)
        assert len(rows) == 16
        starts = {tuple(start for start, _ in row) for row in rows}
        assert len(starts) == 1  # every cell of a column begins at the same place in its line
        (columns,) = starts
        for position in range(len(columns) - 1):
            widest = max(len(row[position][1]) for row in rows)
            # One space after the widest cell, and so no column padded beyond what it needs.
            assert columns[position + 1] - columns[position] == widest + 1

    def test_the_serial_column_is_as_wide_as_the_last_serial(self) -> None:
        """Model 1's serials are one digit; the column has to fit the last model's four."""
        base = make_structure(4, all_atom=False)
        text = structure_to_cif_text(frames_at(base, [[float(k)] * 4 for k in range(300)]))
        rows = atom_site_cells(text)
        assert [row[1][1] for row in rows] == [str(serial) for serial in range(1, 1201)]
        assert len({tuple(start for start, _ in row) for row in rows}) == 1
        assert rows[0][2][0] - rows[0][1][0] == len("1200") + 1

    def test_every_coordinate_is_the_one_its_model_holds(self) -> None:
        base = make_structure(4, all_atom=False)
        text = structure_to_cif_text(frames_at(base, self.AWKWARD))
        x_column = 10
        written = [row[x_column][1] for row in atom_site_cells(text)]
        assert written == [f"{value:.3f}" for row in self.AWKWARD for value in row]

    def test_a_model_with_annotations_of_its_own_is_written_with_them(self) -> None:
        """A later model is model 1's rows with new coordinates only when nothing else differs."""
        frames = frames_at(make_structure(3, all_atom=False), [[1.0] * 3, [2.0] * 3, [3.0] * 3])
        frames[1].b_factor[:] = 1234.5
        frames[2].occupancy[:] = 0.25
        frames[2].element[:] = "SE"
        rows = atom_site_cells(structure_to_cif_text(frames))
        columns = {"type_symbol": 2, "occupancy": 13, "B_iso_or_equiv": 14, "model": 19}
        by_model = {
            model: [row for row in rows if row[columns["model"]][1] == model] for model in "123"
        }
        assert {row[columns["B_iso_or_equiv"]][1] for row in by_model["1"]} == {"0.00"}
        assert {row[columns["B_iso_or_equiv"]][1] for row in by_model["2"]} == {"1234.50"}
        assert {row[columns["occupancy"]][1] for row in by_model["3"]} == {"0.25"}
        assert {row[columns["type_symbol"]][1] for row in by_model["3"]} == {"SE"}
        assert {row[columns["type_symbol"]][1] for row in by_model["2"]} == {"C"}
        # ... and the wider cells of the later models moved the columns of the first.
        assert len({tuple(start for start, _ in row) for row in rows}) == 1

    def test_the_file_is_the_text(self, tmp_path: Path) -> None:
        frames = frames_at(make_structure(4, all_atom=False), self.AWKWARD)
        write_cif(frames, tmp_path / "out.cif")
        write_cif(frames, tmp_path / "out.cif.gz")
        text = structure_to_cif_text(frames)
        assert (tmp_path / "out.cif").read_text() == text
        assert gzip.decompress((tmp_path / "out.cif.gz").read_bytes()).decode() == text

    @pytest.mark.parametrize("spoil", ["not finite", "no domains", "unquotable"])
    def test_a_later_model_that_cannot_be_written_leaves_the_file_that_was_there(
        self, tmp_path: Path, spoil: str
    ) -> None:
        """Nothing is opened until every model is known to be writable."""
        frames = frames_at(make_structure(3, all_atom=False), [[1.0] * 3, [2.0] * 3, [3.0] * 3])
        for frame in frames:
            frame.chains[0].domains = [
                Domain(structure=frame, span=Span(0, 3), kind=DomainKind.FOLDED)
            ]
        if spoil == "not finite":
            frames[2].xyz[1, 1] = float("inf")
        elif spoil == "no domains":
            frames[2].chains[0].domains = []
        else:
            frames[2].element[1] = "'\""
        out = tmp_path / "out.cif"
        out.write_text("what was there before\n")
        with pytest.raises((GeometryError, InvalidRegionError, StructureFileError)):
            write_cif(frames, out, annotate_regions=spoil == "no domains")
        assert out.read_text() == "what was there before\n"


# ---------------------------------------------------------------------------
# Connectivity the caller already knows
# ---------------------------------------------------------------------------


def struct_conn_pairs(text: str) -> list[tuple[str, str]]:
    """Return each ``_struct_conn`` row as ``(seq:atom, seq:atom)`` of its two partners."""
    pairs = []
    for line in text.splitlines():
        if line.startswith("covale"):
            cells = line.split()
            pairs.append((f"{cells[4]}:{cells[5]}", f"{cells[9]}:{cells[10]}"))
    return pairs


class TestBondsGivenByTheCaller:
    """``bonded_to_next`` replaces the distance test, exactly as it does for the PDB writer."""

    @staticmethod
    def _stretched() -> Structure:
        structure = make_structure(4, all_atom=False)
        structure.xyz[2:, 0] += 6.0  # the bond between residues 2 and 3 is now 9.8 A long
        return structure

    def test_without_it_a_junction_is_decided_by_distance(self) -> None:
        pairs = struct_conn_pairs(structure_to_cif_text(self._stretched()))
        assert pairs == [("1:CA", "2:CA"), ("3:CA", "4:CA")]

    def test_a_junction_the_caller_calls_bonded_is_written_whatever_its_length(self) -> None:
        text = structure_to_cif_text(self._stretched(), bonded_to_next=[True, True, True])
        assert struct_conn_pairs(text) == [("1:CA", "2:CA"), ("2:CA", "3:CA"), ("3:CA", "4:CA")]

    def test_a_junction_the_caller_calls_broken_is_not_written(self) -> None:
        text = structure_to_cif_text(
            make_structure(4, all_atom=False), bonded_to_next=[False, True, False]
        )
        assert struct_conn_pairs(text) == [("2:CA", "3:CA")]

    def test_a_multi_model_file_records_the_bonds_given_not_those_of_its_first_model(
        self, tmp_path: Path
    ) -> None:
        frames = [self._stretched(), make_structure(4, all_atom=False)]
        write_structure(frames, tmp_path / "given.cif", bonded_to_next=np.ones(3, dtype=bool))
        write_structure(frames, tmp_path / "by_distance.cif")
        assert len(struct_conn_pairs((tmp_path / "given.cif").read_text())) == 3
        assert len(struct_conn_pairs((tmp_path / "by_distance.cif").read_text())) == 2

    def test_it_has_to_be_one_boolean_per_junction(self) -> None:
        from dodo.exceptions import InvalidParameterError

        with pytest.raises(InvalidParameterError, match=r"bonded_to_next must be 3 booleans"):
            structure_to_cif_text(make_structure(4, all_atom=False), bonded_to_next=[True])


# ---------------------------------------------------------------------------
# Chains with no id
# ---------------------------------------------------------------------------


def chains_with_ids(*chain_ids: str) -> Structure:
    """Return two-residue CA chains, one per id given, in the order given."""
    xyz, ids, numbers = [], [], []
    for position, chain_id in enumerate(chain_ids):
        for residue in range(2):
            xyz.append([3.8 * residue, 10.0 * position, 0.0])
            # from_atom_records tells chains apart by their ids, so a blank one needs a
            # stand-in until the chains exist.
            ids.append(chain_id or f"blank{position}")
            numbers.append(residue + 1)
    structure = Structure.from_atom_records(
        xyz=np.array(xyz),
        atom_name=["CA"] * len(ids),
        element=["C"] * len(ids),
        residue_name=["GLY"] * len(ids),
        residue_number=numbers,
        chain_id=ids,
    )
    for chain, chain_id in zip(structure.chains, chain_ids, strict=True):
        chain.chain_id = chain_id
    return structure


class TestChainsWithNoId:
    """A blank chain id is written as a number, and -- which it was not -- that is said."""

    @staticmethod
    def _unset_notes(structure: Structure) -> list[str]:
        return [note for note in structure.notes if "have no chain id" in note]

    def test_the_premise_two_chains_with_blank_ids(self) -> None:
        structure = chains_with_ids("", "")
        assert [chain.chain_id for chain in structure.chains] == ["", ""]
        assert structure.n_residues == 4

    def test_each_is_written_under_its_position_and_a_note_says_so(self) -> None:
        structure = chains_with_ids("", "")
        text = structure_to_cif_text(structure)
        assert [chain.chain_id for chain in parse_cif_text(text).chains] == ["1", "2"]
        (note,) = self._unset_notes(structure)
        assert note.startswith("2 chain(s) have no chain id.")
        assert "(unset)->1, (unset)->2" in note

    def test_chains_that_have_ids_are_not_mentioned(self) -> None:
        structure = chains_with_ids("B", "", "A")
        text = structure_to_cif_text(structure)
        assert [chain.chain_id for chain in parse_cif_text(text).chains] == ["B", "2", "A"]
        (note,) = self._unset_notes(structure)
        assert note.startswith("1 chain(s) have no chain id.")
        assert note.endswith("(unset)->2.")

    def test_a_number_another_chain_already_has_is_not_given_twice(self) -> None:
        """The blank chain is second, and a chain called "2" exists: it must not become "2"."""
        structure = chains_with_ids("2", "")
        text = structure_to_cif_text(structure)
        assert [chain.chain_id for chain in parse_cif_text(text).chains] == ["2", "2-2"]
        (note,) = self._unset_notes(structure)
        assert "(unset)->2-2" in note
        # It had no id to share, so it is not reported as sharing one.
        assert not any("share a chain id" in note for note in structure.notes)

    def test_nothing_is_said_when_every_chain_has_an_id(self) -> None:
        structure = chains_with_ids("A", "B")
        structure_to_cif_text(structure)
        assert self._unset_notes(structure) == []

    def test_every_model_of_an_ensemble_carries_the_note(self) -> None:
        frames = [chains_with_ids("", "") for _ in range(3)]
        structure_to_cif_text(frames)
        assert [len(self._unset_notes(frame)) for frame in frames] == [1, 1, 1]
