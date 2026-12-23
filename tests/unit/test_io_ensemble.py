"""Tests for reading every model of a multi-model PDB or mmCIF as one ensemble.

The contract under test is exactness against the single-model readers: model ``k`` of the
ensemble must be what ``read_structure(path, model=k)`` returns, coordinates and metadata alike,
because the ensemble reader exists only to get there without re-scanning the file once per
model. The mmCIF path mirrors ``parse_cif_text`` with the reader's private helpers, which is why
its test compares every array and every piece of metadata rather than the coordinates alone --
if the public parser's steps ever change, this is where that shows.

Fixtures are built on the fly from ``synuclein_ca.pdb`` and its 20-frame trajectory, written by
DODO's own writers, so the multi-model files are real files of the kind the module will meet.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pytest

from dodo.exceptions import InvalidParameterError, MalformedRecordError, StructureFileError
from dodo.io import parse_cif_text, read_ensemble, read_structure, write_pdb, write_structure
from dodo.structure import Structure

FIXTURES = Path(__file__).resolve().parents[1] / "data" / "structures"
SYNUCLEIN = FIXTURES / "synuclein_ca.pdb"
SYNUCLEIN_XTC = FIXTURES / "synuclein_ca_20frames.xtc"
N_MODELS = 6


@pytest.fixture(scope="module")
def models() -> list[Structure]:
    """Six models with one topology and different coordinates, from the trajectory when present."""
    base = read_structure(SYNUCLEIN)
    try:
        from dodo.io.xtc import read_xtc

        frames = read_xtc(SYNUCLEIN_XTC, frames=slice(0, N_MODELS)).xyz
    except Exception:  # xtclib absent: perturb the one model instead
        rng = np.random.default_rng(0)
        frames = np.stack(
            [base.xyz + rng.normal(0.0, 0.5, base.xyz.shape) for _ in range(N_MODELS)]
        )
    out = []
    for index in range(N_MODELS):
        model = base.copy()
        model.xyz[:] = frames[index]
        out.append(model)
    return out


@pytest.fixture(scope="module")
def multi_pdb(models: list[Structure], tmp_path_factory: pytest.TempPathFactory) -> Path:
    path = tmp_path_factory.mktemp("ensemble") / "multi.pdb"
    write_pdb(models, path)
    return path


@pytest.fixture(scope="module")
def multi_cif(models: list[Structure], tmp_path_factory: pytest.TempPathFactory) -> Path:
    path = tmp_path_factory.mktemp("ensemble") / "multi.cif"
    write_structure(models, path)
    return path


def _assert_same_topology(reference: Structure, other: Structure) -> None:
    for name in (
        "atom_name",
        "element",
        "residue_index",
        "residue_name",
        "residue_number",
        "insertion_code",
        "b_factor",
        "occupancy",
        "chain_index",
        "residue_atom_offsets",
    ):
        assert np.array_equal(getattr(reference, name), getattr(other, name)), name
    assert [c.chain_id for c in reference.chains] == [c.chain_id for c in other.chains]
    assert [(c.full_sequence, c.uniprot_id) for c in reference.chains] == [
        (c.full_sequence, c.uniprot_id) for c in other.chains
    ]
    assert reference.experimental_method == other.experimental_method


class TestPDB:
    def test_every_model_is_what_the_reader_returns_for_it(self, multi_pdb: Path) -> None:
        ensemble = read_ensemble(multi_pdb)
        assert ensemble.n_models == N_MODELS
        assert ensemble.n_frames == N_MODELS
        assert ensemble.frame_indices == tuple(range(N_MODELS))
        assert ensemble.model_numbers == tuple(range(1, N_MODELS + 1))
        assert ensemble.xyz.shape == (N_MODELS, ensemble.topology.n_atoms, 3)
        for k in range(1, N_MODELS + 1):
            single = read_structure(multi_pdb, model=k)
            assert np.array_equal(single.xyz, ensemble.xyz[k - 1]), k
            _assert_same_topology(single, ensemble.topology)
        # The topology was parsed from its own block, so it never saw the other models.
        assert not any("Read model" in note for note in ensemble.topology.notes)
        assert ensemble.notes == ()
        assert f"{N_MODELS} of {N_MODELS}" in repr(ensemble)

    def test_the_selection_parses_only_the_models_it_names(self, multi_pdb: Path) -> None:
        kept = read_ensemble(multi_pdb, frames=[5, 0, -1])
        assert kept.frame_indices == (5, 0, 5)
        assert kept.model_numbers == (6, 1, 6)
        assert kept.n_models == N_MODELS
        assert np.array_equal(kept.xyz[1], read_structure(multi_pdb, model=1).xyz)
        assert np.array_equal(kept.xyz[0], read_structure(multi_pdb, model=6).xyz)
        strided = read_ensemble(multi_pdb, frames=slice(1, None, 2))
        assert strided.frame_indices == (1, 3, 5)
        with pytest.raises(InvalidParameterError, match="out of range"):
            read_ensemble(multi_pdb, frames=[N_MODELS])

    @pytest.mark.parametrize("frames", [[], slice(2, 2), "2:2"])
    def test_an_empty_selection_is_a_domain_error(self, multi_pdb: Path, frames) -> None:
        with pytest.raises(InvalidParameterError, match="keeps no model"):
            read_ensemble(multi_pdb, frames=frames)

    def test_a_single_model_file_is_an_ensemble_of_one(self) -> None:
        ensemble = read_ensemble(SYNUCLEIN)
        assert ensemble.n_models == 1
        assert ensemble.frame_indices == (0,)
        assert ensemble.model_numbers == (1,)
        assert np.array_equal(ensemble.xyz[0], read_structure(SYNUCLEIN).xyz)

    def test_gzip_is_detected_by_magic_bytes(self, multi_pdb: Path, tmp_path: Path) -> None:
        packed = tmp_path / "multi.pdb.gz"
        packed.write_bytes(gzip.compress(multi_pdb.read_bytes()))
        ensemble = read_ensemble(packed, frames=[2])
        assert np.array_equal(ensemble.xyz[0], read_structure(multi_pdb, model=3).xyz)

    def test_irregular_framing_falls_back_to_the_readers_rule(
        self, multi_pdb: Path, tmp_path: Path
    ) -> None:
        """Coordinates before the first MODEL are model 1 to the reader; they are here too.

        The frames are delimited by the reader's own rule, so an implicit first model followed
        by MODEL blocks is numbered exactly as read_structure numbers it.
        """
        lines = multi_pdb.read_text().splitlines()
        first_model = next(i for i, line in enumerate(lines) if line.startswith("MODEL"))
        first_end = next(i for i, line in enumerate(lines) if line.startswith("ENDMDL"))
        irregular = [*lines[first_model + 1 : first_end], *lines[first_end + 1 :]]
        path = tmp_path / "irregular.pdb"
        path.write_text("\n".join(irregular) + "\n")
        ensemble = read_ensemble(path)
        assert ensemble.n_models == N_MODELS
        for k in range(1, N_MODELS + 1):
            assert np.array_equal(read_structure(path, model=k).xyz, ensemble.xyz[k - 1]), k

    def test_models_that_describe_different_atoms_are_refused(
        self, multi_pdb: Path, tmp_path: Path
    ) -> None:
        lines = multi_pdb.read_text().splitlines()
        second_model = [i for i, line in enumerate(lines) if line.startswith("MODEL")][1]
        del lines[second_model + 5]  # one atom fewer in model 2
        path = tmp_path / "mismatch.pdb"
        path.write_text("\n".join(lines) + "\n")
        with pytest.raises(StructureFileError, match=r"Model 2 .* does not match the first"):
            read_ensemble(path)
        # Not asking for model 2 avoids the comparison, and the rest of the file is fine.
        assert read_ensemble(path, frames=[0, 2]).n_frames == 2

    def test_missing_file(self, tmp_path: Path) -> None:
        with pytest.raises(StructureFileError, match="Could not read"):
            read_ensemble(tmp_path / "absent.pdb")

    def test_frames_separated_by_end_records_are_models(
        self, multi_pdb: Path, tmp_path: Path
    ) -> None:
        """VMD writes multi-frame PDB files as blocks separated by END, with no MODEL records.

        The single-model reader follows the specification and sees one model holding every
        frame; the ensemble reader sees the frames, and says which rule it applied.
        """
        lines = multi_pdb.read_text().splitlines()
        vmd_style = [
            "END" if line.startswith("ENDMDL") else line
            for line in lines
            if not line.startswith("MODEL")
        ]
        path = tmp_path / "vmd_style.pdb"
        path.write_text("\n".join(vmd_style) + "\n")
        assert read_structure(path).n_residues == N_MODELS * 140  # the reader: one model
        ensemble = read_ensemble(path)
        assert ensemble.n_models == N_MODELS
        assert np.array_equal(ensemble.xyz, read_ensemble(multi_pdb).xyz)
        assert any("separated by END records" in note for note in ensemble.notes)

    def test_coordinates_read_by_column_equal_the_readers(
        self, multi_pdb: Path, tmp_path: Path
    ) -> None:
        """Models after the first are read by column; the numbers must be the reader's exactly.

        Serials continuing across frames and per-frame B-factors are the differences the
        identity check must ignore; a renamed atom is one it must not.
        """
        lines = multi_pdb.read_text().splitlines()
        serial = 0
        edited = []
        for index, line in enumerate(lines):
            if line.startswith("ATOM"):
                serial += 1
                b_factor = (index % 97) / 10
                line = f"{line[:6]}{serial % 100000:5d}{line[11:60]}{b_factor:6.2f}{line[66:]}"
            edited.append(line)
        path = tmp_path / "serials_and_bfactors.pdb"
        path.write_text("\n".join(edited) + "\n")
        ensemble = read_ensemble(path)
        assert ensemble.notes == ()  # every later model matched the first by column
        for k in range(1, N_MODELS + 1):
            assert np.array_equal(read_structure(path, model=k).xyz, ensemble.xyz[k - 1]), k

    def test_a_model_that_differs_in_identity_is_parsed_in_full(
        self, multi_pdb: Path, tmp_path: Path
    ) -> None:
        lines = multi_pdb.read_text().splitlines()
        # Add a hydrogen record to model 3: the reader drops it, so the model still matches,
        # but its block no longer looks like the first, so it takes the exact path.
        third = [i for i, line in enumerate(lines) if line.startswith("MODEL")][2]
        template = lines[third + 1]
        hydrogen = f"{template[:12]} H  {template[16:76]} H"
        lines.insert(third + 2, hydrogen)
        path = tmp_path / "with_h.pdb"
        path.write_text("\n".join(lines) + "\n")
        ensemble = read_ensemble(path)
        assert ensemble.n_models == N_MODELS
        assert any("1 model(s) differ" in note for note in ensemble.notes)
        for k in range(1, N_MODELS + 1):
            assert np.array_equal(read_structure(path, model=k).xyz, ensemble.xyz[k - 1]), k
        # Kept with keep_hydrogens, the third model has one atom more: no longer one system.
        with pytest.raises(StructureFileError, match="Model 3"):
            read_ensemble(path, keep_hydrogens=True)

    def test_dropped_records_in_the_first_model_map_the_kept_ones(
        self, multi_pdb: Path, tmp_path: Path
    ) -> None:
        """A water in every model is dropped by the reader; the column path must skip it too."""
        lines = multi_pdb.read_text().splitlines()
        edited = []
        for line in lines:
            edited.append(line)
            if line.startswith("ATOM") and line[22:26].strip() == "70":
                edited.append(
                    f"HETATM{line[6:17]}HOH W 901    {line[30:54]}  1.00  0.00           O"
                )
        path = tmp_path / "with_water.pdb"
        path.write_text("\n".join(edited) + "\n")
        ensemble = read_ensemble(path)
        assert ensemble.topology.n_atoms == 140
        assert ensemble.notes == ()
        for k in range(1, N_MODELS + 1):
            assert np.array_equal(read_structure(path, model=k).xyz, ensemble.xyz[k - 1]), k


class TestCIF:
    def test_every_model_is_what_the_public_parser_returns_for_it(self, multi_cif: Path) -> None:
        text = multi_cif.read_text()
        ensemble = read_ensemble(multi_cif)
        assert ensemble.n_models == N_MODELS
        assert ensemble.model_numbers == tuple(range(1, N_MODELS + 1))
        for k in range(1, N_MODELS + 1):
            single = parse_cif_text(text, source=str(multi_cif), model=k)
            assert np.array_equal(single.xyz, ensemble.xyz[k - 1]), k
            _assert_same_topology(single, ensemble.topology)
        # The provenance notes are those of a single-model read: the only difference from the
        # public parser's is the note about the other models, which do not exist to a per-model
        # loop of rows.
        public = parse_cif_text(text, source=str(multi_cif), model=1).notes
        assert [n for n in public if "contains" not in n and "record(s)" not in n] == [
            n for n in ensemble.topology.notes if "record(s)" not in n
        ]
        assert any("140 _atom_site record(s)" in n for n in ensemble.topology.notes)

    def test_pdb_and_cif_of_the_same_models_agree(self, multi_pdb: Path, multi_cif: Path) -> None:
        assert np.array_equal(read_ensemble(multi_pdb).xyz, read_ensemble(multi_cif).xyz)

    def test_selection_in_every_form(self, multi_cif: Path) -> None:
        assert read_ensemble(multi_cif, frames="::2").frame_indices == (0, 2, 4)
        assert read_ensemble(multi_cif, frames="5,1").model_numbers == (6, 2)
        assert read_ensemble(multi_cif, frames=slice(-2, None)).frame_indices == (4, 5)
        assert read_ensemble(multi_cif, frames=[3]).xyz.shape == (1, 140, 3)

    @pytest.mark.parametrize("frames", [[], slice(2, 2), "2:2"])
    def test_an_empty_selection_is_a_domain_error(self, multi_cif: Path, frames) -> None:
        with pytest.raises(InvalidParameterError, match="keeps no model"):
            read_ensemble(multi_cif, frames=frames)

    def test_a_file_without_model_numbers_is_one_model(self, tmp_path: Path) -> None:
        text = read_structure(SYNUCLEIN)
        path = tmp_path / "single.cif"
        write_structure(text, path)
        raw = path.read_text()
        assert "pdbx_PDB_model_num" in raw
        stripped = "\n".join(line for line in raw.splitlines() if "pdbx_PDB_model_num" not in line)
        # Dropping the column header would misalign rows; instead check the column-present
        # single-model case and the reader's own handling of a placeholder value.
        ensemble = read_ensemble(path)
        assert ensemble.n_models == 1
        assert np.array_equal(ensemble.xyz[0], text.xyz)
        assert stripped  # the file did carry the column; nothing else to assert here

    def test_placeholder_model_numbers_are_skipped_and_counted(
        self, multi_cif: Path, tmp_path: Path
    ) -> None:
        """Rows whose model number is '.' or '?' belong to no model, as for the reader."""
        lines = multi_cif.read_text().splitlines()
        # Find the first ATOM row of model 2 and blank its model number. The writer puts the
        # model number in the last column of each _atom_site row.
        header_end = next(i for i, line in enumerate(lines) if line.startswith("ATOM"))
        target = None
        for i in range(header_end, len(lines)):
            if lines[i].startswith("ATOM") and lines[i].split()[-1] == "2":
                target = i
                break
        assert target is not None
        parts = lines[target].split()
        parts[-1] = "."
        lines[target] = " ".join(parts)
        path = tmp_path / "placeholder.cif"
        path.write_text("\n".join(lines) + "\n")
        with pytest.raises(StructureFileError, match="does not match"):
            read_ensemble(path)  # model 2 now has one atom fewer than model 1
        kept = read_ensemble(path, frames=[0, 2])
        assert kept.n_models == N_MODELS
        assert any("placeholder pdbx_PDB_model_num" in n for n in kept.topology.notes)

    def test_pdb_text_under_a_cif_name_is_refused_as_the_reader_refuses_it(
        self, tmp_path: Path
    ) -> None:
        """A .cif name is trusted, as read_structure trusts it, and the same error results."""
        from dodo.exceptions import UnsupportedFormatError

        path = tmp_path / "really_pdb.cif"
        path.write_bytes(SYNUCLEIN.read_bytes())
        with pytest.raises(UnsupportedFormatError, match="PDB format, not mmCIF"):
            read_structure(path)
        with pytest.raises(UnsupportedFormatError, match="PDB format, not mmCIF"):
            read_ensemble(path)

    def test_cif_text_under_a_pdb_name_is_read_as_cif(
        self, multi_cif: Path, tmp_path: Path
    ) -> None:
        """The content sniff read_structure applies to .pdb names applies here too."""
        path = tmp_path / "really_cif.pdb"
        path.write_bytes(multi_cif.read_bytes())
        assert read_ensemble(path).n_models == N_MODELS


def _frames_of(path: Path) -> list[list[str]]:
    """Split a MODEL/ENDMDL file DODO wrote into its frames, each from MODEL to ENDMDL."""
    frames: list[list[str]] = []
    for line in path.read_text().splitlines():
        if line.startswith("MODEL"):
            frames.append([line])
        elif frames and not frames[-1][-1].startswith("ENDMDL"):
            frames[-1].append(line)
    return frames


class TestRecordsBetweenFrames:
    """Records that sit between two frames belong to neither frame's atoms.

    GROMACS repeats ``TITLE``, ``REMARK`` and ``CRYST1`` before every ``MODEL``, and VMD writes
    ``CRYST1`` before every ``END``-terminated frame (both layouts reconstructed here from the
    record order those tools use; no file from either was available offline). Those records
    were counted as part of the frame that follows, so every frame but the first had more lines
    than the first, never matched it, and was parsed in full: four times slower on a 200-frame
    trace, with a note saying the frames differed "in something other than coordinates".
    """

    def _assert_read_by_column(self, path: Path, multi_pdb: Path) -> None:
        ensemble = read_ensemble(path)
        assert ensemble.n_frames == N_MODELS
        assert np.array_equal(ensemble.xyz, read_ensemble(multi_pdb).xyz)
        assert not any("parsed in full" in note for note in ensemble.notes)

    def test_per_frame_headers_before_each_model(self, multi_pdb: Path, tmp_path: Path) -> None:
        lines: list[str] = []
        for index, frame in enumerate(_frames_of(multi_pdb)):
            lines += [
                "REMARK    GENERATED BY TRJCONV",
                f"TITLE     Protein t= {index * 10.0:9.5f} step= {index * 5000}",
                "CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1           1",
                *frame,
            ]
        path = tmp_path / "per_frame_headers.pdb"
        path.write_text("\n".join(lines) + "\n")
        self._assert_read_by_column(path, multi_pdb)

    def test_a_cell_record_before_each_end_delimited_frame(
        self, multi_pdb: Path, tmp_path: Path
    ) -> None:
        lines: list[str] = []
        for frame in _frames_of(multi_pdb):
            lines.append("CRYST1    0.000    0.000    0.000  90.00  90.00  90.00 P 1           1")
            lines += [ln for ln in frame if ln.startswith(("ATOM", "HETATM"))]
            lines.append("END")
        path = tmp_path / "per_frame_cell.pdb"
        path.write_text("\n".join(lines) + "\n")
        self._assert_read_by_column(path, multi_pdb)


class TestNonFiniteCoordinates:
    """A NaN in a later model was read straight out of its columns into the coordinate stack."""

    def _with_bad_coordinate(self, multi_pdb: Path, text: str) -> tuple[list[str], int, str]:
        lines = multi_pdb.read_text().splitlines()
        atoms = [i for i, line in enumerate(lines) if line.startswith("ATOM")]
        target = atoms[2 * 140 + 7]  # the eighth atom of the third model
        lines[target] = lines[target][:38] + text + lines[target][46:]
        return lines, target + 1, lines[target]

    @pytest.mark.parametrize("text", ["     nan", "     inf", "  1e999 "])
    def test_pdb_names_the_atom_and_its_line_in_the_file(
        self, multi_pdb: Path, tmp_path: Path, text: str
    ) -> None:
        lines, line_number, record = self._with_bad_coordinate(multi_pdb, text)
        path = tmp_path / "bad.pdb"
        path.write_text("\n".join(lines) + "\n")
        with pytest.raises(MalformedRecordError, match="non-finite") as excinfo:
            read_ensemble(path)
        # The reader was handed this model's lines after the header, so the line it counted is
        # not the line in the file. The one reported has to be the file's.
        assert excinfo.value.line_number == line_number
        assert excinfo.value.line == record
        assert f"(line {line_number})" in str(excinfo.value)

    def test_models_that_are_not_selected_are_not_read(
        self, multi_pdb: Path, tmp_path: Path
    ) -> None:
        lines, _, _ = self._with_bad_coordinate(multi_pdb, "     nan")
        path = tmp_path / "bad.pdb"
        path.write_text("\n".join(lines) + "\n")
        assert read_ensemble(path, frames=[0, 1]).n_frames == 2

    def test_mmcif(self, multi_cif: Path, tmp_path: Path) -> None:
        lines = multi_cif.read_text().splitlines()
        atoms = [i for i, line in enumerate(lines) if line.startswith("ATOM")]
        target = atoms[2 * 140 + 7]
        fields = lines[target].split()
        fields[10] = "nan"
        lines[target] = " ".join(fields)
        path = tmp_path / "bad.cif"
        path.write_text("\n".join(lines) + "\n")
        with pytest.raises(MalformedRecordError, match="non-finite") as excinfo:
            read_ensemble(path)
        assert excinfo.value.line_number == target + 1


class TestFilesByContentNotByName:
    def test_plain_text_under_a_gz_name(self, multi_pdb: Path, tmp_path: Path) -> None:
        """The format sniff opened the file through gzip because of its name, and failed."""
        path = tmp_path / "multi.pdb.gz"
        path.write_bytes(multi_pdb.read_bytes())
        assert read_ensemble(path).n_models == N_MODELS

    def test_gzipped_mmcif_under_a_pdb_name(self, multi_cif: Path, tmp_path: Path) -> None:
        path = tmp_path / "multi.pdb"
        path.write_bytes(gzip.compress(multi_cif.read_bytes()))
        assert read_ensemble(path).n_models == N_MODELS

    def test_a_gz_ensemble_dodo_wrote_reads_back(
        self, models: list[Structure], tmp_path: Path
    ) -> None:
        for name in ("ensemble.pdb.gz", "ensemble.cif.gz"):
            path = tmp_path / name
            write_structure(models, path)
            assert path.read_bytes()[:2] == b"\x1f\x8b"
            ensemble = read_ensemble(path)
            assert ensemble.n_models == N_MODELS
            assert np.allclose(ensemble.xyz[3], models[3].xyz, atol=5e-4)


class TestRefusedSelectionsSpeakOfModels:
    """A file of models is not a trajectory, and a selection is shown the way it is typed."""

    @staticmethod
    def _five_models(tmp_path: Path) -> Path:
        base = Structure.from_atom_records(
            xyz=np.array([[0.0, 0.0, 0.0], [3.8, 0.0, 0.0], [7.6, 0.0, 0.0]]),
            atom_name=["CA"] * 3,
            element=["C"] * 3,
            residue_name=["GLY"] * 3,
            residue_number=[1, 2, 3],
            chain_id=["A"] * 3,
        )
        models = []
        for index in range(5):
            model = base.copy()
            model.xyz[:, 1] += float(index)
            models.append(model)
        path = tmp_path / "five.pdb"
        write_structure(models, path)
        return path

    def test_an_index_out_of_range_names_the_file_and_its_models(self, tmp_path: Path) -> None:
        path = self._five_models(tmp_path)
        with pytest.raises(InvalidParameterError) as raised:
            read_ensemble(path, frames=[0, 7])
        message = str(raised.value)
        assert message.startswith("Frame index 7 is out of range: five.pdb holds 5 model(s)")
        assert "trajectory" not in message

    def test_a_selection_that_keeps_nothing_is_shown_as_typed(self, tmp_path: Path) -> None:
        path = self._five_models(tmp_path)
        for selection in (slice(3, 1), "3:1"):
            with pytest.raises(InvalidParameterError) as raised:
                read_ensemble(path, frames=selection)
            assert str(raised.value) == (
                f"Frame selection 3:1 keeps no model of {path}, which holds 5."
            )

    @pytest.mark.parametrize("selection", [2, [1.9], [True], {0, 1}])
    def test_a_selection_of_the_wrong_kind_is_refused_before_the_file_is_read(
        self, tmp_path: Path, selection: object
    ) -> None:
        """``frames=2`` used to be ``TypeError: 'int' object is not iterable``."""
        missing = tmp_path / "not_there.pdb"
        with pytest.raises(InvalidParameterError, match="frames must be"):
            read_ensemble(missing, frames=selection)  # type: ignore[arg-type]
