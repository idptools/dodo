"""Tests for reading and writing GROMACS XTC trajectories against a DODO topology.

Ground truth is a real trajectory: 20 frames of a STARLING ensemble of alpha-synuclein, 140
alpha carbons, with the frame the accompanying PDB holds as frame 0 (see
``scripts/make_ca_trace_fixtures.py``). The unit conversion is checked against that PDB and,
where it is installed, against MDTraj's own reader, because "multiply by ten" is the kind of step
that is easy to get right in one direction and wrong in the other.

Most of this file needs xtclib and is skipped without it. The one test that does not is the one
proving that its absence is reported as an install instruction rather than a bare import error.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

from dodo.exceptions import (
    GeometryError,
    InvalidParameterError,
    MissingDependencyError,
    StructureFileError,
)
from dodo.io import read_structure
from dodo.io.xtc import (
    ANGSTROMS_PER_NANOMETRE,
    iter_xtc_frames,
    parse_frame_selection,
    read_xtc,
    write_xtc,
)
from dodo.structure import Structure

FIXTURES = Path(__file__).resolve().parents[1] / "data" / "structures"
PDB = FIXTURES / "synuclein_ca.pdb"
XTC = FIXTURES / "synuclein_ca_20frames.xtc"
N_FRAMES = 20
N_ATOMS = 140

#: XTC stores integers of 0.001 nm, so a coordinate can be off by half of that -- 0.005 A -- from
#: the value that was encoded; the PDB's three decimals add another 0.0005 A.
XTC_HALF_STEP = 0.5 / 1000.0 * ANGSTROMS_PER_NANOMETRE + 0.0005


def test_missing_xtclib_is_reported_with_the_install_command(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The failure names the package and how to get it, and is not an extra DODO cannot install.

    ``pip install 'idptools-dodo[xtc]'`` would be the natural hint, and it would fail: DODO is
    not on PyPI. xtclib is, so the hint has to be for xtclib itself.
    """
    monkeypatch.setitem(sys.modules, "xtclib", None)
    with pytest.raises(MissingDependencyError) as excinfo:
        read_xtc(XTC)
    message = str(excinfo.value)
    assert "xtclib" in message
    assert "pip install xtclib" in message
    assert "idptools-dodo[" not in message


@pytest.fixture(scope="module")
def xtclib_available() -> None:
    pytest.importorskip("xtclib")


@pytest.mark.usefixtures("xtclib_available")
class TestRead:
    def test_shapes_dtypes_and_metadata(self) -> None:
        trajectory = read_xtc(XTC)
        assert trajectory.xyz.shape == (N_FRAMES, N_ATOMS, 3)
        assert trajectory.xyz.dtype == np.float64
        assert trajectory.n_frames == N_FRAMES
        assert trajectory.n_atoms == N_ATOMS
        assert trajectory.time.shape == (N_FRAMES,)
        assert trajectory.step.shape == (N_FRAMES,)
        assert trajectory.box.shape == (N_FRAMES, 3, 3)
        assert trajectory.frame_indices.tolist() == list(range(N_FRAMES))
        assert trajectory.source == str(XTC)
        assert "20 frames" in repr(trajectory)

    def test_coordinates_are_in_angstroms(self) -> None:
        """Frame 0 is the PDB's frame, so the two must agree to the format's quantisation."""
        structure = read_structure(PDB)
        trajectory = read_xtc(XTC)
        assert np.max(np.abs(trajectory.xyz[0] - structure.xyz)) < XTC_HALF_STEP
        # And not in nanometres: the chain is tens of Angstroms across.
        assert np.ptp(trajectory.xyz[0], axis=0).max() > 20.0

    def test_agrees_with_mdtraj(self) -> None:
        """An independent decoder reads the same numbers, after its own nm -> A conversion."""
        mdtraj = pytest.importorskip("mdtraj")
        reference = mdtraj.load_xtc(str(XTC), top=str(PDB))
        trajectory = read_xtc(XTC)
        assert np.max(np.abs(reference.xyz * 10.0 - trajectory.xyz)) < 1e-4
        assert np.array_equal(reference.time, trajectory.time)

    def test_frames_are_yielded_one_at_a_time_with_their_index(self) -> None:
        indices = []
        for frame in iter_xtc_frames(XTC):
            assert frame.xyz.shape == (N_ATOMS, 3)
            assert frame.n_atoms == N_ATOMS
            indices.append(frame.index)
        assert indices == list(range(N_FRAMES))


@pytest.mark.usefixtures("xtclib_available")
class TestFrameSelection:
    @pytest.mark.parametrize(
        ("selection", "expected"),
        [
            (None, list(range(20))),
            (slice(None, None, 5), [0, 5, 10, 15]),
            (slice(3, 9, 2), [3, 5, 7]),
            (slice(17, None), [17, 18, 19]),
            (slice(-3, None), [17, 18, 19]),
            (slice(None, None, -7), [19, 12, 5]),
            ([5, 1, -1], [5, 1, 19]),
            ((2, 2), [2, 2]),
        ],
    )
    def test_selection_picks_these_frames_in_this_order(self, selection, expected) -> None:
        kept = read_xtc(XTC, frames=selection)
        assert kept.frame_indices.tolist() == expected
        everything = read_xtc(XTC)
        assert np.array_equal(kept.xyz, everything.xyz[expected])
        assert np.array_equal(kept.time, everything.time[expected])

    def test_a_forward_slice_stops_reading_at_its_end(self, tmp_path: Path) -> None:
        """Proof of streaming: a file cut off inside frame 6 still yields frames 0-2.

        Reading everything first and slicing afterwards would hit the truncation and fail. The
        file is six intact frames followed by the first 40 bytes of a seventh -- a complete
        header and part of a unit cell -- so the truncation is real and lands after the slice.
        """
        source = read_xtc(XTC, frames=slice(0, 6))
        intact = tmp_path / "six.xtc"
        write_xtc(source.xyz, intact, time=source.time, step=source.step)
        truncated = tmp_path / "cut.xtc"
        truncated.write_bytes(intact.read_bytes() + XTC.read_bytes()[:40])
        with pytest.raises(StructureFileError):
            read_xtc(truncated)
        kept = read_xtc(truncated, frames=slice(0, 3))
        assert kept.frame_indices.tolist() == [0, 1, 2]
        assert np.array_equal(kept.xyz, source.xyz[:3])

    def test_an_explicit_list_stops_reading_at_its_largest_index(self, tmp_path: Path) -> None:
        """A list of indices counted from the start needs the file no further than its largest.

        It used to read every frame and hold them all, whatever the list: 270 ms and 89 MB to
        take frames 0 and 5 of a 3,000-frame trajectory that the slice ``0:6`` reads in 1 ms.
        The damaged tail here proves the reading stops: reading everything would hit it and fail.
        """
        intact = tmp_path / "ok.xtc"
        write_xtc(read_xtc(XTC).xyz[:6], intact)
        truncated = tmp_path / "cut.xtc"
        truncated.write_bytes(intact.read_bytes() + XTC.read_bytes()[:40])
        with pytest.raises(StructureFileError):
            read_xtc(truncated)
        kept = read_xtc(truncated, frames=[4, 0, 4])
        assert kept.frame_indices.tolist() == [4, 0, 4]
        whole = read_xtc(intact)
        assert np.array_equal(kept.xyz, whole.xyz[[4, 0, 4]])
        assert np.array_equal(kept.time, whole.time[[4, 0, 4]])

    def test_an_explicit_list_past_the_end_is_refused_in_the_same_words(self) -> None:
        """The file runs out before the index is reached; the refusal names the true count."""
        with pytest.raises(
            InvalidParameterError,
            match=rf"Frame index 25 is out of range for a trajectory of {N_FRAMES} frame\(s\)",
        ):
            read_xtc(XTC, frames=[0, 25])

    def test_a_list_with_a_negative_index_still_counts_from_the_end(self) -> None:
        assert read_xtc(XTC, frames=[2, -1]).frame_indices.tolist() == [2, N_FRAMES - 1]

    def test_an_empty_selection_is_an_error_not_an_empty_trajectory(self) -> None:
        with pytest.raises(InvalidParameterError, match="keeps no frame"):
            read_xtc(XTC, frames=slice(100, 200))

    def test_an_out_of_range_index_is_named(self) -> None:
        with pytest.raises(InvalidParameterError, match="25 is out of range"):
            read_xtc(XTC, frames=[0, 25])

    def test_a_zero_step_is_rejected(self) -> None:
        with pytest.raises(InvalidParameterError):
            read_xtc(XTC, frames=slice(None, None, 0))

    @pytest.mark.parametrize(
        ("text", "expected"),
        [
            ("::10", slice(None, None, 10)),
            (":100", slice(None, 100, None)),
            ("50:", slice(50, None, None)),
            ("0:20:4", slice(0, 20, 4)),
            (" -5: ", slice(-5, None, None)),
            ("0,5,-1", [0, 5, -1]),
            ("7", [7]),
        ],
    )
    def test_parse_frame_selection(self, text: str, expected) -> None:
        assert parse_frame_selection(text) == expected

    @pytest.mark.parametrize("text", ["", "a:b", "1:2:3:4", "::0", "x,y", "1;2"])
    def test_parse_frame_selection_rejects_nonsense(self, text: str) -> None:
        with pytest.raises(InvalidParameterError):
            parse_frame_selection(text)


@pytest.mark.usefixtures("xtclib_available")
class TestReadErrors:
    def test_missing_file(self, tmp_path: Path) -> None:
        with pytest.raises(StructureFileError, match="no such file"):
            read_xtc(tmp_path / "absent.xtc")

    def test_a_pdb_is_not_an_xtc(self) -> None:
        with pytest.raises(StructureFileError, match="magic"):
            read_xtc(PDB)

    def test_empty_file(self, tmp_path: Path) -> None:
        empty = tmp_path / "empty.xtc"
        empty.write_bytes(b"")
        with pytest.raises(StructureFileError, match="no frames"):
            read_xtc(empty)

    @pytest.mark.parametrize("cut", [40, 200, 1000])
    def test_truncated_file(self, tmp_path: Path, cut: int) -> None:
        """Truncation inside a header, inside the box, and inside the payload all report cleanly.

        xtclib lets ``struct.error`` escape for the first of these; a caller should not have to
        know that.
        """
        truncated = tmp_path / "cut.xtc"
        truncated.write_bytes(XTC.read_bytes()[:cut])
        with pytest.raises(StructureFileError):
            read_xtc(truncated)

    def test_atom_count_must_not_change_between_frames(self, tmp_path: Path) -> None:
        five = tmp_path / "five.xtc"
        seven = tmp_path / "seven.xtc"
        write_xtc(np.zeros((2, 5, 3)), five)
        write_xtc(np.zeros((1, 7, 3)), seven)
        spliced = tmp_path / "spliced.xtc"
        spliced.write_bytes(five.read_bytes() + seven.read_bytes())
        with pytest.raises(StructureFileError, match="changes atom count"):
            read_xtc(spliced)


@pytest.mark.usefixtures("xtclib_available")
class TestWrite:
    def test_array_round_trip_is_exact(self, tmp_path: Path) -> None:
        """Values read from an XTC already sit on its grid, so writing them back loses nothing."""
        source = read_xtc(XTC)
        out = tmp_path / "copy.xtc"
        write_xtc(source.xyz, out, time=source.time, step=source.step, box=source.box)
        back = read_xtc(out)
        assert np.array_equal(back.xyz, source.xyz)
        assert np.array_equal(back.time, source.time)
        assert np.array_equal(back.step, source.step)
        assert np.array_equal(back.box, source.box)

    def test_arbitrary_coordinates_round_trip_to_the_stated_precision(self, tmp_path: Path) -> None:
        rng = np.random.default_rng(0)
        xyz = rng.uniform(-40.0, 40.0, size=(3, 50, 3))
        # Half a quantisation step, plus the float32 the format stores coordinates in: at 4 nm a
        # float32 resolves about 2.4e-7 nm, and that shows up (measured 1.4e-6 A over the step).
        float32_slack = 1e-5
        for precision, tolerance in ((1000.0, 0.005), (10000.0, 0.0005)):
            out = tmp_path / f"p{int(precision)}.xtc"
            write_xtc(xyz, out, precision=precision)
            assert np.max(np.abs(read_xtc(out).xyz - xyz)) <= tolerance + float32_slack

    def test_defaults_for_time_step_and_box(self, tmp_path: Path) -> None:
        out = tmp_path / "defaults.xtc"
        write_xtc(np.zeros((4, 12, 3)), out)
        back = read_xtc(out)
        assert back.time.tolist() == [0.0, 1.0, 2.0, 3.0]
        assert back.step.tolist() == [0, 1, 2, 3]
        assert not back.box.any()

    def test_box_is_written_in_angstroms_and_broadcast(self, tmp_path: Path) -> None:
        out = tmp_path / "box.xtc"
        cell = np.diag([80.0, 90.0, 100.0])
        write_xtc(np.zeros((2, 12, 3)), out, box=cell)
        back = read_xtc(out)
        assert back.box.shape == (2, 3, 3)
        assert np.allclose(back.box[0], cell, atol=1e-3)
        assert np.allclose(back.box[1], cell, atol=1e-3)

    def test_a_single_frame_and_a_tiny_system(self, tmp_path: Path) -> None:
        """One 2-D frame is one frame; nine atoms or fewer take XTC's uncompressed path."""
        out = tmp_path / "one.xtc"
        write_xtc(np.arange(15.0).reshape(5, 3), out)
        back = read_xtc(out)
        assert back.xyz.shape == (1, 5, 3)
        assert np.max(np.abs(back.xyz[0] - np.arange(15.0).reshape(5, 3))) < 1e-4

    def test_structures_become_frames_and_the_first_becomes_the_topology(
        self, tmp_path: Path
    ) -> None:
        structure = read_structure(PDB)
        frames = read_xtc(XTC, frames=slice(0, 3))
        models = []
        for index in range(3):
            model = structure.copy()
            model.xyz[:] = frames.xyz[index]
            models.append(model)
        out = tmp_path / "models.xtc"
        topology = tmp_path / "models_top.pdb"
        write_xtc(models, out, topology_path=topology, time=frames.time, step=frames.step)
        back = read_xtc(out)
        assert np.array_equal(back.xyz, frames.xyz)
        written = read_structure(topology)
        assert written.n_atoms == structure.n_atoms
        assert np.array_equal(written.atom_name, structure.atom_name)
        assert np.max(np.abs(written.xyz - frames.xyz[0])) < 0.0006
        mdtraj = pytest.importorskip("mdtraj")
        loaded = mdtraj.load_xtc(str(out), top=str(topology))
        assert loaded.n_frames == 3
        assert loaded.n_atoms == N_ATOMS

    def test_a_single_structure_is_one_frame(self, tmp_path: Path) -> None:
        structure = read_structure(PDB)
        out = tmp_path / "single.xtc"
        write_xtc(structure, out)
        back = read_xtc(out)
        assert back.n_frames == 1
        assert np.max(np.abs(back.xyz[0] - structure.xyz)) < XTC_HALF_STEP

    def test_structures_must_share_a_topology(self, tmp_path: Path) -> None:
        structure = read_structure(PDB)
        fewer = structure.select_residues(np.arange(structure.n_residues) < 100)
        with pytest.raises(StructureFileError, match="frame 2 differs"):
            write_xtc([structure, fewer], tmp_path / "bad.xtc")

    def test_topology_needs_structures(self, tmp_path: Path) -> None:
        with pytest.raises(InvalidParameterError, match="topology_path"):
            write_xtc(np.zeros((1, 12, 3)), tmp_path / "x.xtc", topology_path=tmp_path / "x.pdb")

    def test_topology_may_not_overwrite_the_trajectory(self, tmp_path: Path) -> None:
        structure = read_structure(PDB)
        out = tmp_path / "same.xtc"
        with pytest.raises(InvalidParameterError, match="different files"):
            write_xtc(structure, out, topology_path=out)
        assert not out.exists()

    def test_per_frame_arrays_must_match_the_frame_count(self, tmp_path: Path) -> None:
        with pytest.raises(InvalidParameterError, match="time"):
            write_xtc(np.zeros((3, 12, 3)), tmp_path / "x.xtc", time=[0.0, 1.0])
        with pytest.raises(InvalidParameterError, match="step"):
            write_xtc(np.zeros((3, 12, 3)), tmp_path / "x.xtc", step=[0])
        with pytest.raises(InvalidParameterError, match="box"):
            write_xtc(np.zeros((3, 12, 3)), tmp_path / "x.xtc", box=np.zeros((2, 3, 3)))

    def test_bad_coordinates_are_rejected(self, tmp_path: Path) -> None:
        with pytest.raises(GeometryError):
            write_xtc(np.zeros((3, 12)), tmp_path / "x.xtc")
        bad = np.zeros((1, 12, 3))
        bad[0, 3, 1] = np.nan
        with pytest.raises(GeometryError, match="non-finite"):
            write_xtc(bad, tmp_path / "x.xtc")

    def test_unwritable_destination(self, tmp_path: Path) -> None:
        with pytest.raises(StructureFileError, match="does not exist"):
            write_xtc(np.zeros((1, 12, 3)), tmp_path / "missing" / "x.xtc")
        with pytest.raises(StructureFileError, match="directory"):
            write_xtc(np.zeros((1, 12, 3)), tmp_path)

    def test_empty_sequence_of_structures(self, tmp_path: Path) -> None:
        with pytest.raises(InvalidParameterError, match="No structures"):
            write_xtc([], tmp_path / "x.xtc")

    @pytest.mark.parametrize("shape", [(0, 12, 3), (1, 0, 3)])
    def test_empty_coordinate_arrays_are_refused(
        self, tmp_path: Path, shape: tuple[int, int, int]
    ) -> None:
        out = tmp_path / "empty.xtc"
        with pytest.raises(InvalidParameterError, match=r"no (frames|atoms)"):
            write_xtc(np.empty(shape), out)
        assert not out.exists()

    @pytest.mark.parametrize("bad", [0, -1000.0, float("nan"), float("inf"), 1e39, "1000"])
    def test_precision_must_be_a_positive_number(self, tmp_path: Path, bad) -> None:
        """Zero used to leak xtclib's RuntimeError after a partial frame was on disk."""
        out = tmp_path / "p.xtc"
        with pytest.raises(InvalidParameterError, match="precision"):
            write_xtc(np.zeros((1, 12, 3)), out, precision=bad)
        assert not out.exists()

    def test_steps_and_times_must_fit_the_formats_32_bit_fields(self, tmp_path: Path) -> None:
        out = tmp_path / "s.xtc"
        with pytest.raises(InvalidParameterError, match="32-bit integer"):
            write_xtc(np.zeros((2, 12, 3)), out, step=[2**31, 2**31 + 1])
        with pytest.raises(InvalidParameterError, match="32-bit float"):
            write_xtc(np.zeros((2, 12, 3)), out, time=[0.0, 1e40])
        assert not out.exists()
        # The largest legal step round-trips exactly.
        write_xtc(np.zeros((1, 12, 3)), out, step=[2**31 - 1])
        assert read_xtc(out).step.tolist() == [2**31 - 1]

    def test_coordinates_too_large_for_the_precision_are_refused(self, tmp_path: Path) -> None:
        """XTC stores int32(coordinate * precision); past 2**31 the codec wraps silently."""
        out = tmp_path / "big.xtc"
        huge = np.full((1, 12, 3), 5.0e8)  # 5e8 A = 5e7 nm; times 1000 overflows int32
        with pytest.raises(InvalidParameterError, match="32-bit integers"):
            write_xtc(huge, out)
        with pytest.raises(InvalidParameterError, match="32-bit integers"):
            write_xtc(np.full((1, 12, 3), 40.0), out, precision=1e12)
        assert not out.exists()
        write_xtc(np.full((1, 12, 3), 40.0), out, precision=1e6)  # 4 nm * 1e6 fits
        assert np.max(np.abs(read_xtc(out).xyz - 40.0)) < 1e-4

    @pytest.mark.parametrize("bad", [float("nan"), float("inf"), 1e40])
    def test_box_values_must_fit_the_format(self, tmp_path: Path, bad: float) -> None:
        out = tmp_path / "box.xtc"
        box = np.zeros((3, 3))
        box[0, 0] = bad
        with pytest.raises(InvalidParameterError, match="box"):
            write_xtc(np.zeros((1, 12, 3)), out, box=box)
        assert not out.exists()


@pytest.mark.usefixtures("xtclib_available")
class TestWhatWritingHolds:
    """The coordinates used to be held three times over in double precision to be written once.

    Stacked, divided into nanometres, and measured for their largest magnitude: 72 bytes per
    atom per frame, for a codec that is handed 12. MEASURED on 200 frames of 9,656 atoms: 146 MB
    to write a 7.5 MB file; 25 MB now.
    """

    @staticmethod
    def _frames(n_frames: int, n_atoms: int) -> list[Structure]:
        rng = np.random.default_rng(0)
        base = Structure.from_atom_records(
            xyz=rng.normal(0.0, 20.0, (n_atoms, 3)),
            atom_name=["CA"] * n_atoms,
            element=["C"] * n_atoms,
            residue_name=["GLY"] * n_atoms,
            residue_number=list(range(1, n_atoms + 1)),
            chain_id=["A"] * n_atoms,
        )
        frames = []
        for index in range(n_frames):
            frame = base.copy()
            frame.xyz += 0.01 * index
            frames.append(frame)
        return frames

    def test_less_than_one_double_precision_copy_of_the_coordinates(self, tmp_path: Path) -> None:
        import tracemalloc

        n_frames, n_atoms = 200, 150
        frames = self._frames(n_frames, n_atoms)
        tracemalloc.start()
        try:
            write_xtc(frames, tmp_path / "out.xtc")
            peak = tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
        one_double_copy = n_frames * n_atoms * 3 * 8
        assert peak < one_double_copy

    def test_the_file_is_what_the_codec_writes_for_the_same_numbers(self, tmp_path: Path) -> None:
        """Converting a frame at a time changes nothing that is written."""
        import xtclib

        frames = self._frames(7, 30)
        write_xtc(frames, tmp_path / "ours.xtc")
        stacked = np.stack([frame.xyz for frame in frames])
        xtclib.write_xtc(
            str(tmp_path / "direct.xtc"), (stacked / ANGSTROMS_PER_NANOMETRE).astype(np.float32)
        )
        assert (tmp_path / "ours.xtc").read_bytes() == (tmp_path / "direct.xtc").read_bytes()

    def test_an_array_of_another_type_is_converted_the_same_way(self, tmp_path: Path) -> None:
        xyz = np.arange(2 * 12 * 3, dtype=np.float32).reshape(2, 12, 3)
        write_xtc(xyz, tmp_path / "single.xtc")
        write_xtc(xyz.astype(np.float64), tmp_path / "double.xtc")
        assert (tmp_path / "single.xtc").read_bytes() == (tmp_path / "double.xtc").read_bytes()
        assert np.allclose(read_xtc(tmp_path / "single.xtc").xyz, xyz, atol=XTC_HALF_STEP)


# ---------------------------------------------------------------------------
# What a frame selection may be
# ---------------------------------------------------------------------------


class TestWhatAFrameSelectionMayBe:
    """One check, used by every reader, so a selection of the wrong kind is refused as itself.

    ``frames=2`` used to reach a ``for`` loop and raise ``TypeError: 'int' object is not
    iterable``; ``frames=[1.9]`` was truncated to frame 1 without a word; a boolean mask
    selected frames 0 and 1 over and over.
    """

    @pytest.mark.parametrize(
        ("given", "expected"),
        [
            (None, None),
            (slice(1, 9, 2), slice(1, 9, 2)),
            (slice(None, -3), slice(None, -3, None)),
            ([0, 5, -1], [0, 5, -1]),
            ((0, 5), [0, 5]),
            (range(3), [0, 1, 2]),
            (np.array([4, 0]), [4, 0]),
            ([np.int64(7)], [7]),
            ("::10", slice(None, None, 10)),
            ("0,5,-1", [0, 5, -1]),
            ([], []),
        ],
    )
    def test_the_accepted_kinds_come_back_as_a_slice_or_a_list_of_ints(
        self, given: object, expected: object
    ) -> None:
        from dodo.io.xtc import check_frame_selection

        checked = check_frame_selection(given)
        assert checked == expected
        if isinstance(checked, list):
            assert all(type(index) is int for index in checked)

    @pytest.mark.parametrize(
        ("given", "says"),
        [
            (2, "got the single number 2. For that one frame pass [2]; for the first 2, slice(2)"),
            (-1, "got the single number -1. For that one frame pass [-1]."),
            (np.int64(3), "got the single number 3"),
            (True, "got the boolean True"),
            ([True], "got the boolean True as a frame index"),
            (np.array([True, False]), "A mask is not a selection"),
            ([1.9], "got 1.9 as a frame index, which is not a whole number"),
            ([2.0], "got 2.0 as a frame index, which is not a whole number"),
            ([0, "1"], "got '1' as a frame index"),
            ({0, 1}, "A set has no order"),
            ({0: 1}, "got an object of type dict"),
            (b"0", "got an object of type bytes"),
            (3.5, "got an object of type float"),
            (slice(0.5, 2), "got 0.5 as the start of a slice"),
            (slice(0, 5, 0), "got a slice with a step of zero"),
        ],
    )
    def test_anything_else_is_refused_by_name_with_what_is_accepted(
        self, given: object, says: str
    ) -> None:
        from dodo.io.xtc import check_frame_selection

        with pytest.raises(InvalidParameterError) as raised:
            check_frame_selection(given)
        message = str(raised.value)
        assert message.startswith("frames must be None for every frame, a slice, a sequence of")
        assert "'10:200:5' or '0,5,17'" in message
        assert says in message

    def test_the_callers_own_name_for_the_argument_is_used(self) -> None:
        from dodo.io.xtc import check_frame_selection

        with pytest.raises(InvalidParameterError, match=r"^models must be None for every frame"):
            check_frame_selection(2, argument="models")

    @pytest.mark.usefixtures("xtclib_available")
    @pytest.mark.parametrize("given", [2, [1.9], np.array([True, False]), {0, 1}])
    def test_the_xtc_readers_refuse_them_too(self, given: object) -> None:
        with pytest.raises(InvalidParameterError, match="frames must be"):
            read_xtc(XTC, frames=given)  # type: ignore[arg-type]
        with pytest.raises(InvalidParameterError, match="frames must be"):
            next(iter_xtc_frames(XTC, frames=given))  # type: ignore[arg-type]

    @pytest.mark.parametrize(
        ("given", "typed"),
        [
            (None, "every frame"),
            (slice(0, 0), "0:0"),
            (slice(3, 1, None), "3:1"),
            (slice(None, None, 10), "::10"),
            (slice(-5, None), "-5:"),
            ([0, 5, 17], "0,5,17"),
            ([], "(an empty list)"),
            (" 2:9 ", "2:9"),
            (list(range(20)), "0,1,2,3,4,5,6,7,... (20 indices)"),
        ],
    )
    def test_a_selection_is_shown_the_way_it_is_typed(self, given: object, typed: str) -> None:
        from dodo.io.xtc import describe_frame_selection

        assert describe_frame_selection(given) == typed  # type: ignore[arg-type]

    @pytest.mark.usefixtures("xtclib_available")
    def test_a_selection_that_keeps_nothing_is_shown_as_typed_not_as_python_prints_it(self) -> None:
        with pytest.raises(InvalidParameterError) as raised:
            read_xtc(XTC, frames=slice(30, 40))
        assert str(raised.value) == f"Frame selection 30:40 keeps no frame of {XTC}."

    def test_an_index_out_of_range_names_the_file_when_it_is_a_file_of_models(self) -> None:
        """Someone with an NMR ensemble used to be told about "a trajectory of 5 frame(s)"."""
        from dodo.io.xtc import resolve_frame_selection

        with pytest.raises(InvalidParameterError) as raised:
            resolve_frame_selection([0, 7], 5, models_of="nmr.pdb")
        assert str(raised.value) == (
            "Frame index 7 is out of range: nmr.pdb holds 5 model(s), so indices run from 0 to 4 "
            "(or from -5 to -1, counting from the end)."
        )
        with pytest.raises(InvalidParameterError) as raised:
            resolve_frame_selection([1], 1, models_of="one.pdb")
        assert "so indices run from 0 only" in str(raised.value)
        assert resolve_frame_selection([-1, 0], 5, models_of="nmr.pdb") == [4, 0]


class TestThePrecisionMessageSaysWhatPrecisionIs:
    @pytest.mark.parametrize("bad", [0, -5.0, float("nan"), float("inf"), "1000", True, None, 1e40])
    def test_it_is_refused_in_the_users_terms(self, bad: object) -> None:
        from dodo.io.xtc import validate_precision

        with pytest.raises(InvalidParameterError) as raised:
            validate_precision(bad)
        message = str(raised.value)
        assert message.startswith("The XTC precision is how many steps to a nanometre")
        assert "0.001 nm, which is 0.01 A" in message
        assert "has to be a positive number" in message


@pytest.mark.usefixtures("xtclib_available")
class TestWhatMayBeWrittenAsATrajectory:
    """Coordinates in any of the shapes a caller holds them in; anything else refused by name."""

    def test_a_list_of_frames_is_the_coordinates(self, tmp_path: Path) -> None:
        """It used to die on ``AttributeError: 'numpy.ndarray' object has no attribute ...``."""
        source = read_xtc(XTC, frames=":3")
        write_xtc([source.xyz[0], source.xyz[1], source.xyz[2]], tmp_path / "listed.xtc")
        write_xtc(source.xyz, tmp_path / "stacked.xtc")
        assert (tmp_path / "listed.xtc").read_bytes() == (tmp_path / "stacked.xtc").read_bytes()

    def test_nested_lists_of_numbers_are_the_coordinates(self, tmp_path: Path) -> None:
        source = read_xtc(XTC, frames=":2")
        write_xtc(source.xyz.tolist(), tmp_path / "nested.xtc")
        assert np.array_equal(read_xtc(tmp_path / "nested.xtc").xyz, source.xyz)

    def test_a_trajectory_as_read_is_written_with_its_times_steps_and_cells(
        self, tmp_path: Path
    ) -> None:
        source = read_xtc(XTC, frames="3:20:5")
        assert source.time.tolist() != [0.0, 1.0, 2.0, 3.0]  # the premise: not the defaults
        write_xtc(source, tmp_path / "copy.xtc")
        back = read_xtc(tmp_path / "copy.xtc")
        assert np.array_equal(back.xyz, source.xyz)
        assert np.array_equal(back.time, source.time)
        assert np.array_equal(back.step, source.step)
        assert np.array_equal(back.box, source.box)
        # What is given beside it wins over what it carries.
        write_xtc(source, tmp_path / "retimed.xtc", time=[9.0, 8.0, 7.0, 6.0])
        assert read_xtc(tmp_path / "retimed.xtc").time.tolist() == [9.0, 8.0, 7.0, 6.0]

    @pytest.mark.parametrize(
        ("models", "says"),
        [
            (42, "got an object of type int"),
            (None, "got an object of type NoneType"),
            ("frames", "numpy cannot make one array of"),
        ],
    )
    def test_anything_else_is_refused_naming_the_argument(
        self, tmp_path: Path, models: object, says: str
    ) -> None:
        with pytest.raises(InvalidParameterError) as raised:
            write_xtc(models, tmp_path / "x.xtc")  # type: ignore[arg-type]
        message = str(raised.value)
        assert message.startswith("models must be a Structure, a sequence of Structures")
        assert says in message
        assert not (tmp_path / "x.xtc").exists()

    def test_frames_of_different_sizes_and_mixtures_are_refused(self, tmp_path: Path) -> None:
        source = read_xtc(XTC, frames=":2")
        with pytest.raises(InvalidParameterError, match="numpy cannot make one array of"):
            write_xtc([source.xyz[0], source.xyz[1][:5]], tmp_path / "ragged.xtc")
        with pytest.raises(InvalidParameterError, match="mixes Structures with something else"):
            write_xtc([read_structure(PDB), source.xyz[0]], tmp_path / "mixed.xtc")
        assert list(tmp_path.iterdir()) == []


@pytest.mark.usefixtures("xtclib_available")
class TestATrajectoryWhereAStructureBelongs:
    """The readers found "no polymer atoms" in one; now they say what it is and where it goes."""

    def test_the_magic_number_is_what_a_real_trajectory_starts_with(self) -> None:
        from dodo.io.xtc import XTC_MAGIC

        assert XTC.read_bytes()[:4] == XTC_MAGIC

    @pytest.mark.parametrize("name", ["run.xtc", "misnamed.pdb", "noextension"])
    def test_it_is_recognised_by_name_or_by_content(self, tmp_path: Path, name: str) -> None:
        import shutil

        from dodo.exceptions import UnsupportedFormatError
        from dodo.io import read_ensemble

        path = tmp_path / name
        shutil.copy(XTC, path)
        for reader in (read_structure, read_ensemble):
            with pytest.raises(UnsupportedFormatError) as raised:
                reader(path)
            message = str(raised.value)
            assert message.startswith(f"{path} is an XTC trajectory: ")
            assert "trajectory=" in message and "-t " in message
            assert "dodo.io.read_xtc" in message

    def test_a_structure_file_is_not_mistaken_for_one(self) -> None:
        assert read_structure(PDB).n_atoms == N_ATOMS
