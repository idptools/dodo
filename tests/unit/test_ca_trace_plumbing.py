"""Tests for the plumbing around the CA-to-backbone build: processes, files, and what is said.

``test_ca_trace.py`` is about the backbone that gets built. This file is about everything around
it that can go wrong without a single atom being misplaced: a pool of workers that cannot start
or loses a member, a frame that cannot be built, an output that cannot be written, an argument
of the wrong kind. Nothing here pins a coordinate; the assertions are about structure, counts
worked out in the test, and behaviour.

Several tests run a script in a fresh interpreter, because what they test is what happens to
a *script*: a worker process started with ``spawn`` imports the script that started it, and
that cannot be imitated from inside pytest. Each is given a time limit, and a run that exceeds
it is killed with its children and reported as the hang it is.
"""

from __future__ import annotations

import os
import pickle
import signal
import subprocess
import sys
import tempfile
import textwrap
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import dodo.construct.ca_trace as trace_module
from dodo.construct.ca_trace import prepare_ca_trace, rebuild_backbone
from dodo.exceptions import GeometryError
from dodo.io import write_pdb
from dodo.structure import Structure

needs_two_cpus = pytest.mark.skipif((os.cpu_count() or 1) < 2, reason="a pool needs two CPUs")


# ---------------------------------------------------------------------------
# Synthetic traces and scripts
# ---------------------------------------------------------------------------


def _helix(n: int) -> np.ndarray:
    """Alpha carbons of an ideal helix, ``(n, 3)``: 3.83 A apart, as in ``test_ca_trace.py``."""
    index = np.arange(n)
    angle = np.radians(100.0) * index
    return np.stack([2.3 * np.cos(angle), 2.3 * np.sin(angle), 1.5 * index], axis=1)


def _ca_chain(xyz: np.ndarray, *, chain_id: str = "A") -> Structure:
    """One chain of alanine alpha carbons at ``xyz``, numbered from 1."""
    n = xyz.shape[0]
    return Structure.from_atom_records(
        xyz=np.asarray(xyz, dtype=np.float64),
        atom_name=["CA"] * n,
        element=["C"] * n,
        residue_name=["ALA"] * n,
        residue_number=list(range(1, n + 1)),
        chain_id=[chain_id] * n,
        insertion_code=[""] * n,
        b_factor=[0.0] * n,
        source="synthetic",
    )


def _helix_models(n_residues: int, n_models: int) -> list[Structure]:
    """``n_models`` copies of one helix, each shifted a little so that no two are the same."""
    base = _helix(n_residues)
    rng = np.random.default_rng(11)
    return [_ca_chain(base + rng.normal(0.0, 0.05, base.shape)) for _ in range(n_models)]


def _helix_file(path: Path, n_residues: int, n_models: int) -> Path:
    """Write :func:`_helix_models` as one multi-model PDB."""
    write_pdb(_helix_models(n_residues, n_models), path)
    return path


def _helix_trace(n_residues: int, n_models: int) -> trace_module.CATrace:
    """Return the trace :func:`rebuild_backbone` would prepare for :func:`_helix_models`."""
    models = _helix_models(n_residues, n_models)
    return prepare_ca_trace(models[0], frames=np.stack([model.xyz for model in models]))


def _run_script(
    source: str,
    tmp_path: Path,
    *arguments: str,
    timeout: float = 120.0,
    own_tmpdir: bool = True,
) -> tuple[int, str, str, Path]:
    """Run ``source`` as a script in a fresh interpreter, with its own temporary directory.

    Returns the exit status, stdout, stderr and that temporary directory. A run that outlives
    ``timeout`` is killed together with every process it started and fails the test: a hang is
    one of the defects under test, and pytest must not hang with it.

    ``own_tmpdir=False`` leaves the temporary directory as it is. The ``forkserver`` start
    method binds a socket under it, and a path as deep as pytest's is longer than a socket's
    name may be ("AF_UNIX path too long").
    """
    script = tmp_path / "script_under_test.py"
    script.write_text(textwrap.dedent(source))
    scratch = tmp_path / "tmpdir"
    scratch.mkdir(exist_ok=True)
    env = dict(os.environ)
    if own_tmpdir:
        env.update(TMPDIR=str(scratch), TEMP=str(scratch), TMP=str(scratch))
    grouped = os.name == "posix"
    process = subprocess.Popen(
        [sys.executable, str(script), *arguments],
        cwd=tmp_path,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        start_new_session=grouped,
    )
    try:
        out, err = process.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        if grouped:
            os.killpg(process.pid, signal.SIGKILL)
        else:  # pragma: no cover - not POSIX
            process.kill()
        process.communicate()
        pytest.fail(f"the script was still running after {timeout:.0f} s: it hung")
    return process.returncode, out, err, scratch


# ---------------------------------------------------------------------------
# Item 1: a script with no __main__ guard, and the file the trace travels in
# ---------------------------------------------------------------------------

#: Residues in the trace the unguarded-script test builds. MEASURED before the fix: handed to
#: the workers directly, a pickled trace of 96,574 bytes (400 residues) fell back to a serial
#: build and one of 143,383 bytes (600 residues) hung for good.
_BIG = 900
_HUNG_AT_BYTES = 143_383

_UNGUARDED = """
    # No `if __name__ == "__main__":` on purpose: that is the mistake under test.
    import sys
    import dodo

    report = dodo.rebuild_backbone(sys.argv[1], workers=2, refine=False, progress=False)
    print(f"models={len(report.models)} workers={report.workers}", flush=True)
"""


@needs_two_cpus
class TestAScriptWithoutAMainGuard:
    def test_the_trace_is_bigger_than_the_one_that_used_to_hang(self) -> None:
        """The premise of the next test: its trace is past the size that blocked the parent."""
        light = replace(_helix_trace(_BIG, 3), ca_frames=None)
        assert len(pickle.dumps(light, protocol=pickle.HIGHEST_PROTOCOL)) > _HUNG_AT_BYTES

    def test_it_is_built_in_the_calling_process_instead_of_hanging(self, tmp_path: Path) -> None:
        """Every worker dies re-importing the script; the parent must notice at any trace size.

        The parent used to write the whole pickled trace into each worker's start-up pipe. A
        worker that died before reading it left that write blocked for ever once the trace
        outgrew the pipe's buffer, so the same script that survived on a small protein froze on
        a large one, with no output at all.
        """
        ensemble = _helix_file(tmp_path / "big.pdb", _BIG, 3)
        status, out, err, scratch = _run_script(_UNGUARDED, tmp_path, str(ensemble))
        assert status == 0, err
        # Once: the workers that re-imported the script said nothing, and built nothing.
        assert out.splitlines() == ["models=3 workers=1"]
        assert list(scratch.iterdir()) == []

    def test_the_only_thing_on_stderr_is_one_warning_that_names_the_cause(
        self, tmp_path: Path
    ) -> None:
        """One warning, at the caller's line, saying what to change -- and no tracebacks.

        Each worker used to re-read the input and die in a seventy-line ``RuntimeError``
        traceback of Python's own, ahead of the one line that mattered.
        """
        ensemble = _helix_file(tmp_path / "small.pdb", 40, 3)
        status, _out, err, _scratch = _run_script(_UNGUARDED, tmp_path, str(ensemble))
        assert status == 0, err
        assert "Traceback" not in err
        warnings_shown = [line for line in err.splitlines() if "Warning" in line]
        assert len(warnings_shown) == 1, err
        (warning,) = warnings_shown
        assert "script_under_test.py:6: RuntimeWarning" in warning
        assert "runs it as the script is imported" in warning
        assert 'if __name__ == "__main__":' in warning
        assert "workers=1" in warning
        # The warning and the source line Python shows under it: nothing else.
        assert len(err.splitlines()) == 2, err


class TestLeavingAWorkerThatIsRunningTheScriptAgain:
    """``_leave_if_rerun_in_a_starting_worker`` ends exactly one kind of process."""

    @staticmethod
    def _recorded_exits(monkeypatch: pytest.MonkeyPatch) -> list[int]:
        exits: list[int] = []
        monkeypatch.setattr(trace_module.os, "_exit", exits.append)
        return exits

    def test_an_ordinary_process_is_left_alone(self, monkeypatch: pytest.MonkeyPatch) -> None:
        exits = self._recorded_exits(monkeypatch)
        trace_module._leave_if_rerun_in_a_starting_worker()
        assert exits == []

    def test_a_starting_process_that_is_not_a_build_worker_is_left_alone(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Somebody else's pool: its worker may call rebuild_backbone while it starts."""
        import multiprocessing

        exits = self._recorded_exits(monkeypatch)
        monkeypatch.setattr(multiprocessing.current_process(), "_inheriting", True, raising=False)
        trace_module._leave_if_rerun_in_a_starting_worker()
        assert exits == []

    def test_a_build_worker_that_has_finished_starting_is_left_alone(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import multiprocessing

        exits = self._recorded_exits(monkeypatch)
        current = multiprocessing.current_process()
        monkeypatch.setattr(current, "name", f"{trace_module._WORKER_NAME_PREFIX}-SpawnProcess-1")
        trace_module._leave_if_rerun_in_a_starting_worker()
        assert exits == []

    def test_a_build_worker_still_starting_leaves_with_the_status_the_parent_reads(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import multiprocessing

        exits = self._recorded_exits(monkeypatch)
        current = multiprocessing.current_process()
        monkeypatch.setattr(current, "name", f"{trace_module._WORKER_NAME_PREFIX}-SpawnProcess-1")
        monkeypatch.setattr(current, "_inheriting", True, raising=False)
        trace_module._leave_if_rerun_in_a_starting_worker()
        assert exits == [trace_module._RERUN_EXIT_STATUS]


@needs_two_cpus
class TestTheTraceReachesWorkersThroughAFile:
    @pytest.fixture
    def scratch(self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
        """Give the test a temporary directory of its own, so anything left behind is seen."""
        directory = tmp_path / "tmpdir"
        directory.mkdir()
        monkeypatch.setattr(tempfile, "tempdir", str(directory))
        return directory

    def test_a_worker_is_started_with_a_path_whatever_the_size_of_the_trace(
        self, scratch: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """What crosses the start-up pipe is the same few bytes for 40 residues and for 900."""
        import concurrent.futures

        real = concurrent.futures.ProcessPoolExecutor
        sizes: list[int] = []
        held: list[bool] = []

        def spy(*args: object, **kwargs: object) -> object:
            (directory,) = kwargs["initargs"]  # type: ignore[misc]
            assert isinstance(directory, str)
            sizes.append(len(pickle.dumps(kwargs["initargs"])))
            held.append((Path(directory) / "trace.pickle").is_file())
            return real(*args, **kwargs)  # type: ignore[arg-type]

        monkeypatch.setattr(concurrent.futures, "ProcessPoolExecutor", spy)
        for n_residues in (40, _BIG):
            _, used, _ = trace_module._build_frames(
                _helix_trace(n_residues, 3), refine=False, workers=2
            )
            assert used == 2
        assert held == [True, True]
        assert len(sizes) == 2
        assert max(sizes) < 1024
        assert abs(sizes[0] - sizes[1]) < 16  # two directory names, not two traces

    def test_a_trace_bigger_than_the_start_up_pipe_is_built_the_same_as_serially(
        self, scratch: Path
    ) -> None:
        trace = _helix_trace(_BIG, 3)
        serial, used_here, _ = trace_module._build_frames(trace, refine=False, workers=1)
        pooled, used, _ = trace_module._build_frames(trace, refine=False, workers=2)
        assert (used_here, used) == (1, 2)
        assert len(pooled) == 3
        for a, b in zip(serial, pooled, strict=True):
            assert np.array_equal(a.xyz, b.xyz)
            assert np.array_equal(a.atom_name, b.atom_name)

    def test_the_file_is_there_during_the_build_and_gone_after_it(self, scratch: Path) -> None:
        seen: list[list[str]] = []

        def advance(_residues: int) -> None:
            seen.append([entry.name for entry in scratch.iterdir()])

        trace_module._build_frames(_helix_trace(40, 3), refine=False, workers=2, advance=advance)
        assert len(seen) == 3
        for entries in seen:
            assert len(entries) == 1
            assert entries[0].startswith("dodo-backbone-")
        assert list(scratch.iterdir()) == []

    def test_the_file_is_gone_after_ctrl_c(self, scratch: Path) -> None:
        def interrupt(_residues: int) -> None:
            assert list(scratch.iterdir()) != []
            raise KeyboardInterrupt

        with pytest.raises(KeyboardInterrupt):
            trace_module._build_frames(
                _helix_trace(40, 6), refine=False, workers=2, advance=interrupt
            )
        assert list(scratch.iterdir()) == []

    def test_the_file_is_gone_after_a_frame_fails_in_a_worker(self, scratch: Path) -> None:
        """A frame with two alpha carbons on one point cannot be built; the error must not leak."""
        trace = _helix_trace(40, 4)
        assert trace.ca_frames is not None
        trace.ca_frames[2, 11] = trace.ca_frames[2, 10]
        with pytest.raises(GeometryError, match="coincide"):
            trace_module._build_frames(trace, refine=False, workers=2)
        assert list(scratch.iterdir()) == []

    def test_a_trace_that_cannot_be_written_is_built_here_and_the_report_says_so(
        self, scratch: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        def full(_trace: object) -> str:
            raise OSError(28, "No space left on device")

        monkeypatch.setattr(trace_module, "_trace_handoff", full)
        events: list[str] = []
        with pytest.warns(RuntimeWarning, match="could not be written") as caught:
            models, used, outcomes = trace_module._build_frames(
                _helix_trace(40, 3), refine=False, workers=2, events=events
            )
        assert len(caught) == 1
        assert (len(models), used, len(outcomes)) == (3, 1, 3)
        assert len(events) == 1
        assert "No space left on device" in events[0]
        assert "built in this process" in events[0]


# ---------------------------------------------------------------------------
# Item 2: a process that may not start workers of its own
# ---------------------------------------------------------------------------

_INSIDE_A_POOL = """
    import json
    import multiprocessing
    import sys
    import warnings


    def job(path, workers):
        import dodo
        from dodo.construct import ca_trace

        if workers is None:
            # Decide for a pool whatever the size of the job: the decision is not under test.
            real = ca_trace.choose_workers
            ca_trace.choose_workers = lambda asked, **kw: 2 if asked is None else real(asked, **kw)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            report = dodo.rebuild_backbone(path, workers=workers, refine=False, progress=False)
        return {
            "daemon": multiprocessing.current_process().daemon,
            "models": len(report.models),
            "workers": report.workers,
            "notes": [note for note in report.notes if "daemonic" in note],
            "warnings": [str(w.message) for w in caught if "daemonic" in str(w.message)],
        }


    if __name__ == "__main__":
        method, path = sys.argv[1], sys.argv[2]
        with multiprocessing.get_context(method).Pool(1) as pool:
            print(json.dumps([pool.apply(job, (path, workers)) for workers in (None, 2, 1)]))
"""


def _start_methods() -> list[str]:
    import multiprocessing

    return multiprocessing.get_all_start_methods()


class TestInsideAnotherPoolsWorker:
    """``multiprocessing.Pool`` workers are daemonic, and a daemon may have no children."""

    @pytest.mark.parametrize("method", _start_methods())
    def test_the_frames_are_built_in_the_worker_and_the_report_says_why(
        self, tmp_path: Path, method: str
    ) -> None:
        """With every default this used to be a bare ``AssertionError`` from multiprocessing."""
        import json

        ensemble = _helix_file(tmp_path / "small.pdb", 40, 3)
        status, out, err, _ = _run_script(
            _INSIDE_A_POOL, tmp_path, method, str(ensemble), own_tmpdir=False
        )
        assert status == 0, err
        automatic, explicit, one = json.loads(out)
        for result in (automatic, explicit, one):
            assert result["daemon"] is True  # the premise: the call really ran in a daemon
            assert (result["models"], result["workers"]) == (3, 1)
        # A pool was wanted and could not be had: on the record both times, and aloud only
        # for the caller who named a number and did not get it.
        assert len(automatic["notes"]) == 1 and automatic["warnings"] == []
        assert len(explicit["notes"]) == 1 and len(explicit["warnings"]) == 1
        assert "not by 2 worker processes" in explicit["notes"][0]
        assert "workers=1" in explicit["warnings"][0]
        # workers=1 never wanted a pool, so there is nothing to explain.
        assert one["notes"] == [] and one["warnings"] == []

    @staticmethod
    def _no_pool_allowed(monkeypatch: pytest.MonkeyPatch) -> None:
        import concurrent.futures

        def refuse(*_args: object, **_kwargs: object) -> object:
            raise AssertionError("a pool was started")

        monkeypatch.setattr(concurrent.futures, "ProcessPoolExecutor", refuse)

    def test_an_ordinary_process_may_start_workers(self) -> None:
        assert trace_module._why_no_workers() is None

    def test_a_daemonic_process_builds_here_without_trying_a_pool(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import multiprocessing

        monkeypatch.setitem(multiprocessing.current_process()._config, "daemon", True)
        self._no_pool_allowed(monkeypatch)
        trace = _helix_trace(40, 3)
        events: list[str] = []
        with pytest.warns(RuntimeWarning, match="daemonic") as caught:
            models, used, _ = trace_module._build_frames(
                trace, refine=False, workers=3, events=events
            )
        assert len(caught) == 1
        assert (len(models), used) == (3, 1)
        assert len(events) == 1 and "not by 3 worker processes" in events[0]

    def test_a_process_still_being_started_builds_here_without_trying_a_pool(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """A child of the caller's own pool that runs the call as its main module is imported."""
        import multiprocessing

        monkeypatch.setattr(multiprocessing.current_process(), "_inheriting", True, raising=False)
        self._no_pool_allowed(monkeypatch)
        events: list[str] = []
        with pytest.warns(RuntimeWarning, match="still being started"):
            models, used, _ = trace_module._build_frames(
                _helix_trace(40, 3), refine=False, workers=2, events=events
            )
        assert (len(models), used) == (3, 1)
        assert len(events) == 1 and "still being started" in events[0]

    def test_nothing_is_said_when_no_pool_was_wanted(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """One frame, or workers=1: the daemon is not why the build is serial, so no note."""
        import multiprocessing
        import warnings

        monkeypatch.setitem(multiprocessing.current_process()._config, "daemon", True)
        for trace, workers in ((_helix_trace(40, 1), 4), (_helix_trace(40, 3), 1)):
            events: list[str] = []
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                _, used, _ = trace_module._build_frames(
                    trace, refine=False, workers=workers, events=events
                )
            assert used == 1
            assert events == []


# ---------------------------------------------------------------------------
# Item 3: a frame that cannot be built
# ---------------------------------------------------------------------------


def _models_with_a_coincident_pair(n_models: int, bad: dict[int, list[int]]) -> list[Structure]:
    """Return helix models with, for each ``model: residues`` of ``bad``, residue r on r - 1.

    Indices are 0-based positions; the residues are numbered from 1, so position 10 is ALA11.
    """
    models = _helix_models(40, n_models)
    for model, residues in bad.items():
        for residue in residues:
            models[model].xyz[residue] = models[model].xyz[residue - 1]
    return models


class TestAFrameWithCoincidentAlphaCarbons:
    """Found before anything is built, and named the way the caller counts frames."""

    @staticmethod
    def _count_builds(monkeypatch: pytest.MonkeyPatch) -> list[int]:
        calls: list[int] = []
        real = trace_module._build_frame_outcome

        def counted(*args: object, **kwargs: object) -> object:
            calls.append(1)
            return real(*args, **kwargs)  # type: ignore[arg-type]

        monkeypatch.setattr(trace_module, "_build_frame_outcome", counted)
        return calls

    def test_a_model_of_a_file_is_named_by_its_number_and_its_frames_index(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Model 4 of 5 used to fail after three models were built, by a message naming nothing."""
        path = tmp_path / "ensemble.pdb"
        write_pdb(_models_with_a_coincident_pair(5, {3: [10]}), path)
        builds = self._count_builds(monkeypatch)
        with pytest.raises(GeometryError) as raised:
            rebuild_backbone(path, workers=1, progress=False)
        message = str(raised.value)
        assert message.startswith("Model 4 of ensemble.pdb (index 3 for frames=): ")
        assert "A:ALA10 and A:ALA11 are at the same position" in message
        assert "nothing was built" in message
        assert builds == []

    def test_the_name_follows_the_selection_not_the_position_in_it(self, tmp_path: Path) -> None:
        path = tmp_path / "ensemble.pdb"
        write_pdb(_models_with_a_coincident_pair(5, {3: [10]}), path)
        with pytest.raises(GeometryError, match=r"^Model 4 of ensemble\.pdb \(index 3 for"):
            rebuild_backbone(path, frames=[4, 3], workers=1, progress=False)
        # Left out, as the message advises, and the rest builds.
        report = rebuild_backbone(path, frames=[0, 1, 2, 4], workers=1, progress=False)
        assert report.n_frames == 4

    def test_a_trajectory_frame_is_named_by_its_index_in_the_file(self, tmp_path: Path) -> None:
        pytest.importorskip("xtclib")
        from dodo.io.xtc import write_xtc

        models = _models_with_a_coincident_pair(6, {4: [20]})
        write_pdb(models[0], tmp_path / "top.pdb")
        write_xtc(np.stack([model.xyz for model in models]), tmp_path / "run.xtc")
        for selection in (None, "2:", [5, 4]):
            with pytest.raises(GeometryError) as raised:
                rebuild_backbone(
                    tmp_path / "top.pdb",
                    trajectory=tmp_path / "run.xtc",
                    frames=selection,
                    workers=1,
                    progress=False,
                )
            message = str(raised.value)
            assert message.startswith("Frame 4 of run.xtc (counting from 0): "), selection
            assert "A:ALA20 and A:ALA21" in message

    def test_one_structure_names_the_residues_and_no_frame(self) -> None:
        (model,) = _models_with_a_coincident_pair(1, {0: [10]})
        with pytest.raises(GeometryError) as raised:
            rebuild_backbone(model, progress=False)
        message = str(raised.value)
        assert message.startswith("The alpha carbons of A:ALA10 and A:ALA11 are at the same")
        assert "frame" not in message.lower() and "model" not in message.lower()

    def test_every_bad_frame_and_pair_is_counted(self) -> None:
        models = _models_with_a_coincident_pair(8, {2: [10, 30], 5: [7], 6: [7]})
        with pytest.raises(GeometryError) as raised:
            prepare_ca_trace(models[0], frames=np.stack([model.xyz for model in models]))
        message = str(raised.value)
        assert message.startswith("Frame 2: the alpha carbons of A:ALA10 and A:ALA11")
        assert "(2 such pairs)" in message
        assert "The same is true of frame 5, frame 6." in message

    def test_labels_have_to_name_every_frame(self) -> None:
        from dodo.exceptions import InvalidParameterError

        models = _helix_models(40, 3)
        frames = np.stack([model.xyz for model in models])
        with pytest.raises(InvalidParameterError, match="frame_labels must name each frame"):
            prepare_ca_trace(models[0], frames=frames, frame_labels=["a", "b"])

    def test_atoms_that_coincide_across_a_chain_boundary_are_not_a_bonded_pair(self) -> None:
        """Only a pair a peptide unit is built across is refused: none is built between chains."""
        first = _helix(12)
        second = _helix(12) - _helix(12)[0] + first[-1]  # chain B starts where chain A ends
        assert np.array_equal(second[0], first[-1])
        n = 24
        structure = Structure.from_atom_records(
            xyz=np.concatenate([first, second]),
            atom_name=["CA"] * n,
            element=["C"] * n,
            residue_name=["ALA"] * n,
            residue_number=[*range(1, 13), *range(1, 13)],
            chain_id=["A"] * 12 + ["B"] * 12,
            insertion_code=[""] * n,
            b_factor=[0.0] * n,
            source="synthetic",
        )
        report = rebuild_backbone(structure, refine=False, progress=False)
        assert [segment.n_residues for segment in report.segments] == [12, 12]


class TestAnErrorRaisedWhileBuildingAFrame:
    """It leaves as the type it was raised as, with the frame in front of its message."""

    @staticmethod
    def _trace_with_an_unbuildable_frame(n_models: int, frame: int) -> trace_module.CATrace:
        """Spoil one frame AFTER the trace was prepared, so only the builder can object."""
        trace = _helix_trace(40, n_models)
        assert trace.ca_frames is not None
        trace.ca_frames[frame, 11] = trace.ca_frames[frame, 10]
        return trace

    def test_built_here_the_frame_is_named_and_the_type_kept(self) -> None:
        trace = self._trace_with_an_unbuildable_frame(4, 2)
        with pytest.raises(GeometryError) as raised:
            trace_module._build_frames(trace, refine=False, workers=1)
        message = str(raised.value)
        assert type(raised.value) is GeometryError
        assert message.startswith("Frame 2: Two consecutive alpha carbons coincide")
        assert "no model was returned and nothing was written" in message

    @needs_two_cpus
    def test_built_in_a_worker_the_frame_is_named_and_the_type_kept(self) -> None:
        trace = self._trace_with_an_unbuildable_frame(6, 4)
        labels = [f"model {number} of six.pdb" for number in range(1, 7)]
        with pytest.raises(GeometryError) as raised:
            trace_module._build_frames(trace, refine=False, workers=2, frame_labels=labels)
        message = str(raised.value)
        assert type(raised.value) is GeometryError
        assert message.startswith("Model 5 of six.pdb: Two consecutive alpha carbons coincide")
        assert "no model was returned and nothing was written" in message
        # Still the worker's own exception: its traceback travels with it.
        assert raised.value.__cause__ is not None

    def test_an_error_that_is_not_dodos_keeps_its_type_too(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        def broken(_trace: object, coordinates: object, **_kwargs: object) -> object:
            raise ZeroDivisionError("float division by zero")

        monkeypatch.setattr(trace_module, "_build_frame_outcome", broken)
        with pytest.raises(
            ZeroDivisionError, match=r"^Frame 0: float division by zero\. The build"
        ):
            trace_module._build_frames(_helix_trace(40, 3), refine=False, workers=1)

    def test_a_single_structure_has_no_frame_to_name(self, monkeypatch: pytest.MonkeyPatch) -> None:
        def broken(_trace: object, coordinates: object, **_kwargs: object) -> object:
            raise GeometryError("no good")

        monkeypatch.setattr(trace_module, "_build_frame_outcome", broken)
        with pytest.raises(GeometryError, match=r"^no good$"):
            trace_module._build_frames(_helix_trace(40, 1), refine=False, workers=1)

    def test_the_error_is_the_same_object_with_its_message_extended(self) -> None:
        error = GeometryError("The segment is too crowded.")
        trace_module._name_the_failed_frame(error, "frame 7 of run.xtc")
        assert error.args == (
            "Frame 7 of run.xtc: The segment is too crowded. The build stopped at this frame: "
            "no model was returned and nothing was written. To build the others, leave it out "
            "with frames= (--frames on the command line).",
        )

    def test_an_error_whose_message_is_not_one_string_is_not_rewritten(self) -> None:
        error = OSError(28, "No space left on device")
        trace_module._name_the_failed_frame(error, "frame 7")
        assert error.args == (28, "No space left on device")
        assert str(error) == "[Errno 28] No space left on device"
        if sys.version_info >= (3, 11):
            assert error.__notes__[0].startswith("Raised while building frame 7.")


# ---------------------------------------------------------------------------
# Item 4: a worker that dies at work
# ---------------------------------------------------------------------------

#: A guarded script whose WORKERS die on one frame. A worker started with ``spawn`` imports the
#: script that started it, so what the script does to ``ca_trace`` at import it does in every
#: worker. Each build a worker begins is written to a log; the parent's own builds to another.
_A_WORKER_DIES = """
    import json
    import multiprocessing
    import os
    import signal
    import sys
    import time
    import warnings

    import numpy as np

    import dodo
    from dodo.construct import ca_trace
    from dodo.exceptions import DodoError

    MODE, PATH, SCRATCH = sys.argv[1], sys.argv[2], sys.argv[3]
    KILLER = 6
    in_worker = multiprocessing.current_process().name != "MainProcess"
    real_worker_build = ca_trace._worker_build
    real_frame_build = ca_trace._build_frame_outcome


    def dying(index, *rest):
        with open(os.path.join(SCRATCH, "worker_builds"), "a") as log:
            log.write(f"{index}\\n")
        died_before = os.path.join(SCRATCH, "died")
        if index == KILLER and (MODE == "always" or not os.path.exists(died_before)):
            open(died_before, "w").close()
            if MODE == "always" and hasattr(signal, "SIGKILL"):
                os.kill(os.getpid(), signal.SIGKILL)
            os._exit(3)
        time.sleep(0.05)  # long enough that the other worker cannot finish two frames meanwhile
        return real_worker_build(index, *rest)


    def counted(*args, **kwargs):
        with open(os.path.join(SCRATCH, "parent_builds"), "a") as log:
            log.write("1\\n")
        return real_frame_build(*args, **kwargs)


    if in_worker:
        ca_trace._worker_build = dying

    if __name__ == "__main__":
        expected = dodo.rebuild_backbone(PATH, workers=1, refine=False, progress=False)
        ca_trace._build_frame_outcome = counted
        result = {}
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                report = dodo.rebuild_backbone(PATH, workers=2, refine=False, progress=False)
            except DodoError as error:
                result.update(raised=type(error).__name__, message=str(error))
            else:
                result.update(
                    models=len(report.models),
                    workers=report.workers,
                    same_as_serial=all(
                        np.array_equal(a.xyz, b.xyz)
                        for a, b in zip(report.models, expected.models, strict=True)
                    ),
                    notes=[note for note in report.notes if "worker process" in note],
                )
        result["warnings"] = [str(w.message) for w in caught]

        def lines(name):
            path = os.path.join(SCRATCH, name)
            return open(path).read().split() if os.path.exists(path) else []

        result["worker_builds"] = [int(line) for line in lines("worker_builds")]
        result["parent_builds"] = len(lines("parent_builds"))
        print(json.dumps(result))
"""


@needs_two_cpus
class TestAWorkerThatDiesAtWork:
    N_FRAMES: int = 12
    KILLER: int = 6

    def _run(self, tmp_path: Path, mode: str) -> dict[str, object]:
        import json

        ensemble = _helix_file(tmp_path / "ensemble.pdb", 40, self.N_FRAMES)
        scratch = tmp_path / "log"
        scratch.mkdir()
        status, out, err, tmpdir = _run_script(
            _A_WORKER_DIES, tmp_path, mode, str(ensemble), str(scratch)
        )
        assert status == 0, err
        assert list(tmpdir.iterdir()) == []  # the trace file is gone on this path too
        result: dict[str, object] = json.loads(out)
        return result

    def test_frames_already_built_are_kept_and_only_the_rest_built_again(
        self, tmp_path: Path
    ) -> None:
        """One death used to throw away every finished frame and rebuild all of them serially."""
        result = self._run(tmp_path, "once")
        assert result.get("raised") is None, result
        assert (result["models"], result["workers"]) == (self.N_FRAMES, 2)
        assert result["same_as_serial"] is True
        builds = result["worker_builds"]
        assert isinstance(builds, list)
        times_built = {index: builds.count(index) for index in range(self.N_FRAMES)}
        # The frame that killed its worker was begun twice: once to die, once alone.
        assert times_built[self.KILLER] == 2
        assert set(times_built.values()) <= {1, 2}
        # Built again: that frame and whatever the other worker had under way -- not the lot.
        again = [index for index, times in times_built.items() if times == 2]
        assert len(again) <= 3, times_built
        # And none of it in the calling process, which a real crash would have taken down.
        assert result["parent_builds"] == 0

    def test_the_warning_says_a_worker_died_not_that_workers_could_not_start(
        self, tmp_path: Path
    ) -> None:
        result = self._run(tmp_path, "once")
        warnings_shown = result["warnings"]
        assert isinstance(warnings_shown, list)
        assert len(warnings_shown) == 1, warnings_shown
        assert "A worker process died while the frames were being built" in warnings_shown[0]
        assert "it exited with status 3" in warnings_shown[0]
        assert "could not start" not in warnings_shown[0]
        assert "__main__" not in warnings_shown[0]
        notes = result["notes"]
        assert isinstance(notes, list)
        assert len(notes) == 1
        assert "died once" in notes[0] and "were kept" in notes[0]

    def test_a_frame_that_kills_its_worker_twice_ends_the_run_and_is_named(
        self, tmp_path: Path
    ) -> None:
        result = self._run(tmp_path, "always")
        assert result.get("raised") == "BuildError", result
        message = result["message"]
        assert isinstance(message, str)
        assert message.startswith(
            f"Model {self.KILLER + 1} of ensemble.pdb (index {self.KILLER} for frames=) could "
            f"not be built"
        )
        assert "the worker that then built it on its own died too" in message
        assert "nothing was written" in message
        if hasattr(signal, "SIGKILL"):
            assert "killed by signal 9, SIGKILL" in message
        builds = result["worker_builds"]
        assert isinstance(builds, list)
        # Twice in a worker, then no more -- and never in the calling process.
        assert builds.count(self.KILLER) == 2
        assert result["parent_builds"] == 0


class TestHowAWorkerEnded:
    def test_a_status_above_zero_is_an_exit(self) -> None:
        assert trace_module._describe_death((0, 3, -15)) == "it exited with status 3"

    def test_a_negative_status_is_the_signal_that_killed_it(self) -> None:
        if not hasattr(signal, "SIGKILL"):
            pytest.skip("no SIGKILL on this platform")
        assert trace_module._describe_death((-15, None, -9)) == "it was killed by signal 9, SIGKILL"

    def test_workers_the_pool_terminated_itself_say_nothing(self) -> None:
        assert trace_module._describe_death((-signal.SIGTERM, -signal.SIGTERM)) == (
            "it was terminated"
        )


@needs_two_cpus
class TestWorkersThatNeverStart:
    def test_the_frames_are_built_here_and_the_cause_is_not_called_a_death(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """No worker loads the trace (its file is missing): nothing built, so nothing to keep."""
        empty = tmp_path / "handoff"

        def without_the_trace(_trace: object) -> str:
            empty.mkdir()
            return str(empty)

        monkeypatch.setattr(trace_module, "_trace_handoff", without_the_trace)
        events: list[str] = []
        with pytest.warns(RuntimeWarning) as caught:
            models, used, _ = trace_module._build_frames(
                _helix_trace(40, 3), refine=False, workers=2, events=events
            )
        assert len(caught) == 1
        said = str(caught[0].message)
        assert said.startswith("Parallel workers could not start (")
        assert "died" not in said
        assert (len(models), used) == (3, 1)
        assert len(events) == 1 and "built in this process" in events[0]
        assert not empty.exists()


# ---------------------------------------------------------------------------
# Item 6: the connectivity written is the connectivity built
# ---------------------------------------------------------------------------


def _conect_bonds(path: Path) -> int:
    """Count the bonds a PDB file's CONECT records state (each is listed once, from one end)."""
    bonds = 0
    for line in path.read_text().splitlines():
        if line.startswith("CONECT"):
            bonds += len(line[11:]) // 5
    return bonds


def _models_with_a_long_bond(
    n_models: int, long_in: list[int], *, junction: int = 20
) -> list[Structure]:
    """Helix models whose bond after residue ``junction`` is 6 A long in the models named."""
    models = _helix_models(40, n_models)
    for model in long_in:
        xyz = models[model].xyz
        step = xyz[junction + 1] - xyz[junction]
        xyz[junction + 1 :] += step / np.linalg.norm(step) * (6.0 - np.linalg.norm(step))
    return models


class TestConnectivityIsWhatWasBuilt:
    """A bond stretched in the first model alone is built across, so it has to be written.

    The chain is cut only where a bond is long in EVERY model, so a peptide unit is built across
    this one in all of them -- but the writers used to decide the file's one set of bonds from
    the first model's coordinates, and left it out for every model.
    """

    N: int = 40
    #: N-CA, CA-C and C-O in each residue, and a peptide bond between each consecutive pair.
    EVERY_BOND: int = 4 * 40 - 1

    @pytest.fixture
    def report(self, tmp_path: Path) -> trace_module.CATraceReport:
        write_pdb(_models_with_a_long_bond(5, [0]), tmp_path / "in.pdb")
        report = rebuild_backbone(tmp_path / "in.pdb", workers=1, refine=False, progress=False)
        assert len(report.segments) == 1  # the premise: one long model does not cut the chain
        return report

    def test_the_trace_says_which_residues_it_bonded(self) -> None:
        models = _models_with_a_long_bond(3, [0, 1, 2])
        trace = prepare_ca_trace(models[0], frames=np.stack([model.xyz for model in models]))
        assert [segment.n_residues for segment in trace.segments] == [21, 19]
        bonded = trace.bonded_to_next
        assert bonded.dtype == np.bool_ and bonded.shape == (self.N - 1,)
        assert np.flatnonzero(~bonded).tolist() == [20]

    def test_a_multi_model_pdb_states_every_bond(
        self, report: trace_module.CATraceReport, tmp_path: Path
    ) -> None:
        report.write(tmp_path / "out.pdb")
        assert _conect_bonds(tmp_path / "out.pdb") == self.EVERY_BOND

    def test_a_multi_model_mmcif_states_every_bond(
        self, report: trace_module.CATraceReport, tmp_path: Path
    ) -> None:
        report.write(tmp_path / "out.cif")
        rows = [
            line
            for line in (tmp_path / "out.cif").read_text().splitlines()
            if line.startswith("covale")
        ]
        assert len(rows) == self.EVERY_BOND

    def test_the_topology_beside_an_xtc_states_every_bond(
        self, report: trace_module.CATraceReport, tmp_path: Path
    ) -> None:
        pytest.importorskip("xtclib")
        report.write(tmp_path / "out.xtc", topology_path=tmp_path / "top.pdb")
        assert _conect_bonds(tmp_path / "top.pdb") == self.EVERY_BOND

    def test_a_bond_long_in_every_model_is_a_break_and_is_not_stated(self, tmp_path: Path) -> None:
        write_pdb(_models_with_a_long_bond(3, [0, 1, 2]), tmp_path / "in.pdb")
        report = rebuild_backbone(tmp_path / "in.pdb", workers=1, refine=False, progress=False)
        assert len(report.segments) == 2
        report.write(tmp_path / "out.pdb")
        assert _conect_bonds(tmp_path / "out.pdb") == self.EVERY_BOND - 1


# ---------------------------------------------------------------------------
# Item 7: coordinates a PDB file cannot hold
# ---------------------------------------------------------------------------


def _far_ensemble(path: Path, far_models: list[int], n_models: int = 4) -> Path:
    """Write helix models as multi-model mmCIF, those named moved to x = -1500 A.

    mmCIF, because it is the format that can hold them: a PDB coordinate column stops at -999.999.
    """
    from dodo.io import write_structure

    models = _helix_models(40, n_models)
    for model in far_models:
        models[model].xyz[:, 0] -= 1500.0
    write_structure(models, path)
    return path


class TestCoordinatesAPdbCannotHold:
    """Refused before the build when the output is named, and never half-written."""

    @staticmethod
    def _count_builds(monkeypatch: pytest.MonkeyPatch) -> list[int]:
        calls: list[int] = []
        real = trace_module._build_frame_outcome

        def counted(*args: object, **kwargs: object) -> object:
            calls.append(1)
            return real(*args, **kwargs)  # type: ignore[arg-type]

        monkeypatch.setattr(trace_module, "_build_frame_outcome", counted)
        return calls

    def test_a_named_pdb_output_is_refused_before_anything_is_built(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The whole build used to run first; the alpha carbons were known before it began."""
        from dodo.exceptions import StructureFileError

        source = _far_ensemble(tmp_path / "far.cif", [2])
        builds = self._count_builds(monkeypatch)
        with pytest.raises(StructureFileError) as raised:
            rebuild_backbone(source, output=tmp_path / "out.pdb", workers=1, progress=False)
        message = str(raised.value)
        assert builds == []
        assert message.startswith("40 alpha carbon(s) lie outside the range a PDB file's")
        assert "A:ALA1 in model 3 of far.cif (index 2 for frames=)" in message
        assert "Nothing was built" in message
        assert "NAME.cif" in message
        assert not (tmp_path / "out.pdb").exists()

    def test_an_mmcif_output_holds_them(self, tmp_path: Path) -> None:
        source = _far_ensemble(tmp_path / "far.cif", [2])
        report = rebuild_backbone(
            source, output=tmp_path / "out.cif", workers=1, refine=False, progress=False
        )
        report.write(tmp_path / "out.cif")
        assert (tmp_path / "out.cif").is_file()

    def test_a_topology_holds_the_first_model_only_so_only_that_one_is_looked_at(
        self, tmp_path: Path
    ) -> None:
        pytest.importorskip("xtclib")
        from dodo.exceptions import StructureFileError

        later = _far_ensemble(tmp_path / "later.cif", [2])
        report = rebuild_backbone(
            later, output=tmp_path / "ok.xtc", workers=1, refine=False, progress=False
        )
        assert [path.name for path in report.write(tmp_path / "ok.xtc")] == ["ok.xtc", "ok.pdb"]

        first = _far_ensemble(tmp_path / "first.cif", [0])
        with pytest.raises(StructureFileError) as raised:
            rebuild_backbone(first, output=tmp_path / "no.xtc", workers=1, progress=False)
        message = str(raised.value)
        assert "so the topology" in message and "no.pdb cannot be written as PDB" in message
        assert "--topology-out NAME.cif" in message and "mmCIF" in message
        # ... and with the topology named as mmCIF, as the message says, it is built and written.
        report = rebuild_backbone(
            first,
            output=tmp_path / "yes.xtc",
            topology_path=tmp_path / "yes.cif",
            workers=1,
            refine=False,
            progress=False,
        )
        written = report.write(tmp_path / "yes.xtc", topology_path=tmp_path / "yes.cif")
        assert [path.name for path in written] == ["yes.xtc", "yes.cif"]

    def test_an_xtc_is_never_left_without_its_topology(self, tmp_path: Path) -> None:
        """Written without naming the output first: the refusal comes at the write, cleanly.

        The trajectory used to be written, then the topology refused, leaving 2,000 frames on
        disk that nothing could open.
        """
        pytest.importorskip("xtclib")
        from dodo.exceptions import StructureFileError

        source = _far_ensemble(tmp_path / "far.cif", [0])
        report = rebuild_backbone(source, workers=1, refine=False, progress=False)
        with pytest.raises(StructureFileError) as raised:
            report.write(tmp_path / "out.xtc")
        assert not (tmp_path / "out.xtc").exists()
        assert not (tmp_path / "out.pdb").exists()
        message = str(raised.value)
        assert "atom(s) lie outside the range" in message
        assert "--topology-out NAME.cif" in message

    def test_a_trajectory_that_fails_takes_its_topology_with_it(self, tmp_path: Path) -> None:
        """The other half of the same promise: no topology for a trajectory that is not there."""
        pytest.importorskip("xtclib")
        from dodo.exceptions import InvalidParameterError

        report = rebuild_backbone(
            _helix_file(tmp_path / "in.pdb", 40, 3), workers=1, refine=False, progress=False
        )
        # 6 nm times a precision of 1e9 is past the 32-bit integers XTC stores: refused by the
        # trajectory writer, after the topology is on disk.
        with pytest.raises(InvalidParameterError, match="32-bit integers"):
            report.write(tmp_path / "out.xtc", precision=1.0e9)
        assert not (tmp_path / "out.xtc").exists()
        assert not (tmp_path / "out.pdb").exists()

    def test_the_paths_are_checked_before_the_input_is_read(self, tmp_path: Path) -> None:
        """The input does not even exist: the refusal is about the output, so it came first."""
        from dodo.exceptions import InvalidParameterError

        missing = tmp_path / "not_there.pdb"
        with pytest.raises(InvalidParameterError, match="will not overwrite the file it was given"):
            rebuild_backbone(missing, output=missing, progress=False)

    def test_a_topology_path_needs_the_output_it_goes_beside(self, tmp_path: Path) -> None:
        from dodo.exceptions import InvalidParameterError

        with pytest.raises(InvalidParameterError, match="needs output= as well"):
            rebuild_backbone(
                _helix_file(tmp_path / "in.pdb", 40, 2),
                topology_path=tmp_path / "top.pdb",
                progress=False,
            )


# ---------------------------------------------------------------------------
# Item 8: what the writer had to decide reaches the report
# ---------------------------------------------------------------------------


def _ca_pdb(path: Path, chains: list[tuple[str, int]], *, n_models: int = 1) -> Path:
    """Write CA-only helices as PDB text by hand: ``(chain id, residues)`` per chain, TER between.

    By hand because the point is ids a writer would not produce: blank ones, and one id used
    by two chains that are not next to each other.
    """
    lines: list[str] = []
    for model in range(n_models):
        if n_models > 1:
            lines.append(f"MODEL     {model + 1:>4}")
        serial = 1
        for position, (chain_id, n_residues) in enumerate(chains):
            xyz = _helix(n_residues) + np.array([25.0 * position, 0.0, 0.1 * model])
            for residue, (x, y, z) in enumerate(xyz.tolist(), start=1):
                lines.append(
                    f"ATOM  {serial:5d}  CA  ALA {chain_id or ' '}{residue:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C"
                )
                serial += 1
            lines.append("TER")
        if n_models > 1:
            lines.append("ENDMDL")
    lines.append("END")
    path.write_text("\n".join(lines) + "\n")
    return path


class TestWhatTheWriterDecidedReachesTheReport:
    """Chain ids the output format cannot keep are changed by the writer; the report must say so.

    The note used to land on the first model only, after the summary had been printed, so the
    file came out with other chain ids than the input had and nothing anyone saw said why.
    """

    @staticmethod
    def _built(path: Path) -> trace_module.CATraceReport:
        return rebuild_backbone(path, workers=1, refine=False, progress=False)

    @staticmethod
    def _chain_ids(path: Path) -> list[str]:
        from dodo.io import read_structure

        return [chain.chain_id for chain in read_structure(path).chains]

    def test_the_premise_the_reader_keeps_blank_and_repeated_ids(self, tmp_path: Path) -> None:
        blank = self._built(_ca_pdb(tmp_path / "blank.pdb", [("", 8), ("", 8)]))
        assert [chain.chain_id for chain in blank.models[0].chains] == ["", ""]
        aba = self._built(_ca_pdb(tmp_path / "aba.pdb", [("A", 8), ("B", 8), ("A", 8)]))
        assert [chain.chain_id for chain in aba.models[0].chains] == ["A", "B", "A"]

    def test_blank_ids_written_as_pdb_get_letters_and_the_report_says_so(
        self, tmp_path: Path
    ) -> None:
        report = self._built(_ca_pdb(tmp_path / "blank.pdb", [("", 8), ("", 8)]))
        before = list(report.notes)
        report.write(tmp_path / "out.pdb")
        assert self._chain_ids(tmp_path / "out.pdb") == ["A", "B"]
        added = [note for note in report.notes if note not in before]
        assert len(added) == 1
        assert "(unset)->A, (unset)->B" in added[0]
        assert added[0] in report.summary()

    def test_blank_ids_written_as_mmcif_get_numbers_and_the_report_says_so(
        self, tmp_path: Path
    ) -> None:
        report = self._built(_ca_pdb(tmp_path / "blank.pdb", [("", 8), ("", 8)]))
        before = list(report.notes)
        report.write(tmp_path / "out.cif")
        assert self._chain_ids(tmp_path / "out.cif") == ["1", "2"]
        added = [note for note in report.notes if note not in before]
        assert len(added) == 1
        assert "(unset)->1, (unset)->2" in added[0]

    def test_a_repeated_id_written_as_mmcif_is_numbered_and_the_report_says_so(
        self, tmp_path: Path
    ) -> None:
        report = self._built(_ca_pdb(tmp_path / "aba.pdb", [("A", 8), ("B", 8), ("A", 8)]))
        before = list(report.notes)
        report.write(tmp_path / "out.cif")
        assert self._chain_ids(tmp_path / "out.cif") == ["A", "B", "A-2"]
        added = [note for note in report.notes if note not in before]
        assert len(added) == 1
        assert "A->A-2" in added[0]

    def test_a_repeated_id_written_as_pdb_is_kept_so_there_is_nothing_to_say(
        self, tmp_path: Path
    ) -> None:
        """A TER record keeps two chains A apart in PDB: three chains out, no id changed."""
        report = self._built(_ca_pdb(tmp_path / "aba.pdb", [("A", 8), ("B", 8), ("A", 8)]))
        before = list(report.notes)
        report.write(tmp_path / "out.pdb")
        assert self._chain_ids(tmp_path / "out.pdb") == ["A", "B", "A"]
        assert report.notes == before

    def test_a_note_on_every_model_of_an_ensemble_is_on_the_report_once(
        self, tmp_path: Path
    ) -> None:
        report = self._built(_ca_pdb(tmp_path / "blank.pdb", [("", 8), ("", 8)], n_models=4))
        assert report.n_frames == 4
        report.write(tmp_path / "out.cif")
        on_models = [
            sum("have no chain id" in note for note in model.notes) for model in report.models
        ]
        assert on_models == [1, 1, 1, 1]  # the premise: the writer noted it on each
        assert sum("have no chain id" in note for note in report.notes) == 1
        # Written again, it is not recorded again.
        report.write(tmp_path / "again.cif")
        assert sum("have no chain id" in note for note in report.notes) == 1

    def test_the_topology_beside_an_xtc_is_a_written_file_too(self, tmp_path: Path) -> None:
        pytest.importorskip("xtclib")
        report = self._built(_ca_pdb(tmp_path / "blank.pdb", [("", 8), ("", 8)], n_models=3))
        report.write(tmp_path / "out.xtc", topology_path=tmp_path / "top.cif")
        assert sum("have no chain id" in note for note in report.notes) == 1


# ---------------------------------------------------------------------------
# Item 9: arguments, and where a report may be written
# ---------------------------------------------------------------------------


class TestArgumentsAreCheckedBeforeAnythingIsRead:
    """Each wrong argument is refused as that argument, and before the input is opened.

    The input named in these tests does not exist. A refusal that names the argument therefore
    came before any reading; one that came after would be "no such file".
    """

    @pytest.fixture
    def missing(self, tmp_path: Path) -> Path:
        return tmp_path / "not_there.pdb"

    @pytest.mark.parametrize(
        ("frames", "says"),
        [
            (2, "got the single number 2"),
            ([1.9], "got 1.9 as a frame index, which is not a whole number"),
            ([True], "got the boolean True"),
            ({0, 1}, "A set has no order"),
        ],
    )
    def test_frames(self, missing: Path, frames: object, says: str) -> None:
        """``frames=2`` was ``TypeError: 'int' object is not iterable``; ``[1.9]`` became 1."""
        from dodo.exceptions import InvalidParameterError

        with pytest.raises(InvalidParameterError) as raised:
            rebuild_backbone(missing, frames=frames, progress=False)  # type: ignore[arg-type]
        assert str(raised.value).startswith("frames must be")
        assert says in str(raised.value)

    @pytest.mark.parametrize("bad", ["4", 0, -1.0, float("nan"), float("inf"), True, [4.0]])
    def test_break_distance(self, missing: Path, bad: object) -> None:
        """Text used to die inside numpy: ``ufunc 'isfinite' not supported for the input types``."""
        from dodo.exceptions import InvalidParameterError

        with pytest.raises(InvalidParameterError) as raised:
            rebuild_backbone(missing, break_distance=bad, progress=False)  # type: ignore[arg-type]
        message = str(raised.value)
        assert message.startswith(f"break_distance must be a positive number or None, got {bad!r}.")
        assert "longest distance, in Angstroms, between consecutive alpha carbons" in message
        # ... and the same refusal from the function that uses it.
        with pytest.raises(InvalidParameterError, match="break_distance must be a positive number"):
            prepare_ca_trace(_ca_chain(_helix(5)), break_distance=bad)  # type: ignore[arg-type]

    def test_break_distance_takes_any_real_number_type(self) -> None:
        structure = _ca_chain(_helix(8))
        for value in (5, 5.0, np.float32(5.0), np.int64(5)):
            assert len(prepare_ca_trace(structure, break_distance=value).segments) == 1

    @pytest.mark.parametrize("bad", [0, -2, 2.0, "2", True])
    def test_workers(self, missing: Path, bad: object) -> None:
        from dodo.exceptions import InvalidParameterError

        with pytest.raises(InvalidParameterError) as raised:
            rebuild_backbone(missing, workers=bad, progress=False)  # type: ignore[arg-type]
        message = str(raised.value)
        assert message.startswith(
            f"workers must be a whole number of at least 1, or None, got {bad!r}."
        )
        assert "how many processes build the frames" in message

    def test_workers_takes_a_numpy_integer(self) -> None:
        assert trace_module.choose_workers(np.int64(3), n_frames=10) == 3
        assert type(trace_module.choose_workers(np.int64(3), n_frames=10)) is int

    @pytest.mark.parametrize(
        ("structure", "kind"),
        [(None, "NoneType"), (b"model.pdb", "bytes"), (np.zeros((3, 3)), "ndarray"), (7, "int")],
    )
    def test_structure(self, structure: object, kind: str) -> None:
        """These were ``TypeError: expected str, bytes or os.PathLike object, not list``."""
        from dodo.exceptions import InvalidParameterError

        with pytest.raises(InvalidParameterError) as raised:
            rebuild_backbone(structure, progress=False)  # type: ignore[arg-type]
        assert str(raised.value) == (
            f"structure must be the path of a PDB or mmCIF file, or a Structure; got an object "
            f"of type {kind}."
        )

    def test_a_list_of_structures_is_told_how_several_models_are_given(self) -> None:
        from dodo.exceptions import InvalidParameterError

        models = _helix_models(8, 2)
        with pytest.raises(InvalidParameterError) as raised:
            rebuild_backbone(models, progress=False)  # type: ignore[arg-type]
        message = str(raised.value)
        assert "got an object of type list." in message
        assert "one multi-model file" in message and "trajectory=" in message

    def test_trajectory(self, tmp_path: Path) -> None:
        from dodo.exceptions import InvalidParameterError

        with pytest.raises(
            InvalidParameterError, match=r"^trajectory must be the path of an \.xtc"
        ):
            rebuild_backbone(
                tmp_path / "not_there.pdb",
                trajectory=np.zeros((2, 5, 3)),  # type: ignore[arg-type]
                progress=False,
            )

    def test_an_xtc_given_as_the_structure_is_named_as_what_it_is(self, tmp_path: Path) -> None:
        pytest.importorskip("xtclib")
        from dodo.exceptions import UnsupportedFormatError
        from dodo.io.xtc import write_xtc

        write_xtc(np.stack([model.xyz for model in _helix_models(8, 2)]), tmp_path / "run.xtc")
        with pytest.raises(UnsupportedFormatError, match=r"run\.xtc is an XTC trajectory: "):
            rebuild_backbone(tmp_path / "run.xtc", progress=False)


class TestATrajectoryThatDoesNotMatchTheStructure:
    """The message says which way it is off, because that is what says what to do about it."""

    @staticmethod
    def _refusal(n_atoms_in_trajectory: int) -> str:
        from dodo.exceptions import StructureFileError

        # 6 residues, N and CA each: 12 atoms, 6 alpha carbons.
        xyz, names, numbers = [], [], []
        for residue, ca in enumerate(_helix(6).tolist(), start=1):
            for name, shift in (("N", -1.2), ("CA", 0.0)):
                xyz.append([ca[0] + shift, ca[1], ca[2]])
                names.append(name)
                numbers.append(residue)
        structure = Structure.from_atom_records(
            xyz=np.array(xyz),
            atom_name=names,
            element=[name[0] for name in names],
            residue_name=["ALA"] * 12,
            residue_number=numbers,
            chain_id=["A"] * 12,
        )
        with pytest.raises(StructureFileError) as raised:
            prepare_ca_trace(structure, frames=np.zeros((2, n_atoms_in_trajectory, 3)))
        return str(raised.value)

    def test_both_counts_and_what_would_match_are_always_given(self) -> None:
        for n in (30, 9, 4):
            message = self._refusal(n)
            assert message.startswith(
                f"The trajectory has {n} atoms per frame, but the structure has 12 atoms and 6 "
                f"alpha carbons; it matches neither"
            )
            assert "every atom of the structure, or its alpha carbons alone" in message

    def test_more_atoms_than_the_structure(self) -> None:
        message = self._refusal(30)
        assert "more atoms than the structure" in message
        assert "reduce the trajectory to the structure's atoms" in message

    def test_fewer_atoms_than_there_are_residues(self) -> None:
        """It used to be advised to reduce a trajectory that was already the smaller of the two."""
        message = self._refusal(4)
        assert "fewer atoms than the structure has residues" in message
        assert "reduce" not in message

    def test_some_other_selection_in_between(self) -> None:
        message = self._refusal(9)
        assert "some other selection of atoms" in message
        assert "reduce" not in message


class TestWhereAReportMayBeWritten:
    """What the command line refuses, the library refuses: the same call from Python did it."""

    @pytest.fixture
    def report(self, tmp_path: Path) -> trace_module.CATraceReport:
        source = tmp_path / "input"
        source.mkdir()
        return rebuild_backbone(
            _helix_file(source / "in.pdb", 12, 5), workers=1, refine=False, progress=False
        )

    @staticmethod
    def _models(path: Path) -> int:
        return sum(line.startswith("MODEL") for line in path.read_text().splitlines())

    def test_a_topology_nobody_named_does_not_replace_a_file_that_is_there(
        self, report: trace_module.CATraceReport, tmp_path: Path
    ) -> None:
        """``write('run.pdb')`` then ``write('run.xtc')`` left a one-model topology as run.pdb."""
        pytest.importorskip("xtclib")
        from dodo.exceptions import InvalidParameterError

        report.write(tmp_path / "run.pdb")
        assert self._models(tmp_path / "run.pdb") == 5
        with pytest.raises(InvalidParameterError) as raised:
            report.write(tmp_path / "run.xtc")
        message = str(raised.value)
        assert message.startswith(f"The topology path {tmp_path / 'run.pdb'} already exists.")
        assert f"topology_path={str(tmp_path / 'run.pdb')!r}" in message
        assert f"--topology-out {tmp_path / 'run.pdb'}" in message
        assert self._models(tmp_path / "run.pdb") == 5
        assert not (tmp_path / "run.xtc").exists()

    def test_naming_the_topology_is_how_to_say_it_may_be_replaced(
        self, report: trace_module.CATraceReport, tmp_path: Path
    ) -> None:
        pytest.importorskip("xtclib")
        report.write(tmp_path / "run.pdb")
        written = report.write(tmp_path / "run.xtc", topology_path=tmp_path / "run.pdb")
        assert written == [tmp_path / "run.xtc", tmp_path / "run.pdb"]
        assert self._models(tmp_path / "run.pdb") == 0  # a single structure now: the topology

    def test_the_same_refusal_comes_before_the_build_when_the_output_is_named(
        self, tmp_path: Path
    ) -> None:
        pytest.importorskip("xtclib")
        from dodo.exceptions import InvalidParameterError

        (tmp_path / "run.pdb").write_text("an earlier run\n")
        with pytest.raises(InvalidParameterError, match="already exists"):
            rebuild_backbone(
                tmp_path / "not_there.pdb", output=tmp_path / "run.xtc", progress=False
            )
        assert (tmp_path / "run.pdb").read_text() == "an earlier run\n"

    @pytest.mark.parametrize("name", ["run.dcd", "run", "run.txt", "run.gz", "run.xyz.gz"])
    def test_an_extension_that_names_no_format_is_refused_and_nothing_is_written(
        self, report: trace_module.CATraceReport, tmp_path: Path, name: str
    ) -> None:
        """``write('run.dcd')`` wrote PDB records into a file named as a CHARMM trajectory."""
        from dodo.exceptions import InvalidParameterError

        with pytest.raises(InvalidParameterError) as raised:
            report.write(tmp_path / name)
        message = str(raised.value)
        assert message.startswith(f"Cannot write {str(tmp_path / name)!r}: the format is chosen")
        assert ".pdb or .ent for PDB, .cif or .mmcif for mmCIF" in message
        assert not (tmp_path / name).exists()
        # ... and before the build, when the output is named to rebuild_backbone.
        with pytest.raises(InvalidParameterError, match="the format is chosen from the extension"):
            rebuild_backbone(tmp_path / "not_there.pdb", output=tmp_path / name, progress=False)

    @pytest.mark.parametrize("name", ["top.xtc2", "top.txt", "top"])
    def test_a_topology_has_to_be_named_as_a_structure(
        self, report: trace_module.CATraceReport, tmp_path: Path, name: str
    ) -> None:
        pytest.importorskip("xtclib")
        from dodo.exceptions import InvalidParameterError

        with pytest.raises(InvalidParameterError, match="Cannot write the topology"):
            report.write(tmp_path / "run.xtc", topology_path=tmp_path / name)
        assert [entry.name for entry in tmp_path.iterdir()] == ["input"]

    @pytest.mark.parametrize(
        "name", ["out.pdb", "out.ent", "out.cif", "out.mmcif", "out.pdb.gz", "out.cif.gz"]
    )
    def test_every_format_there_is_gets_written(
        self, report: trace_module.CATraceReport, tmp_path: Path, name: str
    ) -> None:
        from dodo.io import read_ensemble

        assert report.write(tmp_path / name) == [tmp_path / name]
        assert read_ensemble(tmp_path / name).n_models == 5


# ---------------------------------------------------------------------------
# Item 10: how many processes, decided from what was measured
# ---------------------------------------------------------------------------


class TestWorkersAreChosenFromMeasurement:
    """A rate that is measured on the trace cannot go stale; a remembered one did.

    The decision used a constant, "the cheapest a frame has been measured to cost": 0.35 ms a
    residue. The backbone pass got faster, the constant stayed, and 100 frames of 60 residues
    -- half a second of work -- were handed to eighteen processes that took 0.8 s to start.
    """

    @staticmethod
    def _no_pool_allowed(monkeypatch: pytest.MonkeyPatch) -> None:
        import concurrent.futures

        def refuse(*_args: object, **_kwargs: object) -> object:
            raise AssertionError("a pool was started")

        monkeypatch.setattr(concurrent.futures, "ProcessPoolExecutor", refuse)

    def test_with_nothing_measured_the_answer_is_this_process_whatever_the_size(self) -> None:
        """No rate, no timing: there is no remembered figure to fall back on any more."""
        choose = trace_module.choose_workers
        assert choose(None, n_frames=8, n_residues=7781) == 1
        assert choose(None, n_frames=100_000, n_residues=100_000) == 1
        assert not hasattr(trace_module, "_OPTIMISTIC_SECONDS_PER_RESIDUE_FRAME")

    @needs_two_cpus
    def test_a_measured_rate_decides_for_the_whole_job(self) -> None:
        choose = trace_module.choose_workers
        cpus = os.cpu_count() or 1
        threshold = trace_module._PARALLEL_WORTH_SECONDS
        # 100 frames of 60 residues at the 80 microseconds measured for them: 0.48 s. Not a pool.
        assert threshold > 80e-6 * 60 * 100
        assert choose(None, n_frames=100, n_residues=60, seconds_per_residue=80e-6) == 1
        # Eight frames of a 7,781-residue assembly at 130 microseconds: 8 s. All eight, at once.
        assert threshold < 130e-6 * 7781 * 8
        assert choose(None, n_frames=8, n_residues=7781, seconds_per_residue=130e-6) == min(cpus, 8)
        # The same residues and frames, a different trace, the other answer: it is the
        # measurement that decides.
        assert choose(None, n_frames=8, n_residues=7781, seconds_per_residue=13e-6) == 1

    def test_the_reviewers_case_is_built_here_and_no_pool_is_started(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """100 frames of 60 residues with every default: it used to start eighteen processes."""
        self._no_pool_allowed(monkeypatch)
        base = _helix(60)
        rng = np.random.default_rng(5)
        frames = np.stack([base + rng.normal(0.0, 0.05, base.shape) for _ in range(100)])
        trace = prepare_ca_trace(_ca_chain(base), frames=frames)
        models, used, _ = trace_module._build_frames(trace, refine=True, workers=None)
        assert (len(models), used) == (100, 1)

    @needs_two_cpus
    def test_a_job_plainly_worth_a_pool_builds_no_frame_here_first(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Timing a whole frame first is an eighth of an eight-frame job done serially."""
        built_here: list[int] = []
        real = trace_module._build_frame_outcome

        def counted(*args: object, **kwargs: object) -> object:
            built_here.append(1)
            return real(*args, **kwargs)  # type: ignore[arg-type]

        monkeypatch.setattr(trace_module, "_build_frame_outcome", counted)
        monkeypatch.setattr(trace_module, "_seconds_per_residue", lambda _trace: 1.0)
        models, used, _ = trace_module._build_frames(_helix_trace(40, 3), refine=True, workers=None)
        assert (len(models), used) == (3, min(os.cpu_count() or 1, 3))
        assert built_here == []

    def test_what_is_built_is_the_same_however_it_was_decided(self) -> None:
        """The piece built to measure is thrown away: it leaves no mark on any model."""
        trace = _helix_trace(40, 4)
        decided, _, _ = trace_module._build_frames(trace, refine=True, workers=None)
        fixed, _, _ = trace_module._build_frames(trace, refine=True, workers=1)
        for a, b in zip(decided, fixed, strict=True):
            assert np.array_equal(a.xyz, b.xyz)


class TestThePieceBuiltToMeasure:
    """``_seconds_per_residue``: a piece of the first frame, and a small one."""

    @staticmethod
    def _residues_built(monkeypatch: pytest.MonkeyPatch) -> list[int]:
        sizes: list[int] = []
        real = trace_module.add_backbone_to_rebuilt

        def measured(structure: Structure, **kwargs: object) -> object:
            sizes.append(structure.n_residues)
            return real(structure, **kwargs)  # type: ignore[arg-type]

        monkeypatch.setattr(trace_module, "add_backbone_to_rebuilt", measured)
        return sizes

    def test_it_is_a_time_per_residue(self) -> None:
        rate = trace_module._seconds_per_residue(_helix_trace(60, 40))
        assert rate is not None
        assert 0.0 < rate < 0.01  # seconds: more than nothing, far less than 10 ms a residue

    @pytest.mark.parametrize(
        ("n_residues", "n_frames", "expected"),
        [
            (60, 100, 60),  # the whole of a short chain
            (700, 40, 256),  # never more than the probe's own limit
            (140, 20, 87),  # never more than a thirty-second of the job: 2,800 // 32
            (40, 4, 5),  # ... however small that makes it
        ],
    )
    def test_how_many_residues_it_builds(
        self, monkeypatch: pytest.MonkeyPatch, n_residues: int, n_frames: int, expected: int
    ) -> None:
        sizes = self._residues_built(monkeypatch)
        base = _helix(n_residues)
        trace = prepare_ca_trace(_ca_chain(base), frames=np.stack([base] * n_frames))
        assert trace_module._seconds_per_residue(trace) is not None
        assert sizes == [expected]
        assert expected <= (n_residues * n_frames) // trace_module._PROBE_SHARE

    def test_a_job_too_small_to_measure_is_not_measured(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        sizes = self._residues_built(monkeypatch)
        base = _helix(20)
        trace = prepare_ca_trace(_ca_chain(base), frames=np.stack([base] * 3))  # 60 // 32 == 1
        assert trace_module._seconds_per_residue(trace) is None
        assert sizes == []

    def test_a_piece_that_cannot_be_built_is_left_to_the_first_frame_to_report(self) -> None:
        trace = _helix_trace(60, 40)
        assert trace.ca_frames is not None
        trace.ca_frames[0, 11] = trace.ca_frames[0, 10]
        assert trace_module._seconds_per_residue(trace) is None
        with pytest.raises(
            GeometryError, match=r"^Frame 0: Two consecutive alpha carbons coincide"
        ):
            trace_module._build_frames(trace, refine=True, workers=None)


# ---------------------------------------------------------------------------
# Item 11: formats end to end
# ---------------------------------------------------------------------------


class TestCompressedFilesThroughTheWholeCommand:
    """Gzip in, gzip out: read by content, written as real gzip, and the same models either way."""

    @pytest.mark.parametrize("suffix", [".pdb", ".cif"])
    def test_a_compressed_ensemble_is_built_like_the_plain_one(
        self, tmp_path: Path, suffix: str
    ) -> None:
        import gzip

        from dodo.io import read_ensemble, write_structure

        models = _helix_models(20, 3)
        plain = tmp_path / f"in{suffix}"
        packed = tmp_path / f"in{suffix}.gz"
        write_structure(models, plain)
        write_structure(models, packed)
        assert packed.read_bytes()[:2] == b"\x1f\x8b"  # the premise: really compressed
        assert gzip.decompress(packed.read_bytes()) == plain.read_bytes()

        from_plain = rebuild_backbone(plain, workers=1, refine=False, progress=False)
        from_packed = rebuild_backbone(packed, workers=1, refine=False, progress=False)
        assert from_packed.n_frames == from_plain.n_frames == 3
        for a, b in zip(from_packed.models, from_plain.models, strict=True):
            assert np.array_equal(a.xyz, b.xyz)

        out = tmp_path / f"out{suffix}.gz"
        assert from_packed.write(out) == [out]
        assert out.read_bytes()[:2] == b"\x1f\x8b"
        back = read_ensemble(out)
        assert back.n_models == 3
        assert back.topology.n_atoms == 4 * 20
        # Three decimals in the file: the atoms that were built, to the format's precision.
        assert np.allclose(back.xyz[2], from_packed.models[2].xyz, atol=5.1e-4)


class TestATrajectoryWithAnMmcifTopology:
    """An XTC needs a topology, and nothing says it has to be PDB."""

    @pytest.fixture
    def report(self, tmp_path: Path) -> trace_module.CATraceReport:
        pytest.importorskip("xtclib")
        from dodo.io import write_structure
        from dodo.io.xtc import write_xtc

        models = _helix_models(20, 4)
        write_structure(models[0], tmp_path / "top.cif")
        write_xtc(np.stack([model.xyz for model in models]), tmp_path / "in.xtc")
        return rebuild_backbone(
            tmp_path / "top.cif",
            trajectory=tmp_path / "in.xtc",
            workers=1,
            refine=False,
            progress=False,
        )

    def test_it_is_read_as_the_topology_of_the_input(
        self, report: trace_module.CATraceReport
    ) -> None:
        assert report.n_frames == 4
        assert report.trace.n_residues == 20
        assert report.source is not None and report.source.name == "top.cif"

    def test_it_is_written_beside_the_output_and_the_pair_reads_back(
        self, report: trace_module.CATraceReport, tmp_path: Path
    ) -> None:
        from dodo.io import read_structure
        from dodo.io.xtc import read_xtc

        written = report.write(tmp_path / "out.xtc", topology_path=tmp_path / "out_top.cif")
        assert written == [tmp_path / "out.xtc", tmp_path / "out_top.cif"]
        assert (tmp_path / "out_top.cif").read_text().startswith("data_")
        topology = read_structure(tmp_path / "out_top.cif")
        trajectory = read_xtc(tmp_path / "out.xtc")
        assert (trajectory.n_frames, trajectory.n_atoms) == (4, topology.n_atoms) == (4, 80)
        assert topology.atom_name[:4].tolist() == ["N", "CA", "C", "O"]
        # One _struct_conn row per bond built: three in each residue and one between each pair.
        bonds = [
            line
            for line in (tmp_path / "out_top.cif").read_text().splitlines()
            if line.startswith("covale")
        ]
        assert len(bonds) == 4 * 20 - 1

    def test_the_pair_written_is_an_input_this_command_reads(
        self, report: trace_module.CATraceReport, tmp_path: Path
    ) -> None:
        """All-atom topology, all-atom trajectory: the alpha carbons are found in both."""
        report.write(tmp_path / "out.xtc", topology_path=tmp_path / "out_top.cif")
        again = rebuild_backbone(
            tmp_path / "out_top.cif",
            trajectory=tmp_path / "out.xtc",
            workers=1,
            refine=False,
            progress=False,
        )
        assert again.n_frames == 4
        assert again.trace.n_residues == 20
        for first, second in zip(report.models, again.models, strict=True):
            # XTC keeps 0.001 nm: the alpha carbons come back within half a step, 0.005 A.
            assert np.max(np.abs(first.ca_xyz - second.ca_xyz)) <= 0.005 + 1e-5
