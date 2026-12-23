"""The command line, exercised through ``dodo.cli.main``: every subcommand, every flag.

Why this file exists
--------------------
``cli.py`` carried a comment saying "``test_cli`` asserts these stay in step with
``_UNIT_MODES``". There was no ``test_cli``. A line trace of the two test files that did call
``main`` showed what that cost: ``validate`` and ``fetch`` were never run at all, fifteen flags
were never passed, and nearly every call passed ``-q``, so almost nothing of what the command
prints to a person was ever executed. The defects that survived were the ones a single run would
have shown -- ``--units chains`` documented and rejected, ``--seed -5`` ending in a numpy
traceback, ``rebuild x.pdb -o x.pdb`` replacing its own input, ``-o out.xtc`` filled with PDB text.

How it is organised
-------------------
One class per behaviour, not per subcommand, because most of what goes wrong is shared: exit
statuses, output paths, the two output streams. Everything runs in-process with output in
``tmp_path``. Four tests start a subprocess instead, and only because what they check does not
exist in-process: the *interleaving* of stdout and stderr on one pipe, and what happens when the
reader of that pipe goes away.

Nothing here touches the network. ``fetch`` runs against a canned transport installed at
``dodo.io.fetch._urlopen``, the seam ``test_io_fetch.py`` uses.

Fixtures are the smallest that can show the behaviour: a 60-residue backbone-only IDR
(``idr_frame_backbone.pdb``, which rebuilds in a fraction of a second), the same chain reduced
to its alpha carbons for ``add-backbone``, and synthetic alpha-carbon chains written on the
spot. ``dnmt3a.pdb`` is used only where a flag is about folded domains and so needs one, and
``dnmt3a_dimer.pdb`` only for the two interface thresholds.
"""

from __future__ import annotations

import email.message
import gzip
import importlib
import io
import json
import os
import re
import subprocess
import sys
import textwrap
import warnings
from collections.abc import Callable, Iterator, Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from dodo import cli
from dodo.cli import main
from dodo.io import read_structure, write_structure

REPO_ROOT = Path(__file__).resolve().parents[2]
FIXTURES = REPO_ROOT / "tests" / "data" / "structures"
IDR = FIXTURES / "idr_frame_backbone.pdb"
DNMT3A = FIXTURES / "dnmt3a.pdb"
DIMER = FIXTURES / "dnmt3a_dimer.pdb"

#: Long enough to be built in every mode, short enough to build in a few milliseconds.
SEQUENCE = "GRNQNGGGYQNYNNQGYQGHGG"

#: Sentence both ``add-backbone`` and ``rebuild`` must use when the output is an input.
WILL_NOT_OVERWRITE = "DODO will not overwrite the file it was given; choose another path."


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def run(*args: object) -> int:
    """Call the command line in-process with every argument stringified."""
    return main([str(arg) for arg in args])


def usage_error(*args: object) -> int:
    """Run a command line that argparse must reject, and return the status it exits with."""
    with pytest.raises(SystemExit) as raised:
        run(*args)
    assert isinstance(raised.value.code, int)
    return raised.value.code


def ca_chain(
    path: Path,
    n: int = 12,
    *,
    chain_id: str = "A",
    first_residue: int = 1,
    origin: tuple[float, float, float] = (0.0, 0.0, 0.0),
    stretch_at: int | None = None,
    conect: Sequence[tuple[int, int]] = (),
) -> Path:
    """Write a straight alpha-carbon-only chain, optionally with one over-long virtual bond."""
    lines = _ca_records(n, chain_id, first_residue, origin, stretch_at, first_serial=1)
    lines.append("TER")
    lines += [f"CONECT{a:>5}{b:>5}" for a, b in conect]
    path.write_text("\n".join(lines) + "\nEND\n")
    return path


def _ca_records(
    n: int,
    chain_id: str,
    first_residue: int,
    origin: tuple[float, float, float],
    stretch_at: int | None,
    *,
    first_serial: int,
) -> list[str]:
    x, y, z = origin
    lines = []
    for i in range(n):
        if stretch_at is not None and i == stretch_at:
            x += 6.0
        lines.append(
            f"ATOM  {first_serial + i:>5}  CA  ALA {chain_id}{first_residue + i:>4}    "
            f"{x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00 50.00           C"
        )
        x += 3.81
    return lines


def two_chains(path: Path, *, second_id: str = "B", second_first_residue: int = 1) -> Path:
    """Write two straight alpha-carbon chains 40 A apart, separated by TER."""
    first = _ca_records(8, "A", 1, (0.0, 0.0, 0.0), None, first_serial=1)
    second = _ca_records(
        8, second_id, second_first_residue, (0.0, 40.0, 0.0), None, first_serial=10
    )
    path.write_text("\n".join([*first, "TER", *second, "TER"]) + "\nEND\n")
    return path


def regular_xyz(n: int) -> np.ndarray:
    """Return ``n`` alpha-carbon positions on a helix, each exactly 3.81 A from the next.

    The input ``add-backbone`` cannot fault: every virtual bond is the ideal length, the angle
    between them is 115 degrees and the pseudo-dihedral is constant and nowhere near planar.
    What a test asserts on this chain does not move when the placement tables do.
    """
    turn, rise = np.deg2rad(120.0), 3.0
    radius = np.sqrt(3.81**2 - rise**2) / (2.0 * np.sin(turn / 2.0))
    i = np.arange(n)
    return np.column_stack([radius * np.cos(i * turn), radius * np.sin(i * turn), i * rise])


def regular_chain(
    path: Path,
    n: int = 12,
    *,
    chain_id: str = "A",
    gap_before: int | None = None,
    stretch: float = 6.0,
    renumber_from: tuple[int, int] | None = None,
) -> Path:
    """Write :func:`regular_xyz` as an alpha-carbon-only PDB.

    ``gap_before`` moves that residue and everything after it ``stretch`` Angstroms along the
    axis, lengthening the one virtual bond into it: to 9.3 A for the default 6, to 4.2 A for
    0.482. ``renumber_from=(index, number)`` restarts the residue numbering at ``number`` from
    that index on, leaving the coordinates regular.
    """
    xyz = regular_xyz(n)
    if gap_before is not None:
        xyz[gap_before:, 2] += stretch
    numbers = list(range(1, n + 1))
    if renumber_from is not None:
        index, number = renumber_from
        numbers[index:] = range(number, number + n - index)
    lines = [
        f"ATOM  {i + 1:>5}  CA  ALA {chain_id}{numbers[i]:>4}    "
        f"{x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00 50.00           C"
        for i, (x, y, z) in enumerate(xyz)
    ]
    path.write_text("\n".join([*lines, "TER"]) + "\nEND\n")
    return path


def models_written(path: Path) -> list[list[str]]:
    """Return the ATOM records of a PDB file, model by model, in file order.

    A file with no MODEL records is one model. Read by fixed columns, independently of DODO's
    own reader.
    """
    models: list[list[str]] = [[]]
    for line in path.read_text().splitlines():
        if line.startswith("MODEL") and models[-1]:
            models.append([])
        elif line.startswith("ATOM"):
            models[-1].append(line)
    return models


def frames_written(path: Path, *, origin_x: float) -> list[int]:
    """Say WHICH source frame each written model is, for frames that differ by 1 A in x each.

    Counting MODEL records shows how many frames were written and nothing about which ones:
    ``--frames 0,2`` writing frames 0 and 1 passes a count. Frame ``k`` of the fixtures below is
    frame 0 moved ``k`` Angstroms along x, so the first alpha carbon's x says which it is.
    """
    frames = []
    for records in models_written(path):
        first_ca = next(r for r in records if r[12:16].strip() == "CA")
        offset = float(first_ca[30:38]) - origin_x
        assert abs(offset - round(offset)) < 0.02, f"{path.name}: unexpected x offset {offset}"
        frames.append(round(offset))
    return frames


def atom_records(path: Path) -> list[str]:
    """Return the ATOM records of the first model of a PDB file."""
    records = []
    for line in path.read_text().splitlines():
        if line.startswith("ENDMDL"):
            break
        if line.startswith("ATOM"):
            records.append(line)
    return records


def atom_names_by_residue(path: Path) -> dict[int, set[str]]:
    names: dict[int, set[str]] = {}
    for record in atom_records(path):
        names.setdefault(int(record[22:26]), set()).add(record[12:16].strip())
    return names


def ca_position(path: Path, residue: int) -> np.ndarray:
    for record in atom_records(path):
        if int(record[22:26]) == residue and record[12:16].strip() == "CA":
            return np.array([float(record[30:38]), float(record[38:46]), float(record[46:54])])
    raise AssertionError(f"{path.name} has no CA for residue {residue}")


def never_called(monkeypatch: pytest.MonkeyPatch, target: str) -> list[str]:
    """Replace ``target`` with a recorder, so a test can assert a build never started.

    A list rather than a raising stub: the command line now turns an unexpected exception into
    exit status 1, the same status a correct refusal gives, so "it raised" would prove nothing.
    """
    calls: list[str] = []

    def recorder(*args: object, **kwargs: object) -> object:
        calls.append(target)
        raise RuntimeError(f"{target} ran, but the command should have been refused first")

    monkeypatch.setattr(target, recorder)
    return calls


def counted(monkeypatch: pytest.MonkeyPatch, target: str) -> list[str]:
    """Wrap ``target`` so that every call is recorded and then made: a spy that changes nothing.

    :func:`never_called` shows that a refusal came first. This also shows the spy is on the
    path at all, because the run that is allowed counts one call through the same wrapper.
    """
    module_name, _, name = target.rpartition(".")
    module = importlib.import_module(module_name)
    real = getattr(module, name)
    calls: list[str] = []

    def spy(*args: Any, **kwargs: Any) -> Any:
        calls.append(target)
        return real(*args, **kwargs)

    monkeypatch.setattr(module, name, spy)
    return calls


@pytest.fixture(scope="module")
def trace(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Write the IDR fixture reduced to its sixty alpha carbons: what ``add-backbone`` is for.

    A real, regular trace -- virtual bonds of 3.75 to 3.88 A -- so every residue gets a backbone
    and the command exits 0. That matters here: these tests are about the command line, and must
    not turn on how ``add-backbone`` scores an irregular trace.
    """
    path = tmp_path_factory.mktemp("trace") / "idr_ca.pdb"
    write_structure(read_structure(IDR), path, ca_only=True)
    assert set().union(*atom_names_by_residue(path).values()) == {"CA"}
    return path


@pytest.fixture(scope="module")
def trajectory(trace: Path, tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Write twenty frames over ``trace``: the same chain, shifted 1 A along x per frame."""
    pytest.importorskip("xtclib")
    from dodo.io.xtc import write_xtc

    alpha_carbons = read_structure(trace).xyz
    frames = np.stack([alpha_carbons + np.array([float(i), 0.0, 0.0]) for i in range(20)])
    path = tmp_path_factory.mktemp("trajectory") / "idr_ca_20frames.xtc"
    write_xtc(frames, path)
    return path


# ---------------------------------------------------------------------------
# The strings cli.py duplicates must match the library they are duplicated from
# ---------------------------------------------------------------------------


class TestDuplicatedConstantsMatchTheLibrary:
    """``--help`` must not import the pipeline, so cli.py repeats a few names and numbers.

    Each repeat is a second source of truth, and each is pinned here. ``--units chains`` is
    what an unpinned one looks like: documented, implemented, and refused by argparse.
    """

    def test_unit_choices_are_auto_plus_every_mode_the_pipeline_has(self) -> None:
        from dodo.construct.pipeline import _UNIT_MODES

        assert set(cli._UNIT_CHOICES) == {"auto", *_UNIT_MODES}
        assert len(cli._UNIT_CHOICES) == len(set(cli._UNIT_CHOICES))

    def test_mode_choices_are_the_modes_table(self) -> None:
        """Names, order and multipliers: the help prints the numbers, so they are pinned too."""
        from dodo.constants import MODES

        assert tuple(MODES) == cli._MODE_CHOICES
        assert list(cli._MODES.items()) == list(MODES.items())

    def test_strategy_choices_are_every_strategy_except_preset(self) -> None:
        """``preset`` needs region objects, which have no command-line spelling."""
        from dodo.regions import Strategy

        assert set(cli._STRATEGY_CHOICES) == {s.value for s in Strategy} - {"preset"}

    def test_interface_defaults_are_the_real_constants(self) -> None:
        from dodo.constants import INTERFACE_CONTACT_RADIUS, INTERFACE_MIN_RESIDUE_PAIRS

        assert cli._INTERFACE_CONTACT_RADIUS == INTERFACE_CONTACT_RADIUS
        assert cli._INTERFACE_MIN_RESIDUE_PAIRS == INTERFACE_MIN_RESIDUE_PAIRS

    def test_the_accepted_output_suffixes(self) -> None:
        assert set(cli._STRUCTURE_SUFFIXES) == {".pdb", ".ent", ".cif", ".mmcif"}
        assert set(cli._CIF_SUFFIXES) < set(cli._STRUCTURE_SUFFIXES)

    @pytest.mark.parametrize("suffix", [".pdb", ".ent", ".cif", ".mmcif"])
    def test_every_accepted_suffix_is_written_in_the_format_the_cli_thinks_it_is(
        self, suffix: str, tmp_path: Path
    ) -> None:
        """The writer, not the command line, decides the format; the two must agree."""
        out = tmp_path / f"structure{suffix}"
        write_structure(read_structure(ca_chain(tmp_path / "source.pdb")), out)
        is_mmcif = out.read_text().lstrip().startswith("data_")
        assert is_mmcif is (suffix in cli._CIF_SUFFIXES)

    @pytest.mark.parametrize("units", cli._UNIT_CHOICES)
    def test_every_unit_choice_is_accepted_by_the_units_command(
        self, units: str, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("units", IDR, "--units", units, "-q") == 0
        assert "rigid unit(s)" in capsys.readouterr().out

    def test_units_chains_holds_each_chain_as_one_unit(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """``chains`` was documented, implemented by the pipeline, and refused by argparse."""
        assert run("units", DNMT3A, "--units", "chains", "-q") == 0
        lines = capsys.readouterr().out.splitlines()
        assert lines[0] == "1 rigid unit(s) over 2 folded domain(s); 1 hold more than one"
        assert "whole chain held rigid" in lines[1]


# ---------------------------------------------------------------------------
# Exit status
# ---------------------------------------------------------------------------


class TestExitStatus:
    """0 success, 1 error, 2 completed-but-not-clean, 64 the command line was wrong."""

    def test_the_documented_values(self) -> None:
        assert (cli.EXIT_OK, cli.EXIT_ERROR, cli.EXIT_FINDINGS, cli.EXIT_USAGE) == (0, 1, 2, 64)

    @pytest.mark.parametrize(
        "arguments",
        [
            ("frobnicate",),
            ("regions",),
            ("regions", "x.pdb", "--no-such-flag"),
            ("rebuild", "x.pdb"),
            ("rebuild", "x.pdb", "-o", "y.pdb", "-m", "very_squished"),
            ("rebuild", "x.pdb", "-o", "y.pdb", "-s", "preset"),
            ("sequence", SEQUENCE, "-o", "y.pdb", "-s", "contact"),
            (
                "add-backbone",
                "x.pdb",
                "-o",
                "y.pdb",
                "--break-distance",
                "4",
                "--no-break-on-distance",
            ),
        ],
        ids=[
            "unknown subcommand",
            "missing positional",
            "unknown flag",
            "missing -o",
            "invalid mode",
            "preset strategy",
            "flag of another subcommand",
            "mutually exclusive flags",
        ],
    )
    def test_a_command_line_argparse_rejects_exits_64_not_2(
        self, arguments: tuple[str, ...], capsys: pytest.CaptureFixture[str]
    ) -> None:
        """2 used to mean this as well as "findings", so a script could not tell them apart."""
        assert usage_error(*arguments) == 64
        captured = capsys.readouterr()
        assert "error:" in captured.err
        assert "usage: dodo" in captured.err
        assert captured.out == ""

    @pytest.mark.parametrize("arguments", [("--help",), ("rebuild", "--help"), ("validate", "-h")])
    def test_help_exits_0(self, arguments: tuple[str, ...]) -> None:
        assert usage_error(*arguments) == 0

    def test_no_arguments_prints_help_and_returns_0(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run() == 0
        out = capsys.readouterr().out
        for command in ("rebuild", "fetch", "sequence", "regions", "units", "validate"):
            assert command in out
        assert "add-backbone" in out

    def test_version_prints_the_package_version(self, capsys: pytest.CaptureFixture[str]) -> None:
        import dodo

        assert run("--version") == 0
        assert capsys.readouterr().out.strip() == dodo.__version__

    def test_an_unreadable_input_is_1(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("validate", tmp_path / "absent.pdb") == 1
        assert capsys.readouterr().err.startswith("dodo: ")

    def test_validate_findings_are_2(self, tmp_path: Path) -> None:
        assert run("validate", ca_chain(tmp_path / "stretched.pdb", stretch_at=6)) == 2

    def test_a_clean_validation_is_0(self, tmp_path: Path) -> None:
        assert run("validate", ca_chain(tmp_path / "clean.pdb")) == 0

    def test_a_rebuild_that_is_not_ok_is_2_and_still_writes_its_output(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """A partial result is written -- it is most of a structure -- but must not look clean."""
        from dodo.construct.pipeline import RebuildReport

        monkeypatch.setattr(RebuildReport, "ok", property(lambda self: False))
        out = tmp_path / "partial.pdb"
        assert run("sequence", SEQUENCE, "-o", out, "--seed", 0, "-q") == 2
        assert len(atom_names_by_residue(out)) == len(SEQUENCE)

    def test_nothing_built_is_1_and_writes_nothing(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        from dodo.construct.pipeline import RebuildReport

        monkeypatch.setattr(
            "dodo.construct.pipeline.build_from_sequence", lambda *a, **k: RebuildReport()
        )
        out = tmp_path / "nothing.pdb"
        assert run("sequence", SEQUENCE, "-o", out) == 1
        assert "dodo: nothing could be built" in capsys.readouterr().err
        assert not out.exists()


# ---------------------------------------------------------------------------
# Numeric arguments
# ---------------------------------------------------------------------------


class TestNumericArgumentsAreValidatedByTheParser:
    """A value out of range is refused by name, at the command line, with no traceback."""

    @pytest.mark.parametrize(
        ("arguments", "flag", "reason"),
        [
            (("rebuild", "x.pdb", "-o", "y.pdb", "--seed", "-5"), "--seed", "at least 0"),
            (("rebuild", "x.pdb", "-o", "y.pdb", "--seed", "1.5"), "--seed", "whole number"),
            (("sequence", SEQUENCE, "-o", "y.pdb", "--seed", "abc"), "--seed", "whole number"),
            (("fetch", "P04637", "-o", "y.pdb", "--seed", "-1"), "--seed", "at least 0"),
            (("rebuild", "x.pdb", "-o", "y.pdb", "-n", "0"), "-n/--models", "at least 1"),
            (("sequence", SEQUENCE, "-o", "y.pdb", "--models", "-3"), "-n/--models", "at least 1"),
            (("units", "x.pdb", "--contact-radius", "-1"), "--contact-radius", "greater than 0"),
            (("units", "x.pdb", "--contact-radius", "0"), "--contact-radius", "greater than 0"),
            (("units", "x.pdb", "--contact-radius", "nan"), "--contact-radius", "finite"),
            (("units", "x.pdb", "--contact-radius", "inf"), "--contact-radius", "finite"),
            (("units", "x.pdb", "--contact-radius", "wide"), "--contact-radius", "a number"),
            (("units", "x.pdb", "--min-residue-pairs", "0"), "--min-residue-pairs", "at least 1"),
            (
                ("rebuild", "x.pdb", "-o", "y.pdb", "--contact-radius", "-2"),
                "--contact-radius",
                "greater than 0",
            ),
            (
                ("rebuild", "x.pdb", "-o", "y.pdb", "--min-residue-pairs", "-1"),
                "--min-residue-pairs",
                "at least 1",
            ),
            (("validate", "x.pdb", "--max-findings", "-1"), "--max-findings", "at least 0"),
            (("validate", "x.pdb", "--max-findings", "many"), "--max-findings", "whole number"),
            (("add-backbone", "x.pdb", "-o", "y.pdb", "-j", "0"), "-j/--workers", "at least 1"),
            (
                ("add-backbone", "x.pdb", "-o", "y.pdb", "--workers", "-1"),
                "-j/--workers",
                "at least 1",
            ),
            (
                ("add-backbone", "x.pdb", "-o", "y.pdb", "-j", "1.5"),
                "-j/--workers",
                "whole number",
            ),
            (
                ("add-backbone", "x.pdb", "-o", "y.pdb", "--break-distance", "0"),
                "--break-distance",
                "greater than 0",
            ),
            (
                ("add-backbone", "x.pdb", "-o", "y.pdb", "--break-distance", "-4"),
                "--break-distance",
                "greater than 0",
            ),
            (
                ("add-backbone", "x.pdb", "-o", "y.pdb", "--break-distance", "nan"),
                "--break-distance",
                "finite",
            ),
            (
                ("add-backbone", "x.pdb", "-o", "y.xtc", "--xtc-precision", "0"),
                "--xtc-precision",
                "greater than 0",
            ),
            (
                ("add-backbone", "x.pdb", "-o", "y.xtc", "--xtc-precision", "-5"),
                "--xtc-precision",
                "greater than 0",
            ),
            (
                ("add-backbone", "x.pdb", "-o", "y.xtc", "--xtc-precision", "inf"),
                "--xtc-precision",
                "finite",
            ),
        ],
    )
    def test_a_bad_value_is_a_usage_error_naming_the_flag(
        self,
        arguments: tuple[str, ...],
        flag: str,
        reason: str,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        assert usage_error(*arguments) == 64
        err = capsys.readouterr().err
        assert f"argument {flag}: " in err
        assert reason in err
        assert "Traceback" not in err

    def test_the_smallest_permitted_values_are_accepted(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        out = tmp_path / "edge.pdb"
        assert run("sequence", SEQUENCE, "-o", out, "--seed", 0, "-n", 1, "-q") == 0
        assert run("validate", out, "--max-findings", 0) in (0, 2)
        assert run("units", IDR, "--min-residue-pairs", 1, "--contact-radius", 0.5, "-q") == 0
        capsys.readouterr()

    def test_max_findings_0_prints_the_counts_and_no_finding(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("validate", ca_chain(tmp_path / "s.pdb", stretch_at=6), "--max-findings", 0) == 2
        out = capsys.readouterr().out
        assert out.startswith("INVALID: 1 bond")
        assert "The virtual CA-CA bond" not in out
        assert "and 1 more violation(s)" in out


# ---------------------------------------------------------------------------
# Output paths are refused before anything is built
# ---------------------------------------------------------------------------


class TestOutputIsCheckedBeforeTheBuild:
    """A rebuild of a large assembly is minutes; a mistyped ``-o`` must not cost them."""

    @pytest.mark.parametrize(
        ("name", "expected"),
        [
            ("ensemble.xtc", "`dodo add-backbone` writes"),
            ("out.txt", "'.txt' is none of those"),
            ("out", "this name has no extension"),
            ("out.gz", "this name has no extension"),
            ("out.xtc.gz", "'.xtc' is none of those"),
        ],
    )
    def test_rebuild_refuses_a_name_that_is_not_a_structure_format(
        self,
        name: str,
        expected: str,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        """``-o ensemble.xtc`` used to exit 0 with PDB records in a file named as a trajectory."""
        built = never_called(monkeypatch, "dodo.construct.pipeline.rebuild")
        out = tmp_path / name
        assert run("rebuild", IDR, "-o", out) == 1
        err = capsys.readouterr().err
        assert err.startswith(f"dodo: Cannot write {str(out)!r}: `dodo rebuild` writes PDB")
        assert expected in err
        assert not built
        assert not out.exists()

    @pytest.mark.parametrize("name", ["o.pdb", "o.ent", "o.cif", "o.mmcif", "o.PDB", "o.Cif"])
    def test_every_structure_extension_is_written_in_its_own_format(
        self, name: str, tmp_path: Path
    ) -> None:
        out = tmp_path / name
        assert run("sequence", SEQUENCE, "-o", out, "--seed", 0, "-q") == 0
        first = out.read_text().lstrip().splitlines()[0]
        if name.lower().endswith(("cif",)):
            assert first.startswith("data_")
        else:
            assert first.startswith(("MODEL", "ATOM", "REMARK", "CRYST1"))
        assert read_structure(out).n_residues == len(SEQUENCE)

    def test_a_missing_directory_is_refused_before_the_build(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        built = never_called(monkeypatch, "dodo.construct.pipeline.rebuild")
        out = tmp_path / "no" / "such" / "dir" / "out.pdb"
        assert run("rebuild", IDR, "-o", out) == 1
        assert "does not exist" in capsys.readouterr().err
        assert not built

    def test_a_directory_as_the_output_is_refused_before_the_build(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        built = never_called(monkeypatch, "dodo.construct.pipeline.rebuild")
        out = tmp_path / "a_directory.pdb"
        out.mkdir()
        assert run("rebuild", IDR, "-o", out) == 1
        assert "it is an existing directory, not a file" in capsys.readouterr().err
        assert not built

    @pytest.mark.skipif(sys.platform == "win32", reason="POSIX permission bits")
    def test_an_unwritable_directory_is_refused_before_the_build(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        if os.geteuid() == 0:
            pytest.skip("root can write anywhere, so there is nothing to refuse")
        built = never_called(monkeypatch, "dodo.construct.pipeline.rebuild")
        locked = tmp_path / "locked"
        locked.mkdir()
        locked.chmod(0o555)
        try:
            assert run("rebuild", IDR, "-o", locked / "out.pdb") == 1
        finally:
            locked.chmod(0o755)
        assert "is not writable" in capsys.readouterr().err
        assert not built

    @pytest.mark.skipif(sys.platform == "win32", reason="POSIX permission bits")
    def test_an_unwritable_existing_file_is_refused_before_the_build(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        if os.geteuid() == 0:
            pytest.skip("root can write anywhere, so there is nothing to refuse")
        built = never_called(monkeypatch, "dodo.construct.pipeline.rebuild")
        out = tmp_path / "readonly.pdb"
        out.write_text("keep me\n")
        out.chmod(0o444)
        try:
            assert run("rebuild", IDR, "-o", out) == 1
        finally:
            out.chmod(0o644)
        assert "the file exists and is not writable" in capsys.readouterr().err
        assert out.read_text() == "keep me\n"
        assert not built

    def test_sequence_checks_its_output_before_building(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        built = never_called(monkeypatch, "dodo.construct.pipeline.build_from_sequence")
        assert run("sequence", SEQUENCE, "-o", tmp_path / "missing" / "o.pdb") == 1
        assert run("sequence", SEQUENCE, "-o", tmp_path / "o.xtc") == 1
        err = capsys.readouterr().err
        assert "does not exist" in err
        assert "`dodo sequence` writes PDB" in err
        assert not built

    def test_an_existing_output_is_overwritten_when_it_is_named(self, tmp_path: Path) -> None:
        """Naming a path is consent to replace it; only inputs and unnamed files are protected."""
        out = tmp_path / "again.pdb"
        out.write_text("an earlier result\n")
        assert run("sequence", SEQUENCE, "-o", out, "--seed", 0, "-q") == 0
        assert "an earlier result" not in out.read_text()


class TestRebuildRefusesToOverwriteItsInputs:
    """``dodo rebuild x.pdb -o x.pdb`` replaced the input and said nothing."""

    def test_the_input_structure_is_refused_and_left_untouched(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        built = never_called(monkeypatch, "dodo.construct.pipeline.rebuild")
        local = tmp_path / "model.pdb"
        local.write_bytes(IDR.read_bytes())
        assert run("rebuild", local, "-o", local) == 1
        err = capsys.readouterr().err
        assert err.strip() == f"dodo: The output path {local} is the input structure. " + (
            WILL_NOT_OVERWRITE
        )
        assert local.read_bytes() == IDR.read_bytes()
        assert not built

    def test_another_spelling_of_the_input_path_is_still_the_input(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        built = never_called(monkeypatch, "dodo.construct.pipeline.rebuild")
        local = tmp_path / "model.pdb"
        local.write_bytes(IDR.read_bytes())
        (tmp_path / "sub").mkdir()
        respelled = tmp_path / "sub" / ".." / "model.pdb"
        assert run("rebuild", local, "-o", respelled) == 1
        assert WILL_NOT_OVERWRITE in capsys.readouterr().err
        assert local.read_bytes() == IDR.read_bytes()
        assert not built

    def test_the_fasta_is_an_input_too(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        built = never_called(monkeypatch, "dodo.construct.pipeline.rebuild")
        reference = tmp_path / "reference.pdb"  # a FASTA under a writable-format name
        reference.write_text(">A\nMKKEGS\n")
        assert run("rebuild", IDR, "--fasta", reference, "-o", reference) == 1
        assert "is the input FASTA. " + WILL_NOT_OVERWRITE in capsys.readouterr().err
        assert reference.read_text() == ">A\nMKKEGS\n"
        assert not built

    def test_the_refusal_is_the_sentence_add_backbone_uses(
        self, trace: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """Two commands refusing the same thing in different words is its own small bug."""
        local = tmp_path / "trace.pdb"
        local.write_bytes(trace.read_bytes())
        assert run("add-backbone", local, "-o", local, "-q") == 1
        from_add_backbone = capsys.readouterr().err
        assert run("rebuild", local, "-o", local, "-q") == 1
        assert capsys.readouterr().err == from_add_backbone
        assert local.read_bytes() == trace.read_bytes()


# ---------------------------------------------------------------------------
# rebuild: every flag
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def rebuilt_dnmt3a(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """DNMT3A rebuilt with every default, once, for the tests that compare against it."""
    out = tmp_path_factory.mktemp("rebuilt") / "default.pdb"
    assert main(["rebuild", str(DNMT3A), "-o", str(out), "--seed", "3", "-q"]) == 0
    return out


def _regions_of(path: Path, capsys: pytest.CaptureFixture[str], *flags: str) -> str:
    capsys.readouterr()
    assert run("regions", path, "-q", *flags) == 0
    return capsys.readouterr().out.strip()


class TestRebuildOutputFlags:
    """The flags that decide what is written, on the smallest structure that can show each."""

    def test_backbone_is_on_by_default(self, tmp_path: Path) -> None:
        out = tmp_path / "bb.pdb"
        assert run("rebuild", IDR, "-o", out, "--seed", 0, "-q") == 0
        names = atom_names_by_residue(out)
        assert len(names) == 60
        assert all(atoms == {"N", "CA", "C", "O"} for atoms in names.values())

    def test_no_backbone_leaves_rebuilt_residues_as_alpha_carbons(self, tmp_path: Path) -> None:
        out = tmp_path / "ca.pdb"
        assert run("rebuild", IDR, "-o", out, "--seed", 0, "-q", "--no-backbone") == 0
        names = atom_names_by_residue(out)
        assert len(names) == 60
        assert all(atoms == {"CA"} for atoms in names.values())

    def test_backbone_spelled_out_is_the_default(self, tmp_path: Path) -> None:
        default, explicit = tmp_path / "d.pdb", tmp_path / "e.pdb"
        assert run("rebuild", IDR, "-o", default, "--seed", 0, "-q") == 0
        assert run("rebuild", IDR, "-o", explicit, "--seed", 0, "-q", "--backbone") == 0
        assert default.read_bytes() == explicit.read_bytes()

    def test_ca_only_strips_the_folded_domains_too(
        self, tmp_path: Path, rebuilt_dnmt3a: Path
    ) -> None:
        out = tmp_path / "ca_only.pdb"
        assert run("rebuild", DNMT3A, "-o", out, "--seed", 3, "-q", "--ca-only") == 0
        stripped = atom_names_by_residue(out)
        kept = atom_names_by_residue(rebuilt_dnmt3a)
        assert len(stripped) == len(kept) == 912
        assert all(atoms == {"CA"} for atoms in stripped.values())
        assert max(len(atoms) for atoms in kept.values()) > 4, "default output lost side chains"

    def test_annotate_regions_writes_region_type_into_the_b_factor_column(
        self, tmp_path: Path, rebuilt_dnmt3a: Path
    ) -> None:
        out = tmp_path / "annotated.pdb"
        assert run("rebuild", DNMT3A, "-o", out, "--seed", 3, "-q", "-b") == 0

        def b_factors(path: Path, residues: range) -> set[str]:
            return {r[60:66] for r in atom_records(path) if int(r[22:26]) in residues}

        # Residues 1-250 are disordered and 500-900 folded under every strategy DODO has.
        disordered, folded = b_factors(out, range(1, 251)), b_factors(out, range(500, 901))
        assert len(disordered) == 1, f"one region type, several B-factors: {disordered}"
        assert len(folded) == 1, f"one region type, several B-factors: {folded}"
        assert disordered != folded
        # Without the flag the column keeps what the input had there: pLDDT, many values.
        assert len(b_factors(rebuilt_dnmt3a, range(500, 901))) > 10

    def test_annotate_regions_long_spelling(self, tmp_path: Path) -> None:
        short, long = tmp_path / "s.pdb", tmp_path / "l.pdb"
        assert run("rebuild", IDR, "-o", short, "--seed", 0, "-q", "-b") == 0
        assert run("rebuild", IDR, "-o", long, "--seed", 0, "-q", "--annotate-regions") == 0
        assert short.read_bytes() == long.read_bytes()

    def test_conect_records_are_written_unless_no_conect(self, tmp_path: Path) -> None:
        with_conect, without = tmp_path / "c.pdb", tmp_path / "n.pdb"
        assert run("rebuild", IDR, "-o", with_conect, "--seed", 0, "-q") == 0
        assert run("rebuild", IDR, "-o", without, "--seed", 0, "-q", "--no-conect") == 0
        assert "CONECT" in with_conect.read_text()
        assert "CONECT" not in without.read_text()
        assert atom_records(with_conect) == atom_records(without)

    def test_models_writes_that_many_conformers(self, tmp_path: Path) -> None:
        out = tmp_path / "three.pdb"
        assert run("rebuild", IDR, "-o", out, "--seed", 0, "-q", "-n", 3) == 0
        lines = out.read_text().splitlines()
        assert sum(line.startswith("MODEL") for line in lines) == 3
        assert sum(line.startswith("ENDMDL") for line in lines) == 3

    def test_a_seed_makes_the_output_reproducible(self, tmp_path: Path) -> None:
        a, b, c = tmp_path / "a.pdb", tmp_path / "b.pdb", tmp_path / "c.pdb"
        assert run("rebuild", IDR, "-o", a, "--seed", 7, "-q") == 0
        assert run("rebuild", IDR, "-o", b, "--seed", 7, "-q") == 0
        assert run("rebuild", IDR, "-o", c, "--seed", 8, "-q") == 0
        assert a.read_bytes() == b.read_bytes()
        assert a.read_bytes() != c.read_bytes()

    def test_mode_changes_the_size_of_what_is_built(self, tmp_path: Path) -> None:
        """``-m`` is a multiplier on the predicted end-to-end distance, so the order is known."""

        def end_to_end(mode: str, flag: str) -> float:
            out = tmp_path / f"{mode}.pdb"
            assert run("sequence", SEQUENCE * 2, "-o", out, "--seed", 1, "-q", flag, mode) == 0
            return float(np.linalg.norm(ca_position(out, 1) - ca_position(out, 2 * len(SEQUENCE))))

        compact, predicted = end_to_end("compact", "-m"), end_to_end("predicted", "--mode")
        expanded = end_to_end("expanded", "-m")
        assert compact < predicted < expanded

    @pytest.mark.parametrize("flag", ["-e", "--engine"])
    def test_the_engine_flag_accepts_every_engine_listed(self, flag: str, tmp_path: Path) -> None:
        for engine in cli._ENGINE_CHOICES:
            out = tmp_path / f"{engine}.pdb"
            assert run("sequence", SEQUENCE, "-o", out, "--seed", 0, "-q", flag, engine) == 0
            assert len(atom_names_by_residue(out)) == len(SEQUENCE)

    def test_gzipped_output_can_be_read_back(self, tmp_path: Path) -> None:
        """What ``-o x.pdb.gz`` writes must be something ``dodo`` itself can open again."""
        out = tmp_path / "out.pdb.gz"
        assert run("rebuild", IDR, "-o", out, "--seed", 0, "-q") == 0
        assert run("regions", out, "-q") == 0
        assert read_structure(out).n_residues == 60


class TestRebuildRegionAndUnitFlags:
    """The flags that decide what is rebuilt and what may move. These need folded domains."""

    #: A residue deep inside DNMT3A's C-terminal folded domain, which ``predicted`` repositions.
    FOLDED_RESIDUE = 700
    #: A residue of the N-terminal IDR, which every strategy DODO has calls disordered.
    DISORDERED_RESIDUE = 100

    def _displacement(self, out: Path) -> float:
        moved = ca_position(out, self.FOLDED_RESIDUE) - ca_position(DNMT3A, self.FOLDED_RESIDUE)
        return float(np.linalg.norm(moved))

    def test_the_default_repositions_a_folded_domain_joined_by_a_linker(
        self, rebuilt_dnmt3a: Path
    ) -> None:
        """The baseline the next three tests are measured against: by default, it moves."""
        assert self._displacement(rebuilt_dnmt3a) > 1.0

    def test_units_experimental_neither_moves_nor_rebuilds_what_the_file_models(
        self, tmp_path: Path
    ) -> None:
        out = tmp_path / "experimental.pdb"
        assert run("rebuild", DNMT3A, "-o", out, "--seed", 3, "-q", "--units", "experimental") == 0
        assert self._displacement(out) < 0.002  # PDB precision
        assert atom_names_by_residue(out) == atom_names_by_residue(DNMT3A)

    def test_units_chains_holds_the_folded_domains_and_still_rebuilds_the_idrs(
        self, tmp_path: Path
    ) -> None:
        """Not the same thing as ``experimental``, whatever the guide says: measured, not read.

        Folded domains stay exactly where the file put them, as under ``experimental``; the
        disordered regions the file models are rebuilt all the same, as under ``predicted``.
        """
        out = tmp_path / "chains.pdb"
        assert run("rebuild", DNMT3A, "-o", out, "--seed", 3, "-q", "--units", "chains") == 0
        assert self._displacement(out) < 0.002
        names = atom_names_by_residue(out)
        assert names[self.DISORDERED_RESIDUE] == {"N", "CA", "C", "O"}
        assert len(atom_names_by_residue(DNMT3A)[self.DISORDERED_RESIDUE]) > 4

    @pytest.mark.parametrize("units", ["predicted", "none"])
    def test_units_predicted_and_none_still_reposition_within_a_chain(
        self, units: str, tmp_path: Path
    ) -> None:
        out = tmp_path / f"{units}.pdb"
        assert run("rebuild", DNMT3A, "-o", out, "--seed", 3, "-q", "--units", units) == 0
        assert self._displacement(out) > 1.0

    def test_lock_intra_chain_interfaces_holds_the_two_domains_together(
        self, tmp_path: Path
    ) -> None:
        out = tmp_path / "locked.pdb"
        flags = ("--units", "predicted", "--lock-intra-chain-interfaces")
        assert run("rebuild", DNMT3A, "-o", out, "--seed", 3, "-q", *flags) == 0
        assert self._displacement(out) < 0.002

    def test_strategy_decides_the_regions_that_are_rebuilt(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        by_contact = _regions_of(DNMT3A, capsys, "-s", "contact")
        by_density = _regions_of(DNMT3A, capsys, "--strategy", "density")
        assert by_contact != by_density, "fixture no longer distinguishes the two strategies"
        out = tmp_path / "contact.pdb"
        assert run("rebuild", DNMT3A, "-o", out, "--seed", 3, "-s", "contact") == 0
        summary = capsys.readouterr().err
        assert by_contact in summary
        assert by_density not in summary

    def test_interface_thresholds_reach_the_build(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """``dodo units`` previews a grouping; the same thresholds must be settable on the build."""
        from dodo.construct import pipeline

        seen: dict[str, Any] = {}
        real = pipeline.rebuild

        def spy(*args: Any, **kwargs: Any) -> Any:
            seen.update(kwargs)
            return real(*args, **kwargs)

        monkeypatch.setattr(pipeline, "rebuild", spy)
        flags = ("--contact-radius", "7.5", "--min-residue-pairs", "4")
        assert run("rebuild", IDR, "-o", tmp_path / "o.pdb", "--seed", 0, "-q", *flags) == 0
        assert seen["interface_contact_radius"] == 7.5
        assert seen["interface_min_residue_pairs"] == 4

    def test_interface_thresholds_default_to_the_library_defaults(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        from dodo.constants import INTERFACE_CONTACT_RADIUS, INTERFACE_MIN_RESIDUE_PAIRS
        from dodo.construct import pipeline

        seen: dict[str, Any] = {}
        real = pipeline.rebuild

        def spy(*args: Any, **kwargs: Any) -> Any:
            seen.update(kwargs)
            return real(*args, **kwargs)

        monkeypatch.setattr(pipeline, "rebuild", spy)
        assert run("rebuild", IDR, "-o", tmp_path / "o.pdb", "--seed", 0, "-q") == 0
        assert seen["interface_contact_radius"] == INTERFACE_CONTACT_RADIUS
        assert seen["interface_min_residue_pairs"] == INTERFACE_MIN_RESIDUE_PAIRS


class TestMissingResidueFlags:
    """``--fasta`` and ``--fill-missing``, on a 60-residue chain with a few residues taken out."""

    @pytest.fixture
    def missing_eight(self, tmp_path: Path) -> Path:
        """Write the IDR fixture without residues 1-8, SEQRES still declaring all sixty."""
        three_letter = [str(name) for name in read_structure(IDR).residue_name]
        seqres = [
            f"SEQRES {row + 1:>3} A {60:>4}  " + " ".join(three_letter[start : start + 13])
            for row, start in enumerate(range(0, 60, 13))
        ]
        atoms = [
            line
            for line in IDR.read_text().splitlines()
            if line.startswith("ATOM") and int(line[22:26]) > 8
        ]
        path = tmp_path / "missing_eight.pdb"
        path.write_text("\n".join([*seqres, *atoms]) + "\nEND\n")
        return path

    def test_fasta_inserts_the_residues_the_file_does_not_model(self, tmp_path: Path) -> None:
        reference = tmp_path / "reference.fasta"
        reference.write_text(">A\nMKKEGS" + read_structure(IDR).sequence + "\n")
        out = tmp_path / "filled.pdb"
        assert run("rebuild", IDR, "--fasta", reference, "-o", out, "--seed", 1, "-q") == 0
        back = read_structure(out)
        assert back.n_residues == 66
        assert back.sequence.startswith("MKKEGS")

    def test_seqres_is_ignored_without_fill_missing(
        self, missing_eight: Path, tmp_path: Path
    ) -> None:
        out = tmp_path / "as_modelled.pdb"
        assert run("rebuild", missing_eight, "-o", out, "--seed", 1, "-q") == 0
        assert read_structure(out).n_residues == 52

    def test_fill_missing_builds_what_seqres_declares(
        self, missing_eight: Path, tmp_path: Path
    ) -> None:
        out = tmp_path / "filled.pdb"
        assert run("rebuild", missing_eight, "--fill-missing", "-o", out, "--seed", 1, "-q") == 0
        back = read_structure(out)
        assert back.n_residues == 60
        assert back.sequence == read_structure(IDR).sequence

    def test_units_previews_the_same_insertion(
        self, missing_eight: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("units", missing_eight, "--fill-missing", "-q") == 0
        assert "8 inserted residue(s)" in capsys.readouterr().err
        assert run("units", missing_eight, "-q") == 0
        assert "inserted residue(s)" not in capsys.readouterr().err

    def test_a_missing_fasta_is_a_clean_error(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        arguments = ("rebuild", IDR, "--fasta", tmp_path / "absent.fasta", "-o", tmp_path / "o.pdb")
        assert run(*arguments) == 1
        assert capsys.readouterr().err.startswith("dodo: Could not read")


# ---------------------------------------------------------------------------
# What a person sees: the non-quiet paths
# ---------------------------------------------------------------------------


class TestWhatTheCommandPrints:
    """Every existing CLI test passed ``-q``, so none of this had ever been executed."""

    def test_rebuild_reports_on_stderr_and_prints_nothing_on_stdout(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        out = tmp_path / "o.pdb"
        assert run("rebuild", IDR, "-o", out, "--seed", 0) == 0
        captured = capsys.readouterr()
        assert captured.out == ""
        lines = captured.err.splitlines()
        assert lines[0] == "1 model(s), 1/1 region-model pair(s) rebuilt"
        assert "  chain A: IDR 1-60" in lines
        assert lines[-2] == f"writing 1 model(s), 240 atoms, to {out}"
        assert lines[-1] == f"wrote {out}"

    def test_quiet_prints_nothing_at_all(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("rebuild", IDR, "-o", tmp_path / "o.pdb", "--seed", 0, "--quiet") == 0
        assert capsys.readouterr() == ("", "")

    def test_a_multi_model_mmcif_warns_about_vmd(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        out = tmp_path / "ensemble.cif"
        assert run("sequence", SEQUENCE, "-o", out, "--seed", 0, "-n", 2) == 0
        err = capsys.readouterr().err
        assert f"note: {out} holds 2 models. VMD's mmCIF reader merges them" in err

    @pytest.mark.parametrize(
        ("name", "models"), [("one.cif", 1), ("two.pdb", 2), ("two.cif.gz", 2)]
    )
    def test_the_vmd_note_is_for_multi_model_mmcif_only(
        self, name: str, models: int, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """Including a gzipped one: the note keys on the format, not on how the name ends."""
        assert run("sequence", SEQUENCE, "-o", tmp_path / name, "--seed", 0, "-n", models) == 0
        err = capsys.readouterr().err
        assert ("VMD's mmCIF reader" in err) is (name == "two.cif.gz")

    def test_sequence_reports_what_it_built(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        out = tmp_path / "idr.pdb"
        assert run("sequence", SEQUENCE, "-o", out, "--seed", 0) == 0
        err = capsys.readouterr().err
        assert "1 model(s), 1/1 region-model pair(s) rebuilt" in err
        assert f"wrote {out}" in err
        assert read_structure(out).sequence == SEQUENCE

    def test_sequence_rejects_what_is_not_a_sequence(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("sequence", "MEEP QSDP 123", "-o", tmp_path / "o.pdb") == 1
        assert capsys.readouterr().err.startswith("dodo: sequence must be")

    def test_add_backbone_reports_and_names_what_it_wrote(
        self, trace: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        out = tmp_path / "bb.cif"
        assert run("add-backbone", trace, "-o", out) == 0
        captured = capsys.readouterr()
        assert captured.out == ""
        assert "60/60 residue(s) given a full backbone" in captured.err
        assert captured.err.rstrip().endswith(f"wrote {out}")
        assert "VMD" not in captured.err, "one model is not an ensemble"


# ---------------------------------------------------------------------------
# regions and units
# ---------------------------------------------------------------------------


class TestRegions:
    def test_region_lines_go_to_stdout_and_notes_to_stderr(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("regions", IDR) == 0
        captured = capsys.readouterr()
        assert captured.out == "chain A: IDR 1-60\n"
        notes = captured.err.splitlines()
        assert len(notes) == 2
        assert all(note.startswith("  note: ") for note in notes)

    def test_an_explicit_strategy_is_not_announced_as_auto_selected(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("regions", IDR) == 0
        assert "strategy auto-selected as contact" in capsys.readouterr().err
        for flag, strategy in (("-s", "contact"), ("--strategy", "density"), ("-s", "plddt")):
            assert run("regions", IDR, flag, strategy) == 0
            assert "auto-selected" not in capsys.readouterr().err

    def test_scores_prints_one_labelled_score_per_residue(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("regions", IDR, "--scores", "-q") == 0
        lines = capsys.readouterr().out.splitlines()
        assert lines[0] == "chain A: IDR 1-60"
        labels = [line.split("\t")[0].strip() for line in lines[1:]]
        assert labels == [str(n) for n in range(1, 61)]
        assert all(float(line.split("\t")[1]) >= 0.0 for line in lines[1:])

    def test_scores_of_two_chains_sharing_an_id_keep_their_own_numbering(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """The offsets were looked up by chain id, so both chains got the second one's."""
        pdb = two_chains(tmp_path / "same_id.pdb", second_id="A", second_first_residue=101)
        assert run("regions", pdb, "--scores", "-q") == 0
        lines = capsys.readouterr().out.splitlines()
        assert lines[0] == "chain A: IDR 1-8"
        assert [line.split("\t")[0].strip() for line in lines[1:9]] == [str(n) for n in range(1, 9)]
        assert lines[9] == "chain A: IDR 101-108"
        assert [line.split("\t")[0].strip() for line in lines[10:]] == [
            str(n) for n in range(101, 109)
        ]


class TestUnits:
    def test_the_default_grouping_of_the_dimer(self, capsys: pytest.CaptureFixture[str]) -> None:
        assert run("units", DIMER, "-q") == 0
        captured = capsys.readouterr()
        assert "1 hold more than one" in captured.out.splitlines()[0]
        assert "resolved to 'predicted'" in captured.err

    def test_min_residue_pairs_decides_what_counts_as_an_interface(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("units", DIMER, "--min-residue-pairs", 100000, "-q") == 0
        assert "0 hold more than one" in capsys.readouterr().out.splitlines()[0]

    def test_contact_radius_decides_what_counts_as_a_contact(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """The dimer fixture is built with its two C-terminal domains exactly 4.00 A apart."""

        def domain_pairs_in_contact(radius: float) -> int:
            assert run("units", DIMER, "--contact-radius", radius, "-q") == 0
            out = capsys.readouterr().out
            line = next(line for line in out.splitlines() if "contact(s) locked" in line)
            return int(line.split("/")[1].split()[0])

        assert domain_pairs_in_contact(3.0) < domain_pairs_in_contact(5.0)

    def test_lock_intra_chain_interfaces_merges_units_of_one_chain(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        def n_units(*flags: str) -> int:
            assert run("units", DNMT3A, "--units", "predicted", "-q", *flags) == 0
            return int(capsys.readouterr().out.split()[0])

        assert n_units("--lock-intra-chain-interfaces") < n_units()

    def test_strategy_changes_the_domains_being_grouped(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("units", DNMT3A, "-s", "contact", "-q") == 0
        by_contact = capsys.readouterr().out
        assert run("units", DNMT3A, "--strategy", "density", "-q") == 0
        assert by_contact != capsys.readouterr().out

    def test_a_fasta_is_read_the_way_rebuild_reads_it(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        reference = tmp_path / "reference.fasta"
        reference.write_text(">A\nMKKEGS" + read_structure(IDR).sequence + "\n")
        assert run("units", IDR, "--fasta", reference, "-q") == 0
        assert "6 inserted residue(s)" in capsys.readouterr().err


# ---------------------------------------------------------------------------
# validate
# ---------------------------------------------------------------------------


class TestValidate:
    def test_a_clean_structure_says_valid(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("validate", ca_chain(tmp_path / "clean.pdb")) == 0
        assert capsys.readouterr().out.strip() == "valid: 0 bond, 0 clash, 0 CONECT"

    def test_a_stretched_bond_is_reported(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("validate", ca_chain(tmp_path / "stretched.pdb", stretch_at=6)) == 2
        out = capsys.readouterr().out
        assert out.startswith("INVALID: 1 bond, 0 clash, 0 CONECT")
        assert "A:ALA6 and A:ALA7 is 9.810 A" in out

    def test_no_bonds_skips_the_bond_check(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("validate", ca_chain(tmp_path / "s.pdb", stretch_at=6), "--no-bonds") == 0
        assert capsys.readouterr().out.strip() == "valid: 0 clash, 0 CONECT"

    @pytest.fixture
    def clashing(self, tmp_path: Path) -> Path:
        """Two chains whose first alpha carbons sit 2 A apart: a clash, and nothing else wrong."""
        first = _ca_records(6, "A", 1, (0.0, 0.0, 0.0), None, first_serial=1)
        second = _ca_records(6, "B", 1, (0.0, 2.0, 0.0), None, first_serial=8)
        # Run the second chain along z so only its first atom is near the first chain.
        second = [
            line[:30] + f"{0.0:>8.3f}{2.0:>8.3f}{i * 3.81:>8.3f}" + line[54:]
            for i, line in enumerate(second)
        ]
        path = tmp_path / "clashing.pdb"
        path.write_text("\n".join([*first, "TER", *second, "TER"]) + "\nEND\n")
        return path

    def test_a_clash_is_reported(self, clashing: Path, capsys: pytest.CaptureFixture[str]) -> None:
        assert run("validate", clashing) == 2
        assert capsys.readouterr().out.startswith("INVALID: 0 bond, 1 clash, 0 CONECT")

    def test_no_clashes_skips_the_clash_check(
        self, clashing: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("validate", clashing, "--no-clashes") == 0
        assert capsys.readouterr().out.strip() == "valid: 0 bond, 0 CONECT"

    def test_max_findings_truncates_the_list_and_counts_the_rest(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        bad = ca_chain(tmp_path / "bad.pdb", conect=[(1, 2), (1, 12)])  # eleven findings

        def report(*flags: object) -> str:
            assert run("validate", bad, *flags) == 2
            out = capsys.readouterr().out
            assert out.startswith("INVALID: 0 bond, 0 clash, 11 CONECT")
            return out

        assert "... and 1 more violation(s)" in report()  # the default is ten
        assert "... and 9 more violation(s)" in report("--max-findings", 2)
        everything = report("--max-findings", 11)
        assert "more violation(s)" not in everything
        assert len(report("--max-findings", 2).splitlines()) == len(everything.splitlines()) - 8


class TestValidateChecksConectWheneverTheFileIsPdb:
    """The check keyed on the name ending ``.pdb`` or ``.ent``, and skipped silently otherwise."""

    @staticmethod
    def _bad_conect(path: Path) -> bytes:
        ca_chain(path, conect=[(1, 2), (1, 12)])
        return path.read_bytes()

    @pytest.mark.parametrize("name", ["bad.pdb", "bad.ent", "BAD.PDB", "bad.pdb1", "bad.pdb.gz"])
    def test_a_bad_conect_record_is_found_under_every_pdb_name(
        self, name: str, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        text = self._bad_conect(tmp_path / "source.pdb")
        target = tmp_path / name
        target.write_bytes(gzip.compress(text) if name.endswith(".gz") else text)
        assert run("validate", target) == 2
        captured = capsys.readouterr()
        assert captured.out.startswith("INVALID: 0 bond, 0 clash, 11 CONECT")
        assert "mmCIF" not in captured.out + captured.err

    #: What the validation report says when there are no CONECT records to check.
    NOT_CHECKED = "is mmCIF, which has no CONECT records, so there was no connectivity to check."

    def test_mmcif_says_once_that_conect_was_not_checked(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """An mmCIF file has no CONECT records: say so, rather than quietly omit the check.

        Once. The report carries the note itself, and the command line used to add its own.
        """
        cif = tmp_path / "clean.cif"
        write_structure(read_structure(ca_chain(tmp_path / "clean.pdb")), cif)
        assert run("validate", cif) == 0
        captured = capsys.readouterr()
        lines = (captured.out + captured.err).splitlines()
        assert lines[0] == "valid: 0 bond, 0 clash"
        assert [line for line in lines if "CONECT" in line] == [
            f"note: clean.cif {self.NOT_CHECKED}"
        ]

    def test_mmcif_content_under_a_pdb_name_is_recognised_as_mmcif(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """Decided on content, as the reader decides, so a misnamed file is not half-checked."""
        cif = tmp_path / "clean.cif"
        write_structure(read_structure(ca_chain(tmp_path / "clean.pdb")), cif)
        misnamed = tmp_path / "really_cif.pdb"
        misnamed.write_bytes(cif.read_bytes())
        assert run("validate", misnamed) == 0
        captured = capsys.readouterr()
        assert f"note: really_cif.pdb {self.NOT_CHECKED}" in captured.out + captured.err


@pytest.fixture(scope="module")
def rebuilt_with_a_clash(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """DNMT3A rebuilt from an input with one clash put deep inside a folded domain.

    The construction is the validator's own (``TestInheritedClashes`` in
    ``test_validate_structure.py``): LEU547 CD1 is moved along its line to ALA575 CB until
    the two are 2.2 A apart. Both sit in a domain DODO moves as one rigid body.
    """
    structure = read_structure(DNMT3A)

    def atom(label: str, name: str) -> int:
        for index in np.flatnonzero(np.asarray(structure.atom_name) == name):
            if structure.residue_label(int(structure.residue_index[index])) == label:
                return int(index)
        raise AssertionError(f"{label} has no atom {name}")

    moving, fixed = atom("A:LEU547", "CD1"), atom("A:ALA575", "CB")
    apart = structure.xyz[moving] - structure.xyz[fixed]
    structure.xyz[moving] = structure.xyz[fixed] + 2.2 * apart / np.linalg.norm(apart)
    directory = tmp_path_factory.mktemp("inherited_clash")
    write_structure(structure, directory / "input.pdb")
    out = directory / "rebuilt.pdb"
    assert main(["rebuild", str(directory / "input.pdb"), "-o", str(out), "--seed", "0", "-q"]) == 0
    return out


class TestValidateSaysWhatCameFromTheInput:
    """A finding DODO preserved rather than made is called that, for bonds and for clashes.

    Without it a user validating DODO's own output reads "INVALID" and concludes DODO broke the
    structure. The bond note was there; clashes had no counterpart, although the summary line
    already counted them as "(N inherited from the input)".
    """

    BOND_NOTE = "of these bond findings are on atoms DODO did not build."
    CLASH_NOTE = (
        "of these clash findings are between atoms DODO did not move relative to each other."
    )

    def test_an_inherited_clash_is_said_to_be_inherited(
        self, rebuilt_with_a_clash: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("validate", rebuilt_with_a_clash) == 2
        captured = capsys.readouterr()
        assert "clash (1 inherited from the input)" in captured.out.splitlines()[0]
        notes = [line for line in captured.err.splitlines() if line.startswith("note: ")]
        assert [line for line in notes if "clash" in line] == [
            f"note: 1 {self.CLASH_NOTE} If this file is DODO output, those contacts came in "
            f"with the input and were preserved, not introduced."
        ]

    def test_the_bond_note_is_still_there_beside_it(
        self, rebuilt_with_a_clash: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("validate", rebuilt_with_a_clash) == 2
        err = capsys.readouterr().err
        assert self.BOND_NOTE in err
        assert err.index(self.BOND_NOTE) < err.index(self.CLASH_NOTE)

    def test_no_clash_note_when_no_clash_was_inherited(
        self, rebuilt_dnmt3a: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """The unmodified model has an inherited bond defect (HIS613) and no inherited clash."""
        assert run("validate", rebuilt_dnmt3a) == 2
        captured = capsys.readouterr()
        assert "inherited from the input), " in captured.out.splitlines()[0]
        assert self.BOND_NOTE in captured.err
        assert self.CLASH_NOTE not in captured.err

    def test_the_clash_check_switched_off_leaves_no_clash_note(
        self, rebuilt_with_a_clash: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("validate", rebuilt_with_a_clash, "--no-clashes") == 2
        assert self.CLASH_NOTE not in capsys.readouterr().err


def _collapse_in_model_2(path: Path) -> None:
    """Edit a written two-model file so that four atoms of its SECOND model coincide.

    Done to the file's text, after DODO's own writer wrote two clean models, so the defect is
    in the file and in model 2 alone -- model 1 is byte-for-byte what the writer produced.
    """
    lines = path.read_text().splitlines()
    anchor: list[str] | None = None
    moved = 0
    if lines[0].startswith("data_"):
        tags = [line.strip() for line in lines if line.startswith("_atom_site.")]
        x, y, z, model = (
            tags.index(f"_atom_site.{tag}")
            for tag in ("Cartn_x", "Cartn_y", "Cartn_z", "pdbx_PDB_model_num")
        )
        for index, line in enumerate(lines):
            fields = line.split()
            if len(fields) != len(tags) or fields[0] != "ATOM" or fields[model] != "2":
                continue
            if anchor is None:
                anchor = [fields[x], fields[y], fields[z]]
            elif moved < 3:
                fields[x], fields[y], fields[z] = anchor
                lines[index] = " ".join(fields)
                moved += 1
    else:
        current = 0
        for index, line in enumerate(lines):
            if line.startswith("MODEL"):
                current += 1
            elif current == 2 and line.startswith("ATOM"):
                if anchor is None:
                    anchor = [line[30:54]]
                elif moved < 3:
                    lines[index] = line[:30] + anchor[0] + line[54:]
                    moved += 1
    assert moved == 3, f"{path.name}: found no second model to break"
    path.write_text("\n".join(lines) + "\n")


class TestValidateChecksEveryModel:
    """``dodo validate`` read the first model of a file and called the whole file valid.

    A three-model ensemble with a defect in model 2 or 3 exited 0, which is the output of
    ``dodo rebuild -n 3`` validated by the tool that ships with it.
    """

    @staticmethod
    def _two_models(path: Path, *, break_the_second: bool) -> Path:
        clean = read_structure(ca_chain(path.with_name("one_model.pdb")))
        write_structure([clean, clean.copy()], path)
        if break_the_second:
            _collapse_in_model_2(path)
        return path

    @pytest.mark.parametrize("name", ["ensemble.pdb", "ensemble.cif", "ensemble.pdb.gz"])
    def test_a_defect_only_in_model_2_fails_the_file_and_names_the_model(
        self, name: str, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        plain = tmp_path / name.removesuffix(".gz")
        path = self._two_models(plain, break_the_second=True)
        if name.endswith(".gz"):
            path = tmp_path / name
            path.write_bytes(gzip.compress(plain.read_bytes()))
        assert run("validate", path) == 2
        lines = capsys.readouterr().out.splitlines()
        assert lines[0].startswith("INVALID: 1 of 2 models failed (model 2): ")
        assert "IMPOSSIBLE" in lines[0]
        assert any(line.startswith("model 1: valid") for line in lines)
        assert any(line.startswith("model 2: INVALID") for line in lines)

    @pytest.mark.parametrize("name", ["ensemble.pdb", "ensemble.cif"])
    def test_two_clean_models_pass_and_both_are_counted(
        self, name: str, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        path = self._two_models(tmp_path / name, break_the_second=False)
        assert run("validate", path) == 0
        lines = capsys.readouterr().out.splitlines()
        assert lines[0].startswith("valid: all 2 models passed")
        assert [line.split(":")[0] for line in lines if line.startswith("model ")] == [
            "model 1",
            "model 2",
        ]

    def test_the_checks_switched_off_stay_off_for_every_model(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        path = self._two_models(tmp_path / "ensemble.cif", break_the_second=False)
        assert run("validate", path, "--no-bonds", "--no-clashes") == 0
        first = capsys.readouterr().out.splitlines()[0]
        assert "bond" not in first
        assert "clash" not in first

    def test_a_single_model_file_reads_exactly_as_it_always_did(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """One model: the same lines ``validate_structure`` on that model gives, nothing added."""
        from dodo.validate import validate_structure

        for stretch_at, status in ((None, 0), (6, 2)):
            path = ca_chain(tmp_path / f"single_{status}.pdb", stretch_at=stretch_at)
            assert run("validate", path) == status
            printed = capsys.readouterr().out
            expected = validate_structure(read_structure(path), path=path).describe()
            assert printed == expected + "\n"
            assert "model" not in printed.splitlines()[0]


# ---------------------------------------------------------------------------
# add-backbone
# ---------------------------------------------------------------------------


class TestAddBackboneFlags:
    def test_every_residue_gets_a_backbone(self, trace: Path, tmp_path: Path) -> None:
        out = tmp_path / "bb.pdb"
        assert run("add-backbone", trace, "-o", out, "--quiet") == 0
        names = atom_names_by_residue(out)
        assert len(names) == 60
        assert all(atoms == {"N", "CA", "C", "O"} for atoms in names.values())
        assert "CONECT" in out.read_text()

    def test_no_conect_omits_the_records(self, trace: Path, tmp_path: Path) -> None:
        out = tmp_path / "bb.pdb"
        assert run("add-backbone", trace, "-o", out, "-q", "--no-conect") == 0
        assert "CONECT" not in out.read_text()
        assert len(atom_names_by_residue(out)) == 60

    def test_no_refine_changes_the_placed_atoms_and_not_the_alpha_carbons(
        self, trace: Path, tmp_path: Path
    ) -> None:
        refined, raw = tmp_path / "refined.pdb", tmp_path / "raw.pdb"
        assert run("add-backbone", trace, "-o", refined, "-q") == 0
        assert run("add-backbone", trace, "-o", raw, "-q", "--no-refine") == 0
        assert refined.read_bytes() != raw.read_bytes()

        def alpha_carbons(path: Path) -> list[str]:
            return [r[30:54] for r in atom_records(path) if r[12:16].strip() == "CA"]

        assert alpha_carbons(refined) == alpha_carbons(raw)

    # The exit status of every test below follows from which residues were left without a
    # neighbour, and from nothing else: CATraceReport.ok is "every residue received a backbone",
    # and explicitly does not count peptide bonds that the input's spacing pushed out of range.
    # So none of these outcomes depends on the placement tables, and each is asserted exactly.

    @staticmethod
    def _summary(capsys: pytest.CaptureFixture[str]) -> str:
        return capsys.readouterr().err.splitlines()[0]

    def test_the_default_break_distance_cuts_at_a_long_virtual_bond(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        gapped = regular_chain(tmp_path / "gapped.pdb", gap_before=6)  # one bond of 9.3 A
        assert run("add-backbone", gapped, "-o", tmp_path / "o.pdb") == 0
        assert self._summary(capsys) == (
            "1 model(s), 12/12 residue(s) given a full backbone across 2/2 segment(s)"
        )

    def test_a_larger_break_distance_keeps_it_as_one_segment(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        gapped = regular_chain(tmp_path / "gapped.pdb", gap_before=6)
        arguments = ("add-backbone", gapped, "-o", tmp_path / "o.pdb")
        assert run(*arguments, "--break-distance", 12) == 0
        assert self._summary(capsys) == (
            "1 model(s), 12/12 residue(s) given a full backbone across 1/1 segment(s)"
        )

    def test_no_break_on_distance_never_cuts_on_distance(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        gapped = regular_chain(tmp_path / "gapped.pdb", gap_before=6)
        arguments = ("add-backbone", gapped, "-o", tmp_path / "o.pdb")
        assert run(*arguments, "--no-break-on-distance") == 0
        assert self._summary(capsys) == (
            "1 model(s), 12/12 residue(s) given a full backbone across 1/1 segment(s)"
        )

    def test_a_smaller_break_distance_cuts_where_the_default_does_not(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """One bond of 4.2 A: inside the default 4.953 A, outside a break distance of 4.0."""
        chain = regular_chain(tmp_path / "long_bond.pdb", gap_before=6, stretch=0.482)
        arguments = ("add-backbone", chain, "-o", tmp_path / "o.pdb")
        assert run(*arguments) == 0
        assert self._summary(capsys).endswith(
            "12/12 residue(s) given a full backbone across 1/1 segment(s)"
        )
        assert run(*arguments, "--break-distance", 4.0) == 0
        assert self._summary(capsys).endswith(
            "12/12 residue(s) given a full backbone across 2/2 segment(s)"
        )

    def test_a_residue_left_alone_by_a_cut_exits_2(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """Cut off the last residue: it has no neighbour to form a peptide unit with."""
        chain = regular_chain(tmp_path / "tail.pdb", gap_before=11)
        out = tmp_path / "o.pdb"
        assert run("add-backbone", chain, "-o", out) == 2
        assert self._summary(capsys) == (
            "1 model(s), 11/12 residue(s) given a full backbone across 1/2 segment(s)"
        )
        names = atom_names_by_residue(out)
        assert names[12] == {"CA"}
        assert all(names[number] == {"N", "CA", "C", "O"} for number in range(1, 12))

    def test_ignore_numbering_bonds_across_a_numbering_gap(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        pdb = regular_chain(tmp_path / "renumbered.pdb", renumber_from=(6, 20))
        assert run("add-backbone", pdb, "-o", tmp_path / "o.pdb") == 0
        assert self._summary(capsys).endswith("across 2/2 segment(s)")
        assert run("add-backbone", pdb, "-o", tmp_path / "o.pdb", "--ignore-numbering") == 0
        assert self._summary(capsys).endswith("across 1/1 segment(s)")

    @pytest.mark.parametrize("flag", ["-j", "--workers"])
    def test_workers_1_builds_in_this_process(
        self, flag: str, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        ensemble = tmp_path / "ensemble.pdb"
        assert (
            run("sequence", SEQUENCE, "-o", ensemble, "--seed", 0, "-n", 3, "--no-backbone", "-q")
            == 0
        )
        out = tmp_path / "bb.pdb"
        assert run("add-backbone", ensemble, "-o", out, flag, 1) == 0
        assert "in parallel" not in capsys.readouterr().err
        assert sum(line.startswith("MODEL") for line in out.read_text().splitlines()) == 3

    def test_a_multi_model_mmcif_warns_about_vmd(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        ensemble = tmp_path / "ensemble.pdb"
        assert (
            run("sequence", SEQUENCE, "-o", ensemble, "--seed", 0, "-n", 2, "--no-backbone", "-q")
            == 0
        )
        out = tmp_path / "bb.cif"
        assert run("add-backbone", ensemble, "-o", out, "-j", 1) == 0
        assert (
            f"note: {out} holds 2 models. VMD's mmCIF reader merges them" in capsys.readouterr().err
        )


class TestAddBackboneTrajectories:
    """``-t``, ``--frames``, ``--topology-out`` and ``--xtc-precision``. These need xtclib."""

    @pytest.fixture(autouse=True)
    def _needs_xtclib(self) -> None:
        pytest.importorskip("xtclib")

    def test_a_trajectory_gives_one_model_per_selected_frame(
        self, trace: Path, trajectory: Path, tmp_path: Path
    ) -> None:
        """Frames 0 and 10 of twenty, and those two: frame k is frame 0 moved k A along x."""
        out = tmp_path / "frames.pdb"
        arguments = ("add-backbone", trace, "--trajectory", trajectory, "-o", out)
        assert run(*arguments, "--frames", "::10", "-q", "-j", 1) == 0
        assert frames_written(out, origin_x=float(ca_position(trace, 1)[0])) == [0, 10]

    def test_xtc_output_writes_the_trajectory_and_a_topology_beside_it(
        self, trace: Path, trajectory: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        from dodo.io.xtc import read_xtc

        out = tmp_path / "run.xtc"
        arguments = ("add-backbone", trace, "-t", trajectory, "--frames", "0:3", "-j", 1)
        assert run(*arguments, "-o", out) == 0
        assert capsys.readouterr().err.rstrip().endswith(f"wrote {out}, {tmp_path / 'run.pdb'}")
        assert (read_xtc(out).n_frames, read_xtc(out).n_atoms) == (3, 240)
        assert len(atom_names_by_residue(tmp_path / "run.pdb")) == 60

    def test_topology_out_names_where_the_topology_goes(
        self, trace: Path, trajectory: Path, tmp_path: Path
    ) -> None:
        out, topology = tmp_path / "run.xtc", tmp_path / "elsewhere.pdb"
        arguments = ("add-backbone", trace, "-t", trajectory, "--frames", "0", "-q")
        assert run(*arguments, "-o", out, "--topology-out", topology) == 0
        assert topology.exists()
        assert not (tmp_path / "run.pdb").exists()

    def test_naming_an_existing_topology_replaces_it(
        self, trace: Path, trajectory: Path, tmp_path: Path
    ) -> None:
        """A path the user typed is overwritten like any other named output."""
        out, topology = tmp_path / "run.xtc", tmp_path / "run.pdb"
        topology.write_text("an earlier file\n")
        arguments = ("add-backbone", trace, "-t", trajectory, "--frames", "0", "-q")
        assert run(*arguments, "-o", out, "--topology-out", topology) == 0
        assert "an earlier file" not in topology.read_text()
        assert len(atom_names_by_residue(topology)) == 60

    def test_xtc_precision_sets_how_finely_coordinates_are_stored(
        self, trace: Path, trajectory: Path, tmp_path: Path
    ) -> None:
        from dodo.io.xtc import read_xtc

        arguments = ("add-backbone", trace, "-t", trajectory, "--frames", "0", "-q")
        coarse, fine = tmp_path / "coarse.xtc", tmp_path / "fine.xtc"
        assert run(*arguments, "-o", coarse, "--xtc-precision", 10) == 0
        assert run(*arguments, "-o", fine, "--xtc-precision", 10000) == 0
        exact = tmp_path / "exact.pdb"
        assert run(*arguments, "-o", exact) == 0
        truth = read_structure(exact).xyz
        coarse_error = float(np.abs(read_xtc(coarse).xyz[0] - truth).max())
        fine_error = float(np.abs(read_xtc(fine).xyz[0] - truth).max())
        assert fine_error < 0.002 < coarse_error


#: How many frames the selection fixtures hold.
N_FRAMES = 5

#: Every way of writing a frame selection that the second review tried, and the forms it found
#: broken (those that start with a minus sign). The expected outcome is not typed in here: it is
#: computed from what Python itself does with the same text, in :func:`expected_frames`.
#: ``\uff11`` is a full-width digit one, which ``int`` reads as 1.
FRAME_SPECS = [
    "0", "4", "-1", "-5", "0,2,4", "4,0", "0,0,0", "::2", "1:4", ":2", "3:", "4:1:-1", "::-1",
    "-2:", ":-3", ":", "0:5:1", "5", "-6", "7,0", "10:20", "3:1", "", " ", "a", "1:2:3:4", "::0",
    "0,", ",", " 1 , 2 ", "1.5", "0;2", "1-3", "0:2,4", "0x1", "+1", "1e0", "\uff11",
    "-3:-1", "-1,0", "-4::2", "-1:", "-5::2", "-1,-2", "-2:-1", "-1::-1", "-6:", "-1,5",
]  # fmt: skip


def expected_frames(spec: str) -> list[int] | None:
    """Return the frames Python list semantics select from ``N_FRAMES``, or None for a refusal.

    A slice is ``range(N_FRAMES)[start:stop:step]``; a list is each index, negative ones counted
    from the end. Refused: text that is neither, an index out of range, and a selection that
    keeps nothing.
    """
    text = spec.strip()
    try:
        if ":" in text:
            parts = [None if not part.strip() else int(part) for part in text.split(":")]
            if len(parts) > 3:
                return None
            return list(range(N_FRAMES)[slice(*parts)]) or None
        indices = [int(part) for part in text.split(",") if part.strip()]
    except ValueError:
        return None
    if not indices or any(not -N_FRAMES <= index < N_FRAMES for index in indices):
        return None
    return [index % N_FRAMES for index in indices]


def expected_refusal(spec: str, selected_from: Path, *, trajectory: bool) -> tuple[str, str]:
    """Return how the refusal of ``spec`` must begin, and what it must go on to name.

    Worked out from the text, in the order the selection is read: is there anything, is it
    well formed, is each index one the input has, is anything kept. "It begins with Frame" was
    all that used to be asserted, and that is true of every refusal there is: ``7,0`` blamed on
    index 0, or ``10:20`` called malformed, passed. The second string is the part that differs
    between a file of models and a trajectory -- which file, and how much it holds.
    """
    text = spec.strip()
    nothing_kept = (
        f"frame of {selected_from}."
        if trajectory
        else f"model of {selected_from}, which holds {N_FRAMES}."
    )
    if not text:
        return "Frame selection is empty", "omit it to keep every frame"
    if ":" in text:
        parts = [part.strip() for part in text.split(":")]
        if len(parts) > 3:
            return (
                f"Frame selection {text!r} has more than three colon-separated parts",
                "START:STOP[:STEP]",
            )
        for part in parts:
            try:
                int(part or "0")
            except ValueError:
                return f"Frame selection {text!r}: {part!r} is not an integer.", ""
        if len(parts) == 3 and parts[2] and int(parts[2]) == 0:
            return f"Frame selection {text!r} has a step of zero.", ""
        return f"Frame selection {text} keeps no ", nothing_kept
    try:
        indices = [int(part) for part in text.split(",") if part.strip()]
    except ValueError:
        return (
            f"Frame selection {text!r} is neither START:STOP[:STEP] nor a comma-separated list",
            "",
        )
    if not indices:
        return "Frame selection (an empty list) keeps no ", nothing_kept
    first_outside = next(index for index in indices if not -N_FRAMES <= index < N_FRAMES)
    return (
        f"Frame index {first_outside} is out of range",
        f"a trajectory of {N_FRAMES} frame(s)"
        if trajectory
        else f"{selected_from.name} holds {N_FRAMES} model(s)",
    )


@pytest.fixture(scope="module")
def five_frames(tmp_path_factory: pytest.TempPathFactory) -> dict[str, tuple[Path, ...]]:
    """Five frames of the regular chain, frame k moved k A along x, in every input form.

    The same five frames as a multi-model PDB, a multi-model mmCIF and, when xtclib is there,
    a one-model topology with an XTC trajectory: the three things ``--frames`` selects from.
    """
    directory = tmp_path_factory.mktemp("five_frames")
    topology = regular_chain(directory / "topology.pdb")
    base = read_structure(topology)
    models = []
    for k in range(N_FRAMES):
        model = base.copy()
        model.xyz[:, 0] += float(k)
        models.append(model)
    write_structure(models, directory / "ensemble.pdb")
    write_structure(models, directory / "ensemble.cif")
    inputs: dict[str, tuple[Path, ...]] = {
        "pdb": (directory / "ensemble.pdb",),
        "cif": (directory / "ensemble.cif",),
    }
    try:
        import xtclib  # noqa: F401 - optional; without it the xtc cases skip themselves
    except ImportError:
        return inputs
    from dodo.io.xtc import write_xtc

    write_xtc(np.stack([model.xyz for model in models]), directory / "frames.xtc")
    inputs["xtc"] = (topology, Path("-t"), directory / "frames.xtc")
    return inputs


#: The x of the first alpha carbon of frame 0 in ``five_frames``.
ORIGIN_X = float(regular_xyz(1)[0, 0])


class TestFrameSelections:
    """``--frames`` selects what Python's own indexing would, written as a separate argument.

    Forty-eight spellings over three kinds of input. A selection that begins with a minus sign
    -- ``-2:``, ``-3:-1``, ``-1,0`` -- used to be taken by argparse for an option and rejected
    with "expected one argument", although the help says negative values count from the end;
    only a bare negative integer got through. Each case asserts WHICH frames were written, and
    for a selection that is refused, WHY: one line, giving the reason this text is refused for.
    """

    @pytest.mark.parametrize("kind", ["pdb", "cif", "xtc"])
    @pytest.mark.parametrize("spec", FRAME_SPECS)
    def test_a_selection_builds_exactly_the_frames_python_would_pick(
        self,
        spec: str,
        kind: str,
        five_frames: dict[str, tuple[Path, ...]],
        tmp_path: Path,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        if kind not in five_frames:
            pytest.skip("xtclib is not installed, so there is no trajectory to select from")
        out = tmp_path / "selected.pdb"
        arguments = ("add-backbone", *five_frames[kind], "-o", out, "--frames", spec, "-q")
        status = run(*arguments, "-j", 1)
        expected = expected_frames(spec)
        if expected is None:
            assert status == 1, f"--frames {spec!r} should have been refused"
            selected_from = five_frames[kind][-1]
            begins, names = expected_refusal(spec, selected_from, trajectory=kind == "xtc")
            err = capsys.readouterr().err
            assert err.startswith(f"dodo: {begins}"), err
            assert names in err
            assert err.count("\n") == 1, err
            assert not out.exists()
        else:
            assert status == 0, capsys.readouterr().err
            assert frames_written(out, origin_x=ORIGIN_X) == expected

    def test_the_oracle_is_pythons_own_indexing(self) -> None:
        """Pin the expectation itself, so a slip in it cannot quietly agree with a bug."""
        assert expected_frames("-2:") == [3, 4]
        assert expected_frames("-3:-1") == [2, 3]
        assert expected_frames("-1,0") == [4, 0]
        assert expected_frames("-4::2") == [1, 3]
        assert expected_frames("4:1:-1") == [4, 3, 2]
        assert expected_frames("-6:") == [0, 1, 2, 3, 4]
        assert expected_frames("0,0,0") == [0, 0, 0]
        for refused in ("5", "-6", "-1,5", "10:20", "3:1", "", ",", "a", "1:2:3:4", "1.5"):
            assert expected_frames(refused) is None

    def test_the_oracle_gives_each_refusal_its_own_reason(self) -> None:
        """Pinned for the same reason: eight ways to be refused, and no two said alike."""
        models, frames = Path("runs/m.pdb"), Path("runs/f.xtc")

        def of_models(spec: str) -> tuple[str, str]:
            return expected_refusal(spec, models, trajectory=False)

        def of_frames(spec: str) -> tuple[str, str]:
            return expected_refusal(spec, frames, trajectory=True)

        assert of_models("7,0") == ("Frame index 7 is out of range", "m.pdb holds 5 model(s)")
        assert of_frames("-1,5") == ("Frame index 5 is out of range", "a trajectory of 5 frame(s)")
        assert of_models("-6")[0] == "Frame index -6 is out of range"
        assert of_models("10:20") == (
            "Frame selection 10:20 keeps no ",
            "model of runs/m.pdb, which holds 5.",
        )
        assert of_frames("3:1") == ("Frame selection 3:1 keeps no ", "frame of runs/f.xtc.")
        assert of_models(",")[0] == "Frame selection (an empty list) keeps no "
        assert of_models(" ")[0] == "Frame selection is empty"
        assert of_models("::0")[0] == "Frame selection '::0' has a step of zero."
        assert of_models("0:2,4")[0] == "Frame selection '0:2,4': '2,4' is not an integer."
        assert of_models("1:2:3:4")[0].endswith("has more than three colon-separated parts")
        assert of_models("1-3")[0].startswith("Frame selection '1-3' is neither START:STOP[:STEP]")
        refused = [spec for spec in FRAME_SPECS if expected_frames(spec) is None]
        reasons = {of_models(spec)[0].replace(repr(spec.strip()), "SPEC") for spec in refused}
        assert len(refused) == 18
        assert len(reasons) >= 8

    @pytest.mark.parametrize(
        "selection",
        [
            ("--frames", "-2:"),
            ("--frames=-2:",),
            ("--fr", "-2:"),
            ("--frames", "-2:", "--no-refine"),
            ("--no-refine", "--frames", "-2:"),
        ],
        ids=["separate", "equals", "abbreviated", "option after", "option before"],
    )
    def test_a_negative_selection_is_accepted_wherever_it_is_written(
        self, selection: tuple[str, ...], five_frames: dict[str, tuple[Path, ...]], tmp_path: Path
    ) -> None:
        out = tmp_path / "selected.pdb"
        arguments = ("add-backbone", *five_frames["pdb"], *selection, "-q", "-o", out, "-j", 1)
        assert run(*arguments) == 0
        assert frames_written(out, origin_x=ORIGIN_X) == [3, 4]

    @pytest.mark.parametrize("following", ["-q", "-j", "--no-refine", "-o"])
    def test_frames_with_no_value_is_still_a_usage_error(
        self, following: str, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """Only something that can be nothing but a selection is taken for one."""
        assert usage_error("add-backbone", "x.pdb", "-o", "y.pdb", "--frames", following) == 64
        assert "argument --frames: expected one argument" in capsys.readouterr().err

    def test_other_options_are_parsed_exactly_as_before(self) -> None:
        """The words are joined for --frames alone; nothing else on the line is touched."""
        parser = cli._build_parser()
        untouched = [
            ["rebuild", "x.pdb", "-o", "y.pdb", "--seed", "-5"],
            ["add-backbone", "x.pdb", "-o", "y.pdb", "--break-distance", "-2"],
            ["add-backbone", "x.pdb", "-o", "-2:", "--frames", "1:3"],
            ["add-backbone", "x.pdb", "-o", "y.pdb", "--", "--frames", "-2:"],
            ["--debug", "regions", "x.pdb", "-q"],
            ["--version"],
            [],
        ]
        for words in untouched:
            assert cli._attach_signed_values(parser, words) == words
        assert cli._attach_signed_values(
            parser, ["--debug", "add-backbone", "x.pdb", "--frames", "-1,0", "-o", "y.pdb"]
        ) == ["--debug", "add-backbone", "x.pdb", "--frames=-1,0", "-o", "y.pdb"]


class TestNotesTheWriterAdds:
    """What the writer had to change is said after the file is written, not lost.

    The summary is printed before the write. A PDB chain id is one character, so the writer
    renames longer ids and gives blank ones a letter, and records that as a note -- which nobody
    saw, because nothing printed notes after the write. The file just had different chain ids.
    """

    REMAPPED = "note: Chain ids were remapped"

    @staticmethod
    def _after_wrote(err: str) -> list[str]:
        lines = err.splitlines()
        wrote = next(i for i, line in enumerate(lines) if line.startswith("wrote "))
        return lines[wrote + 1 :]

    @staticmethod
    def _with_two_character_chain_id(path: Path) -> Path:
        """Write the regular chain as mmCIF under the chain id ``AB``, which PDB cannot hold."""
        cif = path.with_suffix(".cif")
        write_structure(read_structure(regular_chain(path.with_suffix(".pdb"))), cif)
        lines = cif.read_text().splitlines()
        tags = [line.strip() for line in lines if line.startswith("_atom_site.")]
        chain_columns = [
            tags.index(f"_atom_site.{tag}") for tag in ("label_asym_id", "auth_asym_id")
        ]
        edited = 0
        for index, line in enumerate(lines):
            fields = line.split()
            if len(fields) == len(tags) and fields[0] == "ATOM":
                for column in chain_columns:
                    assert fields[column] == "A"
                    fields[column] = "AB"
                lines[index] = " ".join(fields)
                edited += 1
        assert edited == 12
        cif.write_text("\n".join(lines) + "\n")
        assert [chain.chain_id for chain in read_structure(cif).chains] == ["AB"]
        return cif

    @staticmethod
    def _blank_chain(path: Path, n_models: int) -> Path:
        """Write the regular chain with no chain id, as one structure or as several models.

        By hand, because DODO's own PDB writer is the thing that gives a blank id a letter.
        """
        records = regular_chain(path, chain_id=" ").read_text().splitlines()
        assert records.pop() == "END"
        assert {record[21] for record in records if record.startswith("ATOM")} == {" "}
        if n_models > 1:
            lines: list[str] = []
            for number in range(1, n_models + 1):
                lines += [f"MODEL     {number:>4}", *records, "ENDMDL"]
            path.write_text("\n".join(lines) + "\nEND\n")
        return path

    @pytest.mark.parametrize("n_models", [1, 3], ids=["one structure", "three models"])
    @pytest.mark.parametrize(
        ("extension", "note", "written_as"),
        [
            (".pdb", "note: Chain ids were remapped", "(unset)->A"),
            (".cif", "note: 1 chain(s) have no chain id.", "(unset)->1"),
        ],
    )
    def test_a_blank_chain_id_is_reported_exactly_once(
        self,
        extension: str,
        note: str,
        written_as: str,
        n_models: int,
        tmp_path: Path,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        """Once, in either format, for one structure or for an ensemble.

        The writer records what it did on every model it writes and the report copies it, so
        the same sentence is in ``report.notes`` and in ``model.notes`` of each model. Counted
        over everything printed: not in the summary before the write, not once per model, not
        from the report and again from the model.
        """
        blank = self._blank_chain(tmp_path / "blank.pdb", n_models)
        out = tmp_path / f"out{extension}"
        assert run("add-backbone", blank, "-o", out, "-j", 1) == 0
        err = capsys.readouterr().err
        assert err.count(written_as) == 1, err
        assert err.count("(unset)") == 1, err
        after = self._after_wrote(err)
        assert after[0].startswith(note)
        assert written_as in after[0]
        # Nothing else follows the write but, for several models in mmCIF, the VMD caveat.
        assert len(after) == (2 if extension == ".cif" and n_models > 1 else 1), after
        if extension == ".pdb":
            assert {record[21] for record in atom_records(out)} == {"A"}
        else:
            assert [chain.chain_id for chain in read_structure(out).chains] == ["1"]

    def test_add_backbone_says_that_a_long_chain_id_was_renamed(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        long_id = self._with_two_character_chain_id(tmp_path / "long")
        assert run("add-backbone", long_id, "-o", tmp_path / "out.pdb") == 0
        after = self._after_wrote(capsys.readouterr().err)
        assert [line for line in after if "AB->A" in line] == after
        assert len(after) == 1

    def test_rebuild_says_it_too(self, tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
        long_id = self._with_two_character_chain_id(tmp_path / "long")
        assert run("rebuild", long_id, "-o", tmp_path / "out.pdb", "--seed", 0) == 0
        after = self._after_wrote(capsys.readouterr().err)
        assert len(after) == 1, after
        assert after[0].startswith(self.REMAPPED)
        assert "AB->A" in after[0]

    def test_nothing_is_added_when_the_writer_changed_nothing(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        long_id = self._with_two_character_chain_id(tmp_path / "long")
        assert run("add-backbone", long_id, "-o", tmp_path / "out.cif") == 0  # mmCIF holds "AB"
        assert self._after_wrote(capsys.readouterr().err) == []
        assert run("add-backbone", regular_chain(tmp_path / "a.pdb"), "-o", tmp_path / "o.pdb") == 0
        assert self._after_wrote(capsys.readouterr().err) == []

    def test_quiet_keeps_them_quiet(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        blank = regular_chain(tmp_path / "blank.pdb", chain_id=" ")
        assert run("add-backbone", blank, "-o", tmp_path / "out.pdb", "-q") == 0
        assert capsys.readouterr() == ("", "")

    def test_a_note_the_write_puts_on_the_report_is_printed_once(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """A stand-in for the library recording writer notes on ``CATraceReport.notes``.

        The command line prints whatever the report gained across ``write()``, wherever it was
        put. Here the stand-in puts the same text on the report and on the model, as a library
        that copies the model's note up to the report would, and it must come out once.
        """
        from dodo.construct.ca_trace import CATraceReport

        real_write = CATraceReport.write

        def write_and_note(self: Any, *args: Any, **kwargs: Any) -> Any:
            written = real_write(self, *args, **kwargs)
            self.notes.append("the writer changed something")
            self.models[0].notes.append("the writer changed something")
            return written

        monkeypatch.setattr(CATraceReport, "write", write_and_note)
        chain = regular_chain(tmp_path / "a.pdb")
        assert run("add-backbone", chain, "-o", tmp_path / "out.pdb") == 0
        assert self._after_wrote(capsys.readouterr().err) == ["note: the writer changed something"]


class TestATrajectoryWhereAStructureBelongs:
    """An ``.xtc`` given as the structure is called a trajectory, and where it goes is said.

    It used to reach the structure readers, which said what they saw: "No polymer atoms found
    in model 1 of run.xtc", or that the file was "neither PDB nor mmCIF".
    """

    @staticmethod
    def _fake_xtc(path: Path) -> Path:
        """Write a file that starts as every XTC does, with the magic number 1995."""
        path.write_bytes(b"\x00\x00\x07\xcb" + bytes(60))
        return path

    @pytest.mark.parametrize("command", ["add-backbone", "rebuild", "regions", "units", "validate"])
    def test_it_is_refused_as_a_trajectory_with_the_command_to_use(
        self, command: str, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        xtc = self._fake_xtc(tmp_path / "run.xtc")
        output = ("-o", tmp_path / "out.pdb") if command in ("add-backbone", "rebuild") else ()
        assert run(command, xtc, *output) == 1
        err = capsys.readouterr().err
        assert err.startswith(f"dodo: {xtc} is an XTC trajectory")
        assert f"dodo add-backbone TOPOLOGY.pdb -t {xtc} -o OUT.pdb" in err
        assert "No polymer atoms" not in err
        assert "neither PDB nor mmCIF" not in err
        assert err.count("\n") == 1

    def test_a_trajectory_is_recognised_by_its_content_under_another_name(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        misnamed = self._fake_xtc(tmp_path / "frames.pdb")
        assert run("add-backbone", misnamed, "-o", tmp_path / "out.pdb") == 1
        assert f"dodo: {misnamed} is an XTC trajectory" in capsys.readouterr().err

    def test_a_missing_xtc_is_reported_as_missing(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """Not there is a different problem from being in the wrong place, and is said as such."""
        assert run("add-backbone", tmp_path / "absent.xtc", "-o", tmp_path / "out.pdb") == 1
        err = capsys.readouterr().err
        assert "is an XTC trajectory" not in err
        assert "absent.xtc" in err

    def test_a_structure_is_not_mistaken_for_one(self, trace: Path, tmp_path: Path) -> None:
        assert run("add-backbone", trace, "-o", tmp_path / "out.pdb", "-q") == 0


def _backbone_by_residue(path: Path) -> dict[int, dict[str, np.ndarray]]:
    """Return the first model's N, CA, C and O positions by residue number, read by column."""
    atoms: dict[int, dict[str, np.ndarray]] = {}
    for record in atom_records(path):
        name = record[12:16].strip()
        if name in ("N", "CA", "C", "O"):
            position = np.array([float(record[30:38]), float(record[38:46]), float(record[46:54])])
            atoms.setdefault(int(record[22:26]), {})[name] = position
    return atoms


def _distance(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.linalg.norm(a - b))


def _angle(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    u, v = a - b, c - b
    return float(np.degrees(np.arccos(u @ v / (np.linalg.norm(u) * np.linalg.norm(v)))))


def _dihedral(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> float:
    axis = (c - b) / np.linalg.norm(c - b)
    v = (a - b) - ((a - b) @ axis) * axis
    w = (d - c) - ((d - c) @ axis) * axis
    return float(np.degrees(np.arctan2(np.cross(axis, v) @ w, v @ w)))


class TestBuildHelpMatchesBehaviour:
    """What ``rebuild``, ``fetch`` and ``sequence`` say of a flag is what the flag does.

    The help outlived the code it described in five places. ``--backbone`` still said the seam
    peptide was "geometrically unsatisfiable ... left long", from before seams were pinned;
    ``--models`` said folded domains "stay put" where one of them moves 128 A; ``--units`` said
    ``experimental`` rebuilds the disordered regions, which it never touches; ``--no-conect``
    warned of disconnected dots in output that now has a backbone; and ``--no-cache`` sent
    ``rebuild`` and ``sequence`` users to a flag only ``fetch`` has. Each statement the help
    now makes is measured here on real output.
    """

    BUILDERS = ("rebuild", "fetch", "sequence")
    STRAINED = "could not be built to real peptide geometry"

    @pytest.fixture(autouse=True)
    def _unwrapped_help(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """Let argparse print each help string on one line.

        At a terminal's width it breaks lines at hyphens, and "alpha-carbon-only" comes back
        as "alpha- carbon-only" once the lines are joined.
        """
        monkeypatch.setenv("COLUMNS", "100000")

    @staticmethod
    def _help(command: str, capsys: pytest.CaptureFixture[str]) -> str:
        capsys.readouterr()
        assert usage_error(command, "--help") == 0
        return " ".join(capsys.readouterr().out.split())

    @pytest.mark.parametrize("command", BUILDERS)
    def test_the_backbone_help_describes_the_seam_as_it_is_built(
        self, command: str, capsys: pytest.CaptureFixture[str]
    ) -> None:
        text = self._help(command, capsys)
        for outdated in ("geometrically unsatisfiable", "left long", "as close as possible"):
            assert outdated not in text
        assert "pinned to the folded residue beside it" in text
        assert "built planar and trans, with exact bond lengths" in text
        assert f"A seam that {self.STRAINED} is reported in the summary" in text

    def test_the_help_and_the_report_call_a_strained_seam_the_same_thing(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """The reader of the help has to be able to find, in a summary, what it promised."""
        from dodo.construct.ca_backbone import SeamStrain
        from dodo.construct.pipeline import RebuildReport

        strained = SeamStrain(
            residue=5,
            side="C",
            bond_length=1.61,
            ca_c_n_angle=140.0,
            c_n_ca_angle=95.0,
            omega=120.0,
            o_n_distance=1.7,
            outside=("C-N", "CA-C-N", "C-N-CA", "omega", "O...N"),
        )
        summary = " ".join(RebuildReport(backbone_seams=[strained]).summary().split())
        text = self._help("rebuild", capsys)
        for shared in ("a rebuilt region meets a residue that was kept", self.STRAINED):
            assert shared in summary
            assert shared in text
        # Every measure the report can name is one the help lists, in the report's spelling.
        named = re.findall(r"(\S+) outside tolerance at 1 seam", summary)
        assert named == ["C-N", "CA-C-N", "C-N-CA", "omega", "O...N"]
        listed = text.split("with what is outside tolerance: ")[1].split(" --ca-only")[0]
        assert listed == "the C-N bond, either bond angle, omega or the O...N contact"

    def test_every_seam_of_a_rebuild_is_real_peptide_geometry_or_is_reported(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """Measured on the file: the five seams of DNMT3A, against the report's own tolerances.

        Read by column and measured here, not asked of the library. Against the code the old
        help described, the seam peptide was up to several tenths of an Angstrom long.
        """
        from dodo import constants
        from dodo.construct import ca_backbone

        out = tmp_path / "seams.pdb"
        assert run("rebuild", DNMT3A, "-o", out, "--seed", 3) == 0
        err = capsys.readouterr().err
        regions = next(line for line in err.splitlines() if line.startswith("  chain A:"))
        rebuilt = [(int(a), int(b)) for a, b in re.findall(r"(?:IDR |loops: )(\d+)-(\d+)", regions)]
        atoms = _backbone_by_residue(out)
        first, last = min(atoms), max(atoms)
        seams = [lo - 1 for lo, _ in rebuilt if lo > first] + [hi for _, hi in rebuilt if hi < last]
        assert len(seams) == 5, regions

        outside = []
        for residue in seams:
            here, following = atoms[residue], atoms[residue + 1]
            bond = _distance(here["C"], following["N"])
            omega = _dihedral(here["CA"], here["C"], following["N"], following["CA"])
            checks = {
                "C-N": abs(bond - constants.C_N_PEPTIDE_BOND_LENGTH)
                <= ca_backbone.SEAM_BOND_TOLERANCE,
                "CA-C-N": abs(
                    _angle(here["CA"], here["C"], following["N"]) - constants.CA_C_N_ANGLE
                )
                <= ca_backbone.SEAM_CA_C_N_TOLERANCE,
                "C-N-CA": abs(
                    _angle(here["C"], following["N"], following["CA"]) - constants.C_N_CA_ANGLE
                )
                <= ca_backbone.SEAM_C_N_CA_TOLERANCE,
                "omega": 180.0 - abs(omega) <= ca_backbone.SEAM_OMEGA_TOLERANCE,
                "O...N": _distance(here["O"], following["N"]) >= ca_backbone.SEAM_O_N_MINIMUM,
            }
            outside += [f"{residue}|{residue + 1} {name}" for name, ok in checks.items() if not ok]
        assert bool(outside) == (self.STRAINED in err), (outside, err)

    def test_the_alpha_carbons_are_the_same_with_and_without_a_backbone(
        self, tmp_path: Path, rebuilt_dnmt3a: Path
    ) -> None:
        """``--no-backbone`` leaves the rebuilt regions as "the same alpha carbons"."""
        bare = tmp_path / "bare.pdb"
        assert run("rebuild", DNMT3A, "-o", bare, "--seed", 3, "--no-backbone", "-q") == 0
        with_backbone, without = _backbone_by_residue(rebuilt_dnmt3a), _backbone_by_residue(bare)
        assert set(without[100]) == {"CA"}
        assert set(with_backbone[100]) == {"N", "CA", "C", "O"}
        assert all(
            np.array_equal(with_backbone[residue]["CA"], without[residue]["CA"])
            for residue in with_backbone
        )

    @pytest.mark.parametrize("command", BUILDERS)
    def test_the_models_help_says_what_the_models_share(
        self, command: str, capsys: pytest.CaptureFixture[str]
    ) -> None:
        text = self._help(command, capsys)
        assert "Folded domains stay put" not in text
        assert "arranged once and every model shares that arrangement" in text
        assert "A terminal IDR draws its own end-to-end distance for each model" in text
        assert "has its span set by them and differs from model to model in its path" in text

    def test_two_models_share_the_folded_domains_and_differ_as_the_help_says(
        self, tmp_path: Path
    ) -> None:
        """DNMT3A: IDR 1-282, a folded domain, linker 433-473, a folded domain that is moved."""
        out = tmp_path / "two.pdb"
        assert run("rebuild", DNMT3A, "-o", out, "-n", 2, "--seed", 1, "-q") == 0
        models = []
        for records in models_written(out):
            models.append(
                {
                    int(record[22:26]): np.array(
                        [float(record[30:38]), float(record[38:46]), float(record[46:54])]
                    )
                    for record in records
                    if record[12:16].strip() == "CA"
                }
            )
        one, two = models
        source = {residue: ca_position(DNMT3A, residue) for residue in (500, 900)}

        def span(model: dict[int, np.ndarray], lo: int, hi: int) -> float:
            return _distance(model[lo], model[hi])

        # Arranged once: the second folded domain is not where the input had it ...
        assert min(_distance(one[r], source[r]) for r in source) > 10.0
        # ... and is in the same place in both models, to the last digit written.
        assert all(np.array_equal(one[r], two[r]) for r in range(474, 913))
        # A terminal IDR draws its own end-to-end distance.
        assert abs(span(one, 1, 282) - span(two, 1, 282)) > 5.0
        # The linker between the two domains has its span set by them, and another path.
        assert abs(span(one, 433, 473) - span(two, 433, 473)) < 1.0
        assert max(_distance(one[r], two[r]) for r in range(434, 473)) > 5.0

    def test_the_units_help_no_longer_says_experimental_rebuilds_disordered_regions(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        text = self._help("rebuild", capsys)
        assert "rebuilds only the disordered regions" not in text
        assert (
            "'experimental' neither moves nor rebuilds anything that arrived with coordinates, "
            "so it builds only the residues filled in with --fasta or --fill-missing" in text
        )
        # And it does not: DNMT3A has nothing missing, and comes back atom for atom.
        out = tmp_path / "held.pdb"
        assert run("rebuild", DNMT3A, "-o", out, "--units", "experimental", "--seed", 0) == 0
        assert "1 model(s), 0/0 region-model pair(s) rebuilt" in capsys.readouterr().err
        assert all(
            np.array_equal(ca_position(out, residue), ca_position(DNMT3A, residue))
            for residue in (1, 150, 282, 300, 450, 912)
        )

    @pytest.mark.parametrize("command", BUILDERS)
    def test_the_conect_help_is_about_alpha_carbon_only_output(
        self, command: str, capsys: pytest.CaptureFixture[str]
    ) -> None:
        text = self._help(command, capsys)
        assert "without them a rebuilt region renders as disconnected dots" not in text
        assert "CONECT in PDB, _struct_conn in mmCIF" in text
        assert "Not recommended for alpha-carbon-only output (--no-backbone, --ca-only)" in text

    @pytest.mark.parametrize(("suffix", "record"), [(".pdb", "CONECT"), (".cif", "_struct_conn.")])
    def test_no_conect_leaves_out_the_record_the_help_names(
        self, suffix: str, record: str, tmp_path: Path
    ) -> None:
        with_records, without = tmp_path / f"with{suffix}", tmp_path / f"without{suffix}"
        assert run("rebuild", IDR, "-o", with_records, "--seed", 0, "-q") == 0
        assert run("rebuild", IDR, "-o", without, "--seed", 0, "-q", "--no-conect") == 0
        assert record in with_records.read_text()
        assert record not in without.read_text()

    @pytest.mark.parametrize("command", BUILDERS)
    def test_the_mode_help_gives_every_multiplier(
        self, command: str, capsys: pytest.CaptureFixture[str]
    ) -> None:
        from dodo.constants import MODES

        text = self._help(command, capsys)
        listed = ", ".join(f"{name} {factor:g}x" for name, factor in MODES.items())
        assert listed.startswith("super_compact 0.4x, compact 0.7x, normal 1x, predicted 1x")
        assert f"end-to-end distance: {listed} (default: predicted)" in text

    @pytest.mark.parametrize("command", BUILDERS)
    def test_the_cache_help_names_the_command_that_has_cache_structures(
        self, command: str, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """``rebuild`` and ``sequence`` were told to "ask with --cache-structures"; they cannot."""
        text = self._help(command, capsys)
        assert "unless you ask with --cache-structures" not in text
        assert "kept only when that command is given --cache-structures" in text
        assert ("[--cache-structures]" in text) == (command == "fetch")

    def test_the_strategy_help_says_what_auto_does(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        text = self._help("rebuild", capsys)
        assert "auto decides chain by chain" in text
        assert "plddt reads AlphaFold's confidence from the B-factor column" in text
        # Alpha carbons only: auto takes contact, and says so; with side chains it takes density.
        assert run("regions", two_chains(tmp_path / "two.pdb"), "-q") == 0
        assert capsys.readouterr().err.count("strategy auto-selected as contact") == 2
        assert run("regions", DNMT3A, "-q") == 0
        assert "auto-selected" not in capsys.readouterr().err
        for command in ("fetch", "regions", "units"):
            assert "see 'dodo rebuild --help' (default: auto)" in self._help(command, capsys)

    @pytest.mark.parametrize("command", ["regions", "units", "validate", "rebuild"])
    def test_gzipped_input_is_accepted_wherever_the_help_says_so(
        self, command: str, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """The same from ``x.pdb.gz`` as from ``x.pdb``: status, stdout, and what is built."""
        assert "path to a PDB or mmCIF file (.gz accepted)" in self._help(command, capsys)
        packed = tmp_path / "idr.pdb.gz"
        packed.write_bytes(gzip.compress(IDR.read_bytes()))
        answers = []
        for source in (IDR, packed):
            out = tmp_path / f"from_{source.suffix[1:]}.pdb"
            output = ("-o", out, "--seed", 0, "-q") if command == "rebuild" else ()
            status = run(command, source, *output)
            printed = capsys.readouterr().out.replace(source.name, "INPUT")
            answers.append((status, printed, out.read_bytes() if output else b""))
        assert answers[0] == answers[1]
        assert answers[0][1] or answers[0][2], "nothing was printed or written to compare"

    def test_the_top_level_help_lists_every_exit_status(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert usage_error("--help") == 0
        epilog = " ".join(capsys.readouterr().out.split())
        for status in (cli.EXIT_OK, cli.EXIT_ERROR, cli.EXIT_FINDINGS, cli.EXIT_USAGE,
                       cli.EXIT_INTERRUPTED, cli.EXIT_BROKEN_PIPE):  # fmt: skip
            assert re.search(rf"[:;] {status} [a-z]", epilog), status


class TestAddBackboneHelpMatchesBehaviour:
    def _help(self, capsys: pytest.CaptureFixture[str]) -> str:
        assert usage_error("add-backbone", "--help") == 0
        return " ".join(capsys.readouterr().out.split())

    def test_the_topology_is_not_described_as_pdb_only(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        text = self._help(capsys)
        assert "the topology PDB" not in text
        assert "PDB or mmCIF by its extension" in text

    def test_a_topology_named_cif_is_written_as_mmcif(
        self, trace: Path, trajectory: Path, tmp_path: Path
    ) -> None:
        topology = tmp_path / "topology.cif"
        arguments = ("add-backbone", trace, "-t", trajectory, "--frames", "0", "-q")
        assert run(*arguments, "-o", tmp_path / "run.xtc", "--topology-out", topology) == 0
        assert topology.read_text().startswith("data_")
        assert read_structure(topology).n_residues == 60

    def test_negative_frame_selections_are_documented_with_a_form_that_works(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert "Negative values count from the end, so -2: is the last two" in self._help(capsys)

    def test_more_workers_than_frames_start_no_more_than_there_are_frames(
        self,
        five_frames: dict[str, tuple[Path, ...]],
        tmp_path: Path,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        """The help says so; ``-j 64`` over five frames used to be undocumented."""
        assert "never more are started than there are frames" in self._help(capsys)
        arguments = ("add-backbone", *five_frames["pdb"], "-o", tmp_path / "o.pdb")
        assert run(*arguments, "-j", 64) == 0
        assert (
            f"frames built in parallel by {min(64, N_FRAMES)} processes" in capsys.readouterr().err
        )


class TestAddBackboneRefusesBeforeBuilding:
    def test_an_unknown_extension_is_refused(
        self,
        trace: Path,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        built = never_called(monkeypatch, "dodo.construct.ca_trace.rebuild_backbone")
        out = tmp_path / "out.dcd"
        assert run("add-backbone", trace, "-o", out) == 1
        err = capsys.readouterr().err
        assert "`dodo add-backbone` writes PDB" in err
        assert "or an XTC trajectory (.xtc)" in err
        assert not built
        assert not out.exists()

    def test_a_missing_directory_is_refused(
        self,
        trace: Path,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        built = never_called(monkeypatch, "dodo.construct.ca_trace.rebuild_backbone")
        assert run("add-backbone", trace, "-o", tmp_path / "absent" / "out.pdb") == 1
        assert "does not exist" in capsys.readouterr().err
        assert not built

    def test_an_existing_default_topology_is_not_silently_overwritten(
        self,
        trace: Path,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        """``-o run.xtc`` after ``-o run.pdb`` replaced the first run's models with a topology."""
        built = never_called(monkeypatch, "dodo.construct.ca_trace.rebuild_backbone")
        earlier = tmp_path / "run.pdb"
        earlier.write_text("the multi-model PDB of an earlier run\n")
        out = tmp_path / "run.xtc"
        assert run("add-backbone", trace, "-o", out) == 1
        err = capsys.readouterr().err
        assert err.startswith(f"dodo: The topology path {earlier} already exists")
        assert f"To replace it, name it: --topology-out {earlier};" in err
        assert err.count("--topology-out") == 1
        assert "topology_path" not in err
        assert err.count("\n") == 1
        assert earlier.read_text() == "the multi-model PDB of an earlier run\n"
        assert not out.exists()
        assert not built

    def test_a_taken_topology_name_with_a_space_in_it_is_named_as_one_shell_word(
        self,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        """``topology_path='My Drive/run.pdb'`` came through as Python, quotes and keyword."""
        built = never_called(monkeypatch, "dodo.construct.ca_trace.rebuild_backbone")
        directory = tmp_path / "My Drive"
        directory.mkdir()
        chain = regular_chain(directory / "chain.pdb")
        earlier = directory / "run.pdb"
        earlier.write_text("an earlier run\n")
        assert run("add-backbone", chain, "-o", directory / "run.xtc") == 1
        err = capsys.readouterr().err
        assert f"To replace it, name it: --topology-out '{earlier}';" in err
        assert err.count("--topology-out") == 1
        assert "topology_path" not in err
        assert err.count("\n") == 1
        assert not built

    @pytest.mark.parametrize(
        ("arguments", "refusal"),
        [
            (("-o", "out.dcd"), "`dodo add-backbone` writes PDB"),
            (("-o", "out"), "this name has no extension"),
            (("-o", "chain.pdb"), "The output path {0}/chain.pdb is the input structure."),
            (("-o", "taken.xtc"), "The topology path {0}/taken.pdb already exists."),
            (("-o", "out.pdb", "--topology-out", "t.pdb"), "applies only to .xtc output"),
            (("-o", "run.xtc", "--topology-out", "run.xtc"), "is the trajectory path itself"),
            (("-o", "run.xtc", "--topology-out", "t.dcd"), "--topology-out` writes PDB"),
            (
                ("-o", "run.xtc", "--topology-out", "chain.pdb"),
                "The topology path {0}/chain.pdb is the input structure.",
            ),
            (("-o", "absent/out.pdb"), "the directory '{0}/absent' does not exist"),
            (
                ("-o", "run.xtc", "--topology-out", "absent/t.pdb"),
                "the directory '{0}/absent' does not exist",
            ),
            (("-o", "run.xtc.gz"), "DODO does not gzip it"),
        ],
        ids=[
            "unknown extension",
            "no extension",
            "output is the input",
            "default topology is taken",
            "topology beside a non-xtc output",
            "topology is the trajectory",
            "topology named as no structure",
            "topology is the input",
            "missing directory",
            "missing topology directory",
            "gzipped xtc",
        ],
    )
    def test_one_mistake_is_refused_once(
        self,
        arguments: tuple[str, ...],
        refusal: str,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        """The command line checks the output paths and so, now, does the library.

        ``rebuild_backbone`` is given the output so that it can refuse before it builds, which
        makes two places that look at the same paths. Each mistake must still be answered by
        one line, before anything is read, with nothing written and nothing replaced.
        """
        built = never_called(monkeypatch, "dodo.construct.ca_trace.rebuild_backbone")
        chain = regular_chain(tmp_path / "chain.pdb")
        (tmp_path / "taken.pdb").write_text("an earlier run\n")
        before = {path: path.read_bytes() for path in tmp_path.iterdir()}
        words = [word if word.startswith("-") else tmp_path / word for word in arguments]
        assert run("add-backbone", chain, *words) == 1
        err = capsys.readouterr().err
        assert err.startswith("dodo: "), err
        assert err.count("\n") == 1, err
        assert refusal.format(tmp_path) in err
        assert "topology_path" not in err
        assert not built
        assert {path: path.read_bytes() for path in tmp_path.iterdir()} == before

    def test_xtc_output_without_xtclib_is_refused(
        self,
        trace: Path,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        """The dependency was only missed at the write, after every frame had been built."""
        built = never_called(monkeypatch, "dodo.construct.ca_trace.rebuild_backbone")
        monkeypatch.setitem(sys.modules, "xtclib", None)
        assert run("add-backbone", trace, "-o", tmp_path / "run.xtc") == 1
        err = capsys.readouterr().err
        assert "requires xtclib, which is not installed" in err
        assert "pip install xtclib" in err
        assert not built

    def test_a_topology_that_is_not_named_as_a_structure_is_refused(
        self,
        trace: Path,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        """The topology is written by the structure writer, whatever its name claims to be."""
        built = never_called(monkeypatch, "dodo.construct.ca_trace.rebuild_backbone")
        arguments = ("add-backbone", trace, "-o", tmp_path / "run.xtc")
        assert run(*arguments, "--topology-out", tmp_path / "topology.xtc") == 1
        assert run(*arguments, "--topology-out", tmp_path / "topology.txt") == 1
        err = capsys.readouterr().err
        assert err.count("`dodo add-backbone --topology-out` writes PDB") == 2
        assert not built
        assert not list(tmp_path.iterdir())

    def test_a_topology_beside_a_non_xtc_output_is_refused(
        self,
        trace: Path,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        built = never_called(monkeypatch, "dodo.construct.ca_trace.rebuild_backbone")
        arguments = ("add-backbone", trace, "-o", tmp_path / "o.pdb")
        assert run(*arguments, "--topology-out", tmp_path / "t.pdb") == 1
        assert "applies only to .xtc output" in capsys.readouterr().err
        assert not built


class TestCoordinatesAPdbFileCannotHold:
    """Alpha carbons outside PDB's coordinate columns are refused before the build, not after.

    A PDB coordinate is eight characters, so -999.999 to 9999.999 A. The alpha carbons are
    written where the input has them, so a trace outside that range cannot be written as PDB
    whatever is built around it, and that is known as soon as the input is read. It used to be
    found by the writer: a 300-frame trajectory centred at x = -1500 A was built to the end and
    then refused, and with ``-o run.xtc`` it was the topology that was refused.
    """

    FAR = -1500.0
    BUILD = "dodo.construct.ca_trace._build_frames"
    OUTSIDE = "alpha carbon(s) lie outside the range a PDB file's coordinate columns can hold"

    @pytest.fixture
    def far(self, tmp_path: Path) -> Path:
        """Write three models of the regular chain 1500 A down the x axis, as mmCIF.

        mmCIF because nothing else can hold them. Frame k is frame 0 moved k A along x.
        """
        inputs = tmp_path / "in"
        inputs.mkdir()
        base = read_structure(regular_chain(inputs / "near.pdb"))
        models = []
        for k in range(3):
            model = base.copy()
            model.xyz[:, 0] += self.FAR + k
            models.append(model)
        write_structure(models, inputs / "far.cif")
        return inputs / "far.cif"

    @pytest.fixture
    def out(self, tmp_path: Path) -> Path:
        """Return an empty directory, so "nothing was written" is "it is still empty"."""
        directory = tmp_path / "out"
        directory.mkdir()
        return directory

    def test_a_pdb_output_is_refused_before_any_frame_is_built(
        self,
        far: Path,
        out: Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        builds = counted(monkeypatch, self.BUILD)
        assert run("add-backbone", far, "-o", out / "far.pdb", "-j", 1) == 1
        err = capsys.readouterr().err
        assert err.startswith(f"dodo: 36 {self.OUTSIDE}"), err  # 3 models of 12
        assert f"so {out / 'far.pdb'} cannot be written as PDB. Nothing was built." in err
        assert "Write to an mmCIF name instead (NAME.cif)" in err
        assert err.count("\n") == 1, err
        assert builds == []
        assert list(out.iterdir()) == []

    def test_an_xtc_output_is_refused_before_any_frame_is_built(
        self,
        far: Path,
        out: Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        """The trajectory could be written; its topology, a PDB by default, could not."""
        pytest.importorskip("xtclib")
        builds = counted(monkeypatch, self.BUILD)
        assert run("add-backbone", far, "-o", out / "far.xtc", "-j", 1) == 1
        err = capsys.readouterr().err
        assert err.startswith(f"dodo: 12 {self.OUTSIDE}"), err  # the topology is one model
        assert (
            f"so the topology {out / 'far.pdb'} cannot be written as PDB, and {out / 'far.xtc'} "
            f"would be a trajectory with no topology. Nothing was built." in err
        )
        assert "Give the topology an mmCIF name" in err
        assert "with --topology-out NAME.cif," in err
        assert err.count("--topology-out") == 1
        assert "topology_path" not in err
        assert err.count("\n") == 1, err
        assert builds == []
        assert list(out.iterdir()) == []  # no trajectory left without a topology

    def test_an_mmcif_output_holds_what_pdb_could_not(
        self, far: Path, out: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The same input, the way out the refusal names -- and the spy does see a build."""
        from dodo.io.ensemble import read_ensemble

        builds = counted(monkeypatch, self.BUILD)
        assert run("add-backbone", far, "-o", out / "far.cif", "-q", "-j", 1) == 0
        assert builds == [self.BUILD]
        written = read_ensemble(out / "far.cif")
        assert written.xyz.shape == (3, 48, 3)
        first_ca = written.xyz[:, written.topology.ca_indices[0], 0]
        np.testing.assert_allclose(first_ca, ORIGIN_X + self.FAR + np.arange(3), atol=2e-3)

    def test_an_xtc_output_with_an_mmcif_topology_is_written_whole(
        self, far: Path, out: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """``--topology-out NAME.cif``, as the refusal says."""
        pytest.importorskip("xtclib")
        from dodo.io.xtc import read_xtc

        builds = counted(monkeypatch, self.BUILD)
        arguments = ("add-backbone", far, "-o", out / "far.xtc", "-q", "-j", 1)
        assert run(*arguments, "--topology-out", out / "topology.cif") == 0
        assert builds == [self.BUILD]
        assert sorted(path.name for path in out.iterdir()) == ["far.xtc", "topology.cif"]
        trajectory = read_xtc(out / "far.xtc")
        topology = read_structure(out / "topology.cif")
        assert (trajectory.n_frames, trajectory.n_atoms) == (3, topology.n_atoms)
        # XTC keeps 0.001 nm at the default precision: a grid of 0.01 A, so up to 0.005 A off.
        np.testing.assert_allclose(
            trajectory.xyz[:, topology.ca_indices[0], 0],
            ORIGIN_X + self.FAR + np.arange(3),
            atol=0.006,
        )

    def test_a_trace_inside_the_range_is_not_refused(
        self, tmp_path: Path, out: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The check is about the coordinates, not about being given the output's name."""
        builds = counted(monkeypatch, self.BUILD)
        chain = regular_chain(tmp_path / "near.pdb")
        assert run("add-backbone", chain, "-o", out / "near.pdb", "-q") == 0
        assert builds == [self.BUILD]
        assert len(atom_names_by_residue(out / "near.pdb")) == 12


# ---------------------------------------------------------------------------
# fetch, against a canned transport
# ---------------------------------------------------------------------------


class _Response:
    """What ``urlopen`` returns, reduced to what ``dodo.io.fetch`` reads from it."""

    def __init__(self, body: bytes) -> None:
        self._buffer = io.BytesIO(body)
        self._length = len(body)
        self.status = 200

    @property
    def headers(self) -> email.message.Message:
        message = email.message.Message()
        message["Content-Length"] = str(self._length)
        return message

    def read(self, size: int | None = None) -> bytes:
        return self._buffer.read() if size is None else self._buffer.read(size)

    def __enter__(self) -> _Response:
        return self

    def __exit__(self, *exc_info: object) -> None:
        self._buffer.close()


@pytest.fixture
def afdb(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> Iterator[list[str]]:
    """Serve one AlphaFold DB entry from memory, and give the run a cache of its own.

    The model served is the 60-residue IDR fixture under the name AFDB would give P04637, so
    the rebuild that follows the download is real and fast. Yields the URLs requested.
    """
    from dodo.io import fetch

    entry = "AF-P04637-F1"
    prediction = [
        {
            "entryId": entry,
            "uniprotAccession": "P04637",
            "uniprotId": "P53_HUMAN",
            "uniprotStart": 1,
            "uniprotEnd": 60,
            "uniprotSequence": "M" * 60,
            "sequence": "M" * 60,
            "pdbUrl": f"https://alphafold.ebi.ac.uk/files/{entry}-model_v6.pdb",
            "cifUrl": f"https://alphafold.ebi.ac.uk/files/{entry}-model_v6.cif",
            "latestVersion": 6,
        }
    ]
    requested: list[str] = []

    def urlopen(request: Any, timeout: float) -> _Response:
        url = str(request.full_url)
        requested.append(url)
        if "/api/prediction/P04637" in url:
            return _Response(json.dumps(prediction).encode())
        if url.endswith(f"{entry}-model_v6.pdb"):
            return _Response(IDR.read_bytes())
        raise AssertionError(f"the test made an unrouted request to {url}")

    monkeypatch.setattr(fetch, "_urlopen", urlopen)
    monkeypatch.setenv("DODO_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.delenv("DODO_NO_CACHE", raising=False)
    yield requested


def _cached_structures(tmp_path: Path) -> list[Path]:
    return sorted((tmp_path / "cache").rglob("AF-*"))


class TestFetch:
    def test_downloads_rebuilds_and_keeps_nothing_by_default(
        self, afdb: list[str], tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        out = tmp_path / "p53.pdb"
        assert run("fetch", "P04637", "-o", out, "--seed", 0) == 0
        err = capsys.readouterr().err
        assert len(atom_names_by_residue(out)) == 60
        assert [url.rsplit("/", 1)[-1] for url in afdb] == ["P04637", "AF-P04637-F1-model_v6.pdb"]
        using = next(line for line in err.splitlines() if line.startswith("using "))
        assert using.endswith("AF-P04637-F1-model_v6.pdb (not cached)")
        downloaded = Path(using.removeprefix("using ").removesuffix(" (not cached)"))
        assert not downloaded.exists(), "the temporary download was left behind"
        assert not downloaded.parent.exists(), "the temporary directory was left behind"
        assert _cached_structures(tmp_path) == []
        assert f"wrote {out}" in err

    def test_cache_structures_keeps_the_download_and_reuses_it(
        self, afdb: list[str], tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        out = tmp_path / "p53.pdb"
        assert run("fetch", "P04637", "-o", out, "--seed", 0, "-q", "--cache-structures") == 0
        kept = _cached_structures(tmp_path)
        assert [path.name for path in kept] == ["AF-P04637-F1-model_v6.pdb"]
        assert capsys.readouterr().err.strip() == f"using {kept[0]}"
        downloads = sum(url.endswith(".pdb") for url in afdb)
        assert run("fetch", "P04637", "-o", out, "--seed", 0, "-q", "--cache-structures") == 0
        assert sum(url.endswith(".pdb") for url in afdb) == downloads, "the model was fetched twice"

    def test_no_cache_overrides_cache_structures(
        self, afdb: list[str], tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        flags = ("--cache-structures", "--no-cache")
        assert run("fetch", "P04637", "-o", tmp_path / "o.pdb", "--seed", 0, "-q", *flags) == 0
        assert "(not cached)" in capsys.readouterr().err
        assert list((tmp_path / "cache").rglob("*")) == [] or not _cached_structures(tmp_path)
        assert not list((tmp_path / "cache").rglob("predictions-*.json"))

    def test_a_differently_cased_accession_is_resolved_and_said_so(
        self, afdb: list[str], tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("fetch", "p04637", "-o", tmp_path / "o.pdb", "--seed", 0, "-q") == 0
        assert capsys.readouterr().err.splitlines()[0] == "resolved 'p04637' to P04637"

    def test_strategy_and_writer_flags_are_passed_through(
        self, afdb: list[str], tmp_path: Path
    ) -> None:
        out = tmp_path / "o.pdb"
        flags = ("-s", "contact", "--no-backbone", "--no-conect", "-n", 2, "-m", "compact")
        assert run("fetch", "P04637", "-o", out, "--seed", 0, "-q", *flags) == 0
        text = out.read_text()
        assert sum(line.startswith("MODEL") for line in text.splitlines()) == 2
        assert "CONECT" not in text
        assert all(atoms == {"CA"} for atoms in atom_names_by_residue(out).values())

    def test_a_bad_output_is_refused_before_any_request_is_made(
        self, afdb: list[str], tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("fetch", "P04637", "-o", tmp_path / "o.xtc") == 1
        assert run("fetch", "P04637", "-o", tmp_path / "absent" / "o.pdb") == 1
        err = capsys.readouterr().err
        assert "`dodo fetch` writes PDB" in err
        assert "does not exist" in err
        assert afdb == []

    def test_an_unreachable_service_is_a_clean_error(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        import urllib.error

        from dodo.io import fetch

        def refuse(request: Any, timeout: float) -> _Response:
            raise urllib.error.URLError("connection refused")

        monkeypatch.setattr(fetch, "_urlopen", refuse)
        monkeypatch.setenv("DODO_CACHE_DIR", str(tmp_path / "cache"))
        assert run("fetch", "P04637", "-o", tmp_path / "o.pdb") == 1
        err = capsys.readouterr().err
        assert err.startswith("dodo: Could not reach")
        assert "Traceback" not in err


# ---------------------------------------------------------------------------
# --no-cache, and the cache the tests themselves use
# ---------------------------------------------------------------------------


class TestNoCache:
    def test_no_cache_is_in_force_during_the_build_and_gone_after_it(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """``main`` is called in-process too, and a flag must not outlive the run it was given."""
        from dodo.construct import pipeline

        during: list[str | None] = []
        real = pipeline.build_from_sequence

        def spy(*args: Any, **kwargs: Any) -> Any:
            during.append(os.environ.get("DODO_NO_CACHE"))
            return real(*args, **kwargs)

        monkeypatch.setattr(pipeline, "build_from_sequence", spy)
        monkeypatch.delenv("DODO_NO_CACHE", raising=False)
        assert run("sequence", SEQUENCE, "-o", tmp_path / "o.pdb", "--no-cache", "-q") == 0
        assert during == ["1"]
        assert "DODO_NO_CACHE" not in os.environ

    def test_a_value_the_user_exported_is_put_back(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setenv("DODO_NO_CACHE", "0")
        assert run("sequence", SEQUENCE, "-o", tmp_path / "o.pdb", "--no-cache", "-q") == 0
        assert os.environ["DODO_NO_CACHE"] == "0"

    def test_no_cache_writes_no_prediction_cache(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setenv("DODO_CACHE_DIR", str(tmp_path / "cache"))
        monkeypatch.delenv("DODO_NO_CACHE", raising=False)
        assert run("sequence", SEQUENCE, "-o", tmp_path / "o.pdb", "--no-cache", "-q") == 0
        assert not list((tmp_path / "cache").rglob("predictions-*.json"))

    @pytest.mark.parametrize(
        "arguments",
        [
            ("regions", "x.pdb"),
            ("units", "x.pdb"),
            ("validate", "x.pdb"),
            ("add-backbone", "x.pdb", "-o", "y.pdb"),
        ],
        ids=["regions", "units", "validate", "add-backbone"],
    )
    def test_commands_that_never_predict_do_not_take_the_flag(
        self, arguments: tuple[str, ...], capsys: pytest.CaptureFixture[str]
    ) -> None:
        """A flag that would do nothing is refused rather than accepted."""
        with pytest.raises(SystemExit):
            run(*arguments, "--no-cache")
        assert "unrecognized arguments: --no-cache" in capsys.readouterr().err


class TestTheSuiteKeepsOutOfTheRealCache:
    """``tests/conftest.py`` points ``DODO_CACHE_DIR`` somewhere disposable for the whole run.

    Without it every prediction a test triggers is read from, and written to, the cache of
    whoever is running the tests.
    """

    def test_the_cache_directory_is_redirected(self) -> None:
        assert os.environ.get("DODO_CACHE_DIR"), "DODO_CACHE_DIR is not set for the test run"

    def test_dodo_resolves_its_cache_inside_the_redirect(self) -> None:
        from dodo.io import default_cache_dir

        redirect = Path(os.environ["DODO_CACHE_DIR"]).expanduser()
        assert redirect in default_cache_dir().parents

    def test_the_redirect_is_not_the_per_user_default(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        from dodo.io import default_cache_dir

        redirected = default_cache_dir()
        monkeypatch.delenv("DODO_CACHE_DIR")
        assert default_cache_dir() != redirected


# ---------------------------------------------------------------------------
# Two streams, one terminal
# ---------------------------------------------------------------------------


def _merged(*arguments: object) -> subprocess.CompletedProcess[str]:
    """Run the command line in a subprocess with stdout and stderr on the same pipe."""
    return subprocess.run(
        [sys.executable, "-m", "dodo.cli", *(str(a) for a in arguments)],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
        timeout=120,
    )


class TestNotesStayWithTheLinesTheyDescribe:
    """``2>&1`` is documented to keep each note under its chain.

    It did not: stdout is block-buffered when it is a pipe or a file, stderr never is, so every
    note arrived first and every region line after them, with nothing to say which chain a note
    was about. Only a real pipe shows this -- in-process, pytest captures the two streams
    separately -- so these run the command in a subprocess.
    """

    def test_each_chains_notes_follow_that_chains_line(self, tmp_path: Path) -> None:
        # Two alpha-carbon-only chains: each one is guaranteed two notes by construction (the
        # strategy was auto-selected, and a straight line has no folded domain).
        pdb = two_chains(tmp_path / "two.pdb")
        result = _merged("regions", pdb)
        assert result.returncode == 0, result.stdout
        lines = result.stdout.splitlines()
        assert [line for line in lines if not line.startswith("  note: ")] == [
            "chain A: IDR 1-8",
            "chain B: IDR 1-8",
        ]
        assert lines[0] == "chain A: IDR 1-8"
        assert lines[3] == "chain B: IDR 1-8"
        assert len(lines) == 6
        assert all(line.startswith("  note: ") for line in (*lines[1:3], *lines[4:6]))

    def test_the_merged_stream_is_what_the_library_would_print_in_order(
        self, tmp_path: Path
    ) -> None:
        from dodo.regions import assign_regions

        pdb = two_chains(tmp_path / "two.pdb")
        structure = read_structure(pdb)
        expected = [f"note: {note}" for note in structure.notes]
        for assignment in assign_regions(structure):
            expected.append(assignment.describe())
            expected += [f"  note: {note}" for note in assignment.notes]
        assert _merged("regions", pdb).stdout.splitlines() == expected

    def test_a_validate_note_comes_after_the_findings_it_is_about(self, tmp_path: Path) -> None:
        cif = tmp_path / "clean.cif"
        write_structure(read_structure(ca_chain(tmp_path / "clean.pdb")), cif)
        lines = [line for line in _merged("validate", cif).stdout.splitlines() if line]
        assert lines[0] == "valid: 0 bond, 0 clash"
        assert lines[1].startswith("note: clean.cif is mmCIF, which has no CONECT records")
        assert len(lines) == 2


class TestAReaderThatGoesAway:
    @pytest.mark.skipif(sys.platform == "win32", reason="POSIX pipe semantics (EPIPE)")
    def test_a_closed_pipe_ends_the_command_quietly(self, tmp_path: Path) -> None:
        """``dodo regions x.pdb --scores | head -1`` printed a traceback and exited 120."""
        records = []
        for i in range(9000):  # ~120 kB of score lines, more than any pipe buffer holds
            x, y, z = (i % 30) * 3.81, ((i // 30) % 30) * 3.81, (i // 900) * 3.81
            records.append(
                f"ATOM  {i + 1:>5}  CA  ALA A{i + 1:>4}    {x:>8.3f}{y:>8.3f}{z:>8.3f}"
                f"  1.00 50.00           C"
            )
        pdb = tmp_path / "long.pdb"
        pdb.write_text("\n".join(records) + "\nEND\n")

        process = subprocess.Popen(
            [sys.executable, "-m", "dodo.cli", "regions", str(pdb), "--scores", "-q"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        assert process.stdout is not None and process.stderr is not None
        first = process.stdout.readline()
        process.stdout.close()  # what `head -1` does once it has its line
        errors = process.stderr.read().decode()
        process.stderr.close()
        assert process.wait(timeout=120) == cli.EXIT_BROKEN_PIPE == 141
        assert first.startswith(b"chain A:")
        # Notes about the structure may legitimately have reached stderr before the reader
        # left. What must not be there is Python's account of the pipe closing.
        for unwanted in ("Traceback", "BrokenPipeError", "Exception ignored", "internal error"):
            assert unwanted not in errors, f"the command was not quiet:\n{errors}"

    def test_an_interrupt_exits_130_with_one_line(
        self, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        def interrupted(*args: object, **kwargs: object) -> object:
            raise KeyboardInterrupt

        monkeypatch.setattr("dodo.io.read_structure", interrupted)
        assert run("regions", IDR, "-q") == 130
        assert capsys.readouterr() == ("", "dodo: interrupted\n")


#: ``python -c`` source: the command line, with the structure writer held back until the test
#: writes a line to stdin. That is the one thing the test has to control. The line that follows
#: the write ("wrote ...") must go to a pipe the test has ALREADY closed, and left to itself a
#: small structure is written before the test has had the chance to close anything.
_WRITE_WHEN_TOLD = textwrap.dedent(
    """
    import sys

    import dodo.io

    real = dodo.io.write_structure


    def write_when_told(*args, **kwargs):
        sys.stdin.readline()
        return real(*args, **kwargs)


    dodo.io.write_structure = write_when_told
    from dodo.cli import main

    raise SystemExit(main())
    """
)


def _command_line(*arguments: object) -> list[str]:
    return [sys.executable, "-m", "dodo.cli", *(str(argument) for argument in arguments)]


def _with_no_reader(
    stream: str, *arguments: object, command: Sequence[str] | None = None
) -> subprocess.CompletedProcess[bytes]:
    """Run the command line with ``stream`` on a pipe whose reading end is already closed.

    Every write to it fails with ``EPIPE`` from the first, which is what the rest of a run sees
    after ``| head`` has exited. The other two streams are captured.
    """
    assert stream in ("stdout", "stderr")
    read_end, write_end = os.pipe()
    os.close(read_end)
    try:
        return subprocess.run(
            command or _command_line(*arguments),
            check=False,
            timeout=120,
            stdout=write_end if stream == "stdout" else subprocess.PIPE,
            stderr=write_end if stream == "stderr" else subprocess.PIPE,
        )
    finally:
        os.close(write_end)


class _NobodyReading:
    """Stand-in for a stderr whose reader has gone: every write fails, and is counted."""

    def __init__(self) -> None:
        self.attempts = 0

    def write(self, text: str) -> int:
        self.attempts += 1
        raise BrokenPipeError(32, "Broken pipe")

    def flush(self) -> None:
        raise BrokenPipeError(32, "Broken pipe")

    def isatty(self) -> bool:
        return False


class TestAReaderOfStderrThatGoesAway:
    """Nobody listening to the commentary is not a reason to stop, or to fail.

    ``dodo rebuild x.pdb -o y.pdb 2>&1 | head -3`` exited 120. The summary goes to stderr,
    ``head`` closes the pipe after three lines, and the next line printed raised
    ``BrokenPipeError`` -- which the handler for it answered by printing an error to the same
    dead pipe, so the command ended in a traceback nobody could see. Whether the structure had
    been written by then depended on where in the summary the reader happened to leave.

    Now stderr losing its reader changes nothing about what the command does: it stops talking,
    finishes, writes the output byte for byte as it would have, and reports 141 where it would
    have reported 0. With stderr itself gone there is nothing to read a traceback or an
    "Exception ignored" from; what shows that neither happened is the status, which Python
    makes 1 for the first and 120 for the second.
    """

    posix = pytest.mark.skipif(sys.platform == "win32", reason="POSIX pipe semantics (EPIPE)")

    @staticmethod
    def _build(command: str, trace: Path, out: Path) -> tuple[str, ...]:
        """Return a small build for ``command`` that writes ``out`` and is the same every run."""
        if command == "sequence":
            return ("sequence", SEQUENCE, "-o", str(out), "--seed", "0")
        if command == "rebuild":
            return ("rebuild", str(IDR), "-o", str(out), "--seed", "0")
        return ("add-backbone", str(trace), "-o", str(out), "-j", "1")

    @posix
    @pytest.mark.parametrize("command", ["rebuild", "add-backbone"])
    def test_a_reader_who_leaves_during_the_summary_still_gets_the_structure(
        self, command: str, trace: Path, tmp_path: Path
    ) -> None:
        """``| head -1``: one line read, the pipe closed, and only then the structure written."""
        expected, out = tmp_path / "expected.pdb", tmp_path / "out.pdb"
        assert run(*self._build(command, trace, expected), "-q") == 0

        process = subprocess.Popen(
            [sys.executable, "-c", _WRITE_WHEN_TOLD, *self._build(command, trace, out)],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        assert process.stdin is not None
        assert process.stdout is not None
        assert process.stderr is not None
        first = process.stderr.readline()  # the summary has begun, so the build is over
        process.stderr.close()  # what `head -1` does once it has its line
        process.stdin.write(b"now\n")  # ... and the structure is written after that
        process.stdin.close()
        printed = process.stdout.read()
        process.stdout.close()
        assert process.wait(timeout=120) == cli.EXIT_BROKEN_PIPE == 141
        assert first.startswith(b"1 model(s), ")
        assert printed == b""
        assert out.read_bytes() == expected.read_bytes()

    @posix
    @pytest.mark.parametrize("command", ["rebuild", "sequence", "add-backbone"])
    def test_a_stderr_nobody_ever_read_does_not_stop_the_structure_being_written(
        self, command: str, trace: Path, tmp_path: Path
    ) -> None:
        """The reader gone before the first word: the case where nothing had been written yet."""
        expected, out = tmp_path / "expected.pdb", tmp_path / "out.pdb"
        assert run(*self._build(command, trace, expected), "-q") == 0
        result = _with_no_reader("stderr", *self._build(command, trace, out))
        assert result.returncode == 141
        assert result.stdout == b""
        assert out.read_bytes() == expected.read_bytes()

    @posix
    def test_results_on_stdout_are_complete_when_stderr_has_no_reader(
        self, rebuilt_dnmt3a: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """Losing the notes loses nothing else, and a status that says more than 141 is kept."""
        cases = [
            (("regions", two_chains(tmp_path / "two.pdb")), 0, 141),
            (("units", DNMT3A), 0, 141),
            (("validate", rebuilt_dnmt3a), 2, 2),
        ]
        for arguments, with_a_reader, without_one in cases:
            capsys.readouterr()
            assert run(*arguments) == with_a_reader
            heard = capsys.readouterr()
            assert heard.err, f"{arguments[0]}: the case needs something on stderr to lose"
            result = _with_no_reader("stderr", *arguments)
            assert result.returncode == without_one, arguments[0]
            assert result.stdout.decode() == heard.out

    @posix
    def test_an_error_and_a_usage_error_keep_their_own_status(self, tmp_path: Path) -> None:
        """1 and 64 say what went wrong; 141 would say only that nobody was told."""
        missing = _with_no_reader("stderr", "rebuild", tmp_path / "absent.pdb", "-o", "o.pdb")
        assert missing.returncode == 1
        assert _with_no_reader("stderr", "rebuild").returncode == 64  # was 120

    @posix
    @pytest.mark.parametrize(
        "arguments", [("rebuild", "--help"), ("--version",), ()], ids=["help", "version", "bare"]
    )
    def test_help_and_version_to_a_closed_stdout_end_quietly(
        self, arguments: tuple[str, ...]
    ) -> None:
        """Printed before any handler was in place: 'Exception ignored ... BrokenPipeError', 120."""
        result = _with_no_reader("stdout", *arguments)
        assert result.returncode == 141
        assert result.stderr == b""

    @posix
    def test_a_broken_pipe_that_is_not_a_reader_leaving_is_still_a_failure(
        self, tmp_path: Path
    ) -> None:
        """Having lost stderr's reader must not make the next ``BrokenPipeError`` look like one.

        A worker pool's pipe raises the same exception, and a build that died of that has not
        "finished with nobody listening". Here the writer raises it after stderr is gone.
        """
        out = tmp_path / "out.pdb"
        source = _WRITE_WHEN_TOLD.replace(
            "return real(*args, **kwargs)", "raise BrokenPipeError(32, 'a worker went away')"
        ).replace("sys.stdin.readline()", "pass")
        assert "a worker went away" in source
        command = [sys.executable, "-c", source, "sequence", SEQUENCE, "-o", str(out)]
        assert _with_no_reader("stderr", command=command).returncode == 1
        assert not out.exists()

    def test_nothing_more_is_sent_once_the_reader_has_gone(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """In-process, so on every platform: one failed write, then silence, then the file."""
        out, expected = tmp_path / "out.pdb", tmp_path / "expected.pdb"
        assert run("sequence", SEQUENCE, "-o", expected, "--seed", 0, "-q") == 0
        gone = _NobodyReading()
        monkeypatch.setattr(sys, "stderr", gone)
        assert run("sequence", SEQUENCE, "-o", out, "--seed", 0) == 141
        assert gone.attempts == 1
        assert out.read_bytes() == expected.read_bytes()

    def test_an_error_with_nobody_reading_is_still_status_1(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(sys, "stderr", _NobodyReading())
        assert run("rebuild", tmp_path / "absent.pdb", "-o", tmp_path / "out.pdb") == 1

    def test_a_broken_pipe_from_elsewhere_after_stderr_is_lost_is_not_called_a_reader_leaving(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        def worker_went_away(*args: object, **kwargs: object) -> object:
            raise BrokenPipeError(32, "a worker went away")

        monkeypatch.setattr("dodo.io.write_structure", worker_went_away)
        gone = _NobodyReading()
        monkeypatch.setattr(sys, "stderr", gone)
        assert run("sequence", SEQUENCE, "-o", tmp_path / "out.pdb", "--seed", 0) == 1
        assert gone.attempts == 1  # the summary; the error line had nowhere to go

    def test_a_broken_pipe_with_both_readers_there_is_an_internal_error(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        def worker_went_away(*args: object, **kwargs: object) -> object:
            raise BrokenPipeError(32, "a worker went away")

        monkeypatch.setattr("dodo.io.write_structure", worker_went_away)
        assert run("sequence", SEQUENCE, "-o", tmp_path / "out.pdb", "--seed", 0, "-q") == 1
        err = capsys.readouterr().err
        assert err.startswith("dodo: internal error (a bug in DODO): BrokenPipeError")
        assert err.count("\n") == 1


# ---------------------------------------------------------------------------
# Errors DODO did not expect
# ---------------------------------------------------------------------------


class TestInternalErrors:
    """Anything that is not a ``DodoError`` is a bug, and is reported as one, in one line."""

    @pytest.fixture
    def broken(self, monkeypatch: pytest.MonkeyPatch) -> None:
        def explode(*args: object, **kwargs: object) -> object:
            raise ValueError("Invalid amino acid detected:\n  X")

        monkeypatch.setattr("dodo.io.read_structure", explode)

    def test_it_is_one_line_naming_the_exception_and_how_to_see_more(
        self, broken: None, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("regions", IDR, "-q") == 1
        captured = capsys.readouterr()
        assert captured.out == ""
        assert captured.err.count("\n") == 1
        assert captured.err.startswith(
            "dodo: internal error (a bug in DODO): ValueError: Invalid amino acid detected: X."
        )
        assert "--debug" in captured.err
        assert "DODO_DEBUG=1" in captured.err
        assert "Traceback" not in captured.err

    @pytest.mark.parametrize(
        "arguments",
        [("--debug", "regions", str(IDR), "-q"), ("regions", str(IDR), "-q", "--debug")],
        ids=["before the subcommand", "after the subcommand"],
    )
    def test_debug_lets_the_exception_through(
        self, broken: None, arguments: tuple[str, ...]
    ) -> None:
        with pytest.raises(ValueError, match="Invalid amino acid"):
            run(*arguments)

    def test_the_environment_variable_does_the_same(
        self, broken: None, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setenv("DODO_DEBUG", "1")
        with pytest.raises(ValueError, match="Invalid amino acid"):
            run("regions", IDR, "-q")

    @pytest.mark.parametrize("value", ["", "0", "false", "no"])
    def test_the_environment_variable_can_say_no(
        self, broken: None, value: str, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setenv("DODO_DEBUG", value)
        assert run("regions", IDR, "-q") == 1

    def test_debug_does_not_turn_an_expected_error_into_a_traceback(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("--debug", "regions", tmp_path / "absent.pdb") == 1
        err = capsys.readouterr().err
        assert err.startswith("dodo: Could not read")
        assert "internal error" not in err

    def test_debug_is_accepted_by_every_subcommand(self) -> None:
        """After the subcommand, before it, and off by default -- for all seven."""
        parser = cli._build_parser()
        assert set(parser.subcommands) == {
            "rebuild",
            "fetch",
            "sequence",
            "regions",
            "units",
            "validate",
            "add-backbone",
        }
        for command in parser.subcommands:
            needs_output = command in ("rebuild", "fetch", "sequence", "add-backbone")
            arguments = [command, "x", *(["-o", "y.pdb"] if needs_output else [])]
            assert parser.parse_args([*arguments, "--debug"]).debug is True
            assert parser.parse_args(["--debug", *arguments]).debug is True
            assert parser.parse_args(arguments).debug is False


# ---------------------------------------------------------------------------
# Warnings
# ---------------------------------------------------------------------------


class TestWarningsAreNotesNotPythonWarnings:
    """``/path/pipeline.py:1982: UserWarning: ...`` plus a line of source is not for users."""

    @staticmethod
    def _warn_then_build(monkeypatch: pytest.MonkeyPatch, emit: Callable[[], None]) -> None:
        from dodo.construct import pipeline

        real = pipeline.build_from_sequence

        def build(*args: Any, **kwargs: Any) -> Any:
            emit()
            return real(*args, **kwargs)

        monkeypatch.setattr(pipeline, "build_from_sequence", build)

    @staticmethod
    def _dodo_warning() -> None:
        from dodo.engines.walk import UnconstrainedJunctionWarning

        warnings.warn(
            "the junction\n    is unconstrained", UnconstrainedJunctionWarning, stacklevel=1
        )

    def test_a_real_dodo_warning_is_printed_as_a_note(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """Asking for twice the predicted size of a ten-residue chain exceeds what it can span."""
        arguments = ("sequence", "GSGSGSGSGS", "-m", "max_expansion", "-o", tmp_path / "o.pdb")
        assert run(*arguments, "--seed", 0) == 0
        err = capsys.readouterr().err
        notes = [line for line in err.splitlines() if line.startswith("note: The requested")]
        assert len(notes) == 1, err
        assert "95% of the contour length" in notes[0]
        assert "UserWarning" not in err
        assert ".py:" not in err

    def test_quiet_suppresses_dodos_own_warnings(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        arguments = ("sequence", "GSGSGSGSGS", "-m", "max_expansion", "-o", tmp_path / "o.pdb")
        assert run(*arguments, "--seed", 0, "-q") == 0
        assert capsys.readouterr() == ("", "")

    def test_a_warning_of_a_dodo_category_is_a_single_line_note(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        self._warn_then_build(monkeypatch, self._dodo_warning)
        assert run("sequence", SEQUENCE, "-o", tmp_path / "o.pdb", "--seed", 0) == 0
        assert "note: the junction is unconstrained\n" in capsys.readouterr().err

    def test_someone_elses_warning_is_one_line_and_survives_quiet(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """Not DODO's to silence, and still not a file path and a line of source."""

        def emit() -> None:
            warnings.warn("the weights are stale", UserWarning, stacklevel=1)

        self._warn_then_build(monkeypatch, emit)
        assert run("sequence", SEQUENCE, "-o", tmp_path / "o.pdb", "--seed", 0, "-q") == 0
        err = capsys.readouterr().err
        assert err == "warning: the weights are stale (UserWarning raised in test_cli.py)\n"

    def test_the_handler_is_removed_when_the_command_returns(self, tmp_path: Path) -> None:
        before = warnings.showwarning
        assert run("sequence", SEQUENCE, "-o", tmp_path / "o.pdb", "--seed", 0, "-q") == 0
        assert warnings.showwarning is before


# ---------------------------------------------------------------------------
# Python keyword hints, reworded as flags
# ---------------------------------------------------------------------------


class TestKeywordHintsBecomeFlags:
    """Library messages are written for a Python caller; the command line rewords them."""

    @staticmethod
    def _reword(command: str, text: str) -> str:
        return cli._flag_wording(cli._build_parser().subcommands[command])(text)

    @pytest.mark.parametrize(
        ("command", "written", "printed"),
        [
            (
                "rebuild",
                "Pass lock_intra_chain_interfaces=True to hold them too.",
                "Pass --lock-intra-chain-interfaces to hold them too.",
            ),
            (
                "rebuild",
                "Pass lock_intra_chain_interfaces=True (--lock-intra-chain-interfaces on the "
                "command line) to hold them too.",
                "Pass --lock-intra-chain-interfaces to hold them too.",
            ),
            (
                "rebuild",
                "with fasta= (or --fasta) to build them, or pass units='predicted' to re-sample.",
                "with --fasta to build them, or pass --units predicted to re-sample.",
            ),
            (
                "rebuild",
                "or pass units='predicted' (--units predicted) to re-sample its regions.",
                "or pass --units predicted to re-sample its regions.",
            ),
            (
                # An aside naming a DIFFERENT flag is information, not repetition.
                "rebuild",
                "pass fill_missing=True (or --fasta) to build them.",
                "pass --fill-missing (or --fasta) to build them.",
            ),
            (
                "rebuild",
                "units=auto resolved to 'predicted'.",
                "--units auto resolved to 'predicted'.",
            ),
            ("rebuild", "n_models must be at least 1.", "--models must be at least 1."),
            ("rebuild", "use backbone=False or conect=False.", "use --no-backbone or --no-conect."),
            ("rebuild", "backbone=True is the default.", "--backbone is the default."),
            (
                "add-backbone",
                "kept apart (ignore_numbering=False); pass ignore_numbering=True to join them.",
                "kept apart (without --ignore-numbering); pass --ignore-numbering to join them.",
            ),
            ("add-backbone", "or pass workers=1.", "or pass --workers 1."),
            (
                "add-backbone",
                "topology_path applies only to .xtc output; raise break_distance.",
                "--topology-out applies only to .xtc output; raise --break-distance.",
            ),
            (
                "add-backbone",
                "use refine=False for exact bonds.",
                "use --no-refine for exact bonds.",
            ),
            (
                # The aside is the same flag with the value it was named without: it is kept.
                "add-backbone",
                "an mmCIF name, with topology_path= (--topology-out NAME.cif on the command "
                "line), or translate the coordinates.",
                "an mmCIF name, with --topology-out NAME.cif, or translate the coordinates.",
            ),
            (
                "add-backbone",
                "name it: topology_path='run.pdb' (--topology-out run.pdb on the command line); "
                "or name another.",
                "name it: --topology-out run.pdb; or name another.",
            ),
            (
                # A value that is not one shell word keeps its quotes, and is still one flag.
                "add-backbone",
                "name it: topology_path='My Drive/run.pdb' (--topology-out My Drive/run.pdb on "
                "the command line); or name another.",
                "name it: --topology-out 'My Drive/run.pdb'; or name another.",
            ),
        ],
    )
    def test_a_keyword_with_a_flag_is_printed_as_the_flag(
        self, command: str, written: str, printed: str
    ) -> None:
        assert self._reword(command, written) == printed

    @pytest.mark.parametrize(
        ("command", "text"),
        [
            # No flag for it: still true of the Python API, so left exactly as written.
            ("rebuild", "Pass require_all=False to accept a partial result."),
            ("validate", "pass require_reciprocal=True to check a file from another writer."),
            ("rebuild", "seed=None draws from the system."),
            # A flag of a different subcommand is not this one's to offer.
            ("fetch", "units=auto resolved to 'predicted'."),
            ("regions", "pass ignore_numbering=True to bond across them."),
            # Paths are not prose.
            ("rebuild", "Could not read /data/fill_missing.pdb: no such file"),
            ("rebuild", "wrote runs/n_models/units=auto.cif"),
            ("rebuild", "Cannot write 'fill_missing.pdb': the directory does not exist."),
            ("add-backbone", "wrote C:\\\\out\\\\break_distance\\\\ignore_numbering.pdb"),
            # Ordinary words that happen to be option names.
            ("rebuild", "the units of a mode, in models and a seed"),
            # An aside that says something else about the flag is a remark, not a repetition.
            ("add-backbone", "pass --no-refine (--no-refine is implied for one residue) here."),
            ("add-backbone", "--workers 4 (--workers 1 on the command line) was asked for."),
            ("add-backbone", "--frames (--frames 0:10 and --workers 2 on another line) differ."),
        ],
    )
    def test_everything_else_is_left_exactly_as_written(self, command: str, text: str) -> None:
        assert self._reword(command, text) == text

    def test_a_rebuild_summary_does_not_tell_cli_users_to_pass_python_keywords(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert run("rebuild", DNMT3A, "-o", tmp_path / "o.pdb", "--seed", 3) == 0
        err = capsys.readouterr().err
        assert "lock_intra_chain_interfaces" not in err
        assert "units=" not in err
        assert "--units auto resolved to 'predicted'" in err

    def test_a_units_preview_does_not_either(self, capsys: pytest.CaptureFixture[str]) -> None:
        assert run("units", DNMT3A, "-q") == 0
        captured = capsys.readouterr()
        assert "lock_intra_chain_interfaces" not in captured.out + captured.err
        assert "--lock-intra-chain-interfaces" in captured.out

    def test_an_error_message_is_reworded_too(
        self, trace: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        arguments = ("add-backbone", trace, "-o", tmp_path / "o.pdb")
        assert run(*arguments, "--topology-out", tmp_path / "t.pdb", "-q") == 1
        err = capsys.readouterr().err
        assert err.startswith("dodo: --topology-out applies only to .xtc output")
        assert "topology_path" not in err
