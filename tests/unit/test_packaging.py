"""Tests that the distribution actually contains the package.

These exist because DODO shipped a broken distribution for months without anyone
noticing. Two independent causes, both silent, both leaving ``pip install .`` exiting 0:

1. ``dodo/backend/`` had no ``__init__.py``, and setuptools' ``packages.find`` with
   ``namespaces = false`` therefore skipped it -- excluding 3,410 of the package's
   3,848 lines from every wheel and sdist. The published wheel was 12.7 KB.
2. During the rewrite, a subpackage named ``build`` was silently excluded because the
   repository's ``.gitignore`` contains ``build/`` (the standard pattern for the build
   artifact directory) and hatchling honours gitignore. Same outcome, different cause.

The lesson is that "the package imports in my checkout" proves nothing about what
users receive, so the invariant has to be asserted against a built artifact.

The two tests that build a wheel are marked ``network`` as well as ``slow``. ``python -m build``
creates an isolated environment and downloads the build backend into it, and installing the
result downloads every runtime dependency, sparrow from GitHub included -- so offline they
cannot pass, and ``-m "not network"`` is the documented way to run this suite offline. They also
regenerate ``src/dodo/_version.py`` as a side effect of the build, which is why that file must
be ignored by git (see ``test_the_generated_version_file_is_ignored_by_git``).
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SRC_ROOT = REPO_ROOT / "src" / "dodo"
PYPROJECT = REPO_ROOT / "pyproject.toml"

#: Data the package reads at run time, by the name it has inside a wheel. The walk engine loads
#: its closure tables at the first region that has to close, not at import, so a wheel without
#: them installs, imports, passes an import test, and fails in the middle of somebody's rebuild.
RUNTIME_DATA_FILES = ("dodo/engines/closure_tables.npz",)

#: The marker that tells type checkers the package is typed: not Python, not data, but shipped.
TYPE_MARKER = "dodo/py.typed"


def _source_subpackages() -> set[str]:
    """Every subpackage present in the source tree, as dotted names."""
    return {
        f"dodo.{path.parent.relative_to(SRC_ROOT).as_posix().replace('/', '.')}"
        for path in SRC_ROOT.rglob("__init__.py")
        if path.parent != SRC_ROOT
    }


def test_source_tree_has_subpackages() -> None:
    """Sanity check on the test itself: the source tree must have subpackages to find.

    Without this, a refactor that flattened the layout would make the wheel test
    vacuously pass.
    """
    assert _source_subpackages(), "found no subpackages under src/dodo/"


def test_every_source_module_is_importable() -> None:
    """Every module in the source tree imports without error.

    Catches the v1 failure directly: ``dodo/build.py`` imported six modules that had
    been deleted, so ``import dodo`` raised, and nothing in CI noticed because CI was
    disabled.
    """
    import importlib

    failures: list[str] = []
    for path in sorted(SRC_ROOT.rglob("*.py")):
        rel = path.relative_to(SRC_ROOT)
        parts = list(rel.parts)
        if parts[-1] == "__init__.py":
            parts.pop()
        else:
            parts[-1] = parts[-1].removesuffix(".py")
        name = ".".join(["dodo", *parts]) if parts else "dodo"
        try:
            importlib.import_module(name)
        except Exception as exc:
            failures.append(f"{name}: {type(exc).__name__}: {exc}")

    assert not failures, "modules failed to import:\n  " + "\n  ".join(failures)


@pytest.mark.network
@pytest.mark.slow
def test_wheel_contains_every_subpackage(tmp_path: Path) -> None:
    """A built wheel contains every subpackage found in the source tree.

    This is the test whose absence let a 12.7 KB engine-less wheel ship.
    """
    # A real guard, unlike the `except FileNotFoundError` this replaces. That could never fire:
    # the subprocess is `sys.executable -m build`, and sys.executable always exists, so a missing
    # backend exits 1 and raises CalledProcessError -- a FAILURE, not the intended skip. It went
    # unnoticed because developer machines have `build`; CI installs only `.[test]`, which did
    # not, so every matrix leg would have gone red. `build` is now pinned in that extra too.
    pytest.importorskip("build")
    try:
        subprocess.run(
            [sys.executable, "-m", "build", "--wheel", "--outdir", str(tmp_path)],
            cwd=REPO_ROOT,
            check=True,
            capture_output=True,
            text=True,
        )
    except subprocess.CalledProcessError as exc:  # pragma: no cover
        pytest.fail(f"wheel build failed:\n{exc.stdout}\n{exc.stderr}")

    wheels = list(tmp_path.glob("*.whl"))
    assert len(wheels) == 1, f"expected exactly one wheel, got {wheels}"

    with zipfile.ZipFile(wheels[0]) as archive:
        names = archive.namelist()

    packaged = {
        name.rsplit("/", 1)[0].replace("/", ".") for name in names if name.endswith("__init__.py")
    }
    missing = _source_subpackages() - packaged
    assert not missing, (
        f"these subpackages exist in src/ but are absent from the wheel: "
        f"{sorted(missing)}. A likely cause is a .gitignore pattern matching the "
        f"directory name -- hatchling honours gitignore, so a subpackage named e.g. "
        f"'build' or 'dist' disappears silently."
    )

    # The type marker has to ship or downstream type checking silently does nothing.
    assert TYPE_MARKER in names, "py.typed is missing from the wheel"

    # Data files are the same failure one step later: nothing imports them, so nothing notices.
    assert "dodo/engines/closure_tables.npz" in names, (
        "the walk engine's closure tables are missing from the wheel; it would import and then "
        "fail at the first region that has to close"
    )
    absent = sorted(set(RUNTIME_DATA_FILES) - set(names))
    assert not absent, f"data files the package loads at run time are not in the wheel: {absent}"


@pytest.mark.network
@pytest.mark.slow
def test_wheel_installs_and_imports(tmp_path: Path) -> None:
    """A built wheel installs into a clean environment and imports.

    The end-to-end invariant that no amount of source-tree testing can establish: this
    is what a user actually gets.
    """
    pytest.importorskip("build")
    subprocess.run(
        [sys.executable, "-m", "build", "--wheel", "--outdir", str(tmp_path / "dist")],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )

    venv = tmp_path / "venv"
    subprocess.run([sys.executable, "-m", "venv", str(venv)], check=True, capture_output=True)
    python = venv / ("Scripts" if sys.platform == "win32" else "bin") / "python"
    wheel = next((tmp_path / "dist").glob("*.whl"))

    subprocess.run(
        [str(python), "-m", "pip", "install", "--quiet", str(wheel)],
        check=True,
        capture_output=True,
        text=True,
    )
    # ``-I``: isolated, so PYTHONPATH and the working directory are not on the path. Without
    # it a caller with PYTHONPATH pointing at a source tree imports THAT, and this test either
    # fails for no fault of the wheel or -- worse -- says nothing about the wheel at all.
    result = subprocess.run(
        [
            str(python),
            "-I",
            "-c",
            "import dodo; from dodo.structure import Structure; print(dodo.__version__)",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    assert result.stdout.strip(), "importing the installed package produced no version"

    # Importing proves nothing about data that is loaded later. The closure tables are read at
    # the first region that has to close, so they are loaded here, from the installed copy.
    loaded = subprocess.run(
        [str(python), "-I", "-c", LOAD_CLOSURE_TABLES],
        check=False,
        capture_output=True,
        text=True,
    )
    assert loaded.returncode == 0, (
        f"the installed wheel cannot load its closure tables:\n{loaded.stdout}\n{loaded.stderr}"
    )
    assert "site-packages" in loaded.stdout, (
        f"the closure tables were loaded from {loaded.stdout.strip()!r}, not the installed wheel"
    )


#: What a user's first closing region does, reduced to the load: prints the file it read.
LOAD_CLOSURE_TABLES = (
    "from dodo.engines.closure import TABLE_FILE, tables; tables(); print(TABLE_FILE)"
)


def test_the_closure_tables_load_from_this_checkout() -> None:
    """The command the wheel test runs in a clean environment works, and names a real file.

    Run here against the source tree, where it can be run without a network: it pins the names
    the installed-wheel check depends on, so that check cannot fail for a renamed function.
    """
    result = subprocess.run(
        [sys.executable, "-c", LOAD_CLOSURE_TABLES],
        check=False,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    loaded_from = Path(result.stdout.strip())
    assert loaded_from.is_file()
    assert loaded_from.name == Path(RUNTIME_DATA_FILES[0]).name


def _ignored_by_git(git: str, paths: list[str]) -> set[str]:
    """Return those of ``paths`` an ignore rule matches, tracked or not (``--no-index``).

    One call for all of them: ``-z`` takes and gives NUL-separated names, so none is quoted.
    """
    result = subprocess.run(
        [git, "check-ignore", "--no-index", "--stdin", "-z"],
        input="".join(f"{path}\0" for path in paths),
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode in (0, 1), f"git check-ignore failed: {result.stderr.strip()}"
    return {name for name in result.stdout.split("\0") if name}


def test_every_data_file_in_the_package_is_one_the_wheel_test_looks_for() -> None:
    """Whatever is in the package and is not Python is on the list the wheel is checked against.

    Three ways a data file goes missing from a wheel, none of which any import notices, and
    this catches each without building one:

    * it is deleted or renamed, and the list still names the old file;
    * an ignore rule comes to match it -- ``*.npz`` is a common one -- and hatchling, which
      honours ``.gitignore``, leaves it out, exactly as it once left out a subpackage named
      ``build``;
    * a new one is added and nobody lists it, so the wheel test never looks for it.
    """
    git = shutil.which("git")
    if git is None or not (REPO_ROOT / ".git").exists():
        pytest.skip("not a git checkout, so there are no ignore rules to ask about")
    not_python = [
        path.relative_to(REPO_ROOT).as_posix()
        for path in SRC_ROOT.rglob("*")
        if path.is_file() and path.suffix != ".py"
    ]
    # The question has to be answerable both ways, or "nothing is ignored" means nothing.
    known_ignored = "src/dodo/__pycache__/anything.pyc"
    ignored = _ignored_by_git(git, [*not_python, known_ignored])
    assert known_ignored in ignored
    shipped = {path.removeprefix("src/") for path in not_python if path not in ignored}
    assert shipped == {*RUNTIME_DATA_FILES, TYPE_MARKER}


def test_version_is_pep440_clean() -> None:
    """The reported version carries no local segment.

    versioningit previously produced versions like ``0.0.0+36.g45f3738``. PyPI rejects
    any distribution whose version has a local segment, so this would have blocked
    publication at upload time -- and ``twine check`` does not catch it.
    """
    packaging_version = pytest.importorskip("packaging.version")

    import dodo

    version = packaging_version.Version(dodo.__version__)
    assert version.local is None, (
        f"version {dodo.__version__!r} has local segment {version.local!r}; PyPI will reject it"
    )


def _marks(test: object) -> set[str]:
    return {mark.name for mark in getattr(test, "pytestmark", [])}


def test_the_wheel_building_tests_are_deselected_offline() -> None:
    """A test that downloads its build backend must carry the marker that says so.

    They were marked ``slow`` only, so ``-m "not network"`` -- what CI's main legs run, and what
    anyone without a connection runs -- still selected them, and they failed with a pip
    resolution error that had nothing to do with DODO.
    """
    for test in (test_wheel_contains_every_subpackage, test_wheel_installs_and_imports):
        assert "network" in _marks(test), f"{test.__name__} builds a wheel but is not `network`"


def _generated_version_file() -> str:
    """Return the path hatch-vcs is configured to write, read from pyproject without a parser."""
    match = re.search(
        r"^\[tool\.hatch\.build\.hooks\.vcs\]\n(?:#.*\n)*version-file = \"([^\"]+)\"",
        PYPROJECT.read_text(),
        re.M,
    )
    assert match, "pyproject.toml no longer configures a hatch-vcs version-file"
    return match.group(1)


def test_the_generated_version_file_is_ignored_by_git() -> None:
    """Every build rewrites the version file, so git must be told not to look at it.

    ``.gitignore`` carried ``*/_version.py``, which matches one directory down and no further,
    while the file lives two down at ``src/dodo/_version.py`` -- so it was never ignored, got
    committed, and has shown up as modified after every build and every editable install since.
    ``--no-index`` asks what the ignore rules say about the path regardless of whether it is
    currently tracked, which is the question: a tracked file stays tracked until it is removed
    from the index by hand, and that is a decision for whoever owns the history.
    """
    git = shutil.which("git")
    if git is None or not (REPO_ROOT / ".git").exists():
        pytest.skip("not a git checkout, so there are no ignore rules to ask about")
    version_file = _generated_version_file()
    assert (REPO_ROOT / version_file).parent.is_dir(), f"{version_file} names no real directory"
    result = subprocess.run(
        [git, "check-ignore", "--no-index", "-q", version_file],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, (
        f"{version_file} is generated by every build but no .gitignore pattern matches it "
        f"(git check-ignore exited {result.returncode}: {result.stderr.strip() or 'no match'})"
    )
