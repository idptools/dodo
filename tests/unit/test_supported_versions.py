"""The supported-version claims must agree with each other, and with what CI tests.

DODO states which Python versions it supports in three separate places, and they drifted: the CI
matrix omitted 3.11, which is the version the package is actually developed on -- so the one leg
whose result was already known was the one nobody ran. Nothing detected that, because nothing
compared the three lists.

Why Python 3.9 gets a test of its own
-------------------------------------
Python 3.9 cannot run this package. Counted by AST over every source module: 51
``dataclass(slots=True)``, 10 ``zip(..., strict=True)`` and 3 ``itertools.pairwise`` imports, all
3.10-or-later, plus a runtime ``X | Y`` in an ``isinstance``. ``requires-python = ">=3.10"``
declares that, and pip enforces it -- a real install into a 3.9 environment fails with
``ERROR: Package 'idptools-dodo' requires a different Python: 3.9.12 not in '>=3.10'``.

The trap, and the reason this file exists rather than a CI smoke test: **``import dodo`` SUCCEEDS
on Python 3.9.** The package resolves everything lazily through PEP 562 ``__getattr__``, so the
import itself touches nothing that 3.9 lacks. ``python3.9 -m compileall src/dodo`` also exits 0,
because none of the 3.10 features are *syntax*. The first real failure is on attribute access:
``dodo.Structure`` raises ``ImportError: cannot import name 'pairwise' from 'itertools'``.

So the obvious test -- "prove the package fails to import on 3.9" -- would pass while proving
nothing, and would keep passing if the floor were accidentally lowered. What is actually worth
asserting is the metadata: that the declared floor exists, excludes 3.9, and matches everything
else. That is checkable from any interpreter.
"""

from __future__ import annotations

import re
import sys
from itertools import pairwise
from pathlib import Path

import pytest

# tomllib joined the standard library in 3.11. An unguarded `import tomllib` here was a
# ModuleNotFoundError on Python 3.10 -- at import, so not one failing test but a collection error
# that aborted the whole session on the very version this file exists to defend. tomli is the same
# parser under the name it had before it was adopted; the `test` extra installs it below 3.11.
if sys.version_info >= (3, 11):
    import tomllib
else:
    import tomli as tomllib

REPO_ROOT = Path(__file__).resolve().parents[2]
PYPROJECT = REPO_ROOT / "pyproject.toml"
CI_WORKFLOW = REPO_ROOT / ".github" / "workflows" / "CI.yaml"
PRE_COMMIT = REPO_ROOT / ".pre-commit-config.yaml"
CODECOV = REPO_ROOT / ".codecov.yml"

#: Extras that exist for the test suite beyond ``test`` itself. One CI leg installs them all.
OPTIONAL_TEST_EXTRAS = ("xtc", "crosscheck")

#: Importable in any environment that has pytest, without being named in an extra.
INSTALLED_WITH_PYTEST = frozenset({"packaging"})

#: The floor. Below this the package cannot run, not merely "is not tested".
MINIMUM_PYTHON = (3, 10)


@pytest.fixture(scope="module")
def metadata() -> dict:
    return tomllib.loads(PYPROJECT.read_text())


def _classifier_versions(metadata: dict) -> set[tuple[int, int]]:
    found = set()
    for classifier in metadata["project"]["classifiers"]:
        match = re.fullmatch(r"Programming Language :: Python :: (\d+)\.(\d+)", classifier)
        if match:
            found.add((int(match.group(1)), int(match.group(2))))
    return found


def _ci_matrix_versions() -> set[tuple[int, int]]:
    """Parse the matrix without a YAML dependency, which the test extra does not include."""
    text = CI_WORKFLOW.read_text()
    match = re.search(r"python-version:\s*\[([^\]]+)\]", text)
    assert match, "could not find the CI python-version matrix"
    return {(int(a), int(b)) for a, b in re.findall(r'"(\d+)\.(\d+)"', match.group(1))}


class TestTheThreeListsAgree:
    def test_requires_python_is_the_declared_floor(self, metadata: dict) -> None:
        requires = metadata["project"]["requires-python"]
        expected = f">={MINIMUM_PYTHON[0]}.{MINIMUM_PYTHON[1]}"
        assert requires == expected, f"requires-python is {requires!r}, expected {expected!r}"

    def test_classifiers_start_at_the_floor_and_are_contiguous(self, metadata: dict) -> None:
        versions = sorted(_classifier_versions(metadata))
        assert versions, "no 'Programming Language :: Python :: X.Y' classifiers"
        assert versions[0] == MINIMUM_PYTHON, f"classifiers start at {versions[0]}, not the floor"
        for earlier, later in pairwise(versions):
            assert later == (earlier[0], earlier[1] + 1), f"gap between {earlier} and {later}"

    def test_ci_tests_every_version_the_classifiers_claim(self, metadata: dict) -> None:
        """The drift this file was written for: 3.11 was claimed and never tested."""
        claimed = _classifier_versions(metadata)
        tested = _ci_matrix_versions()
        assert not claimed - tested, (
            f"claimed but never tested in CI: {sorted(claimed - tested)}. Either add the version "
            f"to the CI matrix or stop advertising it."
        )
        assert not tested - claimed, (
            f"tested in CI but not advertised: {sorted(tested - claimed)}. Add the classifier."
        )


class TestPython39IsExcluded:
    def test_the_floor_excludes_3_9(self, metadata: dict) -> None:
        """Not a style preference. 3.9 lacks language features this package uses everywhere."""
        requires = metadata["project"]["requires-python"]
        assert requires == ">=3.10"
        assert "3.9" not in {f"{major}.{minor}" for major, minor in _classifier_versions(metadata)}

    def test_the_features_that_make_3_10_the_floor_are_really_used(self) -> None:
        """Guards the justification, so the floor cannot be lowered without this failing.

        If someone removes the last ``zip(strict=True)`` and the last ``pairwise``, the floor
        becomes a free choice again and this test should be revisited deliberately -- rather than
        the docstring above quietly becoming false.
        """
        sources = list((REPO_ROOT / "src" / "dodo").rglob("*.py"))
        assert sources
        text = "\n".join(path.read_text() for path in sources)
        assert text.count("slots=True") >= 20, "dataclass(slots=True) is a 3.10+ feature"
        assert "strict=True" in text, "zip(..., strict=True) is a 3.10+ feature"
        assert "from itertools import pairwise" in text, "pairwise is a 3.10+ feature"


#: Dependencies declared as a direct reference (``name @ url``) rather than a version range.
#:
#: These are exempt from the floor rules below, because a direct reference names a repository
#: rather than a version and there is no floor to declare or to install. Listing them here
#: rather than pattern-matching them away is deliberate: a new one has to be added on purpose,
#: which is the moment to notice that it also blocks publishing to PyPI.
#:
#: ``sparrow`` is not on PyPI *yet* -- only ``git+https://github.com/idptools/sparrow.git`` --
#: so this is not a convenience, it is the only way to declare it. It requires
#: ``tool.hatch.metadata.allow-direct-references``; without that every build fails outright.
#: DODO therefore installs from GitHub for now. When sparrow is published, this set becomes
#: empty and the hatch flag can go with it.
KNOWN_DIRECT_REFERENCES = frozenset({"sparrow"})


def _requirement_name(requirement: str) -> str:
    """Return the distribution name from a requirement, direct reference or not."""
    return re.split(r"[><=!\[@]", requirement, maxsplit=1)[0].strip()


class TestDependencyFloorsAreDeclaredAsRanges:
    def test_direct_references_are_the_ones_we_know_about(self, metadata: dict) -> None:
        """A direct reference cannot carry a floor, so it must be an acknowledged exception.

        It also cannot be uploaded to PyPI: the index rejects metadata containing one. So a new
        direct reference silently converts the distribution from publishable to
        checkout-only, and that should not happen by accident.
        """
        found = {_requirement_name(r) for r in metadata["project"]["dependencies"] if "@" in r}
        assert found == KNOWN_DIRECT_REFERENCES, (
            f"direct references changed: {sorted(found)} against the expected "
            f"{sorted(KNOWN_DIRECT_REFERENCES)}. Adding one blocks publishing to PyPI; "
            f"removing one is good news and should update this set."
        )

    def test_build_config_permits_those_direct_references(self, metadata: dict) -> None:
        """Without this hatchling flag the direct reference makes every build fail.

        Not a style check. `pip install -e .` dies in "Preparing editable metadata" with
        "Dependency #6 of field `project.dependencies` cannot be a direct reference unless
        field `tool.hatch.metadata.allow-direct-references` is set to `true`", and so does
        every wheel build, including the ones the packaging tests do.
        """
        if not KNOWN_DIRECT_REFERENCES:
            pytest.skip("no direct references to permit")
        allowed = metadata.get("tool", {}).get("hatch", {}).get("metadata", {})
        assert allowed.get("allow-direct-references") is True, (
            "project.dependencies contains a direct reference but "
            "tool.hatch.metadata.allow-direct-references is not true, so no build can succeed"
        )

    def test_runtime_dependencies_use_lower_bounds_not_pins(self, metadata: dict) -> None:
        """Users must be able to co-install DODO with other packages.

        An exact pin would make the package hard to use in any environment but its own, so the
        floors are ranges. The low end of those ranges is verified by the dedicated ``floors``
        job in CI, which installs the declared minimums rather than whatever pip resolves.
        """
        for requirement in metadata["project"]["dependencies"]:
            if _requirement_name(requirement) in KNOWN_DIRECT_REFERENCES:
                continue
            assert ">=" in requirement, f"{requirement!r} should declare a lower bound"
            assert "==" not in requirement, f"{requirement!r} pins an exact version"

    def test_a_ci_job_actually_installs_those_minimums(self, metadata: dict) -> None:
        """A floor nobody installs is a claim, not a guarantee."""
        text = CI_WORKFLOW.read_text()
        assert "floors:" in text, "no CI job tests the declared dependency floors"
        for requirement in metadata["project"]["dependencies"]:
            name = _requirement_name(requirement)
            if name in KNOWN_DIRECT_REFERENCES:
                continue
            floor = requirement.split(">=", 1)[1].strip()
            major_minor = ".".join(floor.split(".")[:2])
            assert f'"{name}=={major_minor}.*"' in text, (
                f"the floors job does not install {name}=={major_minor}.*, so the declared "
                f"floor {requirement!r} is never exercised"
            )


class TestTheSuiteImportsOnTheFloorVersion:
    """The test suite itself must import on the oldest Python the package claims to support."""

    def test_no_test_module_imports_tomllib_unguarded(self) -> None:
        """A module-level ``import tomllib`` is a collection error on 3.10, wherever it is.

        Matched at the start of a line: the guarded form is indented under its
        ``sys.version_info`` check, and that one is fine.
        """
        offenders = [
            str(path.relative_to(REPO_ROOT))
            for path in sorted((REPO_ROOT / "tests").rglob("*.py"))
            if re.search(r"^(import tomllib|from tomllib import)", path.read_text(), re.M)
        ]
        assert not offenders, f"unguarded tomllib import (3.11+) in {offenders}"

    def test_the_test_extra_installs_the_fallback_below_3_11(self, metadata: dict) -> None:
        """The fallback import is only as good as the install that provides it."""
        extra = metadata["project"]["optional-dependencies"]["test"]
        tomli = [r for r in extra if _requirement_name(r) == "tomli"]
        assert tomli, (
            "the test extra does not install tomli, so Python 3.10 cannot import this file"
        )
        marker = tomli[0].partition(";")[2].replace('"', "'").replace(" ", "")
        assert marker == "python_version<'3.11'", (
            f"tomli is needed exactly where tomllib is missing, below 3.11; the marker is "
            f"{marker!r}"
        )


def _trigger_block(text: str, event: str) -> list[str]:
    """Return the lines configuring one event under the workflow's ``on:`` key.

    Read by indentation, without a YAML dependency, which the test extra does not include: the
    event's own line, then every following line indented more deeply than it.
    """
    lines = text.splitlines()
    for index, line in enumerate(lines):
        if re.fullmatch(rf"  {event}:.*", line):
            block = []
            for following in lines[index + 1 :]:
                if following.strip() and not following.startswith("   "):
                    break
                block.append(following)
            return [line, *block]
    return []


class TestCiActuallyRuns:
    """A workflow that never triggers verifies nothing, whatever its jobs would have found.

    It has happened to this repository twice: once through an ``off:`` key that YAML read as
    ``false``, and once through a ``branches:`` list naming a feature branch that work had since
    moved off -- every push to the branch people were actually using ran nothing.
    """

    def test_pushes_are_not_filtered_by_a_list_of_branch_names(self) -> None:
        block = _trigger_block(CI_WORKFLOW.read_text(), "push")
        assert block, "the workflow has no push trigger at all"
        filters = [line.strip() for line in block if re.match(r"\s+branches(-ignore)?:", line)]
        named = [f for f in filters if not re.search(r"""['"]\*\*['"]""", f)]
        assert not named, (
            f"push is restricted to named branches ({named}); a push to any other branch -- "
            f"including whichever one is in use next -- will run no CI"
        )

    def test_pull_requests_into_main_are_tested(self) -> None:
        block = _trigger_block(CI_WORKFLOW.read_text(), "pull_request")
        assert block, "the workflow has no pull_request trigger"
        filters = [line for line in block if re.match(r"\s+branches:", line)]
        assert not filters or any("main" in line for line in filters), (
            "pull requests into main do not trigger CI"
        )

    def test_one_test_leg_installs_every_optional_test_extra(self) -> None:
        """Otherwise the tests that need them skip on every leg, and nothing checks them."""
        text = CI_WORKFLOW.read_text()
        leg = re.search(r"""^\s+extras:\s*["']([\w,]+)["']\s*$""", text, re.M)
        assert leg, "no matrix leg declares an `extras` value"
        extras = leg.group(1).split(",")
        assert "test" in extras, "the leg with the optional extras must still install `test`"
        for optional in OPTIONAL_TEST_EXTRAS:
            assert optional in extras, f"no CI leg installs the `{optional}` extra ({extras})"
        assert "pip install -e \".[${{ matrix.extras || 'test' }}]\"" in text, (
            "the install step does not use matrix.extras, so that leg installs nothing extra"
        )

    def test_the_optional_extras_exist_to_be_installed(self, metadata: dict) -> None:
        extras = metadata["project"]["optional-dependencies"]
        assert {_requirement_name(r) for r in extras.get("xtc", [])} == {"xtclib"}
        assert {_requirement_name(r) for r in extras.get("crosscheck", [])} == {
            "mdtraj",
            "gemmi",
            "biotite",
        }

    def test_every_package_a_test_skips_without_is_installed_on_that_leg(
        self, metadata: dict
    ) -> None:
        """``importorskip`` is how a test says "I need this"; some leg has to provide it.

        mdtraj, gemmi and biotite were in no extra at all, so every test that reads DODO's
        output back with independent software skipped on every leg, silently, and CI's green
        said nothing about the writers beyond "DODO can read what DODO wrote". A new
        ``importorskip`` on a package no extra provides fails here, at once.
        """
        wanted = set()
        for path in sorted((REPO_ROOT / "tests").rglob("*.py")):
            for module in re.findall(r"""importorskip\(\s*["']([\w.]+)["']""", path.read_text()):
                wanted.add(module.split(".")[0])
        wanted -= {"dodo"}  # a test skipping on DODO's own optional compiled module
        assert {"xtclib", "mdtraj", "gemmi", "biotite"} <= wanted, (
            "expected the suite to gate tests on these; has importorskip been replaced?"
        )

        extras = metadata["project"]["optional-dependencies"]
        provided = {_requirement_name(r).lower() for r in metadata["project"]["dependencies"]}
        for extra in ("test", *OPTIONAL_TEST_EXTRAS):
            provided |= {_requirement_name(r).lower() for r in extras[extra]}
        provided |= INSTALLED_WITH_PYTEST
        missing = {module for module in wanted if module.lower() not in provided}
        assert not missing, (
            f"tests skip without {sorted(missing)}, which no extra installed in CI provides, so "
            f"they skip on every leg. Add the package to the `crosscheck` extra."
        )

    def test_the_default_test_install_does_not_grow(self, metadata: dict) -> None:
        """The optional readers stay optional: ``.[test]`` is what a contributor installs."""
        default = {
            _requirement_name(r) for r in metadata["project"]["optional-dependencies"]["test"]
        }
        assert not default & {"xtclib", "mdtraj", "gemmi", "biotite"}


class TestTheToolingConfigCanFail:
    """Checks that cannot fail, or cannot run, are worse than none: they look like coverage."""

    def test_the_mypy_hook_installs_the_stubs_ci_installs(self, metadata: dict) -> None:
        """pre-commit runs mypy in an isolated environment holding only what the hook lists.

        It listed numpy alone, so strict mypy failed in the hook on ``tqdm.auto`` (no stubs)
        while passing in CI, where the test extra provides ``types-tqdm``. Every stub package CI
        relies on has to be in the hook too, and numpy has to be there for the code's own types.
        """
        text = PRE_COMMIT.read_text()
        listed = re.search(r"additional_dependencies: \[([^\]]*)\]", text)
        assert listed, "the mypy hook declares no additional_dependencies"
        hook = {_requirement_name(r.strip().strip("\"'")) for r in listed.group(1).split(",")}
        assert "numpy" in hook, "mypy cannot check numpy-typed code without numpy installed"
        stubs = {
            _requirement_name(r)
            for r in metadata["project"]["optional-dependencies"]["test"]
            if _requirement_name(r).startswith("types-")
        }
        assert stubs, "expected the test extra to install at least one stub package"
        assert stubs <= hook, (
            f"stub packages CI installs but the mypy hook does not: {stubs - hook}"
        )

    def test_the_coverage_gate_can_fail(self) -> None:
        """A 50% threshold let half of the package lose its tests with the check still green."""
        match = re.search(r"threshold:\s*([\d.]+)%", CODECOV.read_text())
        assert match, ".codecov.yml sets no project threshold"
        assert float(match.group(1)) <= 5.0, (
            f"a coverage drop of up to {match.group(1)} points passes, which is not a gate"
        )
