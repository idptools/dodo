"""Structural validation: bond lengths, steric clashes, and CONECT sanity.

Three checks, one entry point. :func:`validate_structure` runs all of them and returns a combined
report, which is what most callers want; the individual validators are available for when only
one matters.

    from dodo.validate import validate_structure

    report = validate_structure(structure)
    if not report.ok:
        print(report.describe())

A structure is one model. A *file* may hold many, and so does the list :func:`~dodo.rebuild`
returns for ``n_models > 1``. :func:`validate_models` takes either and checks every model:

    from dodo.validate import validate_models

    report = validate_models("ensemble.pdb")      # or validate_models(rebuild_report.models)
    print(report.describe())                      # one verdict per model, and one overall

Use it for anything that came from a file. :func:`~dodo.io.read_structure` returns the first
model only, so ``validate_structure(read_structure(path))`` says nothing about the rest --
which is how a file whose second model had thirty atoms on one point was reported valid.

Every reference value these use was measured, not transcribed -- see
:mod:`dodo.validate.reference`, derived from 105,299,848 bonds across 23,587 AlphaFold structures.

The invariant this package enforces
-----------------------------------
Every validator needs exclusions, and every exclusion is a place a defect can hide. All three of
these independently acquired the same blind spot: a pair of atoms at exactly 0.000 A was invisible
to each one whenever the pair fell inside an exclusion -- non-consecutive residue numbering,
within-three-bonds, sequence-adjacent, or beneath a flat distance floor.

That is not an academic gap. Coincident atoms are the defect that actually shipped: DODO rebuilt a
region's alpha carbons and left the rest of each residue behind, and the result was visible in a
viewer as long spurious lines through the structure. Nothing in the codebase caught it.

So :func:`validate_structure` always runs :func:`~dodo.validate.impossible.find_impossible_pairs`
and merges its findings unconditionally, before and independently of anything the three validators
choose to exclude. **No exclusion may suppress a physically impossible distance.** Keeping that
check in its own module, with no ``exclude`` parameter to pass, is what stops the invariant being
quietly re-broken.

What counts as a defect
-----------------------
DODO moves folded-domain atoms as rigid bodies and never rebuilds them, so geometry it faithfully
preserved from a flawed input is not DODO's defect. The bond validator attributes each finding to
``rebuilt`` or ``input`` geometry for exactly that reason, and it matters in practice: AlphaFold's
own geometry degrades where AlphaFold is unsure, with 2.48% of its CA-CA bonds falling below 3.3 A
at a mean pLDDT of 38.8. Validating an unmodified AlphaFold model strictly will flag those. They
are not bugs here.

The clash validator attributes its findings too, and more cautiously, because DODO *can* cause a
clash between atoms it never rebuilt: it repositions folded domains relative to each other. A
clash is called inherited only when its two atoms are in one region that moved as a rigid body.
"""

from __future__ import annotations

from bisect import bisect_left
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path

from ..exceptions import GeometryError, InvalidParameterError, StructureFileError
from ..structure import Structure
from ._common import checked_limit, limited
from .bonds import BondReport, BondViolation, validate_bonds
from .clashes import ClashReport, ClashViolation, validate_clashes
from .conect import (
    ConectReport,
    ConectViolation,
    read_pdb_lines,
    validate_conect_file,
    validate_conect_lines,
)
from .impossible import (
    IMPOSSIBLE_SEPARATION,
    ImpossiblePair,
    ImpossiblePairs,
    find_impossible_pairs,
)

__all__ = [
    "IMPOSSIBLE_SEPARATION",
    "BondReport",
    "BondViolation",
    "ClashReport",
    "ClashViolation",
    "ConectReport",
    "ConectViolation",
    "EnsembleReport",
    "ImpossiblePair",
    "ImpossiblePairs",
    "StructureReport",
    "find_impossible_pairs",
    "validate_bonds",
    "validate_clashes",
    "validate_conect_file",
    "validate_conect_lines",
    "validate_models",
    "validate_structure",
]


@dataclass(slots=True)
class StructureReport:
    """Combined result of every structural check.

    Attributes
    ----------
    impossible
        Atom pairs closer than any real bond. These are reported unconditionally, ahead of every
        exclusion the other validators apply, and their presence alone makes a structure invalid.
        The list is capped for a degenerate structure (see
        :data:`~dodo.validate.impossible.DEFAULT_MAX_PAIRS`); :attr:`n_impossible` is the exact
        number either way.
    bonds
        Bond-length findings.
    clashes
        Steric-clash findings.
    conect
        CONECT findings, present only when a written file was validated.
    """

    impossible: tuple[ImpossiblePair, ...] = ()
    bonds: BondReport | None = None
    clashes: ClashReport | None = None
    conect: ConectReport | None = None
    notes: list[str] = field(default_factory=list)

    @property
    def n_impossible(self) -> int:
        """How many atom pairs are impossibly close. Exact even when the list is capped."""
        return int(getattr(self.impossible, "n_total", len(self.impossible)))

    @property
    def n_coincident(self) -> int:
        """How many of the impossible pairs are effectively one point. Exact, as above."""
        counted = getattr(self.impossible, "n_coincident", None)
        if counted is not None:
            return int(counted)
        return sum(1 for pair in self.impossible if pair.coincident)

    @property
    def ok(self) -> bool:
        """True if every check passed."""
        return (
            self.n_impossible == 0
            and (self.bonds is None or self.bonds.ok)
            and (self.clashes is None or self.clashes.ok)
            and (self.conect is None or self.conect.ok)
        )

    def __bool__(self) -> bool:
        return self.ok

    @property
    def n_inherited_bond_violations(self) -> int:
        """Bond findings on geometry DODO did not build, so did not cause.

        DODO moves folded domains as rigid bodies and never regenerates their atoms, so a bad
        bond that arrived in the input is still there afterwards -- faithfully. Reporting that
        without saying so makes DODO look responsible for its input: validating a rebuilt dnmt3a
        prints three bond violations, and all three are AlphaFold's distorted HIS613 imidazole
        ring, at 2.547 A in the input file and 2.548 A in the output.

        Two cases, because provenance is only *derivable* in one of them:

        * Validating a :class:`~dodo.structure.Structure` in process, straight from
          :func:`~dodo.rebuild`, the domains know which regions were rebuilt and each violation
          is labelled ``"rebuilt"`` or ``"input"`` exactly. Then this is simply the number
          labelled ``"input"``, and nothing is inferred.
        * Validating a **file**, that metadata is gone and every violation is ``"unknown"``. It is
          still recoverable as an inference rather than a guess, from the structural signature DODO
          leaves: it rebuilds regions with a backbone and never builds side chains, so a residue
          carrying fewer atoms than its own type requires is one DODO built
          (:attr:`~dodo.validate.bonds.BondReport.incomplete_residues`). A violation touching none
          of those residues is on geometry DODO did not build, and so is inherited.

        Which case applies is decided by whether provenance is KNOWN
        (:attr:`~dodo.validate.bonds.BondReport.provenance_known`), not by whether any finding
        happens to be labelled ``"input"``. It used to be the latter, so a structure whose only
        findings were DODO's own fell through to the inference -- and the inference cannot see a
        rebuilt glycine, which has every atom glycine requires. A peptide bond DODO built between
        two glycines and left at 1.68 A was reported as "inherited from the input" while its
        own label said ``"rebuilt"``.

        For files the inference had the same blind spot, and there provenance cannot rescue it.
        So a residue that cannot show the signature takes its answer from its neighbours
        (:attr:`~dodo.validate.bonds.BondReport.likely_built_residues`): a glycine between
        backbone-only residues is counted as built. The inference errs that way on purpose --
        "inherited" is a statement that DODO is not responsible, and it should not be made on
        the strength of a residue that could not have said otherwise.

        Returns 0 when the structure shows no sign of having been through DODO, so this stays
        quiet on ordinary deposited files where "DODO did not build this" is vacuous.

        Keyed on the residues rather than on the bond class, which is what the CA-only era could
        get away with. Back then DODO's only possible contribution was a CA-CA virtual bond, so
        "every violation that is not ``ca_ca``" was sound. With the backbone on by default
        (:func:`~dodo.rebuild`), rebuilt residues have real peptide and intra-residue bonds too,
        and that rule silently returned 0 -- reporting AlphaFold's own defects against DODO on its
        own default output, which is the exact failure this property exists to prevent.
        """
        if self.bonds is None:
            return 0
        if self.bonds.provenance_known:
            return len(self.bonds.of_provenance("input"))
        if not self.bonds.incomplete_residues:
            return 0
        built = self.bonds.likely_built_residues or self.bonds.incomplete_residues
        return sum(1 for v in self.bonds.violations if not built.intersection(v.residue_indices))

    @property
    def n_inherited_clash_violations(self) -> int:
        """Clashes that were already in the input, so that DODO did not cause.

        The counterpart of :attr:`n_inherited_bond_violations`, and stricter, because a clash
        can be DODO's doing without DODO having built either atom: it repositions folded
        domains, and two of them moved into each other is a clash it made. So "neither
        residue was rebuilt" is not enough here. A clash is inherited only when the two atoms
        cannot have moved relative to each other.

        * Validating a :class:`~dodo.structure.Structure` in process, that is known exactly:
          both residues are input geometry in the same region, which DODO moves as one rigid
          body or not at all (:data:`~dodo.validate.clashes.ClashProvenance`). This is then
          :attr:`~dodo.validate.clashes.ClashReport.n_inherited`, and nothing is inferred.
        * Validating a **file**, it is inferred the way the bond count is, from the residues
          DODO probably built (:attr:`~dodo.validate.bonds.BondReport.likely_built_residues`).
          A clash is counted when both residues are in one chain and no built residue lies at
          or between them: nothing DODO generated separates the two, so nothing it did can
          have brought them together. A clash between two chains, or across a rebuilt region,
          is not counted -- it may well be the input's, but the file cannot show that, and
          "inherited" is a statement that DODO is not responsible.

        Returns 0 when the structure shows no sign of having been through DODO, and, for a
        file, when bonds were not checked (the signature comes from that check). For a file
        the count is taken over the clashes listed; a degenerate structure with more than
        :data:`~dodo.validate.clashes.DEFAULT_MAX_VIOLATIONS` of them is not one where the
        distinction matters.
        """
        if self.clashes is None:
            return 0
        if self.clashes.provenance_known:
            return self.clashes.n_inherited
        if self.bonds is None or not self.bonds.incomplete_residues:
            return 0
        built = sorted(self.bonds.likely_built_residues or self.bonds.incomplete_residues)
        inherited = 0
        for violation in self.clashes.violations:
            if violation.residue_b is None or violation.chain_a < 0:
                continue
            if violation.chain_a != violation.chain_b:
                continue
            low = min(violation.residue_a, violation.residue_b)
            high = max(violation.residue_a, violation.residue_b)
            position = bisect_left(built, low)
            if position == len(built) or built[position] > high:
                inherited += 1
        return inherited

    def summary(self) -> str:
        """One-line summary of every check.

        Bond findings are split by provenance when any are inherited, because "INVALID: 3 bond"
        on DODO's own correct output is a misleading thing to print at someone.
        """
        parts = []
        if self.n_impossible:
            coincident = self.n_coincident
            detail = f" ({coincident} coincident)" if coincident else ""
            parts.append(f"{self.n_impossible} IMPOSSIBLE{detail}")
        if self.bonds is not None:
            total = len(self.bonds.violations)
            inherited = self.n_inherited_bond_violations
            if inherited:
                parts.append(f"{total} bond ({inherited} inherited from the input)")
            else:
                parts.append(f"{total} bond")
        if self.clashes is not None:
            inherited = self.n_inherited_clash_violations
            if inherited:
                parts.append(
                    f"{self.clashes.n_violations} clash ({inherited} inherited from the input)"
                )
            else:
                parts.append(f"{self.clashes.n_violations} clash")
        if self.conect is not None:
            parts.append(f"{len(self.conect.violations)} CONECT")
        status = "valid" if self.ok else "INVALID"
        return f"{status}: " + ", ".join(parts) if parts else status

    def describe(self, max_per_check: int | None = 10) -> str:
        """Multi-line report, worst findings first.

        Impossible separations come first regardless of count, because they are the only class
        that cannot be explained away by an unusual-but-real conformation.

        Parameters
        ----------
        max_per_check
            Findings to list for each check, with a count of the rest. ``None`` lists them all;
            a negative number is rejected.
        """
        limit = checked_limit("max_per_check", max_per_check)
        lines = [self.summary()]
        if self.n_impossible:
            lines.append("")
            lines.append("Physically impossible separations (no exclusion applies):")
            shown, _ = limited(self.impossible, limit)
            lines += [f"  {p.message}" for p in shown]
            # Counted against the exact total, not the list: the list is capped for a
            # degenerate structure, and "and 0 more" beside 1.2 million pairs would be a lie.
            remaining = self.n_impossible - len(shown)
            if remaining > 0:
                lines.append(f"  ... and {remaining} more")
        for label, report in (
            ("Bond lengths", self.bonds),
            ("Steric clashes", self.clashes),
            ("CONECT records", self.conect),
        ):
            if report is None or report.ok:
                continue
            lines.append("")
            lines.append(f"{label}:")
            lines.append("  " + report.describe(limit).replace("\n", "\n  "))
        lines += [f"note: {n}" for n in self.notes]
        return "\n".join(lines)

    def raise_if_invalid(self) -> None:
        """Raise :class:`~dodo.exceptions.GeometryError` if anything failed."""
        if self.ok:
            return
        raise GeometryError(self.describe())


@dataclass(slots=True)
class EnsembleReport:
    """The result of validating every model of a file, or of a sequence of structures.

    One :class:`StructureReport` per model and one verdict over all of them. A model that fails
    makes the whole report fail: there is no reading of "valid" under which a file is valid
    because its first model is.

    Attributes
    ----------
    models
        One report per model, in the order they were read or given.
    model_numbers
        The number each model goes by: the file's own for a file (positional from 1 for PDB,
        ``pdbx_PDB_model_num`` for mmCIF), 1 to n for a sequence of structures.
    conect
        CONECT findings for the file, when there is a PDB file to check. A PDB file carries one
        set of CONECT records for all of its models, so this is one report, measured across
        every frame, not one per model.
    source
        The file validated, or ``None`` for structures passed in directly.
    notes
        Anything a reader should know that is not a finding.
    """

    models: tuple[StructureReport, ...]
    model_numbers: tuple[int, ...]
    conect: ConectReport | None = None
    source: str | None = None
    notes: list[str] = field(default_factory=list)

    @property
    def n_models(self) -> int:
        """How many models were validated."""
        return len(self.models)

    @property
    def failing_models(self) -> tuple[int, ...]:
        """The numbers of the models that did not pass."""
        return tuple(
            number
            for number, report in zip(self.model_numbers, self.models, strict=True)
            if not report.ok
        )

    @property
    def ok(self) -> bool:
        """True only if every model passed, and the file's CONECT records did too."""
        return not self.failing_models and (self.conect is None or self.conect.ok)

    def __bool__(self) -> bool:
        return self.ok

    @property
    def n_inherited_bond_violations(self) -> int:
        """Bond findings on geometry DODO did not build, summed over the models.

        See :attr:`StructureReport.n_inherited_bond_violations`. The same input defect appears
        once in every model that preserved it, and is counted once per model here, so the number
        matches the findings a reader is looking at.
        """
        return sum(report.n_inherited_bond_violations for report in self.models)

    @property
    def n_inherited_clash_violations(self) -> int:
        """Clashes that were already in the input, summed over the models.

        See :attr:`StructureReport.n_inherited_clash_violations`; counted once per model, like
        the bond count.
        """
        return sum(report.n_inherited_clash_violations for report in self.models)

    def _single(self) -> StructureReport:
        """Return the one model's report with the file-level CONECT result folded in."""
        only = self.models[0]
        return only if only.conect is not None else replace(only, conect=self.conect)

    def summary(self) -> str:
        """One-line summary. For a single model, exactly what that model's own summary says."""
        if self.n_models == 1:
            return self._single().summary()
        parts = []
        impossible = sum(report.n_impossible for report in self.models)
        if impossible:
            parts.append(f"{impossible} IMPOSSIBLE")
        if any(report.bonds is not None for report in self.models):
            bonds = sum(len(r.bonds.violations) for r in self.models if r.bonds is not None)
            inherited = self.n_inherited_bond_violations
            parts.append(
                f"{bonds} bond ({inherited} inherited from the input)"
                if inherited
                else f"{bonds} bond"
            )
        if any(report.clashes is not None for report in self.models):
            clashes = sum(r.clashes.n_violations for r in self.models if r.clashes is not None)
            inherited = self.n_inherited_clash_violations
            parts.append(
                f"{clashes} clash ({inherited} inherited from the input)"
                if inherited
                else f"{clashes} clash"
            )
        if self.conect is not None:
            parts.append(f"{len(self.conect.violations)} CONECT")
        totals = ", ".join(parts)
        failing = self.failing_models
        if self.ok:
            return f"valid: all {self.n_models} models passed ({totals})"
        if failing:
            listed = ", ".join(str(number) for number in failing[:10])
            more = f" and {len(failing) - 10} more" if len(failing) > 10 else ""
            noun = "model" if len(failing) == 1 else "models"
            return (
                f"INVALID: {len(failing)} of {self.n_models} models failed "
                f"({noun} {listed}{more}): {totals}, summed over all models"
            )
        return (
            f"INVALID: all {self.n_models} models passed but the CONECT records did not ({totals})"
        )

    def describe(self, max_per_check: int | None = 10) -> str:
        """Multi-line report: the overall verdict, then each model.

        A model that passed gets one line. A model that failed gets its full description,
        indented under its number. For a single model this is exactly that model's own
        description, so validating a one-model file reads the same as it always did.

        Parameters
        ----------
        max_per_check
            Findings to list for each check of each model. ``None`` lists them all; a negative
            number is rejected.
        """
        limit = checked_limit("max_per_check", max_per_check)
        if self.n_models == 1:
            lines = [self._single().describe(limit)]
        else:
            lines = [self.summary()]
            if self.conect is not None and not self.conect.ok:
                lines.append("")
                lines.append("CONECT records (one set for every model):")
                lines.append("  " + self.conect.describe(limit).replace("\n", "\n  "))
            for number, report in zip(self.model_numbers, self.models, strict=True):
                lines.append("")
                described = report.describe(limit).split("\n")
                lines.append(f"model {number}: {described[0]}")
                lines += [f"  {line}" if line else "" for line in described[1:]]
        lines += [f"note: {n}" for n in self.notes]
        return "\n".join(lines)

    def raise_if_invalid(self) -> None:
        """Raise :class:`~dodo.exceptions.GeometryError` if any model, or the CONECT, failed."""
        if not self.ok:
            raise GeometryError(self.describe())


def validate_structure(
    structure: Structure,
    *,
    path: str | Path | None = None,
    check_bonds: bool = True,
    check_clashes: bool = True,
) -> StructureReport:
    """Run every structural check on ONE structure and return a combined report.

    A :class:`~dodo.structure.Structure` is a single model. To check a file, or the models of
    an ensemble, use :func:`validate_models`: :func:`~dodo.io.read_structure` returns only the
    first model of a multi-model file, so validating what it returns leaves every other model
    unchecked.

    Parameters
    ----------
    structure
        The structure to validate.
    path
        A written PDB file for this structure, gzipped or not. When given, its CONECT records
        are validated too; that check needs the file because CONECT is a file-level construct
        that a :class:`~dodo.structure.Structure` does not carry. An mmCIF file has none, so
        for one the check is skipped and a note says so.
    check_bonds, check_clashes
        Turn individual checks off. The impossible-separation check cannot be turned off, by
        design -- see the module docstring.

    Returns
    -------
    StructureReport
        Findings from every check that ran.
    """
    report = StructureReport()

    # Always, first, and with no exclusions. See the module docstring for why this is not
    # optional and why it does not live inside the other validators.
    report.impossible = find_impossible_pairs(structure)

    if check_bonds:
        report.bonds = validate_bonds(structure)
    if check_clashes:
        report.clashes = validate_clashes(structure)
    if path is not None:
        report.conect, skipped = _conect_of(path)
        report.notes.extend(skipped)

    return report


def _conect_of(path: str | Path) -> tuple[ConectReport | None, list[str]]:
    """Validate a written file's CONECT records, or say why there are none to validate.

    An mmCIF file has no CONECT records, so asking for them is not an error and not a finding:
    the check is skipped and a note says so. It used to be parsed as PDB columns, which ended
    in "contains no ATOM or HETATM records" for a file full of atoms.
    """
    lines = read_pdb_lines(path)
    if lines is None:
        return None, [
            f"{Path(path).name} is mmCIF, which has no CONECT records, so there was no "
            f"connectivity to check."
        ]
    return validate_conect_lines(lines, source=Path(path).name), []


def _models_of_file(path: Path) -> Iterator[tuple[int, Structure]]:
    """Every model of a file, one at a time, as ``(model number, structure)``.

    Read through :func:`~dodo.io.read_ensemble`, which parses the file once and decides what
    is an atom exactly as the single-model reader does. An ensemble shares one topology, so each
    model is that topology with its own coordinates laid over it.

    A file whose models do NOT share a topology is not an ensemble and that reader refuses it.
    Such a file can still be validated, so it falls back to reading the models one by one --
    slower, since each read scans the file, but the alternative is to validate none of them.
    """
    from ..io import read_ensemble

    try:
        ensemble = read_ensemble(path)
    except StructureFileError:
        # Either the models differ, or the file cannot be read at all. Asking for the first
        # model alone tells the two apart: it raises again, with the real reason, if the file
        # itself is the problem.
        first = read_ensemble(path, frames=[0])
        for position in range(first.n_models):
            one = first if position == 0 else read_ensemble(path, frames=[position])
            yield one.model_numbers[0], one.topology
        return

    for position, number in enumerate(ensemble.model_numbers):
        if ensemble.n_frames == 1:
            yield number, ensemble.topology
            return
        model = ensemble.topology.copy()
        model.xyz[:] = ensemble.xyz[position]
        yield number, model


def validate_models(
    source: str | Path | Structure | Sequence[Structure],
    *,
    path: str | Path | None = None,
    check_bonds: bool = True,
    check_clashes: bool = True,
) -> EnsembleReport:
    """Validate every model of a file, or every structure of a sequence, and report per model.

    This is the entry point for anything that came from a file, and for the list of models
    :func:`~dodo.rebuild` returns. :func:`validate_structure` checks the one structure it is
    handed; pointed at ``read_structure(path)`` that is the file's first model and nothing else,
    so a defect in any later model went unreported and the file was called valid.

    Parameters
    ----------
    source
        What to validate:

        * a path to a PDB or mmCIF file, gzipped or not -- every model in it is read and
          checked, and for a PDB-format file its CONECT records are checked too;
        * a sequence of :class:`~dodo.structure.Structure`, such as ``report.models`` from
          :func:`~dodo.rebuild` -- each is checked, with the region provenance it carries;
        * a single :class:`~dodo.structure.Structure`, treated as a sequence of one.
    path
        Only with structures: the PDB file they were written to, whose CONECT records should be
        validated as well. Not accepted together with a file ``source``, which is already the
        file.
    check_bonds, check_clashes
        Turn individual checks off for every model. The impossible-separation check cannot be
        turned off.

    Returns
    -------
    EnsembleReport
        One :class:`StructureReport` per model and an overall ``ok`` that is False if any model
        failed. For a single model, ``summary()`` and ``describe()`` read exactly as that
        model's own report does.

    Raises
    ------
    StructureFileError
        If the file cannot be read.
    InvalidParameterError
        If ``source`` is an empty sequence, holds something that is not a structure, or
        ``path`` is given together with a file ``source``.

    Examples
    --------
    >>> from dodo.validate import validate_models
    >>> report = validate_models("ensemble.pdb")             # doctest: +SKIP
    >>> report.ok, report.failing_models                     # doctest: +SKIP
    (False, (2, 3))
    """
    conect: ConectReport | None = None
    source_name: str | None = None
    notes: list[str] = []
    models: Iterator[tuple[int, Structure]]

    if isinstance(source, (str, Path)):
        if path is not None:
            raise InvalidParameterError(
                "path= names the written file for structures passed in directly. The source "
                f"here is already a file ({str(source)!r}), so there is nothing for it to add."
            )
        file_path = Path(source)
        source_name = str(file_path)
        conect, skipped = _conect_of(file_path)
        notes.extend(skipped)
        models = _models_of_file(file_path)
    else:
        structures = [source] if isinstance(source, Structure) else list(source)
        if not structures:
            raise InvalidParameterError("validate_models was given no structures to validate.")
        for item in structures:
            if not isinstance(item, Structure):
                raise InvalidParameterError(
                    f"validate_models needs a file path or Structure objects, got "
                    f"{type(item).__name__}. Read a file with dodo.read_structure, or pass "
                    f"its path."
                )
        if path is not None:
            conect, skipped = _conect_of(path)
            notes.extend(skipped)
        models = iter(enumerate(structures, start=1))

    reports: list[StructureReport] = []
    numbers: list[int] = []
    for number, structure in models:
        reports.append(
            validate_structure(structure, check_bonds=check_bonds, check_clashes=check_clashes)
        )
        numbers.append(int(number))

    return EnsembleReport(
        models=tuple(reports),
        model_numbers=tuple(numbers),
        conect=conect,
        source=source_name,
        notes=notes,
    )
