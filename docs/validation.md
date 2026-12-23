# Validation

DODO ships a validator for structural geometry, and points it at its own output.

```bash
dodo validate p53_dodo.pdb
```

```python
from dodo.validate import validate_models, validate_structure

report = validate_models("p53_dodo.pdb")  # every model of a file, and its CONECT records
if not report.ok:
    print(report.describe())

validate_structure(structure)  # one Structure you already hold
```

It works on any PDB or mmCIF file, gzipped or not, and not just on DODO's output.

**Every model is checked.** A multi-model file fails if any one of its models does, and the first
line says which, with the counts summed:

```text
INVALID: 3 of 3 models failed (models 1, 2, 3): 9 bond (9 inherited from the input), 0 clash, 0 CONECT, summed over all models
```

A report per model follows. CONECT records are checked whenever the file is PDB format, whatever
it is called; mmCIF has none, and the report says that there was no connectivity to check rather
than leaving the check out silently. `--max-findings N` sets how many findings are printed per
check (default 10; 0 prints the counts alone), and `--no-clashes` and `--no-bonds` skip a check.
The exit status is `0` when the file is clean, `2` when anything was found in any model, and `1`
when the file could not be read. `validate_models` returns an `EnsembleReport`: `ok`, `models`
(one `StructureReport` each), `failing_models`, `conect`, and `describe()`.

## Where the reference numbers come from

Measured, not transcribed. Across **105,299,848 bonds in 23,587 AlphaFold structures** — the human
proteome — giving a mean and standard deviation for each of 173 distinct bonds across the 20
standard residues.

A few of the values that matter:

| Quantity | Measured |
|---|---|
| Peptide C–N bond | 1.3376 ± 0.0086 Å |
| CA–CA, trans peptide | 3.8317 ± 0.0842 Å |
| CA–CA, cis peptide | 3.1912 Å (2.44% of bonds) |
| Shortest real bond of any kind | 1.2026 Å at its 0.1st percentile (ASN CG–OD1) |

That last one sets the floor below which no bonding relationship, no strain and no crystallographic
oddity can put two heavy atoms.

## The invariant: no exclusion may hide an impossible distance

Every structural validator needs exclusions. One that flags covalently bonded atoms, or 1-3 pairs
held at 2.2 Å by a bond angle, is useless — it buries real findings under thousands of correct ones.

But an exclusion is a statement about *why* two atoms are close, and it quietly becomes a statement
that they may be *arbitrarily* close. All three of DODO's validators independently acquired the same
blind spot: a pair of atoms at exactly 0.000 Å was invisible to each of them whenever the pair fell
inside an exclusion.

- Bond validation skipped any geometric check on residues whose deposited numbering was not
  consecutive.
- Clash detection excluded pairs within three bonds unconditionally on distance, so 198 of 300
  sampled coincident pairs reported nothing.
- CONECT validation applied a single flat 0.9 Å floor, so two alpha carbons declared bonded at
  1.0 Å passed.

That is not hypothetical. Coincident atoms are the defect that actually shipped: DODO rebuilt a
region's alpha carbons and left the rest of each residue behind, and the result was visible in a
viewer as long spurious lines through the structure. Nothing in the codebase caught it.

So {func}`~dodo.validate.find_impossible_pairs` runs first, with **no exclusions at all** and no
`exclude` parameter to pass, and its findings are merged unconditionally. Keeping it in its own
module with nothing to configure is what stops the invariant being quietly re-broken.

## Generated geometry versus inherited geometry

DODO moves folded domains as rigid bodies and never regenerates their atoms, so a defect that
arrives in the input is still there afterwards — faithfully. Reporting that without saying so makes
DODO look responsible for its input.

Validating a rebuilt dnmt3a reports three bond findings. All three are AlphaFold's own distorted
HIS613 imidazole ring, including a CE1–NE2 bond measuring 2.547 Å against a 1.341 Å reference — 232
standard deviations out, and present at that value in the input file. Boundary-aware generation
closes every rebuilt-region/folded-domain seam in this fixture.

So findings are attributed rather than merely counted, clashes as well as bonds:

```
INVALID: 3 bond (3 inherited from the input), 0 clash, 0 CONECT
```

On a rebuilt p300 the first line reads `6 bond (6 inherited from the input), 5 clash (2 inherited
from the input)`. A clash is inherited when it is between two atoms DODO did not move relative to
each other — both inside one folded domain, which only ever moves as a rigid body. Two folded
domains in contact are *not* counted as inherited, because DODO repositions them and that contact
may be its own doing.

Provenance is derivable exactly when validating a `Structure` in process, where the domains still
know which regions were rebuilt. Validating a *file*, that metadata is gone — but DODO leaves a
structural signature: it rebuilds regions with a backbone and never builds side chains, so a residue
carrying fewer atoms than its own residue type requires is one DODO built. A finding that touches
none of those residues is on geometry DODO did not build, and is reported as inherited. Glycine,
which is complete with a bare backbone, is not mistaken for a rebuilt residue.

A peptide bond where a rebuilt region meets a residue that was kept has a class of its own. If it
is too long to be a bond but no longer than 4.958 Å, it is reported as a `seam`: a junction that
could not quite be closed, attributed to neither side alone. Beyond 4.958 Å it is not a seam at
all but a chain break, attributed to the rebuilt region — the bound exists because without one a
region sitting 300 Å from its anchors validated as clean. Neither is counted as inherited. Since
rebuilt regions are now pinned to their folded neighbours, the fixtures produce no seam findings.

This is why DODO's own tests assert a *differential* invariant — that DODO introduces no defect the
input did not already have — rather than that the output is unconditionally clean. Several real
AlphaFold inputs are not clean, and one in DODO's test corpus contains 92 impossible pairs of its
own.

## What is checked

**Bond lengths.** Every intra-residue bond against its measured reference, every peptide C–N, and
every CA–CA virtual bond in rebuilt regions. Findings carry a provenance and a deviation in
standard deviations.

**Steric clashes.** Element-aware limits for all-atom contacts — the sum of the two van der Waals
radii less an allowed overlap, which comes to 2.80 Å for C–C, 2.65 Å for C–N and 2.62 Å for C–O —
and `CA_CLASH_DISTANCE` (3.20 Å) for contacts involving a CA-only residue. Two polar atoms get a
larger allowance, because that is what a hydrogen bond is: 2.20 Å for N–N, 2.17 Å for N–O,
2.14 Å for O–O.

Which close contacts are legitimate is decided by the **bond graph**, not by position in the
sequence: two atoms within three bonds of each other are exempt, and nothing else is. The rule
used to be wider — every pair of atoms in sequence-adjacent residues was exempt, whatever the
atoms — and that hid real collisions: a carbonyl oxygen pressed into the next residue's carbonyl
carbon is four bonds away. "Adjacent" is also read from the chemistry now: two residues either
side of a gap in the numbering are not neighbours. Position in sequence is still used in one
place, around a residue drawn as a lone alpha carbon, which has no bonds to count. The stricter
rule finds more on deposited structures than the old one did — 143 clashes on 6kn7, where it
used to report 131.

One limit of the rule is worth stating. The hydrogen-bond allowance applies to any two polar
atoms, so the carbonyl oxygens of two adjacent residues pass at 2.2–2.4 Å, although real
structures do not show that pair closer than 2.69 Å. DODO's rebuilt regions contain some: the
600-structure sample below counts 177 adjacent O–O or O–C pairs under 2.4 Å, and the O–O ones
among them pass.

**CONECT records.** That every declared bond is geometrically plausible, that every expected
backbone bond is declared, and that serial numbers resolve. This is a file-level check, so it needs
the written file rather than a `Structure`.

## Calibration

A validator that has never been pointed at a real structure is a guess, and the specific way it
fails — thousands of findings on perfectly good input — is invisible in synthetic tests, because
synthetic structures have no hydrogen bonds, no disulfides, no cis-prolines and no unresolved side
chains.

So it was calibrated against 300 held-out AlphaFold structures: **0.0666% of 1,555,229 bonds
flagged, with 288 of 300 structures completely clean**. Over a 117-structure corpus stratified by
region topology, DODO's own output contains **zero** impossible separations absent from the input
and **zero** bad bonds in geometry it generated. Those figures were measured in August 2026 and
have not been re-measured since the clash rule above was tightened.

Runtime is 0.12 s over the 61,511 atoms of 6kn7, for a structure already in memory.

## What DODO's own output looks like, measured

The most recent measurement is a sample, not a full run: 600 structures drawn at random from the
AlphaFold human proteome (v6), a fixed sample rebuilt at two seeds, measured by one script on the
code before and after the December 2026 changes. Seed 0 is shown; seed 1 agrees.

| Over the 600 structures | Before | Now |
|---|---|---|
| Crashes | 0 | 0 |
| Regions left unbuilt | 2 | 0 of 1,608 |
| Regions built with the relaxed clash pass | 1,538 | 0 (2 at seed 1) |
| Atom pairs under 1.0 Å involving a rebuilt atom | 0 | 0 |
| Severe clashes: under 2.2 Å, non-adjacent residues, a rebuilt atom involved | 137 | 75 |
| Peptide bonds off by more than 0.05 Å | 24 | 0 of 164,584 |
| Seams with omega more than 30° from trans | 1,381 of 2,126 | 0 of 2,129 |
| Terminal regions more than 5% from their target | 42 | 0 of 1,019 |
| Pseudo-angle at the closing residue of loops and linkers (mid-chain 124.9°) | 105.4° | 127.4° |
| Total rebuild time, prediction cache off (median per structure) | 218 s (0.177 s) | 109 s (0.088 s) |

The 75 severe clashes are DODO's own, and their main source is one rule of the walk:
non-neighbouring alpha carbons are allowed as close as 3.20 Å, which leaves room for the backbone
atoms they carry to collide. That limit has not been changed. A rebuild no longer leaves you to
find these with the validator: its summary counts the pairs the backbone pass left closer than
the limits above, says where the closest is, and carries the same tally as
`RebuildReport.backbone_contacts`; `dodo add-backbone` does the same for the models it builds. The full-proteome run of August
2026, and the structures it found that DODO does not handle cleanly, are recorded in
`known_failures.md` in the repository.

## A note on AlphaFold's own geometry

It degrades where AlphaFold is unsure, which is worth knowing before validating an unmodified model
strictly. 2.44% of its CA–CA bonds fall below 3.3 Å, and those occur at a mean pLDDT of 38.8 against
72.2 for normal-length bonds. AlphaFold also ships genuinely broken residues: dnmt3a's HIS613, above,
is 232 standard deviations out on one bond.

None of that is a bug in DODO, and none of it is repaired by DODO.
