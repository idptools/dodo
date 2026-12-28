DODO: re<ins>D</ins>esign c<ins>O</ins>mputationally generate<ins>D</ins> pr<ins>O</ins>teins
==============================

## What is DODO?

Protein structure predictors have revolutionized biology. However, many predicted
structures have low-confidence regions that do not adopt any predicted secondary
structure. DODO takes these regions and rebuilds them under the assumption that they
are disordered regions. At this time, the rebuilt regions include the backbone of the
amino acids but do not include the side chains. This is an improvement over the first
version of DODO because we now have the full backbone instead of just alpha carbons. I'm
hoping to implement all atom IDR rebuilds in the future.

I want to be extremely clear that **the DODO-generated IDRs are not simulations** and should not be
treated as such. The main constraints are simply bond lengths, angles, and to avoid clashing.
That's about it.

By default, DODO identifies each disordered region and predicts its end-to-end distance from sequence
— with ALBATROSS ([sparrow](https://github.com/idptools/sparrow)).
You can also ask for regions more compact or more expanded than predicted. And you
can generate several conformers into one multi-model PDB, which in VMD looks *like* a
simulation trajectory. Once again, to be very clear, it is **not** equivalent to a simulation, but it's
nice for visualization.


![DODO_EXAMPLE](https://github.com/idptools/dodo/blob/main/images/DODOv2_example.png)

## What's new in 2.0

2.0 is a rewrite. The headline changes:

- **A full backbone.** Rebuilt regions carry N, CA, C and O instead of alpha carbons alone, built
  to real peptide geometry right up to the folded domains they join. [More](#the-backbone)
- **Dimensions predicted from the sequence.** Every disordered region is built to its
  ALBATROSS-predicted end-to-end distance, and a [mode](#build-modes) now scales that prediction
  rather than applying a fixed length per residue.
- **Ensembles that are ensembles.** `-n 10` gives ten distinct conformers spread around the
  predicted dimensions, with the folded domains held still between them.
  [More](#multi-model-output)
- **Complexes stay complexes.** Folded domains that pack together, within a chain or across
  chains, move as one rigid unit. [More](#complexes-and-structures-with-unresolved-residues)
- **Experimental structures.** Supply the full sequence and the residues the structure never
  resolved are inserted and built, while everything that was measured stays where it is.
- **Backbones for coarse-grained models.** `dodo add-backbone` puts N, C and O on any
  alpha-carbon model or trajectory. [More](#alpha-carbon-models-and-trajectories)
- **Look before and after.** `dodo regions` shows what will be rebuilt, `dodo units` what will be
  held together, and `dodo validate` checks the bonds and clashes of any structure.
- **Reproducible and scriptable.** `--seed` gives bit-identical output, the exit status says
  what happened, and PDB and mmCIF are both read and written, gzip included.

> **2.0 breaks the 1.x API.** `dodo.build` and the three `pdb-from-*` commands are gone, replaced
> by `dodo.rebuild()` / `dodo.build_from_sequence()` and a single `dodo` command. See
> [Migrating from 1.x](#migrating-from-1x); everything that changed is in
> [CHANGELOG.md](CHANGELOG.md).

## Installation

Requires Python 3.10 or newer. It is recommended to make an environment for DODO. For example,
if you use conda...

```bash
conda create --name dodo python=3.11
conda activate dodo
```

Then you can install DODO in the environment!

```bash
pip install git+https://github.com/idptools/dodo.git
```

The base install depends on **numpy, scipy, numba, tqdm, getSequence, xtclib, and sparrow**.

## Command line

One command with subcommands.

```bash
# Rebuild a local structure
dodo rebuild AF-P04637-F1-model_v6.pdb -o p53_dodo.pdb

# Download from the AlphaFold database and rebuild
dodo fetch P04637 -o p53_dodo.pdb
dodo fetch "human p53" -o p53_dodo.pdb        # names work out of the box

# Build a disordered region from sequence alone
dodo sequence GRNQNGGGYQNYNNQGYQGHGGQHQNNYNQYPCNYFGPGYNN -o my_idr.pdb

# Just tell me what you think my structure looks like
dodo regions AF-P04637-F1-model_v6.pdb

# Which folded domains of a complex will be held together
dodo units complex.cif

# Check the geometry of any structure, DODO's output included
dodo validate p53_dodo.pdb

# Put a backbone on a coarse-grained, alpha-carbon-only model (or its trajectory)
dodo add-backbone model_ca.pdb -o model_backbone.pdb
```

### Shared flags

Shared by the commands that build — `rebuild`, `fetch`, `sequence`. `regions` takes only
`-s/--strategy`, `--scores` and `-q`; `validate` takes only `--max-findings`, `--no-clashes` and
`--no-bonds`. Neither accepts `-o` or any of the build flags below. `rebuild` also takes the
flags for [complexes and missing residues](#complexes-and-structures-with-unresolved-residues),
and `add-backbone` has its own, listed in the
[guide](docs/guide.md#alpha-carbon-models-and-trajectories).

| Flag | Default | Meaning |
|---|---|---|
| `-o`, `--out` | *required* | Output path. The extension chooses the format: `.pdb`/`.ent` write PDB, `.cif`/`.mmcif` write mmCIF, and either may be followed by `.gz`. Any other name is refused before anything is built, as is a path that cannot be written or that is the input file. See [multi-model output](#multi-model-output) for which to use in which viewer |
| `-m`, `--mode` | `predicted` | Target dimension as a multiplier on the predicted end-to-end distance |
| `-n`, `--models` | `1` | Number of conformers. Folded domains are positioned once and held fixed across all models; only the disordered regions differ |
| `-s`, `--strategy` | `auto` | How to identify regions: `auto`, `density`, `contact`, `plddt` |
| `--seed` | none | Makes output reproducible |
| `--backbone` / `--no-backbone` | **on** | Place N, C and O on the rebuilt regions, inferred from the alpha carbons; `--no-backbone` writes alpha carbons only |
| `--ca-only` | off | Alpha carbons only, folded domains included |
| `-b`, `--annotate-regions` | off | Encode region type in the B-factor column, for colouring |
| `--no-conect` | off | Omit CONECT records — **not recommended**, see [below](#why-conect-records-matter) |
| `-q`, `--quiet` | off | Suppress the per-region report, the progress indicator and DODO's `note:` lines |
| `--cache-structures` (`fetch` only) | off | Keep the downloaded AlphaFold model on disk; otherwise it is deleted when the command exits |

### Caching

**Downloaded structures are not kept.** `dodo fetch` downloads to a temporary directory and
deletes it on exit; pass `--cache-structures` to keep them.

**ALBATROSS predictions are cached, and this one is on by default. However, we won't destroy
your disk.** The reason is speed: a cache miss has to import sparrow, which pulls in parrot and
torch, and on a 912-residue structure that takes about 1.4 s against 0.16 s of actual rebuilding.

| | full `dodo rebuild` |
|---|---|
| prediction cache warm | **0.63 s** |
| prediction cache disabled | **2.06 s** |

The very first run after installing is slower again, once: numba compiles DODO's geometry kernels
and stores them (5.3 s for the same command on the same machine, 0.63 s from then on).

An entry is 116 bytes, and rebuilding the entire AlphaFold human proteome — all 23,587
structures — filled 1.07 MB. The cache is capped at 10 MiB, lives at `~/.cache/dodo/` (or the
platform equivalent; `DODO_CACHE_DIR` moves it), and is switched off with `--no-cache` or
`DODO_NO_CACHE=1`. The [guide](docs/guide.md#caching) has the rest.

### Exit status

| Status | Meaning |
|---|---|
| `0` | success |
| `1` | error: unreadable input, a refused value or output path, nothing could be built |
| `2` | completed, but not clean: part of the structure was not rebuilt (most often a region of 10 residues or more), `validate` found something, or `add-backbone` left a residue without a backbone |
| `64` | the command line itself was wrong: an unknown flag, or a number out of range such as `--seed -5` |
| `130`, `141` | interrupted; the reader of the output went away, as in `dodo regions x.pdb \| head -1` |

A region shorter than 10 residues that could not be rebuilt is reported and left as it arrived,
and does not fail the run — a few residues of AlphaFold geometry do not spoil a rebuild, whereas a
long extended region does. An error is one line; if it is an internal one, `--debug` (or
`DODO_DEBUG=1`) shows the traceback.

## Python API

```python
import dodo

report = dodo.rebuild("AF-P04637-F1-model_v6.pdb", mode="expanded", n_models=10, seed=0)
print(report.summary())
dodo.write_pdb(report.models, "p53_dodo.pdb")
```

`rebuild()` returns a `RebuildReport` rather than writing a file, so you can inspect what
happened before committing to output:

```python
report.ok  # True if every region that matters was rebuilt (see below)
report.models  # list[Structure] -- the conformers
report.failures  # regions that could not be built, each with a reason
report.assignments  # what DODO decided was folded vs disordered, with the evidence
report.outcomes  # per region per model: target, achieved dimension, or why it failed
```

From sequence alone:

```python
report = dodo.build_from_sequence("GRNQNGGGYQNYNNQGYQGHGG", n_models=5, seed=0)
```

### Working with the pieces directly

Every stage is separately usable, which is the point of the rewrite:

```python
from dodo.io import read_structure, write_pdb
from dodo.regions import assign_regions, Strategy
from dodo.construct import target_dimensions

structure = read_structure("model.cif")  # PDB or mmCIF, gzip fine
assignment = assign_regions(structure, strategy=Strategy.PLDDT)[0]
print(assignment.describe())  # one line per chain, as `dodo regions` prints
print(assignment.score, assignment.threshold)  # the evidence behind every boundary

target = target_dimensions("GSGSGSGS" * 18, mode="compact")
print(target)  # 55.9 A (compact, 0.7x of 79.8 A) via albatross over 144 residues
```

The core `Structure` is a struct-of-arrays type: one coordinate array, with `Domain` and
`Chain` as zero-copy views into it. Indices are 0-based positional throughout; PDB numbering is
carried as data and never used as an index. Spans are half-open `[start, stop)`.

## How it works

The order of these steps is not incidental — it's the algorithm.

1. **Identify** folded domains, IDRs, and loops (IDRs tethered at both ends inside a *single*
   folded domain), using the all-atom density metric.
2. **Predict** each IDR's end-to-end distance with ALBATROSS. Loops get no prediction — their
   span is already dictated by the folded-domain geometry they bridge.
3. **Reposition the folded domains.** Translate and rotate each one as a rigid body so that
   consecutive domains sit at the predicted end-to-end distance of the IDR between them.
4. **Rebuild loops.**
5. **Rebuild connecting IDRs** between folded domains.
6. **Rebuild terminal IDRs.**
7. **Place the backbone** — N, C and O — on what was rebuilt.

Steps 4–6 run in that order because that is decreasing order of constraint: a loop is pinned at
both ends inside one domain, a connecting IDR is pinned between two domains that have already
been positioned for it, and a terminal IDR is free at one end and can go almost anywhere.

**Folded-domain atoms are never rebuilt.** They come from AlphaFold (or AlphaFold3, or a
crystal structure, or wherever else) and are trusted. A domain only ever moves as a rigid body, and
DODO checks that after each domain is repositioned.

## The backbone

By default DODO places **N, C and O** on the rebuilt regions, inferred from the alpha carbons
alone: consecutive alpha carbons largely determine where the peptide unit between them sits.
DODO looks that up in a table measured from real backbone, then settles each unit's one remaining
degree of freedom against bond angles, clashes and φ/ψ together. Every bond length inside a
rebuilt region is exact by construction. Side chains are still not built, and `--no-backbone`
gives alpha carbons only.

**The seams are pinned.** Where a rebuilt region meets a folded domain, the folded residue's own
backbone atoms fix the peptide plane the two share, so the first and last rebuilt alpha carbons
are placed where that plane allows rather than sampled, and the seam's N, C and O are built
planar and trans. Folded-domain atoms remain untouched. A seam that cannot be built to real
peptide geometry is reported on `RebuildReport.backbone_seams` rather than hidden. The geometry
and the measurements are in the
[guide](docs/guide.md#backbone-reconstruction---backbone----no-backbone).

## Build modes

Modes are **multipliers on the predicted end-to-end distance**:

| Mode | Factor |
|---|---|
| `super_compact` | 0.4× |
| `compact` | 0.7× |
| `normal` / `predicted` | 1.0× |
| `expanded` | 1.3× |
| `super_expanded` | 1.6× |
| `max_expansion` | 2.0× |

**This changed from 1.x**, where a mode was a fixed number of Ångströms per residue. Real IDR
dimensions scale as roughly $N^{0.5}$ to $N^{0.6}$, not linearly, so the same mode name now gives
a different structure — see [Migrating from 1.x](#migrating-from-1x).

**No mode can exceed what the chain can physically span.** A region of `N` residues has `N - 1`
virtual CA–CA bonds of 3.81 Å, so DODO caps every target at **95% of that contour length** and
warns when it has to; a chain at exactly its contour length is a straight rod with one
conformation, leaving the sampler no freedom to avoid a clash. At the other end, a target is
never set below what real chains of that length span, and a region of fewer than five residues
gets no prediction at all — its target comes from geometry and measured chains instead. Either
way the report carries a note; see the
[guide](docs/guide.md#very-short-regions-and-non-standard-residues).

## Region identification

Four strategies behind one flag:

- **`density`** — DODO's original all-atom density metric: all-atom pairs within 8 Å per
  residue, thresholded at 480. **This is the method DODO was built and validated on**.
- **`contact`** — a CA-only alternative. Composition-free (every residue has exactly one CA)
  and invariant to whether side chains are modelled, which the density score is not. Useful for
  comparison and for input without side chains, but it is not the validated method.
- **`plddt`** — AlphaFold's own per-residue confidence, from the B-factor column. Cheap, but
  density is DODO's validated default, so this is an explicit opt-in.
- **`auto`** (default) — `density` for all-atom input, `contact` when the input has no side
  chains at all, CA-only or full-backbone alike (a pair count can't be compared against a
  threshold tuned on packed cores). The choice is made chain by chain, so a CA-only chain beside
  an all-atom one gets `contact` while its neighbour gets `density`. It never picks pLDDT on its
  own, and it says so whenever it picks anything other than `density`; on all-atom input, the
  expected case, it stays quiet.

Every assignment keeps its score profile and threshold, so a boundary you disagree with can be
audited rather than just re-run with different numbers.

### Checking the call before you rebuild

`dodo regions` runs region identification and stops: it reads the structure, prints what it
found, and writes nothing. Nothing is predicted, so it takes about a third of a second on a
912-residue model. Seeing what DODO will treat as disordered *before* it rebuilds anything is the
point.

```bash
dodo regions tests/data/structures/dnmt3a.pdb
# chain A: IDR 1-282; FD 283-432 (loops: 383-393); IDR 433-473; FD 474-912
```

One line per chain, in the input file's own residue numbers. `383-393` is reported *inside*
`FD 283-432` because it is a loop — an IDR tethered at both ends within that one domain. Region
lines go to **stdout** and `note:` lines to **stderr**, so the command is scriptable. `--scores`
prints the per-residue profile behind a boundary you doubt, and the `-s` you settle on goes
straight to `rebuild`:

```bash
dodo rebuild tests/data/structures/dnmt3a.pdb -s plddt -o dnmt3a_dodo.pdb
```

(Those files are the regression fixtures, so reproducing these lines needs a git clone.) The
guide [compares the strategies](docs/guide.md#comparing-the-strategies) on this structure and
[lists what each note means](docs/guide.md#reading-the-notes).

### Specifying the regions yourself

The metrics above are a convenience, not a requirement. If you already know where your domains
are — from a paper, a UniProt annotation, or your own judgement — state them and DODO will build
exactly that, running no metric at all. Give each chain a list of `(kind, start, stop)` regions,
then rebuild with `strategy="preset"`:

```python
import dodo

structure = dodo.read_structure("model.pdb")
dodo.assign_regions_from_spec(
    structure,
    {
        "A": [
            ("idr", 1, 282),  # rebuilt
            ("folded", 283, 912),  # moved as a rigid body, never regenerated
        ],
    },
)
report = dodo.rebuild(structure, strategy="preset", seed=0)
dodo.write_pdb(report.models, "my_regions.pdb")
```

Three rules:

1. **The regions must tile the chain.** Every residue belongs to exactly one region — no gaps, no
   overlaps. A gap is rejected, not silently filled.
2. **Bounds are inclusive residue numbers, exactly as the input file numbers them** — the same
   numbering `dodo regions` prints.
3. **`folded` is a promise, not a request.** A folded region's atoms are never regenerated; it is
   only moved as a rigid body. Everything you mark `idr` is rebuilt from scratch.

A folded domain can also carry loops to rebuild, as a fourth element:
`("folded", 283, 912, [(433, 473)])`. This is a Python-only path; it replaces v1's
`regions_dict=`. Loops, multi-chain specs and the full list of rejections are in the
[guide](docs/guide.md#overriding-the-regions).

## Complexes, and structures with unresolved residues

### The complex has to survive the rebuild

DODO moves folded domains so each linker can reach its predicted end-to-end distance. On one
chain that is the whole point. Across chains it would take the complex apart — so folded domains
that pack against each other are grouped into a **rigid unit**, and a unit moves as one body or
not at all. Two atoms in the same unit are the same distance apart in the output as in the input,
exactly. Check the grouping before you spend a build on it:

```bash
dodo units complex.cif
```

```
3 rigid unit(s) over 6 folded domain(s); 1 hold more than one
  unit 0: A:193-222, A:473-912, B:193-222, B:473-912 [interface (344 residue contacts); interface (4 residue contacts)]
  unit 1: A:281-433
  unit 2: B:281-433
  3/7 contact(s) locked
```

Whether the arrangement of the folded domains is a guess DODO may improve on or a measurement it
must not touch is what `--units` names:

| `--units` | What it does |
|---|---|
| `predicted` | An AlphaFold model. Domains joined by a linker are repositioned to the linker's predicted end-to-end distance; domains in contact **across chains** move together, so a predicted complex stays a complex. |
| `experimental` | A crystal or cryo-EM structure. **Nothing that arrived with coordinates is moved or rebuilt** — only the residues filled in from a reference sequence are built. |
| `auto` (default) | Picks one of the two above from the file, and says which it chose. |
| `chains` | Holds every folded domain where it is, as `experimental` does, but still rebuilds the disordered regions the file models. |
| `none` | Covalent rules only — the behaviour before rigid units existed. |

`auto` decides from the file, not from a guess about the science — a declared experimental
method, residues filled in from a reference, or a numbering gap too wide to be a bond all mean
`experimental` — and a note always says which it chose and why.

**One consequence to expect.** `experimental` rebuilds only residues that were *inserted*, so an
experimental structure given without a reference sequence — or any file with a numbering gap —
comes back with nothing rebuilt, exit status 0, and a note saying so and why. Supply the sequence
(below) to build what is missing, or pass `--units predicted` to re-sample the disordered regions
the file does model. A single chain with one folded domain per unit is unaffected by any of this.

`--min-residue-pairs` (default 3) and `--contact-radius` (default 5 Å) set what counts as packed,
on `units` and `rebuild` alike, and `--lock-intra-chain-interfaces` also holds two touching
domains of the *same* chain, which `predicted` otherwise re-samples. The
[guide](docs/guide.md#complexes) covers all of it, and what the report says.

### Residues the structure never modelled

A crystal or cryo-EM structure contains what could be resolved, and what could not be resolved is
usually the disordered region you wanted rebuilt. Give DODO the full-length sequence and it
inserts every residue the file does not show, and builds it:

```bash
dodo rebuild 7R5J.cif --fasta 7R5J.fasta -o filled.cif
```

The FASTA can name chains the way the RCSB does or simply as `>X`; a chain no header names is
matched on its own sequence. `--fill-missing` falls back to the sequence the file itself
declares. A run inserted strictly inside a folded domain becomes a **loop**, rebuilt between two
fixed anchors; anywhere else it extends or creates a disordered region. A gap the missing
residues cannot physically span is reported rather than attempted. Write mmCIF when chain ids
are longer than one character. Chain matching and what is refused are in the
[guide](docs/guide.md#structures-with-unresolved-residues).

## Alpha-carbon models and trajectories

Have a coarse-grained model — one bead per residue, a CA-only PDB, a STARLING ensemble — and want
a backbone on it? `dodo add-backbone` runs DODO's backbone step on its own. N, C and O are
inferred for every residue, chain by chain, with the same placement and refinement the rebuilt
regions get, and an alpha carbon stays exactly where it is unless no backbone can be built on it
(below). A multi-model PDB or mmCIF gets one
backbone per model, and so does every frame of a GROMACS `.xtc` trajectory over the same atoms.
Frames are independent, so they are built in parallel when there are enough of them to be worth
it.

```bash
dodo add-backbone model_ca.pdb -o model_backbone.pdb
dodo add-backbone ensemble_ca.pdb -o ensemble_backbone.pdb                      # every model, one MODEL each
dodo add-backbone system_ca.pdb -t run.xtc --frames ::10 -o every_tenth.pdb     # one MODEL per frame
dodo add-backbone system_ca.pdb -t run.xtc -o run_backbone.xtc                  # plus run_backbone.pdb, the topology
```

The same from Python. Here the alpha-carbon model is made on the spot from an all-atom file; any
CA-only model will do:

```python
import dodo
from dodo.io import read_structure, write_pdb

write_pdb(read_structure("model.pdb"), "model_ca.pdb", ca_only=True)

trace_report = dodo.rebuild_backbone("model_ca.pdb")
print(trace_report.summary())
trace_report.write("model_backbone.pdb")
```

Trajectories are read and written with [xtclib](https://github.com/holehouse-lab/xtclib), which is
installed with DODO. A chain is cut wherever two consecutive residues are not bonded — a gap in the numbering, or alpha carbons
too far apart in every frame.

**Alpha carbons no backbone can be built on are moved first, by the least that will do.** A
coarse-grained simulation's virtual bonds scatter around 3.8 Å and a diffusion model's go
anywhere, and where two bonded alpha carbons are a distance apart that no peptide spans, what
gets built across them is not a protein backbone. By default those alpha carbons are nudged until
one fits and the summary says how many moved and how far: on a coarse-grained simulation
trajectory, one peptide bond in seven outside what `dodo validate` accepts became none, for a
root-mean-square movement of 0.07 Å. A trace that is already sound is not touched — a
7,781-residue cryo-EM structure comes back bit for bit. `--adjust-ca off` moves nothing, and
`--adjust-ca strict` goes further, for the output of a generative model. The rules, what the
report counts and the output formats are in the
[guide](docs/guide.md#alpha-carbon-models-and-trajectories).

## Multi-model output

`-n 10` writes ten conformers as MODEL/ENDMDL frames. The folded domains are positioned once
and held fixed across every model, so a viewer flicking between frames sees only the disordered
regions move. A predicted end-to-end distance is the **mean of a distribution**, so each model
draws its own target from the ideal-chain radial distribution
$P(R) \propto R^2 e^{-3R^2/2\langle R^2\rangle}$ and the ensemble mean still matches the
prediction. (In 1.x every model was built to one dimension.) Two things worth knowing: a
*connecting* IDR's span is fixed by its anchors, so across models its path varies but its span
cannot, while a *terminal* IDR does scatter; and a **single** model is steered to the predicted
distance itself, not to a random draw around it.

The output format follows the `-o` extension: `.pdb`/`.ent` or `.cif`/`.mmcif`, either
optionally followed by `.gz`.

**Opening an ensemble in VMD? Write PDB.** VMD's mmCIF reader loads every model into a *single*
frame, so a multi-model `.cif` opens as all conformers overlaid at once. That is a VMD
limitation, not a problem with the file — PyMOL and ChimeraX read the models from either format
— and `dodo` prints a reminder whenever it writes a multi-model mmCIF. More in the
[guide](docs/guide.md#output-files).

## Reproducibility

Everything stochastic takes a seed. Same seed, same version, bit-identical output:

```bash
dodo rebuild model.pdb -o out.pdb --seed 42
```

## Why CONECT records matter

DODO writes CONECT records by default, and you should leave them on. They matter most under
`--no-backbone`: CA–CA spacing is 3.81 Å, past the automatic bond-detection cutoff in both VMD and
PyMOL, so without CONECT an alpha-carbon-only region renders as a cloud of disconnected dots. With
the backbone on (the default) a viewer can find the real N–CA and CA–C bonds for itself, but the
records still declare the chain explicitly rather than leaving it to each viewer's heuristics.

## Current limitations

1. **Conformations aren't scientifically useful.** They are improved over V1, which used a
   random walk: the walk is now a self-avoiding, angle-constrained growth walk that hits the
   predicted dimensions and produces a spread of distinct conformers across models. But it is a
   geometric sampler, not a force field, so that spread is not a thermodynamic ensemble and is
   not a substitute for a simulation.

2. **Rebuilt IDRs do not contain side chains.** They **do now contain the entire backbone** —
   N, CA, C, O by default, with `--no-backbone` for alpha carbons only. The regions DODO leaves
   alone keep every atom.

3. **Complexes are protein-only.** A structure with a non-protein chain in it (DNA, RNA) is
   refused: the error names the chain and gives the one-line selection that drops it. Ligands
   and metals are dropped by the reader, with a note, so a zinc at an interface is not in the
   output. Modified residues such as selenomethionine are kept; terminal caps (ACE, NH2) are
   dropped with a note.

4. **Rebuilt regions have no cis peptides and no proline-specific geometry.** The walk builds
   every virtual CA–CA bond at 3.81 Å, the trans value, whatever the sequence. (`add-backbone`
   is different: it builds on the alpha carbons it is given, cis units included.)

5. **Anchor alpha carbons are exempt from clashing.** Rebuilding a region means attaching it to
   the fixed residues on either side, so those *anchors'* alpha carbons are always exempt from
   clash checking. There is no version of the algorithm without this.

6. **Non-neighbouring alpha carbons may come as close as 3.20 Å.** That is the clash distance
   the walk holds between alpha carbons, and it is tight: two alpha carbons 3.2 Å apart can carry
   backbone atoms closer together than real structures show. This is the main source of the few
   steric clashes left in a fresh rebuild. The rebuild's own summary says how many pairs it left
   and where the closest is, `dodo validate` lists them, and the measured rates are in
   [the validation notes](docs/validation.md).

## Migrating from 1.x

**2.0 breaks the 1.x API deliberately.** The three changes that bite hardest:

1. **Build modes mean something different, so your figures will change.** 1.x modes were
   Ångströms *per residue*; 2.0 modes are *multipliers on the predicted end-to-end distance*.
   Short regions come out **larger** than 1.x made them, long ones smaller, crossing over near 80
   residues. Regenerating a 1.x figure will not reproduce it.

   | Mode | 1.x (Å per residue) | 2.0 (× predicted) |
   |---|---|---|
   | `super_compact` | 0.3 | 0.4× |
   | `compact` | 0.55 | 0.7× |
   | `normal` | 0.8 | 1.0× |
   | `predicted` | *(used the prediction)* | 1.0× |
   | `expanded` | 1.05 | 1.3× |
   | `super_expanded` | 1.3 | 1.6× |
   | `max_expansion` | 1.65 | 2.0× |

2. **The entry points are gone**, replaced by one command and two functions: `pdb-from-pdb`,
   `pdb-from-name` and `pdb-from-sequence` are now `dodo rebuild`, `dodo fetch` and
   `dodo sequence`.
3. **Functions return a report** instead of returning `None` and printing, so a script can tell
   whether a region was actually rebuilt:

```python
# 2.0
import dodo

report = dodo.rebuild("model.pdb", mode="expanded", n_models=10, seed=0)
print(report.summary())  # what happened, per region
dodo.write_pdb(report.models, "out.pdb")
```

Every renamed or removed command, flag and argument is tabulated in
[CHANGELOG.md](CHANGELOG.md#migrating-from-1x).

## Copyright

Copyright (c) 2023-2026, Ryan Emenecker — Holehouse Lab

#### Acknowledgements

Originally based on the
[Computational Molecular Science Python Cookiecutter](https://github.com/molssi/cookiecutter-cms)
version 1.1.
