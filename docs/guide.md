# Using DODO

## The command line

One command, with subcommands.

```bash
# Rebuild a local structure
dodo rebuild AF-P04637-F1-model_v6.pdb -o p53_dodo.pdb

# Download from the AlphaFold database and rebuild
dodo fetch P04637 -o p53_dodo.pdb
dodo fetch "human p53" -o p53_dodo.pdb        # names work out of the box

# Build a disordered region from sequence alone
dodo sequence GRNQNGGGYQNYNNQGYQGHGGQHQNNYNQYPCNYFGPGYNN -o my_idr.pdb

# Report what DODO thinks your structure looks like, without rebuilding
dodo regions AF-P04637-F1-model_v6.pdb

# Check any structure's geometry
dodo validate p53_dodo.pdb

# Report which folded domains will be held together, without rebuilding
dodo units complex.cif

# Put a backbone on an alpha-carbon-only model
dodo add-backbone model_ca.pdb -o model_backbone.pdb
```

### Exit status

One table for every command:

| Status | Meaning |
|---|---|
| `0` | success |
| `1` | error: unreadable input, a refused value or output path, a build that produced nothing, an internal error |
| `2` | completed, but not clean: `validate` found something, part of the structure was not rebuilt, or `add-backbone` left a residue without a backbone |
| `64` | the command line itself was wrong: an unknown flag or choice, or a number out of range (`--seed -5`, `-n 0`, `--contact-radius -1`, `-j 0`) |
| `130` | interrupted |
| `141` | whatever was reading the output went away, as in `dodo regions x.pdb \| head -1` |

For `rebuild`, `fetch` and `sequence`, `2` means `report.ok` is false, which most often is a
region of 10 residues or more that could not be rebuilt. A shorter region that could not be
rebuilt is reported and left as it arrived, and does not fail the run — a few residues of
AlphaFold geometry do not spoil a figure, whereas a long extended region does. A region left
alone because it is shorter than the minimum length is not a failure at all.

`64` exists so that a script testing `$? -eq 2` can tell "the structure has problems" from "the
command was wrong". Only what the argument parser itself checks is a usage error: a malformed
`--frames` selection or an output name with the wrong extension is an ordinary error, status `1`.

What `141` does depends on which stream lost its reader, because the two carry different things.
stdout carries the result, so when its reader goes the command stops at once. stderr carries
commentary, so when only its reader goes — `dodo rebuild x.pdb -o y.pdb 2>&1 | head -3` — the
build finishes and the file is written, and the command then exits `141` where it would have
exited `0`. A status that says more (`1`, `2`, `64`) is kept.

Errors are one line on stderr, starting `dodo:`. An error DODO did not anticipate is reported the
same way, as an internal error with the address to report it at; `--debug` (before or after the
subcommand), or `DODO_DEBUG=1` in the environment, shows the Python traceback instead.

### Shared flags

Shared by `rebuild`, `fetch` and `sequence`:

| Flag | Default | Meaning |
|---|---|---|
| `-o`, `--out` | *required* | Output path; the extension chooses the format — see [Output files](#output-files) |
| `-m`, `--mode` | `predicted` | Multiplier on the predicted end-to-end distance |
| `-n`, `--models` | `1` | Number of conformers |
| `-s`, `--strategy` | `auto` | Region identification: `auto`, `density`, `contact`, `plddt` (not on `sequence`) |
| `-e`, `--engine` | `walk` | Conformation engine. `walk` is the only one |
| `--seed` | none | A whole number of 0 or more; makes output bit-identical |
| `--backbone` / `--no-backbone` | **on** | Place N, C and O on the rebuilt regions; `--no-backbone` writes alpha carbons only — see below |
| `--ca-only` | off | Alpha carbons only, folded domains included |
| `-b`, `--annotate-regions` | off | Encode region type in the B-factor column, for colouring |
| `--no-conect` | off | Omit the connectivity records (CONECT in PDB, `_struct_conn` in mmCIF) — **not recommended**, see below |
| `--no-cache` | off | Do not read or write DODO's per-user cache — see [Caching](#caching) |
| `-q`, `--quiet` | off | Suppress the per-region report, the progress indicator and DODO's notes |
| `--cache-structures` | off | `fetch` only: keep the downloaded model on disk — see [Caching](#caching) |

`rebuild` also takes `--fasta`, `--fill-missing`, `--units`, `--lock-intra-chain-interfaces`,
`--min-residue-pairs` and `--contact-radius`, described under [Complexes](#complexes) and
[Structures with unresolved residues](#structures-with-unresolved-residues). `regions` takes
`-s`, `--scores` and `-q`; `units` takes `-s`, `-q` and the same complex and missing-residue flags
as `rebuild`; `validate` takes `--max-findings`, `--no-clashes` and `--no-bonds`.

### Output files

The extension of `-o` chooses the format, and it is strict: `.pdb` or `.ent` write PDB, `.cif` or
`.mmcif` write mmCIF, and either may be followed by `.gz`, which writes real gzip that DODO reads
back. Any other name — `out.xyz`, a name with no extension, `out.xtc` on anything but
`add-backbone` — is refused:

```text
dodo: Cannot write 'out.xyz': `dodo rebuild` writes PDB (.pdb, .ent) or mmCIF (.cif, .mmcif), either optionally followed by .gz, and '.xyz' is none of those.
```

The output is checked **before** anything is built, so a mistyped directory or a read-only file
costs a second rather than a rebuild. An output path that is the input structure is refused too;
DODO does not overwrite the file it was given.

**Several models, and VMD.** A PDB file carries conformers as `MODEL`/`ENDMDL` frames and an
mmCIF file as one `_atom_site` loop keyed by `pdbx_PDB_model_num`. Both are correct, and PyMOL,
ChimeraX and most tools read the models from either. VMD is the exception for mmCIF: its reader
loads every model into a *single* frame, so a multi-model `.cif` opens as all conformers overlaid
at once instead of a trajectory you can step through. That is a VMD limitation, not a problem
with the file — VMD does the same to the PDB's own deposited NMR ensembles (1L2Y's 38 models load
as one frame). So write PDB for an ensemble you will open in VMD; for PyMOL or ChimeraX either
works, and mmCIF is the better choice for very large single models, where PDB's fixed-width
columns run out of room. A *single*-model `.cif` opens fine in VMD, and `dodo` prints a reminder
whenever it writes a multi-model mmCIF. (VMD 2.0 is in the works; whether it will read several
models from a `.cif` is not yet known. The limitation is confirmed for VMD before 2.0.)

### What is printed where

Results go to **stdout**: the region lines of `dodo regions`, the unit table of `dodo units`, the
report of `dodo validate`. Everything else goes to **stderr**: the rebuild summary, `note:` lines,
`wrote ...`, and errors. Every remark DODO makes about a run is a `note:` line — warnings raised
inside the library are shown that way too rather than as Python warnings. On the commands that
write a file (`rebuild`, `fetch`, `sequence`, `add-backbone`) `-q` silences all of them, and a
`-q` run that succeeds prints nothing at all; on `regions` and `units`, which exist to print,
`-q` only suppresses the progress indicator. Notes stay with the lines they describe when both
streams go to one pipe or file. A note that comes from *writing* the file, such as chain ids
renamed to fit the PDB format, is printed after the `wrote ...` line. In a rebuild summary of a
multi-chain structure, a note about a chain names it, and one that applies to several chains is
printed once with all of them in front: `note: chains S, Z: no folded domain found; the whole
chain is treated as disordered`.

### Caching

DODO caches two things per user, and only the first is on by default. `--no-cache` (or
`DODO_NO_CACHE=1`) turns off both:

- **ALBATROSS predictions — on by default**, keyed by sequence hash and sparrow version. About
  116 bytes each. This one is worth more than it looks: the first prediction in a process imports
  sparrow, parrot and torch, which measures **1.2 s against 0.16 s of actual rebuilding** for a
  912-residue structure. A cache hit returns before sparrow is imported at all, so a repeat run
  never loads torch — measured end to end on `dodo rebuild`, 0.63 s against 2.06 s.

  The disk cost is genuinely negligible: rebuilding the entire AlphaFold human proteome (23,587
  structures) produced 9,172 entries totalling **1.07 MB**. It is nonetheless **capped at 10 MiB**,
  about ten times that, with the oldest entries dropped first — a backstop against a pathological
  workload rather than something normal use will meet.
- **Downloaded structures — off by default, opt in with `dodo fetch --cache-structures`.** Mean
  0.25 MB and largest 1.51 MB, measured over 259 AlphaFold models. Individually small, but they
  accumulate on disk unnoticed, so DODO does not keep them unless you say so: without the flag the
  model is downloaded to a temporary directory and deleted when the command exits. Either way the
  path it used is printed on every fetch, so you can see which happened.

Neither cache can change a result: predictions are deterministic per sequence, and the key includes
the sparrow version so an upgrade that changes the network invalidates them rather than serving
stale values.

Both live under one per-user directory — `~/Library/Caches/dodo` on macOS,
`$XDG_CACHE_HOME/dodo` or `~/.cache/dodo` elsewhere, `%LOCALAPPDATA%\dodo\Cache` on Windows —
and `DODO_CACHE_DIR` puts it somewhere else.

One more start-up cost is not a cache DODO manages: the first run after an install compiles
DODO's numba kernels, once, and numba stores the result. Measured on the same 912-residue
rebuild, that first run takes 5.3 s and every later one 0.63 s.

### The progress indicator

One line on stderr, relabelled as the rebuild moves through its stages:

```text
reading 7R5J-assembly1.cif: 4.21M records [01:43]
identifying regions:  62%|██████    | 503/808 chains [00:55]
filling in unmodelled residues:  88%|████████▊ | 711/808 chains [01:24]
finding rigid units: 9.4k domain pairs [00:02]
positioning folded domains:  41%|████      | 760/1841 steps [00:28]
rebuilding (model 2/5):  17%|█▋        | 41.0k/241k res [03:12]
```

Every stage is covered, including reading the file, which on a large assembly is the longest
single wait — measured on the 597 MB, 4.9-million-atom nuclear pore, 125 s of the run happens
before region identification even starts. Every stage also *advances*, not just announces
itself: a bar only redraws when something moves, so a stage that sets a label and then works
silently leaves a frozen line, which is worse than no line at all.

Within the rebuild stage the count is weighted by residues rather than by region, because region
lengths span two orders of magnitude and a per-region bar sits still through the slowest part.
The same bar is relabelled `placing backbone` while each model's backbone is built.

It is shown when stderr is a terminal, suppressed automatically when output is piped, and
suppressed by `-q`. From the Python API, pass `progress=True` or `progress=False` to override.
`dodo regions` and `dodo units` show it too — they are the commands you point at a large
structure first — and so does `dodo add-backbone`.

### Build modes

Each mode is a multiplier on the ALBATROSS-predicted end-to-end distance, so it means the same
thing at any chain length.

| Mode | Multiplier |
|---|---|
| `super_compact` | 0.4× |
| `compact` | 0.7× |
| `normal`, `predicted` | 1.0× |
| `expanded` | 1.3× |
| `super_expanded` | 1.6× |
| `max_expansion` | 2.0× |

**The target is hit to within 10%, not exactly.** That allowance is deliberate rather than
sloppy: ALBATROSS's own predictions are good to a few percent, and the analytical estimate used
when it cannot be is looser still, so insisting on tighter agreement would be precision
theatre. In practice the walk does much better — measured over dnmt3a, arf19 and p300 at seeds
0–11, the 60 regions steered to a target land within 0.85% of it at the median and 1.98% at the
worst. The run summary names any region that uses more than half the allowance, so you never have
to take the fit on trust.

This applies to regions with a **free end**, which are the ones a target is aimed at. A region
pinned between two folded domains has no target to hit: its span is whatever the anchor positions
dictate, so DODO reports it as a span rather than scoring it against a number it was never steered
to — `end-to-end 50.5 A (set by its anchors, 47.6 A apart; predicted 47.6 A)`, the measured
separation of the anchors and the prediction each under its own name. That is also why the
domains are moved first — step 3 puts the anchors at the predicted distance, and the linker is
then built to fit them.

A mode is a multiplier, but **no mode can exceed what the chain can physically span.** A region of
`N` residues has `N - 1` virtual CA–CA bonds of 3.81 Å, so its end-to-end distance can never exceed
`(N - 1) × 3.81 Å` — the fully extended contour length. Asking for more would mean breaking bonds.

DODO caps every target at **95% of the contour length** and warns when it has to. The 5% margin is
not timidity: a chain at exactly its contour length is a straight rod with one conformation, leaving
the sampler no freedom to avoid a clash.

This bites `max_expansion` on short regions, because the prediction it multiplies grows as roughly
`N^0.5` to `N^0.6` — 0.52 in the analytical law, 0.58 fitted to ALBATROSS over 20–500 residues of
the generic sequence below — while the ceiling grows as `N`. Measured, with `*` marking a capped
request ("generic IDR" is `SGQNTEKDRSGQNTPKAE` repeated and cut to length):

| Region length | 95% ceiling | generic IDR | poly-E | poly-P | poly-G |
|---|---|---|---|---|---|
| 8 residues | 25.3 Å | 34 Å `*` | 39 Å `*` | 48 Å `*` | 30 Å `*` |
| 10 residues | 32.6 Å | 38 Å `*` | 46 Å `*` | 55 Å `*` | 34 Å `*` |
| 15 residues | 50.7 Å | 50 Å | 64 Å `*` | 72 Å `*` | 42 Å |
| 20 residues | 68.8 Å | 57 Å | 80 Å `*` | 86 Å `*` | 49 Å |
| 30 residues | 105.0 Å | 71 Å | 109 Å `*` | 108 Å `*` | 61 Å |
| 50 residues | 177.4 Å | 97 Å | 155 Å | 143 Å | 78 Å |

Where the cap bites depends on composition, because the prediction does: an expanded sequence like
poly-proline hits the ceiling out to about 30 residues, while poly-glycine never does. So on a short
region `max_expansion`, `super_expanded` and `expanded` can all converge on the same capped answer —
there is no more chain to give. The warning names which of the two reasons applied: the request
exceeded the contour length outright, or it was reachable only by straightening so completely that
no conformation remained.

### Very short regions and non-standard residues

Three cases where the target is not simply "prediction × mode", each of which leaves a note in
the report and on the `DimensionTarget` (`target.notes`, `target.source`, `target.clamped`):

- **A region of fewer than five residues gets no prediction.** A predicted *mean* end-to-end
  distance for one to four residues is not something a chain can have — ALBATROSS returns values
  below what the bonds allow, and negative ones for some single residues. Up to three residues the
  target is set by bond geometry; a four-residue region is asked for 9.20 Å, the mean of 19,296
  four-residue stretches of real disordered chain. `target.source` is `"geometric"`, and the
  summary says so:

  ```text
  note: chain A residues 1-3: a 3-residue region is too short for a dimension prediction to be physical (under 5 residues), so its end-to-end distance was taken from bond geometry instead.
  ```

- **A target is clamped from below as well as from above.** For a region of up to 12 residues the
  floor is the distance 99% of real stretches of that length exceed, so `super_compact` on six
  residues is raised from 5.3 to 5.95 Å; for a longer one it is 3.20 Å, as close as two alpha
  carbons may come. `target.min_achievable` holds the floor, `target.max_achievable` the ceiling.

- **Non-standard residues are substituted for the prediction only.** ALBATROSS knows the twenty
  standard amino acids. `X` is predicted as glycine, `U` as cysteine, `O` as lysine, `B` as
  asparagine, `Z` as glutamine and `J` as leucine; the residue written to the output keeps its
  own name, and `target.substituted` counts them. When more than 10% of a region is non-standard
  the prediction would be of a different sequence, so the composition-blind analytical estimate
  is used instead and the note says that.

A one-residue region has no end-to-end distance to steer and no peptide unit of its own: built
between two fixed neighbours it gets its backbone from them, but a single residue with no
neighbour at all (`dodo sequence M`) is written as an alpha carbon alone, and the summary says so.

:::{warning}
These modes meant something different in 1.x, where they were Ångströms per residue. The same mode
name gives a different structure, and short regions come out **larger** than they did. See the
changelog.
:::

### Backbone reconstruction (`--backbone` / `--no-backbone`)

DODO places alpha carbons, and then — **by default** — infers **N, C and O** for the regions it
rebuilt, from those alpha carbons alone. Pass `--no-backbone` (or `backbone=False`) for
alpha-carbon-only output. Every bond it writes inside a rebuilt region is exact; the limits are in
the bond angle at the alpha carbons of generated regions and in a handful of steric contacts, both
described below.

The idea is that a CA-only trace is far more informative than it looks. Four consecutive alpha
carbons define a pseudo-dihedral, and that angle largely determines where the intervening peptide
unit's N and C sit. DODO bins that angle at 20° and looks the offsets up in a table measured from
real backbone, then closes each carbon onto the nitrogen already placed so that every bond inside
a peptide unit is exact by construction. A second pass rotates each unit about its CA–CA axis —
the single degree of freedom it has left — to improve bond angles, steric clashes and φ/ψ
plausibility together. Turning one unit at a time can leave the peptide after a proline facing the
wrong way, most often before a glycine, so that one is also tried the other way up and kept if the
whole region scores better.

One angle is not the most a CA trace will tell you, though. Conditioning a unit on **both** the
pseudo-dihedrals that flank it — a five-carbon window rather than four — is measurably better, so
that is what ships: over the 10,907 units of the held-out frames described below, placed-atom
error falls from 0.236 to 0.231 Å for C (−2.0%) and 0.162 to 0.159 Å for N (−2.1%), each with a
paired 95% confidence interval excluding zero. The first and last units of a region, which lack a
carbon on one side, have tables of their own.

**Where the tables come from.** Two kinds of chain, because a CA trace can be either and the two
do not agree: 4,000 AlphaFold folded domains (residues with pLDDT of at least 70) and 50 of the
100 all-atom IDR simulation frames committed under `tests/data/backbone/`, pooled so that each
source carries the same total weight. The Ramachandran term the refinement scores φ and ψ with
is derived from the same data, with a separate map for glycine. Proline has its own map too, whose
folded half comes from whole AlphaFold human models instead, and so does a proline that's followed by
another one, because the second ring limits the first residue's ψ. `scripts/derive_peptide_table.py`
re-derives every constant and its docstring records the recipe; the folded-domain set is not in
the repository, so `tests/unit/test_backbone_table.py` re-derives the tables only where that set
is present (`$DODO_FOLDED_DOMAINS`) and checks the placement accuracy everywhere.

Accuracy, measured on what the tables never saw: the other 50 simulation frames, 11,057 residues
whose alpha carbons were the only input.

| Atom | Mean error | Median | 90th percentile |
|---|---|---|---|
| N | 0.13 Å | 0.10 Å | 0.24 Å |
| C | 0.17 Å | 0.13 Å | 0.31 Å |
| O | 0.47 Å | 0.35 Å | 0.91 Å |

Over all 100 frames, the 50 used for the tables included, the means are 0.133 / 0.167 / 0.475 Å,
so this is a generalization figure rather than a fit. `python
scripts/measure_backbone_accuracy.py tests/data/backbone/frames` reprints the means, and the
same figures without refinement (0.164 / 0.236 / 0.674 Å).

Oxygen is the loose one, and unavoidably: its position turns on ψ, which a CA trace constrains only
weakly. All four bond lengths are exact by construction. On these real traces the N–CA–C bond
angle comes out with a spread of 3.2° against 2.8° in the real backbone.

**A region DODO generated is not a real trace, and its angles show it.** The backbone is inferred
from the alpha carbons, and the walk's alpha carbons are a plausible chain rather than a measured
one. Over the rebuilt residues of dnmt3a, arf19 and p300 at seeds 0–2, N–CA–C has a spread of 10.5°
around a mean of 116° (the folded residues beside them: 1.9° around 112°), and 19% of rebuilt
residues are more than 15° from the ideal 111°. Bond lengths are unaffected; it is the angle at
the alpha carbon that absorbs the difference.

**Folded domains are never affected.** They keep every atom they arrived with, `--backbone` or not.
Only the regions DODO generated gain atoms, which is what makes this additive rather than a
rewrite — and `--ca-only` remains the way to strip folded domains down.

**The seams are pinned.** A peptide plane holds five atoms of two residues: CA, C and O of the
first, N and CA of the second. Where a rebuilt region *follows* a folded residue, three of the
five belong to that residue, and three points fix the plane: with ideal bond lengths and angles
the next residue's N and CA are dictated outright. So the first rebuilt alpha carbon is placed
there rather than sampled. Where a rebuilt region ends *before* a folded residue, that residue's
N and CA leave one degree of freedom — its own φ — which sweeps the last rebuilt alpha carbon
round a circle about an Ångström in radius; the walk closes onto a point of that circle, tried
first where residues of that kind (proline, glycine, the rest) actually have their φ. The seam's
N, C and O are then built from the same geometry. Folded-domain atoms never move.

Measured independently of DODO's own bookkeeping, over the 63 seam peptides of dnmt3a, arf19 and
p300 at seeds 0–2: every C–N bond is 1.329 Å, CA–C–N is 116.2° and C–N–CA 121.7–122.6°, omega is
within 9.5° of trans (median 0.0°), and the closest O…N contact is 2.24 Å. All 39 regions were
built with every seam pinned, none needed the relaxed clash pass, and nothing was reported
strained.

When a region cannot be built that way, DODO gives up as little as it can, in this order, and
the outcome says which step it reached:

1. both ends pinned, only the anchors' alpha carbons exempt from clash checking — where a region
   with a free end is first asked to land within 2% of its target, and has the target relaxed
   before anything structural is;
2. both ends pinned, with the anchors' backbone atoms exempt too (`relaxed_anchors`);
3. the dictated pin kept and the drawn one given up;
4. no pins: the seams are then wherever the walk left them (`unpinned`), and the outcome says
   they are not guaranteed.

On the fixtures every region finishes at step 1. The later steps are reached by very short gaps
inside a folded domain: of 12 three-residue gaps cut out of dnmt3a's helices and rebuilt from the
reference sequence at seed 0, 6 were built pinned, 4 with their pins given up, and 2 were not
built (reported, and left out of the output).

What the report carries for all this:

| Field | Meaning |
|---|---|
| `RegionOutcome.pinned` | which ends were pinned: `"n_anchor"`, `"c_anchor"` |
| `RegionOutcome.unpinned` | ends that could have been pinned and were not, because the region could not be built that way |
| `RegionOutcome.pin_contact` | a pinned residue sits inside the contact distance of an atom already in place; the pin is kept, and `reason` names the atom and the distance |
| `RegionOutcome.relaxed_anchors` | the region needed the anchors' backbone atoms exempted |
| `RegionOutcome.unconstrained_junctions` | anchors with no fixed residue beyond them, so the angle at the junction could not be constrained |
| `RebuildReport.backbone_seams` | one `SeamStrain` per model per seam that could not be built to real peptide geometry |

A `SeamStrain` has `residue`, `side`, `bond_length`, `ca_c_n_angle`, `c_n_ca_angle`, `omega`,
`o_n_distance` and `outside`, the last naming which of those are out of tolerance (`"C-N"`,
`"CA-C-N"`, `"C-N-CA"`, `"omega"`, `"O...N"`). The summary counts strained seams by measure, and
lists the regions with a pin contact or a pin given up under their own headings.

:::{note}
Leaving the boundary residue un-rebuilt is still the wrong repair. Although its original alpha
carbon makes the peptide bond reachable, replacing that residue's nitrogen can drive it into its
existing side chain and can break a proline ring. Pinning moves only generated atoms and
preserves every folded-domain atom.
:::

**It can introduce steric contacts, and the 3.20 Å rule is why.** The walk keeps non-neighbouring
alpha carbons at least 3.20 Å apart and the trace cannot self-intersect, but 3.20 Å is tight: two
alpha carbons that close can carry backbone atoms closer together than real structures show, and
the refinement, which can only turn each peptide unit about its CA–CA axis, cannot always find a
clean answer. This is the main source of the clashes left in a fresh rebuild. Counted with
`dodo.validate.validate_structure` on the same structures:

| Structure | In the input | `--no-backbone` | Default, three seeds | Worst new overlap |
|---|---|---|---|---|
| arf19 | 0 | 0 | 0, 0, 0 | — |
| dnmt3a | 0 | 0 | 0, 0, 0 | — |
| p300 | 15 | 2 (both inherited) | 5, 7, 4 (3, 5, 2 not inherited) | 0.57 Å |

The count varies by seed, as the conformers do. An overlap is measured into the validator's limit
for that pair of atoms — the worst here is a CA and an O 2.05 Å apart, against a limit of 2.62 Å —
and nothing is near the 1.00 Å floor below which no real bond exists. The rates over a sample of
the human proteome are in {doc}`validation`.

**A rebuild says what it left.** When the backbone pass finishes with any pair of atoms closer
than `dodo validate` allows, the summary says so in one line: how many, where they are, the
closest, and how many sit between residues whose alpha carbons the walk put 3.2–3.7 Å apart. This
is p300 at seed 22:

```text
  9 pair(s) of atoms were left closer than `dodo validate` allows by the backbone pass, in 1 of 1 model(s): 7 between rebuilt residues that are not neighbours, 2 between neighbouring rebuilt residues, 0 against residues that were not rebuilt; the closest is A:ALA2076 N and A:GLY2102 N, 1.94 A apart where the limit is 2.20 A (model 1); 6 of the 7 between non-neighbours are between residues whose alpha carbons the walk placed 3.2-3.7 A apart, where no turn of the peptide planes clears them
```

The same tally is on the report: `report.backbone_contacts` holds one `LeftoverContacts` per
model, keyed by build number, and `report.backbone_contacts_total` adds them up. Each has
`count`, split into `between_others` (two rebuilt residues that are not neighbours),
`between_neighbours` and `against_fixed` (a rebuilt residue and one that was not), the `closest`
pair, and up to 20 `listed`. A run with none prints no line. Neither `report.ok` nor the exit
status depends on it. Over dnmt3a, arf19 and p300 at seeds 0–29, 24 of 90 default rebuilds end
with at least one such pair — none on dnmt3a, 8 on arf19, 16 on p300 — and 81 of the 83 pairs are
between rebuilt residues that are not neighbours: the 3.20 Å rule, counted.

**A kernel that cannot load is reported.** The refinement runs in a compiled numba kernel and
falls back to pure numpy if the kernel cannot be imported or a region overflows its tables. The
coordinates are the same to rounding (3e-14 Å on dnmt3a), but that path is tens of times slower,
so the summary says when it was used, and why, rather than leaving a slow run unexplained.

**φ/ψ are IDR-like, not folded-protein-like, and that is correct.** Measured over 19,602 pairs of
real simulated IDR backbone, the distribution is dominated by extended and PPII geometry with a
median near φ −107°, ψ +122° — not the α-helical basin a folded-structure intuition expects, which
holds 7% of those residues. A Ramachandran plot of a rebuilt IDR that looked like a folded
protein's would be evidence of a bug. Rebuilt regions come out the same way in kind — median
φ −110°, ψ +90°, 4% in the α-helical basin, over the rebuilt residues of the three fixtures at
seeds 0–2 — but not in every detail: 14% of them have a positive φ, against 3% in the simulated
chains.

Building from sequence is the clean case — no folded domains, so no seams at all, and the output has
no bond violations and no impossible contacts whatsoever:

```bash
dodo sequence GRNQNGGGYQNYNNQGYQGHGGQHQNNYNQYPCNYFGPGYNN -o my_idr.pdb
```

### Why CONECT records matter, and what to do in VMD

This matters most under `--no-backbone`. CA–CA spacing is 3.81 Å, well past the distance cutoff
either VMD or PyMOL uses to infer bonds, so an alpha-carbon-only region has no bonds a viewer can
find for itself and renders as a cloud of disconnected dots without CONECT records. With the
backbone on — the default — the real N–CA and CA–C bonds are short enough for a viewer to find
unaided, but the records still declare the chain rather than leaving it to each viewer's
heuristics. They are written by default either way: leave them on.

DODO's CONECT output is complete, and `dodo validate` checks it: every bond it writes gets a record,
in the fixed columns the format specifies — the backbone bonds within and between rebuilt residues,
and, under `--no-backbone`, the consecutive CA–CA pairs instead (measured on p300, all 1,520 of
them). **PyMOL honours them and draws the trace.**

**VMD frequently does not.** VMD infers bonds by distance when it loads a PDB and its handling of
CONECT is unreliable, so a rebuilt region can still come up as dots however correct the file is. That
is not something DODO can fix from this side. The fix is to use a representation that does not
consult the bond list at all:

```
# In the VMD representation dialog, set Drawing Method to:
Trace        # connects consecutive alpha carbons directly
Tube         # same, drawn thicker
```

`Trace` and `Tube` follow residue order rather than bonds, which sidesteps the problem entirely and
is exactly right for an alpha-carbon-only model. If you need the bonds themselves — for a selection
or an analysis rather than a picture —
`topo readvarxyz` / the `topotools` plugin can add them explicitly, or convert to a format that
carries topology, such as PSF.

## Alpha-carbon models and trajectories

`dodo add-backbone` — `dodo.rebuild_backbone()` in Python — is the backbone step of the pipeline
run on its own. It takes a structure that is coarse-grained to alpha carbons (one bead per residue:
a CA-only PDB or mmCIF, a STARLING or Mpipi-style model, a trace extracted from anything) and
returns it with N, C and O placed on every residue. No residue number changes, and no alpha
carbon moves unless a backbone cannot be built on it — see
[Adjusting the alpha carbons](#adjusting-the-alpha-carbons). Chain ids are kept too, except where the
output format cannot hold them — a PDB file has one column for a chain id, so longer ids are
renamed on writing, and a note printed after the `wrote ...` line says which became which. A
multi-model PDB or mmCIF is an ensemble and every model is built; so is every frame of a GROMACS
`.xtc` trajectory over the same atoms.

```bash
dodo add-backbone model_ca.pdb -o model_backbone.pdb
dodo add-backbone ensemble_ca.cif -o ensemble_backbone.pdb              # every model, one MODEL each
dodo add-backbone system_ca.pdb -t run.xtc --frames -2: -o last_two.pdb # one MODEL per frame
dodo add-backbone system_ca.pdb -t run.xtc --frames ::10 -o run_backbone.xtc
```

| Flag | Default | Meaning |
|---|---|---|
| `-o`, `--out` | *required* | Output path. `.pdb`/`.ent` write PDB, `.cif`/`.mmcif` write mmCIF (either may be followed by `.gz`), and `.xtc` writes a trajectory plus a topology beside it. Any other name is refused before anything is built |
| `-t`, `--trajectory` | none | A `.xtc` over the structure's atoms. One model per frame; the structure file supplies the atoms, not a model |
| `--frames` | all | Which frames — of the trajectory with `-t`, of the file's models otherwise — 0-based: `START:STOP[:STEP]` with any part omitted, or a comma-separated list. Negative values count from the end: `-2:` is the last two, `-3:-1` the two before the last |
| `-j`, `--workers` | auto | Processes to build frames in, 1 or more. Frames are independent, so the result is identical whatever the count; the default is decided from the amount of work (see [Parallel builds](#parallel-builds)). `1` forces serial |
| `--topology-out` | the `.xtc` path with `.pdb` in its place | Where the topology goes when `-o` is an `.xtc`: a structure file holding the first frame, PDB or mmCIF by its extension. Refused with any other output |
| `--no-refine` | off | Skip the angle, dihedral and clash refinement. Faster and less accurate — see [the trade-off](#accuracy-and-the-refinement-trade-off) |
| `--adjust-ca` | `repair` | Whether alpha carbons are moved before the backbone is built. `repair` moves only those no backbone can be built on; `strict` also brings every spacing and angle into the range real structures keep to; `off` moves nothing — see [Adjusting the alpha carbons](#adjusting-the-alpha-carbons) |
| `--break-distance` | `4.953` | Alpha carbons further apart than this in every frame are not bonded, so the chain is cut there. 1.3× the 3.81 Å virtual bond, the PDB writer's own CONECT margin |
| `--no-break-on-distance` | off | Never cut on distance; trust the numbering alone |
| `--ignore-numbering` | off | Never cut where residue numbers are not consecutive; trust the coordinates alone |
| `--xtc-precision` | `1000` | Quantisation of `.xtc` output, in steps of 1/P nm: 1000 keeps 0.01 Å, 10000 keeps 0.001 Å |
| `--no-conect`, `-q` | off | As for `rebuild` |

Exit status is `0` when every residue received a backbone and `2` when some residue stood alone
and kept only its alpha carbon; errors and usage errors are as for [every command](#exit-status).
A trace whose spacing is not a protein's does **not** change the exit status — see
[what the report says](#what-the-report-says-about-the-trace). Trajectories need
[xtclib](https://github.com/holehouse-lab/xtclib) (`pip install xtclib`); everything else works
without it.

Three refusals worth knowing, all made before anything is built:

- **An existing topology at the default name is not overwritten.** `-o run.xtc` puts its
  topology at `run.pdb`, a path you did not type, and that may be the multi-model PDB of an
  earlier run. If `run.pdb` exists the command stops and tells you to name it:
  `--topology-out run.pdb` replaces it, any other path leaves it alone.
- **An `.xtc` is not a structure.** `dodo add-backbone run.xtc -o out.pdb` is refused with the
  command you meant: the structure the trajectory was written over first, the trajectory with `-t`.
- **An output path that is one of the inputs** is refused, whichever way you write.

### What it reuses, and what it adds

The placement is the one described under *Backbone reconstruction* above: the same lookup tables,
the same exact-bond construction, the same refinement. Two things matter more here than in a
rebuild, because the alpha carbons are somebody else's:

- **The trans peptide unit flexes.** It bends its two bond angles to span the alpha carbons it is
  given, keeping every bond exact for a spacing of 3.687–3.924 Å. Outside that it stops flexing
  and the difference lands in the peptide C–N bond, which stays inside the 1.278–1.398 Å window
  `dodo validate` accepts for a spacing of 3.608–4.009 Å.
- **Close pairs are built cis.** Two alpha carbons 2.60–3.30 Å apart are not a compressed trans
  peptide — 3.30 Å is the measured boundary between the cis and trans populations — so they get
  a cis unit (omega 0) with exact bond lengths. Real cis peptides are 2.70–3.20 Å across; a unit
  built cis outside that range is a fallback, and the report counts the two separately.

What this command adds is the bookkeeping around it. A structure is reduced to one alpha carbon
per residue (anything else it carries is discarded and counted; a residue with no alpha carbon at
all — a capping group, a ligand — is left out and named). Each chain is then cut into
**segments**: runs of residues that are actually bonded. Two consecutive residues are *not*
bonded when

- they are not numbered consecutively (380 followed by 393 is a gap, whatever the coordinates
  say; insertion codes count as consecutive, as the validator reads them), or
- their alpha carbons are further apart than `--break-distance` **in every frame considered**.

For a single structure the second rule is simply the coordinates in the file. For a trajectory a
bond has to be long in *all* frames to count as broken, so a transient stretch or a
periodic-boundary jump in a few frames does not cut the chain, while a residue that is missing
from the model does. Both rules have an off switch. A segment of one residue has no peptide unit
to build and keeps its alpha carbon alone; the report says so and the exit status is `2`.

Each segment is handed to the backbone pass as its own polymer. That is deliberate rather than
cosmetic: the pass was written for regions separated by folded domains, so given two consecutive
"rebuilt" residues in one chain it may bond them — its clash polish would form a peptide unit
across the gap and its seam closure would aim a carbonyl at the far side. Separate polymers make
both impossible by construction. The output carries the input's chains and numbering; a PDB that
holds chain A, then B, then A again comes back the same way.

Segments are decided once for a whole ensemble, so every frame has the same atoms in the same
order and the set writes as one multi-model file or one `.xtc`. The structure file's own
coordinates are not built on when a trajectory is given; they only name the atoms — the same
convention MDTraj uses for a topology.

### Multi-model files, and how they are read

A multi-model PDB or mmCIF is read whole: the first model supplies the atoms and every model
supplies coordinates, exactly as a trajectory does, and `--frames` selects among the models. This
is done without re-scanning the file once per model, which is what `read_structure(path, model=k)`
in a loop would cost. Measured on a 200-model, 140-residue alpha-carbon ensemble written by DODO:

| | per-model reads in a loop | `read_ensemble` |
|---|---|---|
| PDB (28,740 lines) | 0.81 s | 0.013 s |
| mmCIF (28,000 rows) | 2.3 s | 0.062 s |

For PDB, the frames are delimited by the reader's own rule — `MODEL` opens, `ENDMDL` closes, a
coordinate record with nothing open opens implicitly — plus one the reader lacks: a bare `END`
closes a frame too. That is how VMD and some other tools write multi-frame PDB files, with no
`MODEL` records at all, and the single-model reader, which follows the specification (`END` ends
the file), reads such a file as one model holding every frame's atoms. Here it is read as the
ensemble it is, and the report says which rule applied. The first model is parsed in full by the
reader, with the file's header and trailer records so the metadata is identical; every later
model is compared to it column by column, and when its records are the same atoms in the same
order — serials, coordinates and B-factors aside — its coordinates are read straight from the
columns, which is bit-identical to the reader's own parsing and far faster: a 116 MB file in
VMD's layout, 768 frames and 1.47 million records, reads in 0.6 s.
A model that differs in anything else goes through the reader in full. The mmCIF text is
tokenised once and its `_atom_site` rows are partitioned by `pdbx_PDB_model_num`, each model's rows
then going through the reader's own filtering. Either way, what counts as a hydrogen, a solvent
record or an alternate location is decided exactly as for a single structure — a test pins each
model to what the single-model reader returns for it. The models of one file must describe the
same atoms; if two do not, the file is refused with the model named.

`dodo.io.read_ensemble(path, frames=...)` is the function behind this and is usable on its own.

### Parallel builds

Nothing built for one frame is consulted for the next, so frames are built in separate processes
when there are enough of them to pay for starting a pool. How much work that is cannot be read
off the residue count: the same 140-residue chain takes 7–15 ms per frame on a tidy walk-built
trace and 11 to 34 ms across the frames of STARLING's output — 15 to 84 ms if its alpha carbons
are left as given — because the clash polish has more or less to untangle. So the decision is
measured rather than estimated, on the trace in hand:

1. a piece of the first frame — at most 256 residues, and never more than a thirty-second of the
   job — is built and timed, to learn what a residue of *this* trace costs. If that rate says the
   whole job is more than two seconds of work, every frame goes to a pool of one process per CPU
   (or per frame, if there are fewer);
2. otherwise the first frame is built whole in the calling process and timed, and the rest go to
   a pool only if they would take more than two seconds at that rate.

Two seconds is twice what starting a pool costs: 0.9 s for 18 workers on the development machine.
Pass `--workers 1` to force serial, or a number to set the pool size; either way the result is
bit-identical to the serial build, and a test asserts it. Measured as `dodo.rebuild_backbone` in
a fresh process, reading included and writing not, with nothing else running on the development
machine (18 CPUs):

| | serial | automatic |
|---|---|---|
| 20 walk-built frames × 140 residues | 0.35 s | 0.36 s (stays serial) |
| 20 STARLING frames × 140 residues (`.xtc`) | 0.43 s | 0.45 s (stays serial) |
| 200 models × 140 residues (the 20 STARLING frames ten times over, PDB) | 3.3 s | 1.2 s, 18 processes |
| 200 of the same as mmCIF | — | 1.3 s, 18 processes |
| 8 models × 7,781 residues (6kn7 as alpha carbons) | 5.7 s | 1.6 s, 8 processes |

The last row is what step 1 is for: one frame of it costs 0.8 s, and building that one serially
before deciding would be an eighth of the job done while the other CPUs waited.

A run whose compiled refinement kernel failed to import falls back to a pure-numpy path that is
tens of times slower — 25× and 19× on the first two rows above, 11× to 47× over everything
measured — and the summary reports it, with the reason, because a slowdown that no output
mentions is exactly how a benchmark goes wrong.

The pool uses the `spawn` start method on every platform: a forked child would inherit the
parent's numba and BLAS thread state, which is how scientific Python processes deadlock, and the
one-second clean start is small next to any job worth parallelising. Each worker receives the
segmented trace once and the coordinates of each frame it builds.

**When a pool cannot start, the frames are built in the calling process instead**, whatever the
size of the job, and the report's notes say why. The usual cause is a script that calls
`rebuild_backbone` at import time, with no `if __name__ == "__main__":` guard, so that each
worker would re-run the call:

```text
RuntimeWarning: Parallel workers could not start, because the script that called rebuild_backbone runs it as the script is imported: every worker process imports that script to start, and would have run the call again. Building the frames in this process instead. Put the call under `if __name__ == "__main__":` to build in parallel, or pass workers=1.
```

The other is calling it from inside a `multiprocessing.Pool` worker, which Python does not allow
to start processes of its own; the build is serial there too and the notes say so. A frame
that cannot be built at all — two alpha carbons at the same position — is refused before
anything is built, with the model and the residues named, rather than returning an ensemble with
a frame missing; `--frames` can leave it out.

### Accuracy, and the refinement trade-off

Measured on the 60-residue all-atom IDR frame that anchors the backbone tests, stripped to alpha
carbons and rebuilt through this command (mean error, Å):

| | N | C | O |
|---|---|---|---|
| refined (default) | 0.123 | 0.158 | 0.418 |
| `--no-refine` | 0.131 | 0.204 | 0.548 |

On folded protein the test that matters is whether helices survive, since the backbone hydrogen
bonds are what a viewer draws them from. Reduced to alpha carbons and rebuilt (refined), the
N(i+4)…O(i) hydrogen bonds of the original helices are kept at 97% on dnmt3a, 97% on arf19, 99%
on p300 and 98% on the cryo-EM assembly 6kn7 (2,620 of 2,681).

**The two ends of a segment are the exception.** The first residue's N and the last residue's C
and O have a neighbour on one side only, so they are placed from typical end geometry rather
than from the trace. Over the 31 segments of 6kn7 they are off by 1.7 Å (N), 1.7 Å (C) and 3.0 Å
(O) on average, where the same atoms elsewhere in the chain are off by 0.10, 0.14 and 0.43 Å.
Every cut in a chain makes two such ends.

N–CA, CA–C and C–O are exact in both modes. What differs is where irregular spacing goes.
Placement alone keeps the peptide C–N bond exact and lets the angle at the alpha carbon take
whatever the trace dictates; refinement repairs those angles and clears clashes, and where a link
is outside the 3.687–3.924 Å a trans unit flexes to span, the C–N bond absorbs the rest. On a
regular trace the two agree: the frame above (virtual bonds 3.75–3.88 Å) has every C–N bond at
exactly 1.329 Å either way, and on the 29-chain assembly 6kn7 (3.66–3.97 Å within chains)
refinement keeps every one inside the validator's window. On an irregular one they part ways —
if the alpha carbons are left as given. An AlphaFold model's low-confidence regions are
irregular: dnmt3a's alpha carbons run 2.98–3.97 Å apart. By default the 129 of its 912 that no
backbone can be built on are [moved first](#adjusting-the-alpha-carbons), by 0.38 Å at most,
and refinement is left with no irregular spacing to absorb:

| | peptide bonds outside the validator's 1.278–1.398 Å window | N–CA–C |
|---|---|---|
| 6kn7, refined | 0 of 7,750 (1.311–1.366 Å) | spread 3.4° |
| 6kn7, `--no-refine` | 0 of 7,750 (all 1.329 Å) | spread 9.8° |
| 6kn7, deposited backbone | — | spread 2.7° |
| dnmt3a, refined | 0 of 911 (1.279–1.337 Å) | 71 of 910 residues outside 94–128° |
| dnmt3a, `--no-refine` | 0 of 911 (all 1.329 Å) | 203 of 910 residues outside 94–128° |
| dnmt3a, refined, `--adjust-ca off` | 35 of 911 (shortest 1.115 Å) | 49 of 910 residues outside 94–128° |
| dnmt3a, `--no-refine`, `--adjust-ca off` | 0 of 911 (all 1.329 Å) | 198 of 910 residues outside 94–128° |

Neither column is free. Refinement buys a realistic angle distribution and clears steric clashes;
where the alpha carbons are irregular and left as given, it does so at the cost of bond lengths
that follow the trace. `--no-refine` buys exact bonds at the cost of a bond-angle spread more
than three times the real one. The default is refinement, as in the pipeline. Pick the other
when a downstream check needs the bonds exact.

### Adjusting the alpha carbons

A backbone is three bonded atoms a residue, and it only fits between alpha carbons that are
where a protein's could be. Real structures' are. A model's often are not: a coarse-grained
simulation holds its virtual bonds with a spring, so they scatter around 3.8 Å, and a diffusion
model holds them with nothing at all. Where two bonded alpha carbons are 4.4 Å apart, or 2.1, no
peptide fits between them, and the atoms placed there are not a protein backbone.

So before anything is built, the alpha carbons that **no backbone can be built on** are moved —
each by the least that makes one possible — and every other one is left exactly where it is.
That is the default, `--adjust-ca repair` (`adjust_ca="repair"` in Python), and it moves an alpha
carbon for three reasons only:

| What is wrong | What counts | Where it is put |
|---|---|---|
| two bonded alpha carbons a distance apart that no peptide spans | outside 3.608–4.009 Å, and not a cis peptide's 2.70–3.20 Å | the nearer end of 3.687–3.924 Å, where the peptide's bonds are exact |
| two virtual bonds meeting at an angle that leaves N–CA–C no sound value | outside 59–163° at the usual spacing | just inside it |
| two alpha carbons that are not bonded, on top of each other | closer than 3.20 Å | 3.20 Å apart |

Each correction is shared between the atoms it involves, so it stays where the fault is instead
of being carried down the chain, and the shape of the chain remains the input's. A trace with
nothing wrong comes back untouched — bit for bit, not approximately — and checking costs about
2 ms for 7,781 residues. Measured:

| Input | Alpha carbons moved | Root-mean-square over all / largest | Peptide bonds outside the validator's window |
|---|---|---|---|
| 6kn7, cryo-EM, 7,781 residues | none | — | 0, as before |
| a 60-residue frame of an all-atom simulation | none | — | 0, as before |
| a coarse-grained simulation, 20 frames × 1,909 residues | 32% | 0.07 Å / 0.59 Å | 5,407 of 38,120 → 0 |
| dnmt3a, an AlphaFold model, 912 residues | 100, median pLDDT 37 | 0.06 Å / 0.38 Å | 35 of 911 → 0 |
| STARLING, 20 frames × 140 residues | all but 14 | 0.83 Å / 3.30 Å | 962 of 2,780 → 0 |

**`--adjust-ca strict`** goes further, for the output of a generative model, where buildable is
not yet protein-like. Every trans link is brought inside 3.687–3.924 Å, so every peptide bond is
exactly 1.329 Å, and every angle inside 85–146°, the range 99% of the angles of confident real
structures fall in (measured on 6kn7 and on 200 AlphaFold models at pLDDT 90 or over). At a proline
the limit is 130°, because the ring holds φ and real prolines don't open further. The links into
prolines get one more check: the way the chain twists there sets ψ of the residue before, and many
twists would push its side chain into the ring. Where a trans link twists in a way real chains never
do (measured on 88,000 links into prolines in 6,000 AlphaFold models), `strict` turns it to a usual
one. Links that are fine, and cis ones, stay as they are. On the
STARLING frames that takes the residues whose N–CA–C is outside 94–128° from 29% to 6%, for a
root-mean-square movement of 0.90 Å in place of 0.83. It moves real structures too, a little —
595 of 6kn7's 7,781 alpha carbons, by 0.22 Å at most — which is why it is asked for and is not
the default. The summary suggests it when `repair` leaves more than a tenth of the residues with
N–CA–C out of range.

**`--adjust-ca off`** moves nothing. Every alpha carbon is written exactly where it was given,
whatever the trace holds; what cannot be built on is built on anyway, and
[reported](#what-the-report-says-about-the-trace).

**Cis peptides.** A bonded pair 2.70–3.20 Å apart is left alone, as a cis peptide, when the links
on both sides of it are sound, and made trans otherwise. Spacing alone cannot tell a cis peptide
from noise that happens to land there; the neighbours can. Of the 144 cis-spaced links in 200
AlphaFold models, 132 have sound neighbours; of the 1,134 in the 20 STARLING frames, 5 do. On 619
X-ray, cryo-EM and NMR chains, 232 of the 247 real cis peptides are built cis. Most of the ones
that aren't sit next to another cis peptide.

Three things the adjustment does not do:

- **It does not close a break.** Segments are decided first, so two consecutive residues further
  apart than `--break-distance` in every frame are a break in the chain and stay one. In a
  trajectory a link has to be that long in *every* frame to count; in a single model, one link
  stretched past it is a break. `--no-break-on-distance` makes it a link again, and then it is
  repaired like any other.
- **It does not give a trace a handedness.** After `strict`, 14% of the residues of the STARLING
  frames still come out with a positive phi, where a real disordered frame has none. Spacing and
  angles are distances; chirality is not, and the summary goes on saying so. The links into
  prolines are the exception, because there the ring says which way the chain has to turn.
- **It does not untangle a chain that passes through itself.** Every real conformation tried
  settles, with up to 3 Å of noise added to every coordinate (480 of 480). A chain laid down as
  a random walk can jam instead; that model is built on as far as the adjustment got, and a note
  says it did not converge.

### What the report says about the trace

The summary says what was done to the alpha carbons, and then describes the trace **as it was
built on**. Every link is classed by its spacing alone:

| A link is | Spacing | What is built across it |
|---|---|---|
| a length a trans peptide spans | 3.608–4.009 Å | a trans unit, C–N inside the validator's window |
| that of a real cis peptide | 2.70–3.20 Å | a cis unit with exact bonds |
| a length no peptide spans | anything else | atoms are placed, but what they make is not a peptide |

STARLING's raw output is the case in point. Across the 20-frame fixture in
`tests/data/structures/`, consecutive alpha carbons sit anywhere from 0.26 to 8.46 Å apart, and
by default nearly every one of them is moved:

```text
20 model(s), 140/140 residue(s) given a full backbone across 1/1 segment(s)
  chain A: 0-139 (140 residues)
  CA-CA virtual bonds built across span 0.26-8.46 A as given; 14 longer than 4.31 A, which a peptide unit cannot span exactly; 419 shorter than 2.77 A, the shortest a real peptide allows over all frames
  2786 of 2800 alpha carbon(s) over all frames moved so that a backbone can be built on them (--adjust-ca repair): root-mean-square 0.83 A over all of them, 3.30 A at most, 1921 further than 0.5 A. As given, 2510 bonded pair(s) were a distance apart no peptide spans, at 139 residue(s) the virtual bonds met at an angle no sound N-CA-C fits, and 14 unbonded pair(s) were closer than 3.20 A; 1129 pair(s) at a cis peptide's spacing were made trans, a link beside each being unsound. --adjust-ca off keeps every alpha carbon where it was given
  2780 peptide C-N bond(s) built over all frames, 1.279-1.395 A, all inside the 1.278-1.398 A that `dodo validate` accepts
  of 2780 virtual bond(s) built across over all frames: 2775 (99.8%) a length a trans peptide spans, 5 (0.2%) that of a real cis peptide, 0 (0.0%) a length no peptide spans
  38 pair(s) of atoms over all frames closer than `dodo validate` allows, which refinement and the clash polish did not clear: 1 between neighbouring residues, 37 between residues further apart. The closest is 1.40 A against a limit of 2.20, A:THR91 N and A:ASN121 N, in model 15 of those built
  5 peptide unit(s) built cis over all frames: their alpha carbons are closer than 3.30 A, too close for a trans peptide; 5 at the spacing of a real cis peptide and 0 cis only for want of anything that fits; 0 (0%) precede a proline, as 8 in 10 real cis peptides do
  802 of 2760 residue(s) over all frames have N-CA-C outside 94-128 degrees; at 0 of them the alpha carbons allow nothing else. That is more than a tenth: --adjust-ca strict moves the alpha carbons further, into the spacings and angles real structures keep to, and leaves fewer
  18.7% of the 2391 non-glycine residues on sound links came out with a positive phi, where a protein has under 4%: this trace is probably a mirror image, or comes from a model with no handedness
  note: 20 frame(s) of synuclein_ca_20frames.xtc built; the structure file's own coordinates supplied the atoms, not a model.
```

Every peptide bond is now one `dodo validate` accepts, and no link is a length no peptide spans.
What is left is what moving alpha carbons by under an ångström cannot mend: 29% of the
residues with N–CA–C out of range (`--adjust-ca strict` leaves 6%), 38 contacts where the chain
crowds itself, and no handedness. With `--adjust-ca off` the same trajectory is built on as given,
and the same lines read:

```text
  CA-CA virtual bonds built across span 0.26-8.46 A; 14 longer than 4.31 A, which a peptide unit cannot span exactly; 419 shorter than 2.77 A, the shortest a real peptide allows over all frames
  every alpha carbon is exactly where it was given (--adjust-ca off)
  2780 peptide C-N bond(s) built over all frames, 1.018-5.651 A; 962 outside the 1.278-1.398 A that `dodo validate` accepts (916 short, 46 long). A trans peptide unit flexes to span 3.687-3.924 A between alpha carbons with exact bonds; a virtual bond outside that lands the rest in this bond
  of 2780 virtual bond(s) built across over all frames: 270 (9.7%) a length a trans peptide spans, 1134 (40.8%) that of a real cis peptide, 1376 (49.5%) a length no peptide spans
  MORE THAN A TENTH of the virtual bonds are a length no peptide spans. Atoms were placed across them and what they make there is not a protein backbone. The alpha carbons were left as given (--adjust-ca off): the default, --adjust-ca repair, moves the ones no backbone can be built on, by the least that will do
  187 pair(s) of atoms over all frames closer than `dodo validate` allows, which refinement and the clash polish did not clear: 25 between neighbouring residues, 162 between residues further apart. The closest is 0.70 A against a limit of 2.65, A:ALA29 CA and A:PRO127 N, in model 3 of those built
  1533 peptide unit(s) built cis over all frames: their alpha carbons are closer than 3.30 A, too close for a trans peptide; 1134 at the spacing of a real cis peptide and 399 cis only for want of anything that fits; 45 (3%) precede a proline, as 8 in 10 real cis peptides do
  522 of 2760 residue(s) over all frames have N-CA-C outside 94-128 degrees; at 139 of them the alpha carbons allow nothing else
```

Either run exits `0` and `trace_report.ok` is true: every residue received its backbone, which is
what `ok` means. Whether the spacing was a peptide's is a property of the input, reported beside
it and never folded into the exit status.

A real protein reads differently. dnmt3a as an AlphaFold model has 93% of its links at a trans
spacing as given, and after the default adjustment every one of them but 15, which are cis in the
model too and are built cis. Three are before prolines in its confident parts, and the other 12 are
in its low-confidence tail. A handful of cis units is a protein; hundreds is a trace whose virtual bonds are simply too short. Its contact line reads
``no pair of atoms closer than `dodo validate` allows`` — which `--no-refine` on the same trace
does not achieve (21 pairs, the closest two oxygens 1.41 Å apart), since clearing contacts is
part of what refinement does.

Two smaller points worth knowing. A cut made on distance between residues that *are* numbered
consecutively is reported by `dodo validate` as a broken chain — correctly, since that is what the
input geometry says. And `.xtc` output is quantised to 0.01 Å at the default precision, coarser
than the exact bonds DODO placed; `--xtc-precision 10000` keeps 0.001 Å at a larger file.

### From Python

```python
import dodo
from dodo.io import read_structure, write_pdb

write_pdb(read_structure("model.pdb"), "model_ca.pdb", ca_only=True)  # any CA-only model will do

trace_report = dodo.rebuild_backbone("model_ca.pdb")
print(trace_report.summary())
trace_report.write("model_backbone.pdb")
```

```python
trace_report.ok  # True if every residue received N, C and O
trace_report.models  # list[Structure], one per frame
trace_report.segments  # the bonded runs, chain by chain, with what was built
trace_report.adjustment  # what moving alpha carbons came to: .n_moved, .rms_shift, .max_shift
trace_report.ca_ca_min, trace_report.ca_ca_max  # the virtual bonds built across, as given, in A
trace_report.n_long_bonds, trace_report.n_short_bonds  # links beyond a peptide's reach, either way
trace_report.n_peptide_bonds  # C-N bonds built, and how many the validator would reject:
trace_report.n_peptide_bonds_short, trace_report.n_peptide_bonds_long
trace_report.c_n_min, trace_report.c_n_max  # the shortest and longest of them, in A
trace_report.n_cis_units  # peptide units built cis
trace_report.n_contacts  # pairs of atoms left closer than `dodo validate` allows, over all frames
trace_report.closest_contact, trace_report.closest_contact_model  # the worst of them, and its model
trace_report.fraction_unspanned_links  # share of links no peptide spans
trace_report.probably_mirrored  # True if the positive-phi share suggests a mirror image
trace_report.n_numpy_refinements  # refinements that ran without the compiled kernel
trace_report.workers  # processes that built the frames
trace_report.notes  # everything inferred or discarded
```

`trace_report.diagnosis` holds the per-link classification in full, and `trace_report.contacts`
the contact tally (a `LeftoverContacts`, as on a rebuild's report). None of the counts above
decides `ok`. `adjust_ca="off"` and `adjust_ca="strict"` are the two other
[levels](#adjusting-the-alpha-carbons):

```python
as_given = dodo.rebuild_backbone("model_ca.pdb", adjust_ca="off")
assert not as_given.adjustment.moved
```

For a trajectory, pass the `.xtc` and, if you like, a frame selection; write as PDB/mmCIF for one
`MODEL` per frame, or as `.xtc` for a trajectory with its topology beside it:

```pycon
>>> trace_report = dodo.rebuild_backbone(
...     "system_ca.pdb", trajectory="run.xtc", frames=slice(None, None, 10)
... )
>>> trace_report.write("run_backbone.xtc", topology_path="run_backbone.pdb")
```

`frames=` takes a slice, a list of whole numbers, or the same selection string the command line
does (`"::10"`, `"-2:"`, `"0,5,17"`); anything else is refused by name. `write()` applies the
command line's rules: an extension that names no format is refused, and an existing file at the
default topology path is not replaced unless `topology_path=` names it. Passing `output=` (and
`topology_path=`) to `rebuild_backbone` itself checks those paths, and that the coordinates fit
the format, before anything is built instead of after.

The pieces are separately usable, as everywhere in DODO: `dodo.construct.prepare_ca_trace` does
the reduction and segmentation and returns a `CATrace` (the input reduced to alpha carbons, its
segments, and the per-segment structure the backbone pass consumes), `backbone_for_trace` builds
one frame of it, and `dodo.io.xtc.read_xtc` / `write_xtc` move coordinates in and out of XTC in
Ångströms against a structure you already hold. Output paths that would overwrite an input are
refused, whichever way you write.

## The Python API

```python
import dodo

report = dodo.rebuild("model.pdb", mode="expanded", n_models=10, seed=0)
print(report.summary())
dodo.write_pdb(report.models, "out.pdb")
```

`rebuild()` returns a report rather than writing a file, so you can inspect what happened before
committing to output:

```python
report.ok  # True if every region that matters was rebuilt (see below)
report.models  # list[Structure] -- the conformers
report.failures  # regions DODO tried to rebuild and could not, each with a reason
report.skipped  # regions left alone for being shorter than min_length -- not failures
report.assignments  # what DODO decided was folded vs disordered, with the evidence
report.outcomes  # per region per model: target, achieved dimension, pins, or why it failed
report.placements  # where every folded domain ended up
report.backbone_seams  # seams that could not be built to real peptide geometry
report.dropped_models  # build numbers of models left out of report.models
report.notes  # everything DODO decided on your behalf, in words
```

`report.ok` tolerates short regions. A region under 10 residues that could not be rebuilt is
reported but does not make the run unsuccessful, because a few residues left as AlphaFold drew them
do not look wrong — it is the long extended regions DODO exists to fix. The relevant fields:

```python
report.failures  # every region not rebuilt, short ones included
report.blocking_failures  # the subset long enough to matter
report.tolerated_failures  # the short ones, reported and left alone
report.unresolved_contacts  # regions built too close to input coordinates that were kept
report.unbridgeable_linkers  # linkers whose flanking domains are further apart than they reach
```

`ok` is false if there is a blocking failure, an unresolved contact, an unbridgeable linker, or a
folded domain or rigid unit that could not be placed clear of the others. Two things do **not**
count against it: a region skipped on purpose — `rebuild(..., min_length=50)` leaves every
shorter region as the input drew it, lists them under `report.skipped`, and stays `ok` — and a
failure in a model that was dropped from `report.models`.

Each `RegionOutcome` says what happened to one region in one model: `built`, `skipped`, `reason`,
the `target` (a `DimensionTarget`, `None` for a loop), `requested_end_to_end` and
`achieved_end_to_end`, whether the region was `steered` to a target at all, and the seam fields
described under [Backbone reconstruction](#backbone-reconstruction---backbone----no-backbone).
`print(outcome)` gives the line the summary uses.

From sequence alone:

```python
report = dodo.build_from_sequence("GRNQNGGGYQNYNNQGYQGHGG", n_models=5, seed=0)
```

### Working with the stages directly

Every stage is separately usable, which is the point of the rewrite.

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

### Comparing the strategies

`dodo regions` exists for this comparison: the same structure under each strategy, before
anything is rebuilt. The `chain A: ` prefix is dropped from each row:

| `-s` | Cutoff | Regions in `dnmt3a.pdb` |
|---|---|---|
| `auto`, resolving to `density` here | 480 | `IDR 1-282; FD 283-432 (loops: 383-393); IDR 433-473; FD 474-912` |
| `contact` | 10 | `IDR 1-174; FD 175-221; IDR 222-279; FD 280-434 (loops: 383-393); IDR 435-467; FD 468-912` |
| `plddt` | 70 | `IDR 1-282; FD 283-430 (loops: 383-393); IDR 431-473; FD 474-912` |

Three different scores, so the cutoffs do not compare across strategies — only the boundaries do.
pLDDT lands within two residues of density here; `contact` does not, promoting a 47-residue stretch
(`175-221`) that density calls disordered. When they disagree, `--scores` prints the per-residue
profile behind whichever one you ran, as `residue<TAB>score` under the region line and on the same
numbering, which is the audit trail for a boundary you doubt.

A larger protein shows the other thing the command tells you, which is where a tuned minimum
changed what will be rebuilt:

```bash
dodo regions tests/data/structures/p300.pdb
# chain A: IDR 1-334; FD 335-417; IDR 418-568; FD 569-650; IDR 651-1048; FD 1049-1527; IDR 1528-1577; FD 1578-1831 (loops: 1710-1719); IDR 1832-2414
#   note: 1 short stretch (19 residues) scored as folded but came in under the 25-residue minimum for a folded domain, so it is treated as disordered
```

25 residues is the shortest run that may become a folded domain, so p300's 19-residue stretch is
called disordered instead — and is therefore rebuilt.

### Reading the notes

`assign_regions` emits a note whenever it made a decision the region line alone cannot show. On the
command line these go to **stderr**, indented under the chain they belong to, so
`dodo regions x.pdb 2>/dev/null` gives clean region lines and `2>&1` keeps the reasoning. In Python
they are `assignment.notes`. There are five:

| Note | What happened | Consequence |
|---|---|---|
| `N short stretch(es) (… residues) scored as folded but came in under the 25-residue minimum for a folded domain` | A run scored folded but was too short to be one | It is treated as disordered, so it **is** rebuilt |
| `residues A-B (n residue(s)) scored as disordered but are shorter than the 4-residue minimum, so they were absorbed into the adjacent folded domain` | A disordered stretch too short to be worth a random walk | It keeps its input coordinates and is **not** rebuilt |
| `strategy auto-selected as contact -- the input has no side chains, so the density threshold does not apply` | `auto` declined `density` because the input has no side chains at all | The call is made on a metric DODO was not tuned on |
| `strategy auto-selected as contact for this chain -- it has no side chains although other chains do, so the density threshold does not apply to it` | The same, for one chain of several: `auto` decides chain by chain | That chain alone is called on `contact`; its all-atom neighbours stay on `density` |
| `no folded domain found; the whole chain is treated as disordered` | Nothing cleared the threshold anywhere | The entire chain is rebuilt |

The two minimums are the tuned constants `min_folded_length` (25) and `min_idr_length` (4). Neither
is a command-line flag, but `assign_regions` takes both, alongside `threshold`, `min_loop_length`,
`max_internal_gap` and `min_seed_run`:

```python
import dodo

structure = dodo.read_structure("model.pdb")
print(dodo.assign_regions(structure)[0].describe())
# chain A: IDR 1-282; FD 283-432 (loops: 383-393); IDR 433-473; FD 474-912

structure = dodo.read_structure("model.pdb")
print(dodo.assign_regions(structure, min_folded_length=200)[0].describe())
# chain A: IDR 1-473; FD 474-912
```

DNMT3A's 150-residue folded domain does not clear a 200-residue minimum, so it is reclassified as
disordered and folded into the leading IDR — and will therefore be rebuilt. That is the mechanism
behind the first note in the table, seen from the other side. Moving a minimum steps outside the
defaults DODO was validated on, which is a different thing from fixing a boundary you disagree with;
for that, [override the region](#overriding-the-regions) directly.

Scores are smoothed, and the strategy chosen, one chain at a time, so what a chain is called does
not depend on which chain happens to follow it in the file.

The notes about `contact` and the last one are worth treating as warnings rather than information. A whole chain called
disordered is a fair answer for a backbone-only fragment, but it is also what a misapplied strategy
looks like:

```bash
dodo regions tests/data/structures/idr_frame_backbone.pdb
# chain A: IDR 1-60
#   note: strategy auto-selected as contact -- the input has no side chains, so the density threshold does not apply
#   note: no folded domain found; the whole chain is treated as disordered
```

Asking for `-s density` on that same file prints the same region line and *only* the second note.
The auto-selection note is the one thing `auto` tells you that an explicit `-s` cannot, which is a
reason to leave the default alone.

### Residue numbering

DODO is 0-based positional internally and never uses PDB numbering as an index. Everything that
numbers residues *for a human* uses the **file's own numbering**, so a boundary read off one
surface can be typed into another:

| Surface | Axis |
|---|---|
| `RegionAssignment.describe()`, and so `dodo regions` and the rebuild summary | the file's residue number, with insertion code |
| `dodo regions --scores` labels, and the notes | the same |
| `assign_regions_from_spec` bounds | the same |
| `Span`, `domain.span`, array indices | 0-based positions, half-open |

`Structure.residue_id` converts a position to the file's label:

```python
import dodo

structure = dodo.read_structure("model.pdb")
domain = dodo.assign_regions(structure)[0].domains[1]
print(domain.span.start, domain.span.stop)  # 282 432 -- positions, half-open
print(structure.residue_id(domain.span.start))  # 283 -- what describe() prints
print(structure.residue_id(domain.span.stop - 1))  # 432
print(len(domain))  # 150 residues
```

Positions and file numbers coincide (offset by one) only when a chain is numbered contiguously
from 1, which is most AlphaFold models and almost no experimental structures. Two cases make the
difference more than pedantry, both real in `tests/data/structures/6kn7.pdb`: chains numbered
from `-1` (an expression tag; chains R, S, Y and Z), and chains whose numbering does not start at
1 (T and a, 138 residues numbered 87 to 272). A range is therefore **endpoints, not a count** —
use `len(domain)` for the number of residues — and on a negative start the range reads as
`-1-29`, which is the honest rendering of an unhelpful numbering. A spec for that chain is
`("idr", -1, 29)`; counting from 1 instead is refused, because the chain has no residue 31.

### What an assignment carries

`assign_regions` returns one `RegionAssignment` per chain. On `model.pdb` (DNMT3A, 912 residues):

```python
import dodo

structure = dodo.read_structure("model.pdb")
assignment = dodo.assign_regions(structure)[0]

print(assignment.chain_id)  # 'A'
print(assignment.strategy.value)  # 'density' -- what auto actually resolved to
print(assignment.threshold)  # 480.0, the cutoff applied to score
print(assignment.n_folded, assignment.n_idrs)  # 2 2
print(assignment.fully_disordered)  # False
print(assignment.score.shape)  # (912,) -- per residue, chain-length
print(int(assignment.folded_mask.sum()))  # 485
print(assignment.notes)  # ()
```

Two of those mislead if taken at face value. `threshold` is only comparable within one strategy —
density thresholds at 480, contact at 10, pLDDT at 70, because they are three different scores.
And `folded_mask` is the **raw** thresholding result, before runs are merged and short ones
dropped: 485 residues here, against 589 actually covered by the final folded domains. For the
regions themselves, read `assignment.domains`, not the mask.

### Overriding the regions

DODO's metrics are a convenience, not a requirement. When you already know where the domains are,
state them and DODO will build exactly that, running no metric at all. Give each chain a list of
`(kind, start, stop)` regions and rebuild with `strategy="preset"` — *identify nothing, build what
is already there*:

```python
import dodo

structure = dodo.read_structure("model.pdb")
dodo.assign_regions_from_spec(
    structure,
    {
        "A": [
            ("idr", 1, 282),  # rebuilt from scratch
            ("folded", 283, 912),  # moved as a rigid body, never regenerated
        ],
    },
)
report = dodo.rebuild(structure, strategy="preset", seed=0)
dodo.write_pdb(report.models, "my_regions.pdb")
```

#### The bounds

Inclusive residue numbers, **exactly as the input file numbers them**, which is the same numbering
`dodo regions` and `describe()` print — so a boundary copies straight from one into the other. See
[residue numbering](#residue-numbering) for why that is worth stating.
A residue distinguished only by an insertion code is named as a string:

```python
import dodo

structure = dodo.read_structure("model.pdb")
print(structure.residue_id(0), structure.residue_id(structure.n_residues - 1))
```

Bounds used to be a count from the start of the chain. On a chain numbered from 20, or on any chain
after the first, that selected the wrong residues silently — no error, and nothing in the output to
reveal it. If you have a script written against the old behaviour, a chain numbered contiguously
from 1 is unaffected; any other chain needs its bounds rewritten as real residue numbers.

#### Loops inside a folded domain

A folded domain's atoms are never regenerated, so a stretch inside it that you *do* want rebuilt has
to be declared as a loop. That is an optional fourth element:

```python
import dodo

structure = dodo.read_structure("model.pdb")
assignment = dodo.assign_regions_from_spec(
    structure,
    {
        "A": [("idr", 1, 282), ("folded", 283, 912, [(433, 473)])],
    },
)[0]
print(assignment.describe())
# chain A: IDR 1-282; FD 283-912 (loops: 433-473)
```

That spec says *283-912 is one domain, and 433-473 is a loop within it* — as against DODO's own
reading of the same model, which is two folded domains with a linker between them. The distinction
matters to the builder: a linker's length sets how far apart two domains are placed, while a loop is
rebuilt in place between two fixed anchors and moves nothing.

A loop must lie **strictly inside** its domain, because it is rebuilt between an anchor residue on
each side. A stretch touching either boundary is a tail; declare it as its own `idr` region. Loops
may not overlap each other, and only a `folded` region may have them — an IDR is rebuilt in its
entirety, so a loop inside one is not a distinct region.

Earlier versions had no syntax for this, so a `describe()` → spec → rebuild round trip quietly
turned a loop into ordinary folded interior and never rebuilt it.

#### Several chains, and overriding only some of them

A spec takes one entry per chain, each in **that chain's own numbering** — two identical chains of a
homodimer both read `1` to `375`, not `1-375` and `376-750`. Chains you leave out keep whatever
regions they already have, loops included, so the usual pattern is to let the metric do the bulk and
replace only the chain you disagree with:

```python
import dodo

structure = dodo.read_structure("model.pdb")
dodo.assign_regions(structure)  # every chain, by metric
dodo.assign_regions_from_spec(
    structure,
    {  # then replace just this one
        "A": [("idr", 1, 100), ("folded", 101, 912)],
    },
)
report = dodo.rebuild(structure, strategy="preset", seed=0)
```

`strategy="preset"` then builds whatever is attached to each chain, however it got there — so a
run can mix DODO's own boundaries on most chains with your own on one.

#### What gets rejected

Every failure raises `InvalidRegionError` naming the residues you typed, before any building starts:

| Spec | Message |
|---|---|
| a gap between regions | `Chain 'A' has unassigned residues 283-299.` |
| regions that overlap | `Chain 'A' has overlapping domains: 1-300 and 250-912.` |
| not reaching a chain end | `Chain 'A' domains end at residue 900 but the chain ends at 912.` |
| a residue number the chain lacks | `Chain 'A' has no residue '9999' (start bound). …` |
| `stop` before `start` | `Region folded 432-283 of chain 'A' ends before it starts.` |
| a loop touching its domain edge | `Loop 283-393 must lie strictly inside its folded domain 283-432 …` |
| a loop on an `idr` | `Region idr 1-282 of chain 'A' declares loops, but only a folded domain can have them …` |
| a 2- or 5-element entry | `Region entry ('folded', 1) for chain 'A' has 2 elements. Use (kind, start, stop), or …` |
| two `idr` entries side by side | `Regions idr 1-100 and idr 101-282 of chain 'A' are adjacent. An IDR is rebuilt between fixed residues, and the boundary between two IDRs has none … Declare them as one region: ('idr', '1', '282').` |
| a chain id carried by two chains | `Chain id 'A' is carried by 2 chains of this structure (…), so a spec keyed on chain id cannot say which one it means. Give the chains distinct ids (Chain.chain_id is a plain attribute) and name each one in the spec.` |
| a chain id the structure lacks | `Chain 'Z' is not in this structure. Available: ['A'].` |

The pre-rewrite override path accepted the first four of these silently and failed much later with
something unrelated.

#### What a preset assignment does and does not carry

```python
import dodo
import numpy as np

structure = dodo.read_structure("model.pdb")
assignment = dodo.assign_regions_from_spec(
    structure,
    {
        "A": [("idr", 1, 282), ("folded", 283, 912)],
    },
)[0]

print(assignment.strategy.value)  # 'preset' -- no metric was run
print(np.isnan(assignment.threshold))  # True: nothing was thresholded
print(bool(np.isnan(assignment.score).all()))  # True: nothing was scored
print(int(assignment.folded_mask.sum()))  # 630 -- what you declared folded
```

`score` and `threshold` are `nan` rather than zero on purpose: a zero would read as a real
measurement. `folded_mask`, by contrast, is a fact about your own spec and is filled in.

If you want DODO's evidence for the boundaries you *didn't* dispute, start from its answer and edit
the one you did. A `Span` is frozen, so replace it rather than mutating it:

```python
import dodo
from dodo.structure import Span

structure = dodo.read_structure("model.pdb")
dodo.assign_regions(structure)  # DODO's call, with its evidence
domain = structure.chains[0].domains[1]
print(domain.span)  # inspect
domain.span = Span(300, 400)  # frozen: replace, don't mutate
report = dodo.rebuild(structure, strategy="preset")  # build your version
```

#### Python only

`strategy="preset"` builds region objects attached to the structure, and there is no command-line
syntax for expressing them, so `dodo rebuild -s preset` is rejected — the CLI offers `auto`,
`density`, `contact` and `plddt`. Manual specification is a Python API.

This replaces 1.x's `regions_dict=`, which took a separate stringly-typed description of the
structure alongside the real one, so the two could disagree.

## Complexes

### Rigid units: what may move, and what may not

Step 3 of DODO's algorithm moves folded domains so each linker IDR can reach its predicted
end-to-end distance. On one chain that is the point of the whole package. On a complex, applied
naively, it is a disaster: the domains of two chains that pack against each other were put there
by a prediction or an experiment, and pulling them apart to satisfy a linker prediction dismantles
the thing you handed DODO.

So folded domains are grouped into **rigid units**. A unit is a set of folded domains — possibly
from different chains — whose relative positions and orientations DODO will not change. A unit
moves as one rigid body or it does not move at all, and the invariant is exact: two atoms in the
same unit are the same distance apart in the output as in the input, to 1e-6 Å.

Domains rather than chains, deliberately. A chain in a complex routinely has some domains inside
the assembly and some dangling off a long linker; locking whole chains would forfeit step 3 for
every chain that touches another, while locking domains keeps it for exactly the domains that are
free to move.

Three things put two domains in one unit:

1. **Covalent continuity.** Two folded domains of one chain with no residues between them are
   bonded across the boundary. This is not a judgement call.
2. **A link that will not be rebuilt.** Residues between two folded domains that DODO will skip —
   anything under `min_length` — keep their input coordinates, so they are a rigid link and their
   neighbours are one unit.
3. **An interface.** Two domains in contact, by default only across chains. This is the only one
   of the three that is a judgement call; see the threshold discussion below.

### Looking before you build

```bash
dodo units complex.cif
```

```
3 rigid unit(s) over 6 folded domain(s); 1 hold more than one
  unit 0: A:193-222, A:473-912, B:193-222, B:473-912 [interface (344 residue contacts); interface (4 residue contacts)]
  unit 1: A:281-433
  unit 2: B:281-433
  3/7 contact(s) locked
    A:193-222 .. A:473-912: 2 residue contact(s), 8 atom contact(s) -- preserved through another rigid-unit join
    A:193-222 .. B:473-912: 344 residue contact(s), 5540 atom contact(s) -- locked
    A:281-433 .. A:473-912: 3 residue contact(s), 5 atom contact(s) -- NOT locked
    A:473-912 .. B:193-222: 344 residue contact(s), 5540 atom contact(s) -- locked
    A:473-912 .. B:473-912: 4 residue contact(s), 10 atom contact(s) -- locked
    B:193-222 .. B:473-912: 2 residue contact(s), 8 atom contact(s) -- preserved through another rigid-unit join
    B:281-433 .. B:473-912: 3 residue contact(s), 5 atom contact(s) -- NOT locked
```

Every measured contact is listed, locked or not, because a contact DODO is prepared to break is
exactly what you need to see. A contact below the threshold between two domains that end up in
one unit anyway is marked as preserved rather than as at risk. The table is on stdout and the
notes — which mode `auto` resolved to, and why — on stderr. Adjust with `--min-residue-pairs`
(default 3) and `--contact-radius` (default 5 Å), which `rebuild` takes too, or name the units
yourself in Python.

### Predicted or experimental

The choice is not really about units, it is about the input: is the arrangement of the folded
domains a guess DODO may improve on, or a measurement it must not touch? DODO's whole premise —
that a predicted inter-domain arrangement across a long linker is arbitrary — is a statement about
*predictions*. It is not true of a cryo-EM map.

| Setting | What it holds together |
|---|---|
| `--units predicted` | covalent continuity, plus contacts **across chains**. Domains joined by a linker are repositioned. |
| `--units experimental` | everything that arrived with coordinates. Nothing that was observed is moved or rebuilt; only residues filled in from a reference are built. |
| `--units auto` (default) | resolves to one of the two, from the file, and says which |
| `--units chains` | the same rigid units as `experimental` — every folded domain stays where it is — but the disordered regions the file models are still rebuilt |
| `--units none` | covalent continuity only — the behaviour before rigid units existed |
| `--lock-intra-chain-interfaces` | under `predicted`, also hold two touching folded domains of the *same* chain |

`auto` decides on three facts about the file rather than on a guess about the science:

1. the file declares an experimental method — `EXPDTA` in a PDB, `_exptl.method` in an mmCIF.
   Measured on the committed fixtures: the AlphaFold DB models and the AlphaFold 3 server output
   declare nothing at all, while the deposited 6kn7 declares `ELECTRON MICROSCOPY`.
   `THEORETICAL MODEL` is the PDB's own marker for a computed structure and does *not* count;
2. residues were filled in from a reference sequence. A prediction models every residue it was
   given, so having unmodelled residues is itself a property of an experiment;
3. the residue numbering skips, and the alpha carbons either side of the skip are too far apart
   to be bonded. That is what unmodelled residues look like in a file with no header and no
   reference, and the note names the gap.

Any one means experimental. The resolution is written into `report.notes` every time, because
a default that silently decides whether someone's measured domains may move is one they need to be
able to see and override.

```python
report = dodo.rebuild("model.pdb", seed=0, progress=False)
print([n for n in report.notes if "units=auto" in n][0])
```

The third rule exists because of what happened without it: a file with residues 500–520 cut out
was read as complete, and the two halves were joined by one peptide bond across 36 Å. Now nothing
is ever built across a numbering gap, and the note says what to do about it:

```text
note: --units auto resolved to 'experimental': residues are missing from the file (chain A residues 499 and 521: the numbering skips 21 residue(s) and their alpha carbons are 35.9 A apart, too far to be bonded), so it is treated as a structure that did not model everything: nothing that arrived with coordinates is moved, and nothing is built across the gap. Supply the full-length sequence (--fasta or sequences=) to build the missing residues.
```

**`experimental` rebuilds only what was inserted.** Every residue that arrived with coordinates
is held, however short the stretch it belongs to, so region identification's folded/disordered
call is not what decides what is rebuilt. The consequence to expect: an experimental structure
given with no reference sequence — 6kn7 as deposited, or the file above — comes back with `0/0`
regions rebuilt, exit status `0`, and this note:

```text
note: nothing was rebuilt: every residue in this structure was observed. Supply the full-length sequence with --fasta to build the residues the file does not model, or pass --units predicted to re-sample its disordered regions.
```

`--units chains` is the setting between the two. It holds the same rigid units as `experimental`
— every folded domain stays exactly where the input put it — but keeps the regions as
identified, so the disordered regions the file *does* model are rebuilt. On dnmt3a, which has
nothing missing, `experimental` rebuilds 0 of 0 regions and `chains` rebuilds 3 of 3, with the
41-residue linker's span reported as dictated by the two domains it joins (23.9 Å, against a
prediction of 47.6 Å) rather than set from the prediction.

The default interface threshold is three residue-residue contacts within 5 Å, and it is
deliberately low. The two errors are not symmetric. Locking a pair that did not need it costs only
that the pair stays where the input put it; *not* locking a pair that needed it takes a real
complex apart. Measured over five AlphaFold 3 complexes, 95 inter-chain folded-domain pairs are in
contact at all and the distribution is strongly bimodal — 7 pairs touch at exactly one residue pair
and 3 more at two, then the next value is 3 and the median is 37.

In Python, name the units outright when you know better than the heuristic:

```python
import dodo

report = dodo.rebuild(
    "complex.pdb",
    units=[[("A", 300), ("B", 300)]],  # any residue inside each folded domain to be held
    seed=0,
    progress=False,
)
for unit in report.rigid_units:
    print(unit)
```

### What the report tells you

`RebuildReport` carries six things for a complex:

```python
report.units  # every rigid unit: what it holds, whether it moved, how far off
report.rigid_units  # the subset holding more than one folded domain
report.linkers  # every connecting IDR: predicted span against what it got
report.interfaces  # every measured contact, locked or not
report.broken_inter_chain_contacts  # unlocked contacts across chains that a move put at risk
report.unbridgeable_linkers  # flanking domains further apart than the residues can span
```

A linker whose two flanking domains are in one unit did not have its span set by DODO, and says so
rather than quietly reporting a prediction it never used. An unbridgeable linker counts against
`report.ok`: it is a property of the input and of the locking decision, knowable before any region
is attempted, and reporting it as a generic build failure would hide that.

### Placing a unit held by more than one linker

A unit reached by a single linker is placed the way DODO has always placed a domain: sample a
direction, put the attachment alpha carbon at the predicted separation along it, turn the unit so
its body extends away from the domain it connects back to, perturb, reject on clash.

A unit reached by two or more cannot be placed by choosing one direction, and in a complex that is
common rather than exotic — a heterodimer whose two chains each contribute a domain to each of two
units produces it immediately. Those are placed by projecting each attachment point onto the sphere
its own constraint defines, superposing onto the result, and iterating. The same step swept over a
whole component is what closes a cycle, and it is skipped entirely when the spanning-tree placement
already satisfies every constraint — which is every acyclic component, and therefore every
single-chain input.

Such a unit sometimes cannot be placed clear of its neighbours with every linker at its target
length — the compact modes are where it happens, since they ask for linkers shorter than the
domains are wide. Rather than leave the unit inside its neighbour, DODO lengthens the linkers,
never past what they can still span, and says so. On the dnmt3a dimer in `super_compact` at seed
1, each chain's middle domain is held by two linkers whose targets are 23.5 and 18.5 Å:

```python
import dodo

report = dodo.rebuild("complex.pdb", mode="super_compact", seed=1, progress=False)
for linker in report.linkers:
    print(linker)
# chain A linker 223-280: span 101.8 A against a 23.5 A target (lengthened by 78 A to place a rigid unit clear of its neighbours)
# chain A linker 434-472: span 96.9 A against a 18.5 A target (lengthened by 78 A to place a rigid unit clear of its neighbours)
# chain B linker 223-280: span 91.7 A against a 23.5 A target (lengthened by 69 A to place a rigid unit clear of its neighbours)
# chain B linker 434-472: span 86.9 A against a 18.5 A target (lengthened by 69 A to place a rigid unit clear of its neighbours)
```

The summary says it twice, so that it cannot be missed: on the line of each repositioned domain,
and in a block of its own that lists every lengthened linker.

```text
  2 folded domain(s) repositioned:
    chain A FD 281-433: moved in 20 attempt(s), anchor separation 101.8 A against a 23.5 A target (its linker was lengthened by 78 A to place a rigid unit clear of its neighbours)
    chain B FD 281-433: moved in 20 attempt(s), anchor separation 91.7 A against a 23.5 A target (its linker was lengthened by 69 A to place a rigid unit clear of its neighbours)
  4 linker(s) are longer than their target on purpose: a rigid unit held by two or more linkers could not be placed clear of its neighbours with them at their target lengths, so they were lengthened until it could:
```

`lengthened`, in Ångströms and zero in the ordinary case, is a field of each `LinkerOutcome`
(`report.linkers`), `UnitPlacement` (`report.units`) and `DomainPlacement`
(`report.placements`). A compact mode on a complex is worth reading the summary for.

## Structures with unresolved residues

A crystal or cryo-EM structure contains what could be resolved. What could not be resolved is,
overwhelmingly, disordered — which is to say it is exactly what DODO exists to rebuild, and it is
not in the file. Give DODO the full-length sequence and it fills it in.

```bash
dodo rebuild 7R5J.cif --fasta 7R5J_chain_sequences.fasta -o filled.cif
```

In Python the reference is `fasta=` or a `sequences=` mapping of chain id to sequence. A
self-contained demonstration — cut forty residues out of a complete model, then let the reference
put them back:

```python
import dodo
import numpy as np

full = dodo.read_structure("model.pdb")
keep = np.ones(full.n_residues, dtype=bool)
keep[100:140] = False  # as if residues 101-140 had never been modelled
partial = full.select_residues(keep)

report = dodo.rebuild(partial, sequences={"A": full.sequence}, seed=0, progress=False)
print(report.insertions.summary())
# 40 unmodelled residue(s) inserted across 1 chain(s)
#   chain A: 872 observed of 912 in the reference, 40 inserted (1 internal gap(s)) by author numbering
print(report.assignments[0].describe())
# chain A: FD 1-100; IDR 101-140; FD 141-912
```

Filling residues in resolves `units="auto"` to `experimental`, so the 872 observed residues are
held exactly where they were and only the forty inserted ones are built.

### Matching the FASTA to the chains

The format is trivial; the mapping is not. A FASTA from the RCSB names each chain twice — the
mmCIF `label_asym_id` and the author's `auth_asym_id` — and a biological assembly renames every
chain again for each symmetry copy:

```text
>7R5J_11|Chains TA[auth I0], UA[auth I1], VA[auth I2], WA[auth I3]|Nucleoporin p58/p45|Homo sapiens
```

DODO keys chains on the author id, so `I0` is the name that wins. Matching runs four passes,
cheapest and most certain first: the id verbatim; the id with a biological assembly's `-2`/`-3`
copy suffix stripped; the chain's observed residues being found in exactly one record (or in
several records that all carry the *same* sequence, since identical entities are
interchangeable); and finally, nothing — which is reported rather than guessed at. A hand-written
`>A` or `>A some description` works too.

"Found" in the third pass is strict, because a loose rule matches chains to proteins they are
not. Every stretch of the chain with no residue missing has to occur in the record whole, as a
contiguous run, and the stretches in order; and at least one stretch has to be five residues
long, since a shorter one turns up in an unrelated record by chance. A chain too short to match
that way is reported as unmatched — name it in a header, or pass `sequences=`. Chains that share
a chain id are matched one at a time rather than as one.

A sequence line may be lower case, may end in the `*` translation tools append, and may contain
`-` alignment gaps, which are removed. Anything else is refused with the record and the character
named — a "FASTA" copied from a flat-file view with position numbers at the start of each line is
the usual case. `X`, `U`, `B`, `Z`, `O` and `J` are accepted; see
[non-standard residues](#very-short-regions-and-non-standard-residues).

`--fill-missing` falls back to the sequence the file itself declares — `SEQRES` in a PDB,
`_entity_poly` in an mmCIF — for chains no FASTA record covers. It is off by default because it
changes what gets built for any file carrying a `SEQRES` record, which is most experimental
structures.

### Where the inserted residues go

Insertion happens **after** region identification, and that ordering is load-bearing. An inserted
residue has no coordinates; it gets a placeholder alpha carbon so the arrays stay well-formed, and
that placeholder is fiction. Burial is scored from coordinates, so letting region identification
see the placeholders would let fiction decide which residues are folded — a straight line drawn
through a protein core scores as buried, and the region you most wanted rebuilt would come out
classified as structure.

Regions are therefore decided on the observed geometry, and the inserted residues spliced into that
decision by where they fall:

- strictly inside a folded domain — an unresolved surface loop — becomes a **loop** of that domain,
  rebuilt between two fixed anchors. The domain stays one domain, which is what stops its two
  halves being pulled apart;
- inside or against a disordered region extends that region;
- between two folded domains with nothing between them becomes a new connecting IDR;
- past either end of the chain extends, or creates, a terminal IDR.

Two folded domains whose connecting linker was **inserted** rather than observed are held rigid.
A linker nobody ever saw says nothing about where those domains sit relative to each other, but
their own coordinates do, and moving them apart to satisfy a prediction for residues nobody
observed would replace a measurement with a guess.

### What is refused rather than guessed

- A reference that disagrees with more than 10% of a chain's modelled residues is a different
  protein; the chain is left alone and the report says so.
- A gap whose flanking residues are further apart than the missing residues can physically span
  has no solution. It is reported before anything is inserted, not attempted.
- A region that fails to build has its placeholder residues **removed from the output**. Every
  other region DODO fails to build keeps its input coordinates, which is honest because they came
  from the input; here there is nothing to keep, so writing the placeholder would mean writing a
  straight line and calling it a structure.
- Nothing is built across a gap in the numbering that no reference covers. The residues either
  side are not treated as neighbours, by the builder or by the validator.

**Very short gaps inside a helix are the hard case.** One or two missing residues are closed
reliably. Three are the tightest closure there is — the anchors are six or seven Ångströms apart
and the helix on both sides leaves almost no room — and some cannot be built with their end
residues pinned, or at all. Measured by cutting gaps out of the helices of dnmt3a's folded domain
and rebuilding them from the reference at seed 0: all 23 one-residue gaps and all 17 two-residue
gaps were built pinned; of 12 three-residue gaps, 6 were built pinned, 4 with their pins given up
(the outcome says the seams are not guaranteed), and 2 were not built and are absent from the
output. Being under ten residues, an unbuilt gap is reported and does not fail the run.

A gap next to the first or last residue the file models is built like any other. On an all-atom
input that end is pinned from the neighbouring residue's own atoms; on an alpha-carbon-only input
there is no residue beyond the anchor to measure the junction angle against, and the outcome
lists it under `unconstrained_junctions` with the reason.

Residue numbering is preserved: an inserted residue takes the number the file's own numbering gap
left free. When the author numbering has no room — which means the numbering disagrees with the
sequence — the whole chain is renumbered from the reference and the report says so, rather than
producing a file whose numbering quietly disagrees with itself. Inserted residues are marked on the
model, so you can always tell which is which:

```python
model = report.models[0]
model.inserted  # (n_residues,) bool: True where DODO added the residue
```

### What the readers keep, and what they drop

A structure file holds more than a protein, and DODO models one alpha carbon per residue, so the
readers decide what belongs to a chain from the file's own records rather than from a list of
residue names. Everything dropped is counted in `structure.notes`, which the commands print as
`note:` lines:

- **Kept: modified residues.** A residue the file places in the polymer — named in `MODRES` or
  `SEQRES`, or before the chain's `TER`; in mmCIF, a residue with a `label_seq_id` or an entry in
  the entity tables — is part of the chain whatever it is called. Selenomethionine reads as `M`
  in the sequence and keeps the name `MSE`; it is written back as `HETATM` with a `MODRES`
  record, as deposited files have it. The common modified residues (`MSE`, `SEP`, `TPO`, `PTR`,
  `KCX`, …) and force-field names (`HIE`, `HID`, `HIP`, `HSD`, `CYX`, …) have one-letter codes;
  anything else the file places in the polymer is kept as `X`, with a note.
- **Dropped: ligands, ions, solvent.** A zinc is skipped by name. A free amino acid — a glutamate
  ligand after the chain's `TER` — is skipped too, although its name is a residue's, because it
  is bound to the chain rather than part of it.
- **Dropped: terminal caps.** `ACE`, `NH2` and other groups with no alpha carbon cannot be a
  residue here, and are left out with a note.
- **Refused: non-protein chains.** A chain none of whose residues has an alpha carbon — DNA, RNA,
  a lipid — is read, but `rebuild`, `regions` and `units` stop on it:

  ```text
  dodo: Chain 'B' is not protein: none of its 3 residue(s) (DA x1, DT x1, DG x1) has an alpha carbon, as for DNA, RNA or a lipid. DODO models polypeptides only -- one alpha carbon per residue -- so it cannot work on this structure while such a chain is in it. Remove the chain from the file, or keep only the protein chains in Python with structure.select_residues(structure.chain_index != 1).
  ```

  The selection in the message is the whole fix: `rebuild` accepts the `Structure` it returns.
- **Refused: coordinates that are not numbers.** A `nan` or `inf` coordinate is an error naming
  the atom and the line, not something to build on.

A UTF-8 byte-order mark at the start of a PDB, mmCIF or FASTA file is ignored, and `.gz` files
are read by content, whatever they are called.

Writing has two rules of its own. PDB has one column for a chain id, so ids that are longer than
one character, or blank, are renamed, and a note says which became which. mmCIF holds long ids as
they are; it writes two chains that share an id as `A` and `A-2`, since it has no `TER` to keep
them apart, and gives a chain with no id a number. Prefer mmCIF for assemblies. The lower-level helpers
`dodo.io.read_file_lines` and `dodo.io.looks_like_mmcif` are public, for code that needs to read
or sniff a file the way DODO does.

### The structure object

`Structure` is a struct-of-arrays type: one coordinate array, with `Domain` and `Chain` as
zero-copy views into it. Indices are 0-based positional throughout; PDB numbering is carried as
data and never used as an index. Spans are half-open `[start, stop)`.

```python
structure.xyz  # (n_atoms, 3)
structure.ca_xyz  # (n_residues, 3)
structure.sequence  # one-letter string
structure.domains  # every Domain across every chain
domain.xyz  # a zero-copy view; writing through it moves the domain
```

## Reproducibility

Pass `seed=` or `--seed` and the output is bit-identical across runs. Omit it and each run differs.
Both matter: the first for a figure you need to regenerate, the second for sampling.
