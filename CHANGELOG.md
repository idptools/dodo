# Changelog

This changelog starts at 2.0.

It records what changes **for you as a user** — the commands and functions you call, the
structures that come out, and the things you have to do differently. Internal restructuring is
not listed, however large, unless you can see it from outside.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[semantic versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased] — 2.0.0

DODO 2.0 is a rewrite. **It breaks the 1.x API deliberately**, so read
[Migrating from 1.x](#migrating-from-1x) at the end of this entry before upgrading a script.

The lists below record what has changed since the 2.0 code first reached `main` in August 2026,
for anyone already running it. Coming from 1.x, everything is new; start with the migration
section.

**Seeded output is not comparable across this boundary.** The same `--seed` gives a different
structure than it did in August: seams, closures, short-region targets and the backbone tables
all changed. Within one version a seed is still bit-identical.

### Highlights

- **A full backbone.** Rebuilt regions carry N, CA, C and O, not alpha carbons alone, built to
  real peptide geometry right up to the folded domains they join.
- **Dimensions predicted from the sequence.** Each disordered region is built to its
  ALBATROSS-predicted end-to-end distance; a mode scales that prediction, and a multi-model run
  is a spread of distinct conformers around it.
- **Complexes stay complexes.** Folded domains that pack together, within or across chains, move
  as one rigid unit (`dodo units`, `--units`).
- **Experimental structures.** With the full sequence (`--fasta`), the residues a structure
  never resolved are inserted and built while everything that was measured stays put.
- **Backbones for coarse-grained models.** `dodo add-backbone` puts N, C and O on any
  alpha-carbon model or trajectory, first moving the alpha carbons no backbone could be built on.
- **Look before and after.** `dodo regions` and `dodo units` show what a rebuild will do before
  it does it; `dodo validate` checks the bonds and clashes of any structure, every model.
- **Reproducible and scriptable.** `--seed`, meaningful exit statuses, PDB and mmCIF in and out,
  gzip included.

### Added

- **Complexes.** Folded domains that pack against each other are grouped into rigid units and
  move as one body or not at all, so a multi-chain structure survives the rebuild. `--units`
  (`predicted`, `experimental`, `auto`, `chains`, `none`; `units=` in Python, which also takes an
  explicit grouping), `--lock-intra-chain-interfaces`, `--min-residue-pairs` and
  `--contact-radius` control the grouping, and `dodo units` prints it without building anything.
  `RebuildReport` gains `units`, `rigid_units`, `linkers`, `interfaces`, `unbridgeable_linkers`
  and `broken_inter_chain_contacts`.
- **Residues the structure never modelled.** `dodo rebuild --fasta` (`fasta=` / `sequences=`)
  takes the full-length sequence, inserts every residue the file does not show, and builds it;
  `--fill-missing` falls back to the sequence the file itself declares. What was inserted is on
  `report.insertions` and `Structure.inserted`.
- `dodo add-backbone` and `dodo.rebuild_backbone()`: build N, C and O for a structure that is
  coarse-grained to alpha carbons — a CA-only PDB or mmCIF, multi-chain included. Chains are cut
  into bonded segments at numbering gaps and at
  alpha carbons too far apart to bond, and no peptide unit is ever built across a cut. Alpha
  carbons 2.60–3.30 Å apart get a cis unit; a trans unit flexes its bond angles so that every
  bond is exact for a spacing of 3.687–3.924 Å. The report classes every link by its spacing —
  one a trans peptide spans, that of a real cis peptide, or one no peptide spans — counts the
  peptide bonds `dodo validate` would reject, and says so plainly when more than a tenth of a
  trace is a spacing no peptide has. None of that changes `ok` or the exit status: a trace whose
  every residue received its backbone is a complete result.
- **Alpha carbons no backbone can be built on are moved first** (`--adjust-ca`, `adjust_ca=` in
  Python; `dodo.construct.ca_adjust`). The default, `repair`, moves only what cannot be built
  on — bonded neighbours a distance apart that no peptide spans, an angle that leaves N–CA–C no
  sound value, two unbonded alpha carbons closer than 3.20 Å — each by the least that will do,
  and leaves a sound trace untouched: a 7,781-residue cryo-EM structure comes back bit for bit,
  while 20 frames of a coarse-grained simulation go from 5,407 of 38,120 peptide bonds outside
  the validator's window to none for a root-mean-square movement of 0.07 Å. `strict` also brings
  every spacing and angle into the range real structures keep to, for generative-model output;
  `off` moves nothing. A cis-spaced link is kept as cis when the links beside it are sound. What
  moved, and how far, is on `CATraceReport.adjustment` and in the summary.
- Multi-model PDB and mmCIF files are read whole by `dodo add-backbone` and by the new
  `dodo.io.read_ensemble()`: one topology, one coordinate set per model, without re-scanning the
  file per model (200 mmCIF models: 0.06 s against 2.3 s for per-model reads). Multi-frame PDB
  files whose frames are separated by bare `END` records, as VMD writes them, are read as
  ensembles too; `read_structure` still reads such a file as one model, as the specification
  says. Frames of an ensemble are built in parallel processes when there is enough work to pay
  for them (`--workers`), with bit-identical results.
- GROMACS `.xtc` trajectories, via the optional [xtclib](https://github.com/holehouse-lab/xtclib)
  package (`pip install xtclib`, or the `xtc` extra): `dodo add-backbone -t run.xtc` builds one
  model per frame of an alpha-carbon trajectory, with `--frames` to select them (negative forms
  such as `-2:` included), and writes the result as a multi-model PDB/mmCIF or as an `.xtc` with
  a topology beside it, PDB or mmCIF. `dodo.io.xtc` exposes `read_xtc`, `iter_xtc_frames` and
  `write_xtc`, in Ångströms.
- `dodo validate` checks **every model** of a file and names the ones that fail;
  `dodo.validate.validate_models()` and `EnsembleReport` are the Python form. Clash findings
  carry a provenance, as bond findings already did: `5 clash (2 inherited from the input)`.
- Compressed output: an `-o` name ending in `.gz` is written as gzip. `.ent` is accepted as PDB.
- `--debug`, or `DODO_DEBUG=1`, shows the traceback of an internal error. Without it such an
  error is one line.
- **A build says what it left.** When the backbone pass ends with atoms closer than `dodo
  validate` allows, the summary of `rebuild`, `fetch` and `sequence` says so in one line — how
  many pairs, between which kinds of residue, and the closest — and the tally is on the report as
  `RebuildReport.backbone_contacts` (per model) and `backbone_contacts_total`. `add-backbone`
  reports the same for the frames it builds (`CATraceReport.contacts`, `n_contacts`,
  `closest_contact`, `closest_contact_model`), and says "no pair of atoms closer than `dodo
  validate` allows" when there is none. Neither `ok` nor the exit status depends on it.
- Report fields. `RegionOutcome`: `pinned`, `unpinned`, `pin_contact`, `skipped`,
  `unconstrained_junctions`. `RebuildReport`: `skipped`, `dropped_models`. `DimensionTarget`:
  `min_achievable`, `substituted`, `notes`, and the source `"geometric"`. `SeamStrain`:
  `ca_c_n_angle`, `c_n_ca_angle`, `omega`, `o_n_distance`, `outside`. `LinkerOutcome`,
  `UnitPlacement` and `DomainPlacement`: `lengthened`.
- `dodo.io.read_file_lines` and `dodo.io.looks_like_mmcif` are public. New modules
  `dodo.engines.closure` and `dodo.construct.seams`.
- Importable from the top level: `dodo.rebuild_backbone`, `dodo.read_ensemble`, `dodo.read_xtc`,
  `dodo.write_xtc`, `dodo.write_structure`, `dodo.find_rigid_units`, `dodo.units_from_spec`,
  and the classes `Assembly`, `RigidUnit` and `CATraceReport`.
- A `crosscheck` extra (mdtraj, gemmi, biotite) for the tests that read DODO's files back with
  independent software.

### Changed

- **Seams are pinned.** The first rebuilt alpha carbon is placed where the folded residue before
  it dictates and the last on the circle the folded residue after it allows; the seam's N, C and
  O are built planar and trans from the same geometry. Over the 63 seam peptides of dnmt3a, arf19
  and p300 at three seeds every C–N bond is 1.329 Å and omega is within 10° of trans; before, 60
  of 84 were more than 30° off. Regions almost never need the relaxed clash pass any more (0 and
  2 of 1,608 at the two seeds of a 600-structure proteome sample, where it had been 1,538). A
  seam that cannot be built to real geometry is reported with what is off (`SeamStrain.outside`).
- **Loops and linkers close without a kink.** The pseudo-angle at the closing residues now
  matches the rest of the chain (125–132° against 125.6° mid-chain on the fixtures; it had been
  about 102°).
- **Exit status.** A wrong command line — an unknown flag, or a number out of range such as
  `--seed -5` or `-j 0` — now exits `64`. It used to exit `2`, the same status as "completed with
  findings", so a script could not tell them apart. `130` on interrupt, `141` when the reader of
  the output goes away: at once if it was reading stdout, and after finishing the build and
  writing the file if it was reading only the summary on stderr.
- **`-o` is strict.** Only `.pdb`, `.ent`, `.cif` and `.mmcif`, each optionally followed by
  `.gz` (and `.xtc` on `add-backbone`). Any other name used to be written as PDB; it is now
  refused. The output path is checked before anything is built, and `rebuild` refuses to
  overwrite its own input, as `add-backbone` already did.
- **`units="auto"` reads a numbering gap as missing residues.** A gap whose flanking alpha
  carbons are too far apart to be bonded resolves `auto` to `experimental` and is named in the
  note. Such a file used to be read as complete and the gap bridged with a peptide bond.
  Consequence: a file with a gap and no reference sequence now comes back with nothing rebuilt
  and a note saying why; pass `--fasta`, or `--units predicted`.
- **`--units chains` is its own mode**, not an alias of `experimental`: every folded domain is
  held where it is, and the disordered regions the file models are still rebuilt. It was
  documented and rejected by the command line; it is now accepted.
- **Region calls are made per chain.** Score smoothing no longer runs across the boundary between
  two chains, and `auto` picks its strategy chain by chain, so a CA-only chain beside an all-atom
  one is no longer scored against the all-atom threshold. Calls on multi-chain inputs can change
  (three chains of 6kn7 do); single-chain inputs are unaffected.
- **Very short regions.** A region of fewer than five residues takes its target from bond
  geometry or from measured chains rather than from a prediction, and any target is clamped up
  to what real chains of that length span as well as down to 95% of the contour length. `dodo
  sequence MK` now builds; it used to fail.
- **Non-standard residues** (`X`, `U`, `O`, `B`, `Z`, `J`) are substituted for the prediction
  only — `X` as glycine, `U` as cysteine, `O` as lysine, `B` as asparagine, `Z` as glutamine,
  `J` as leucine — and noted; a region more than 10% non-standard takes the analytical estimate.
  Any of them used to stop the run with an error from the predictor.
- **Connecting regions report two numbers**: the measured separation of their anchors, and the
  prediction, each under its own name. The summary used to print the prediction and call it the
  separation.
- **A linker lengthened to keep a rigid unit clear of its neighbours is reported as such**, on
  the line of the domain it moved and in a list of every lengthened linker. It happens in the
  compact modes on complexes, and the summary used to show only a span far from its target.
- **Notes name their chains.** In the summary of a multi-chain rebuild, a note about a chain
  starts with its id, and one that applies to several is printed once: `chains S, Z: no folded
  domain found; ...`.
- **A region skipped for length is not a failure.** With `min_length=` raised, shorter regions
  are listed under `report.skipped`, stay attached to the folded domain they are bonded to when
  it moves, and no longer make `report.ok` false.
- **Messages.** Everything DODO has to say about a run is a `note:` line on stderr, Python
  warnings included, and `-q` on the commands that build silences all of them. Notes stay with
  the lines they describe when output is piped. A note about the written file (chain ids renamed)
  comes after `wrote ...`. The compiled kernel falling back to numpy, and a residue left without
  a backbone, are reported instead of passing silently.
- **The progress indicator covers every stage** — reading the file, identifying regions, finding
  rigid units, positioning, rebuilding — instead of the rebuild alone, and `dodo regions`,
  `dodo units` and `dodo add-backbone` show it too. `-q` suppresses it on all of them.
- **The validator is stricter.** Clash exclusion is by bond count — pairs within three bonds —
  rather than "any two atoms of adjacent residues", which had hidden real collisions; residues
  either side of a numbering gap are not neighbours; `validate_clashes(atom_exclude_within=)`
  now defaults to 0. Counts on deposited structures can rise (6kn7: 131 → 143 clashes). A
  strained seam is only a seam up to 4.958 Å; beyond that it is a chain break.
- **Reading files.** What belongs to a chain is decided from the file's own records (`MODRES`,
  `SEQRES`, the position of `TER`; mmCIF entity tables or `label_seq_id`) instead of a list of
  residue names. Modified residues are kept and written back as `HETATM` with `MODRES`; free
  amino-acid ligands and terminal caps (ACE, NH2) are dropped with a note; an unknown residue
  the file places in the polymer is kept as `X`. A chain with no alpha carbons at all (DNA, RNA)
  is refused with a message naming it and the selection that drops it.
- **Writing files.** mmCIF writes two chains that share an id as `A` and `A-2` and holds long
  chain ids whole; `_entity_poly_seq` is read and written.
- **FASTA matching by sequence is stricter.** Each run of consecutively numbered residues must
  occur in the record as a contiguous stretch, in order, and at least one run must be five
  residues long. An unrelated short chain is no longer matched to the protein's record.
  Sequence lines are validated: digits and punctuation are refused rather than read as residues.
- **`add-backbone` geometry.** The placement tables and the Ramachandran term are derived from
  4,000 AlphaFold folded domains pooled at equal weight with half of the disordered simulation
  frames, with a separate map for glycine. Helices survive: on 6kn7 reduced to alpha carbons,
  98% of the helix hydrogen bonds are kept and no peptide bond is outside the validator's window
  (262 of 7,750 were). `-j`, `--break-distance` and `--xtc-precision` are validated when the
  command line is parsed; an existing file at the default topology path is not overwritten;
  coordinates a PDB file cannot hold are refused before the build, not after it.
- **Prolines get a phi their ring can close on.** The refinement now scores proline on its own
  Ramachandran map, so all-atom models built on DODO's backbones clash far less. On a STARLING
  ensemble with 22 prolines, 93.7% of them come out within 45° of −63° where 34.5% did
  (`--adjust-ca strict`). The cost is N–CA–C: more residues have a strained angle on generated
  and coarse-grained traces. Real structures come out as accurately as before, or slightly better.
- **The peptide after a proline faces the right way more often.** The refinement turns one peptide at
  a time, and could get stuck with this one upside down, mostly before a glycine. It now also tries
  turning it over and keeps whichever scores better. On 200 AlphaFold models rebuilt from alpha
  carbons, 3 of 158 proline–glycine peptides come out flipped, where 25 did before prolines had a map.
- **Prolines fit after the residue before them, another proline included.** `--adjust-ca strict` now
  gives the alpha carbons running into a proline a twist and an angle that real chains have, and
  keeps the angle at the proline to 130°. The first proline of a pair also has its own Ramachandran
  map. On the same STARLING ensemble, residues before a proline with ψ between −120° and −60° go from
  146 to 2 of 1,100. With all three proline changes, its median energy after all-atom repacking goes
  from −377 to −1,647 kcal/mol, and it is lower in all 50 frames.
  `strict` moves alpha carbons further to do it: 0.67 Å root-mean-square there and 3.2 Å at most, up
  from 0.27 Å and 1.1 Å. The radius of gyration changes by 0.3% at most.
  Nearly all links real chains have are left alone, cis ones included: on 619 X-ray, cryo-EM and NMR chains,
  about 1 link into a proline in 80 is turned.
- **Speed.** The 600-structure proteome sample rebuilds in 109 s where it took 218 s (prediction
  cache off). `add-backbone` builds a 140-residue frame in 7–15 ms.

### Removed

- The constants `CLASH_RELAXATION_LADDER`, `OMEGA_TRANS` and `HEAVY_ATOM_COUNTS`, none of which
  the code used any longer.

### Fixed

- A file with a gap in its numbering and no header was treated as complete, and the two sides of
  the gap were joined by one peptide bond across the missing residues.
- One point mutation between the structure and the reference sequence no longer misplaces the
  inserted residues.
- A free amino-acid ligand was read as a second chain; a modified residue with `MODRES` was
  deleted, leaving a hole.
- Models of one run no longer share state: a loop rebuilt in model 1 was marked as rebuilt in
  model 2, and `rebuild(strategy="preset")` changed the caller's structure.
- A multi-model rebuild of an experimental structure now varies the size of terminal regions
  from model to model, as a predicted one always did.
- `max_expansion` no longer fails dnmt3a's 41-residue linker.
- Two chains sharing a chain id, or with no chain id, can be rebuilt with the backbone on.
- A single-residue rebuilt region gets its backbone.
- Missing-residue insertion preserves matching author numbering in repeated sequences, so a
  missing terminal stretch is added at the correct end of the chain; a gap next to the first or
  last modelled residue no longer stops the run.
- FASTA matching gives author chain IDs precedence over other records' mmCIF label aliases,
  while still rejecting conflicting records that claim the same author ID.
- Rebuilding accepts an anchor with a carbonyl oxygen but no carbonyl carbon; the unavailable
  seam constraint is omitted instead of aborting the run.
- `add-backbone` built a 0.92 Å peptide bond across a real cis peptide and reported nothing.
- `add-backbone` made about a third of real cis peptides trans, because it only took alpha carbons
  2.89–3.05 Å apart for cis. The range is now 2.70–3.20 Å, measured on 619 X-ray, cryo-EM and NMR
  chains: 232 of their 247 cis peptides are built cis, up from 159, and no more trans ones are.
- The compiled refinement kernel and its numpy fallback gave different coordinates for the same
  seed (up to 1 Å). They now agree to rounding, which shifted the kernel's output once.
- Refinement and the clash polish now treat atoms more than three bonds apart as contacts even
  in adjacent residues, which removes most of the tight O–C and O–O pairs they used to create.
- `-o out.pdb.gz` wrote plain text that DODO could not read back.
- A UTF-8 byte-order mark dropped the first record of a FASTA file and the first atom of a PDB
  file. `NaN` and infinite coordinates are refused at reading, naming the atom and the line.
- `dodo validate` reported on the first model only; a file whose second model was broken was
  called valid.
- Raw tracebacks on `--seed -5`, on `dodo regions ... | head -1`, and on any internal error.
- `dodo fetch`: a redirect is checked against the allowed hosts at every hop, not only the
  first; a gene symbol that looks like an accession (`P2RY12`) is looked up as a name when the
  AlphaFold database does not know it.
- `superpose` returned an arbitrary rotation for two point pairs.
- A pair of alpha carbons at exactly 3.20 Å is clear, in the walk and in the clash count of
  `dodo.geometry.metrics` alike; the two used to disagree.

### Migrating from 1.x

1.x here means the releases numbered V0.01 to V0.15 in the old README: the `dodo.build` module
and the three `pdb-from-*` commands. What follows was established from that code and checked
against 2.0 as it runs now.

**Before anything else: the same mode name gives a different structure.** 1.x modes were
Ångströms per residue; 2.0 modes are multipliers on the predicted end-to-end distance. Short
regions come out larger than 1.x made them and long ones smaller, crossing over near 80 residues.

| Mode | 1.x (Å per residue) | 2.0 (× predicted) |
|---|---|---|
| `super_compact` | 0.3 | 0.4× |
| `compact` | 0.55 | 0.7× |
| `normal` | 0.8 | 1.0× |
| `predicted` | used the prediction | 1.0× — now a synonym of `normal` |
| `expanded` | 1.05 | 1.3× |
| `super_expanded` | 1.3 | 1.6× |
| `max_expansion` | 1.65 | 2.0× |

A length per residue is linear in chain length, but real IDR end-to-end distance scales as
roughly N^0.5 to N^0.6, so 1.x could agree with the prediction at one length only: its `normal`
gave 80 Å at 100 residues, about right, and 400 Å at 500, where the prediction is nearer 190 Å.

#### Installing

| | 1.x | 2.0 |
|---|---|---|
| Python | 3.8 to 3.11 | 3.10 or newer |
| Distribution name | `dodo` | `idptools-dodo` (the import is still `dodo`) |
| Dependencies | cython, numpy, metapredict, getSequence, sparrow, matplotlib | numpy, scipy, numba, tqdm, getSequence, sparrow |
| Before installing | `pip install cython numpy` | nothing |

#### Commands

| 1.x | 2.0 |
|---|---|
| `pdb-from-pdb in.pdb -o out.pdb` | `dodo rebuild in.pdb -o out.pdb` |
| `pdb-from-name human p53 -o out.pdb` | `dodo fetch "human p53" -o out.pdb` — a name of several words now needs quotes |
| `pdb-from-sequence SEQ -o out.pdb` | `dodo sequence SEQ -o out.pdb` |

| 1.x flag | On | 2.0 |
|---|---|---|
| `-o`, `--out_path` | all three | `-o`, `--out`; the extension must be `.pdb`, `.ent`, `.cif` or `.mmcif`, optionally `.gz` |
| `-m`, `--mode` | all three | `-m`, `--mode` — same names, different meaning |
| `-n`, `--num_models` | all three | `-n`, `--models` |
| `-c`, `--no_CONECT_lines` | all three | `--no-conect` (no short form) |
| `-f`, `--no_FD_atoms` | name, pdb | `--ca-only` |
| `-b`, `--beta_for_FD_IDR` | name, pdb | `-b`, `--annotate-regions` (still 0 for disordered, 100 for folded) |
| `-s`, `--silent` | name, pdb | `-q`, `--quiet` — **`-s` now means `--strategy`** |
| `-u`, `--use_metapredict` | name, pdb | removed; choose a structure-based strategy with `-s density`, `contact` or `plddt` |
| `-l`, `--linear_placement` | name, pdb | removed, no equivalent |
| `-j`, `--just_fds` | name, pdb | removed from the command line; see the recipe below |
| `-apr`, `--attempts_per_region` | name, pdb | removed; 40 attempts per region, not configurable |
| `-apc`, `--attempts_per_coord` | name, pdb | removed |
| `-apr`, `--attempts_per_residue` | sequence | removed (note the same short flag meant something else there) |
| `-api`, `--attempts_per_IDR` | sequence | removed |

New in 2.0 and without a 1.x counterpart: `--seed`, `--backbone` / `--no-backbone`,
`--no-cache`, `--cache-structures`, `--units`, `--fasta`, and the commands `dodo regions`,
`dodo units`, `dodo validate` and `dodo add-backbone`.

#### Python

The three functions of `dodo.build` wrote a file and returned `None`. Their replacements return
a `RebuildReport` and write nothing; writing is a separate call.

| 1.x | 2.0 |
|---|---|
| `build.pdb_from_pdb(path, out_path=...)` | `report = dodo.rebuild(path)`, then `dodo.write_pdb(report.models, out_path)` |
| `build.pdb_from_name(name, out_path=...)` | `accession = dodo.resolve_uniprot_accession(name)`, `path = dodo.fetch_alphafold(accession)`, then as above |
| `build.pdb_from_sequence(seq, out_path=...)` | `report = dodo.build_from_sequence(seq)`, then `dodo.write_pdb(...)` |

| 1.x parameter | 2.0 |
|---|---|
| `out_path=` | the `path` argument of `dodo.write_pdb` or `dodo.write_structure` (which also writes mmCIF) |
| `mode=` | `mode=`, same names, different meaning |
| `num_models=N` | `n_models=N` |
| `CONECT_lines=False` | `write_pdb(..., conect=False)` |
| `include_FD_atoms=False` | `write_pdb(..., ca_only=True)` |
| `beta_for_FD_IDR=True` | `write_pdb(..., annotate_regions=True)` |
| `verbose=False` | nothing is printed; read `report.summary()` if you want it. `progress=False` turns off the progress indicator of `rebuild` |
| `use_metapredict=True` | removed; `strategy="density"` (the default for all-atom input), `"contact"` or `"plddt"` |
| `regions_dict={...}` on `pdb_from_pdb` | `dodo.assign_regions_from_spec(structure, spec)` then `dodo.rebuild(structure, strategy="preset")`. 1.x keyed regions `idr_1`, `folded_2`, … with 0-based `[start, end]` pairs; a 2.0 spec is `{"A": [("idr", 1, 282), ("folded", 283, 912)]}`, in the file's own residue numbers, inclusive, and must cover the whole chain |
| `linear_placement=True` | removed, no equivalent |
| `just_fds=True` | removed; see the recipe below |
| `graph=True` | removed, with the matplotlib dependency |
| `attempts_per_region=`, `attempts_per_coord=` | removed |
| `attempts_per_res=`, `attempts_per_idr=`, `end_coord=` on `pdb_from_sequence` | removed |
| `except dodoException` | `except dodo.DodoError`, the base of every error DODO raises; file errors are `StructureFileError`, retrieval errors `dodo.exceptions.RetrievalError` |

```python
# 1.x:  build.pdb_from_pdb("in.pdb", out_path="out.pdb", mode="expanded", num_models=10)
import dodo

report = dodo.rebuild("in.pdb", mode="expanded", n_models=10, seed=0)
print(report.summary())  # what happened, per region; report.ok says whether it all worked
dodo.write_pdb(report.models, "out.pdb")
```

`just_fds=True` wrote each folded domain to its own file. There is no flag for it, but the pieces
are all public:

```python
import dodo
import numpy as np

structure = dodo.read_structure("in.pdb")
for domain in dodo.assign_regions(structure)[0].domains:
    if domain.kind is dodo.DomainKind.FOLDED:
        keep = np.zeros(structure.n_residues, dtype=bool)
        keep[domain.span.start : domain.span.stop] = True
        first = structure.residue_id(domain.span.start)
        last = structure.residue_id(domain.span.stop - 1)
        dodo.write_pdb(structure.select_residues(keep), f"in_{first}_{last}.pdb")
```

#### What else is different in the output

- Rebuilt regions have a backbone (N, CA, C, O) by default; `--no-backbone` gives the
  alpha-carbon-only regions 1.x wrote. Side chains are still not built.
- A multi-model file is a spread of conformers: each model draws its own dimensions, where 1.x
  built every model to one. Folded domains are still placed once and held fixed across models.
  (1.x targeted only the mean predicted distance. Measured on an early 2.0 engine, the
  coefficient of variation of end-to-end distance across conformers was 0.006–0.045, where a
  freely-rotating chain with the same bond length and angle window gives 0.35–0.48: sixty models
  of a 200-residue IDR spanning 1.9 Å of extension is one conformation sampled sixty times.)
- Output is reproducible with `--seed`; 1.x had no seed.
- The exit status means something: `0` success, `1` error, `2` completed but not clean, `64` a
  wrong command line.
- Atom names are in the PDB format's own columns and the element column is written. (1.x
  right-justified atom names from column 13 and omitted the element, with the result that MDTraj
  read its CA-only output as 912 *calcium* atoms.)

Not established from the 1.x code, so not claimed here: how 1.x numbered the residues of a
structure whose file numbering did not start at 1, and what its output looked like for inputs
with more than one chain.
