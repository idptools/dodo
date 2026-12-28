# DODO

re**D**esign c**O**mputationally generate**D** pr**O**teins

DODO takes a predicted protein structure, works out which parts are folded domains and which are
intrinsically disordered regions, and rebuilds the disordered parts so they adopt realistic
polymer dimensions instead of AlphaFold's characteristic extended spaghetti.

AlphaFold isn't trying to represent a disordered region as an ensemble — an IDR has no single
structure to predict. But for figures and presentations it is useful to have those regions *look*
like what they are.

```bash
pip install git+https://github.com/idptools/dodo.git
```

```bash
dodo fetch P04637 -o p53_dodo.pdb
```

```python
import dodo

report = dodo.rebuild("AF-P04637-F1-model_v6.pdb", mode="expanded", n_models=10, seed=0)
print(report.summary())
dodo.write_pdb(report.models, "p53_dodo.pdb")
```

## What 2.0 does

- **Builds the whole backbone** — N, CA, C and O — on every region it rebuilds, to real peptide
  geometry right up to the folded domains.
- **Builds to predicted dimensions.** Each region's end-to-end distance comes from ALBATROSS, a
  [mode](guide.md#build-modes) scales it, and several models are a spread of conformers.
- **Keeps a [complex](guide.md#complexes) a complex**: folded domains that pack together move as
  one rigid unit.
- **Fills in [unresolved residues](guide.md#structures-with-unresolved-residues)** of an
  experimental structure from its full sequence, without moving what was measured.
- **Adds a backbone to [alpha-carbon models](guide.md#alpha-carbon-models-and-trajectories)** —
  coarse-grained structures and their trajectories — with `dodo add-backbone`.
- **Shows its working**: `dodo regions` and `dodo units` before a rebuild, `dodo validate` after.

The {doc}`guide` covers all of it. Coming from 1.x, the API has changed: see the migration
notes in the [changelog](https://github.com/idptools/dodo/blob/main/CHANGELOG.md#migrating-from-1x).

```{toctree}
:maxdepth: 2
:caption: Contents

algorithm
guide
validation
api/index
```

## What gets installed

Requires Python 3.10 or newer. The install brings numpy, scipy, numba, getSequence, tqdm,
[xtclib](https://github.com/holehouse-lab/xtclib), which reads and writes GROMACS `.xtc`
trajectories, and [sparrow](https://github.com/idptools/sparrow), which is installed from GitHub
because it is not published on PyPI. sparrow is what provides ALBATROSS, and it brings torch with
it; torch is only loaded when a prediction is actually needed, and predictions are cached, so most
runs never load it.

The *dimensions* DODO builds to come from ALBATROSS, which predicts them from the sequence itself.
There is a fallback — an analytical polymer scaling law that is blind to sequence composition —
used only when ALBATROSS cannot be: when the predictor fails, or when more than a tenth of a
region is non-standard residues. The difference is not subtle. For a 100-residue poly-glutamate
region ALBATROSS predicts 122.2 Å and the fallback estimates 68.8 Å; for poly-glycine the fallback
*over*estimates, 68.8 Å against 54.9 Å. DODO says so in the report whenever it has fallen back.

## What DODO is not

It is a geometric sampler, not a force field, and a multi-model file is not a trajectory. The
conformations are physically plausible and correctly sized; they are not sampled from a Boltzmann
distribution. It is a geometric sampler, not a substitute for a simulation.

## Where things are

- {doc}`algorithm` — what DODO actually does, in seven steps, and why the order matters
- {doc}`guide` — the command line and the Python API
- {doc}`validation` — how DODO checks its own output, and what the reference numbers are
- {doc}`api/index` — the generated reference

Source, issues and the changelog live at
[github.com/idptools/dodo](https://github.com/idptools/dodo).
