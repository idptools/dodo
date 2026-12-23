"""Measure the backbone DODO builds on alpha carbons against the atoms that were really there.

The numbers quoted for ``refine`` in :func:`dodo.construct.ca_backbone.add_backbone_to_rebuilt`
come from here, so that they can be taken again whenever the tables or the refinement change.

The held-out half of ``tests/data/backbone/frames`` -- the odd-indexed frames, which
``derive_peptide_table.py`` derives nothing from -- is reduced to its alpha carbons and handed
to :func:`dodo.rebuild_backbone`, once without refinement and once with. Every N, C and O that
comes back is compared with the atom the frame held, and the spread of the N-CA-C angle with
the spread in the frames themselves.

    python scripts/measure_backbone_accuracy.py tests/data/backbone/frames

MEASURED with the tables and the refinement as shipped::

    50 held-out frames, 11,057 residues
                          N        C        O      N-CA-C spread
    placed only       0.164    0.236    0.674   10.09 degrees
    refined           0.132    0.167    0.478    3.20 degrees
    the frames                                   2.83 degrees

Mean distance from the true atom, in Angstroms, over every residue; the spread is a standard
deviation. Deterministic: there is no seed anywhere in the placement or the refinement.
"""

from __future__ import annotations

import argparse
import importlib.util
import sys
import warnings
from pathlib import Path

import numpy as np

import dodo
from dodo.io import read_structure
from dodo.structure import Structure

BACKBONE = ("N", "CA", "C", "O")


def _held_out(frames: Path) -> list[Path]:
    """Return the frames the tables were not derived from, by the derivation's own rule."""
    script = Path(__file__).with_name("derive_peptide_table.py")
    spec = importlib.util.spec_from_file_location("derive_peptide_table", script)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    held_out: list[Path] = module.held_out_frames(frames)
    return held_out


def per_residue(structure: Structure) -> dict[str, np.ndarray]:
    """Return each backbone atom as an ``(n_residues, 3)`` array, NaN where a residue lacks it."""
    atoms = {name: np.full((structure.n_residues, 3), np.nan) for name in BACKBONE}
    for name in BACKBONE:
        rows = np.flatnonzero(structure.atom_name == name)[::-1]  # the first of a name wins
        atoms[name][structure.residue_index[rows]] = structure.xyz[rows]
    return atoms


def n_ca_c(atoms: dict[str, np.ndarray]) -> np.ndarray:
    """Return the N-CA-C angle of every residue that has all three atoms, in degrees."""
    first = atoms["N"] - atoms["CA"]
    second = atoms["C"] - atoms["CA"]
    cosine = (first * second).sum(axis=1) / (
        np.linalg.norm(first, axis=1) * np.linalg.norm(second, axis=1)
    )
    angle: np.ndarray = np.degrees(np.arccos(np.clip(cosine[np.isfinite(cosine)], -1.0, 1.0)))
    return angle


def measure(frames: list[Path]) -> dict[str, dict[str, float]]:
    """Build every frame's backbone from its alpha carbons, both ways, and compare."""
    errors: dict[str, dict[str, list[np.ndarray]]] = {
        label: {name: [] for name in ("N", "C", "O", "angle")} for label in ("placed", "refined")
    }
    true_angles: list[np.ndarray] = []
    residues = 0
    for path in frames:
        truth = read_structure(path)
        real = per_residue(truth)
        # A residue with no alpha carbon (a capping group) is not part of the trace: nothing
        # is built on it, and the residues either side keep their order.
        traced = np.all(np.isfinite(real["CA"]), axis=1)
        real = {name: atoms[traced] for name, atoms in real.items()}
        residues += int(traced.sum())
        true_angles.append(n_ca_c(real))
        for label, refine in (("placed", False), ("refined", True)):
            report = dodo.rebuild_backbone(truth, refine=refine, workers=1, progress=False)
            if not report.ok:
                raise SystemExit(f"{path.name}: {report.summary()}")
            built = per_residue(report.models[0])
            if built["CA"].shape != real["CA"].shape or not np.array_equal(built["CA"], real["CA"]):
                raise SystemExit(f"{path.name}: the alpha carbons built on are not the frame's.")
            for name in ("N", "C", "O"):
                distance = np.linalg.norm(built[name] - real[name], axis=1)
                errors[label][name].append(distance[np.isfinite(distance)])
            errors[label]["angle"].append(n_ca_c(built))
    result: dict[str, dict[str, float]] = {
        label: {
            **{name: float(np.concatenate(found[name]).mean()) for name in ("N", "C", "O")},
            "spread": float(np.concatenate(found["angle"]).std()),
        }
        for label, found in errors.items()
    }
    result["frames"] = {"spread": float(np.concatenate(true_angles).std())}
    result["size"] = {"frames": float(len(frames)), "residues": float(residues)}
    return result


def main(argv: list[str] | None = None) -> int:
    """Print the table in the module docstring."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("frames", type=Path, help="Directory of the all-atom frames.")
    args = parser.parse_args(argv)
    held_out = _held_out(args.frames)
    if not held_out:
        parser.error(f"no .pdb or .pdb.gz frames in {args.frames}")
    warnings.simplefilter("ignore")
    found = measure(held_out)
    size = found["size"]
    print(f"{int(size['frames'])} held-out frames, {int(size['residues']):,} residues")
    print(f"{'':15s}{'N':>8s}{'C':>9s}{'O':>9s}      N-CA-C spread")
    for label, name in (("placed", "placed only"), ("refined", "refined")):
        row = found[label]
        print(
            f"{name:15s}{row['N']:8.3f}{row['C']:9.3f}{row['O']:9.3f}{row['spread']:8.2f} degrees"
        )
    print(f"{'the frames':15s}{'':26s}{found['frames']['spread']:8.2f} degrees")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
