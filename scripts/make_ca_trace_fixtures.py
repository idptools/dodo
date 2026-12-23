"""Regenerate the alpha-carbon-trajectory fixtures used by ``tests/unit/test_ca_trace.py``.

``tests/data/structures/synuclein_ca.pdb`` and ``synuclein_ca_20frames.xtc`` are real output
of STARLING, the Holehouse lab's coarse-grained ensemble generator: 140 alpha carbons of
alpha-synuclein, and the first 20 frames of the 400-frame trajectory that xtclib ships as its own
example (``example/synuclein_STARLING.{pdb,xtc}`` in https://github.com/holehouse-lab/xtclib).
The PDB is copied as-is; the XTC is rewritten by xtclib from the first 20 decoded frames, which
reproduces those frames bit for bit (xtclib's encoder is byte-identical to GROMACS's, and a
decode-encode-decode round trip returns the same integers).

Why a real trajectory rather than a synthetic one: STARLING's virtual bonds are not regularised
-- across these 20 frames consecutive alpha carbons sit anywhere from 0.26 to 8.46 A apart -- and
that is exactly the kind of input the alpha-carbon backbone code has to survive and report on.

Requires xtclib and network access (the source is downloaded from GitHub on demand).

    python scripts/make_ca_trace_fixtures.py
"""

from __future__ import annotations

import shutil
import tempfile
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DESTINATION = ROOT / "tests" / "data" / "structures"
SOURCE = "https://raw.githubusercontent.com/holehouse-lab/xtclib/main/example/"
FRAMES = 20


def main() -> None:
    """Download the source files, copy the PDB and rewrite the first frames of the XTC."""
    import xtclib

    with tempfile.TemporaryDirectory() as scratch:
        pdb = Path(scratch) / "synuclein_STARLING.pdb"
        xtc = Path(scratch) / "synuclein_STARLING.xtc"
        for target in (pdb, xtc):
            urllib.request.urlretrieve(SOURCE + target.name, target)

        shutil.copy(pdb, DESTINATION / "synuclein_ca.pdb")
        data = xtclib.read_xtc(str(xtc))
        out = DESTINATION / "synuclein_ca_20frames.xtc"
        xtclib.write_xtc(
            str(out),
            data["coords"][:FRAMES],
            time=data["time"][:FRAMES],
            step=data["step"][:FRAMES],
            box=data["box"][:FRAMES],
        )
        back = xtclib.read_xtc(str(out))
        if not np.array_equal(back["coords"], data["coords"][:FRAMES]):
            raise SystemExit("the trimmed trajectory does not reproduce the source frames")
        print(f"wrote {out} ({out.stat().st_size} bytes, {FRAMES} frames, {back['natoms']} atoms)")
        print(f"wrote {DESTINATION / 'synuclein_ca.pdb'}")


if __name__ == "__main__":
    main()
