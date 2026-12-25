"""The backbone tables are auditable: re-derivable by a committed script, with pinned accuracy.

``dodo.construct.ca_backbone`` bakes measured lookup tables into source -- a 4-CA 1D table keyed
on one CA pseudo-dihedral, a 5-CA 2D table keyed on two, the confidence of every cell -- and
``dodo.construct.backbone_refine`` a Ramachandran penalty. :mod:`scripts.derive_peptide_table`
regenerates every one of them from two sources: the even-indexed half of the committed
disordered frames in ``tests/data/backbone/frames`` and a fixed sample of AlphaFold folded
domains that is NOT in the repository. So the regeneration test runs where that dataset is and
skips where it is not; the committed constants are the source of truth at run time.

What always runs is what the constants are for: placement accuracy on the HELD-OUT half of the
disordered frames, which nothing was derived from, and the helices of a real protein reduced to
its alpha carbons.
"""

from __future__ import annotations

import functools
import importlib.util
from pathlib import Path

import numpy as np
import pytest

from dodo.construct.ca_backbone import backbone_from_ca
from dodo.io import read_structure

REPO_ROOT = Path(__file__).resolve().parents[2]
FRAMES_DIR = REPO_ROOT / "tests" / "data" / "backbone" / "frames"
STRUCTURES = REPO_ROOT / "tests" / "data" / "structures"


def _load_deriver() -> object:
    """Load the (non-package) derivation script under ``scripts/`` as a module."""
    spec = importlib.util.spec_from_file_location(
        "derive_peptide_table", REPO_ROOT / "scripts" / "derive_peptide_table.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_DERIVE = _load_deriver()


def _held_out_frames() -> list[Path]:
    return _DERIVE.held_out_frames(FRAMES_DIR)  # type: ignore[attr-defined,no-any-return]


class TestTheDerivationIsReproducible:
    def test_the_script_regenerates_the_shipped_constants(self) -> None:
        """The derivation, run on its two datasets, reproduces every shipped constant.

        This is what makes the tables auditable rather than magic numbers: change the method,
        the sample or the pooling and this fails. Covers the 1D and 2D tables, the trailing
        table and the leading marginal, their confidences, the Ramachandran penalties (the
        general one, glycine's and proline's) and the three end tables. Needs the folded domains,
        which are not in the repository.
        """
        folded = _DERIVE.folded_directory()  # type: ignore[attr-defined]
        if folded is None:
            pytest.skip("the folded-domain dataset the tables are derived from is not here")
        result = _DERIVE.derive(FRAMES_DIR, folded)  # type: ignore[attr-defined]
        problems = _DERIVE.verify(result)  # type: ignore[attr-defined]
        assert not problems, "; ".join(problems)
        # The counts ca_backbone and backbone_refine state beside the constants.
        assert (result["n_disordered"], result["n_disordered_2d"]) == (8392, 8341)
        assert (result["n_folded"], result["n_folded_2d"]) == (528327, 520777)
        assert (result["n_phi_psi_disordered"], result["n_phi_psi_folded"]) == (8443, 536013)

    def test_the_disordered_half_is_the_documented_size(self) -> None:
        """Fifty frames train and fifty are held out, and they are different frames."""
        train = _DERIVE.training_frames(FRAMES_DIR)  # type: ignore[attr-defined]
        held_out = _held_out_frames()
        assert len(train) == len(held_out) == 50
        assert not set(train) & set(held_out)
        units = _DERIVE.collect(train)  # type: ignore[attr-defined]
        assert int(np.count_nonzero(units["bin_i"] >= 0)) == 8392
        assert int(np.count_nonzero(units["bin_j"] >= 0)) == 8341
        assert units["phi"].shape[0] == 8443

    def test_the_folded_sample_is_a_fixed_function_of_the_file_names(self) -> None:
        """The ranking depends on the names and the seed alone, so anyone gets the same sample."""
        names = [f"AF-{k:05d}.pdb" for k in range(200)]
        ranked = _DERIVE.ranked(names)  # type: ignore[attr-defined]
        assert ranked == _DERIVE.ranked(list(reversed(names)))  # type: ignore[attr-defined]
        assert sorted(ranked) == names and ranked != names
        assert ranked[:3] == ["AF-00088.pdb", "AF-00056.pdb", "AF-00097.pdb"]
        assert _DERIVE.ranked(names, seed="another") != ranked  # type: ignore[attr-defined]

    def test_the_ramachandran_recipe_is_the_one_written_down(self) -> None:
        """Histogram, 3x3 wrapped box, over its maximum, minus log TEN, capped at three."""
        phi = np.array([-65.0, -65.0, -65.0, -65.0, -140.0, 60.0])
        psi = np.array([-40.0, -40.0, -40.0, -40.0, 140.0, 40.0])
        table = _DERIVE.derive_rama([({"phi": phi, "psi": psi}, 1.0)])  # type: ignore[attr-defined]
        assert table.shape == (12, 12)
        # Four pairs in one cell: its 3x3 neighbourhood is the maximum, 4/9, so costs nothing.
        assert table[3, 4] == 0.0 and table[2, 3] == 0.0
        # One pair in a cell: a quarter of that, log10(4) -- not ln(4) = 1.386.
        assert table[1, 10] == pytest.approx(np.log10(4.0), abs=1e-12)
        assert table[8, 7] == pytest.approx(np.log10(4.0), abs=1e-12)
        # Nothing anywhere near: capped.
        assert table[10, 0] == 3.0


class TestShippedTableAccuracy:
    """Pin the placement's accuracy on the HELD-OUT disordered frames.

    Place backbones from CA and measure the error, so a regression in the tables, the
    confidences or the placement math becomes visible. These frames took no part in the
    derivation.
    """

    @staticmethod
    def _errors() -> dict[str, float]:
        from dodo.construct.backbone_refine import refine_backbone
        from dodo.construct.ca_backbone import _prior_strength

        errors: dict[str, list[float]] = {
            key: []
            for key in (
                "c",
                "n",
                "first_c",
                "refined_c",
                "refined_n",
                "last_unit_c",
                "end_n",
                "end_c",
                "end_flipped",
            )
        }
        for frame in _held_out_frames():
            for residues in _DERIVE.read_backbone(frame).values():  # type: ignore[attr-defined]
                cas = np.array([r["CA"] for r in residues])
                m = len(cas)
                if m < 5:
                    continue
                built = backbone_from_ca(cas)
                assert built.confidence is not None
                refined = refine_backbone(
                    cas, built.n_xyz, built.c_xyz, azimuth_prior=_prior_strength(built.confidence)
                )
                # Interior table units; the terminal atoms and the first unit are measured apart.
                for i in range(1, m - 2):
                    truth = residues[i]["C"]
                    errors["c"].append(float(np.linalg.norm(built.c_xyz[i] - truth)))
                    errors["refined_c"].append(float(np.linalg.norm(refined.c_xyz[i] - truth)))
                for i in range(2, m - 1):
                    truth = residues[i]["N"]
                    errors["n"].append(float(np.linalg.norm(built.n_xyz[i] - truth)))
                    errors["refined_n"].append(float(np.linalg.norm(refined.n_xyz[i] - truth)))
                errors["first_c"].append(float(np.linalg.norm(built.c_xyz[0] - residues[0]["C"])))
                # The chain's last unit, as placed; and the atoms no unit covers, as refined.
                errors["last_unit_c"].append(
                    float(np.linalg.norm(built.c_xyz[m - 2] - residues[m - 2]["C"]))
                )
                errors["end_n"].append(float(np.linalg.norm(refined.n_xyz[0] - residues[0]["N"])))
                errors["end_c"].append(
                    float(np.linalg.norm(refined.c_xyz[m - 1] - residues[m - 1]["C"]))
                )
                for i in (0, m - 1):
                    true = np.cross(residues[i]["N"] - cas[i], residues[i]["C"] - cas[i])
                    made = np.cross(refined.n_xyz[i] - cas[i], refined.c_xyz[i] - cas[i])
                    errors["end_flipped"].append(float(np.dot(true, made) < 0.0))
        return {key: float(np.mean(values)) for key, values in errors.items()}

    def test_interior_accuracy_matches_the_documentation(self) -> None:
        """Interior units on held-out frames: C ~0.231 and N ~0.159 A placed, 0.170 / 0.132 refined.

        These bounds are RATCHETS -- down only. They replace in-sample pins of C < 0.22 and
        N < 0.15, measured on the frames the tables were then built from. The tables now serve
        folded chains too, and a table that has to cover both places a disordered unit a little
        worse BEFORE refinement (the disordered-only table: C 0.211 in sample). What the pooled
        tables buy is in :class:`TestRealHelices`; what they cost here is recovered by the
        refinement, which on these frames ends closer to truth than the disordered-only tables
        did (mean N / C / O of the whole chain 0.1409 / 0.1771 / 0.5017 A against 0.1415 /
        0.1802 / 0.5130).
        """
        errors = self._errors()
        assert errors["c"] < 0.24, f"interior C error {errors['c']:.3f} A regressed (~0.231)"
        assert errors["n"] < 0.165, f"interior N error {errors['n']:.3f} A regressed (~0.159)"
        assert errors["refined_c"] < 0.175, f"refined C {errors['refined_c']:.4f} A (~0.1695)"
        assert errors["refined_n"] < 0.137, f"refined N {errors['refined_n']:.4f} A (~0.1321)"

    def test_first_peptide_unit_is_placed_accurately(self) -> None:
        """The first unit hits the accuracy its forward marginal delivers (BB-1 sign fix).

        The forward marginal is measured in the frame ``reference = CA[i+1]-CA[i+2]`` builds, and
        ``_backbone_atoms`` applies it with that same sign. Before the fix the placement used
        the opposite sign and the first unit landed ~1.06 A out; it is ~0.33 A. This guards
        against a regression that flips the sign back.
        """
        first_c = self._errors()["first_c"]
        assert first_c < 0.40, (
            f"first-unit C error {first_c:.3f} A -- forward-marginal sign regressed"
        )


class TestSegmentEndAccuracy:
    """The atoms no peptide unit covers, and the last unit, on the HELD-OUT disordered frames.

    Ratchets, down only. MEASURED before the free torsions came from data (psi of the first
    residue fixed at 0, phi of the last at 180) and before the last unit had a table: N of the
    first residue 2.0 A from the true one, C of the last 1.7 A, the residue's N-CA-C plane on
    the wrong side at half of the ends; C of the next-to-last residue, unrefined, 0.68 A.
    """

    def test_the_end_atoms_are_put_where_real_ones_are(self) -> None:
        errors = TestShippedTableAccuracy._errors()
        # Measured: 1.23 A, 1.02 A and 25% (were 1.98, 1.68 and 48%).
        assert errors["end_n"] < 1.45, f"first N {errors['end_n']:.2f} A from the true one"
        assert errors["end_c"] < 1.15, f"last C {errors['end_c']:.2f} A from the true one"
        assert errors["end_flipped"] < 0.30, f"{100 * errors['end_flipped']:.0f}% of ends flipped"

    def test_the_last_unit_is_placed_nearly_as_well_as_the_rest(self) -> None:
        errors = TestShippedTableAccuracy._errors()
        # Measured: 0.367 A (was 0.682; an interior unit is 0.231).
        assert errors["last_unit_c"] < 0.42, f"last unit's C {errors['last_unit_c']:.3f} A"


@functools.lru_cache(maxsize=2)
def _rebuilt_6kn7(refine: bool):
    """Return 6kn7 (cryo-EM, never trained on) and its backbone rebuilt from the alpha carbons."""
    from dodo.construct.ca_backbone import add_backbone_to_rebuilt
    from dodo.structure import Domain, DomainKind, Span

    truth = read_structure(STRUCTURES / "6kn7.pdb")
    trace = truth.select_atoms(truth.atom_name == "CA")
    for chain in trace.chains:
        chain.domains = [
            Domain(
                trace,
                Span(chain.span.start, chain.span.stop),
                DomainKind.IDR,
                rebuilt=True,
                placed=True,
            )
        ]
    built = add_backbone_to_rebuilt(trace, refine=refine).structure
    assert built.n_residues == truth.n_residues
    return truth, built


def _atoms(structure, name: str) -> np.ndarray:
    """Return one atom per residue, NaN where the residue has none of that name."""
    out = np.full((structure.n_residues, 3), np.nan)
    mask = structure.atom_name == name
    out[structure.residue_index[mask]] = structure.xyz[mask]
    return out


def _phi_psi(structure) -> tuple[np.ndarray, np.ndarray]:
    """Return phi and psi per residue in degrees, NaN at chain ends and across chains."""

    def dihedral(p0, p1, p2, p3) -> np.ndarray:
        b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
        axis = b1 / np.linalg.norm(b1, axis=1)[:, None]
        v = b0 - (b0 * axis).sum(1)[:, None] * axis
        w = b2 - (b2 * axis).sum(1)[:, None] * axis
        return np.degrees(np.arctan2((np.cross(axis, v) * w).sum(1), (v * w).sum(1)))

    n, ca, c = (_atoms(structure, name) for name in ("N", "CA", "C"))
    joined = structure.chain_index[1:] == structure.chain_index[:-1]
    phi = np.full(structure.n_residues, np.nan)
    psi = np.full(structure.n_residues, np.nan)
    with np.errstate(invalid="ignore"):
        phi[1:] = np.where(joined, dihedral(c[:-1], n[1:], ca[1:], c[1:]), np.nan)
        psi[:-1] = np.where(joined, dihedral(n[:-1], ca[:-1], c[:-1], n[1:]), np.nan)
    return phi, psi


class TestRealHelices:
    """A real protein reduced to its alpha carbons gets its helices back.

    The tables and the Ramachandran penalty were derived from disordered chains only, and
    ``add-backbone`` is used on whole CA-only proteins. MEASURED on 6kn7 (cryo-EM, never trained
    on) with those: the helix hydrogen bond N(i+4)...O(i) came out at 3.39 A where the real
    one is 2.93, and 74% of the real hydrogen bonds were still under 3.5 A; without refinement,
    3.90 A and 10%.
    """

    @staticmethod
    def _helix_bonds(refine: bool) -> tuple[np.ndarray, np.ndarray]:
        """Return true and built N(i+4)...O(i) over 6kn7's helices (six or more alpha residues)."""
        truth, built = _rebuilt_6kn7(refine)
        n, o = _atoms(truth, "N"), _atoms(truth, "O")
        phi, psi = _phi_psi(truth)
        atoms = _atoms
        with np.errstate(invalid="ignore"):
            alpha = (phi > -100) & (phi < -30) & (psi > -80) & (psi < -5)
        chain = truth.chain_index
        run = np.zeros(truth.n_residues, dtype=int)
        for i in range(truth.n_residues):
            joined = i > 0 and chain[i] == chain[i - 1]
            run[i] = run[i - 1] + 1 if alpha[i] and joined else int(alpha[i])
        helix = np.zeros(truth.n_residues, dtype=bool)
        for i in np.flatnonzero(run >= 6):
            helix[i - run[i] + 1 : i + 1] = True
        first = np.flatnonzero(helix[:-4] & helix[4:] & (chain[:-4] == chain[4:]))
        true = np.linalg.norm(n[first + 4] - o[first], axis=1)
        made = np.linalg.norm(atoms(built, "N")[first + 4] - atoms(built, "O")[first], axis=1)
        return true, made

    @pytest.mark.parametrize("refine", [True, False])
    def test_helix_hydrogen_bonds_are_rebuilt(self, refine: bool) -> None:
        true, made = self._helix_bonds(refine)
        bonded = true < 3.5
        assert int(bonded.sum()) > 2500
        kept = float(np.mean(made[bonded] < 3.5))
        assert kept > 0.93, f"only {100 * kept:.0f}% of real helix hydrogen bonds survive"
        assert abs(float(made.mean()) - float(true.mean())) < 0.15, (
            f"N(i+4)...O(i) built {made.mean():.2f} A against a true {true.mean():.2f}"
        )


class TestGlycineAndProline:
    """A glycine is rebuilt on its own Ramachandran map, and its neighbours stop paying for it.

    One map for every residue is the map of an L-amino acid: it turns a glycine with a positive
    phi into a mirror-image one, and a glycine forced the wrong way drags the residues beside
    it. MEASURED on 6kn7 reduced to its alpha carbons, one map -> glycine on its own: glycines
    whose true phi is positive (250) built positive, 53% -> 87%; glycines whose true phi is
    negative (226) built negative, 100% -> 93%; prolines (293, every one inside in the deposited
    structure) built with phi between -110 and -40 degrees, 93.2% -> 96.6%. With a map of
    their own as well, all 293 prolines come out inside (``_RAMA_PENALTY_PRO`` in
    ``backbone_refine``).
    """

    @staticmethod
    def _angles() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        truth, built = _rebuilt_6kn7(True)
        names = np.array([str(name).upper() for name in truth.residue_name])
        return names, _phi_psi(truth)[0], _phi_psi(built)[0]

    def test_a_glycine_with_a_positive_phi_keeps_it(self) -> None:
        names, true_phi, built_phi = self._angles()
        with np.errstate(invalid="ignore"):
            left = (names == "GLY") & (true_phi > 0)
            right = (names == "GLY") & (true_phi < 0)
        assert int(left.sum()) > 200 and int(right.sum()) > 200
        recall = float(np.mean(built_phi[left] > 0))
        kept = float(np.mean(built_phi[right] < 0))
        assert recall > 0.80, f"only {100 * recall:.0f}% of positive-phi glycines rebuilt positive"
        assert kept > 0.88, f"only {100 * kept:.0f}% of negative-phi glycines rebuilt negative"

    def test_a_prolines_phi_stays_in_its_ring(self) -> None:
        names, true_phi, built_phi = self._angles()
        proline = (names == "PRO") & np.isfinite(true_phi)
        assert int(proline.sum()) > 250
        with np.errstate(invalid="ignore"):
            true_in = float(np.mean((true_phi[proline] > -110) & (true_phi[proline] < -40)))
            built_in = float(np.mean((built_phi[proline] > -110) & (built_phi[proline] < -40)))
        assert true_in > 0.97
        assert built_in > 0.955, (
            f"only {100 * built_in:.1f}% of prolines have a ring-compatible phi"
        )

    def test_other_residues_do_not_pay_for_it(self) -> None:
        """A positive phi stays rare where the true one is negative, for every other residue."""
        names, true_phi, built_phi = self._angles()
        with np.errstate(invalid="ignore"):
            other = (names != "GLY") & (names != "PRO") & (true_phi < 0)
        wrong = float(np.mean(built_phi[other] > 0))
        assert wrong < 0.01
