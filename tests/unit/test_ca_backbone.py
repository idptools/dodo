"""Tests for placing N, C and O from alpha carbons alone.

Ground truth is a 60-residue slice of a real all-atom IDR simulation frame
(``idr_frame_backbone.pdb``). The test strips it to alpha carbons, rebuilds, and compares against
the atoms it threw away -- which is the only honest way to measure this, and is why the fixture
exists rather than reusing a folded domain from one of the AlphaFold files.

Several tests are named for a specific defect, because each one produced output that looked
entirely reasonable:

* the lookup table was transcribed rolled by one bin, which cost a factor of two in accuracy while
  every bond length stayed exact;
* only two of a peptide unit's three bonds were being enforced, so N-CA came out at
  1.252 +/- 0.115 A against a real 1.458 -- close enough to pass a casual look at the file;
* the terminal carbonyl oxygen was oriented against an invented nitrogen placed *collinear* with
  CA->C, which degenerates the plane that defines the carbonyl and put the final O 0.981 A from its
  own alpha carbon.

The accuracy bounds below are deliberately loose -- roughly 1.5x the measured error. They are
regression guards against a change that quietly makes placement worse, not a claim that these
numbers are the target.
"""

from __future__ import annotations

from pathlib import Path
from typing import ClassVar

import numpy as np
import pytest

from dodo.constants import (
    C_N_PEPTIDE_BOND_LENGTH,
    C_O_BOND_LENGTH,
    CA_C_BOND_LENGTH,
    N_CA_BOND_LENGTH,
)
from dodo.construct.ca_backbone import backbone_from_ca
from dodo.exceptions import GeometryError
from dodo.io import read_structure

FIXTURES = Path(__file__).resolve().parents[1] / "data" / "structures"
TRUTH = FIXTURES / "idr_frame_backbone.pdb"


def _truth() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Alpha carbons and the true N, C, O of the ground-truth frame."""
    structure = read_structure(TRUTH)
    names = np.asarray([str(n) for n in structure.atom_name])
    per_residue = {}
    for atom in ("N", "CA", "C", "O"):
        selected = structure.xyz[names == atom]
        assert selected.shape[0] == structure.n_residues, f"fixture is missing some {atom} atoms"
        per_residue[atom] = selected
    return per_residue["CA"], per_residue["N"], per_residue["C"], per_residue["O"]


def _bond_lengths(ca, n_xyz, c_xyz, o_xyz):
    """Return the four bonds the construction is supposed to make exact, as flat arrays."""
    return {
        "N-CA": np.linalg.norm(n_xyz - ca, axis=1),
        "CA-C": np.linalg.norm(c_xyz - ca, axis=1),
        "C-O": np.linalg.norm(o_xyz - c_xyz, axis=1),
        "C-N(next)": np.linalg.norm(n_xyz[1:] - c_xyz[:-1], axis=1),
    }


class TestGeometryIsExact:
    """Bond lengths are set by construction, so they are exact or the construction is broken."""

    @pytest.mark.parametrize(
        ("bond", "ideal"),
        [
            ("N-CA", N_CA_BOND_LENGTH),
            ("CA-C", CA_C_BOND_LENGTH),
            ("C-O", C_O_BOND_LENGTH),
            ("C-N(next)", C_N_PEPTIDE_BOND_LENGTH),
        ],
    )
    def test_every_bond_is_ideal(self, bond: str, ideal: float) -> None:
        """All four, not just the two that a partial implementation happened to enforce.

        N-CA is the one that was silently wrong: 1.252 +/- 0.115 A against 1.458. It is included
        here by name because the failure mode is a bond that is *plausible* rather than absurd.
        """
        ca, *_ = _truth()
        result = backbone_from_ca(ca)
        observed = _bond_lengths(ca, result.n_xyz, result.c_xyz, result.o_xyz)[bond]
        assert np.allclose(observed, ideal, atol=1e-6), (
            f"{bond} ranges {observed.min():.4f}-{observed.max():.4f} A, ideal {ideal}"
        )

    def test_nothing_is_nan_or_infinite(self) -> None:
        ca, *_ = _truth()
        result = backbone_from_ca(ca)
        for name, array in (("N", result.n_xyz), ("C", result.c_xyz), ("O", result.o_xyz)):
            assert np.isfinite(array).all(), f"{name} contains non-finite coordinates"

    def test_one_atom_of_each_kind_per_residue(self) -> None:
        ca, *_ = _truth()
        result = backbone_from_ca(ca)
        assert result.n_xyz.shape == ca.shape
        assert result.c_xyz.shape == ca.shape
        assert result.o_xyz.shape == ca.shape


class TestAccuracy:
    """How close the placed atoms are to the ones actually there."""

    # Measured on this fixture, at roughly 1.5x so ordinary drift does not fail the suite but a
    # real regression does. Note that this fixture is one of the 100 frames the lookup table was
    # built from, so these are in-sample -- but only barely: rebuilding the table from 80 frames
    # and scoring the other 20 gives 0.164 / 0.217 / 0.634 A against 0.163 / 0.215 / 0.626 for the
    # shipped table on the same residues, so it generalizes and the numbers are not flattering
    # themselves.
    LIMITS: ClassVar[dict[str, float]] = {"N": 0.25, "C": 0.30, "O": 0.75}

    @pytest.mark.parametrize("atom", ["N", "C", "O"])
    def test_placement_is_close_to_truth(self, atom: str) -> None:
        ca, true_n, true_c, true_o = _truth()
        result = backbone_from_ca(ca)
        placed = {"N": result.n_xyz, "C": result.c_xyz, "O": result.o_xyz}[atom]
        truth = {"N": true_n, "C": true_c, "O": true_o}[atom]
        error = float(np.mean(np.linalg.norm(placed - truth, axis=1)))
        assert error < self.LIMITS[atom], f"mean {atom} error {error:.3f} A"

    def test_nitrogen_is_placed_better_than_carbon(self) -> None:
        """The reason N is placed first and C is then closed onto it.

        Four alpha carbons determine N more tightly than C. The pipeline depends on that ordering,
        so if it ever inverts, the placement order is the thing to revisit.
        """
        ca, true_n, true_c, _ = _truth()
        result = backbone_from_ca(ca)
        n_error = float(np.mean(np.linalg.norm(result.n_xyz - true_n, axis=1)))
        c_error = float(np.mean(np.linalg.norm(result.c_xyz - true_c, axis=1)))
        assert n_error < c_error

    def test_beats_a_naive_midpoint(self) -> None:
        """A guard that the lookup table is contributing something.

        Putting N at the CA(i)/CA(i+1) midpoint needs no table at all. When the table was
        transcribed rolled by one 20-degree bin it still beat this, so passing here is necessary
        rather than sufficient -- which is what :meth:`test_the_table_is_not_rolled` is for.
        """
        ca, true_n, _, _ = _truth()
        result = backbone_from_ca(ca)
        table = float(np.mean(np.linalg.norm(result.n_xyz - true_n, axis=1)))
        midpoint = float(np.mean(np.linalg.norm((ca[:-1] + ca[1:]) / 2 - true_n[1:], axis=1)))
        assert table < midpoint

    def test_the_table_is_not_rolled(self) -> None:
        """Deliberately mis-bin the trace and confirm accuracy degrades.

        This is the test for the transcription bug. A rolled table is self-consistent and produces
        exact bonds, so nothing else here notices; what it costs is accuracy. Rotating the CA trace
        into the wrong bins must be *worse* than using the right ones -- if it is not, the bin
        index is not being used meaningfully.
        """
        ca, true_n, _, _ = _truth()
        correct = float(np.mean(np.linalg.norm(backbone_from_ca(ca).n_xyz - true_n, axis=1)))
        # Reversing the trace maps each pseudo-dihedral to its negative, so every unit lands in a
        # different bin while the chain stays geometrically valid.
        reversed_result = backbone_from_ca(ca[::-1].copy())
        mismatched = float(np.mean(np.linalg.norm(reversed_result.n_xyz[::-1] - true_n, axis=1)))
        assert correct < mismatched


class TestTermini:
    """The first N and the last C and O belong to no peptide unit."""

    def test_terminal_atoms_are_placed_not_left_at_the_origin(self) -> None:
        ca, *_ = _truth()
        result = backbone_from_ca(ca)
        for label, point in (
            ("N(0)", result.n_xyz[0]),
            ("C(-1)", result.c_xyz[-1]),
            ("O(-1)", result.o_xyz[-1]),
        ):
            assert np.isfinite(point).all(), f"{label} is not finite"
            assert np.linalg.norm(point) > 1e-6, f"{label} was left at the origin"

    def test_terminal_oxygen_is_not_on_top_of_its_alpha_carbon(self) -> None:
        """The collinear-plane bug, which put the final O 0.981 A from its own CA.

        Orienting the last carbonyl against an invented next nitrogen along CA->C makes that
        nitrogen collinear with the bond, so the cross product defining the carbonyl plane
        degenerates to zero and the normal falls back to an arbitrary axis. A real CA-O separation
        across a carbonyl is about 2.4 A.
        """
        ca, *_ = _truth()
        result = backbone_from_ca(ca)
        separation = float(np.linalg.norm(result.o_xyz[-1] - ca[-1]))
        assert separation > 2.0, f"terminal O sits {separation:.3f} A from its own CA"

    def test_terminal_oxygen_matches_the_others(self) -> None:
        """Whatever the termini do must be the same *kind* of geometry as the interior."""
        ca, *_ = _truth()
        result = backbone_from_ca(ca)
        interior = np.linalg.norm(result.o_xyz[:-1] - ca[:-1], axis=1)
        terminal = float(np.linalg.norm(result.o_xyz[-1] - ca[-1]))
        assert interior.min() - 0.3 < terminal < interior.max() + 0.3

    def test_two_residues_is_enough(self) -> None:
        """The shortest input that can work at all: no unit has four alpha carbons."""
        ca, *_ = _truth()
        result = backbone_from_ca(ca[:2])
        assert np.isfinite(result.n_xyz).all()
        assert np.isfinite(result.c_xyz).all()
        assert np.isfinite(result.o_xyz).all()
        observed = _bond_lengths(ca[:2], result.n_xyz, result.c_xyz, result.o_xyz)
        assert np.allclose(observed["C-N(next)"], C_N_PEPTIDE_BOND_LENGTH, atol=1e-6)

    def test_three_residues_use_the_two_three_ca_predictors(self) -> None:
        """Too short for a full four-CA window, long enough to need more than the terminal rules.

        (Was ``..._uses_a_marginal``, asserting ``"marginal" in source or "forward" in source``.
        The last unit's predictor is no longer a marginal but a table keyed on the angle at its
        first residue, called ``"trailing"``; the assertion now names both units.)
        """
        ca, *_ = _truth()
        result = backbone_from_ca(ca[:3])
        assert np.isfinite(result.n_xyz).all()
        assert result.source == ("forward", "trailing")


class TestRejectsBadInput:
    def test_single_residue_is_refused(self) -> None:
        ca, *_ = _truth()
        with pytest.raises(GeometryError):
            backbone_from_ca(ca[:1])

    def test_wrong_shape_is_refused(self) -> None:
        with pytest.raises(GeometryError):
            backbone_from_ca(np.zeros((5, 2)))

    def test_duplicated_alpha_carbons_are_refused(self) -> None:
        """Two alpha carbons at the same point is invalid input, and saying so is the right answer.

        Every direction in the construction is a normalised difference of alpha carbons, so a
        duplicated position is exactly where a silent NaN would enter and propagate into the output
        file. Refusing beats inventing a position: a zero-length CA-CA bond cannot occur in a real
        chain, so the caller has a broken trace and needs to know.
        """
        ca = np.zeros((4, 3))
        ca[1] = ca[2] = ca[3] = [3.81, 0.0, 0.0]
        with pytest.raises(GeometryError, match="zero-length"):
            backbone_from_ca(ca)

    def test_collinear_alpha_carbons_are_reported(self) -> None:
        """A straight trace has no pseudo-dihedral; that must be noted, not silently binned."""
        ca = np.array([[i * 3.81, 0.0, 0.0] for i in range(6)])
        result = backbone_from_ca(ca)
        assert np.isfinite(result.n_xyz).all()
        assert any("collinear" in note for note in result.notes)


def test_result_reports_where_each_unit_came_from() -> None:
    """``source`` is per-unit provenance, and the notes must agree with it."""
    ca, *_ = _truth()
    result = backbone_from_ca(ca)
    assert len(result.source) == ca.shape[0] - 1
    assert set(result.source) == {"table5", "table", "trailing", "forward"}
    assert result.source[0] == "forward" and result.source[-1] == "trailing"
    # On a 60-residue chain the interior should overwhelmingly come from the five-CA (2D) table;
    # exactly one interior unit -- the last, which has no fifth alpha carbon -- uses the 1D table.
    assert result.source.count("table5") > 0.9 * len(result.source)
    assert result.source.count("table") == 1
    assert str(result.source.count("table5")) in result.notes[0]


class TestAddBackboneToRebuilt:
    """The structure-level entry point, and what it is required to leave alone.

    The constraint that shapes this function: folded domains keep every atom they arrived with.
    DODO does not regenerate folded-domain geometry, so adding a backbone must be strictly additive
    over the regions DODO itself generated.
    """

    def test_only_rebuilt_regions_gain_atoms(self) -> None:
        """Folded domains come through untouched, to the last decimal place."""
        import dodo
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        structure = dodo.build_from_sequence(
            "GRNQNGGGYQNYNNQGYQGHGG", seed=0, backbone=False
        ).models[0]
        before = structure.n_atoms
        after = add_backbone_to_rebuilt(structure).structure
        # An all-IDR structure: every residue is DODO's, so every residue gains N, C and O.
        assert after.n_atoms == before + 3 * structure.n_residues
        assert {str(n) for n in after.atom_name} == {"N", "CA", "C", "O"}

    def test_alpha_carbons_are_unchanged(self) -> None:
        import dodo
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        structure = dodo.build_from_sequence(
            "GRNQNGGGYQNYNNQGYQGHGG", seed=0, backbone=False
        ).models[0]
        result = add_backbone_to_rebuilt(structure).structure
        assert np.allclose(result.ca_xyz, structure.ca_xyz)

    def test_domains_survive_the_rebuild(self) -> None:
        """``from_atom_records`` builds a fresh Structure, which drops domains unless carried over.

        Losing them is silent: the coordinates are right and every consumer that asks the structure
        what is folded and what DODO built gets an empty answer.
        """
        import dodo
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        structure = dodo.build_from_sequence(
            "GRNQNGGGYQNYNNQGYQGHGG", seed=0, backbone=False
        ).models[0]
        result = add_backbone_to_rebuilt(structure).structure
        assert len(result.domains) == len(structure.domains)
        assert [d.kind for d in result.domains] == [d.kind for d in structure.domains]
        assert [d.span for d in result.domains] == [d.span for d in structure.domains]

    def test_structure_metadata_survives_the_rebuild(self) -> None:
        import dodo
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        structure = dodo.build_from_sequence("GRNQNGG", seed=0, backbone=False).models[0]
        structure.experimental_method = "X-RAY DIFFRACTION"
        structure.notes = ["source note"]
        result = add_backbone_to_rebuilt(structure, refine=False).structure
        assert result.experimental_method == structure.experimental_method
        assert result.notes == structure.notes
        assert result.notes is not structure.notes

    def test_global_polish_does_not_join_two_chains(self, monkeypatch: pytest.MonkeyPatch) -> None:
        import dodo.construct.backbone_refine as refine_module
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt
        from dodo.regions import assign_regions_from_spec
        from dodo.structure import Structure

        n = 4
        xyz = np.vstack(
            [
                np.column_stack([np.arange(n) * 3.81, np.zeros(n), np.zeros(n)]),
                np.column_stack([100.0 + np.arange(n) * 3.81, np.zeros(n), np.zeros(n)]),
            ]
        )
        structure = Structure.from_atom_records(
            xyz=xyz,
            atom_name=["CA"] * (2 * n),
            element=["C"] * (2 * n),
            residue_name=["ALA"] * (2 * n),
            residue_number=[1, 2, 3, 4, 1, 2, 3, 4],
            chain_id=["A"] * n + ["B"] * n,
            source="two-chain polish probe",
        )
        assign_regions_from_spec(
            structure,
            {"A": [("idr", 1, 4)], "B": [("idr", 1, 4)]},
        )
        for domain in structure.domains:
            domain.rebuilt = True

        original = refine_module._azimuth_frame
        seen: list[tuple[np.ndarray, np.ndarray]] = []

        def spy(first: np.ndarray, second: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
            seen.append((first.copy(), second.copy()))
            return original(first, second)

        monkeypatch.setattr(refine_module, "_azimuth_frame", spy)
        add_backbone_to_rebuilt(structure, refine=True)
        chain_break = (structure.ca_xyz[3], structure.ca_xyz[4])
        assert not any(
            np.array_equal(first, chain_break[0]) and np.array_equal(second, chain_break[1])
            for first, second in seen
        )

    def test_atoms_are_in_n_ca_c_o_order(self) -> None:
        """Viewers and the CONECT writer both assume the conventional within-residue order."""
        import dodo
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        structure = dodo.build_from_sequence("GRNQNGG", seed=0, backbone=False).models[0]
        result = add_backbone_to_rebuilt(structure).structure
        names = [str(n) for n in result.atom_name]
        assert names[:8] == ["N", "CA", "C", "O", "N", "CA", "C", "O"]

    def test_output_has_no_impossible_contacts(self) -> None:
        """The terminal-oxygen bug surfaced here: one CA and its own O 0.981 A apart."""
        import dodo
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt
        from dodo.validate import find_impossible_pairs, validate_bonds

        structure = dodo.build_from_sequence(
            "GRNQNGGGYQNYNNQGYQGHGG", seed=0, backbone=False
        ).models[0]
        result = add_backbone_to_rebuilt(structure).structure
        assert not find_impossible_pairs(result)
        assert not validate_bonds(result).violations

    def test_seam_checks_backbone_already_placed_in_the_same_loop(self) -> None:
        """A seam carbonyl may not overlap an earlier generated backbone atom.

        This is the minimal Q9UBS8 loop that exposed the defect: the exact C-side seam was clean
        against the input atoms, but its induced O landed 0.545 A from an N already generated in
        the loop.  Those N/C/O atoms are not present in the input structure's seam tree.
        """
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt
        from dodo.structure import Domain, DomainKind, Span, Structure
        from dodo.validate import find_impossible_pairs

        xyz = np.array(
            [
                [-4.769, -11.851, 15.703],
                [-5.068, -13.276, 15.620],
                [-3.787, -14.086, 15.723],
                [-5.890, -13.601, 14.363],
                [-2.874, -13.953, 14.905],
                [-6.168, -15.103, 14.303],
                [-7.216, -12.825, 14.425],
                [-1.942736904, -15.239915406, 16.564387028],
                [0.586265394, -16.884919347, 14.237541650],
                [3.814509140, -15.208453847, 15.370681422],
                [4.514635126, -11.667404036, 14.151300497],
                [5.525337965, -9.198175378, 16.871133139],
                [4.029169939, -5.771105337, 16.141220697],
                [1.929259866, -4.910152030, 13.080953211],
                [3.289031114, -6.629011071, 9.964441419],
                [1.939626918, -10.037578847, 8.926716005],
                [4.057936183, -13.137704662, 9.573311539],
                [2.654358901, -15.299197582, 12.379379815],
                [1.558, -13.366, 13.737],
                [0.210, -12.916, 14.071],
                [-0.078, -11.623, 13.310],
                [0.785, -10.747, 13.224],
                [-1.260, -11.526, 12.711],
                [-1.676, -10.333, 11.982],
                [-2.342, -9.364, 12.961],
                [-2.590, -10.719, 10.811],
                [-3.333, -9.724, 13.598],
                [-1.926, -11.590, 9.758],
                [-1.167, -10.998, 8.730],
                [-2.054, -12.991, 9.807],
                [-0.537, -11.801, 7.762],
                [-1.423, -13.795, 8.841],
                [-0.663, -13.200, 7.818],
            ]
        )
        atom_name = [
            "N",
            "CA",
            "C",
            "CB",
            "O",
            "CG1",
            "CG2",
            *(["CA"] * 11),
            "N",
            "CA",
            "C",
            "O",
            "N",
            "CA",
            "C",
            "CB",
            "O",
            "CG",
            "CD1",
            "CD2",
            "CE1",
            "CE2",
            "CZ",
        ]
        residue_name = (
            ["VAL"] * 7
            + ["SER", "GLY", "ASN", "SER", "ASN", "GLU", "CYS", "LEU", "GLN", "ASN", "SER"]
            + ["GLY"] * 4
            + ["PHE"] * 11
        )
        residue_number = [50] * 7 + list(range(51, 62)) + [62] * 4 + [63] * 11
        element = [name[0] for name in atom_name]
        structure = Structure.from_atom_records(
            xyz=xyz,
            atom_name=atom_name,
            element=element,
            residue_name=residue_name,
            residue_number=residue_number,
            chain_id=["A"] * len(atom_name),
            source="Q9UBS8 seam regression",
        )
        loop = Span(1, 12, n_anchor=0, c_anchor=12)
        domain = Domain(
            structure,
            Span(0, structure.n_residues),
            DomainKind.FOLDED,
            loops=(loop,),
            rebuilt_loops={0},
        )
        structure.chains[0].domains = [domain]

        result = add_backbone_to_rebuilt(structure).structure
        assert not find_impossible_pairs(result)


# ---------------------------------------------------------------------------
# The pass at scale: what each region is handed, and what is computed once
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def dnmt3a_before_backbone():
    """dnmt3a as the pipeline hands it to the backbone pass: rebuilt regions alpha-carbon only.

    Three generated regions -- a 282-residue tail, an 11-residue loop inside a folded domain and
    a 41-residue linker -- and five seams against folded residues.
    """
    import dodo

    return dodo.rebuild(FIXTURES / "dnmt3a.pdb", seed=1, backbone=False, progress=False).models[0]


def _generated(structure) -> list[tuple[int, int]]:
    return [(s.start, s.stop) for d in structure.domains for s in d.generated_spans()]


class TestThePassAtScale:
    """Per-region work must not grow with the size of the structure around the region.

    MEASURED on tiled copies of p300 before these were fixed: the pass cost 2.10x its linear share
    at 563,200 atoms, because every region was handed the whole structure as obstacles, re-derived
    every alpha carbon, and (with a seam) re-indexed every atom placed so far. Each of the three
    is pinned here by what the pass asks for, not by a stopwatch.
    """

    def test_a_region_is_handed_the_obstacles_near_it_not_the_structure(
        self, dnmt3a_before_backbone, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import dodo.construct.backbone_refine as refine_module
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        handed: list[tuple[np.ndarray, np.ndarray]] = []
        real = refine_module.refine_backbone

        def spy(ca, n_xyz, c_xyz, **kwargs):
            handed.append((np.array(ca), np.array(kwargs["obstacles"])))
            return real(ca, n_xyz, c_xyz, **kwargs)

        monkeypatch.setattr(refine_module, "refine_backbone", spy)
        structure = dnmt3a_before_backbone
        add_backbone_to_rebuilt(structure)
        assert len(handed) == 3
        # The refinement's shell: its default clash distance plus 3 A (pinned to the constants it
        # is built from in test_backbone_kernel.py).
        reach = 2.9 + 3.0
        for ca, obstacles in handed:
            # Far fewer than the structure holds: the 11-residue loop used to be given all 4,970.
            assert obstacles.shape[0] < structure.n_atoms / 2
            # ...and nothing far away. An earlier region's atoms come a residue at a time, chosen
            # by its alpha carbon (within the shell plus the 2.45 A an atom can sit from it), so
            # the furthest atom handed over is two such reaches beyond the shell.
            midpoints = 0.5 * (ca[:-1] + ca[1:])
            nearest = np.min(
                np.linalg.norm(obstacles[:, None, :] - midpoints[None, :, :], axis=2), axis=1
            )
            assert float(nearest.max()) <= reach + 2 * 2.46
        loop = min(handed, key=lambda pair: pair[0].shape[0])
        # The 11-residue loop, and the folded residue at either end of it: a region is refined
        # together with the neighbours it is bonded to, which stand there as fixed residues.
        assert loop[0].shape[0] == 11 + 2
        assert loop[1].shape[0] < 400

    def test_nearby_obstacles_give_the_whole_structures_answer(
        self, dnmt3a_before_backbone, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Handing each region everything, as the pass used to, changes no coordinate at all."""
        import dodo.construct.backbone_refine as refine_module
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        structure = dnmt3a_before_backbone
        local = add_backbone_to_rebuilt(structure)

        generated = np.concatenate([np.arange(a, b) for a, b in _generated(structure)])
        inherited = structure.xyz[~np.isin(structure.residue_index, generated)]
        blocks = [inherited, structure.ca_xyz]
        real = refine_module.refine_backbone
        sizes: list[int] = []

        def everything(ca, n_xyz, c_xyz, **kwargs):
            # A fixed neighbour is in the arrays the refinement is given (their first and last
            # rows), so its N, C and O are deliberately NOT among the obstacles as well.
            lead = 1 if kwargs.get("fixed_first") else 0
            trail = 1 if kwargs.get("fixed_last") else 0
            joined = [0] * lead + [len(ca) - 1] * trail
            own = np.array(
                [atoms[row] for row in joined for atoms in (n_xyz, c_xyz, kwargs["o_xyz"])]
            ).reshape(-1, 3)
            pool = np.vstack(blocks)
            kwargs["obstacles"] = pool[~(pool[:, None, :] == own[None, :, :]).all(-1).any(1)]
            sizes.append(kwargs["obstacles"].shape[0])
            result = real(ca, n_xyz, c_xyz, **kwargs)
            # What later regions are shown of this one: its own atoms as it leaves them. The
            # seam atoms among them were fixed before the refinement and came through it.
            region = slice(lead, len(ca) - trail)
            blocks.append(
                np.vstack([result.n_xyz[region], result.c_xyz[region], result.o_xyz[region]])
            )
            return result

        monkeypatch.setattr(refine_module, "refine_backbone", everything)
        whole = add_backbone_to_rebuilt(structure)
        assert sizes and min(sizes) > structure.n_atoms
        assert np.array_equal(local.structure.atom_name, whole.structure.atom_name)
        assert np.array_equal(local.structure.xyz, whole.structure.xyz)
        assert local.strained_seams == whole.strained_seams

    def test_the_alpha_carbons_are_derived_once(
        self, dnmt3a_before_backbone, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """``Structure.ca_xyz`` scans every atom name; reading it per region made it quadratic."""
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt
        from dodo.structure import Structure

        structure = dnmt3a_before_backbone
        reads = [0]
        real = Structure.ca_xyz

        def counting(self):
            if self is structure:
                reads[0] += 1
            return real.fget(self)

        monkeypatch.setattr(Structure, "ca_xyz", property(counting))
        add_backbone_to_rebuilt(structure)
        # Once for the regions and seams, once for the polish. It was 1 + 3 regions + 5 seams + 1.
        assert reads[0] <= 2, f"the input's alpha carbons were re-derived {reads[0]} times"

    def test_the_polish_reads_an_azimuth_only_for_a_unit_it_works_on(
        self, dnmt3a_before_backbone, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """No sweep over every peptide unit of the structure before the first clash is looked at."""
        import sys

        import dodo.construct.backbone_refine as refine_module
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        callers: list[str] = []
        real = refine_module._azimuth_frame

        def spy(ca_a, ca_b):
            callers.append(sys._getframe(1).f_code.co_name)
            return real(ca_a, ca_b)

        monkeypatch.setattr(refine_module, "_azimuth_frame", spy)
        add_backbone_to_rebuilt(dnmt3a_before_backbone)
        assert "_polish_coupled_clashes" not in callers, (
            f"the polish computed {callers.count('_polish_coupled_clashes')} azimuth frame(s) up "
            f"front, one per peptide unit"
        )


# ---------------------------------------------------------------------------
# What the pass reports about refinement
# ---------------------------------------------------------------------------


class TestRefinementIsReported:
    """What refinement did on each region comes back with the structure instead of being dropped.

    ``add_backbone_to_rebuilt`` kept the refined coordinates and threw the rest away, so a region
    refined on the path that is tens of times slower, or one that ran out of sweeps, was
    indistinguishable from any other.
    """

    def test_every_refined_region_is_reported(self, dnmt3a_before_backbone) -> None:
        pytest.importorskip("numba")
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        result = add_backbone_to_rebuilt(dnmt3a_before_backbone)
        assert [(r.start, r.stop) for r in result.refinements] == _generated(dnmt3a_before_backbone)
        for region in result.refinements:
            assert region.backend == "numba"
            assert region.fallback_reason is None
            assert region.sweeps > 0 and region.converged
            assert region.energy_after <= region.energy_before
            assert region.notes and "N-CA-C" in region.notes[0]
        assert result.fallbacks == ()
        assert result.unconverged == ()
        assert result.unbuilt == ()

    def test_a_region_refined_on_the_slow_path_is_named_with_the_reason(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import dodo
        import dodo.construct.backbone_refine as refine_module
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        structure = dodo.build_from_sequence(
            "GRNQNGGGYQNYNNQGYQGHGG", seed=0, backbone=False
        ).models[0]
        monkeypatch.setattr(refine_module._load_kernel, "_cached", None, raising=False)
        monkeypatch.setattr(
            refine_module._load_kernel, "_error", "ImportError: no numba here", raising=False
        )
        result = add_backbone_to_rebuilt(structure)
        assert len(result.refinements) == 1
        assert result.fallbacks == result.refinements
        region = result.fallbacks[0]
        assert region.backend == "numpy"
        assert region.fallback_reason is not None
        assert region.fallback_reason.startswith(refine_module.KERNEL_IMPORT_FALLBACK)
        assert "no numba here" in region.fallback_reason

    def test_a_refinement_that_runs_out_of_sweeps_is_named(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import dodo
        import dodo.construct.backbone_refine as refine_module
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        structure = dodo.build_from_sequence(
            "GRNQNGGGYQNYNNQGYQGHGG", seed=0, backbone=False
        ).models[0]
        real = refine_module.refine_backbone
        monkeypatch.setattr(
            refine_module,
            "refine_backbone",
            lambda *args, **kwargs: real(*args, **{**kwargs, "max_sweeps": 1}),
        )
        result = add_backbone_to_rebuilt(structure)
        assert len(result.unconverged) == 1
        assert result.unconverged[0].sweeps == 1
        assert any("without converging" in note for note in result.unconverged[0].notes)

    def test_nothing_is_reported_when_nothing_was_refined(self) -> None:
        import dodo
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        structure = dodo.build_from_sequence("GRNQNGG", seed=0, backbone=False).models[0]
        assert add_backbone_to_rebuilt(structure, refine=False).refinements == ()

    def test_what_the_result_already_returned_is_where_it_was(self) -> None:
        """The pipeline reads ``structure`` and ``strained_seams``; both keep their place."""
        import dataclasses

        import dodo
        from dodo.construct.ca_backbone import BackboneResult, SeamStrain

        structure = dodo.build_from_sequence("GRNQNGG", seed=0, backbone=False).models[0]
        assert [f.name for f in dataclasses.fields(BackboneResult)][:2] == [
            "structure",
            "strained_seams",
        ]
        bare = BackboneResult(structure=structure)
        assert bare.strained_seams == () and bare.refinements == () and bare.unbuilt == ()
        seam = SeamStrain(residue=3, side="C", bond_length=1.9)
        assert BackboneResult(structure, (seam,)).strained_seams == (seam,)


# ---------------------------------------------------------------------------
# Free termini after the clash polish
# ---------------------------------------------------------------------------


def _bond_angle(a: np.ndarray, apex: np.ndarray, b: np.ndarray) -> float:
    first, second = a - apex, b - apex
    cosine = float(np.dot(first, second) / (np.linalg.norm(first) * np.linalg.norm(second)))
    return float(np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0))))


def _named(structure, residue: int, name: str) -> np.ndarray:
    atoms = structure.atom_slice_for_residues(residue, residue + 1)
    return structure.xyz[atoms][structure.atom_name[atoms] == name][0]


class TestFreeTerminiFollowThePolish:
    """A free terminus's own atoms are placed off the unit beside them as the polish LEFT it.

    N of a region's first residue and C and O of its last belong to no peptide unit; with no
    neighbour to seam onto they are placed by ideal geometry off the unit next to them. The
    polish turns units. MEASURED before this, on 20 frames of a diffusion-model trajectory: it
    turned a terminal unit in four of them and left N-CA-C there at 107.2, 103.5, 83.7 and 140.8
    degrees, where every untouched terminus is exactly 111.0.

    (These two tests used to compare against ``_terminal_nitrogen(ca, c, ca_next)`` and its
    mirrors, which put the atom in a plane of alpha carbons. The free torsion is now a
    data-derived choice measured against the neighbouring residue's atoms, so the expected
    position is computed that way; what is asserted -- the end follows its unit, exactly --
    is the same.)
    """

    @staticmethod
    def _built_with_a_polish_that_turns(monkeypatch: pytest.MonkeyPatch, which: str | None):
        """Build a 22-residue chain whose polish is replaced by one turning ONE unit 40 deg."""
        import dodo
        import dodo.construct.ca_backbone as module
        from dodo.construct.backbone_refine import _azimuth_frame, _place_oxygen, _place_unit

        structure = dodo.build_from_sequence(
            "GRNQNGGGYQNYNNQGYQGHGG", seed=0, backbone=False
        ).models[0]

        def turning(placed, given, generated, **kwargs):
            if which is None:
                return 0
            ((start, stop),) = generated
            unit = start if which == "first" else stop - 2
            ca = given.ca_xyz
            axis, first, second = _azimuth_frame(ca[unit], ca[unit + 1])
            offset = placed[unit]["C"] - ca[unit]
            radial = offset - float(np.dot(offset, axis)) * axis
            azimuth = float(np.degrees(np.arctan2(np.dot(radial, second), np.dot(radial, first))))
            c, n = _place_unit(ca[unit], ca[unit + 1], azimuth + 40.0)
            placed[unit]["C"] = c
            placed[unit + 1]["N"] = n
            placed[unit]["O"] = _place_oxygen(ca[unit], c, n)
            return 1

        monkeypatch.setattr(module, "_polish_coupled_clashes", turning)
        return structure, module.add_backbone_to_rebuilt(structure).structure

    def test_the_first_nitrogen_follows_its_unit(self, monkeypatch: pytest.MonkeyPatch) -> None:
        from dodo.constants import N_CA_C_ANGLE
        from dodo.construct.ca_backbone import _end_row, _terminal_nitrogen

        structure, turned = self._built_with_a_polish_that_turns(monkeypatch, "first")
        _, untouched = self._built_with_a_polish_that_turns(monkeypatch, None)
        ca = structure.ca_xyz
        assert not np.array_equal(_named(turned, 0, "C"), _named(untouched, 0, "C"))
        nitrogen, carbon = _named(turned, 0, "N"), _named(turned, 0, "C")
        assert _bond_angle(nitrogen, ca[0], carbon) == pytest.approx(N_CA_C_ANGLE, abs=1e-9)
        assert float(np.linalg.norm(nitrogen - ca[0])) == pytest.approx(N_CA_BOND_LENGTH, abs=1e-9)
        expected = _terminal_nitrogen(
            ca[0], carbon, _named(turned, 1, "N"), _end_row(ca[0], ca[1], ca[2])
        )
        assert np.array_equal(nitrogen, expected)
        # The other end was not beside anything that moved: returned bit for bit.
        last = structure.n_residues - 1
        for name in ("N", "C", "O"):
            assert np.array_equal(_named(turned, last, name), _named(untouched, last, name))

    def test_the_last_carbonyl_follows_its_unit(self, monkeypatch: pytest.MonkeyPatch) -> None:
        from dodo.constants import CA_C_O_ANGLE, N_CA_C_ANGLE
        from dodo.construct.ca_backbone import _end_row, _terminal_carbon, _terminal_oxygen

        structure, turned = self._built_with_a_polish_that_turns(monkeypatch, "last")
        _, untouched = self._built_with_a_polish_that_turns(monkeypatch, None)
        ca = structure.ca_xyz
        last = structure.n_residues - 1
        assert not np.array_equal(_named(turned, last, "N"), _named(untouched, last, "N"))
        nitrogen, carbon, oxygen = (_named(turned, last, name) for name in ("N", "C", "O"))
        assert _bond_angle(nitrogen, ca[last], carbon) == pytest.approx(N_CA_C_ANGLE, abs=1e-9)
        assert float(np.linalg.norm(carbon - ca[last])) == pytest.approx(CA_C_BOND_LENGTH, abs=1e-9)
        assert float(np.linalg.norm(oxygen - carbon)) == pytest.approx(C_O_BOND_LENGTH, abs=1e-9)
        assert _bond_angle(ca[last], carbon, oxygen) == pytest.approx(CA_C_O_ANGLE, abs=1e-9)
        row = _end_row(ca[last], ca[last - 1], ca[last - 2])
        previous = _named(turned, last - 1, "C")
        assert np.array_equal(carbon, _terminal_carbon(ca[last], nitrogen, previous, row))
        assert np.array_equal(oxygen, _terminal_oxygen(ca[last], carbon, nitrogen, row))
        assert np.array_equal(_named(turned, 0, "N"), _named(untouched, 0, "N"))

    def test_a_seamed_end_is_not_a_free_terminus(self, dnmt3a_before_backbone) -> None:
        """An end bonded to a folded neighbour keeps the atom the seam closure put there.

        The 11-residue loop of dnmt3a is seamed at both ends, so the pass that puts free ends
        last must leave it alone: its first N and last C are still the seam's, 1.329 A from the
        neighbours. (This used to fake a polish that reported every unit of the loop as moved;
        free ends are now placed whether or not anything moved, so there is nothing to fake.)
        """
        import dodo.construct.ca_backbone as module

        structure = dnmt3a_before_backbone
        start, stop = next(span for span in _generated(structure) if span[1] - span[0] == 11)
        result = module.add_backbone_to_rebuilt(structure).structure
        before_n = float(
            np.linalg.norm(_named(result, start, "N") - _named(result, start - 1, "C"))
        )
        after_c = float(np.linalg.norm(_named(result, stop - 1, "C") - _named(result, stop, "N")))
        assert before_n == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-6)
        assert after_c == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-6)


# ---------------------------------------------------------------------------
# The output is assembled by position: chain ids are labels, not keys
# ---------------------------------------------------------------------------


def _two_chains(first_id: str, second_id: str):
    """Two six-residue alpha-carbon chains, each one rebuilt region, with the given chain ids.

    Assembled through the ``Structure`` constructor, the way a reader that splits chains on
    ``TER`` leaves them: two chains are two chains whatever they are called.
    """
    from dodo.structure import Chain, Domain, DomainKind, Span, Structure

    index = np.arange(6)
    angle = np.radians(100.0) * index
    helix = np.stack([2.3 * np.cos(angle), 2.3 * np.sin(angle), 1.5 * index], axis=1)
    xyz = np.vstack([helix, helix + np.array([40.0, 0.0, 0.0])])
    structure = Structure(
        xyz=xyz,
        atom_name=np.array(["CA"] * 12, dtype="U4"),
        element=np.array(["C"] * 12, dtype="U2"),
        residue_index=np.arange(12, dtype=np.int64),
        residue_name=np.array(["GLY"] * 12, dtype="U3"),
        residue_number=np.tile(np.arange(1, 7, dtype=np.int64), 2),
        insertion_code=np.array([""] * 12, dtype="U1"),
        b_factor=np.zeros(12),
        occupancy=np.ones(12),
        chain_index=np.repeat(np.arange(2, dtype=np.int64), 6),
        residue_atom_offsets=np.arange(13, dtype=np.int64),
        source="two chains",
    )
    for start, chain_id in ((0, first_id), (6, second_id)):
        chain = Chain(structure=structure, span=Span(start, start + 6), chain_id=chain_id)
        chain.domains = [
            Domain(
                structure=structure,
                span=Span(start, start + 6),
                kind=DomainKind.IDR,
                rebuilt=True,
                placed=True,
            )
        ]
        structure.chains.append(chain)
    structure.validate()
    return structure


class TestChainIdsAreLabels:
    """Two chains that share a chain id -- or have none -- come out as the two chains they are.

    The output used to be flattened to per-atom records and regrouped on (chain id, residue
    number, insertion code), which rebuilt the chains FROM their ids: two adjacent chains called
    "A" came back as one, and carrying the domains across then raised a bare ``ValueError`` from
    a strict ``zip``. A TER-separated PDB with repeated or blank chain ids, which is what MD
    packages write, crashed ``dodo rebuild`` in its default mode.
    """

    @pytest.mark.parametrize("ids", [("A", "A"), ("", ""), ("A", "B")])
    def test_each_chain_keeps_its_residues(self, ids: tuple[str, str]) -> None:
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        structure = _two_chains(*ids)
        result = add_backbone_to_rebuilt(structure).structure
        assert [(c.chain_id, c.span.start, c.span.stop) for c in result.chains] == [
            (ids[0], 0, 6),
            (ids[1], 6, 12),
        ]
        assert np.array_equal(result.chain_index, structure.chain_index)
        assert np.array_equal(result.residue_number, structure.residue_number)
        assert [str(n) for n in result.atom_name] == ["N", "CA", "C", "O"] * 12
        assert np.array_equal(result.ca_xyz, structure.ca_xyz)
        assert [(d.span.start, d.span.stop, d.rebuilt) for d in result.domains] == [
            (0, 6, True),
            (6, 12, True),
        ]
        assert all(d.structure is result for d in result.domains)
        assert all(c.structure is result for c in result.chains)

    def test_no_peptide_is_built_between_the_two(self) -> None:
        """Sharing an id does not make one chain's last residue the next one's neighbour."""
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        result = add_backbone_to_rebuilt(_two_chains("A", "A")).structure
        apart = float(np.linalg.norm(_named(result, 5, "C") - _named(result, 6, "N")))
        assert apart > 10.0

    def test_the_arrays_are_the_ones_regrouping_gave(self, dnmt3a_before_backbone) -> None:
        """On an ordinary structure, assembling by position changes nothing but how it is done.

        Regroup the result's own atoms the old way and compare every array: the same residues,
        offsets, chains and labels, with the same dtypes.
        """
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt
        from dodo.structure import Structure

        structure = dnmt3a_before_backbone
        result = add_backbone_to_rebuilt(structure).structure
        per_atom = result.residue_index
        regrouped = Structure.from_atom_records(
            xyz=result.xyz,
            atom_name=[str(n) for n in result.atom_name],
            element=[str(e) for e in result.element],
            residue_name=[str(n) for n in result.residue_name[per_atom]],
            residue_number=[int(n) for n in result.residue_number[per_atom]],
            chain_id=[result.chains[int(i)].chain_id for i in result.chain_index[per_atom]],
            insertion_code=[str(c) for c in result.insertion_code[per_atom]],
            b_factor=[float(b) for b in result.b_factor[per_atom]],
            occupancy=[float(o) for o in result.occupancy[per_atom]],
        )
        for name in (
            "xyz",
            "atom_name",
            "element",
            "residue_index",
            "residue_name",
            "residue_number",
            "insertion_code",
            "b_factor",
            "occupancy",
            "chain_index",
            "residue_atom_offsets",
        ):
            ours, theirs = getattr(result, name), getattr(regrouped, name)
            assert ours.dtype == theirs.dtype, name
            assert np.array_equal(ours, theirs), name
        assert np.array_equal(result.inserted, structure.inserted)
        assert result.source == f"{structure.source} + placed backbone"
        # Folded residues pass through byte for byte, in the order they arrived.
        folded = next(d for d in structure.domains if not d.generated_spans())
        before = structure.atom_slice_for_residues(folded.span.start, folded.span.stop)
        after = result.atom_slice_for_residues(folded.span.start, folded.span.stop)
        assert np.array_equal(structure.xyz[before], result.xyz[after])
        assert np.array_equal(structure.atom_name[before], result.atom_name[after])


# ---------------------------------------------------------------------------
# A generated region of one residue
# ---------------------------------------------------------------------------


def _truth_with_generated(spans: list[tuple[int, int]]):
    """Return the 60-residue all-atom backbone fixture with ``spans`` stripped to alpha carbons.

    Each span becomes a rebuilt region anchored on its neighbours; everything between is folded
    and keeps its N, CA, C and O -- the shape the pipeline hands over, with the truth on file.
    """
    from dodo.structure import Domain, DomainKind, Span

    truth = read_structure(TRUTH)
    keep = np.ones(truth.n_atoms, dtype=bool)
    for start, stop in spans:
        atoms = truth.atom_slice_for_residues(start, stop)
        keep[atoms] = truth.atom_name[atoms] == "CA"
    structure = truth.select_atoms(keep)
    chain = structure.chains[0]
    chain.domains = []
    cursor = 0
    for start, stop in sorted(spans):
        if start > cursor:
            chain.domains.append(
                Domain(structure, Span(cursor, start), DomainKind.FOLDED, placed=True)
            )
        anchored = Span(
            start,
            stop,
            n_anchor=start - 1 if start > 0 else None,
            c_anchor=stop if stop < structure.n_residues else None,
        )
        chain.domains.append(Domain(structure, anchored, DomainKind.IDR, rebuilt=True, placed=True))
        cursor = stop
    if cursor < structure.n_residues:
        chain.domains.append(
            Domain(structure, Span(cursor, structure.n_residues), DomainKind.FOLDED, placed=True)
        )
    return truth, structure


class TestASingleGeneratedResidue:
    """One generated residue gets its backbone from its neighbours, or is reported as unbuilt.

    A region of one residue has no peptide unit of its own, and the pass used to skip it without
    a word: a filled single-residue gap came out with its alpha carbon alone in a model that was
    asked for a backbone, and nothing said so.
    """

    @pytest.mark.parametrize("residue", [10, 20, 30])
    def test_an_interior_residue_is_bonded_to_both_neighbours(self, residue: int) -> None:
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        truth, structure = _truth_with_generated([(residue, residue + 1)])
        assert [str(n) for n in structure.atom_name[structure.residue_index == residue]] == ["CA"]
        result = add_backbone_to_rebuilt(structure)
        built = result.structure
        names = [str(n) for n in built.atom_name[built.residue_index == residue]]
        assert names == ["N", "CA", "C", "O"]
        n, ca, c, o = (_named(built, residue, name) for name in names)
        assert float(np.linalg.norm(n - ca)) == pytest.approx(N_CA_BOND_LENGTH, abs=1e-6)
        assert float(np.linalg.norm(c - ca)) == pytest.approx(CA_C_BOND_LENGTH, abs=1e-6)
        assert float(np.linalg.norm(o - c)) == pytest.approx(C_O_BOND_LENGTH, abs=1e-6)
        # Bonded to the REAL neighbours, which were there all along and have not moved.
        before = float(np.linalg.norm(_named(built, residue - 1, "C") - n))
        after = float(np.linalg.norm(c - _named(built, residue + 1, "N")))
        assert before == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-6)
        assert after == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-6)
        assert np.array_equal(_named(built, residue - 1, "C"), _named(truth, residue - 1, "C"))
        assert np.array_equal(_named(built, residue + 1, "N"), _named(truth, residue + 1, "N"))
        # ...and near where the residue's own atoms really are.
        for name, placed in (("N", n), ("C", c), ("O", o)):
            assert float(np.linalg.norm(placed - _named(truth, residue, name))) < 0.8, name
        assert result.strained_seams == ()
        assert result.unbuilt == ()

    @pytest.mark.parametrize("residue", [0, 59])
    def test_a_terminal_residue_is_built_off_its_one_neighbour(self, residue: int) -> None:
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        _, structure = _truth_with_generated([(residue, residue + 1)])
        result = add_backbone_to_rebuilt(structure)
        built = result.structure
        names = [str(n) for n in built.atom_name[built.residue_index == residue]]
        assert names == ["N", "CA", "C", "O"]
        if residue == 0:
            bond = np.linalg.norm(_named(built, 0, "C") - _named(built, 1, "N"))
        else:
            bond = np.linalg.norm(_named(built, residue - 1, "C") - _named(built, residue, "N"))
        assert float(bond) == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-6)
        assert result.unbuilt == ()

    def test_single_residues_and_longer_regions_together(self) -> None:
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        _, structure = _truth_with_generated([(10, 11), (30, 31), (45, 48)])
        result = add_backbone_to_rebuilt(structure)
        built = result.structure
        assert {str(n) for n in built.atom_name} == {"N", "CA", "C", "O"}
        assert built.n_atoms == 4 * built.n_residues
        assert [(r.start, r.stop) for r in result.refinements] == [(45, 48)]

    def test_a_residue_with_no_neighbour_is_reported_not_left_silently(self) -> None:
        """A chain one residue long: nothing to place a backbone from, and the result says so."""
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt
        from dodo.structure import Domain, DomainKind, Span, Structure

        structure = Structure.from_atom_records(
            xyz=np.array([[0.0, 0.0, 0.0], [30.0, 0.0, 0.0], [33.81, 0.0, 0.0], [35.0, 3.6, 0.0]]),
            atom_name=["CA"] * 4,
            element=["C"] * 4,
            residue_name=["GLY"] * 4,
            residue_number=[1, 1, 2, 3],
            chain_id=["A", "B", "B", "B"],
            source="a lone residue and a tripeptide",
        )
        structure.chains[0].domains = [
            Domain(structure, Span(0, 1), DomainKind.IDR, rebuilt=True, placed=True)
        ]
        structure.chains[1].domains = [
            Domain(structure, Span(1, 4), DomainKind.IDR, rebuilt=True, placed=True)
        ]
        result = add_backbone_to_rebuilt(structure)
        built = result.structure
        assert [str(n) for n in built.atom_name[built.residue_index == 0]] == ["CA"]
        assert [str(n) for n in built.atom_name[built.residue_index == 2]] == ["N", "CA", "C", "O"]
        assert len(result.unbuilt) == 1
        assert (result.unbuilt[0].start, result.unbuilt[0].stop) == (0, 1)
        assert "no neighbour in its chain" in result.unbuilt[0].reason


# ---------------------------------------------------------------------------
# Contacts between adjacent residues: the pairs four and five bonds apart
# ---------------------------------------------------------------------------


def _contacts_beyond_three_bonds(
    ca: np.ndarray, n_xyz: np.ndarray, c_xyz: np.ndarray, o_xyz: np.ndarray
) -> list[tuple[tuple[int, str], tuple[int, str], float]]:
    """Return backbone pairs more than three bonds apart and closer than the validator allows.

    Each as ``((residue, atom), (residue, atom), separation)``. Bonds are counted by WALKING
    the graph -- N-CA, CA-C, C-O and C to the next N -- three steps out from every atom, so the
    answer does not lean on the arithmetic the refinement or the polish count bonds with.
    """
    from dodo.validate.clashes import contact_limit

    names = ("N", "CA", "C", "O")
    n_res = ca.shape[0]
    size = 4 * n_res
    bonded = np.zeros((size, size), dtype=np.int64)
    for residue in range(n_res):
        nitrogen, alpha, carbon, oxygen = (4 * residue + k for k in range(4))
        pairs = [(nitrogen, alpha), (alpha, carbon), (carbon, oxygen)]
        if residue + 1 < n_res:
            pairs.append((carbon, 4 * (residue + 1)))
        for first, second in pairs:
            bonded[first, second] = bonded[second, first] = 1
    reached = np.eye(size, dtype=np.int64)
    within_three = reached > 0
    for _ in range(3):
        reached = (reached @ bonded > 0).astype(np.int64)
        within_three |= reached > 0

    elements = ["N", "C", "C", "O"] * n_res
    table = {(a, b): contact_limit(a, b) for a in "NCO" for b in "NCO"}
    limits = np.array([[table[a, b] for b in elements] for a in elements])
    xyz = np.stack([n_xyz, ca, c_xyz, o_xyz], axis=1).reshape(-1, 3)
    separation = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
    found = ~within_three & (separation < limits)
    return [
        ((int(a) // 4, names[a % 4]), (int(b) // 4, names[b % 4]), float(separation[a, b]))
        for a, b in np.argwhere(np.triu(found))
    ]


class TestThePolishSeesAdjacentResidues:
    """The clash polish treats a contact between adjacent residues as the contact it is.

    It used to skip every pair in sequence-adjacent residues when looking for clashes, and to
    leave out every backbone pair within four bonds when scoring a move. A carbonyl oxygen
    against the next residue's carbon is four bonds away and against its oxygen five, so the
    polish could neither clear such a contact nor see that it was making one. MEASURED on 20
    default rebuilds with the refinement already scoring these pairs: the unchanged polish
    turned four units into a 1-5 contact (2.34 to 2.43 A where the limit is 2.62) that was not
    there before it ran.

    The states below start from the all-atom truth of the 60-residue fixture, which has no
    contact at all, so each one holds exactly the contact the test puts there.
    """

    @staticmethod
    def _state(generated: tuple[int, int]):
        """Return a structure with ``generated`` rebuilt, and the truth's N, C, O placed on it."""
        _, structure = _truth_with_generated([generated])
        _, n_true, c_true, o_true = _truth()
        placed = {
            residue: {
                "N": n_true[residue].copy(),
                "C": c_true[residue].copy(),
                "O": o_true[residue].copy(),
            }
            for residue in range(*generated)
        }
        return structure, placed

    @staticmethod
    def _contacts(structure, placed) -> list[tuple[tuple[int, str], tuple[int, str], float]]:
        """Contacts over the whole chain: placed atoms where there are any, the structure's own."""
        atoms = {
            name: np.array(
                [
                    placed[residue][name] if residue in placed else _named(structure, residue, name)
                    for residue in range(structure.n_residues)
                ]
            )
            for name in ("N", "C", "O")
        }
        return _contacts_beyond_three_bonds(structure.ca_xyz, atoms["N"], atoms["C"], atoms["O"])

    @staticmethod
    def _turn(structure, placed, unit: int, azimuth: float) -> None:
        from dodo.construct.backbone_refine import _place_oxygen, _place_unit

        ca = structure.ca_xyz
        c, n = _place_unit(ca[unit], ca[unit + 1], azimuth)
        placed[unit]["C"] = c
        placed[unit + 1]["N"] = n
        placed[unit]["O"] = _place_oxygen(ca[unit], c, n)

    def test_a_contact_between_adjacent_residues_is_cleared(self) -> None:
        """Turn one unit so its oxygen sits on the residue before it; the polish turns it back."""
        from dodo.construct.ca_backbone import _polish_coupled_clashes

        structure, placed = self._state((0, 60))
        assert self._contacts(structure, placed) == [], "the truth itself has a contact"
        self._turn(structure, placed, 11, -160.0)
        before = self._contacts(structure, placed)
        # Exactly the two pairs this is about, both between residues 10 and 11, and nothing
        # between residues further apart for the old search to have started from.
        assert [(a, b) for a, b, _ in before] == [((10, "C"), (11, "O")), ((10, "O"), (11, "O"))]

        moves = _polish_coupled_clashes(placed, structure, _generated(structure))

        assert moves >= 1
        assert self._contacts(structure, placed) == []
        ca = structure.ca_xyz
        for residue in (10, 11, 12):
            angle = _bond_angle(placed[residue]["N"], ca[residue], placed[residue]["C"])
            assert 80.0 <= angle <= 160.0

    def test_a_unit_the_polish_turns_is_turned_as_the_unit_its_spacing_makes_it(self) -> None:
        """The polish re-places a unit with exact bonds at the unit's own spacing.

        The fixture is a real frame, 3.75 to 3.88 A between alpha carbons, and the trans unit
        flexes to span that. A polish that turned units as the one 3.81 A unit would hand back
        a C-N bond off by up to 0.05 A in exactly the places it touched.
        """
        from dodo.construct.ca_backbone import _polish_coupled_clashes

        structure, placed = self._state((0, 60))
        self._turn(structure, placed, 11, -160.0)
        before = {residue: atoms["C"].copy() for residue, atoms in placed.items()}

        assert _polish_coupled_clashes(placed, structure, _generated(structure)) >= 1

        ca = structure.ca_xyz
        turned = [u for u in range(59) if not np.array_equal(placed[u]["C"], before[u])]
        assert turned, "the polish reported a move and moved nothing"
        for unit in turned:
            spacing = float(np.linalg.norm(ca[unit + 1] - ca[unit]))
            # Inside what a trans unit spans with exact bonds, and not the 3.81 A it was sized for.
            assert 3.69 < spacing < 3.92 and abs(spacing - 3.81) > 1e-3
            bond = float(np.linalg.norm(placed[unit + 1]["N"] - placed[unit]["C"]))
            assert bond == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-9), (unit, spacing)

    def test_clearing_a_clash_does_not_make_one_with_the_next_residue(self) -> None:
        """A move is scored on the 1-5 pairs it makes, not only on the clash it clears.

        One folded atom is put 2.08 A from the nitrogen of residue 22, far along the chain from
        it. MEASURED with pairs four bonds apart left out of the score: the polish cleared that
        clash by turning the unit until O(21) was 2.52 A from C(22), and reported success.
        """
        from dodo.construct.ca_backbone import _polish_coupled_clashes

        structure, placed = self._state((0, 40))
        atoms = structure.atom_slice_for_residues(55, 56)
        intruder = atoms.start + int(np.flatnonzero(structure.atom_name[atoms] == "O")[0])
        structure.xyz[intruder] = (-11.789, 30.505, -102.525)
        before = self._contacts(structure, placed)
        assert [(a, b) for a, b, _ in before] == [((22, "N"), (55, "O"))]
        assert before[0][2] == pytest.approx(2.083, abs=2e-3)

        moves = _polish_coupled_clashes(placed, structure, _generated(structure))

        assert moves >= 1
        assert self._contacts(structure, placed) == []

    def test_two_units_are_searched_as_a_table_not_a_loop(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """A two-unit group costs two grids of placements, not one placement per candidate.

        The joint search used to place the first unit 73 times with scalar arithmetic, scoring
        the second unit's grid against each. MEASURED on 20 raw frames of a diffusion model,
        where nearly every junction is in a group: 17,259 passes through that loop, 2.6 s of a
        3.2 s run, against 0.35 s for the same choices read off one table. Pinned by what the
        search asks for: a scalar placement only for a move it has decided to make.
        """
        import dodo.construct.backbone_refine as refine_module
        from dodo.construct.ca_backbone import _polish_coupled_clashes

        structure, placed = self._state((0, 60))
        self._turn(structure, placed, 11, -160.0)

        scalar: list[float] = []
        grids: list[int] = []
        place_unit, place_units = refine_module._place_unit, refine_module._place_units_batch

        def counting_unit(ca_a, ca_b, azimuth, geometry=None):
            scalar.append(float(azimuth))
            return place_unit(ca_a, ca_b, azimuth, geometry)

        def counting_grid(ca_a, ca_b, azimuths, geometry=None):
            grids.append(len(azimuths))
            return place_units(ca_a, ca_b, azimuths, geometry)

        monkeypatch.setattr(refine_module, "_place_unit", counting_unit)
        monkeypatch.setattr(refine_module, "_place_units_batch", counting_grid)
        moves = _polish_coupled_clashes(placed, structure, _generated(structure), rounds=1)

        # The contact is between a unit-10 atom and a unit-11 atom: one group of two units.
        assert moves == 1
        assert len(scalar) == 2, f"{len(scalar)} scalar placements for one accepted two-unit move"
        assert grids == [73, 73]


def test_no_junction_inside_a_rebuilt_region_is_left_in_contact(dnmt3a_before_backbone) -> None:
    """The validator, told to look at adjacent residues, finds nothing between two rebuilt ones.

    ``atom_exclude_within=0`` makes it check every pair more than three bonds apart, adjacent
    residues included. MEASURED on this structure with the 1-5 pairs outside the refinement's
    objective and invisible to the polish: 11 contacts between adjacent residues of one rebuilt
    region, nearly all a carbonyl oxygen against the next residue's carbon. Junctions with a
    folded residue are not counted here: those are seams, closed by other rules.
    """
    from dodo.construct.ca_backbone import add_backbone_to_rebuilt
    from dodo.validate import validate_clashes

    built = add_backbone_to_rebuilt(dnmt3a_before_backbone).structure
    region = np.full(built.n_residues, -1, dtype=np.int64)
    for number, (start, stop) in enumerate(_generated(built)):
        region[start:stop] = number
    assert np.count_nonzero((region[:-1] >= 0) & (region[:-1] == region[1:])) > 300

    report = validate_clashes(built, atom_exclude_within=0, ca_exclude_within=0)
    inside = [
        violation.message
        for violation in report.violations
        if violation.kind == "atom_contact"
        and violation.residue_b is not None
        and abs(int(violation.residue_a) - int(violation.residue_b)) == 1
        and region[int(violation.residue_a)] >= 0
        and region[int(violation.residue_a)] == region[int(violation.residue_b)]
    ]
    assert inside == []


# ---------------------------------------------------------------------------
# Seams: the atoms a folded neighbour dictates
# ---------------------------------------------------------------------------


def _dihedral(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> float:
    """IUPAC dihedral a-b-c-d in degrees: 180 is trans, 0 cis."""
    axis = (c - b) / np.linalg.norm(c - b)
    v = (a - b) - np.dot(a - b, axis) * axis
    w = (d - c) - np.dot(d - c, axis) * axis
    return float(np.degrees(np.arctan2(np.dot(np.cross(axis, v), w), np.dot(v, w))))


def _seams_of(built) -> list[dict[str, float | int | str]]:
    """Every seam of a built structure, measured from the atoms in it.

    One entry per junction between a rebuilt region and a residue that was not rebuilt: the side
    and index of the rebuilt residue, the peptide's C-N length, CA-C-N and C-N-CA angles, omega
    and O...N distance, and that residue's own N-CA-C angle.
    """
    generated = np.zeros(built.n_residues, dtype=bool)
    for start, stop in _generated(built):
        generated[start:stop] = True
    found: list[dict[str, float | int | str]] = []
    for before in range(built.n_residues - 1):
        after = before + 1
        if generated[before] == generated[after]:
            continue
        if built.chain_index[before] != built.chain_index[after]:
            continue
        side, residue = ("C", before) if generated[before] else ("N", after)
        ca_b, c, o = (_named(built, before, name) for name in ("CA", "C", "O"))
        n, ca_a = (_named(built, after, name) for name in ("N", "CA"))
        found.append(
            {
                "side": side,
                "residue": residue,
                "c_n": float(np.linalg.norm(n - c)),
                "ca_c_n": _bond_angle(ca_b, c, n),
                "c_n_ca": _bond_angle(c, n, ca_a),
                "omega": _dihedral(ca_b, c, n, ca_a),
                "o_n": float(np.linalg.norm(o - n)),
                "n_ca_c": _bond_angle(
                    _named(built, residue, "N"),
                    _named(built, residue, "CA"),
                    _named(built, residue, "C"),
                ),
            }
        )
    return found


def _outside_tolerance(seam: dict[str, float | int | str]) -> tuple[str, ...]:
    """Name the measures of a seam that are outside the tolerances the module states."""
    from dodo.constants import C_N_CA_ANGLE, CA_C_N_ANGLE
    from dodo.construct import ca_backbone as module

    outside = []
    if abs(float(seam["c_n"]) - C_N_PEPTIDE_BOND_LENGTH) > module.SEAM_BOND_TOLERANCE:
        outside.append("C-N")
    if abs(float(seam["ca_c_n"]) - CA_C_N_ANGLE) > module.SEAM_CA_C_N_TOLERANCE:
        outside.append("CA-C-N")
    if abs(float(seam["c_n_ca"]) - C_N_CA_ANGLE) > module.SEAM_C_N_CA_TOLERANCE:
        outside.append("C-N-CA")
    if 180.0 - abs(float(seam["omega"])) > module.SEAM_OMEGA_TOLERANCE:
        outside.append("omega")
    if float(seam["o_n"]) < module.SEAM_O_N_MINIMUM:
        outside.append("O...N")
    return tuple(outside)


class TestSeamsAreBoundaryConditions:
    """A seam's atoms are placed from the folded neighbour, before the region is refined.

    N of a region's first residue and C and O of its last complete a peptide whose other atoms
    belong to a residue DODO does not move. They used to be patched on after the region had
    been refined on its own, at the exact-bond point nearest the lookup table's prediction --
    which made the bond exact and looked at nothing else. MEASURED on the trace of the
    60-residue fixture itself, with residues 20-39 rebuilt between their true neighbours: the
    N-side seam came out with omega -117.7, CA-C-N 147.4 and its carbonyl oxygen 1.72 A from
    the nitrogen, and was not reported. And on 14 pipeline rebuilds whose 112 seam alpha
    carbons were pinned exactly where a planar peptide needs them, 60 seams were more than 30
    degrees from trans.
    """

    @pytest.mark.parametrize(
        "spans", [[(20, 40)], [(10, 20), (21, 31)], [(5, 15), (30, 31), (45, 60)]]
    )
    def test_a_seam_is_exact_planar_and_trans(self, spans: list[tuple[int, int]]) -> None:
        """Every seam on the fixture's own trace: both bonds exact, the peptide flat and trans.

        The last set of spans has a region of ONE residue, whose N and C are both seam atoms.
        """
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        _, structure = _truth_with_generated(spans)
        result = add_backbone_to_rebuilt(structure)
        measured = _seams_of(result.structure)
        assert len(measured) == sum(int(start > 0) + int(stop < 60) for start, stop in spans)
        for seam in measured:
            where = f"{seam['side']}-side seam at residue {seam['residue']}"
            assert seam["c_n"] == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-9), where
            assert abs(float(seam["omega"])) > 179.999, f"{where}: omega {seam['omega']:.1f}"
            assert float(seam["o_n"]) > 2.2, f"{where}: O...N {seam['o_n']:.3f} A"
            assert _outside_tolerance(seam) == (), where
        assert result.strained_seams == ()

    def test_the_seam_residues_own_angle_is_fitted_to_the_seam(self) -> None:
        """A region's first and last residue have an N-CA-C angle the refinement scored.

        They did not: the end residues were outside the objective, and the seam atom was chosen
        afterwards from whatever the window allowed. MEASURED on these three regions before:
        138.6 and 134.4 degrees at the ends of the first, 141.7 at an end of the second, where
        the real chain has 111 +/- 3.
        """
        from dodo.constants import N_CA_C_ANGLE
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        for spans in ([(20, 40)], [(5, 15), (45, 60)]):
            _, structure = _truth_with_generated(spans)
            for seam in _seams_of(add_backbone_to_rebuilt(structure).structure):
                assert abs(float(seam["n_ca_c"]) - N_CA_C_ANGLE) < 15.0, (
                    f"N-CA-C {seam['n_ca_c']:.1f} at residue {seam['residue']}"
                )

    def test_a_pinned_seam_gets_the_atoms_its_neighbour_dictates(self) -> None:
        """With the alpha carbons where the pipeline pins them, the seam atoms are the ideal ones.

        The first rebuilt alpha carbon is put where the folded residue before it dictates and
        the last on the circle the folded residue after it allows -- what the pipeline does --
        and the N, C and O that complete those two peptides must then be the ones the same
        geometry gives: :func:`~dodo.construct.seams.after_anchor` and
        :func:`~dodo.construct.seams.before_anchor`, not something near them.
        """
        from dodo.construct import seams
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        truth, structure = _truth_with_generated([(20, 40)])
        after = seams.after_anchor(*(_named(truth, 19, name) for name in ("CA", "C", "O")))
        folded_n, folded_ca, folded_c = (_named(truth, 40, name) for name in ("N", "CA", "C"))
        phi = seams.dihedral(_named(truth, 39, "C"), folded_n, folded_ca, folded_c)
        before = seams.before_anchor(folded_n, folded_ca, folded_c, phi)
        alpha = structure.atom_name == "CA"
        structure.xyz[alpha & (structure.residue_index == 20)] = after.ca
        structure.xyz[alpha & (structure.residue_index == 39)] = before.ca

        result = add_backbone_to_rebuilt(structure)
        built = result.structure
        assert np.allclose(_named(built, 20, "N"), after.n, atol=1e-9)
        assert np.allclose(_named(built, 39, "C"), before.c, atol=1e-9)
        assert np.allclose(_named(built, 39, "O"), before.o, atol=1e-9)
        assert result.strained_seams == ()

    def test_a_seam_that_cannot_close_is_reported_with_what_is_off(self) -> None:
        """A seam the alpha carbons do not allow is reported, measured as it was written.

        The region's last alpha carbon is moved to 3.4 A from the next residue's nitrogen,
        where a carbon bonded to both can be at most 2.854 A away. No exact position exists, the
        bond is left long, and the report says so -- with the numbers in the file.
        """
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        _, structure = _truth_with_generated([(20, 40)])
        last = (structure.atom_name == "CA") & (structure.residue_index == 39)
        nitrogen = _named(structure, 40, "N")
        away = structure.xyz[last][0] - nitrogen
        structure.xyz[last] = nitrogen + 3.4 * away / np.linalg.norm(away)

        result = add_backbone_to_rebuilt(structure)
        ((seam,),) = (result.strained_seams,)
        assert (seam.residue, seam.side) == (39, "C")
        assert "C-N" in seam.outside
        (measured,) = (s for s in _seams_of(result.structure) if s["side"] == "C")
        assert seam.bond_length == pytest.approx(float(measured["c_n"]), abs=1e-12)
        assert seam.bond_length > 1.5
        assert seam.ca_c_n_angle == pytest.approx(float(measured["ca_c_n"]), abs=1e-9)
        assert seam.c_n_ca_angle == pytest.approx(float(measured["c_n_ca"]), abs=1e-9)
        assert seam.omega == pytest.approx(float(measured["omega"]), abs=1e-9)
        assert seam.o_n_distance == pytest.approx(float(measured["o_n"]), abs=1e-9)
        assert seam.outside == _outside_tolerance(measured)

    def test_reported_seams_are_exactly_the_ones_outside_tolerance(
        self, dnmt3a_before_backbone
    ) -> None:
        """On a pipeline rebuild: a seam is reported if and only if its geometry is off.

        MEASURED before seams were measured at all: five seams on this structure, three of
        them outside these tolerances (two to four at other seeds), and none reported -- the
        report was written only when a bond could not be made, and every bond could.
        """
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        result = add_backbone_to_rebuilt(dnmt3a_before_backbone)
        measured = _seams_of(result.structure)
        assert len(measured) == 5
        expected = sorted(
            (int(seam["residue"]), str(seam["side"]), _outside_tolerance(seam))
            for seam in measured
            if _outside_tolerance(seam)
        )
        reported = sorted((s.residue, s.side, s.outside) for s in result.strained_seams)
        assert reported == expected
        # Every bond exact, every seam residue's own angle inside the validator's window.
        for seam in measured:
            assert seam["c_n"] == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-9)
            assert 80.0 <= float(seam["n_ca_c"]) <= 160.0

    def test_a_seam_is_turned_when_its_junction_cannot_close_on_the_planar_one(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The planar position is a boundary condition only where the trace can live with it.

        The chain before a seam is swung about the seam's alpha carbon until the planar carbon
        sits 70 degrees from the previous alpha carbon. The last residue's N-CA-C then cannot
        reach the window with the junction clear, whichever way the unit beside it is turned --
        MEASURED with the planar carbon forced: three contacts between the last two residues,
        the closest 1.65 A. A carbon a few degrees off planar, inside what real peptides do,
        closes cleanly, and that is the one taken.
        """
        import dodo.construct.ca_backbone as module
        from dodo.constants import C_N_CA_ANGLE
        from dodo.validate import validate_clashes

        def rotated(points: np.ndarray, axis: np.ndarray, degrees: float) -> np.ndarray:
            axis = axis / np.linalg.norm(axis)
            turn = np.radians(degrees)
            return (
                points * np.cos(turn)
                + np.cross(axis, points) * np.sin(turn)
                + np.outer(points @ axis, axis) * (1.0 - np.cos(turn))
            )

        _, structure = _truth_with_generated([(0, 40)])
        ca = structure.ca_xyz.copy()
        nitrogen = _named(structure, 40, "N")
        planar = module._on_two_spheres(
            ca[39], CA_C_BOND_LENGTH, nitrogen, C_N_PEPTIDE_BOND_LENGTH, ca[40]
        )
        assert planar is not None
        swing = _bond_angle(ca[38], ca[39], planar) - 70.0
        ca[:39] = ca[39] + rotated(
            ca[:39] - ca[39], np.cross(ca[38] - ca[39], planar - ca[39]), swing
        )
        assert _bond_angle(ca[38], ca[39], planar) == pytest.approx(70.0, abs=1e-6)
        rebuilt = (structure.atom_name == "CA") & (structure.residue_index < 39)
        structure.xyz[rebuilt] = ca[structure.residue_index[rebuilt]]

        seam = module._Seam(
            side="C",
            residue=39,
            anchor=40,
            own_ca=ca[39],
            own_bond=CA_C_BOND_LENGTH,
            partner=nitrogen,
            far_ca=ca[40],
            partner_angle=C_N_CA_ANGLE,
        )
        neighbour = {name: _named(structure, 40, name) for name in ("N", "CA", "C", "O")}
        assert not module._Junction(seam, ca[38], neighbour).can_close(planar)

        def junction_contacts(built) -> list[str]:
            report = validate_clashes(built, atom_exclude_within=0, ca_exclude_within=0)
            return [
                violation.message
                for violation in report.violations
                if violation.kind == "atom_contact"
                and {int(violation.residue_a), int(violation.residue_b)} == {38, 39}
            ]

        result = module.add_backbone_to_rebuilt(structure.copy())
        (seam_built,) = _seams_of(result.structure)
        assert junction_contacts(result.structure) == []
        assert 1.0 < 180.0 - abs(float(seam_built["omega"])) <= module.SEAM_OMEGA_TOLERANCE
        assert _outside_tolerance(seam_built) == ()
        assert result.strained_seams == ()
        assert 80.0 <= float(seam_built["n_ca_c"]) <= 160.0

        # And the planar carbon, taken regardless, is what the junction cannot live with.
        monkeypatch.setattr(module._Junction, "can_close", lambda self, candidate: True)
        forced = module.add_backbone_to_rebuilt(structure.copy()).structure
        (seam_forced,) = _seams_of(forced)
        assert abs(float(seam_forced["omega"])) > 179.999
        assert len(junction_contacts(forced)) >= 2

    def test_later_regions_are_shown_where_earlier_seam_atoms_ended_up(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """A region avoids an earlier region's seam atoms where they ARE.

        Two regions one folded residue apart. The second used to be handed the first one's
        carbonyl as it stood before the first's seam was closed -- a carbon and an oxygen that
        were no longer there -- and not the pair that replaced them.
        """
        import dodo.construct.backbone_refine as refine_module
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        _, structure = _truth_with_generated([(10, 20), (21, 31)])
        handed: list[np.ndarray] = []
        real = refine_module.refine_backbone

        def spy(ca, n_xyz, c_xyz, **kwargs):
            handed.append(np.array(kwargs["obstacles"]))
            return real(ca, n_xyz, c_xyz, **kwargs)

        monkeypatch.setattr(refine_module, "refine_backbone", spy)
        built = add_backbone_to_rebuilt(structure).structure
        assert len(handed) == 2
        for name in ("C", "O"):
            final = _named(built, 19, name)
            assert (handed[1] == final).all(axis=1).any(), (
                f"the second region was not shown {name} of residue 19 where it was written"
            )

    def test_a_joined_neighbours_backbone_is_not_also_an_obstacle(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The folded residue at a seam enters the refinement once, as a residue.

        Its N, C and O are rows of the arrays the refinement is given, where they have an
        element and a place in the chain. Left among the anonymous obstacles as well they were
        scored a second time with neither: the folded C against the region's first C, three
        bonds away, as though the two were strangers.
        """
        import dodo.construct.backbone_refine as refine_module
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        _, structure = _truth_with_generated([(20, 40)])
        calls: list[dict[str, object]] = []
        real = refine_module.refine_backbone

        def spy(ca, n_xyz, c_xyz, **kwargs):
            calls.append({"ca": np.array(ca), "n": np.array(n_xyz), "c": np.array(c_xyz), **kwargs})
            return real(ca, n_xyz, c_xyz, **kwargs)

        monkeypatch.setattr(refine_module, "refine_backbone", spy)
        add_backbone_to_rebuilt(structure)
        (call,) = calls
        assert call["fixed_first"] is True and call["fixed_last"] is True
        assert np.asarray(call["ca"]).shape[0] == 20 + 2
        obstacles = np.asarray(call["obstacles"])
        for residue, row in ((19, 0), (40, -1)):
            for name, given in (("N", call["n"]), ("C", call["c"]), ("O", call["o_xyz"])):
                atom = _named(structure, residue, name)
                assert np.array_equal(np.asarray(given)[row], atom)
                assert not (obstacles == atom).all(axis=1).any(), (
                    f"{name} of folded residue {residue} is among the obstacles too"
                )
            # Its side chain is still something to avoid.
            assert (obstacles == _named(structure, residue, "CA")).all(axis=1).any()


class TestSeamStrainIsMeasured:
    """What makes a seam strained, stated on the measures themselves."""

    IDEAL: ClassVar[tuple[float, float, float, float, float]] = (1.329, 116.2, 121.7, 180.0, 2.25)

    def test_an_ideal_peptide_is_not_strained(self) -> None:
        from dodo.construct.ca_backbone import _seam_strain

        assert _seam_strain(7, "N", self.IDEAL) is None

    @pytest.mark.parametrize(
        ("index", "value", "name"),
        [
            (0, 1.3401, "C-N"),
            (0, 1.3179, "C-N"),
            (1, 126.3, "CA-C-N"),
            (1, 106.1, "CA-C-N"),
            (2, 133.8, "C-N-CA"),
            (2, 109.6, "C-N-CA"),
            (3, 149.9, "omega"),
            (3, -149.9, "omega"),
            (3, 0.0, "omega"),
            (4, 1.99, "O...N"),
        ],
    )
    def test_each_measure_outside_its_tolerance_is_named(
        self, index: int, value: float, name: str
    ) -> None:
        from dodo.construct.ca_backbone import _seam_strain

        measures = list(self.IDEAL)
        measures[index] = value
        strain = _seam_strain(7, "C", tuple(measures))  # type: ignore[arg-type]
        assert strain is not None
        assert strain.outside == (name,)
        assert (strain.residue, strain.side) == (7, "C")
        assert (
            strain.bond_length,
            strain.ca_c_n_angle,
            strain.c_n_ca_angle,
            strain.omega,
            strain.o_n_distance,
        ) == tuple(measures)

    @pytest.mark.parametrize(
        "measures",
        [
            (1.3389, 126.1, 133.6, 150.1, 2.01),
            (1.3191, 106.3, 109.8, -150.1, 3.0),
        ],
    )
    def test_a_measure_just_inside_its_tolerance_is_not(
        self, measures: tuple[float, float, float, float, float]
    ) -> None:
        from dodo.construct.ca_backbone import _seam_strain

        assert _seam_strain(0, "N", measures) is None

    def test_a_measure_the_neighbour_has_no_atom_for_is_not_held_against_the_seam(self) -> None:
        from dodo.construct.ca_backbone import _seam_strain

        nan = float("nan")
        assert _seam_strain(0, "N", (1.329, nan, 121.7, nan, nan)) is None
        strain = _seam_strain(0, "N", (1.9, nan, 121.7, nan, nan))
        assert strain is not None and strain.outside == ("C-N",)

    def test_the_measures_are_those_of_the_peptide_given(self) -> None:
        """An ideal trans peptide built by the seam module reads back as ideal."""
        from dodo.construct import seams
        from dodo.construct.ca_backbone import _seam_measures

        folded_n = np.array([0.0, 0.0, 0.0])
        folded_ca = np.array([1.458, 0.0, 0.0])
        folded_c = np.array([2.0, 1.4, 0.0])
        previous = seams.before_anchor(folded_n, folded_ca, folded_c, -70.0)
        bond, first, second, omega, reach = _seam_measures(
            previous.ca, previous.c, folded_n, folded_ca, previous.o
        )
        assert bond == pytest.approx(1.329, abs=1e-9)
        assert first == pytest.approx(116.2, abs=1e-6)
        assert second == pytest.approx(121.7, abs=1e-6)
        assert abs(omega) == pytest.approx(180.0, abs=1e-6)
        assert reach == pytest.approx(2.25, abs=0.01)
        # Missing atoms give NaN for exactly the measures that need them.
        missing = _seam_measures(None, previous.c, folded_n, folded_ca, None)
        assert np.isnan(missing[1]) and np.isnan(missing[3]) and np.isnan(missing[4])
        assert missing[0] == bond and missing[2] == second


# ---------------------------------------------------------------------------
# How sure a placement is, and telling the refinement
# ---------------------------------------------------------------------------


def _ideal_helix(n: int) -> np.ndarray:
    """Alpha carbons of an ideal alpha helix: 2.3 A radius, 100 degrees and 1.5 A per residue."""
    turn = np.radians(100.0) * np.arange(n)
    return np.column_stack([2.3 * np.cos(turn), 2.3 * np.sin(turn), 1.5 * np.arange(n)])


class TestPlacementConfidence:
    """Each placed unit carries the confidence of the table cell that placed it.

    The tables know some answers far better than others -- the units that share the helix cell
    agree to a few degrees, those in a disordered cell point every way round -- and the
    refinement used to be told nothing of it.
    """

    def test_a_helix_is_placed_with_near_certainty_and_a_coil_is_not(self) -> None:
        helix = backbone_from_ca(_ideal_helix(20))
        assert helix.confidence is not None and helix.confidence.shape == (19,)
        # Interior units, each with a fifth alpha carbon: the 2D table's helix cell.
        assert np.all(helix.confidence[1:-2] > 0.98)
        ca, *_ = _truth()
        coil = backbone_from_ca(ca)
        assert coil.confidence is not None
        # The disordered fixture: no unit as sure as a helix one, and some barely sure at all.
        assert float(coil.confidence.max()) < float(helix.confidence[1:-2].min())
        assert float(coil.confidence.min()) < 0.5

    def test_each_unit_reads_the_predictor_that_placed_it(self) -> None:
        """First unit: the leading marginal. Last: the trailing table. Next to last: the 1D row."""
        import dodo.construct.ca_backbone as module

        ca = _ideal_helix(12)
        confidence = module._placement_confidence(ca)
        assert confidence[0] == module._AZIMUTH_CONFIDENCE_FORWARD
        # A helix turns 91 degrees at each alpha carbon: the trailing table's 90-100 row.
        assert confidence[-1] == module._AZIMUTH_CONFIDENCE_TRAILING[1]
        assert confidence[-2] in module._AZIMUTH_CONFIDENCE_BY_BIN
        assert all(
            value in np.asarray(module._AZIMUTH_CONFIDENCE_BY_BIN_2D) for value in confidence[1:-2]
        )
        # Two residues: one unit, and it is the first.
        assert module._placement_confidence(ca[:2]).tolist() == [module._AZIMUTH_CONFIDENCE_FORWARD]

    def test_only_a_concentrated_cell_is_held(self) -> None:
        """Below the floor nothing; above it, the weight times the excess concentration."""
        import dodo.construct.ca_backbone as module

        resultant = np.array([0.0, 0.5, 0.8, 0.9, 0.99, 1.0])
        strength = module._prior_strength(resultant)
        assert strength[:3].tolist() == [0.0, 0.0, 0.0]
        concentration = 0.9 * (2.0 - 0.81) / (1.0 - 0.81)
        assert strength[3] == pytest.approx(
            module._AZIMUTH_PRIOR_WEIGHT * (concentration - module._AZIMUTH_PRIOR_FLOOR)
        )
        assert strength[4] > 10 * strength[3] > 0.0
        # A cell that is a point is capped, not infinite.
        assert np.isfinite(strength[5]) and strength[5] > strength[4]

    def test_the_pass_hands_the_refinement_each_units_strength(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Region units carry their strength; a fixed unit at a seam carries none."""
        import dodo.construct.backbone_refine as refine_module
        import dodo.construct.ca_backbone as module

        _, structure = _truth_with_generated([(20, 40)])
        calls: list[dict[str, object]] = []
        real = refine_module.refine_backbone

        def spy(ca, n_xyz, c_xyz, **kwargs):
            calls.append(kwargs)
            return real(ca, n_xyz, c_xyz, **kwargs)

        monkeypatch.setattr(refine_module, "refine_backbone", spy)
        module.add_backbone_to_rebuilt(structure)
        (call,) = calls
        given = np.asarray(call["azimuth_prior"])
        expected = module._prior_strength(module._placement_confidence(structure.ca_xyz[20:40]))
        assert given.shape == (21,)
        assert given[0] == 0.0 and given[-1] == 0.0
        assert np.array_equal(given[1:-1], expected)
        assert np.count_nonzero(expected) > 0


def test_the_pass_tells_the_refinement_what_each_residue_is(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Glycines and prolines are scored on their own Ramachandran maps, from the residue names.

    The classes handed over are those of the region's residues and of the fixed neighbour at
    each end, in the order of the arrays they go with.
    """
    import dodo.construct.backbone_refine as refine_module
    from dodo.construct.ca_backbone import add_backbone_to_rebuilt

    _, structure = _truth_with_generated([(20, 40)])
    names = np.array(["ALA"] * structure.n_residues)
    names[[19, 22, 30]] = "GLY"
    names[[25, 40]] = "PRO"
    structure.residue_name[:] = names
    calls: list[dict[str, object]] = []
    real = refine_module.refine_backbone

    def spy(ca, n_xyz, c_xyz, **kwargs):
        calls.append(kwargs)
        return real(ca, n_xyz, c_xyz, **kwargs)

    monkeypatch.setattr(refine_module, "refine_backbone", spy)
    add_backbone_to_rebuilt(structure)
    (call,) = calls
    given = np.asarray(call["residue_classes"]).tolist()
    glycine, other = refine_module.RESIDUE_CLASS_GLY, refine_module.RESIDUE_CLASS_ANY
    expected = [other] * 22
    for residue in (19, 22, 30):
        expected[residue - 19] = glycine
    for residue in (25, 40):
        expected[residue - 19] = refine_module.RESIDUE_CLASS_PRO
    assert given == expected


def test_the_pass_tells_the_refinement_which_residues_precede_a_proline(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Bonded neighbours only: a region's last row never counts, whatever comes after it."""
    import dodo.construct.backbone_refine as refine_module
    from dodo.construct.ca_backbone import add_backbone_to_rebuilt

    _, structure = _truth_with_generated([(20, 40)])
    names = np.array(["ALA"] * structure.n_residues)
    names[[25, 26, 40, 41]] = "PRO"
    structure.residue_name[:] = names
    calls: list[dict[str, object]] = []
    real = refine_module.refine_backbone

    def spy(ca, n_xyz, c_xyz, **kwargs):
        calls.append(kwargs)
        return real(ca, n_xyz, c_xyz, **kwargs)

    monkeypatch.setattr(refine_module, "refine_backbone", spy)
    add_backbone_to_rebuilt(structure)
    (call,) = calls
    # The rows are residues 19 to 40: the region and the fixed neighbour at each end.
    assert (np.flatnonzero(call["before_proline"]) + 19).tolist() == [24, 25, 39]


# ---------------------------------------------------------------------------
# Segment ends: the three atoms no peptide unit covers
# ---------------------------------------------------------------------------


def _trace_with_bystanders(bystanders: np.ndarray):
    """Return the 60-residue truth trace as one rebuilt chain, plus one-atom chains to avoid.

    Each row of ``bystanders`` becomes a chain of a single alpha carbon that is nobody's to
    rebuild: an atom of another molecule that happens to be there.
    """
    from dodo.structure import Chain, Domain, DomainKind, Span, Structure

    ca, *_ = _truth()
    extra = np.asarray(bystanders, dtype=np.float64).reshape(-1, 3)
    n_own, n_all = ca.shape[0], ca.shape[0] + extra.shape[0]
    structure = Structure(
        xyz=np.vstack([ca, extra]),
        atom_name=np.array(["CA"] * n_all, dtype="U4"),
        element=np.array(["C"] * n_all, dtype="U2"),
        residue_index=np.arange(n_all, dtype=np.int64),
        residue_name=np.array(["ALA"] * n_all, dtype="U3"),
        residue_number=np.concatenate(
            [np.arange(1, n_own + 1), np.ones(extra.shape[0], dtype=np.int64)]
        ).astype(np.int64),
        insertion_code=np.array([""] * n_all, dtype="U1"),
        b_factor=np.zeros(n_all),
        occupancy=np.ones(n_all),
        chain_index=np.concatenate(
            [np.zeros(n_own, dtype=np.int64), 1 + np.arange(extra.shape[0], dtype=np.int64)]
        ),
        residue_atom_offsets=np.arange(n_all + 1, dtype=np.int64),
        source="trace with bystanders",
    )
    own = Chain(structure=structure, span=Span(0, n_own), chain_id="A")
    own.domains = [Domain(structure, Span(0, n_own), DomainKind.IDR, rebuilt=True, placed=True)]
    structure.chains.append(own)
    for row in range(extra.shape[0]):
        span = Span(n_own + row, n_own + row + 1)
        other = Chain(structure=structure, span=span, chain_id="B")
        other.domains = [Domain(structure, span, DomainKind.FOLDED, placed=True)]
        structure.chains.append(other)
    structure.validate()
    return structure


class TestSegmentEnds:
    """N of a segment's first residue and C and O of its last go where real ones do.

    No peptide unit covers them, so each hangs off its residue by ideal geometry and one free
    torsion. They used to be put in a plane of alpha carbons -- psi(first) = 0 and
    phi(last) = 180, values real chains avoid -- and put blind. MEASURED on 100 simulation
    frames reduced to alpha carbons: the first N 2.08 A from the true one where an interior N
    is 0.13, the last C 1.72 A, and the residue's N-CA-C plane on the wrong side of its alpha
    carbon at 52% of ends. Now 1.20, 0.95 and 22%; on 300 held-out folded domains 1.76 -> 0.98,
    2.11 -> 0.85 and 60% -> 17%.
    """

    def test_an_atom_is_placed_at_the_bond_angle_and_torsion_asked_for(self) -> None:
        from dodo.construct.ca_backbone import _by_torsion

        rng = np.random.default_rng(4)
        a, b, c = rng.normal(scale=2.0, size=(3, 3))
        torsions = np.array([-170.0, -50.0, 0.0, 30.0, 130.0, 180.0])
        placed = _by_torsion(a, b, c, 1.458, 111.0, torsions)
        assert placed.shape == (6, 3)
        for torsion, point in zip(torsions, placed, strict=True):
            assert float(np.linalg.norm(point - c)) == pytest.approx(1.458, abs=1e-12)
            assert _bond_angle(b, c, point) == pytest.approx(111.0, abs=1e-9)
            turned = (_dihedral(a, b, c, point) - torsion + 180.0) % 360.0 - 180.0
            assert abs(turned) < 1e-9
        # Measured from the atoms given and nothing else: turn them and the answer turns too.
        rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        rotation *= np.sign(np.linalg.det(rotation))
        shift = np.array([5.0, -3.0, 11.0])
        moved = _by_torsion(*(x @ rotation.T + shift for x in (a, b, c)), 1.458, 111.0, torsions)
        assert np.allclose(moved, placed @ rotation.T + shift, atol=1e-12)

    def test_three_collinear_atoms_still_give_a_position(self) -> None:
        """No dihedral exists there; the atom still has its bond and its angle."""
        from dodo.construct.ca_backbone import _by_torsion

        a, b, c = np.zeros(3), np.array([1.5, 0.0, 0.0]), np.array([3.0, 0.0, 0.0])
        point = _by_torsion(a, b, c, 1.2, 120.0, 40.0)
        assert np.all(np.isfinite(point))
        assert float(np.linalg.norm(point - c)) == pytest.approx(1.2, abs=1e-12)
        assert _bond_angle(b, c, point) == pytest.approx(120.0, abs=1e-9)

    def test_the_row_is_read_off_the_alpha_carbon_angle_beside_the_end(self) -> None:
        import dodo.construct.ca_backbone as module

        helix = _ideal_helix(8)  # 91 degrees at every alpha carbon
        assert module._end_row(helix[0], helix[1], helix[2]) == module._END_ROW_TURN
        assert module._end_row(helix[-1], helix[-2], helix[-3]) == module._END_ROW_TURN
        assert module._end_row(helix[0], helix[1], None) == module._END_ROW_UNKNOWN
        assert module._end_row(helix[0], helix[1], np.full(3, np.nan)) == module._END_ROW_UNKNOWN
        inner = np.zeros(3)
        end = np.array([3.81, 0.0, 0.0])
        for angle, row in ((95.9, module._END_ROW_TURN), (96.1, module._END_ROW_OPEN)):
            beyond = 3.81 * np.array([np.cos(np.radians(angle)), np.sin(np.radians(angle)), 0.0])
            assert module._end_row(end, inner, beyond) == row
        assert module._END_TURN_ANGLE == 96.0

    def test_the_first_choices_are_where_the_tables_are_zero(self) -> None:
        """A helical turn beside the end, anything else, and no third alpha carbon to tell."""
        import dodo.construct.ca_backbone as module

        assert module._FIRST_PSI_CHOICE.tolist() == [-30.0, 130.0, 130.0]
        assert module._LAST_PHI_CHOICE.tolist() == [-70.0, -110.0, -90.0]
        assert module._LAST_PSI_CHOICE.tolist() == [-30.0, 130.0, 130.0]
        for table in (module._FIRST_PSI_TABLE, module._LAST_PHI_TABLE, module._LAST_PSI_TABLE):
            assert table.shape == (3, 18)
            assert np.all(table.min(axis=1) == 0.0) and float(table.max()) <= 3.0
        # The tried torsions include every bin centre, so a first choice is always among them.
        assert set(module._END_BIN_CENTRES.tolist()) <= set(module._END_GRID.tolist())

    @pytest.mark.parametrize("refine", [False, True])
    def test_an_end_with_nothing_near_sits_at_its_first_choice(self, refine: bool) -> None:
        """...with every bond and both angles exact, whether or not the units were refined."""
        import dodo.construct.ca_backbone as module
        from dodo.constants import CA_C_O_ANGLE, N_CA_C_ANGLE

        structure = _trace_with_bystanders(np.empty((0, 3)))
        built = module.add_backbone_to_rebuilt(structure, refine=refine).structure
        ca = structure.ca_xyz
        last = ca.shape[0] - 1
        n, c, o = (
            np.array([_named(built, residue, name) for residue in range(last + 1)])
            for name in ("N", "C", "O")
        )
        first_row = module._end_row(ca[0], ca[1], ca[2])
        last_row = module._end_row(ca[last], ca[last - 1], ca[last - 2])
        assert _dihedral(n[0], ca[0], c[0], n[1]) == pytest.approx(
            module._FIRST_PSI_CHOICE[first_row], abs=1e-6
        )
        assert _dihedral(c[last - 1], n[last], ca[last], c[last]) == pytest.approx(
            module._LAST_PHI_CHOICE[last_row], abs=1e-6
        )
        carbonyl = _dihedral(n[last], ca[last], c[last], o[last])
        expected = (module._LAST_PSI_CHOICE[last_row] + 180.0 + 180.0) % 360.0 - 180.0
        assert carbonyl == pytest.approx(expected, abs=1e-6)
        assert float(np.linalg.norm(n[0] - ca[0])) == pytest.approx(N_CA_BOND_LENGTH, abs=1e-9)
        assert float(np.linalg.norm(c[last] - ca[last])) == pytest.approx(
            CA_C_BOND_LENGTH, abs=1e-9
        )
        assert float(np.linalg.norm(o[last] - c[last])) == pytest.approx(C_O_BOND_LENGTH, abs=1e-9)
        assert _bond_angle(n[0], ca[0], c[0]) == pytest.approx(N_CA_C_ANGLE, abs=1e-9)
        assert _bond_angle(n[last], ca[last], c[last]) == pytest.approx(N_CA_C_ANGLE, abs=1e-9)
        assert _bond_angle(ca[last], c[last], o[last]) == pytest.approx(CA_C_O_ANGLE, abs=1e-9)

    @staticmethod
    def _touching(point: np.ndarray, kind: str, built, skip: set[tuple[int, str]]) -> int:
        """Count the atoms of ``built`` that ``point`` is in contact with, bar those in ``skip``."""
        from dodo.validate.clashes import contact_limit

        count = 0
        for atom in range(built.n_atoms):
            key = (int(built.residue_index[atom]), str(built.atom_name[atom]))
            if key in skip:
                continue
            limit = contact_limit(kind, str(built.element[atom]))
            count += int(float(np.linalg.norm(built.xyz[atom] - point)) < limit)
        return count

    def test_a_first_nitrogen_is_turned_away_from_an_atom_already_there(self) -> None:
        """Put an atom 2 A beyond where the nitrogen would go: the nitrogen goes elsewhere.

        ...to the least penalized torsion of its table row that touches nothing, which is
        checked here against every other atom of the finished model.
        """
        import dodo.construct.ca_backbone as module
        from dodo.validate.clashes import contact_limit

        alone = module.add_backbone_to_rebuilt(_trace_with_bystanders(np.empty((0, 3)))).structure
        ca0 = _named(alone, 0, "CA")
        first = _named(alone, 0, "N")
        bystander = first + 2.0 * (first - ca0) / np.linalg.norm(first - ca0)
        structure = _trace_with_bystanders(bystander[None, :])
        built = module.add_backbone_to_rebuilt(structure).structure
        nitrogen, carbon, following = (
            _named(built, 0, "N"),
            _named(built, 0, "C"),
            _named(built, 1, "N"),
        )
        # Bonded to it within three bonds: its own CA, C and O, and the next residue's N.
        bonded = {(0, "N"), (0, "CA"), (0, "C"), (0, "O"), (1, "N")}
        assert float(np.linalg.norm(first - bystander)) == pytest.approx(2.0)
        assert contact_limit("N", "C") > 2.0, "the bystander is no longer in contact; test is void"
        assert self._touching(nitrogen, "N", built, bonded) == 0
        assert float(np.linalg.norm(nitrogen - bystander)) >= contact_limit("N", "C")
        assert _bond_angle(nitrogen, ca0, carbon) == pytest.approx(111.0, abs=1e-9)
        assert float(np.linalg.norm(nitrogen - ca0)) == pytest.approx(N_CA_BOND_LENGTH, abs=1e-9)
        row = module._end_row(ca0, _named(built, 1, "CA"), _named(built, 2, "CA"))
        psi = _dihedral(nitrogen, ca0, carbon, following)
        assert abs(psi - module._FIRST_PSI_CHOICE[row]) > 1.0
        chosen = int(np.argmin(np.abs((module._END_GRID - psi + 180.0) % 360.0 - 180.0)))
        assert abs((module._END_GRID[chosen] - psi + 180.0) % 360.0 - 180.0) < 1e-6
        cost = module._FIRST_PSI_TABLE[row][module._END_GRID_BIN]
        candidates = module._by_torsion(
            following, carbon, ca0, N_CA_BOND_LENGTH, 111.0, module._END_GRID
        )
        for index in np.flatnonzero(cost < cost[chosen]):
            assert self._touching(candidates[index], "N", built, bonded) > 0, (
                f"psi {module._END_GRID[index]:.0f} costs less, touches nothing, was passed over"
            )

    def test_a_last_carbonyl_is_turned_away_from_an_atom_already_there(self) -> None:
        import dodo.construct.ca_backbone as module
        from dodo.validate.clashes import contact_limit

        alone = module.add_backbone_to_rebuilt(_trace_with_bystanders(np.empty((0, 3)))).structure
        last = 59
        carbon, oxygen = _named(alone, last, "C"), _named(alone, last, "O")
        bystander = oxygen + 2.0 * (oxygen - carbon) / np.linalg.norm(oxygen - carbon)
        built = module.add_backbone_to_rebuilt(_trace_with_bystanders(bystander[None, :])).structure
        ca = _named(built, last, "CA")
        new_carbon, new_oxygen = _named(built, last, "C"), _named(built, last, "O")
        assert float(np.linalg.norm(oxygen - bystander)) == pytest.approx(2.0)
        assert contact_limit("O", "C") > 2.0, "the bystander is no longer in contact; test is void"
        # Within three bonds of the carbon: its residue's atoms and the previous carbon; of the
        # oxygen: its own residue's.
        own = {(last, "N"), (last, "CA"), (last, "C"), (last, "O")}
        assert self._touching(new_carbon, "C", built, own | {(last - 1, "C")}) == 0
        assert self._touching(new_oxygen, "O", built, own) == 0
        assert float(np.linalg.norm(new_oxygen - bystander)) >= contact_limit("O", "C")
        assert not np.allclose(new_oxygen, oxygen, atol=0.1)
        assert _bond_angle(_named(built, last, "N"), ca, new_carbon) == pytest.approx(
            111.0, abs=1e-9
        )
        assert float(np.linalg.norm(new_carbon - ca)) == pytest.approx(CA_C_BOND_LENGTH, abs=1e-9)
        assert float(np.linalg.norm(new_oxygen - new_carbon)) == pytest.approx(
            C_O_BOND_LENGTH, abs=1e-9
        )

    def test_a_chain_break_is_not_a_bond(self) -> None:
        """Two chains end to end in the arrays: each end avoids the other, as a stranger.

        Residues either side of a chain break are consecutive in the arrays and not bonded. An
        end that counted bonds by residue index alone would treat the carbonyl across the
        break as its own neighbour and never look at it. MEASURED before ends were chosen
        against what is there: dnmt3a with one residue removed wrote an N 2.65 A from a carbon
        (limit 2.85) at the cut.
        """
        import dodo.construct.ca_backbone as module
        from dodo.structure import Chain, Domain, DomainKind, Span, Structure

        ca, *_ = _truth()
        first, second = ca[:20], ca[20:40]
        # Bring the second chain's start to 3.3 A from the first chain's end: far too close to
        # be ignored, too far to be one residue.
        second = second - second[0] + first[-1] + 3.3 * (first[-1] - first[-2]) / 3.81
        xyz = np.vstack([first, second])
        structure = Structure(
            xyz=xyz,
            atom_name=np.array(["CA"] * 40, dtype="U4"),
            element=np.array(["C"] * 40, dtype="U2"),
            residue_index=np.arange(40, dtype=np.int64),
            residue_name=np.array(["ALA"] * 40, dtype="U3"),
            residue_number=np.arange(1, 41, dtype=np.int64),
            insertion_code=np.array([""] * 40, dtype="U1"),
            b_factor=np.zeros(40),
            occupancy=np.ones(40),
            chain_index=np.repeat(np.arange(2, dtype=np.int64), 20),
            residue_atom_offsets=np.arange(41, dtype=np.int64),
            source="two chains end to end",
        )
        for start in (0, 20):
            chain = Chain(structure=structure, span=Span(start, start + 20), chain_id="A")
            chain.domains = [
                Domain(
                    structure, Span(start, start + 20), DomainKind.IDR, rebuilt=True, placed=True
                )
            ]
            structure.chains.append(chain)
        structure.validate()
        built = module.add_backbone_to_rebuilt(structure).structure
        # Nothing of residue 19 is bonded to anything of residue 20.
        for kind in ("C", "O"):
            own = {(19, "N"), (19, "CA"), (19, "C"), (19, "O")}
            if kind == "C":
                own |= {(18, "C")}
            assert self._touching(_named(built, 19, kind), kind, built, own) == 0
        assert (
            self._touching(
                _named(built, 20, "N"),
                "N",
                built,
                {(20, "N"), (20, "CA"), (20, "C"), (20, "O"), (21, "N")},
            )
            == 0
        )


def test_the_last_unit_is_placed_from_the_angle_at_its_first_residue() -> None:
    """A chain's last unit has no pseudo-dihedral of its own; the angle before it says as much.

    It used to be placed from one mean over every unit ("the trailing marginal"). MEASURED on
    50 held-out frames, unrefined: C of the next-to-last residue 0.68 A from the true one, now
    0.37; on 300 held-out folded domains 0.83 -> 0.21.
    """
    import dodo.construct.ca_backbone as module

    helix = _ideal_helix(10)
    assert int(module._trailing_bins(helix[-3], helix[-2], helix[-1])) == 1  # 91 degrees
    start, end = np.zeros(3), np.array([3.81, 0.0, 0.0])
    for angle, row in (
        (70.0, 0),
        (89.9, 0),
        (90.1, 1),
        (125.0, 4),
        (149.9, 6),
        (150.1, 7),
        (179.0, 7),
    ):
        before = 3.81 * np.array([np.cos(np.radians(angle)), np.sin(np.radians(angle)), 0.0])
        assert int(module._trailing_bins(before, start, end)) == row
    # The helix's last unit is placed like the units before it, to within what a table can do.
    ca, _, c_true, _ = _truth()
    placed = backbone_from_ca(ca)
    assert placed.source[-1] == "trailing"
    assert float(np.linalg.norm(placed.c_xyz[-2] - c_true[-2])) < 0.6


# ---------------------------------------------------------------------------
# What a trace offered, and what was built on it
# ---------------------------------------------------------------------------


class TestTraceDiagnosis:
    """Counts of what the alpha carbons could be, read off a built model.

    A backbone is placed across every link, sound or not, so a report that only says "built"
    cannot tell a protein from a diffusion model's raw output: MEASURED on one such 20-frame
    trajectory, 77% of its links are a spacing no peptide spans and every one was "built".
    These are the numbers that say so, computed from coordinates and nothing else.
    """

    @staticmethod
    def _built(ca: np.ndarray, names: list[str] | None = None, *, mirror: bool = False):
        """One chain of alpha carbons, rebuilt whole; returns the model and its one span."""
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt
        from dodo.structure import Chain, Domain, DomainKind, Span, Structure

        xyz = np.array(ca, dtype=np.float64)
        if mirror:
            xyz[:, 0] *= -1.0
        n = xyz.shape[0]
        structure = Structure(
            xyz=xyz,
            atom_name=np.array(["CA"] * n, dtype="U4"),
            element=np.array(["C"] * n, dtype="U2"),
            residue_index=np.arange(n, dtype=np.int64),
            residue_name=np.array(names or ["ALA"] * n, dtype="U3"),
            residue_number=np.arange(1, n + 1, dtype=np.int64),
            insertion_code=np.array([""] * n, dtype="U1"),
            b_factor=np.zeros(n),
            occupancy=np.ones(n),
            chain_index=np.zeros(n, dtype=np.int64),
            residue_atom_offsets=np.arange(n + 1, dtype=np.int64),
            source="one chain",
        )
        chain = Chain(structure=structure, span=Span(0, n), chain_id="A")
        chain.domains = [Domain(structure, Span(0, n), DomainKind.IDR, rebuilt=True, placed=True)]
        structure.chains.append(chain)
        structure.validate()
        return add_backbone_to_rebuilt(structure).structure, [(0, n)]

    @staticmethod
    def _drawn_to(ca: np.ndarray, link: int, spacing: float) -> np.ndarray:
        """Return ``ca`` with everything after ``link`` slid along it until it spans ``spacing``."""
        out = ca.copy()
        step = out[link + 1] - out[link]
        out[link + 1 :] += step * (spacing / np.linalg.norm(step) - 1.0)
        return out

    def test_a_real_trace_is_all_trans_span_and_nothing_else(self) -> None:
        from dodo.construct.ca_backbone import diagnose_trace

        ca, *_ = _truth()
        model, spans = self._built(ca)
        found = diagnose_trace(model, spans)
        assert (found.n_links, found.n_trans_span) == (59, 59)
        assert (found.n_real_cis, found.n_unspanned, found.n_built_cis) == (0, 0, 0)
        assert found.fraction_trans_span == 1.0 and found.fraction_unspanned == 0.0
        # Interior residues only: the two ends have no second unit to set their angle.
        assert found.n_angles == 58
        assert (found.n_angles_outside, found.n_angles_forced) == (0, 0)
        assert found.n_phi == 58 and found.n_phi_positive == 0
        assert not found.probably_mirrored

    def test_links_are_classed_by_spacing_and_built_cis_is_split(self) -> None:
        """One real-cis link before a proline, one cis only for want of anything else, one gap."""
        from dodo.construct.ca_backbone import diagnose_trace

        ca, *_ = _truth()
        ca = self._drawn_to(ca, 10, 2.98)  # a real cis peptide's spacing
        ca = self._drawn_to(ca, 25, 3.20)  # inside the cis window, where no real peptide is
        ca = self._drawn_to(ca, 40, 4.60)  # further than any peptide reaches
        names = ["ALA"] * 60
        names[11] = "PRO"
        model, spans = self._built(ca, names)
        found = diagnose_trace(model, spans)
        assert found.n_links == 59
        assert (found.n_real_cis, found.n_trans_span, found.n_unspanned) == (1, 56, 2)
        assert found.n_real_cis + found.n_trans_span + found.n_unspanned == found.n_links
        assert (found.n_built_cis, found.n_built_cis_real, found.n_built_cis_fallback) == (2, 1, 1)
        assert found.n_built_cis_before_proline == 1
        assert found.fraction_built_cis_before_proline == 0.5
        assert found.fraction_unspanned == pytest.approx(2 / 59)

    def test_an_angle_the_alpha_carbons_force_is_counted_as_forced(self) -> None:
        """Three alpha carbons nearly in a line: no azimuth gives that residue a sound N-CA-C."""
        from dodo.construct.backbone_refine import n_ca_c_window
        from dodo.construct.ca_backbone import diagnose_trace

        ca, *_ = _truth()
        ca = ca[:30].copy()
        # Swing everything after residue 15 about it until 14-15-16 opens to 175 degrees.
        back = (ca[14] - ca[15]) / np.linalg.norm(ca[14] - ca[15])
        ahead = (ca[16] - ca[15]) / np.linalg.norm(ca[16] - ca[15])
        axis = np.cross(back, ahead)
        axis /= np.linalg.norm(axis)
        turn = np.radians(175.0) - np.arccos(np.clip(np.dot(back, ahead), -1.0, 1.0))
        offset = ca[16:] - ca[15]
        ca[16:] = ca[15] + (
            offset * np.cos(turn)
            + np.cross(axis, offset) * np.sin(turn)
            + axis * (offset @ axis)[:, None] * (1.0 - np.cos(turn))
        )
        assert _bond_angle(ca[14], ca[15], ca[16]) == pytest.approx(175.0, abs=1e-6)
        model, spans = self._built(ca)
        found = diagnose_trace(model, spans)
        built = _bond_angle(_named(model, 15, "N"), ca[15], _named(model, 15, "C"))
        assert built > n_ca_c_window()[1]
        assert found.n_angles_forced == 1
        assert found.n_angles_outside >= 1
        # A residue whose angle is forced is not asked for its phi either.
        assert found.n_phi == found.n_angles - 1

    def test_counts_add_and_empty_fractions_are_zero(self) -> None:
        from dodo.construct.ca_backbone import TraceDiagnosis, diagnose_trace

        ca, *_ = _truth()
        model, spans = self._built(ca)
        one = diagnose_trace(model, spans)
        two = one + one
        assert two.n_links == 118 and two.n_phi == 2 * one.n_phi
        assert two.fraction_trans_span == one.fraction_trans_span
        nothing = TraceDiagnosis()
        assert nothing + one == one
        assert nothing.fraction_unspanned == 0.0 and nothing.fraction_phi_positive == 0.0
        assert nothing.fraction_built_cis_before_proline == 0.0
        assert not nothing.probably_mirrored
        # A segment of one residue has no link, and a span list may be empty.
        assert diagnose_trace(model, []) == nothing
        assert diagnose_trace(model, [(5, 6)]) == nothing

    def test_a_mirrored_protein_is_recognized_and_the_protein_is_not(self) -> None:
        """6kn7's first chain, 375 residues: phi > 0 at 0.6% of its fair residues; mirrored, 32%."""
        from dodo.construct.ca_backbone import MIRROR_PHI_FRACTION, diagnose_trace

        whole = read_structure(FIXTURES / "6kn7.pdb")
        chain = whole.chains[0]
        ca = whole.ca_xyz[chain.span.start : chain.span.stop]
        names = [str(name) for name in whole.residue_name[chain.span.start : chain.span.stop]]
        as_deposited = diagnose_trace(*self._built(ca, names))
        mirrored = diagnose_trace(*self._built(ca, names, mirror=True))
        assert as_deposited.n_phi > 300 and mirrored.n_phi > 300
        assert as_deposited.fraction_phi_positive < 0.02 < MIRROR_PHI_FRACTION
        assert mirrored.fraction_phi_positive > 0.15
        assert not as_deposited.probably_mirrored
        assert mirrored.probably_mirrored
        # The mirror image has the same alpha-carbon distances: the links are no evidence.
        assert mirrored.n_trans_span == as_deposited.n_trans_span == as_deposited.n_links


# ---------------------------------------------------------------------------
# Two-residue regions: one unit, and nothing in the trace to turn it by
# ---------------------------------------------------------------------------


def _pair_beside_a_chain(pair: np.ndarray, others: np.ndarray, *, rebuilt_others: bool):
    """Two alpha carbons as one rebuilt chain, beside a second chain of ``others``."""
    from dodo.structure import Chain, Domain, DomainKind, Span, Structure

    xyz = np.vstack([pair, others])
    n = xyz.shape[0]
    structure = Structure(
        xyz=xyz,
        atom_name=np.array(["CA"] * n, dtype="U4"),
        element=np.array(["C"] * n, dtype="U2"),
        residue_index=np.arange(n, dtype=np.int64),
        residue_name=np.array(["ALA"] * n, dtype="U3"),
        residue_number=np.concatenate([np.arange(1, 3), np.arange(1, n - 1)]).astype(np.int64),
        insertion_code=np.array([""] * n, dtype="U1"),
        b_factor=np.zeros(n),
        occupancy=np.ones(n),
        chain_index=np.concatenate([np.zeros(2), np.ones(n - 2)]).astype(np.int64),
        residue_atom_offsets=np.arange(n + 1, dtype=np.int64),
        source="a pair beside a chain",
    )
    for chain_id, span, rebuilt in (("A", Span(0, 2), True), ("B", Span(2, n), rebuilt_others)):
        chain = Chain(structure=structure, span=span, chain_id=chain_id)
        kind = DomainKind.IDR if rebuilt else DomainKind.FOLDED
        chain.domains = [Domain(structure, span, kind, rebuilt=rebuilt, placed=True)]
        structure.chains.append(chain)
    structure.validate()
    return structure


class TestTwoResidueRegions:
    """A two-residue region's backbone belongs to the structure, not to its coordinate frame.

    Two alpha carbons fix their one peptide unit up to a turn about the line between them. The
    turn used to be taken from the lab Z axis. MEASURED: the same two-residue trace in six
    random orientations, built and turned back, had atoms 0.5 to 3.6 A from where the first
    orientation put them. It is now measured from what is around the pair.
    """

    @staticmethod
    def _pair_and_chain() -> tuple[np.ndarray, np.ndarray]:
        ca, *_ = _truth()
        others = ca[10:22]
        # Two residues 3.81 A apart, lying 6 A off the middle of the other chain.
        centre = others.mean(axis=0)
        off = np.cross(others[6] - others[5], others[7] - others[5])
        off /= np.linalg.norm(off)
        along = (others[6] - others[5]) / np.linalg.norm(others[6] - others[5])
        first = centre + 6.0 * off - 1.905 * along
        return np.array([first, first + 3.81 * along]), others

    @staticmethod
    def _pair_atoms(built) -> np.ndarray:
        return np.array(
            [_named(built, residue, name) for residue in (0, 1) for name in ("N", "CA", "C", "O")]
        )

    @pytest.mark.parametrize("rebuilt_others", [False, True])
    def test_the_backbone_turns_with_the_structure(self, rebuilt_others: bool) -> None:
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        pair, others = self._pair_and_chain()
        reference = self._pair_atoms(
            add_backbone_to_rebuilt(
                _pair_beside_a_chain(pair, others, rebuilt_others=rebuilt_others)
            ).structure
        )
        rng = np.random.default_rng(7)
        for _ in range(6):
            rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            rotation *= np.sign(np.linalg.det(rotation))
            shift = rng.normal(scale=50.0, size=3)
            moved = _pair_beside_a_chain(
                pair @ rotation.T + shift,
                others @ rotation.T + shift,
                rebuilt_others=rebuilt_others,
            )
            atoms = self._pair_atoms(add_backbone_to_rebuilt(moved).structure)
            back = (atoms - shift) @ rotation
            apart = float(np.linalg.norm(back - reference, axis=1).max())
            assert apart < 1e-9, f"the pair's backbone moved {apart:.3f} A with the frame"

    def test_the_unit_is_whole_and_points_its_carbonyl_away(self) -> None:
        """Exact bonds, a planar trans unit, and the oxygen on the far side from the neighbours."""
        from dodo.constants import N_CA_C_ANGLE
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt
        from dodo.validate.clashes import contact_limit

        pair, others = self._pair_and_chain()
        built = add_backbone_to_rebuilt(
            _pair_beside_a_chain(pair, others, rebuilt_others=False)
        ).structure
        n0, ca0, c0, o0, n1, ca1, c1, o1 = self._pair_atoms(built)
        assert float(np.linalg.norm(c0 - ca0)) == pytest.approx(CA_C_BOND_LENGTH, abs=1e-9)
        assert float(np.linalg.norm(n1 - c0)) == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-6)
        assert float(np.linalg.norm(n1 - ca1)) == pytest.approx(N_CA_BOND_LENGTH, abs=1e-9)
        assert abs(abs(_dihedral(ca0, c0, n1, ca1)) - 180.0) < 1e-6
        assert _bond_angle(n0, ca0, c0) == pytest.approx(N_CA_C_ANGLE, abs=1e-9)
        assert _bond_angle(n1, ca1, c1) == pytest.approx(N_CA_C_ANGLE, abs=1e-9)
        middle = 0.5 * (ca0 + ca1)
        toward = others.mean(axis=0) - middle
        assert float(np.dot(o0 - middle, toward)) < 0.0 < float(np.dot(n1 - middle, toward))
        for element, atom in zip("NCONCO", (n0, c0, o0, n1, c1, o1), strict=True):
            nearest = float(np.linalg.norm(others - atom, axis=1).min())
            assert nearest >= contact_limit(element, "C")

    def test_an_isolated_pair_still_gets_a_backbone(self) -> None:
        """Nothing around it to turn by: the fixed rule, and every bond as it should be."""
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        pair, others = self._pair_and_chain()
        far = others + np.array([500.0, 0.0, 0.0])
        built = add_backbone_to_rebuilt(
            _pair_beside_a_chain(pair, far, rebuilt_others=False)
        ).structure
        atoms = self._pair_atoms(built)
        assert np.all(np.isfinite(atoms))
        assert float(np.linalg.norm(atoms[4] - atoms[2])) == pytest.approx(
            C_N_PEPTIDE_BOND_LENGTH, abs=1e-6
        )


# ---------------------------------------------------------------------------
# A unit locked to its other neighbour
# ---------------------------------------------------------------------------


class TestALockedUnit:
    """A contact between adjacent residues that the two units making it cannot clear.

    The clash polish turns the units that PLACE two clashing atoms. MEASURED over 900 default
    rebuilds: three contacts between rebuilt neighbouring residues survived it. Two sit where
    the trace leaves no room (other alpha carbons 3.2-3.4 A away; no arrangement of up to 21
    surrounding units is free of contacts). The third, arf19 at seed 33, is the case below:
    C(i) against O(i+1), 2.33 A where the limit is 2.62, with no azimuths of units i and i+1
    that clear it -- and plenty for units i+1 and i+2, because residue i+2 sits where the
    trace runs nearly straight (156 degrees) and its N-CA-C window ties unit i+1 to unit i+2.

    The coordinates are that spot as the polish found it, cut down to what matters: four
    residues, and the three atoms around them (two alpha carbons and a nitrogen of strands
    passing by) that close off the other ways out.
    """

    CA: ClassVar[list[list[float]]] = [
        [90.458, -116.296, 83.161],
        [90.036, -113.495, 85.709],
        [86.972, -115.210, 87.188],
        [84.510, -116.181, 89.928],
    ]
    N: ClassVar[list[list[float]]] = [
        [90.033, -117.544, 83.784],
        [90.389, -114.729, 85.017],
        [88.257, -114.551, 86.983],
        [85.691, -116.014, 89.090],
    ]
    C: ClassVar[list[list[float]]] = [
        [90.021, -114.964, 83.762],
        [88.672, -114.173, 85.778],
        [85.665, -115.302, 87.967],
        [83.808, -115.234, 90.896],
    ]
    O: ClassVar[list[list[float]]] = [
        [89.361, -114.161, 83.102],
        [88.005, -114.352, 84.760],
        [84.648, -114.739, 87.562],
        [82.800, -115.590, 91.506],
    ]
    AROUND: ClassVar[list[list[float]]] = [
        [87.467, -111.649, 84.395],
        [90.682, -116.800, 87.715],
        [90.463, -115.394, 88.036],
    ]
    AROUND_ELEMENTS: ClassVar[tuple[str, ...]] = ("C", "C", "N")

    @classmethod
    def _state(cls):
        """Return the structure (the chain rebuilt, the three atoms fixed) and its placed atoms."""
        from dodo.structure import Chain, Domain, DomainKind, Span, Structure

        n_all = 4 + len(cls.AROUND)
        structure = Structure(
            xyz=np.array(cls.CA + cls.AROUND),
            atom_name=np.array(["CA"] * n_all, dtype="U4"),
            element=np.array(["C"] * 4 + list(cls.AROUND_ELEMENTS), dtype="U2"),
            residue_index=np.arange(n_all, dtype=np.int64),
            residue_name=np.array(["ALA"] * n_all, dtype="U3"),
            residue_number=np.array([1, 2, 3, 4, 1, 1, 1], dtype=np.int64),
            insertion_code=np.array([""] * n_all, dtype="U1"),
            b_factor=np.zeros(n_all),
            occupancy=np.ones(n_all),
            chain_index=np.array([0, 0, 0, 0, 1, 2, 3], dtype=np.int64),
            residue_atom_offsets=np.arange(n_all + 1, dtype=np.int64),
            source="a locked unit",
        )
        own = Chain(structure=structure, span=Span(0, 4), chain_id="A")
        own.domains = [Domain(structure, Span(0, 4), DomainKind.IDR, rebuilt=True, placed=True)]
        structure.chains.append(own)
        for residue in range(4, n_all):
            other = Chain(structure=structure, span=Span(residue, residue + 1), chain_id="B")
            other.domains = [
                Domain(structure, Span(residue, residue + 1), DomainKind.FOLDED, placed=True)
            ]
            structure.chains.append(other)
        structure.validate()
        placed = {
            residue: {
                "N": np.array(cls.N[residue]),
                "C": np.array(cls.C[residue]),
                "O": np.array(cls.O[residue]),
            }
            for residue in range(4)
        }
        return structure, placed

    @classmethod
    def _contacts(cls, n: np.ndarray, c: np.ndarray, o: np.ndarray) -> np.ndarray:
        """Count contacts for arrays ``(..., 4, 3)`` of N, C and O.

        Within the chain, pairs more than three bonds apart by a walk of the bond graph; and
        every placed atom against the three atoms around it.
        """
        from dodo.validate.clashes import contact_limit

        names = ("N", "CA", "C", "O")
        elements = ("N", "C", "C", "O")
        ca = np.broadcast_to(np.array(cls.CA), n.shape)
        atoms = np.stack([n, ca, c, o], axis=-2).reshape(*n.shape[:-2], 16, 3)
        bonded = np.zeros((16, 16), dtype=np.int64)
        for residue in range(4):
            base = 4 * residue
            pairs = [(base, base + 1), (base + 1, base + 2), (base + 2, base + 3)]
            if residue < 3:
                pairs.append((base + 2, base + 4))
            for first, second in pairs:
                bonded[first, second] = bonded[second, first] = 1
        reached = np.eye(16, dtype=np.int64)
        near = reached > 0
        for _ in range(3):
            reached = (reached @ bonded > 0).astype(np.int64)
            near |= reached > 0
        total = np.zeros(n.shape[:-2])
        for first in range(16):
            for second in range(first + 1, 16):
                if near[first, second]:
                    continue
                limit = contact_limit(elements[first % 4], elements[second % 4])
                gap = np.linalg.norm(atoms[..., first, :] - atoms[..., second, :], axis=-1)
                total += gap < limit
            if names[first % 4] == "CA":
                continue
            for point, element in zip(cls.AROUND, cls.AROUND_ELEMENTS, strict=True):
                gap = np.linalg.norm(atoms[..., first, :] - np.array(point), axis=-1)
                total += gap < contact_limit(elements[first % 4], element)
        return total

    def _free_arrangements(self, first: int) -> tuple[int, int]:
        """Turn units ``first`` and ``first + 1`` through every pair of azimuths, 5 degrees apart.

        Returns how many pairs keep all four N-CA-C angles inside the window, and how many of
        those leave no contact anywhere.
        """
        from dodo.constants import N_CA_C_WINDOW_MAX, N_CA_C_WINDOW_MIN
        from dodo.construct.backbone_refine import (
            _place_oxygen_batch,
            _place_units_batch,
            peptide_unit_geometry,
        )

        ca = np.array(self.CA)
        geometry, _ = peptide_unit_geometry(np.linalg.norm(np.diff(ca, axis=0), axis=1))
        azimuths = np.arange(-180.0, 180.0, 5.0)
        k = azimuths.shape[0]
        n = np.broadcast_to(np.array(self.N), (k, k, 4, 3)).copy()
        c = np.broadcast_to(np.array(self.C), (k, k, 4, 3)).copy()
        o = np.broadcast_to(np.array(self.O), (k, k, 4, 3)).copy()
        for unit, along in ((first, 0), (first + 1, 1)):
            c_grid, n_grid = _place_units_batch(ca[unit], ca[unit + 1], azimuths, geometry[unit])
            o_grid = _place_oxygen_batch(ca[unit], c_grid, n_grid)
            shape = (k, 1, 3) if along == 0 else (1, k, 3)
            c[:, :, unit] = c_grid.reshape(shape)
            o[:, :, unit] = o_grid.reshape(shape)
            n[:, :, unit + 1] = n_grid.reshape(shape)
        to_n, to_c = n - ca, c - ca
        cosine = (to_n * to_c).sum(-1) / (
            np.linalg.norm(to_n, axis=-1) * np.linalg.norm(to_c, axis=-1)
        )
        angle = np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))
        inside = ((angle >= N_CA_C_WINDOW_MIN) & (angle <= N_CA_C_WINDOW_MAX)).all(axis=-1)
        return int(inside.sum()), int((inside & (self._contacts(n, c, o) == 0)).sum())

    def test_the_contact_is_real_and_its_own_two_units_cannot_clear_it(self) -> None:
        """What makes this a lock, shown without the polish: a scan of the azimuths themselves."""
        n, c, o = np.array(self.N), np.array(self.C), np.array(self.O)
        assert float(np.linalg.norm(c[0] - o[1])) == pytest.approx(2.331, abs=0.001)
        assert int(self._contacts(n, c, o)) == 1
        possible, free = self._free_arrangements(0)
        assert possible > 2000 and free == 0
        possible, free = self._free_arrangements(1)
        assert possible > 2000 and free > 300

    def test_the_polish_turns_the_locked_unit_with_its_other_neighbour(self) -> None:
        from dodo.construct.ca_backbone import _polish_coupled_clashes

        structure, placed = self._state()
        ca = structure.ca_xyz
        moves = _polish_coupled_clashes(placed, structure, [(0, 4)])
        n, c, o = (np.array([placed[r][name] for r in range(4)]) for name in ("N", "C", "O"))
        assert moves >= 1
        assert int(self._contacts(n, c, o)) == 0, (
            f"C(0)...O(1) left at {np.linalg.norm(c[0] - o[1]):.3f} A"
        )
        for residue in range(4):
            assert 80.0 <= _bond_angle(n[residue], ca[residue], c[residue]) <= 160.0
        # Units, turned whole: every bond a turned unit holds is still exact.
        for unit in range(3):
            assert float(np.linalg.norm(c[unit] - ca[unit])) == pytest.approx(
                CA_C_BOND_LENGTH, abs=1e-3
            )
            assert float(np.linalg.norm(n[unit + 1] - c[unit])) == pytest.approx(
                C_N_PEPTIDE_BOND_LENGTH, abs=1e-3
            )
        # The ends of the chain are not the polish's to move.
        assert np.array_equal(n[0], np.array(self.N[0]))
        assert np.array_equal(c[3], np.array(self.C[3]))


# ---------------------------------------------------------------------------
# What the pass leaves: the contacts it could not clear, counted as the validator counts them
# ---------------------------------------------------------------------------


def _as_the_validator_reports(model, built: np.ndarray) -> list[tuple]:
    """Every two-atom finding of the validator on ``model`` that touches a ``built`` residue.

    Each as ``(residue, atom, residue, atom, separation, limit)``, from one run of the validator
    over the WHOLE model -- the answer ``leftover_contacts`` has to give without making it.
    """
    from dodo.validate import validate_clashes

    return sorted(
        (
            finding.residue_a,
            finding.atom_name_a,
            finding.residue_b,
            finding.atom_name_b,
            finding.separation,
            finding.limit,
        )
        for finding in validate_clashes(model, max_violations=None).violations
        if finding.atom_b is not None and (built[finding.residue_a] or built[finding.residue_b])
    )


def _as_listed(left) -> list[tuple]:
    return sorted(
        (pair.residue_a, pair.atom_a, pair.residue_b, pair.atom_b, pair.separation, pair.limit)
        for pair in left.listed
    )


def _where(model, built: np.ndarray, first: int, second: int) -> str:
    if not (built[first] and built[second]):
        return "fixed"
    adjacent = abs(first - second) == 1 and model.chain_index[first] == model.chain_index[second]
    return "neighbours" if adjacent else "apart"


def _records(model) -> dict[str, list]:
    """Return a structure as flat per-atom records, to be edited and put back together."""
    residue = model.residue_index
    return {
        "xyz": [point.copy() for point in model.xyz],
        "atom_name": [str(name) for name in model.atom_name],
        "element": [str(element) for element in model.element],
        "residue_name": [str(name) for name in model.residue_name[residue]],
        "residue_number": [int(number) for number in model.residue_number[residue]],
        "chain_id": [model.chains[int(index)].chain_id for index in model.chain_index[residue]],
    }


def _from_records(records: dict[str, list]):
    from dodo.structure import Structure

    return Structure.from_atom_records(
        xyz=np.array(records["xyz"], dtype=np.float64),
        atom_name=records["atom_name"],
        element=records["element"],
        residue_name=records["residue_name"],
        residue_number=records["residue_number"],
        chain_id=records["chain_id"],
        source="edited",
    )


def _add_atom(records: dict[str, list], point, name: str, element: str, residue, chain) -> None:
    kind, number = residue
    for key, value in (
        ("xyz", np.asarray(point, dtype=np.float64)),
        ("atom_name", name),
        ("element", element),
        ("residue_name", kind),
        ("residue_number", number),
        ("chain_id", chain),
    ):
        records[key].append(value)


def _toward(target: np.ndarray, start: np.ndarray, distance: float) -> np.ndarray:
    """Return the point ``distance`` from ``target`` on the way to ``start``."""
    direction = start - target
    return target + distance * direction / np.linalg.norm(direction)


#: The residues of the 60-residue truth frame treated as built in the tests below. The frame
#: is a real backbone with no contact in it, so each test holds exactly what it puts there.
_BUILT = (20, 40)


def _truth_as_built():
    """Return the truth frame as a finished model, and the mask of the residues called built."""
    model = read_structure(TRUTH)
    built = np.zeros(model.n_residues, dtype=bool)
    built[slice(*_BUILT)] = True
    return model, built


class TestWhatThePassLeaves:
    """The pass says which contacts it finished with, and they are the validator's.

    A build could end ok=True holding backbone atoms closer than ``dodo validate`` allows --
    where two strands of alpha carbons pass 3.3 A apart there is nowhere to put them -- and
    nothing in what the pass returned said so. MEASURED over 900 default rebuilds: p300 at
    seeds 22 and 242 each finish with 9 such pairs, and the report was silent on both.
    """

    @pytest.fixture
    def every_contact_listed(self, monkeypatch: pytest.MonkeyPatch) -> None:
        import dodo.construct.ca_backbone as module

        monkeypatch.setattr(module, "LEFTOVER_CONTACTS_LISTED", 10**6)

    @pytest.mark.parametrize(
        ("name", "seed", "any_left"),
        [("arf19", 33, False), ("p300", 22, True), ("p300", 242, True), ("dnmt3a", 0, False)],
    )
    def test_the_count_is_the_validators_on_a_rebuild(
        self, name: str, seed: int, any_left: bool, every_contact_listed: None
    ) -> None:
        """Three rebuilds that were known to end in a contact, and one that never did.

        arf19 at seed 33 has had none since the polish learned to turn a locked unit; the two
        p300 seeds are forced by their alpha carbons and still have theirs.
        """
        import dodo
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt, leftover_contacts
        from dodo.validate import validate_clashes

        before = dodo.rebuild(
            FIXTURES / f"{name}.pdb", seed=seed, backbone=False, progress=False
        ).models[0]
        result = add_backbone_to_rebuilt(before)
        model, left = result.structure, result.contacts
        assert result.unbuilt == ()
        built = np.zeros(model.n_residues, dtype=bool)
        for start, stop in _generated(model):
            built[start:stop] = True

        # The validator's findings DODO is answerable for, on the model the pass returned.
        answerable = validate_clashes(model, max_violations=None).of_provenance("rebuilt")
        assert left.count == len(answerable)
        expected = _as_the_validator_reports(model, built)
        assert _as_listed(left) == expected
        assert left.count == len(expected)
        assert bool(left) is any_left and (left.count > 0) is any_left

        counted = [_where(model, built, a, b) for a, _, b, _, _, _ in expected]
        assert left.between_neighbours == counted.count("neighbours")
        assert left.between_others == counted.count("apart")
        assert left.against_fixed == counted.count("fixed")
        assert {pair.where for pair in left.listed} <= {"neighbours", "apart", "fixed"}
        for pair in left.listed:
            assert pair.where == _where(model, built, pair.residue_a, pair.residue_b)
        if any_left:
            assert left.closest is not None
            assert left.closest.separation == min(row[4] for row in expected)
            assert left.closest in left.listed
        else:
            assert left.closest is None and left.listed == ()
        # The pass searches the index it already holds over its input; searched without one,
        # the same model gives the same answer.
        assert leftover_contacts(model, built) == left

    def test_it_is_the_model_a_rebuild_writes(self) -> None:
        """p300, seed 22, through ``rebuild`` itself: what ``dodo validate`` then says of it."""
        import dodo
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt
        from dodo.validate import validate_clashes

        path = FIXTURES / "p300.pdb"
        written = dodo.rebuild(path, seed=22, progress=False).models[0]
        before = dodo.rebuild(path, seed=22, backbone=False, progress=False).models[0]
        result = add_backbone_to_rebuilt(before)
        assert np.array_equal(result.structure.xyz, written.xyz)
        said = validate_clashes(written, max_violations=None).of_provenance("rebuilt")
        assert result.contacts.count == len(said) >= 1

    def test_counting_moves_nothing(self, dnmt3a_before_backbone) -> None:
        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        counted = add_backbone_to_rebuilt(dnmt3a_before_backbone)
        uncounted = add_backbone_to_rebuilt(dnmt3a_before_backbone, contacts=False)
        assert uncounted.contacts is None and counted.contacts is not None
        assert np.array_equal(counted.structure.xyz, uncounted.structure.xyz)
        assert np.array_equal(counted.structure.atom_name, uncounted.structure.atom_name)
        assert counted.strained_seams == uncounted.strained_seams

    def test_the_input_is_indexed_once(
        self, dnmt3a_before_backbone, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The seams, the polish and this count search one index over the input's atoms.

        The polish used to build its own over the same atoms the seams had already indexed.
        """
        import scipy.spatial

        from dodo.construct.ca_backbone import add_backbone_to_rebuilt

        structure = dnmt3a_before_backbone
        real = scipy.spatial.cKDTree
        over_the_input = []

        def counting(data, *args, **kwargs):
            if np.shape(data) == structure.xyz.shape and np.array_equal(data, structure.xyz):
                over_the_input.append(1)
            return real(data, *args, **kwargs)

        monkeypatch.setattr(scipy.spatial, "cKDTree", counting)
        add_backbone_to_rebuilt(structure)
        assert len(over_the_input) == 1

    def test_the_polish_gives_the_same_answer_on_an_index_it_is_handed(self) -> None:
        from scipy.spatial import cKDTree

        from dodo.construct.ca_backbone import _polish_coupled_clashes

        structure, own = TestALockedUnit._state()
        _, handed = TestALockedUnit._state()
        generated = _generated(structure)
        moves = _polish_coupled_clashes(own, structure, generated)
        assert moves >= 1
        assert moves == _polish_coupled_clashes(
            handed, structure, generated, fixed_index=cKDTree(structure.xyz)
        )
        for residue in own:
            for atom in ("N", "C", "O"):
                assert np.array_equal(own[residue][atom], handed[residue][atom])

    def test_a_model_with_no_contact_has_none(self) -> None:
        from dodo.construct.ca_backbone import LeftoverContacts, leftover_contacts

        model, built = _truth_as_built()
        assert _as_the_validator_reports(model, built) == []
        left = leftover_contacts(model, built)
        assert left == LeftoverContacts()
        assert not left and left.count == 0 and left.closest is None and left.listed == ()
        assert leftover_contacts(model, np.zeros(model.n_residues, dtype=bool)) == left

    def _three_contacts(self):
        """Return the truth frame with one contact of each kind put into it.

        Between neighbours, between two residues further apart, and against a residue that was
        not built.
        """
        model, built = _truth_as_built()
        records = _records(model)

        def atom(residue: int, name: str) -> int:
            block = model.atom_slice_for_residues(residue, residue + 1)
            return block.start + list(model.atom_name[block]).index(name)

        def move(residue: int, name: str, onto: tuple[int, str], distance: float) -> None:
            target = model.xyz[atom(*onto)]
            records["xyz"][atom(residue, name)] = _toward(
                target, model.xyz[atom(residue, name)], distance
            )

        move(26, "O", (25, "C"), 2.30)  # four bonds apart; the limit is 2.62
        move(22, "O", (35, "O"), 2.00)  # the limit is 2.14
        move(5, "O", (30, "N"), 1.90)  # residue 5 is not built; the limit is 2.17
        return _from_records(records), built

    def test_each_contact_is_classed_by_where_it_is(self, every_contact_listed: None) -> None:
        from dodo.construct.ca_backbone import leftover_contacts

        model, built = self._three_contacts()
        left = leftover_contacts(model, built)
        assert _as_listed(left) == _as_the_validator_reports(model, built)
        by_pair = {(p.residue_a, p.atom_a, p.residue_b, p.atom_b): p for p in left.listed}
        assert by_pair[25, "C", 26, "O"].where == "neighbours"
        assert by_pair[25, "C", 26, "O"].separation == pytest.approx(2.30)
        assert by_pair[25, "C", 26, "O"].limit == pytest.approx(2.62)
        assert by_pair[22, "O", 35, "O"].where == "apart"
        assert by_pair[5, "O", 30, "N"].where == "fixed"
        assert by_pair[5, "O", 30, "N"].overlap == pytest.approx(2.17 - 1.90)
        counted = [pair.where for pair in left.listed]
        assert left.between_neighbours == counted.count("neighbours") >= 1
        assert left.between_others == counted.count("apart") >= 1
        assert left.against_fixed == counted.count("fixed") >= 1
        assert left.count == len(counted)
        assert left.closest == min(left.listed, key=lambda pair: pair.separation)

    def test_the_list_is_capped_and_the_count_is_not(self, monkeypatch: pytest.MonkeyPatch) -> None:
        import dodo.construct.ca_backbone as module

        model, built = self._three_contacts()
        expected = _as_the_validator_reports(model, built)
        assert len(expected) > 2
        monkeypatch.setattr(module, "LEFTOVER_CONTACTS_LISTED", 2)
        left = module.leftover_contacts(model, built)
        assert left.count == len(expected) and len(left.listed) == 2
        deepest = sorted((limit - separation for *_, separation, limit in expected), reverse=True)
        assert [pair.overlap for pair in left.listed] == pytest.approx(deepest[:2])
        assert left.closest is not None
        assert left.closest.separation == min(row[4] for row in expected)

    def test_two_tallies_add(self, every_contact_listed: None) -> None:
        from dodo.construct.ca_backbone import LeftoverContacts, leftover_contacts

        first = leftover_contacts(*self._three_contacts())
        clean = leftover_contacts(*_truth_as_built())
        both = first + first
        assert both.count == 2 * first.count
        assert both.between_neighbours == 2 * first.between_neighbours
        assert both.between_others == 2 * first.between_others
        assert both.against_fixed == 2 * first.against_fixed
        assert both.closest == first.closest
        assert first + clean == first == clean + first
        assert sum([first, clean, first], LeftoverContacts()) == both
        overlaps = [pair.overlap for pair in both.listed]
        assert overlaps == sorted(overlaps, reverse=True)

    def test_a_junction_stretched_but_still_drawn_is_not_a_contact(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """C-N at 2.5 A between residues numbered consecutively: strained, and still a bond.

        The validator counts three bonds along it, so the alpha carbon and the nitrogen either
        side are not a contact at 2.4 A. The search here does not decide that -- a junction past
        the bonding cutoff is the validator's to judge -- so it has to ask.
        """
        import dodo.validate.clashes as clashes
        from dodo.construct.ca_backbone import leftover_contacts

        model, built = _truth_as_built()
        carbon = model.xyz[model.atom_slice_for_residues(29, 30)][2]
        nitrogen = model.xyz[model.atom_slice_for_residues(30, 31)][0]
        assert np.linalg.norm(nitrogen - carbon) == pytest.approx(1.33, abs=0.03)
        records = _records(model)
        shift = 1.2 * (nitrogen - carbon) / np.linalg.norm(nitrogen - carbon)
        for index in range(model.atom_slice_for_residues(30, 31).start, model.n_atoms):
            records["xyz"][index] = records["xyz"][index] + shift
        stretched = _from_records(records)

        asked: list[int] = []
        real = clashes.validate_clashes

        def spy(structure, **kwargs):
            asked.append(structure.n_residues)
            return real(structure, **kwargs)

        monkeypatch.setattr(clashes, "validate_clashes", spy)
        left = leftover_contacts(stretched, built)
        # Asked once: about residues 29 and 30 and a neighbour either side.
        assert asked == [4]
        monkeypatch.setattr(clashes, "validate_clashes", real)
        assert _as_listed(left) == _as_the_validator_reports(stretched, built) == []

    def test_the_same_junction_across_a_numbering_gap_is_one(
        self, every_contact_listed: None
    ) -> None:
        """Renumber past the stretched junction and nothing says the two residues are bonded."""
        from dodo.construct.ca_backbone import leftover_contacts

        model, built = _truth_as_built()
        carbon = model.xyz[model.atom_slice_for_residues(29, 30)][2]
        nitrogen = model.xyz[model.atom_slice_for_residues(30, 31)][0]
        records = _records(model)
        shift = 1.2 * (nitrogen - carbon) / np.linalg.norm(nitrogen - carbon)
        for index in range(model.atom_slice_for_residues(30, 31).start, model.n_atoms):
            records["xyz"][index] = records["xyz"][index] + shift
            records["residue_number"][index] += 5
        gapped = _from_records(records)
        left = leftover_contacts(gapped, built)
        expected = _as_the_validator_reports(gapped, built)
        assert _as_listed(left) == expected
        pairs = {(p.residue_a, p.atom_a, p.residue_b, p.atom_b): p for p in left.listed}
        assert pairs[29, "C", 30, "N"].separation == pytest.approx(2.53, abs=0.03)
        assert pairs[29, "C", 30, "N"].where == "neighbours"
        assert left.between_neighbours == left.count == len(expected) >= 1

    def test_a_residue_left_as_an_alpha_carbon(self, every_contact_listed: None) -> None:
        """Judged as the validator judges one: 3.2 A from anything, but not from its neighbours."""
        from dodo.constants import CA_CLASH_DISTANCE
        from dodo.construct.ca_backbone import leftover_contacts

        model, _ = _truth_as_built()
        records = _records(model)
        # Residue 40, the first after the built stretch, loses everything but its alpha carbon:
        # C(39) is 2.4 A from it, and that is its bonded neighbour.
        block = model.atom_slice_for_residues(40, 41)
        drop = [index for index in range(block.start, block.stop) if model.atom_name[index] != "CA"]
        for key in records:
            records[key] = [value for index, value in enumerate(records[key]) if index not in drop]
        # And a lone alpha carbon of another chain, 3.0 A from the alpha carbon of residue 30.
        alpha = model.xyz[model.atom_slice_for_residues(30, 31)][1]
        away = alpha - model.xyz.mean(axis=0)
        _add_atom(records, alpha + 3.0 * away / np.linalg.norm(away), "CA", "C", ("ALA", 1), "B")
        edited = _from_records(records)
        mask = np.zeros(edited.n_residues, dtype=bool)
        mask[slice(*_BUILT)] = True

        left = leftover_contacts(edited, mask)
        expected = _as_the_validator_reports(edited, mask)
        assert _as_listed(left) == expected
        pairs = {(p.residue_a, p.atom_a, p.residue_b, p.atom_b): p for p in left.listed}
        lone = pairs[30, "CA", 60, "CA"]
        assert lone.separation == pytest.approx(3.0)
        assert lone.limit == CA_CLASH_DISTANCE and lone.where == "fixed"
        assert not any(40 in (p.residue_a, p.residue_b) for p in left.listed)
        assert left.against_fixed == left.count

    def test_hydrogens_and_atoms_without_a_position_are_passed_over(self) -> None:
        from dodo.construct.ca_backbone import leftover_contacts

        model, built = _truth_as_built()
        records = _records(model)
        nitrogen = model.atom_slice_for_residues(30, 31).start
        oxygen = model.atom_slice_for_residues(31, 32).start + 3
        assert (model.atom_name[nitrogen], model.atom_name[oxygen]) == ("N", "O")
        # A hydrogen 1.0 A from a built nitrogen, in its own residue, and an oxygen nowhere.
        for key, value in (
            ("xyz", model.xyz[nitrogen] + np.array([0.0, 0.0, 1.0])),
            ("atom_name", "H"),
            ("element", "H"),
            ("residue_name", records["residue_name"][nitrogen]),
            ("residue_number", records["residue_number"][nitrogen]),
            ("chain_id", records["chain_id"][nitrogen]),
        ):
            records[key].insert(nitrogen + 1, value)
        records["xyz"][oxygen + 1] = np.array([np.nan, 0.0, 0.0])
        edited = _from_records(records)
        assert edited.n_residues == model.n_residues
        left = leftover_contacts(edited, built)
        assert _as_listed(left) == _as_the_validator_reports(edited, built) == []

    def test_a_residue_type_the_validator_has_no_table_for(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Its bonds are the validator's to find, by distance; nothing is assumed about them."""
        import dodo.validate.clashes as clashes
        from dodo.construct.ca_backbone import leftover_contacts

        model, built = _truth_as_built()
        records = _records(model)
        block = model.atom_slice_for_residues(30, 31)
        for index in range(block.start, block.stop):
            records["residue_name"][index] = "UNK"
        edited = _from_records(records)

        asked: list[int] = []
        real = clashes.validate_clashes

        def spy(structure, **kwargs):
            asked.append(structure.n_residues)
            return real(structure, **kwargs)

        monkeypatch.setattr(clashes, "validate_clashes", spy)
        left = leftover_contacts(edited, built)
        # Asked once: about residue 30, the two it joins on to, and a neighbour either side.
        assert asked == [5]
        monkeypatch.setattr(clashes, "validate_clashes", real)
        assert _as_listed(left) == _as_the_validator_reports(edited, built) == []

    def test_two_cysteines_bridged_through_a_third_go_to_the_whole_model(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The one exemption a cut-out piece could lose: a disulfide through a third residue.

        Two built cysteines with their sulfurs 2.9 A apart (the limit is 3.0), each within a
        disulfide's reach of the sulfur of a third residue four along that is not built -- and
        is written as a hydrogen, so that no pair with it is ever a suspect. The validator
        draws both bridges by name and counts two bonds between the built pair. Cut down to
        the two residues and their neighbours, the third is gone and the pair is a contact.
        """
        import dodo.validate.clashes as clashes
        from dodo.construct.ca_backbone import leftover_contacts

        model, _ = _truth_as_built()
        records = _records(model)
        far = model.xyz.max(axis=0) + 40.0
        filler = model.xyz[model.atom_slice_for_residues(0, 1)] - model.xyz[0]

        def cysteine(chain: str, sulfur, away, element: str = "S") -> None:
            """Add a CYS with its sulfur at ``sulfur`` and the rest of it off toward ``away``."""
            sulfur = far + np.asarray(sulfur, dtype=np.float64)
            away = np.asarray(away, dtype=np.float64)
            lift = np.array([0.0, 0.0, 1.0])
            _add_atom(records, sulfur + 2.8 * away + lift, "CA", "C", ("CYS", 1), chain)
            _add_atom(records, sulfur + 1.8 * away, "CB", "C", ("CYS", 1), chain)
            _add_atom(records, sulfur, "SG", element, ("CYS", 1), chain)

        def bystander(chain: str, offset: float) -> None:
            for point, name in zip(filler, ("N", "CA", "C", "O"), strict=True):
                _add_atom(
                    records, far + point + [offset, 60.0, 0.0], name, name[0], ("GLY", 1), chain
                )

        cysteine("B", [0.0, 0.0, 0.0], [-1.0, 0.0, 0.0])
        bystander("C", 0.0)
        bystander("D", 20.0)
        cysteine("E", [1.45, -1.5, 0.0], [0.0, -1.0, 0.0], element="H")
        bystander("F", 40.0)
        bystander("G", 60.0)
        cysteine("H", [2.9, 0.0, 0.0], [1.0, 0.0, 0.0])
        edited = _from_records(records)
        mask = np.zeros(edited.n_residues, dtype=bool)
        mask[[60, 66]] = True

        asked: list[int] = []
        real = clashes.validate_clashes

        def spy(structure, **kwargs):
            asked.append(structure.n_residues)
            return real(structure, **kwargs)

        monkeypatch.setattr(clashes, "validate_clashes", spy)
        left = leftover_contacts(edited, mask)
        assert asked == [edited.n_residues]
        monkeypatch.setattr(clashes, "validate_clashes", real)
        assert _as_listed(left) == _as_the_validator_reports(edited, mask) == []
        # The piece alone would have said otherwise.
        piece = edited.select_residues(np.isin(np.arange(edited.n_residues), [59, 60, 61, 65, 66]))
        assert [
            (finding.atom_name_a, finding.atom_name_b)
            for finding in real(piece, max_violations=None).violations
        ] == [("SG", "SG")]

    def test_the_mask_must_fit_the_model(self) -> None:
        from dodo.construct.ca_backbone import leftover_contacts

        model, _ = _truth_as_built()
        with pytest.raises(GeometryError, match="one flag per residue"):
            leftover_contacts(model, np.ones(model.n_residues + 1, dtype=bool))
