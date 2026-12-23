"""Tests for building backbones on alpha-carbon-only models and trajectories.

Three kinds of evidence, each from a different fixture:

* **The module adds nothing of its own to placement.** On a single-chain CA trace its output is
  bit-identical to :func:`~dodo.construct.ca_backbone.add_backbone_to_rebuilt` called on the same
  structure marked up by hand. The wiring is the whole contribution, so that is what is pinned.
* **Accuracy against real atoms.** ``idr_frame_backbone.pdb`` is 60 residues of an all-atom IDR
  simulation frame; stripped to alpha carbons and rebuilt, the placed N, C and O are compared with
  the ones thrown away, under the same bounds ``test_ca_backbone.py`` uses.
* **Real inputs.** ``synuclein_ca.pdb`` + ``synuclein_ca_20frames.xtc`` are STARLING output --
  a diffusion model whose virtual bonds are not regularised (0.26 to 8.46 A across these frames)
  -- and ``6kn7.pdb`` is a 29-chain cryo-EM assembly. Neither is tidy, which is the point.

Synthetic traces are ideal alpha-helices (radius 2.3 A, rise 1.5 A, 100 degrees per residue, so
consecutive alpha carbons sit 3.83 A apart), because a straight line has no peptide plane.
"""

from __future__ import annotations

import math
import os
from pathlib import Path
from typing import ClassVar

import numpy as np
import pytest

from dodo.cli import _DEFAULT_BREAK_DISTANCE, main
from dodo.constants import (
    C_N_PEPTIDE_BOND_LENGTH,
    C_O_BOND_LENGTH,
    CA_C_BOND_LENGTH,
    CA_CA_BOND_LENGTH,
    N_CA_BOND_LENGTH,
)
from dodo.construct.ca_backbone import add_backbone_to_rebuilt
from dodo.construct.ca_trace import (
    DEFAULT_BREAK_DISTANCE,
    PEPTIDE_REACH,
    SHORTEST_PEPTIDE_CA_CA,
    CATraceReport,
    _short_id,
    backbone_for_trace,
    prepare_ca_trace,
    rebuild_backbone,
)
from dodo.exceptions import (
    BuildError,
    GeometryError,
    InvalidParameterError,
    StructureFileError,
)
from dodo.io import read_structure, write_pdb, write_structure
from dodo.io.write import _MAX_BONDED_CA_CA_DISTANCE
from dodo.structure import Domain, DomainKind, Span, Structure

FIXTURES = Path(__file__).resolve().parents[1] / "data" / "structures"
SYNUCLEIN = FIXTURES / "synuclein_ca.pdb"
SYNUCLEIN_XTC = FIXTURES / "synuclein_ca_20frames.xtc"
IDR_TRUTH = FIXTURES / "idr_frame_backbone.pdb"
DNMT3A = FIXTURES / "dnmt3a.pdb"
ASSEMBLY = FIXTURES / "6kn7.pdb"


# ---------------------------------------------------------------------------
# Synthetic traces
# ---------------------------------------------------------------------------


def _phantom_globule(n: int, radius: float, seed: int) -> np.ndarray:
    """Return a 3.81 A random walk confined to a sphere, with no excluded volume.

    Sound virtual bonds, alpha carbons through one another: what a diffusion model's raw output
    or an ideal-chain ensemble looks like. ``RandomState``, whose stream is frozen.
    """
    rng = np.random.RandomState(seed)
    xyz = np.zeros((n, 3))
    for i in range(1, n):
        while True:
            step = rng.normal(size=3)
            step *= 3.81 / np.linalg.norm(step)
            if np.linalg.norm(xyz[i - 1] + step) <= radius:
                xyz[i] = xyz[i - 1] + step
                break
    return xyz


def _helix(n: int, *, offset: tuple[float, float, float] = (0.0, 0.0, 0.0)) -> np.ndarray:
    """Alpha carbons of an ideal helix, ``(n, 3)``."""
    index = np.arange(n)
    angle = np.radians(100.0) * index
    xyz = np.stack([2.3 * np.cos(angle), 2.3 * np.sin(angle), 1.5 * index], axis=1)
    return xyz + np.asarray(offset, dtype=np.float64)


def _ca_structure(
    chains: list[tuple[str, list[int], np.ndarray]],
    *,
    insertion_codes: list[list[str]] | None = None,
    b_factors: list[list[float]] | None = None,
    source: str = "synthetic",
) -> Structure:
    """One alpha carbon per residue, ALA throughout, from ``(chain_id, numbers, xyz)`` runs."""
    xyz, names, elements, residue_names, numbers, chain_ids, icodes, b_values = (
        [],
        [],
        [],
        [],
        [],
        [],
        [],
        [],
    )
    for run, (chain_id, residue_numbers, coords) in enumerate(chains):
        assert len(residue_numbers) == coords.shape[0]
        for position, (number, point) in enumerate(zip(residue_numbers, coords, strict=True)):
            xyz.append(point)
            names.append("CA")
            elements.append("C")
            residue_names.append("ALA")
            numbers.append(number)
            chain_ids.append(chain_id)
            icodes.append(insertion_codes[run][position] if insertion_codes else "")
            b_values.append(b_factors[run][position] if b_factors else 0.0)
    return Structure.from_atom_records(
        xyz=np.asarray(xyz, dtype=np.float64),
        atom_name=names,
        element=elements,
        residue_name=residue_names,
        residue_number=numbers,
        chain_id=chain_ids,
        insertion_code=icodes,
        b_factor=b_values,
        source=source,
    )


def _atoms(structure: Structure, name: str) -> np.ndarray:
    return structure.xyz[structure.atom_name == name]


def _atom_of(structure: Structure, residue: int, name: str) -> np.ndarray:
    atoms = structure.atom_slice_for_residues(residue, residue + 1)
    names = structure.atom_name[atoms]
    return structure.xyz[atoms][names == name][0]


def _counts(structure: Structure) -> dict[str, int]:
    names, counts = np.unique(structure.atom_name, return_counts=True)
    return dict(zip(names.tolist(), counts.tolist(), strict=True))


def _ca_only_file(structure: Structure, path: Path) -> Path:
    write_pdb(structure, path, ca_only=True)
    return path


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------


class TestConstants:
    def test_break_distance_is_the_writers_conect_margin(self) -> None:
        """A segment built here is exactly a run the PDB writer draws as connected."""
        assert math.isclose(DEFAULT_BREAK_DISTANCE, _MAX_BONDED_CA_CA_DISTANCE)

    def test_cli_duplicate_matches_the_constant(self) -> None:
        assert math.isclose(_DEFAULT_BREAK_DISTANCE, DEFAULT_BREAK_DISTANCE, abs_tol=1e-6)

    def test_peptide_reach_brackets_the_virtual_bond(self) -> None:
        """A real peptide spans 2.77 A cis to 4.31 A fully extended; 3.81 A sits between."""
        assert math.isclose(PEPTIDE_REACH, 4.312, abs_tol=0.0005)
        assert math.isclose(SHORTEST_PEPTIDE_CA_CA, 2.771, abs_tol=0.005)
        assert SHORTEST_PEPTIDE_CA_CA < CA_CA_BOND_LENGTH < PEPTIDE_REACH

    def test_short_ids_are_unique_and_fit_the_column(self) -> None:
        ids = {_short_id(i) for i in range(50_000)}
        assert len(ids) == 50_000
        assert all(len(text) <= 4 for text in ids)


# ---------------------------------------------------------------------------
# prepare_ca_trace
# ---------------------------------------------------------------------------


class TestPrepare:
    def test_reduces_an_all_atom_structure_to_one_alpha_carbon_per_residue(self) -> None:
        structure = read_structure(DNMT3A)
        trace = prepare_ca_trace(structure)
        assert trace.reference.n_atoms == structure.n_residues
        assert set(trace.reference.atom_name.tolist()) == {"CA"}
        assert trace.n_dropped_atoms == structure.n_atoms - structure.n_residues
        assert np.array_equal(trace.input_atom_indices, structure.ca_indices)
        assert np.array_equal(trace.reference.xyz, structure.ca_xyz)
        assert any("discarded" in note for note in trace.notes)
        assert trace.dropped_residues == ()
        assert trace.n_frames == 1

    def test_residues_without_an_alpha_carbon_are_dropped_and_named(self) -> None:
        helix = _helix(5)
        records = {
            "xyz": np.vstack([[[-3.0, 0.0, -2.0], [-3.5, 1.0, -2.0]], helix, [[0.0, 0.0, 9.0]]]),
            "atom_name": ["C", "O", *["CA"] * 5, "N"],
            "element": ["C", "O", *["C"] * 5, "N"],
            "residue_name": ["ACE", "ACE", *["ALA"] * 5, "NME"],
            "residue_number": [0, 0, 1, 2, 3, 4, 5, 6],
            "chain_id": ["A"] * 8,
        }
        structure = Structure.from_atom_records(**records, source="capped")
        trace = prepare_ca_trace(structure)
        assert trace.dropped_residues == ("A:ACE0", "A:NME6")
        assert trace.n_residues == 5
        assert trace.n_dropped_atoms == 3  # the caps' three atoms; every kept atom is a CA
        assert trace.input_atom_indices.tolist() == [2, 3, 4, 5, 6]
        assert len(trace.segments) == 1
        assert trace.segments[0].first_residue == "1"
        assert trace.segments[0].last_residue == "5"
        assert any("no alpha carbon" in note for note in trace.notes)

    def test_a_structure_with_no_alpha_carbon_at_all_is_refused(self) -> None:
        structure = Structure.from_atom_records(
            xyz=np.zeros((2, 3)),
            atom_name=["N", "C"],
            element=["N", "C"],
            residue_name=["GLY", "GLY"],
            residue_number=[1, 2],
            chain_id=["A", "A"],
        )
        with pytest.raises(BuildError, match="no trace"):
            prepare_ca_trace(structure)

    def test_a_numbering_gap_splits_the_chain(self) -> None:
        numbers = [*range(1, 16), *range(20, 35)]
        structure = _ca_structure([("A", numbers, _helix(30))])
        trace = prepare_ca_trace(structure)
        assert [(s.first_residue, s.last_residue) for s in trace.segments] == [
            ("1", "15"),
            ("20", "34"),
        ]
        assert any("not numbered consecutively" in note for note in trace.notes)
        relaxed = prepare_ca_trace(structure, ignore_numbering=True)
        assert len(relaxed.segments) == 1

    def test_insertion_codes_count_as_consecutive(self) -> None:
        """10, 10A, 11 is one polymer, as the validator also reads it."""
        structure = _ca_structure(
            [("A", [9, 10, 10, 11], _helix(4))], insertion_codes=[["", "", "A", ""]]
        )
        trace = prepare_ca_trace(structure)
        assert len(trace.segments) == 1
        assert trace.segments[0].last_residue == "11"

    def test_a_distance_gap_splits_the_chain(self) -> None:
        xyz = _helix(30)
        xyz[15:] += np.array([12.0, 0.0, 0.0])
        structure = _ca_structure([("A", list(range(1, 31)), xyz)])
        trace = prepare_ca_trace(structure)
        assert [(s.start, s.stop) for s in trace.segments] == [(0, 15), (15, 30)]
        assert any("apart" in note for note in trace.notes)
        assert len(prepare_ca_trace(structure, break_distance=None).segments) == 1
        assert len(prepare_ca_trace(structure, break_distance=20.0).segments) == 1

    def test_a_gap_must_hold_in_every_frame_to_count(self) -> None:
        """A transient stretch in one frame does not cut the chain; a persistent one does."""
        base = _helix(30)
        stretched = base.copy()
        stretched[15:] += np.array([12.0, 0.0, 0.0])
        structure = _ca_structure([("A", list(range(1, 31)), base)])
        transient = prepare_ca_trace(structure, frames=np.stack([stretched, base, base]))
        assert len(transient.segments) == 1
        persistent = prepare_ca_trace(structure, frames=np.stack([stretched, stretched, stretched]))
        assert len(persistent.segments) == 2
        assert "in every frame" in " ".join(persistent.notes)

    @pytest.mark.parametrize("bad", [0.0, -1.0, float("nan"), float("inf")])
    def test_break_distance_must_be_positive_and_finite(self, bad: float) -> None:
        structure = _ca_structure([("A", list(range(1, 6)), _helix(5))])
        with pytest.raises(InvalidParameterError, match="break_distance"):
            prepare_ca_trace(structure, break_distance=bad)

    def test_frames_over_every_input_atom_are_reduced_to_the_alpha_carbons(self) -> None:
        structure = read_structure(DNMT3A)
        frames = np.stack([structure.xyz, structure.xyz + 1.0])
        trace = prepare_ca_trace(structure, frames=frames)
        assert trace.ca_frames is not None
        assert trace.ca_frames.shape == (2, structure.n_residues, 3)
        assert np.array_equal(trace.ca_frames[0], structure.ca_xyz)
        assert np.array_equal(trace.ca_frames[1], structure.ca_xyz + 1.0)
        assert trace.n_frames == 2

    def test_frames_already_over_alpha_carbons_are_taken_in_residue_order(self) -> None:
        structure = read_structure(DNMT3A)
        frames = np.stack([structure.ca_xyz, structure.ca_xyz - 2.0])
        trace = prepare_ca_trace(structure, frames=frames)
        assert trace.ca_frames is not None
        assert np.array_equal(trace.ca_frames, frames)
        assert any("taken as the alpha carbons" in note for note in trace.notes)

    def test_a_single_frame_may_be_two_dimensional(self) -> None:
        structure = _ca_structure([("A", list(range(1, 6)), _helix(5))])
        trace = prepare_ca_trace(structure, frames=_helix(5) + 3.0)
        assert trace.n_frames == 1
        assert np.array_equal(trace.ca_xyz(0), _helix(5) + 3.0)

    def test_frames_with_an_unmatched_atom_count_are_refused_with_both_counts(self) -> None:
        structure = read_structure(DNMT3A)
        with pytest.raises(StructureFileError, match=r"17 atoms per frame.*7146 atoms.*912"):
            prepare_ca_trace(structure, frames=np.zeros((1, 17, 3)))

    def test_non_finite_frames_are_refused(self) -> None:
        structure = _ca_structure([("A", list(range(1, 6)), _helix(5))])
        frames = np.zeros((1, 5, 3))
        frames[0, 2, 0] = np.nan
        with pytest.raises(GeometryError, match="non-finite"):
            prepare_ca_trace(structure, frames=frames)
        with pytest.raises(GeometryError, match="shaped"):
            prepare_ca_trace(structure, frames=np.zeros((1, 5)))

    def test_the_segmented_structure_is_one_polymer_per_segment(self) -> None:
        numbers = [*range(1, 11), 12, *range(14, 21)]
        structure = _ca_structure([("A", numbers, _helix(18)), ("B", list(range(1, 8)), _helix(7))])
        trace = prepare_ca_trace(structure)
        assert [(s.chain_id, s.n_residues, s.built) for s in trace.segments] == [
            ("A", 10, True),
            ("A", 1, False),
            ("A", 7, True),
            ("B", 7, True),
        ]
        segmented = trace.segmented
        assert len(segmented.chains) == 4
        assert len({chain.chain_id for chain in segmented.chains}) == 4
        assert np.array_equal(segmented.ca_indices, np.arange(segmented.n_residues))
        for chain, segment in zip(segmented.chains, trace.segments, strict=True):
            assert len(chain.domains) == 1
            domain = chain.domains[0]
            assert domain.kind is DomainKind.IDR
            assert domain.rebuilt is segment.built
            assert domain.placed
            assert (domain.span.start, domain.span.stop) == (segment.start, segment.stop)
        # The reference keeps the input's two chains.
        assert [chain.chain_id for chain in trace.reference.chains] == ["A", "B"]
        assert any("stand alone" in note for note in trace.notes)
        assert "alpha carbon only" in str(trace.segments[1])

    def test_the_inputs_own_domains_do_not_leak_into_the_reference(self) -> None:
        structure = _ca_structure([("A", list(range(1, 11)), _helix(10))])
        structure.chains[0].domains = [
            Domain(structure, Span(0, 10), DomainKind.FOLDED, placed=True)
        ]
        trace = prepare_ca_trace(structure)
        assert trace.reference.chains[0].domains == []
        assert trace.segmented.chains[0].domains[0].kind is DomainKind.IDR

    def test_a_repeated_residue_identifier_stays_two_residues(self) -> None:
        """Records CA 5, CB 6, CA 5, CA 7, CA 8: the reader keeps both 5s, and so does this.

        Dropping CA-less residue 6 leaves two adjacent residues with one identifier. Assembling
        the structures by position keeps them apart; re-grouping atom records on their identifier
        would have merged them and tripped an internal invariant instead of building.
        """
        helix = _helix(5)
        structure = Structure.from_atom_records(
            xyz=np.vstack([helix[0], helix[1] + [1.5, 0.0, 0.0], helix[1:]]),
            atom_name=["CA", "CB", "CA", "CA", "CA", "CA"],
            element=["C"] * 6,
            residue_name=["ALA"] * 6,
            residue_number=[5, 6, 5, 7, 8, 9],
            chain_id=["A"] * 6,
            source="repeat",
        )
        assert structure.n_residues == 6
        trace = prepare_ca_trace(structure)
        assert trace.n_residues == 5
        assert [(s.first_residue, s.last_residue) for s in trace.segments] == [
            ("5", "5"),
            ("5", "5"),
            ("7", "9"),
        ]
        built = backbone_for_trace(trace)
        assert built.n_residues == 5
        assert built.residue_number.tolist() == [5, 5, 7, 8, 9]
        assert _counts(built) == {"N": 3, "CA": 5, "C": 3, "O": 3}
        # Bonding the two 5s into one segment is refused with the reason, not an invariant error.
        with pytest.raises(StructureFileError, match="share one residue identifier"):
            prepare_ca_trace(structure, ignore_numbering=True)

    def test_a_non_finite_alpha_carbon_is_refused_early(self) -> None:
        structure = _ca_structure([("A", list(range(1, 6)), _helix(5))])
        structure.xyz[2, 1] = np.nan
        with pytest.raises(GeometryError, match=r"non-finite.*A:ALA3"):
            prepare_ca_trace(structure)

    def test_frame_lookup_bounds(self) -> None:
        structure = _ca_structure([("A", list(range(1, 6)), _helix(5))])
        trace = prepare_ca_trace(structure)
        assert np.array_equal(trace.ca_xyz(0), structure.xyz)
        with pytest.raises(InvalidParameterError, match="no trajectory"):
            trace.ca_xyz(1)
        with_frames = prepare_ca_trace(structure, frames=np.stack([_helix(5), _helix(5)]))
        with pytest.raises(InvalidParameterError, match="out of range"):
            with_frames.ca_xyz(2)


# ---------------------------------------------------------------------------
# backbone_for_trace
# ---------------------------------------------------------------------------


class TestBackboneForTrace:
    def test_bit_identical_to_the_core_pass_marked_up_by_hand(self) -> None:
        """The module wires the existing pass and adds nothing to placement.

        Marking the whole chain as one rebuilt IDR is exactly what the module does internally for
        a single-segment chain, so the two outputs must agree to the last bit -- coordinates,
        atom order, and residue identity. The alpha carbons are left as given (``"off"``): the
        core pass moves none, and this fixture's are far from where a backbone fits.
        """
        by_hand = read_structure(SYNUCLEIN)
        chain = by_hand.chains[0]
        chain.domains = [
            Domain(by_hand, Span(0, by_hand.n_residues), DomainKind.IDR, rebuilt=True, placed=True)
        ]
        expected = add_backbone_to_rebuilt(by_hand).structure

        built = backbone_for_trace(prepare_ca_trace(read_structure(SYNUCLEIN)), adjust_ca="off")
        assert np.array_equal(built.xyz, expected.xyz)
        assert np.array_equal(built.atom_name, expected.atom_name)
        assert np.array_equal(built.residue_number, expected.residue_number)
        assert np.array_equal(built.residue_name, expected.residue_name)
        assert np.array_equal(built.chain_index, expected.chain_index)

    def test_every_residue_gains_n_c_o_and_the_alpha_carbons_do_not_move(self) -> None:
        """With ``adjust_ca="off"`` -- on a trace this far from buildable, the only way."""
        structure = read_structure(SYNUCLEIN)
        built = backbone_for_trace(prepare_ca_trace(structure), adjust_ca="off")
        assert _counts(built) == {"N": 140, "CA": 140, "C": 140, "O": 140}
        assert np.array_equal(built.ca_xyz, structure.xyz)
        assert np.array_equal(built.residue_number, structure.residue_number)
        assert [chain.chain_id for chain in built.chains] == ["A"]
        assert len(built.domains) == 1
        assert built.domains[0].rebuilt
        assert built.domains[0].generated_spans() == (Span(0, 140),)
        # Conventional N-CA-C-O order within every residue.
        for residue in range(built.n_residues):
            atoms = built.atom_slice_for_residues(residue, residue + 1)
            assert built.atom_name[atoms].tolist() == ["N", "CA", "C", "O"]

    def test_unrefined_bonds_are_exact_on_an_ideal_trace(self) -> None:
        structure = _ca_structure([("A", list(range(1, 41)), _helix(40))])
        built = backbone_for_trace(prepare_ca_trace(structure), refine=False)
        ca, n, c, o = (_atoms(built, name) for name in ("CA", "N", "C", "O"))
        assert np.allclose(np.linalg.norm(n - ca, axis=1), N_CA_BOND_LENGTH, atol=1e-6)
        assert np.allclose(np.linalg.norm(c - ca, axis=1), CA_C_BOND_LENGTH, atol=1e-6)
        assert np.allclose(np.linalg.norm(o - c, axis=1), C_O_BOND_LENGTH, atol=1e-6)
        assert np.allclose(
            np.linalg.norm(n[1:] - c[:-1], axis=1), C_N_PEPTIDE_BOND_LENGTH, atol=1e-6
        )

    def test_two_chains_are_built_as_two_polymers(self) -> None:
        structure = _ca_structure(
            [
                ("A", list(range(1, 21)), _helix(20)),
                ("B", list(range(1, 21)), _helix(20, offset=(30.0, 0.0, 0.0))),
            ]
        )
        built = backbone_for_trace(prepare_ca_trace(structure))
        assert [chain.chain_id for chain in built.chains] == ["A", "B"]
        assert _counts(built) == {"N": 40, "CA": 40, "C": 40, "O": 40}
        last_c_of_a = _atom_of(built, 19, "C")
        first_n_of_b = _atom_of(built, 20, "N")
        assert np.linalg.norm(last_c_of_a - first_n_of_b) > 20.0
        assert [len(chain.domains) for chain in built.chains] == [1, 1]

    def test_a_chain_id_used_for_two_separate_runs_stays_two_chains(self) -> None:
        """A PDB may hold chain A, then B, then A again; the partition is kept, not merged."""
        structure = _ca_structure(
            [
                ("A", list(range(1, 11)), _helix(10)),
                ("B", list(range(1, 11)), _helix(10, offset=(30.0, 0.0, 0.0))),
                ("A", list(range(50, 60)), _helix(10, offset=(60.0, 0.0, 0.0))),
            ]
        )
        assert [chain.chain_id for chain in structure.chains] == ["A", "B", "A"]
        built = backbone_for_trace(prepare_ca_trace(structure))
        assert [chain.chain_id for chain in built.chains] == ["A", "B", "A"]
        assert np.array_equal(built.chain_index, structure.chain_index)

    def test_nothing_is_bonded_across_a_gap(self) -> None:
        xyz = _helix(30)
        xyz[15:] += np.array([12.0, 0.0, 0.0])
        numbers = [*range(1, 16), *range(20, 35)]
        structure = _ca_structure([("A", numbers, xyz)])
        built = backbone_for_trace(prepare_ca_trace(structure))
        assert _counts(built) == {"N": 30, "CA": 30, "C": 30, "O": 30}
        assert np.linalg.norm(_atom_of(built, 14, "C") - _atom_of(built, 15, "N")) > 8.0
        assert [len(chain.domains) for chain in built.chains] == [2]
        spans = [(d.span.start, d.span.stop) for d in built.domains]
        assert spans == [(0, 15), (15, 30)]

    def test_a_lone_residue_keeps_only_its_alpha_carbon(self) -> None:
        numbers = [*range(1, 11), 12, *range(14, 21)]
        structure = _ca_structure([("A", numbers, _helix(18))])
        built = backbone_for_trace(prepare_ca_trace(structure))
        assert _counts(built) == {"N": 17, "CA": 18, "C": 17, "O": 17}
        lone = built.atom_slice_for_residues(10, 11)
        assert built.atom_name[lone].tolist() == ["CA"]
        assert built.residue_number[10] == 12
        assert [d.rebuilt for d in built.domains] == [True, False, True]

    def test_nothing_buildable_is_an_error_not_a_copy_of_the_input(self) -> None:
        structure = _ca_structure([("A", [1, 3, 5, 7], _helix(4))])
        with pytest.raises(BuildError, match="ignore_numbering"):
            backbone_for_trace(prepare_ca_trace(structure))
        # The same coordinates with the numbering trusted less build fine.
        built = backbone_for_trace(prepare_ca_trace(structure, ignore_numbering=True))
        assert _counts(built) == {"N": 4, "CA": 4, "C": 4, "O": 4}

    def test_frame_index_is_checked(self) -> None:
        trace = prepare_ca_trace(_ca_structure([("A", list(range(1, 6)), _helix(5))]))
        with pytest.raises(InvalidParameterError):
            backbone_for_trace(trace, frame=1)

    def test_deterministic(self) -> None:
        trace = prepare_ca_trace(read_structure(SYNUCLEIN))
        assert np.array_equal(backbone_for_trace(trace).xyz, backbone_for_trace(trace).xyz)

    def test_residue_metadata_is_carried_through(self) -> None:
        b_factors = [[float(10 + i) for i in range(12)]]
        structure = _ca_structure(
            [("A", list(range(101, 113)), _helix(12))], b_factors=b_factors, source="meta"
        )
        structure.chains[0].uniprot_id = "P12345"
        structure.chains[0].full_sequence = "A" * 12
        structure.experimental_method = "ELECTRON MICROSCOPY"
        built = backbone_for_trace(prepare_ca_trace(structure))
        assert built.residue_number.tolist() == list(range(101, 113))
        assert built.b_factor.tolist() == b_factors[0]
        assert built.chains[0].uniprot_id == "P12345"
        assert built.chains[0].full_sequence == "A" * 12
        assert built.experimental_method == "ELECTRON MICROSCOPY"
        assert built.source is not None and built.source.startswith("meta")
        assert not built.inserted.any()


# ---------------------------------------------------------------------------
# Accuracy against real atoms
# ---------------------------------------------------------------------------


class TestAccuracy:
    """Same fixture and bounds as ``test_ca_backbone.TestAccuracy``, through this module.

    The bounds are for the unrefined placement (roughly 1.5x its measured error); refinement is
    measured to improve every atom (0.171 -> 0.147 A for N, 0.197 -> 0.141 for C, 0.543 -> 0.425
    for O on this fixture), so it is held to the same bounds and to not being worse.
    """

    LIMITS: ClassVar[dict[str, float]] = {"N": 0.25, "C": 0.30, "O": 0.75}

    @staticmethod
    def _errors(refine: bool, tmp_path: Path) -> dict[str, float]:
        truth = read_structure(IDR_TRUTH)
        built = rebuild_backbone(
            _ca_only_file(truth, tmp_path / "idr_ca.pdb"), refine=refine, progress=False
        ).models[0]
        assert np.array_equal(built.ca_xyz, truth.ca_xyz)
        return {
            atom: float(np.mean(np.linalg.norm(_atoms(built, atom) - _atoms(truth, atom), axis=1)))
            for atom in ("N", "C", "O")
        }

    @pytest.mark.parametrize("refine", [True, False])
    def test_placement_is_close_to_truth(self, refine: bool, tmp_path: Path) -> None:
        for atom, error in self._errors(refine, tmp_path).items():
            assert error < self.LIMITS[atom], f"refine={refine}: mean {atom} error {error:.3f} A"

    def test_refinement_does_not_make_placement_worse(self, tmp_path: Path) -> None:
        refined = self._errors(True, tmp_path)
        unrefined = self._errors(False, tmp_path)
        for atom in ("N", "C", "O"):
            assert refined[atom] <= unrefined[atom] + 0.02, atom


# ---------------------------------------------------------------------------
# rebuild_backbone and the report
# ---------------------------------------------------------------------------


class TestRebuildBackbone:
    def test_path_and_structure_inputs_agree(self) -> None:
        from_path = rebuild_backbone(SYNUCLEIN, progress=False)
        from_structure = rebuild_backbone(read_structure(SYNUCLEIN), progress=False)
        assert np.array_equal(from_path.models[0].xyz, from_structure.models[0].xyz)
        assert from_path.source == SYNUCLEIN
        assert from_structure.source is None

    def test_frames_select_the_models_of_a_file(self) -> None:
        """A single-model file has one model to select; an object has nothing to select from."""
        report = rebuild_backbone(SYNUCLEIN, frames=[0], progress=False)
        assert report.n_frames == 1
        assert not report.ensemble
        assert report.n_models_in_file == 1
        repeated = rebuild_backbone(SYNUCLEIN, frames=[0, 0], progress=False)
        assert repeated.n_frames == 2
        assert repeated.ensemble
        assert repeated.frame_indices == (0, 0)
        assert repeated.model_numbers == (1, 1)
        assert np.array_equal(repeated.models[0].xyz, repeated.models[1].xyz)
        with pytest.raises(InvalidParameterError, match="out of range"):
            rebuild_backbone(SYNUCLEIN, frames=[1], progress=False)
        with pytest.raises(InvalidParameterError, match="single model"):
            rebuild_backbone(read_structure(SYNUCLEIN), frames=[0], progress=False)

    def test_output_may_not_overwrite_the_input_structure(self, tmp_path: Path) -> None:
        import shutil

        local = tmp_path / "model.pdb"
        shutil.copy(SYNUCLEIN, local)
        report = rebuild_backbone(local, progress=False)
        with pytest.raises(InvalidParameterError, match="input structure"):
            report.write(local)
        with pytest.raises(InvalidParameterError, match="topology_path applies only"):
            report.write(tmp_path / "out.pdb", topology_path=tmp_path / "top.pdb")
        with pytest.raises(InvalidParameterError, match="gzip"):
            report.write(tmp_path / "out.xtc.gz")
        assert local.read_bytes() == SYNUCLEIN.read_bytes()
        assert not (tmp_path / "out.pdb").exists()

    def test_the_report_describes_an_ideal_trace(self) -> None:
        structure = _ca_structure([("A", list(range(1, 41)), _helix(40))])
        report = rebuild_backbone(structure, progress=False)
        assert isinstance(report, CATraceReport)
        assert report.n_frames == 1
        assert report.frame_indices == (0,)
        assert report.trajectory is None
        assert report.ok
        assert report.refined
        assert report.n_residues_with_backbone == 40
        assert report.ca_only_residues == ()
        assert 3.7 < report.ca_ca_min <= report.ca_ca_max < 3.9
        assert report.n_long_bonds == 0
        assert report.n_short_bonds == 0
        text = report.summary()
        assert text.startswith("1 model(s), 40/40 residue(s) given a full backbone across 1/1")
        assert "chain A: 1-40 (40 residues)" in text
        assert "shorter than" not in text
        unrefined = rebuild_backbone(structure, refine=False, progress=False)
        assert not unrefined.refined
        assert "refinement was skipped" in unrefined.summary()

    def test_the_report_counts_bonds_no_peptide_can_span(self) -> None:
        """STARLING's raw output has virtual bonds from 1.95 to 4.77 A in this frame."""
        report = rebuild_backbone(SYNUCLEIN, progress=False)
        assert report.ca_ca_min < SHORTEST_PEPTIDE_CA_CA
        assert report.ca_ca_max > PEPTIDE_REACH
        assert report.n_short_bonds > 0
        assert report.n_long_bonds > 0
        text = report.summary()
        assert "shorter than" in text
        assert "longer than" in text
        # Those two counts are of the trace AS GIVEN, and the summary says which it means and
        # what was then done about it.
        assert "A as given; " in text
        assert "alpha carbon(s) moved so that a backbone can be built on them" in text
        left = rebuild_backbone(SYNUCLEIN, adjust_ca="off", progress=False)
        assert (left.n_short_bonds, left.n_long_bonds) == (
            report.n_short_bonds,
            report.n_long_bonds,
        )
        assert (left.ca_ca_min, left.ca_ca_max) == (report.ca_ca_min, report.ca_ca_max)
        assert "A as given" not in left.summary()
        assert (
            "every alpha carbon is exactly where it was given (adjust_ca='off')" in left.summary()
        )

    def test_a_lone_residue_makes_the_run_partial(self) -> None:
        numbers = [*range(1, 11), 12, *range(14, 21)]
        report = rebuild_backbone(_ca_structure([("A", numbers, _helix(18))]), progress=False)
        assert not report.ok
        assert [s.first_residue for s in report.ca_only_residues] == ["12"]
        assert "alpha carbon only" in report.summary()

    def test_two_residue_segments_are_placed_but_not_refined(self) -> None:
        structure = _ca_structure([("A", [1, 2, 10, 11, 12, 13], _helix(6))])
        report = rebuild_backbone(structure, progress=False)
        assert report.ok
        assert [s.refined for s in report.segments] == [False, True]
        assert "not refined" in report.summary()
        assert _counts(report.models[0]) == {"N": 6, "CA": 6, "C": 6, "O": 6}

    def test_a_single_structure_writes_as_a_single_structure(self, tmp_path: Path) -> None:
        report = rebuild_backbone(SYNUCLEIN, progress=False)
        written = report.write(tmp_path / "out.pdb")
        assert written == [tmp_path / "out.pdb"]
        lines = (tmp_path / "out.pdb").read_text().splitlines()
        assert not any(line.startswith("MODEL") for line in lines)
        assert any(line.startswith("CONECT") for line in lines)
        back = read_structure(tmp_path / "out.pdb")
        assert _counts(back) == {"N": 140, "CA": 140, "C": 140, "O": 140}
        assert np.max(np.abs(back.xyz - report.models[0].xyz)) < 0.0006

    def test_conect_can_be_switched_off(self, tmp_path: Path) -> None:
        report = rebuild_backbone(SYNUCLEIN, progress=False)
        report.write(tmp_path / "out.pdb", conect=False)
        assert not any(
            line.startswith("CONECT") for line in (tmp_path / "out.pdb").read_text().splitlines()
        )

    def test_mmcif_output(self, tmp_path: Path) -> None:
        report = rebuild_backbone(SYNUCLEIN, progress=False)
        report.write(tmp_path / "out.cif")
        back = read_structure(tmp_path / "out.cif")
        assert back.n_atoms == 560
        assert [chain.chain_id for chain in back.chains] == ["A"]

    @pytest.mark.slow
    def test_a_real_multi_chain_assembly(self, tmp_path: Path) -> None:
        """6kn7: 29 chains, two of them with a numbering gap, cryo-EM alpha carbons."""
        structure = read_structure(ASSEMBLY)
        report = rebuild_backbone(
            _ca_only_file(structure, tmp_path / "6kn7_ca.pdb"), progress=False
        )
        assert report.ok
        assert len(report.segments) == 31
        gapped = [s.chain_id for s in report.segments]
        assert gapped.count("T") == 2 and gapped.count("a") == 2
        model = report.models[0]
        assert [c.chain_id for c in model.chains] == [c.chain_id for c in structure.chains]
        assert np.array_equal(model.residue_number, structure.residue_number)
        assert np.array_equal(model.insertion_code, structure.insertion_code)
        assert np.array_equal(model.ca_xyz, structure.ca_xyz)
        assert _counts(model) == dict.fromkeys(("N", "CA", "C", "O"), 7781)
        # Building from the all-atom structure directly drops the side chains to the same result.
        direct = rebuild_backbone(structure, progress=False)
        assert direct.trace.n_dropped_atoms == structure.n_atoms - structure.n_residues
        assert np.array_equal(direct.models[0].xyz, model.xyz)
        # Real alpha carbons are 3.80 +/- 0.04 A apart, not 3.81, and the peptide unit flexes
        # to span them: MEASURED with the one rigid unit, 262 of these 7,750 peptide bonds were
        # outside the window `dodo validate` accepts, where the deposited structure has none.
        assert report.n_peptide_bonds == 7750
        assert report.n_peptide_bonds_outside == 0


# ---------------------------------------------------------------------------
# Multi-model files
# ---------------------------------------------------------------------------


def _six_models(tmp_path: Path) -> tuple[list[Structure], Path, Path]:
    """Six models of the synuclein trace, written as a multi-model PDB and mmCIF."""
    base = read_structure(SYNUCLEIN)
    rng = np.random.default_rng(3)
    models = []
    for _ in range(6):
        model = base.copy()
        model.xyz[:] = base.xyz + rng.normal(0.0, 0.3, base.xyz.shape)
        models.append(model)
    pdb = tmp_path / "six.pdb"
    cif = tmp_path / "six.cif"
    write_pdb(models, pdb)
    write_structure(models, cif)
    return models, pdb, cif


class TestMultiModelInput:
    def test_every_model_of_a_pdb_or_cif_gets_a_backbone(self, tmp_path: Path) -> None:
        models, pdb, cif = _six_models(tmp_path)
        for path in (pdb, cif):
            report = rebuild_backbone(path, adjust_ca="off", progress=False)
            assert report.n_frames == 6
            assert report.ensemble
            assert report.n_models_in_file == 6
            assert report.model_numbers == (1, 2, 3, 4, 5, 6)
            assert report.frame_indices == (0, 1, 2, 3, 4, 5)
            for built, model in zip(report.models, models, strict=True):
                # PDB keeps three decimals; mmCIF as written by DODO too.
                assert np.max(np.abs(built.ca_xyz - model.xyz)) < 0.0006
                assert _counts(built) == {"N": 140, "CA": 140, "C": 140, "O": 140}
            out = tmp_path / f"out_{path.suffix[1:]}.pdb"
            report.write(out)
            lines = out.read_text().splitlines()
            assert sum(line.startswith("MODEL") for line in lines) == 6

    def test_pdb_and_cif_ensembles_build_identically(self, tmp_path: Path) -> None:
        _, pdb, cif = _six_models(tmp_path)
        from_pdb = rebuild_backbone(pdb, progress=False)
        from_cif = rebuild_backbone(cif, progress=False)
        for a, b in zip(from_pdb.models, from_cif.models, strict=True):
            assert np.array_equal(a.xyz, b.xyz)

    def test_a_selection_of_models_is_still_an_ensemble(self, tmp_path: Path) -> None:
        _, pdb, _ = _six_models(tmp_path)
        report = rebuild_backbone(pdb, frames="1::2", progress=False)
        assert report.n_frames == 3
        assert report.frame_indices == (1, 3, 5)
        assert report.model_numbers == (2, 4, 6)
        assert report.ensemble
        assert "built 3 of the 6 model(s) in the file: model(s) 2, 4, 6" in report.summary()
        one = rebuild_backbone(pdb, frames=[4], progress=False)
        one.write(tmp_path / "one.pdb")
        assert (
            sum(
                line.startswith("MODEL") for line in (tmp_path / "one.pdb").read_text().splitlines()
            )
            == 1
        )

    def test_segments_are_decided_across_all_models(self, tmp_path: Path) -> None:
        """A bond stretched in one model does not cut the chain; one stretched in all does."""
        base = _helix(30)
        stretched = base.copy()
        stretched[15:] += np.array([12.0, 0.0, 0.0])
        transient = [
            _ca_structure([("A", list(range(1, 31)), coords)]) for coords in (stretched, base, base)
        ]
        pdb = tmp_path / "transient.pdb"
        write_pdb(transient, pdb)
        report = rebuild_backbone(pdb, progress=False)
        assert len(report.segments) == 1
        assert len({m.n_atoms for m in report.models}) == 1
        persistent = [_ca_structure([("A", list(range(1, 31)), stretched)]) for _ in range(3)]
        write_pdb(persistent, pdb)
        assert len(rebuild_backbone(pdb, progress=False).segments) == 2

    def test_the_readers_notes_reach_the_report(self, tmp_path: Path) -> None:
        """A topology file with several models, used with a trajectory, says so out loud."""
        pytest.importorskip("xtclib")
        _, pdb, _ = _six_models(tmp_path)
        report = rebuild_backbone(pdb, trajectory=SYNUCLEIN_XTC, frames=[0], progress=False)
        assert any("holds 6 models; the first supplied the atoms" in note for note in report.notes)
        assert "holds 6 models" in report.summary()


# ---------------------------------------------------------------------------
# What was built: cis peptides, and the peptide bonds as they came out
# ---------------------------------------------------------------------------


def _peptide_bonds(model: Structure) -> tuple[np.ndarray, np.ndarray]:
    """C(i)-N(i+1) of every consecutive pair in one chain: the first residues, and the lengths.

    Plain array arithmetic on the model, sharing nothing with the report's own measurement.
    """
    carbon = np.full((model.n_residues, 3), np.nan)
    nitrogen = np.full((model.n_residues, 3), np.nan)
    carbon[model.residue_index[model.atom_name == "C"]] = model.xyz[model.atom_name == "C"]
    nitrogen[model.residue_index[model.atom_name == "N"]] = model.xyz[model.atom_name == "N"]
    bonded = (model.chain_index[1:] == model.chain_index[:-1]) & (
        model.residue_number[1:] - model.residue_number[:-1] == 1
    )
    first = np.flatnonzero(bonded)
    return first, np.linalg.norm(carbon[first] - nitrogen[first + 1], axis=1)


def _omega(model: Structure, residue: int) -> float:
    """IUPAC omega of the peptide between ``residue`` and the next, in degrees."""
    p0, p1 = _atom_of(model, residue, "CA"), _atom_of(model, residue, "C")
    p2, p3 = _atom_of(model, residue + 1, "N"), _atom_of(model, residue + 1, "CA")
    axis = (p2 - p1) / np.linalg.norm(p2 - p1)
    v = (p0 - p1) - np.dot(p0 - p1, axis) * axis
    w = (p3 - p2) - np.dot(p3 - p2, axis) * axis
    return float(np.degrees(np.arctan2(np.dot(np.cross(axis, v), w), np.dot(v, w))))


@pytest.fixture(scope="module")
def dnmt3a_report() -> CATraceReport:
    """dnmt3a reduced to its alpha carbons and given a backbone: 912 residues, one segment.

    Built on the alpha carbons AS GIVEN (``adjust_ca="off"``): the tests that share this are
    about what the report says of a trace whose low-confidence tail no peptide spans, and the
    default would have moved that tail first.
    """
    return rebuild_backbone(DNMT3A, adjust_ca="off", progress=False)


class TestWhatWasBuilt:
    """The report describes the peptide bonds in the models it returns, and cis peptides are cis.

    MEASURED before either was true, on dnmt3a reduced to alpha carbons: GLY699-PRO700, a cis
    peptide 2.978 A across, was built TRANS with a C-N bond of 0.917 A; 72 of the 911 peptide
    bonds were outside the window ``dodo validate`` accepts; and the report said
    ``n_short_bonds=0, n_long_bonds=0`` and nothing else, because its two counts are about the
    input's virtual bonds, none of which is one a peptide cannot span.
    """

    #: First residue of dnmt3a's three confident cis peptides (GLN415-PRO416, ASP579-PRO580,
    #: GLY699-PRO700; pLDDT 87, 86, 75), 0-based.
    CIS_PROLINES: ClassVar[tuple[int, ...]] = (414, 578, 698)

    def test_the_window_is_the_validators(self) -> None:
        from dodo.construct.ca_trace import peptide_bond_window
        from dodo.validate.bonds import DEFAULT_ABSOLUTE_TOLERANCE, DEFAULT_TOLERANCE_SIGMA
        from dodo.validate.reference import PEPTIDE_BOND_LENGTH, PEPTIDE_BOND_SD

        slack = max(DEFAULT_TOLERANCE_SIGMA * PEPTIDE_BOND_SD, DEFAULT_ABSOLUTE_TOLERANCE)
        assert peptide_bond_window() == (PEPTIDE_BOND_LENGTH - slack, PEPTIDE_BOND_LENGTH + slack)
        assert peptide_bond_window() == pytest.approx((1.2776, 1.3976), abs=1e-9)

    def test_a_cis_peptide_is_built_cis_with_its_bond_at_length(
        self, dnmt3a_report: CATraceReport
    ) -> None:
        truth = read_structure(DNMT3A)
        model = dnmt3a_report.models[0]
        first, lengths = _peptide_bonds(model)
        for residue in self.CIS_PROLINES:
            assert abs(_omega(truth, residue)) < 30.0, "the fixture's peptide is no longer cis"
            built = float(lengths[first == residue][0])
            assert built == pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=1e-6), (
                f"{model.residue_label(residue)}: C-N built at {built:.3f} A"
            )
            assert abs(_omega(model, residue)) < 1e-3
        # ...and a trans peptide is still trans.
        assert abs(abs(_omega(model, 600)) - 180.0) < 1e-3

    def test_the_cis_units_are_counted_and_named(self, dnmt3a_report: CATraceReport) -> None:
        spacing = np.linalg.norm(np.diff(dnmt3a_report.models[0].ca_xyz, axis=0), axis=1)
        expected = int(np.count_nonzero((spacing >= 2.5999) & (spacing < 3.30)))
        assert expected == 26  # the three above, and AlphaFold's low-confidence tail
        assert dnmt3a_report.n_cis_units == expected
        assert f"{expected} peptide unit(s) built cis" in dnmt3a_report.summary()

    def test_the_built_bond_counts_are_the_validators(self, dnmt3a_report: CATraceReport) -> None:
        """Three independent counts of the same thing, from the same model, must agree."""
        from dodo.construct.ca_trace import peptide_bond_window
        from dodo.validate.bonds import validate_bonds

        model = dnmt3a_report.models[0]
        low, high = peptide_bond_window()
        _, lengths = _peptide_bonds(model)
        assert dnmt3a_report.n_peptide_bonds == lengths.size == 911
        assert dnmt3a_report.n_peptide_bonds_short == int(np.count_nonzero(lengths < low))
        assert dnmt3a_report.n_peptide_bonds_long == int(np.count_nonzero(lengths > high))
        assert dnmt3a_report.c_n_min == pytest.approx(float(lengths.min()), abs=1e-12)
        assert dnmt3a_report.c_n_max == pytest.approx(float(lengths.max()), abs=1e-12)
        flagged = validate_bonds(model).of_class("peptide")
        assert dnmt3a_report.n_peptide_bonds_outside == len(flagged) > 0
        # The trade refinement makes on real spacing -- not the 0.92 A of a cis peptide built
        # trans, which is what the shortest bond used to be.
        assert dnmt3a_report.c_n_min > 1.0
        text = dnmt3a_report.summary()
        assert f"{len(flagged)} outside the 1.278-1.398 A that `dodo validate` accepts" in text

    def test_the_written_file_agrees_with_the_report(
        self, dnmt3a_report: CATraceReport, tmp_path: Path
    ) -> None:
        """Count again from the coordinates as WRITTEN, to the file's three decimals."""
        from dodo.construct.ca_trace import peptide_bond_window

        dnmt3a_report.write(tmp_path / "out.pdb")
        low, high = peptide_bond_window()
        first, in_model = _peptide_bonds(dnmt3a_report.models[0])
        first_written, in_file = _peptide_bonds(read_structure(tmp_path / "out.pdb"))
        assert np.array_equal(first, first_written)
        outside_model = (in_model < low) | (in_model > high)
        outside_file = (in_file < low) | (in_file > high)
        # A bond can only change sides if rounding to 0.001 A carried it across an edge.
        edge = np.minimum(np.abs(in_model - low), np.abs(in_model - high))
        assert np.all(edge[outside_model != outside_file] < 0.002)
        assert int(np.count_nonzero(outside_file)) == pytest.approx(
            dnmt3a_report.n_peptide_bonds_outside, abs=int(np.count_nonzero(edge < 0.002))
        )
        assert int(np.count_nonzero(outside_file & (edge >= 0.002))) == int(
            np.count_nonzero(outside_model & (edge >= 0.002))
        )

    def test_a_trans_peptide_spans_real_spacing_with_exact_bonds(
        self, dnmt3a_report: CATraceReport
    ) -> None:
        """Wherever the alpha carbons are a distance a trans peptide spans, C-N is exact.

        There was one trans unit, sized for 3.81 A, and any other spacing landed in the C-N
        bond: MEASURED on this model, 0.07 A of spacing was 0.05 A of bond, and 4 of the 579
        bonds of its confident residues were outside the validator's window. The unit now
        flexes its two bond angles to the spacing, through the whole pass -- placement,
        refinement and the clash polish -- so the output's bonds say so.
        """
        model = dnmt3a_report.models[0]
        first, lengths = _peptide_bonds(model)
        spacing = np.linalg.norm(model.ca_xyz[first + 1] - model.ca_xyz[first], axis=1)
        # Inside what a trans unit spans with exact bonds (3.687 to 3.924 A).
        spanned = (spacing >= 3.69) & (spacing <= 3.92)
        assert int(np.count_nonzero(spanned)) > 700
        assert float(np.ptp(spacing[spanned])) > 0.2, "the fixture's spacing no longer varies"
        assert float(np.abs(lengths[spanned] - C_N_PEPTIDE_BOND_LENGTH).max()) < 1e-6

    @pytest.mark.parametrize("removed", [352, 604, 789])
    def test_a_cut_chain_writes_no_contact_across_the_cut(self, removed: int) -> None:
        """Remove one residue: two segments, and four atoms at the cut that no unit covers.

        C and O of the residue before the cut and N of the residue after it used to be put at
        one fixed torsion each, blind. MEASURED on dnmt3a with one residue removed at each of
        40 confident sites: three builds wrote a contact at the cut, an oxygen 1.84 A from the
        nitrogen across it; and with index 789 removed, once the tables were re-derived, the N
        of the new segment's first residue 2.648 A from a carbon nine residues back, where the
        validator's limit is 2.65. Each end atom is now chosen against everything in place.
        """
        from dodo.validate.clashes import validate_clashes

        whole = read_structure(DNMT3A)
        keep = np.ones(whole.n_residues, dtype=bool)
        keep[removed] = False
        report = rebuild_backbone(whole.select_residues(keep), progress=False)
        assert report.ok and len(report.segments) == 2
        contacts = [
            violation
            for violation in validate_clashes(report.models[0]).violations
            if violation.kind == "atom_contact"
        ]
        assert contacts == []

    def test_a_two_residue_segment_is_built_the_same_whichever_way_the_file_is_turned(
        self,
    ) -> None:
        """Cut a two-residue island out of dnmt3a, then turn the whole structure and rebuild.

        A segment of two residues has one peptide unit and nothing in its own alpha carbons to
        turn it by; it used to be turned by the Z axis of the file. MEASURED: one two-residue
        trace in six orientations, atoms 0.5 to 3.6 A apart once turned back. It is turned by
        its surroundings now, so the island's backbone moves with the structure.
        """
        whole = read_structure(DNMT3A)
        keep = np.ones(whole.n_residues, dtype=bool)
        keep[[499, 502]] = False  # leaves residues 500 and 501 as a segment of their own
        cut = whole.select_residues(keep)
        report = rebuild_backbone(cut, progress=False)
        island = next(s for s in report.segments if s.n_residues == 2)
        atoms = report.models[0].atom_slice_for_residues(island.start, island.stop)
        reference = report.models[0].xyz[atoms]
        assert reference.shape == (8, 3) and np.all(np.isfinite(reference))
        rng = np.random.default_rng(11)
        for _ in range(3):
            rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            rotation *= np.sign(np.linalg.det(rotation))
            shift = rng.normal(scale=40.0, size=3)
            turned = cut.copy()
            turned.xyz[:] = cut.xyz @ rotation.T + shift
            rebuilt = rebuild_backbone(turned, progress=False).models[0]
            back = (rebuilt.xyz[atoms] - shift) @ rotation
            assert float(np.linalg.norm(back - reference, axis=1).max()) < 1e-6

    def test_an_ideal_trace_has_every_bond_inside(self) -> None:
        report = rebuild_backbone(
            _ca_structure([("A", list(range(1, 41)), _helix(40))]), progress=False
        )
        assert report.n_peptide_bonds == 39
        assert report.n_peptide_bonds_outside == 0
        assert report.n_cis_units == 0
        text = report.summary()
        assert "39 peptide C-N bond(s) built" in text
        assert "all inside the 1.278-1.398 A that `dodo validate` accepts" in text
        assert "built cis" not in text

    def test_bonds_outside_the_window_do_not_decide_ok(self) -> None:
        """They are the input's spacing showing through, reported beside a COMPLETE result.

        The diffusion-model fixture: every residue gets its backbone, and a third of the peptide
        bonds are outside the validator's window because its virtual bonds run from 1.95 to
        4.77 A. ``ok`` says the first; the built-bond count says the second; neither hides the
        other. (And the two input counts are what they always were.)
        """
        report = rebuild_backbone(SYNUCLEIN, adjust_ca="off", progress=False)
        assert report.ok
        assert report.n_peptide_bonds == 139
        assert report.n_peptide_bonds_outside > 0
        assert (report.n_short_bonds, report.n_long_bonds) == (27, 1)
        assert "outside the 1.278-1.398 A" in report.summary()

    def test_a_terminus_follows_a_unit_the_clash_polish_turned(self) -> None:
        """Frames 6, 14 and 18 of the trajectory: the polish turns the first or the last unit.

        Every chain end here is a free terminus, so its N (or its C and O) is placed off the unit
        beside it -- and has to be placed again when the polish turns that unit, or N-CA-C at the
        terminus is whatever is left over. MEASURED before: 107.2 and 83.7 degrees at the first
        residue of frames 6 and 18, 140.8 at the last residue of frame 14.
        """
        pytest.importorskip("xtclib")
        import dodo.construct.ca_backbone as backbone_module
        from dodo.constants import N_CA_C_ANGLE

        turned: list[tuple[bool, bool]] = []
        real = backbone_module._polish_coupled_clashes

        def watching(placed, structure, generated, **kwargs):
            before = {r: {k: v.copy() for k, v in atoms.items()} for r, atoms in placed.items()}
            moves = real(placed, structure, generated, **kwargs)
            ((start, stop),) = generated
            turned.append(
                (
                    not np.array_equal(before[start]["C"], placed[start]["C"]),
                    not np.array_equal(before[stop - 1]["N"], placed[stop - 1]["N"]),
                )
            )
            return moves

        backbone_module._polish_coupled_clashes = watching
        try:
            report = rebuild_backbone(
                SYNUCLEIN,
                trajectory=SYNUCLEIN_XTC,
                frames=[6, 14, 18],
                adjust_ca="off",
                workers=1,
                progress=False,
            )
        finally:
            backbone_module._polish_coupled_clashes = real
        assert any(first for first, _ in turned) and any(last for _, last in turned), (
            "the polish no longer turns a terminal unit on these frames, so this proves nothing"
        )
        for model in report.models:
            last = model.n_residues - 1
            for residue in (0, last):
                n, ca, c = (_atom_of(model, residue, name) for name in ("N", "CA", "C"))
                cosine = float(
                    np.dot(n - ca, c - ca) / (np.linalg.norm(n - ca) * np.linalg.norm(c - ca))
                )
                assert float(np.degrees(np.arccos(cosine))) == pytest.approx(N_CA_C_ANGLE, abs=1e-6)

    def test_a_two_residue_segment_is_measured_too(self) -> None:
        structure = _ca_structure([("A", [1, 2, 10, 11, 12, 13], _helix(6))])
        report = rebuild_backbone(structure, progress=False)
        assert report.n_peptide_bonds == 1 + 3
        assert report.n_peptide_bonds_outside == 0

    def test_no_adjacent_residues_are_left_in_contact(self, dnmt3a_report: CATraceReport) -> None:
        """The validator, told to look at adjacent residues, finds nothing in the built model.

        ``atom_exclude_within=0`` has it check every pair more than three bonds apart, which is
        where a carbonyl oxygen against the next residue's carbon or oxygen lives. MEASURED on
        this model before the refinement scored those pairs: 29 such contacts, 26 of them O(i)
        against C(i+1), the closest 2.26 A against a limit of 2.62.
        """
        from dodo.validate import validate_clashes

        model = dnmt3a_report.models[0]
        report = validate_clashes(model, atom_exclude_within=0, ca_exclude_within=0)
        adjacent = [
            violation.message
            for violation in report.violations
            if violation.kind == "atom_contact"
            and violation.residue_b is not None
            and abs(int(violation.residue_a) - int(violation.residue_b)) == 1
        ]
        assert adjacent == []

    def test_counts_sum_over_frames(self, tmp_path: Path) -> None:
        _, pdb, _ = _six_models(tmp_path)
        report = rebuild_backbone(pdb, workers=1, progress=False)
        per_model = [_peptide_bonds(model)[1] for model in report.models]
        assert report.n_peptide_bonds == sum(lengths.size for lengths in per_model) == 6 * 139
        from dodo.construct.ca_trace import peptide_bond_window

        low, high = peptide_bond_window()
        assert report.n_peptide_bonds_outside == sum(
            int(np.count_nonzero((lengths < low) | (lengths > high))) for lengths in per_model
        )
        assert "over all frames" in report.summary()


# ---------------------------------------------------------------------------
# Parallel builds
# ---------------------------------------------------------------------------


class TestTheReportSaysWhatTheTraceCouldBe:
    """Every link classed by its spacing, and the report says so in numbers and in words.

    A backbone is built across every link, and ``ok`` only says every residue got one. MEASURED
    on a diffusion model's raw trajectory before this: ok=True, exit 0, and 77% of its virtual
    bonds a length no peptide spans, with nothing in the report to tell it from a protein.
    """

    def test_a_real_chain_is_all_trans_span_and_the_summary_is_quiet(self) -> None:
        report = rebuild_backbone(IDR_TRUTH, progress=False)
        assert report.ok
        assert (report.n_links, report.n_trans_span_links) == (59, 59)
        assert (report.n_real_cis_links, report.n_unspanned_links) == (0, 0)
        assert report.fraction_trans_span_links == 1.0
        assert report.fraction_real_cis_links == 0.0
        assert report.fraction_unspanned_links == 0.0
        assert report.n_forced_angles == 0 and not report.probably_mirrored
        text = report.summary()
        assert "of 59 virtual bond(s) built across: 59 (100.0%) a length a trans peptide" in text
        assert "TENTH" not in text and "positive phi" not in text and "N-CA-C" not in text

    def test_an_alphafold_model_has_its_tail_counted(self, dnmt3a_report: CATraceReport) -> None:
        """dnmt3a: 4 real cis peptides, and a low-confidence tail of 57 links no peptide spans."""
        report = dnmt3a_report
        found = report.diagnosis
        assert report.ok
        assert (report.n_links, report.n_real_cis_links) == (911, 4)
        assert (report.n_trans_span_links, report.n_unspanned_links) == (850, 57)
        assert report.fraction_unspanned_links == pytest.approx(57 / 911)
        # The cis units the report always counted, now split.
        assert report.n_cis_units == found.n_built_cis == 26
        assert (found.n_built_cis_real, found.n_built_cis_fallback) == (4, 22)
        assert found.n_built_cis_before_proline == 7
        assert (found.n_angles_outside, report.n_forced_angles) == (42, 18)
        assert not report.probably_mirrored
        text = report.summary()
        assert "4 at the spacing of a real cis peptide and 22 cis only for want of anything" in text
        assert "7 (27%) precede a proline" in text
        assert "42 of 910 residue(s) have N-CA-C outside 94-128 degrees; at 18 of them" in text
        assert "TENTH" not in text  # 6.3% of its links

    def test_the_classes_are_the_coordinates(self, dnmt3a_report: CATraceReport) -> None:
        """Recount from the model's own alpha carbons, sharing no code with the report."""
        model = dnmt3a_report.models[0]
        bonded = (model.chain_index[1:] == model.chain_index[:-1]) & (
            model.residue_number[1:] - model.residue_number[:-1] == 1
        )
        spacing = np.linalg.norm(np.diff(model.ca_xyz, axis=0), axis=1)[bonded]
        cis = int(np.count_nonzero((spacing >= 2.89) & (spacing <= 3.05)))
        trans = int(np.count_nonzero((spacing >= 3.6077) & (spacing <= 4.0090)))
        assert (dnmt3a_report.n_real_cis_links, dnmt3a_report.n_trans_span_links) == (cis, trans)
        assert dnmt3a_report.n_unspanned_links == spacing.size - cis - trans

    def test_a_raw_diffusion_trajectory_is_told_what_it_is(self) -> None:
        """Built on as given (``adjust_ca="off"``), which is when there is this much to say."""
        report = rebuild_backbone(
            SYNUCLEIN, trajectory=SYNUCLEIN_XTC, adjust_ca="off", workers=1, progress=False
        )
        # What ok and the two input counts mean has not changed.
        assert report.ok
        assert (report.n_short_bonds, report.n_long_bonds) == (419, 14)
        assert report.n_links == 2780
        assert (report.n_real_cis_links, report.n_trans_span_links) == (374, 270)
        assert report.n_unspanned_links == 2136
        assert report.fraction_unspanned_links == pytest.approx(0.7683, abs=1e-4)
        assert report.n_cis_units == 1533
        assert report.diagnosis.n_built_cis_fallback == 1159
        assert report.n_forced_angles == 139
        assert report.probably_mirrored
        text = report.summary()
        assert "2136 (76.8%) a length no peptide spans" in text
        assert "MORE THAN A TENTH of the virtual bonds are a length no peptide spans" in text
        assert "the default, adjust_ca='repair', moves the ones no backbone can be built on" in text
        assert "probably a mirror image, or comes from a model with no handedness" in text

    def test_the_counts_are_the_same_built_in_a_pool(self) -> None:
        serial = rebuild_backbone(SYNUCLEIN, trajectory=SYNUCLEIN_XTC, workers=1, progress=False)
        pooled = rebuild_backbone(SYNUCLEIN, trajectory=SYNUCLEIN_XTC, workers=2, progress=False)
        assert pooled.workers == 2
        assert pooled.diagnosis == serial.diagnosis
        # What each frame was finished with comes back from the worker that built it.
        assert pooled.contacts == serial.contacts and serial.n_contacts > 0
        assert pooled.closest_contact_model == serial.closest_contact_model


def _two_atom_findings(model: Structure) -> list[float]:
    """Separations of every pair the validator reports on ``model``, from one run over all of it."""
    from dodo.validate import validate_clashes

    return [
        finding.separation
        for finding in validate_clashes(model, max_violations=None).violations
        if finding.atom_b is not None
    ]


@pytest.fixture(scope="module")
def raw_diffusion_report() -> CATraceReport:
    """Build on a diffusion model's raw 20-frame trajectory: tangled, and built all the same."""
    return rebuild_backbone(SYNUCLEIN, trajectory=SYNUCLEIN_XTC, workers=1, progress=False)


class TestTheReportSaysWhatWasLeft:
    """The atoms a build was finished with closer than the validator allows, counted and said.

    Refinement and the clash polish clear what they can. MEASURED on a diffusion model's raw
    trajectory before this: 188 pairs left over 20 frames, the closest 0.72 A apart, and a
    report that read ok=True with not a word about them -- they were found by running
    ``dodo validate`` on the output, or not at all.
    """

    def test_the_count_is_the_validators_on_every_model(
        self, raw_diffusion_report: CATraceReport
    ) -> None:
        report = raw_diffusion_report
        found = [_two_atom_findings(model) for model in report.models]
        total = sum(len(separations) for separations in found)
        assert total >= 1
        assert report.n_contacts == report.contacts.count == total
        left = report.contacts
        assert left.between_neighbours + left.between_others + left.against_fixed == total
        # Every residue of this trace was built on, so nothing is "against" an unbuilt one.
        assert left.against_fixed == 0 and left.between_neighbours >= 1

        closest = min(min(separations) for separations in found if separations)
        assert report.closest_contact == closest == left.closest.separation
        holder = report.closest_contact_model
        assert holder is not None and min(found[holder]) == closest
        overlaps = [pair.overlap for pair in left.listed]
        assert overlaps == sorted(overlaps, reverse=True) and len(overlaps) == 20

    def test_the_written_file_holds_the_same_contacts(
        self, raw_diffusion_report: CATraceReport, tmp_path: Path
    ) -> None:
        """Count again from the file, as ``dodo validate`` would, a model at a time."""
        from dodo.io.ensemble import read_ensemble
        from dodo.validate import validate_clashes
        from dodo.validate.clashes import ALLOWED_OVERLAP, HBOND_ALLOWED_OVERLAP

        raw_diffusion_report.write(tmp_path / "out.pdb")
        written = read_ensemble(tmp_path / "out.pdb")
        in_file = 0
        on_an_edge = 0
        for index, built in enumerate(raw_diffusion_report.models):
            model = written.topology.copy()
            model.xyz[:] = written.xyz[index]
            in_file += len(_two_atom_findings(model))
            # A pair can only change sides if rounding to 0.001 A carried it across its limit,
            # which moves a separation by under 0.002 A: count the pairs that close to theirs,
            # with every limit widened by that much so the ones just outside are seen too.
            widened = validate_clashes(
                built,
                allowed_overlap=ALLOWED_OVERLAP - 0.002,
                hbond_allowed_overlap=HBOND_ALLOWED_OVERLAP - 0.002,
                max_violations=None,
            )
            on_an_edge += sum(
                1
                for finding in widened.violations
                if finding.atom_b is not None and finding.separation >= finding.limit - 0.004
            )
        assert in_file == pytest.approx(raw_diffusion_report.n_contacts, abs=on_an_edge)

    def test_the_summary_says_how_many_where_and_the_closest(
        self, raw_diffusion_report: CATraceReport
    ) -> None:
        report = raw_diffusion_report
        left = report.contacts
        text = " ".join(report.summary().split())
        assert (
            f"{left.count} pair(s) of atoms over all frames closer than `dodo validate` allows, "
            f"which refinement and the clash polish did not clear: {left.between_neighbours} "
            f"between neighbouring residues, {left.between_others} between residues further apart."
        ) in text
        pair = left.closest
        model = report.models[report.closest_contact_model]
        assert (
            f"The closest is {pair.separation:.2f} A against a limit of {pair.limit:.2f}, "
            f"{model.residue_label(pair.residue_a)} {pair.atom_a} and "
            f"{model.residue_label(pair.residue_b)} {pair.atom_b}, in model "
            f"{report.closest_contact_model + 1} of those built"
        ) in text
        assert "against a residue left as an alpha carbon" not in text

    def test_contacts_do_not_decide_ok_or_the_exit_code(
        self,
        raw_diffusion_report: CATraceReport,
        tmp_path: Path,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        assert raw_diffusion_report.n_contacts > 0
        assert raw_diffusion_report.ok
        # The topology's own coordinates are a tangled frame too: built, reported, exit 0.
        assert main(["add-backbone", str(SYNUCLEIN), "-o", str(tmp_path / "out.pdb")]) == 0
        said = " ".join(capsys.readouterr().err.split())
        assert "pair(s) of atoms closer than `dodo validate` allows" in said

    def test_a_clean_build_says_so(self, dnmt3a_report: CATraceReport) -> None:
        report = dnmt3a_report
        assert _two_atom_findings(report.models[0]) == []
        assert report.n_contacts == 0 and not report.contacts
        assert math.isnan(report.closest_contact) and report.closest_contact_model is None
        text = report.summary()
        assert "no pair of atoms closer than `dodo validate` allows" in text
        assert "pair(s) of atoms" not in text

    def test_the_count_is_made_on_the_chains_the_file_has(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """One chain cut in two by a gap: built as two polymers, counted as the one chain it is.

        Which residues share a chain is part of what the validator calls bonded, so the pass --
        which sees a chain per segment -- is told not to count, and the model with the input's
        chains back on it is counted instead.
        """
        import dodo.construct.ca_trace as trace_module

        xyz = _helix(30)
        xyz[15:] += np.array([12.0, 0.0, 0.0])
        structure = _ca_structure([("A", list(range(1, 31)), xyz)])

        seen: dict[str, object] = {}
        real_pass = trace_module.add_backbone_to_rebuilt
        real_count = trace_module.leftover_contacts

        def passing(prepared, **kwargs):
            seen["chains the pass saw"] = prepared.chain_index.copy()
            seen["contacts"] = kwargs["contacts"]
            result = real_pass(prepared, **kwargs)
            seen["the pass counted"] = result.contacts
            return result

        def counting(model, built):
            seen["chains counted on"] = model.chain_index.copy()
            seen["built"] = np.array(built)
            return real_count(model, built)

        monkeypatch.setattr(trace_module, "add_backbone_to_rebuilt", passing)
        monkeypatch.setattr(trace_module, "leftover_contacts", counting)
        report = rebuild_backbone(structure, progress=False)

        assert len(report.segments) == 2
        assert sorted(set(seen["chains the pass saw"].tolist())) == [0, 1]
        assert seen["contacts"] is False and seen["the pass counted"] is None
        assert set(seen["chains counted on"].tolist()) == {0}
        assert seen["built"].all() and seen["built"].shape == (30,)
        assert report.n_contacts == len(_two_atom_findings(report.models[0]))

    def test_a_residue_left_as_an_alpha_carbon_is_not_counted_as_built(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """A lone residue gets no backbone: it can be the other side of a contact, never ours."""
        import dodo.construct.ca_trace as trace_module

        masks: list[np.ndarray] = []
        real = trace_module.leftover_contacts

        def counting(model, built):
            masks.append(np.array(built))
            return real(model, built)

        monkeypatch.setattr(trace_module, "leftover_contacts", counting)
        numbers = [*range(1, 11), 12, *range(14, 21)]
        report = rebuild_backbone(_ca_structure([("A", numbers, _helix(18))]), progress=False)
        assert [s.built for s in report.segments] == [True, False, True]
        (built,) = masks
        assert built.tolist() == [True] * 10 + [False] + [True] * 7
        # Its alpha carbon is 2.4 A from the carbon before it, as a bonded neighbour's is, and
        # the validator does not call that a contact; nor does the report.
        assert report.n_contacts == len(_two_atom_findings(report.models[0])) == 0


class TestParallel:
    def test_choose_workers(self) -> None:
        from dodo.construct.ca_trace import choose_workers

        assert choose_workers(1, n_frames=100) == 1
        assert choose_workers(4, n_frames=2) == 2
        assert choose_workers(None, n_frames=1, seconds_per_frame=10.0) == 1
        assert choose_workers(None, n_frames=100) == 1  # neither size nor timing: no pool
        # Twenty frames at 50 ms each -- four times what a tidy 140-residue frame costs, which
        # is about 12 ms -- are a second of work, not worth a pool.
        assert choose_workers(None, n_frames=20, seconds_per_frame=0.05) == 1
        # Twenty 140-residue frames are not obviously worth it from their size alone ...
        assert choose_workers(None, n_frames=20, n_residues=140) == 1
        cpus = os.cpu_count() or 1
        if cpus >= 2:
            # ... but eight frames of a 7,781-residue assembly are, before any frame is timed,
            # and then every frame goes to the pool -- given what a residue of THIS trace
            # costs. (This line used to pass no rate and rely on a constant inside
            # choose_workers; the io work replaced that constant with a rate measured on the
            # trace in hand, and with no measurement the answer is serial. Its own cases are in
            # test_ca_trace_plumbing.py.)
            assert choose_workers(None, n_frames=8, n_residues=7781) == 1
            sized = choose_workers(None, n_frames=8, n_residues=7781, seconds_per_residue=130e-6)
            assert sized == min(cpus, 8)
            # Twenty frames at 0.35 s each -- what a frame of a 2,414-residue protein costs
            # (p300 as a trace: 345 ms): worth a pool for the nineteen that remain.
            assert choose_workers(None, n_frames=20, seconds_per_frame=0.35) == min(cpus, 19)
            assert choose_workers(None, n_frames=200, seconds_per_frame=0.05) == min(cpus, 199)
        for bad in (0, -1, 2.0, True, "4"):
            with pytest.raises(InvalidParameterError, match="workers"):
                choose_workers(bad, n_frames=10)  # type: ignore[arg-type]

    def test_the_kernel_is_brought_up_before_the_first_frame_is_timed(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The frame timed to decide on a pool must not carry the kernel's one-off start-up.

        MEASURED in a fresh process on a 140-residue chain: the first frame took 0.17-0.18 s
        against 0.043 s for every later one, the difference being numba's import and the load of
        the compiled kernel from its cache -- costs of the process, not of a frame. Twenty such
        frames (0.9 s of work) were handed to eighteen processes on the strength of it.
        """
        import dodo.construct.ca_trace as trace_module

        order: list[str] = []
        real_warm = trace_module._warm_kernel
        real_build = trace_module._build_frame_outcome
        real_choose = trace_module.choose_workers

        def warm() -> None:
            order.append("warm")
            real_warm()

        def build(*args, **kwargs):
            order.append("frame")
            return real_build(*args, **kwargs)

        def choose(workers, **kwargs):
            if kwargs.get("seconds_per_frame") is not None:
                order.append("timed")
                return 1  # stay in this process, so every frame goes through `build` above
            return real_choose(workers, **kwargs)

        monkeypatch.setattr(trace_module, "_warm_kernel", warm)
        monkeypatch.setattr(trace_module, "_build_frame_outcome", build)
        monkeypatch.setattr(trace_module, "choose_workers", choose)
        _, pdb, _ = _six_models(tmp_path)

        rebuild_backbone(pdb, progress=False)
        assert order == ["warm", "frame", "timed", "frame", "frame", "frame", "frame", "frame"]

        # Nothing is timed when the caller fixed the count, when there is one frame, or when
        # there is no refinement for the kernel to serve: no warm-up either.
        for kwargs in (
            {"workers": 1},
            {"frames": [0]},
            {"refine": False},
        ):
            order.clear()
            rebuild_backbone(pdb, progress=False, **kwargs)
            assert "warm" not in order, kwargs

    def test_warming_loads_every_compiled_entry_point(self) -> None:
        """In a fresh interpreter: nothing compiled before, everything the build calls after."""
        pytest.importorskip("numba")
        import subprocess
        import sys

        script = (
            "import sys\n"
            "from dodo.construct import ca_trace\n"
            "assert 'dodo.construct.backbone_kernel' not in sys.modules, 'loaded at import'\n"
            "ca_trace._warm_kernel()\n"
            "from dodo.construct import backbone_kernel as kernel\n"
            "for name in ('sweep_region', 'region_energy', '_neighbour_indices_grid'):\n"
            "    assert getattr(kernel, name).signatures, name\n"
            "print('warm')\n"
        )
        done = subprocess.run(
            [sys.executable, "-c", script], capture_output=True, text=True, timeout=300, check=False
        )
        assert done.returncode == 0, done.stderr
        assert done.stdout.strip() == "warm"

    def test_warming_changes_no_frame(self, tmp_path: Path) -> None:
        """The same models whether the first frame was timed (and the kernel warmed) or not."""
        _, pdb, _ = _six_models(tmp_path)
        decided = rebuild_backbone(pdb, progress=False)
        fixed = rebuild_backbone(pdb, workers=1, progress=False)
        for a, b in zip(decided.models, fixed.models, strict=True):
            assert np.array_equal(a.xyz, b.xyz)

    def test_parallel_and_serial_builds_are_bit_identical(self, tmp_path: Path) -> None:
        """Frames are independent, so the pool must reproduce the serial result exactly."""
        if (os.cpu_count() or 1) < 2:
            pytest.skip("one CPU")
        _, pdb, _ = _six_models(tmp_path)
        serial = rebuild_backbone(pdb, workers=1, progress=False)
        parallel = rebuild_backbone(pdb, workers=2, progress=False)
        assert serial.workers == 1
        assert parallel.workers == 2
        assert "built in parallel by 2 processes" in parallel.summary()
        for a, b in zip(serial.models, parallel.models, strict=True):
            assert np.array_equal(a.xyz, b.xyz)
            assert np.array_equal(a.atom_name, b.atom_name)
            assert np.array_equal(a.residue_number, b.residue_number)
            assert [c.chain_id for c in a.chains] == [c.chain_id for c in b.chains]
            assert [(d.span.start, d.span.stop, d.rebuilt) for d in a.domains] == [
                (d.span.start, d.span.stop, d.rebuilt) for d in b.domains
            ]

    def test_a_missing_compiled_kernel_is_named_in_the_report(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Refinement falls back to numpy silently when the kernel cannot import; the report speaks.

        Measured cause: a stray ``timeit.py`` next to a script shadowed the standard-library
        module numba imports, and every frame took ten times longer with nothing to show why.
        """
        import sys

        import dodo.construct.backbone_refine as refine_module

        monkeypatch.setattr(refine_module._load_kernel, "_cached", None, raising=False)
        monkeypatch.setitem(sys.modules, "dodo.construct.backbone_kernel", None)
        report = rebuild_backbone(SYNUCLEIN, progress=False)
        assert any("compiled refinement kernel could not be imported" in n for n in report.notes)
        # "tens of", not "ten": the compiled path is 2.2x faster than when this was written, so
        # the same numpy path is now 14x to 47x behind it (backbone_refine.NUMPY_PATH_COST).
        assert "tens of times slower" in report.summary()
        assert report.n_numpy_refinements == report.n_refinements == 1
        unrefined = rebuild_backbone(SYNUCLEIN, refine=False, progress=False)
        assert not any("kernel" in n for n in unrefined.notes)
        assert unrefined.n_refinements == 0

    def test_a_segment_too_crowded_for_the_kernel_is_named_in_the_report(self) -> None:
        """A fallback of ONE segment, with the kernel imported and working, is reported too.

        The report used to ask only whether the kernel module imports. A segment whose atoms
        overflow the kernel's neighbour tables is refined on the numpy path all the same -- ten
        times slower -- and that showed nowhere. Worse, when it was the segment's OWN atoms that
        overflowed, nothing fell back at all: the build died on an error advising
        ``backend='numpy'``, which this command has no argument for.
        """
        pytest.importorskip("numba")
        import dodo.construct.backbone_refine as refine_module

        assert refine_module._load_kernel() is not None
        report = rebuild_backbone(
            _ca_structure([("A", list(range(1, 71)), _phantom_globule(70, 11.0, 2))]),
            adjust_ca="off",  # the crowding is the point, and the default would move it apart
            progress=False,
        )
        assert report.n_refinements == 1
        assert report.n_numpy_refinements == 1
        fell_back = [n for n in report.notes if "fell back to the pure-numpy path" in n]
        assert len(fell_back) == 1
        assert "1 of 1 segment refinement(s)" in fell_back[0]
        assert "neighbours within its clash shell" in fell_back[0]
        assert "chain A: 1-70" in fell_back[0]
        assert "tens of times slower" in report.summary()
        assert not any("could not be imported" in n for n in report.notes)
        assert np.all(np.isfinite(report.models[0].xyz))

    def test_a_trace_the_kernel_handles_reports_no_fallback(self) -> None:
        pytest.importorskip("numba")
        structure = _ca_structure(
            [("A", list(range(1, 41)), _helix(40)), ("B", [1, 2], _helix(2, offset=(30.0, 0, 0)))]
        )
        report = rebuild_backbone(structure, progress=False)
        assert report.n_refinements == 1  # the two-residue chain is placed, not refined
        assert report.n_numpy_refinements == 0
        assert report.n_unconverged == 0
        assert not any("numpy" in n for n in report.notes)

    def test_frames_built_in_workers_report_their_own_refinements(self, tmp_path: Path) -> None:
        """What a worker's refinement did comes back with its frame, not from the parent's view."""
        if (os.cpu_count() or 1) < 2:
            pytest.skip("one CPU")
        _, pdb, _ = _six_models(tmp_path)
        serial = rebuild_backbone(pdb, workers=1, progress=False)
        parallel = rebuild_backbone(pdb, workers=2, progress=False)
        assert parallel.workers == 2
        assert parallel.n_refinements == serial.n_refinements == 6
        assert parallel.n_numpy_refinements == serial.n_numpy_refinements
        assert parallel.n_peptide_bonds == serial.n_peptide_bonds == 6 * 139
        assert parallel.n_peptide_bonds_outside == serial.n_peptide_bonds_outside
        assert parallel.n_cis_units == serial.n_cis_units

    def test_workers_is_validated_before_anything_is_read(self, tmp_path: Path) -> None:
        with pytest.raises(InvalidParameterError, match="workers"):
            rebuild_backbone(tmp_path / "absent.pdb", workers=0, progress=False)


# ---------------------------------------------------------------------------
# Trajectories
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def xtclib_available() -> None:
    pytest.importorskip("xtclib")


@pytest.mark.usefixtures("xtclib_available")
class TestTrajectory:
    def test_one_model_per_selected_frame_with_the_frames_own_alpha_carbons(self) -> None:
        from dodo.io.xtc import read_xtc

        report = rebuild_backbone(
            SYNUCLEIN,
            trajectory=SYNUCLEIN_XTC,
            frames=slice(0, 20, 4),
            adjust_ca="off",
            progress=False,
        )
        assert report.n_frames == 5
        assert report.frame_indices == (0, 4, 8, 12, 16)
        assert report.trajectory is not None
        assert report.trajectory.time.tolist() == [0.0, 4.0, 8.0, 12.0, 16.0]
        frames = read_xtc(SYNUCLEIN_XTC, frames=[0, 4, 8, 12, 16])
        for model, frame in zip(report.models, frames.xyz, strict=True):
            assert np.array_equal(model.ca_xyz, frame)
            assert _counts(model) == {"N": 140, "CA": 140, "C": 140, "O": 140}
        assert "5 frame(s)" in report.summary()

    def test_the_topology_files_coordinates_are_not_a_model(self) -> None:
        report = rebuild_backbone(SYNUCLEIN, trajectory=SYNUCLEIN_XTC, frames=[3], progress=False)
        assert report.n_frames == 1
        assert not np.allclose(report.models[0].ca_xyz, read_structure(SYNUCLEIN).xyz, atol=0.5)

    def test_models_write_as_frames_even_when_there_is_one(self, tmp_path: Path) -> None:
        many = rebuild_backbone(
            SYNUCLEIN, trajectory=SYNUCLEIN_XTC, frames=slice(0, 3), progress=False
        )
        many.write(tmp_path / "many.pdb")
        lines = (tmp_path / "many.pdb").read_text().splitlines()
        assert sum(line.startswith("MODEL") for line in lines) == 3
        assert read_structure(tmp_path / "many.pdb", model=3).n_atoms == 560
        one = rebuild_backbone(SYNUCLEIN, trajectory=SYNUCLEIN_XTC, frames=[0], progress=False)
        one.write(tmp_path / "one.pdb")
        assert (
            sum(
                line.startswith("MODEL") for line in (tmp_path / "one.pdb").read_text().splitlines()
            )
            == 1
        )

    def test_xtc_output_with_its_topology(self, tmp_path: Path) -> None:
        from dodo.io.xtc import read_xtc

        report = rebuild_backbone(
            SYNUCLEIN, trajectory=SYNUCLEIN_XTC, frames="3:20:5", adjust_ca="off", progress=False
        )
        assert report.frame_indices == (3, 8, 13, 18)
        written = report.write(tmp_path / "out.xtc")
        assert written == [tmp_path / "out.xtc", tmp_path / "out.pdb"]
        back = read_xtc(tmp_path / "out.xtc")
        assert back.n_frames == 4
        assert back.n_atoms == 560
        # The input's own time stamps, steps and cells travel with the frames -- a strided
        # selection, so the defaults (0, 1, 2, ...) would be caught if they were written instead.
        assert report.trajectory is not None
        assert back.time.tolist() == [3.0, 8.0, 13.0, 18.0]
        assert np.array_equal(back.time, report.trajectory.time)
        assert np.array_equal(back.step, report.trajectory.step)
        assert np.array_equal(back.box, report.trajectory.box)
        for model, frame in zip(report.models, back.xyz, strict=True):
            # Alpha carbons came off the XTC grid and go back on it exactly; placed atoms are
            # quantised to the format's half-step of 0.005 A, plus float32 storage (~1e-6 A).
            assert np.array_equal(frame[model.ca_indices], model.ca_xyz)
            assert np.max(np.abs(frame - model.xyz)) <= 0.005 + 1e-5
        topology = read_structure(tmp_path / "out.pdb")
        assert topology.n_atoms == 560
        assert np.array_equal(topology.atom_name, report.models[0].atom_name)
        mdtraj = pytest.importorskip("mdtraj")
        loaded = mdtraj.load_xtc(str(tmp_path / "out.xtc"), top=str(tmp_path / "out.pdb"))
        assert (loaded.n_frames, loaded.n_atoms) == (4, 560)

    def test_the_topology_is_never_written_over_an_input(self, tmp_path: Path) -> None:
        import shutil

        local_pdb = tmp_path / "out.pdb"
        shutil.copy(SYNUCLEIN, local_pdb)
        local_xtc = tmp_path / "traj.xtc"
        shutil.copy(SYNUCLEIN_XTC, local_xtc)
        report = rebuild_backbone(local_pdb, trajectory=local_xtc, frames=[0], progress=False)
        with pytest.raises(InvalidParameterError, match="input structure"):
            report.write(tmp_path / "out.xtc")  # default topology is out.pdb == the input
        with pytest.raises(InvalidParameterError, match="trajectory path itself"):
            report.write(tmp_path / "x.xtc", topology_path=tmp_path / "x.xtc")
        with pytest.raises(InvalidParameterError, match="input trajectory"):
            report.write(tmp_path / "x.xtc", topology_path=local_xtc)
        with pytest.raises(InvalidParameterError, match="input trajectory"):
            report.write(local_xtc)
        with pytest.raises(InvalidParameterError, match="input structure"):
            report.write(tmp_path / "x.xtc", topology_path=local_pdb)
        if (tmp_path / "OUT.PDB").exists():
            # Case-insensitive volume (macOS default): a different spelling is the same file.
            with pytest.raises(InvalidParameterError, match="input structure"):
                report.write(tmp_path / "x.xtc", topology_path=tmp_path / "OUT.PDB")
        written = report.write(tmp_path / "out.xtc", topology_path=tmp_path / "top.pdb")
        assert written == [tmp_path / "out.xtc", tmp_path / "top.pdb"]
        assert local_pdb.read_bytes() == SYNUCLEIN.read_bytes()
        assert local_xtc.read_bytes() == SYNUCLEIN_XTC.read_bytes()

    def test_hydrogens_are_kept_so_an_all_atom_trajectory_matches(self, tmp_path: Path) -> None:
        """A topology with hydrogens plus a trajectory over every atom maps down to the CAs."""
        from dodo.io.xtc import write_xtc

        helix = _helix(6)
        xyz = np.empty((12, 3))
        xyz[0::2] = helix
        xyz[1::2] = helix + np.array([0.0, 0.0, 1.0])
        structure = Structure.from_atom_records(
            xyz=xyz,
            atom_name=["CA", "HA"] * 6,
            element=["C", "H"] * 6,
            residue_name=["ALA"] * 12,
            residue_number=[n for n in range(1, 7) for _ in range(2)],
            chain_id=["A"] * 12,
        )
        pdb = tmp_path / "with_h.pdb"
        write_pdb(structure, pdb)
        frames = np.stack([xyz, xyz + 5.0])
        xtc = tmp_path / "with_h.xtc"
        write_xtc(frames, xtc)
        report = rebuild_backbone(pdb, trajectory=xtc, progress=False)
        assert report.n_frames == 2
        assert report.trace.n_dropped_atoms == 6
        assert np.max(np.abs(report.models[1].ca_xyz - (helix + 5.0))) < 0.006

    def test_an_unmatched_atom_count_is_refused(self, tmp_path: Path) -> None:
        from dodo.io.xtc import write_xtc

        xtc = tmp_path / "seven.xtc"
        write_xtc(np.zeros((1, 7, 3)), xtc)
        with pytest.raises(StructureFileError, match="7 atoms per frame"):
            rebuild_backbone(SYNUCLEIN, trajectory=xtc, progress=False)

    def test_segments_are_fixed_once_for_the_whole_trajectory(self, tmp_path: Path) -> None:
        from dodo.io.xtc import write_xtc

        base = _helix(30)
        stretched = base.copy()
        stretched[15:] += np.array([12.0, 0.0, 0.0])
        structure = _ca_structure([("A", list(range(1, 31)), base)])
        pdb = tmp_path / "trace.pdb"
        write_pdb(structure, pdb)
        transient = tmp_path / "transient.xtc"
        write_xtc(np.stack([stretched, base, base]), transient)
        report = rebuild_backbone(pdb, trajectory=transient, progress=False)
        assert len(report.segments) == 1
        assert len({model.n_atoms for model in report.models}) == 1
        assert report.n_long_bonds >= 1  # the stretched frame is built across, and counted
        persistent = tmp_path / "persistent.xtc"
        write_xtc(np.stack([stretched] * 3), persistent)
        assert len(rebuild_backbone(pdb, trajectory=persistent, progress=False).segments) == 2


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------


class TestCli:
    def test_help_lists_the_command(self, capsys: pytest.CaptureFixture[str]) -> None:
        assert main([]) == 0
        assert "add-backbone" in capsys.readouterr().out

    def test_a_structure_in_a_structure_out(self, tmp_path: Path) -> None:
        out = tmp_path / "out.pdb"
        assert main(["add-backbone", str(SYNUCLEIN), "-o", str(out), "-q"]) == 0
        back = read_structure(out)
        assert _counts(back) == {"N": 140, "CA": 140, "C": 140, "O": 140}
        assert not any(line.startswith("MODEL") for line in out.read_text().splitlines())

    def test_report_goes_to_stderr(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        assert main(["add-backbone", str(SYNUCLEIN), "-o", str(tmp_path / "out.pdb")]) == 0
        captured = capsys.readouterr()
        assert "140/140 residue(s) given a full backbone" in captured.err
        assert "wrote" in captured.err
        assert captured.out == ""

    def test_a_lone_residue_exits_two(self, tmp_path: Path) -> None:
        numbers = [*range(1, 11), 12, *range(14, 21)]
        pdb = tmp_path / "lone.pdb"
        write_pdb(_ca_structure([("A", numbers, _helix(18))]), pdb)
        assert main(["add-backbone", str(pdb), "-o", str(tmp_path / "out.pdb"), "-q"]) == 2

    def test_ignore_numbering_and_no_refine_pass_through(self, tmp_path: Path) -> None:
        pdb = tmp_path / "gap.pdb"
        write_pdb(_ca_structure([("A", [*range(1, 16), *range(20, 35)], _helix(30))]), pdb)
        out = tmp_path / "out.pdb"
        assert main(["add-backbone", str(pdb), "-o", str(out), "-q"]) == 0
        split = read_structure(out)
        assert np.linalg.norm(_atom_of(split, 14, "C") - _atom_of(split, 15, "N")) > 2.0
        assert (
            main(
                [
                    "add-backbone",
                    str(pdb),
                    "-o",
                    str(out),
                    "-q",
                    "--ignore-numbering",
                    "--no-refine",
                ]
            )
            == 0
        )
        joined = read_structure(out)
        assert np.linalg.norm(_atom_of(joined, 14, "C") - _atom_of(joined, 15, "N")) == (
            pytest.approx(C_N_PEPTIDE_BOND_LENGTH, abs=0.002)
        )

    def test_refusals_happen_before_anything_is_built(self, tmp_path: Path) -> None:
        import shutil

        local = tmp_path / "model.pdb"
        shutil.copy(SYNUCLEIN, local)
        # Output over the input, a topology beside a non-XTC output, a nonsensical precision:
        # each exits 1 with nothing written and the input untouched.
        assert main(["add-backbone", str(local), "-o", str(local), "-q"]) == 1
        assert local.read_bytes() == SYNUCLEIN.read_bytes()
        out = tmp_path / "out.pdb"
        assert (
            main(["add-backbone", str(local), "-o", str(out), "--topology-out", "t.pdb", "-q"]) == 1
        )
        assert not out.exists()
        # A numeric argument out of range is refused by the PARSER, as a usage error (64), so
        # that the message is in command-line terms; it used to reach the library and come back
        # as a failed run (1). The library still refuses the same value for a Python caller.
        xtc_out = tmp_path / "out.xtc"
        with pytest.raises(SystemExit) as raised:
            main(["add-backbone", str(local), "-o", str(xtc_out), "--xtc-precision", "0", "-q"])
        assert raised.value.code == 64
        assert not xtc_out.exists()
        from dodo.io.xtc import write_xtc

        with pytest.raises(InvalidParameterError, match="precision"):
            write_xtc(np.zeros((1, 3, 3)), xtc_out, precision=0)
        assert not xtc_out.exists()

    def test_workers_flag_passes_through(self, tmp_path: Path) -> None:
        if (os.cpu_count() or 1) < 2:
            pytest.skip("one CPU")
        _, pdb, _ = _six_models(tmp_path)
        out = tmp_path / "out.pdb"
        assert main(["add-backbone", str(pdb), "-o", str(out), "-j", "2", "-q"]) == 0
        assert sum(line.startswith("MODEL") for line in out.read_text().splitlines()) == 6
        # Out of range: a usage error from the parser (64), where it used to be a failed run
        # (1) -- and still refused by the library itself for a Python caller.
        with pytest.raises(SystemExit) as raised:
            main(["add-backbone", str(pdb), "-o", str(out), "-j", "0", "-q"])
        assert raised.value.code == 64
        with pytest.raises(InvalidParameterError, match="workers"):
            rebuild_backbone(pdb, workers=0, progress=False)

    def test_the_two_cut_rules_flags_exclude_each_other(self, tmp_path: Path) -> None:
        with pytest.raises(SystemExit):
            main(
                [
                    "add-backbone",
                    str(SYNUCLEIN),
                    "-o",
                    str(tmp_path / "o.pdb"),
                    "--break-distance",
                    "3",
                    "--no-break-on-distance",
                ]
            )

    def test_frames_apply_to_the_models_of_the_file(self, tmp_path: Path) -> None:
        """A single-model file has one model: frame 0 builds, frame 5 does not exist."""
        out = tmp_path / "o.pdb"
        assert main(["add-backbone", str(SYNUCLEIN), "--frames", "0:2", "-o", str(out), "-q"]) == 0
        assert not any(line.startswith("MODEL") for line in out.read_text().splitlines())
        assert main(["add-backbone", str(SYNUCLEIN), "--frames", "5", "-o", str(out), "-q"]) == 1
        empty_out = tmp_path / "empty.pdb"
        assert (
            main(
                [
                    "add-backbone",
                    str(SYNUCLEIN),
                    "--frames",
                    "1:1",
                    "-o",
                    str(empty_out),
                    "-q",
                ]
            )
            == 1
        )
        assert not empty_out.exists()

    def test_a_bad_frame_specification_is_a_reported_error(self, tmp_path: Path) -> None:
        pytest.importorskip("xtclib")
        assert (
            main(
                [
                    "add-backbone",
                    str(SYNUCLEIN),
                    "-t",
                    str(SYNUCLEIN_XTC),
                    "--frames",
                    "a:b",
                    "-o",
                    str(tmp_path / "o.pdb"),
                    "-q",
                ]
            )
            == 1
        )

    def test_trajectory_to_multi_model_pdb(self, tmp_path: Path) -> None:
        pytest.importorskip("xtclib")
        out = tmp_path / "models.pdb"
        assert (
            main(
                [
                    "add-backbone",
                    str(SYNUCLEIN),
                    "-t",
                    str(SYNUCLEIN_XTC),
                    "--frames",
                    "0:20:10",
                    "-o",
                    str(out),
                    "-q",
                ]
            )
            == 0
        )
        lines = out.read_text().splitlines()
        assert sum(line.startswith("MODEL") for line in lines) == 2
        assert sum(line.startswith("ENDMDL") for line in lines) == 2

    def test_trajectory_to_xtc_writes_the_topology_too(self, tmp_path: Path) -> None:
        pytest.importorskip("xtclib")
        from dodo.io.xtc import read_xtc

        out = tmp_path / "models.xtc"
        assert (
            main(
                [
                    "add-backbone",
                    str(SYNUCLEIN),
                    "-t",
                    str(SYNUCLEIN_XTC),
                    "--frames",
                    "::5",
                    "-o",
                    str(out),
                    "--xtc-precision",
                    "10000",
                    "-q",
                ]
            )
            == 0
        )
        assert (tmp_path / "models.pdb").exists()
        back = read_xtc(out)
        assert (back.n_frames, back.n_atoms) == (4, 560)
