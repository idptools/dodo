"""Tests for the end-to-end rebuild pipeline and the CLI.

The pipeline is the layer v1 had and the first v2 attempt did not: everything below it was
separately usable, but nothing wired it together. These tests cover the wiring, and in
particular the two things that are easy to get wrong when assembling the pieces by hand --
supplying the outer anchors so junction angles stay constrainable, and drawing a fresh
dimension target per model so a multi-model run is an ensemble rather than one conformation
repeated.
"""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pytest

from dodo.cli import main
from dodo.constants import (
    BACKBONE_ANGLE_OBSERVED_MAX,
    BACKBONE_ANGLE_OBSERVED_MIN,
    C_O_BOND_LENGTH,
    CA_C_BOND_LENGTH,
    CA_CA_BOND_LENGTH,
    CA_CA_BOND_TOLERANCE,
    CA_CLASH_DISTANCE,
    N_CA_BOND_LENGTH,
)
from dodo.construct.pipeline import build_from_sequence, rebuild
from dodo.geometry.metrics import end_to_end, validate_ca_trace
from dodo.io import read_structure
from dodo.structure import DomainKind, Span, Structure
from dodo.validate import find_impossible_pairs, validate_bonds, validate_clashes

FIXTURES = Path(__file__).resolve().parents[1] / "data" / "structures"
DNMT3A = FIXTURES / "dnmt3a.pdb"

#: A generic disordered composition for the sequence-only path.
IDR_SEQUENCE = "SGQNTEKDRSGQNTPKAE" * 3


@pytest.mark.slow
class TestRebuild:
    def test_rebuilds_every_idr(self) -> None:
        report = rebuild(DNMT3A, seed=0)
        assert report.ok, report.summary()
        assert report.n_built > 0
        assert len(report.models) == 1

    def test_folded_domains_move_rigidly_and_are_never_rebuilt(self) -> None:
        """Folded-domain atoms are transformed, never regenerated.

        This test previously asserted folded-domain coordinates were bit-identical, which is
        the wrong invariant and hid the fact that step 3 of the algorithm was missing entirely.
        Folded domains DO move -- that is the whole point of repositioning them so a linker can
        reach its predicted dimensions -- they just move as rigid bodies. Their internal
        geometry must survive exactly; their position and orientation must not be assumed to.

        Loop residues are excluded, because a loop inside a folded domain IS rebuilt.
        """
        original = read_structure(DNMT3A)
        report = rebuild(DNMT3A, seed=0)
        rebuilt = report.models[0]

        for domain in rebuilt.domains:
            if domain.kind is not DomainKind.FOLDED:
                continue
            residues = np.arange(domain.span.start, domain.span.stop)
            in_loop = np.zeros(residues.size, dtype=bool)
            for loop in domain.loops:
                in_loop |= (residues >= loop.start) & (residues < loop.stop)

            before = original.ca_xyz[domain.span.slice][~in_loop]
            after = rebuilt.ca_xyz[domain.span.slice][~in_loop]
            if before.shape[0] < 2:
                continue
            # Distance to the domain's own centroid is invariant under any rigid motion, and
            # detects scaling, shearing or reflection.
            radii_before = np.linalg.norm(before - before.mean(axis=0), axis=1)
            radii_after = np.linalg.norm(after - after.mean(axis=0), axis=1)
            drift = float(np.abs(radii_before - radii_after).max())
            assert drift < 1e-6, f"{domain!r} was deformed, not moved: drift {drift:.2e} A"

    def test_repositioning_actually_happens(self) -> None:
        """Step 3 must run. Its absence is what made an earlier version's output wrong.

        AlphaFold packs domains joined by a long linker far closer than the linker predicts --
        measured, 2-3.6x closer on real models -- so if nothing moves, the linker is built into
        a gap that bears no relation to its sequence.
        """
        report = rebuild(DNMT3A, seed=0)
        assert report.placements, "no folded domains were considered for repositioning"
        moved = [p for p in report.placements if p.moved]
        assert moved, "no folded domain moved; step 3 did not run"
        for placement in moved:
            assert placement.target_separation is not None
            assert placement.achieved_separation == pytest.approx(
                placement.target_separation, abs=0.5
            ), str(placement)

    def test_linkers_reach_their_predicted_dimensions(self) -> None:
        """The point of the whole exercise: a connecting IDR ends up the right size."""
        report = rebuild(DNMT3A, seed=0)
        connecting = [
            o
            for o in report.outcomes
            if o.built and o.target is not None and o.requested_end_to_end is not None
        ]
        assert connecting
        for outcome in connecting:
            error = abs(outcome.achieved_end_to_end - outcome.requested_end_to_end)
            relative = error / outcome.requested_end_to_end
            assert relative < 0.15, str(outcome)

    def test_loops_are_rebuilt(self) -> None:
        """Loops are a distinct region type and must actually be built.

        An earlier version identified them and then only ever rebuilt IDRs, so loops were
        reported in the region assignment and then silently left alone.
        """
        report = rebuild(DNMT3A, seed=0)
        has_loops = any(d.loops for d in report.models[0].domains)
        assert has_loops, "fixture needs a folded domain with a loop for this to mean anything"
        assert any("loop" in (o.reason or "") or o.target is None for o in report.outcomes), (
            "no loop appears in the outcomes; loops are not being rebuilt"
        )

    def test_rebuilt_regions_contain_only_alpha_carbons(self) -> None:
        """A rebuilt region is CA-only; a folded domain keeps every atom.

        Regression test for a bug that was visible in a viewer. set_ca_xyz() writes only alpha
        carbons, so the N/C/O and side-chain atoms of a rebuilt residue stayed at their original
        AlphaFold positions while the CA moved. Measured on p300, that left each rebuilt residue
        split across ~93 A: the writer then emitted a CONECT record bonding N to CA over that
        distance, which renders as a long spurious straight line, and the orphaned atoms trailed
        along the region's old path as disconnected dots.
        """
        report = rebuild(DNMT3A, seed=0, backbone=False)
        structure = report.models[0]
        for domain in structure.domains:
            atoms = structure.atom_slice_for_residues(domain.span.start, domain.span.stop)
            names = set(structure.atom_name[atoms].tolist())
            if domain.kind is DomainKind.IDR and domain.rebuilt:
                assert names == {"CA"}, f"{domain!r} kept non-CA atoms: {sorted(names)}"
            elif domain.kind is DomainKind.FOLDED and not domain.loops:
                assert len(names) > 4, f"{domain!r} lost its side chains: {sorted(names)}"

    def test_no_residue_is_split_across_two_locations(self) -> None:
        """Every atom stays near its own alpha carbon.

        The direct assertion of the defect above: a residue's furthest heavy atom is ~6-7 A from
        its CA (arginine's terminal nitrogens). Anything in the tens or hundreds means the
        residue's atoms did not move together.
        """
        report = rebuild(DNMT3A, seed=0)
        structure = report.models[0]
        worst = 0.0
        for residue in range(structure.n_residues):
            atoms = structure.atom_slice_for_residues(residue, residue + 1)
            names = structure.atom_name[atoms]
            if "CA" not in names:
                continue
            coords = structure.xyz[atoms]
            ca = coords[list(names).index("CA")]
            worst = max(worst, float(np.linalg.norm(coords - ca, axis=1).max()))
        assert worst < 10.0, f"a residue's atoms are {worst:.1f} A apart; it was split"

    def test_conect_records_are_all_physical_bonds(self, tmp_path: Path) -> None:
        """No CONECT record may span more than a real bond.

        CA-CA is 3.81 A and every other bond DODO writes is shorter, so anything much above
        that means CONECT is bonding the wrong atoms -- which is what a split residue produced.
        """
        from dodo.io import write_pdb

        report = rebuild(DNMT3A, seed=0)
        out = tmp_path / "conect.pdb"
        write_pdb(report.models, out, conect=True)

        positions: dict[int, np.ndarray] = {}
        bonds: list[tuple[int, int]] = []
        for line in out.read_text().splitlines():
            if line.startswith(("ATOM", "HETATM")):
                positions[int(line[6:11])] = np.array(
                    [float(line[30:38]), float(line[38:46]), float(line[46:54])]
                )
            elif line.startswith("CONECT"):
                origin = int(line[6:11])
                for column in range(11, min(len(line), 31), 5):
                    field = line[column : column + 5].strip()
                    if field:
                        bonds.append((origin, int(field)))

        assert bonds, "no CONECT records were written"
        lengths = np.array(
            [
                np.linalg.norm(positions[a] - positions[b])
                for a, b in bonds
                if a in positions and b in positions
            ]
        )
        assert lengths.max() < 4.5, (
            f"longest CONECT bond is {lengths.max():.1f} A; CONECT is bonding distant atoms"
        )

    def test_regions_are_not_reassigned_after_repositioning(self) -> None:
        """The reported assignment must match the model's actual domains.

        Region identification reads the coordinates, and repositioning moves folded domains
        apart -- which changes their contact density. Re-assigning afterwards shifted a p300
        domain's bounds from 569-650 to 570-644, so the anchors that drove the placement were
        no longer the anchors built against.
        """
        report = rebuild(DNMT3A, seed=0)
        reported = [(d.kind, d.span.start, d.span.stop) for d in report.assignments[0].domains]
        actual = [(d.kind, d.span.start, d.span.stop) for d in report.models[0].domains]
        assert reported == actual

    def test_rebuilt_regions_are_physically_valid(self) -> None:
        """Every rebuilt region passes the clash-aware gate, junctions included.

        Validated over the region *plus its flanking anchors*, because the junction angles
        belong to the assembled chain rather than to the region in isolation -- which is
        exactly the distinction the pre-rewrite code missed.
        """
        report = rebuild(DNMT3A, seed=0)
        structure = report.models[0]
        for domain in structure.domains:
            if domain.kind is not DomainKind.IDR or not domain.rebuilt:
                continue
            start = domain.span.n_anchor if domain.span.n_anchor is not None else domain.span.start
            stop = (
                domain.span.c_anchor + 1 if domain.span.c_anchor is not None else domain.span.stop
            )
            trace = structure.ca_xyz[start:stop]
            report_ = validate_ca_trace(trace, residue_offset=start)
            assert report_.ok, f"{domain!r}: {report_.describe()}"

    def test_a_single_model_hits_the_target(self) -> None:
        """One model should reach the predicted dimension, not a random draw around it."""
        report = rebuild(DNMT3A, seed=0)
        built = [o for o in report.outcomes if o.built and o.target is not None]
        assert built
        for outcome in built:
            assert outcome.requested_end_to_end == pytest.approx(
                outcome.target.end_to_end, rel=1e-9
            )

    def test_multiple_models_are_an_ensemble(self) -> None:
        """The headline scientific fix: models must scatter around the predicted mean.

        v1 placed folded domains once outside the model loop and targeted only the mean, so
        every model shared one arrangement and essentially one end-to-end distance. Measured on
        the first v2 engine, CV of Re across conformers was 0.006-0.045 where a matched physical
        reference gives 0.35-0.48 -- sixty models of a 200-residue IDR spanning 1.9 A of
        extension is one conformation sampled sixty times.
        """
        report = rebuild(DNMT3A, n_models=6, seed=1)
        assert len(report.models) == 6

        terminal = [
            d
            for d in report.models[0].domains
            if d.kind is DomainKind.IDR and d.span.is_terminal and len(d) > 20
        ]
        assert terminal, "fixture needs a long free-ended IDR for this test to mean anything"
        span = terminal[0].span

        distances = np.array([end_to_end(model.ca_xyz[span.slice]) for model in report.models])
        cv = float(distances.std() / distances.mean())
        assert cv > 0.15, f"models barely differ (CV {cv:.3f}); this is not an ensemble"

    def test_models_are_independent_of_each_other(self) -> None:
        """A failure or an odd conformation in one model must not affect the next."""
        report = rebuild(DNMT3A, n_models=3, seed=2)
        coords = [m.xyz for m in report.models]
        assert not np.array_equal(coords[0], coords[1])
        assert not np.array_equal(coords[1], coords[2])

    def test_is_reproducible(self) -> None:
        first = rebuild(DNMT3A, n_models=2, seed=7)
        second = rebuild(DNMT3A, n_models=2, seed=7)
        for a, b in zip(first.models, second.models, strict=True):
            assert np.array_equal(a.xyz, b.xyz)

    def test_different_seeds_differ(self) -> None:
        first = rebuild(DNMT3A, seed=1)
        second = rebuild(DNMT3A, seed=2)
        assert not np.array_equal(first.models[0].xyz, second.models[0].xyz)

    @pytest.mark.parametrize("mode", ["compact", "predicted", "expanded"])
    def test_modes_change_the_target(self, mode: str) -> None:
        report = rebuild(DNMT3A, mode=mode, seed=0)
        built = [o for o in report.outcomes if o.built and o.target is not None]
        assert built
        assert all(o.target.mode == mode for o in built)

    def test_accepts_an_already_parsed_structure(self) -> None:
        structure = read_structure(DNMT3A)
        report = rebuild(structure, seed=0)
        assert report.ok

    def test_report_carries_the_region_assignment(self) -> None:
        report = rebuild(DNMT3A, seed=0)
        assert report.assignments
        assert "chain A" in report.assignments[0].describe()

    def test_zero_models_rejected(self) -> None:
        with pytest.raises(ValueError, match="at least 1"):
            rebuild(DNMT3A, n_models=0)

    def test_unknown_engine_rejected(self) -> None:
        with pytest.raises(ValueError, match="Unknown engine"):
            rebuild(DNMT3A, engine="magic")


class TestAnchorObstacles:
    """The anchor of a rebuilt region is only *partly* exempt from clash checking.

    Exempting the whole anchor residue looks conservative and is not. The first rebuilt
    residue is bonded to the anchor's CA but has no bonded relationship to the anchor's side
    chain, so a blanket exemption let the walk place a CA straight through it -- producing
    overlaps at 0.871 A (LEU CD1), 0.937 A (ASN ND2) and 0.944 A (LYS CD) in output that
    every other check called clean. Those are below the shortest bond in any protein.
    """

    def test_anchor_backbone_is_exempt_but_side_chain_is_not(self) -> None:
        from dodo.construct.pipeline import _obstacles_for_span
        from dodo.regions import assign_regions

        structure = read_structure(DNMT3A)
        assign_regions(structure)
        # Mark everything placed, so the obstacle set is limited only by the exemptions.
        # `placed`, not `rebuilt`: the obstacle set is about final coordinates, not provenance.
        for domain in structure.domains:
            domain.placed = True
        span = next(
            d.span
            for d in structure.domains
            if d.kind is DomainKind.IDR and d.span.c_anchor is not None
        )
        anchor = span.c_anchor
        assert anchor is not None

        obstacles = _obstacles_for_span(structure, span)
        assert obstacles is not None
        present = {tuple(np.round(row, 4)) for row in obstacles}

        atoms = structure.atom_slice_for_residues(anchor, anchor + 1)
        names = [str(n) for n in structure.atom_name[atoms]]
        coords = structure.xyz[atoms]
        # A residue with a side chain, or the assertion below proves nothing.
        assert any(n not in ("N", "CA", "C", "O") for n in names)

        for name, xyz in zip(names, coords, strict=True):
            key = tuple(np.round(xyz, 4))
            if name in ("N", "CA", "C", "O"):
                assert key not in present, f"anchor backbone {name} must be exempt"
            else:
                assert key in present, f"anchor side-chain {name} must remain an obstacle"

    def test_the_alpha_carbon_exemption_is_unconditional(self) -> None:
        """Always exempt, and separately from the discretionary backbone exemption.

        A rebuilt region is bonded to its anchors' alpha carbons. Treating those as obstacles
        would make every valid attachment register as a clash, so there is no version of the
        algorithm without this exemption -- it is not a trade-off to be tuned.
        """
        from dodo.constants import ANCHOR_ALWAYS_EXEMPT_ATOMS, ANCHOR_EXEMPT_ATOMS

        assert frozenset({"CA"}) == ANCHOR_ALWAYS_EXEMPT_ATOMS
        # The discretionary set is the anchor BACKBONE. It happens to contain CA as well, which
        # is harmless -- but the unconditional set is what guarantees the alpha carbon stays
        # exempt even when the backbone exemption is withheld.
        assert "CA" in ANCHOR_EXEMPT_ATOMS
        assert "N" not in ANCHOR_ALWAYS_EXEMPT_ATOMS, "N must be discretionary, not unconditional"

    def test_strict_pass_keeps_anchor_backbone_as_an_obstacle(self) -> None:
        """The strict setting exempts only the alpha carbons; the fallback adds the backbone."""
        from dodo.construct.pipeline import _obstacles_for_span
        from dodo.regions import assign_regions

        structure = read_structure(DNMT3A)
        assign_regions(structure)
        for domain in structure.domains:
            domain.placed = True
        span = next(
            d.span
            for d in structure.domains
            if d.kind is DomainKind.IDR and d.span.c_anchor is not None
        )
        anchor = span.c_anchor
        assert anchor is not None
        atoms = structure.atom_slice_for_residues(anchor, anchor + 1)
        names = [str(n) for n in structure.atom_name[atoms]]
        coords = structure.xyz[atoms]

        def present(*, exempt_backbone: bool) -> set[tuple[float, ...]]:
            obstacles = _obstacles_for_span(structure, span, exempt_anchor_backbone=exempt_backbone)
            assert obstacles is not None
            return {tuple(np.round(row, 4)) for row in obstacles}

        strict, relaxed = present(exempt_backbone=False), present(exempt_backbone=True)
        for name, xyz in zip(names, coords, strict=True):
            key = tuple(np.round(xyz, 4))
            if name == "CA":
                assert key not in strict, "the anchor CA must be exempt in BOTH passes"
                assert key not in relaxed
            elif name in ("N", "C", "O"):
                assert key in strict, f"strict pass must keep anchor {name} as an obstacle"
                assert key not in relaxed, f"fallback must exempt anchor {name}"
            else:
                assert key in strict, f"anchor side-chain {name} is never exempt"
                assert key in relaxed, f"anchor side-chain {name} is never exempt"

    def test_no_fixture_region_needs_the_relaxed_pass(self) -> None:
        """The strict pass is the normal case, not a formality that always fails.

        It used to fail every time: with the seam atoms in the request, the atom the first
        residue had to be within reach of was also an obstacle 3.2 A wide. Measured before
        pins, 52 of 52 regions on these three fixtures at seeds 1-4 were built relaxed, and
        this test's predecessor could only check that the note was worded properly. Counted at
        seeds 0-11 now: 0 of 156.
        """
        for name in ("dnmt3a", "arf19", "p300"):
            for seed in (0, 1, 2):
                report = rebuild(
                    FIXTURES / f"{name}.pdb", seed=seed, backbone=False, progress=False
                )
                assert report.n_built == len(report.outcomes)
                relaxed = [o for o in report.outcomes if o.relaxed_anchors]
                assert not relaxed, (name, seed, relaxed)
                assert "relaxed anchor exemption" not in report.summary()

    def test_a_region_that_needs_the_relaxed_pass_says_so(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Whenever the fallback is used it must be visible, not silent.

        Residues 843-845 of dnmt3a, cut out and rebuilt: three residues in a turn so tight that
        no point of the circle leaves the one between the pins bridgeable, and the two the walk
        then builds from the N-side pin cannot clear the backbone of the residues they close
        onto. Nothing is forced here -- the strict walk is watched failing on its own.
        """
        import dodo.construct.pipeline as pipeline

        real = pipeline._walk_to_target
        walks: list[tuple[int, bool]] = []

        def spy(**kwargs: object) -> object:
            result = real(**kwargs)
            walks.append((len(kwargs["obstacles"]), result[0] is not None))  # type: ignore[arg-type, index]
            return result

        monkeypatch.setattr(pipeline, "_walk_to_target", spy)
        _, report, outcome = _gap_rebuilt(843, 845)
        (strict, strict_built), (relaxed, relaxed_built) = walks
        assert not strict_built and relaxed_built
        assert relaxed < strict, "the walk that worked had fewer atoms to avoid"
        assert outcome.built and outcome.relaxed_anchors
        assert outcome.reason.startswith("built against a relaxed anchor exemption")
        summary = report.summary()
        assert "1 region(s) needed a relaxed anchor exemption to be buildable" in summary
        assert "843-845" in summary.split("needed a relaxed anchor exemption")[1]

    def test_proline_cd_is_exempt(self) -> None:
        """Proline's CD is bonded to its own backbone N, so it is 1-3 from the preceding C.

        Measured minimum to a neighbouring CA is 2.245 A -- below the clash distance, and
        legitimately so. It is the only side-chain atom with that exemption.
        """
        from dodo.constants import ANCHOR_EXEMPT_ATOMS, ANCHOR_EXEMPT_ATOMS_BY_RESIDUE

        assert "CD" in ANCHOR_EXEMPT_ATOMS_BY_RESIDUE["PRO"]
        assert "CD" not in ANCHOR_EXEMPT_ATOMS
        for residue in ("GLU", "GLN", "LYS", "ARG"):
            assert residue not in ANCHOR_EXEMPT_ATOMS_BY_RESIDUE

    @pytest.mark.slow
    def test_output_has_no_impossible_separations(self) -> None:
        """The end-to-end guard: no rebuilt structure may contain a sub-bond-length contact."""
        from dodo.validate import find_impossible_pairs

        for seed in (0, 1, 2, 3):
            report = rebuild(DNMT3A, seed=seed)
            pairs = find_impossible_pairs(report.models[0])
            assert not pairs, f"seed {seed}: {[p.message for p in pairs]}"


class TestBuildFromSequence:
    def test_builds_a_free_chain(self) -> None:
        report = build_from_sequence(IDR_SEQUENCE, seed=0)
        assert report.n_built == 1
        assert len(report.models) == 1
        assert report.models[0].n_residues == len(IDR_SEQUENCE)

    def test_sequence_round_trips(self) -> None:
        report = build_from_sequence(IDR_SEQUENCE, seed=0)
        assert report.models[0].sequence == IDR_SEQUENCE

    def test_geometry_is_valid(self) -> None:
        report = build_from_sequence(IDR_SEQUENCE, seed=0)
        assert validate_ca_trace(report.models[0].ca_xyz).ok

    def test_multiple_conformers_scatter(self) -> None:
        report = build_from_sequence(IDR_SEQUENCE, n_models=8, seed=3)
        distances = np.array([end_to_end(m.ca_xyz) for m in report.models])
        assert float(distances.std() / distances.mean()) > 0.15

    def test_is_reproducible(self) -> None:
        first = build_from_sequence(IDR_SEQUENCE, seed=5)
        second = build_from_sequence(IDR_SEQUENCE, seed=5)
        assert np.array_equal(first.models[0].xyz, second.models[0].xyz)

    @pytest.mark.parametrize("bad", ["", "   ", "ACDE FGH", "ACDE-1"])
    def test_malformed_sequence_rejected(self, bad: str) -> None:
        with pytest.raises(ValueError):
            build_from_sequence(bad)

    def test_an_unknown_engine_is_refused(self) -> None:
        with pytest.raises(ValueError, match="Use 'walk'"):
            build_from_sequence(IDR_SEQUENCE, engine="nonesuch")

    def test_ensemble_shares_a_centre_not_a_pinned_atom(self) -> None:
        """Models are centred on their centroids, not nailed together at one atom.

        The walk builds every free conformer in its own frame with residue 0 at the origin.
        Shipped like that, every model of a multi-model build had its first CA at exactly
        (0, 0, 0) and the ensemble fanned out from that one pinned point.
        """
        report = build_from_sequence(IDR_SEQUENCE, n_models=6, seed=7)
        assert report.n_built == 6
        first_cas = np.array([m.ca_xyz[0] for m in report.models])
        assert not np.allclose(first_cas, first_cas[0]), "first CA is pinned across models"
        for m in report.models:
            assert np.allclose(m.ca_xyz.mean(axis=0), 0.0, atol=1e-9)


class TestFullyDisorderedRebuildStaysPut:
    """A chain with no folded domain is rebuilt with no anchors, in the engine's own frame.

    The pipeline must land each model back on the input chain's centroid. Shipped without
    that, every model came out with its first CA at the engine's origin -- pinning the
    ensemble to (0, 0, 0) and abandoning wherever the input actually placed the chain.
    """

    def test_every_model_lands_on_the_input_centroid(self) -> None:
        source = build_from_sequence(IDR_SEQUENCE, seed=1, backbone=False).models[0]
        # Move the input well away from the origin so "kept where the input was" is
        # distinguishable from "left in the engine's origin frame".
        source.xyz += np.array([100.0, 50.0, -30.0])
        input_centroid = source.ca_xyz.mean(axis=0)

        report = rebuild(source, n_models=3, seed=2, progress=False)
        assert report.n_built == 3
        first_cas = np.array([m.ca_xyz[0] for m in report.models])
        assert not np.allclose(first_cas, first_cas[0]), "first CA is pinned across models"
        for m in report.models:
            assert np.allclose(m.ca_xyz.mean(axis=0), input_centroid, atol=1e-6)


def _two_chain_structure(centre_a: np.ndarray, centre_b: np.ndarray) -> Structure:
    """Build a synthetic two-chain input for the anchor-free placement tests.

    Chain A: a 60-residue helical CA globule at ``centre_a``, preset as folded.
    Chain B: a 54-residue CA ring centred on ``centre_b``, preset as one anchor-free IDR.
    """
    from dodo.regions import assign_regions_from_spec

    def helix(n: int, centre: np.ndarray) -> np.ndarray:
        t = np.arange(n)
        coords = np.stack([4.0 * np.cos(t * 1.75), 4.0 * np.sin(t * 1.75), t * 1.5], axis=1)
        return coords - coords.mean(axis=0) + centre

    def ring(n: int, centre: np.ndarray) -> np.ndarray:
        angles = np.arange(n) * 2 * np.pi / n
        coords = 32.7 * np.stack([np.cos(angles), np.sin(angles), np.zeros(n)], axis=1)
        return coords - coords.mean(axis=0) + centre

    n_a, n_b = 60, 54
    structure = Structure.from_atom_records(
        xyz=np.vstack([helix(n_a, centre_a), ring(n_b, centre_b)]),
        atom_name=["CA"] * (n_a + n_b),
        element=["C"] * (n_a + n_b),
        residue_name=["ALA"] * n_a + ["SER"] * n_b,
        residue_number=list(range(1, n_a + 1)) + list(range(1, n_b + 1)),
        chain_id=["A"] * n_a + ["B"] * n_b,
        source="synthetic two-chain",
    )
    assign_regions_from_spec(structure, {"A": [("folded", 1, n_a)], "B": [("idr", 1, n_b)]})
    return structure


class TestFreeRegionPlacementRespectsObstacles:
    """The clash guarantee for an anchor-free region is enforced at its FINAL position.

    The region is generated in the engine's own frame and landed on its input centroid
    afterwards. First shipped without that, the region was clash-checked at the world origin and
    translated away from everything the check saw: a disordered chain could be written
    straight through a folded partner while the report said built and ok.
    """

    def _min_inter_chain(self, model: Structure) -> float:
        a = model.ca_xyz[model.chains[0].span.slice]
        b = model.ca_xyz[model.chains[1].span.slice]
        return float(np.linalg.norm(a[:, None] - b[None], axis=-1).min())

    def test_built_regions_are_clash_free_where_they_land(self) -> None:
        from dodo.constants import CA_CLASH_DISTANCE

        # Both chains' input centroids coincide, so a landing that ignored the folded chain
        # would overlap it. Every model must either land clear or refuse to build.
        centre = np.array([50.0, 50.0, 50.0])
        structure = _two_chain_structure(centre, centre)
        report = rebuild(
            structure, strategy="preset", n_models=3, seed=3, backbone=False, progress=False
        )
        outcomes = [o for o in report.outcomes if o.chain_id == "B"]
        for model, outcome in zip(report.models, outcomes, strict=True):
            if outcome.built:
                assert self._min_inter_chain(model) >= CA_CLASH_DISTANCE
            else:
                b = model.chains[1].span.slice
                assert np.allclose(model.ca_xyz[b], structure.ca_xyz[b]), (
                    "an unbuilt region must keep its input coordinates"
                )

    def test_an_obstacle_at_the_world_origin_does_not_abort_the_build(self) -> None:
        from dodo.constants import CA_CLASH_DISTANCE

        # Real AlphaFold files have atoms within the clash distance of the world origin. That
        # must not matter to a region whose input position is 120 A away: the engine's
        # origin-frame guard fired here when world-frame obstacles were (wrongly) passed in.
        structure = _two_chain_structure(np.zeros(3), np.array([120.0, 0.0, 0.0]))
        # Put a chain-A atom exactly on the origin, the worst case for the old guard.
        shift = -structure.xyz[np.argmin(np.linalg.norm(structure.xyz[:60], axis=1))]
        structure.xyz[:60] += shift
        assert float(np.linalg.norm(structure.xyz[:60], axis=1).min()) < 1e-9

        report = rebuild(
            structure, strategy="preset", n_models=1, seed=0, backbone=False, progress=False
        )
        outcome = next(o for o in report.outcomes if o.chain_id == "B")
        assert outcome.built, outcome.reason
        assert self._min_inter_chain(report.models[0]) >= CA_CLASH_DISTANCE

    def test_a_buried_centroid_is_refused_not_silently_clashed(self) -> None:
        from dodo.regions import assign_regions_from_spec

        # A disordered chain whose input centroid sits inside a dense folded blob cannot land
        # clear anywhere near it. The honest outcome is NOT BUILT with the input kept, never
        # a model that threads the blob.
        centre = np.array([50.0, 50.0, 50.0])
        grid = np.stack(np.meshgrid(*[np.arange(4) * 3.9] * 3), axis=-1).reshape(-1, 3)
        blob = grid - grid.mean(axis=0) + centre
        angles = np.arange(24) * 2 * np.pi / 24
        ring = 14.6 * np.stack([np.cos(angles), np.sin(angles), np.zeros(24)], axis=1)
        ring = ring - ring.mean(axis=0) + centre
        n_a, n_b = len(blob), len(ring)
        structure = Structure.from_atom_records(
            xyz=np.vstack([blob, ring]),
            atom_name=["CA"] * (n_a + n_b),
            element=["C"] * (n_a + n_b),
            residue_name=["ALA"] * n_a + ["SER"] * n_b,
            residue_number=list(range(1, n_a + 1)) + list(range(1, n_b + 1)),
            chain_id=["A"] * n_a + ["B"] * n_b,
            source="synthetic buried centroid",
        )
        assign_regions_from_spec(structure, {"A": [("folded", 1, n_a)], "B": [("idr", 1, n_b)]})

        report = rebuild(
            structure, strategy="preset", n_models=1, seed=0, backbone=False, progress=False
        )
        outcome = next(o for o in report.outcomes if o.chain_id == "B")
        assert not outcome.built
        assert "clashed" in (outcome.reason or "")
        b = report.models[0].chains[1].span.slice
        assert np.allclose(report.models[0].ca_xyz[b], structure.ca_xyz[b])


def _min_built_to_kept_input(model: Structure, report: object) -> float:
    """Closest approach between DODO-generated alpha carbons and geometry it left as input.

    The guarantee under test: a region DODO built must clear every region that kept its input
    coordinates by at least CA_CLASH_DISTANCE. Hydrogens are excluded, matching the rule
    ``validate_clashes`` applies. Returns ``inf`` when the model has nothing of one kind.
    """
    from scipy.spatial import cKDTree

    generated: list[np.ndarray] = []
    kept: list[np.ndarray] = []
    heavy = ~np.isin(np.char.upper(model.element.astype("<U2")), ["H", "D"])
    for domain in model.domains:
        atoms = model.atom_slice_for_residues(domain.span.start, domain.span.stop)
        if domain.kind is DomainKind.IDR and domain.rebuilt:
            generated.append(model.ca_xyz[domain.span.slice])
        elif domain.kind is DomainKind.IDR:
            keep = np.flatnonzero(heavy[atoms]) + atoms.start
            if keep.size:
                kept.append(model.xyz[keep])
    if not generated or not kept:
        return float("inf")
    tree = cKDTree(np.vstack(kept))
    return float(min(tree.query(block)[0].min() for block in generated))


class TestForwardObstacleVisibility:
    """A region built early must still avoid regions whose coordinates stay as they arrived.

    The obstacle set can only hold geometry that is already final, so a region built early
    cannot see one built later. That is harmless when the later region is itself rebuilt -- it
    avoided this one. It is a defect when the later region keeps its input coordinates, because
    then nothing ever moves out of the way.
    """

    def test_a_short_region_is_an_obstacle_before_anything_is_built(self) -> None:
        # A region under the length minimum is skipped, so its input coordinates are final
        # before the first build starts. It must therefore be in the obstacle set of every
        # region, including ones built ahead of it in the loop.
        import dodo.construct.pipeline as pipeline
        from dodo.regions import assign_regions

        source = read_structure(DNMT3A)
        assign_regions(source)
        idr_spans = [
            d.span for chain in source.chains for d in chain.domains if d.kind is DomainKind.IDR
        ]
        assert idr_spans, "fixture must have IDRs for this test to mean anything"

        original = pipeline._build_region
        seen: list[tuple[Span, np.ndarray]] = []

        def spy(structure: Structure, **kwargs: object) -> object:
            span = kwargs["span"]
            seen.append((span, structure.placed_atom_mask().copy()))  # type: ignore[arg-type]
            return original(structure, **kwargs)  # type: ignore[arg-type]

        monkeypatched = pipeline._build_region
        pipeline._build_region = spy  # type: ignore[assignment]
        try:
            # min_length high enough that the SHORTEST IDR is skipped while a longer one builds.
            lengths = sorted(len(s) for s in idr_spans)
            if len(lengths) < 2 or lengths[0] == lengths[-1]:
                pytest.skip("fixture needs IDRs of differing lengths")
            rebuild(
                DNMT3A,
                n_models=1,
                seed=0,
                backbone=False,
                progress=False,
                min_length=lengths[0] + 1,
            )
        finally:
            pipeline._build_region = monkeypatched  # type: ignore[assignment]

        short = [s for s in idr_spans if len(s) == lengths[0]]
        assert short, "no short region to check"
        # Every region's obstacle mask -- including regions built before the short one's own
        # turn -- must already cover the short region's atoms.
        for span, mask in seen:
            if span in short:
                continue
            for short_span in short:
                atoms = source.atom_slice_for_residues(short_span.start, short_span.stop)
                assert mask[atoms].all(), (
                    f"region {span.start}-{span.stop} was built without the skipped region "
                    f"{short_span.start}-{short_span.stop} in its obstacle set"
                )

    @pytest.mark.slow
    def test_a_failed_region_does_not_keep_an_earlier_build_on_top_of_it(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        # dnmt3a's loop and connecting IDR are built BEFORE its 282-residue terminal IDR, so
        # when that last build fails they have been placed without sight of the coordinates it
        # keeps. The failure is forced -- the walk raises for that one region, as it does for
        # real when a region is crowded out -- because no checked-in file fails naturally any
        # more: this test used to lean on testing_translation.pdb, whose terminal IDR fails on
        # out-of-order records, but that file's connecting IDR spans a break in the chain and is
        # no longer built at all (see TestNumberingBreaks), leaving nothing built before the
        # failure. MEASURED with the repair pass disabled, at these seeds: the connecting IDR
        # lands 1.18, 1.31 and 0.72 A from the kept region. (Seeds re-picked when seam pins
        # changed which conformer each seed draws; of seeds 0-15, five put an early build on
        # the kept region without the repair pass and none does with it.)
        import dodo.construct.pipeline as pipeline
        from dodo.engines.walk import SelfAvoidingWalk
        from dodo.exceptions import ExhaustedAttemptsError

        generate = SelfAvoidingWalk.generate

        def failing(self: object, request: object, obstacles: object, rng: object) -> object:
            # 281 with its last residue pinned to the folded domain, 282 in the unpinned
            # fallback the pipeline tries when that fails: both have to fail.
            if request.n_residues in (281, 282):  # type: ignore[attr-defined]
                raise ExhaustedAttemptsError("forced failure of the terminal IDR", attempts=40)
            return generate(self, request, obstacles, rng)  # type: ignore[arg-type]

        monkeypatch.setattr(SelfAvoidingWalk, "generate", failing)

        def closest(seed: int) -> float:
            report = rebuild(DNMT3A, n_models=1, seed=seed, backbone=False, progress=False)
            assert report.failures, "the forced failure did not happen"
            return _min_built_to_kept_input(report.models[0], report)

        seeds = (6, 7, 11)
        repaired = [closest(seed) for seed in seeds]
        with monkeypatch.context() as patch:
            patch.setattr(pipeline, "_repair_forward_contacts", lambda *_a, **_k: None)
            unrepaired = [closest(seed) for seed in seeds]
        assert min(unrepaired) < CA_CLASH_DISTANCE, (
            "none of these seeds puts an early build on the failed region any more, so this "
            "no longer tests the repair pass; pick seeds that do"
        )
        for seed, distance in zip(seeds, repaired, strict=True):
            assert distance >= CA_CLASH_DISTANCE, (
                f"seed {seed}: a built region sits {distance:.2f} A from a region that kept its "
                f"input coordinates (limit {CA_CLASH_DISTANCE})"
            )

    def test_a_clean_structure_pays_for_no_retries(self) -> None:
        # The repair pass must cost nothing when there is nothing to repair: one build attempt
        # per region, no second pass.
        import dodo.construct.pipeline as pipeline

        original = pipeline._build_region
        calls: list[Span] = []

        def spy(structure: Structure, **kwargs: object) -> object:
            calls.append(kwargs["span"])  # type: ignore[arg-type]
            return original(structure, **kwargs)  # type: ignore[arg-type]

        pipeline._build_region = spy  # type: ignore[assignment]
        try:
            report = rebuild(DNMT3A, n_models=1, seed=0, backbone=False, progress=False)
        finally:
            pipeline._build_region = original  # type: ignore[assignment]

        assert not report.failures, "fixture must build cleanly for this test to mean anything"
        assert len(calls) == len(set(calls)), (
            f"a region was built twice with nothing to repair: "
            f"{[s for s in calls if calls.count(s) > 1]}"
        )


class TestRepairPassMechanism:
    """The repair pass is kind-agnostic: loops and IDRs go through one build-ordered list.

    That matters because loops are built before every IDR, so a rebuilt loop can end up on the
    input coordinates of an IDR that fails later -- the same exposure, across the kind boundary.
    These drive the mechanism directly, since no committed fixture happens to pair a rebuilt loop
    with a region that kept its input.
    """

    def _pair(self, separation: float) -> tuple[Structure, list[object], list[object]]:
        """Two 2-residue regions ``separation`` apart: the first built, the second kept as input."""
        from dodo.construct.pipeline import RegionOutcome, _RegionAttempt

        xyz = np.array(
            [[0.0, 0.0, 0.0], [3.81, 0.0, 0.0], [0.0, separation, 0.0], [3.81, separation, 0.0]]
        )
        structure = Structure.from_atom_records(
            xyz=xyz,
            atom_name=["CA"] * 4,
            element=["C"] * 4,
            residue_name=["GLY"] * 4,
            residue_number=[1, 2, 3, 4],
            chain_id=["A"] * 4,
            source="synthetic repair pair",
        )
        outcomes = [
            RegionOutcome(model=1, chain_id="A", residues=(1, 2), n_residues=2, built=True),
            RegionOutcome(
                model=1,
                chain_id="A",
                residues=(3, 4),
                n_residues=2,
                built=False,
                reason="engine failed",
            ),
        ]
        retry_outcome = RegionOutcome(
            model=1, chain_id="A", residues=(1, 2), n_residues=2, built=True, reason="retried"
        )
        calls: list[str] = []

        def run_built() -> object:
            calls.append("retry")
            return retry_outcome

        attempts = [
            _RegionAttempt(
                span=Span(0, 2),
                run=run_built,  # type: ignore[arg-type]
                record=lambda _outcome: calls.append("record"),
                built=True,
                outcome_index=0,
            ),
            _RegionAttempt(
                span=Span(2, 4),
                run=lambda: outcomes[1],  # type: ignore[arg-type,return-value]
                record=lambda _outcome: None,
                built=False,
                outcome_index=1,
            ),
        ]
        return structure, attempts, [outcomes, calls]  # type: ignore[list-item]

    def test_a_contact_with_a_later_kept_region_triggers_one_retry(self) -> None:
        from dodo.construct.pipeline import _repair_forward_contacts

        structure, attempts, (outcomes, calls) = self._pair(separation=1.0)  # type: ignore[misc]
        _repair_forward_contacts(structure, attempts=attempts, outcomes=outcomes)  # type: ignore[arg-type]
        assert calls == ["retry", "record"], "the region was not rebuilt exactly once"
        assert outcomes[0].reason == "retried", "the retry's outcome did not replace the original"

    def test_a_clear_separation_triggers_nothing(self) -> None:
        from dodo.construct.pipeline import _repair_forward_contacts

        structure, attempts, (outcomes, calls) = self._pair(separation=25.0)  # type: ignore[misc]
        _repair_forward_contacts(structure, attempts=attempts, outcomes=outcomes)  # type: ignore[arg-type]
        assert calls == [], "a region well clear of everything was rebuilt anyway"
        assert outcomes[0].reason is None

    def test_a_failed_retry_keeps_the_conformer_and_discloses(self) -> None:
        from dodo.construct.pipeline import RegionOutcome, _repair_forward_contacts

        structure, attempts, (outcomes, _calls) = self._pair(separation=1.0)  # type: ignore[misc]
        attempts[0].run = lambda: RegionOutcome(  # type: ignore[assignment]
            model=1,
            chain_id="A",
            residues=(1, 2),
            n_residues=2,
            built=False,
            reason="no candidate survived",
        )
        _repair_forward_contacts(structure, attempts=attempts, outcomes=outcomes)  # type: ignore[arg-type]
        kept = outcomes[0]
        assert kept.built, "a failed retry must not mark the region unbuilt"
        assert "could not avoid" in (kept.reason or ""), kept.reason
        assert "3-4" in (kept.reason or ""), "the disclosure must name the region it sits on"

    def test_scheduler_gives_loops_to_the_repair_pass(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import dodo.construct.pipeline as pipeline
        from dodo.regions import assign_regions

        structure = read_structure(DNMT3A)
        assign_regions(structure)
        loops = [loop for domain in structure.folded_domains() for loop in domain.loops]
        assert loops, "fixture must contain a rebuildable loop"
        seen: list[Span] = []

        def fake_build(
            structure: Structure, *, model: int, span: Span, **_kwargs: object
        ) -> object:
            residue = span.start
            chain = structure.chains[int(structure.chain_index[residue])]
            return pipeline.RegionOutcome(
                model=model,
                chain_id=chain.chain_id,
                residues=(
                    int(structure.residue_number[span.start]),
                    int(structure.residue_number[span.stop - 1]),
                ),
                n_residues=len(span),
                built=False,
                reason="probe",
            )

        def capture(
            _structure: Structure,
            *,
            attempts: list[object],
            outcomes: list[object],
        ) -> None:
            del outcomes
            seen.extend(attempt.span for attempt in attempts)  # type: ignore[attr-defined]

        monkeypatch.setattr(pipeline, "_build_region", fake_build)
        monkeypatch.setattr(pipeline, "_repair_forward_contacts", capture)
        pipeline._rebuild_one_model(
            structure,
            model=1,
            mode="predicted",
            engine=object(),
            rng=np.random.default_rng(0),
            min_length=structure.n_residues + 1,
            model_targets={},
        )
        assert all(loop in seen for loop in loops)


class TestReportDistinguishesItsNotes:
    """A built region can carry a note for two unrelated reasons. The summary must not conflate.

    ``summary()`` used to bucket every built-with-a-reason outcome under "needed a relaxed anchor
    exemption". When the repair pass began attaching a created-contact disclosure to a built
    outcome, that heading started stating something false about the one thing the disclosure
    exists to say.
    """

    def _outcome(self, **kwargs: object) -> object:
        from dodo.construct.pipeline import RegionOutcome

        base: dict[str, object] = {
            "model": 1,
            "chain_id": "A",
            "residues": (1, 40),
            "n_residues": 40,
            "built": True,
        }
        base.update(kwargs)
        return RegionOutcome(**base)  # type: ignore[arg-type]

    def test_a_created_contact_is_not_filed_as_an_anchor_exemption(self) -> None:
        from dodo.construct.pipeline import RebuildReport

        report = RebuildReport(
            outcomes=[
                self._outcome(unresolved_contact=True, reason="sits on kept input coordinates")
            ]
        )
        text = report.summary()
        assert "relaxed anchor exemption" not in text, text
        assert "closer than the clash distance to input coordinates that were kept" in text
        assert report.unresolved_contacts

    def test_a_relaxed_build_is_still_reported_as_one(self) -> None:
        from dodo.construct.pipeline import RebuildReport

        report = RebuildReport(
            outcomes=[self._outcome(relaxed_anchors=True, reason="built against a relaxed ...")]
        )
        text = report.summary()
        assert "relaxed anchor exemption" in text
        assert not report.unresolved_contacts
        assert report.ok, "a relaxed build is a deliberate trade, not a failure"

    def test_an_unresolved_contact_makes_the_run_not_ok(self) -> None:
        # The hole this closes: the neighbouring failed region is short enough to be tolerated,
        # so nothing else made the run unsuccessful, and DODO exited 0 having written a contact
        # it created itself.
        from dodo.construct.pipeline import RebuildReport

        tolerated = self._outcome(
            residues=(41, 47), n_residues=7, built=False, reason="engine failed"
        )
        assert tolerated.tolerated, "fixture must be a tolerated failure for this to mean anything"
        report = RebuildReport(
            outcomes=[
                self._outcome(unresolved_contact=True, reason="sits on kept input coordinates"),
                tolerated,
            ]
        )
        assert not report.blocking_failures, "only the contact should make this run not-ok"
        assert not report.ok

    def test_a_clashing_folded_unit_makes_the_run_not_ok(self) -> None:
        from dodo.construct.pipeline import RebuildReport
        from dodo.construct.place import DomainPlacement, UnitPlacement

        report = RebuildReport(
            models=[object()],  # type: ignore[list-item]
            placements=[DomainPlacement(chain_id="A", residues=(1, 10), moved=True, clashing=True)],
            units=[
                UnitPlacement(
                    index=0,
                    chains=("A",),
                    domains=("A:1-10",),
                    n_atoms=10,
                    moved=True,
                    clashing=True,
                    clashing_atoms=2,
                )
            ],
        )
        assert not report.ok
        from dodo.cli import _report

        assert _report(report, quiet=True) == 2


class TestEnsembleTopologyReconciliation:
    """Mixed built/failed regions across models must not make the ensemble unwritable.

    A region that builds in some models and fails in others gives frames with different atom
    counts, which cannot be written into one multi-model file. rebuild() must return a writable
    majority and disclose the dropped models -- not crash the write with nothing saved.
    """

    def _model_with(self, n_atoms: int, first_atom: str = "CA") -> Structure:
        return Structure.from_atom_records(
            xyz=np.arange(n_atoms * 3, dtype=float).reshape(n_atoms, 3),
            atom_name=[first_atom] + ["CA"] * (n_atoms - 1),
            element=["C"] * n_atoms,
            residue_name=["GLY"] * n_atoms,
            residue_number=list(range(1, n_atoms + 1)),
            chain_id=["A"] * n_atoms,
            source="synthetic",
        )

    def test_the_minority_topology_is_dropped_and_disclosed(self) -> None:
        from dodo.construct.pipeline import RebuildReport, _reconcile_ensemble_topology

        report = RebuildReport(
            models=[self._model_with(10), self._model_with(12), self._model_with(10)],
            model_numbers=[1, 2, 3],
        )
        _reconcile_ensemble_topology(report)
        assert [m.n_atoms for m in report.models] == [10, 10]
        assert report.model_numbers == [1, 3]
        assert any("model(s) 2" in note for note in report.notes)
        assert any("MODEL 2 = build model 3" in note for note in report.notes)

    def test_equal_atom_counts_with_different_records_still_diverge(self) -> None:
        # Two identical anchor-free chains can swap which one fails between models: the
        # frames then have EQUAL atom counts but different atom records, which the writers
        # reject just the same. Reconciliation must group on the writers' full rule.
        from dodo.construct.pipeline import RebuildReport, _reconcile_ensemble_topology

        report = RebuildReport(
            models=[
                self._model_with(10),
                self._model_with(10, first_atom="N"),
                self._model_with(10),
            ],
            model_numbers=[1, 2, 3],
        )
        _reconcile_ensemble_topology(report)
        assert report.model_numbers == [1, 3]
        assert any("model(s) 2" in note for note in report.notes)

    def test_the_kept_group_is_what_the_writer_accepts(self) -> None:
        from dodo.construct.pipeline import RebuildReport, _reconcile_ensemble_topology
        from dodo.io.write import _require_matching_topology

        report = RebuildReport(
            models=[
                self._model_with(10),
                self._model_with(12),
                self._model_with(10, first_atom="N"),
                self._model_with(10),
            ],
            model_numbers=[1, 2, 3, 4],
        )
        _reconcile_ensemble_topology(report)
        _require_matching_topology(report.models)  # must not raise
        assert report.model_numbers == [1, 4]

    def test_a_tie_keeps_the_earlier_models(self) -> None:
        from dodo.construct.pipeline import RebuildReport, _reconcile_ensemble_topology

        report = RebuildReport(
            models=[self._model_with(12), self._model_with(10)], model_numbers=[1, 2]
        )
        _reconcile_ensemble_topology(report)
        assert [m.n_atoms for m in report.models] == [12]
        assert report.model_numbers == [1]
        assert any("model(s) 2" in note for note in report.notes)

    def test_a_consistent_ensemble_is_untouched(self) -> None:
        from dodo.construct.pipeline import RebuildReport, _reconcile_ensemble_topology

        report = RebuildReport(
            models=[self._model_with(10), self._model_with(10)], model_numbers=[1, 2]
        )
        _reconcile_ensemble_topology(report)
        assert len(report.models) == 2
        assert report.model_numbers == [1, 2]
        assert not report.notes


class TestCli:
    def test_help_exits_cleanly(self, capsys: pytest.CaptureFixture[str]) -> None:
        assert main([]) == 0
        assert "rebuild" in capsys.readouterr().out

    def test_version(self, capsys: pytest.CaptureFixture[str]) -> None:
        assert main(["--version"]) == 0
        assert capsys.readouterr().out.strip()

    def test_regions_subcommand(self, capsys: pytest.CaptureFixture[str]) -> None:
        assert main(["regions", str(DNMT3A)]) == 0
        assert "chain A" in capsys.readouterr().out

    @staticmethod
    def _ca_only_pdb(path: Path, *, first_residue_number: int, n: int = 30) -> Path:
        """Write a straight CA-only chain under an author numbering of our choosing."""
        lines = [
            f"ATOM  {i + 1:>5}  CA  ALA A{first_residue_number + i:>4}    "
            f"{i * 3.81:>8.3f}{0.0:>8.3f}{0.0:>8.3f}  1.00 50.00           C"
            for i in range(n)
        ]
        path.write_text("\n".join(lines) + "\nEND\n")
        return path

    def test_regions_reports_the_files_own_numbering(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """A chain numbered from 100 must be reported as 100-129, not 1-30."""
        pdb = self._ca_only_pdb(tmp_path / "from100.pdb", first_residue_number=100)
        assert main(["regions", str(pdb)]) == 0
        assert capsys.readouterr().out.strip() == "chain A: IDR 100-129"

    def test_regions_scores_share_the_axis_of_the_region_line(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """The score profile is the evidence for the boundaries, so it uses their numbering.

        A profile labelled 1..30 against a region line reading 100-129 would be an audit
        trail a reader cannot line up against either the region line or the input file.
        """
        pdb = self._ca_only_pdb(tmp_path / "from100.pdb", first_residue_number=100)
        assert main(["regions", str(pdb), "--scores"]) == 0
        lines = capsys.readouterr().out.splitlines()

        assert lines[0] == "chain A: IDR 100-129"
        labels = [line.split("\t")[0].strip() for line in lines[1:]]
        assert labels == [str(n) for n in range(100, 130)]

    def test_regions_exits_one_on_an_unreadable_file(self, tmp_path: Path) -> None:
        """`regions` is scriptable, so a read failure must not look like a clean run."""
        assert main(["regions", str(tmp_path / "does-not-exist.pdb")]) == 1

    def test_units_uses_experimental_rebuild_preprocessing(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        path = FIXTURES / "6kn7.pdb"
        assert main(["units", str(path), "--units", "experimental", "-q"]) == 0
        assert "over 29 folded domain(s)" in capsys.readouterr().out

    def test_units_accepts_the_same_fasta_as_rebuild(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        data = FIXTURES.parent / "complexes_missing_residues"
        assert (
            main(
                [
                    "units",
                    str(data / "7R5J_subset.cif"),
                    "--fasta",
                    str(data / "7R5J_chain_sequences.fasta"),
                    "-q",
                ]
            )
            == 0
        )
        captured = capsys.readouterr()
        assert "over 6 folded domain(s)" in captured.out
        assert "2686 inserted residue(s)" in captured.err

    @pytest.mark.slow
    def test_rebuild_subcommand_writes_a_file(self, tmp_path: Path) -> None:
        out = tmp_path / "out.pdb"
        assert main(["rebuild", str(DNMT3A), "-o", str(out), "--seed", "0", "-q"]) == 0
        assert out.exists()
        # Must be readable back by DODO's own reader.
        assert read_structure(out).n_residues > 0

    def test_sequence_subcommand_writes_a_file(self, tmp_path: Path) -> None:
        out = tmp_path / "seq.pdb"
        assert main(["sequence", IDR_SEQUENCE, "-o", str(out), "--seed", "0", "-q"]) == 0
        assert out.exists()

    @pytest.mark.slow
    def test_multi_model_output_has_model_records(self, tmp_path: Path) -> None:
        """Without MODEL/ENDMDL the pseudo-trajectory feature has no output format."""
        out = tmp_path / "models.pdb"
        assert main(["rebuild", str(DNMT3A), "-o", str(out), "-n", "3", "--seed", "0", "-q"]) == 0
        lines = out.read_text().splitlines()
        assert sum(1 for line in lines if line.startswith("MODEL")) == 3
        assert sum(1 for line in lines if line.startswith("ENDMDL")) == 3

    @pytest.mark.slow
    def test_conect_records_are_written_by_default(self, tmp_path: Path) -> None:
        """CA-CA spacing exceeds viewer auto-bond cutoffs, so this is not optional polish."""
        out = tmp_path / "c.pdb"
        main(["rebuild", str(DNMT3A), "-o", str(out), "--seed", "0", "-q"])
        assert any(line.startswith("CONECT") for line in out.read_text().splitlines())

    def test_a_missing_file_is_a_clean_error_not_a_traceback(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        status = main(["rebuild", str(tmp_path / "nope.pdb"), "-o", str(tmp_path / "x.pdb")])
        assert status == 1
        assert "dodo:" in capsys.readouterr().err

    def test_unknown_mode_is_rejected_by_argparse(self) -> None:
        with pytest.raises(SystemExit):
            main(["rebuild", str(DNMT3A), "-o", "x.pdb", "-m", "very_squished"])


class TestPresetRegions:
    """The granular-control path, and the replacement for v1's ``regions_dict=``.

    v1 took a parallel, stringly-typed description of the structure and tried to reconcile it
    with the real one. The author's assessment of that design was blunt -- "a very bad idea" --
    and the failure mode bears it out: the two representations could disagree, and v1 accepted
    overlaps, gaps and out-of-range bounds silently before failing much later with something
    unrelated.

    So there is no ``regions`` parameter. Instead the caller assigns regions onto the structure
    however they like and asks :func:`~dodo.rebuild` to build exactly those. One representation,
    already validated, carrying the score profile and threshold that produced it.
    """

    def test_rebuild_honours_caller_supplied_regions_verbatim(self) -> None:
        from dodo.regions import assign_regions_from_spec

        structure = read_structure(DNMT3A)
        spec = [("idr", 1, 60), ("folded", 61, 800), ("idr", 801, 912)]
        assign_regions_from_spec(structure, {"A": spec})

        report = rebuild(structure, strategy="preset", seed=0)

        got = [
            (d.kind.value, d.span.start + 1, d.span.stop)
            for d in sorted(report.models[0].domains, key=lambda d: d.span.start)
        ]
        assert got == spec, f"preset regions were not honoured: {got}"
        assert report.ok, report.summary()
        # Both IDRs were rebuilt, and the folded domain was not.
        assert report.n_built == 2

    def test_preset_differs_from_what_dodo_would_have_chosen(self) -> None:
        """Guards the premise: if the spec matched the automatic call, the test above is vacuous."""
        from dodo.regions import assign_regions, assign_regions_from_spec

        automatic = assign_regions(read_structure(DNMT3A))[0]
        auto_bounds = [(d.kind.value, d.span.start + 1, d.span.stop) for d in automatic.domains]

        structure = read_structure(DNMT3A)
        spec = [("idr", 1, 60), ("folded", 61, 800), ("idr", 801, 912)]
        assign_regions_from_spec(structure, {"A": spec})
        assert auto_bounds != spec, "the spec must differ from the automatic assignment"

    def test_preset_without_any_assignment_explains_itself(self) -> None:
        from dodo.exceptions import InvalidRegionError

        with pytest.raises(InvalidRegionError, match="assign_regions_from_spec"):
            rebuild(DNMT3A, strategy="preset")

    def test_preset_reports_that_it_identified_nothing(self) -> None:
        """A NaN score and threshold, because none was computed. Zero would read as measured."""
        from dodo.regions import assign_regions, assign_regions_from_spec

        structure = read_structure(DNMT3A)
        assign_regions_from_spec(structure, {"A": [("idr", 1, 60), ("folded", 61, 912)]})
        assignment = assign_regions(structure, strategy="preset")[0]

        assert assignment.strategy.value == "preset"
        assert np.isnan(assignment.threshold)
        assert np.all(np.isnan(assignment.score))
        assert any("supplied by the caller" in note for note in assignment.notes)
        # folded_mask is still real, since it is derivable from the domains themselves.
        assert assignment.folded_mask[0] is np.False_ or not assignment.folded_mask[0]
        assert assignment.folded_mask[-1]


class TestShortRegionsAreTolerated:
    """A short region DODO cannot rebuild is reported, not treated as a failed run.

    DODO is a visualization tool first. A handful of residues left as AlphaFold drew them does not
    look wrong in a figure -- it is the long regions, the ones that trail across the image as
    extended spaghetti, that DODO exists to fix. So the threshold is about what a reader would
    actually notice, not about what the builder would prefer.

    Measured on the 117-structure corpus, this changes one outcome: a 7-residue terminal tail on
    AF-O14683-F1 that the walk cannot fit. The 16-residue loop and 71-residue linker that also fail
    stay failures, and both of those are input defects -- one file has two fixed residues 3.04 A
    apart, the other a chain break with consecutive alpha carbons 5.26 A apart.
    """

    def _outcome(self, *, n_residues: int, built: bool) -> object:
        from dodo.construct.pipeline import RegionOutcome

        return RegionOutcome(
            model=1,
            chain_id="A",
            residues=(1, n_residues),
            n_residues=n_residues,
            built=built,
            reason=None if built else "could not be built",
        )

    def test_the_threshold_is_ten_residues(self) -> None:
        from dodo.constants import SHORT_REGION_TOLERANCE

        assert SHORT_REGION_TOLERANCE == 10

    @pytest.mark.parametrize(
        ("n_residues", "tolerated"), [(1, True), (9, True), (10, False), (71, False)]
    )
    def test_tolerance_is_decided_by_length(self, n_residues: int, *, tolerated: bool) -> None:
        outcome = self._outcome(n_residues=n_residues, built=False)
        assert outcome.tolerated is tolerated

    def test_a_built_region_is_never_tolerated(self) -> None:
        """`tolerated` describes a failure, so a success must not report it."""
        assert self._outcome(n_residues=3, built=True).tolerated is False

    def test_ok_ignores_short_failures_but_not_long_ones(self) -> None:
        from dodo.construct.pipeline import RebuildReport

        short = RebuildReport(outcomes=[self._outcome(n_residues=7, built=False)])
        assert short.ok, "a 7-residue region left as-is must not fail the run"
        assert short.failures and not short.blocking_failures
        assert short.tolerated_failures

        long = RebuildReport(outcomes=[self._outcome(n_residues=71, built=False)])
        assert not long.ok, "a 71-residue region left unbuilt is a real failure"
        assert long.blocking_failures and not long.tolerated_failures

    def test_both_kinds_are_named_distinctly_in_the_summary(self) -> None:
        """A tolerated region must not be printed as though it were a failure."""
        from dodo.construct.pipeline import RebuildReport

        report = RebuildReport(
            outcomes=[
                self._outcome(n_residues=7, built=False),
                self._outcome(n_residues=71, built=False),
            ]
        )
        summary = report.summary()
        assert "1 failure(s)" in summary
        assert "left as-is" in summary
        assert "NOT BUILT" in summary


class TestMetapredictIsGone:
    """metapredict was dropped along with its only reason for existing.

    In 1.x it provided faster region identification than the all-atom density metric. That metric
    now runs in 7 ms on a 1,086-residue model, down from 10.1 s, so the tradeoff is gone -- and
    metapredict requires torch, pytorch-lightning, cython and matplotlib, which is most of the
    weight a light install avoids.
    """

    def test_the_strategy_no_longer_exists(self) -> None:
        from dodo.regions import Strategy

        assert not hasattr(Strategy, "METAPREDICT")
        with pytest.raises(ValueError, match="metapredict"):
            Strategy("metapredict")

    def test_the_cli_does_not_offer_it(self) -> None:
        from dodo.cli import _STRATEGY_CHOICES

        assert "metapredict" not in _STRATEGY_CHOICES
        assert set(_STRATEGY_CHOICES) == {"auto", "density", "contact", "plddt"}

    def test_nothing_imports_it(self) -> None:
        import pathlib

        root = pathlib.Path(__file__).resolve().parents[2] / "src" / "dodo"
        offenders = [
            path.relative_to(root)
            for path in root.rglob("*.py")
            if "metapredict" in path.read_text()
        ]
        assert not offenders, f"metapredict still referenced in {offenders}"


class TestBackboneFlag:
    """The ``backbone=`` flag on the two entry points, and its default.

    On by default: the backbone is the point of a rebuild for most callers. ``backbone=False`` opts
    back out to alpha carbons only. Both modes use the same seam-compatible CA trace, so the flag
    adds atoms without quietly returning a different conformation.
    """

    @pytest.mark.parametrize("backbone", [False, True])
    def test_missing_anchor_carbon_does_not_abort_rebuild(self, backbone: bool) -> None:
        from dodo.regions import assign_regions

        structure = read_structure(DNMT3A)
        assign_regions(structure)
        linker = next(d for d in structure.idrs() if not d.span.is_terminal)
        anchor = linker.span.n_anchor
        assert anchor is not None
        carbon = (structure.residue_index == anchor) & (structure.atom_name == "C")
        assert carbon.sum() == 1
        assert np.any((structure.residue_index == anchor) & (structure.atom_name == "O"))
        partial = structure.select_atoms(~carbon)
        report = rebuild(partial, strategy="preset", backbone=backbone, seed=0, progress=False)
        assert report.ok, report.summary()
        assert report.n_built > 0
        model = report.models[0]
        # The missing folded atom must stay missing; only generated regions gain atoms.
        assert "C" not in model.atom_name[model.atom_slice_for_residues(anchor, anchor + 1)]

    def test_on_by_default(self) -> None:
        report = build_from_sequence("GRNQNGGGYQNYNNQGYQGHGG", seed=0)
        assert {str(n) for n in report.models[0].atom_name} == {"N", "CA", "C", "O"}

    def test_off_when_opted_out(self) -> None:
        report = build_from_sequence("GRNQNGGGYQNYNNQGYQGHGG", seed=0, backbone=False)
        assert {str(n) for n in report.models[0].atom_name} == {"CA"}

    def test_on_when_asked(self) -> None:
        report = build_from_sequence("GRNQNGGGYQNYNNQGYQGHGG", seed=0, backbone=True)
        assert {str(n) for n in report.models[0].atom_name} == {"N", "CA", "C", "O"}

    def test_alpha_carbons_are_identical_either_way(self) -> None:
        """The flag adds atoms; it must not change DODO's actual answer.

        Same seed, so the alpha carbons are the same coordinates to the bit. If this drifts, the
        backbone pass is perturbing the trace rather than decorating it.
        """
        plain = build_from_sequence("GRNQNGGGYQNYNNQGYQGHGG", seed=0, backbone=False).models[0]
        with_backbone = build_from_sequence("GRNQNGGGYQNYNNQGYQGHGG", seed=0, backbone=True).models[
            0
        ]
        assert np.array_equal(plain.ca_xyz, with_backbone.ca_xyz)

    def test_folded_domains_keep_every_atom(self) -> None:
        """The constraint that makes this additive: folded domains are untouched.

        DODO never regenerates folded-domain geometry, so a folded domain must come through with
        its side chains intact whether or not the rebuilt regions gained a backbone.
        """
        source = FIXTURES / "dnmt3a.pdb"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            report = rebuild(source, seed=0, backbone=True)
        model = report.models[0]
        names = {str(n) for n in model.atom_name}
        # Side-chain atoms only a real folded domain has; a CA-plus-backbone output has four names.
        assert len(names) > 10, f"folded domains lost their side chains; only {names}"
        assert {"CB", "CG", "N", "C", "O", "CA"} <= names

    def test_every_rebuilt_residue_gets_exactly_a_backbone(self) -> None:
        """Generated residues end up with N, CA, C, O and nothing else."""
        source = FIXTURES / "dnmt3a.pdb"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fancy = rebuild(source, seed=0, backbone=True).models[0]
        generated = {
            residue
            for domain in fancy.domains
            for span in domain.generated_spans()
            for residue in range(span.start, span.stop)
        }
        assert generated, "nothing was rebuilt, so this proves nothing"
        for residue in sorted(generated):
            atoms = fancy.atom_slice_for_residues(residue, residue + 1)
            names = {str(n) for n in fancy.atom_name[atoms]}
            assert names == {"N", "CA", "C", "O"}, f"residue {residue} has {sorted(names)}"

    def test_every_generated_bond_is_exact_including_seams(self) -> None:
        """Boundary-aware CA generation closes the former folded-domain gaps exactly."""
        source = FIXTURES / "dnmt3a.pdb"
        for seed in (0, 1, 2):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                report = rebuild(source, seed=seed, backbone=True)
            bonds = validate_bonds(report.models[0])
            assert not report.backbone_seams
            assert not bonds.of_kind("seam")
            assert not bonds.of_provenance("rebuilt")

    def test_introduces_no_impossible_contacts(self) -> None:
        """Whatever the seams do, they must not put two atoms on top of each other.

        The seam fallback exists for this: when no carbon can satisfy both the CA-C bond and the
        peptide bond to an untouched neighbour, it aims at the neighbour and leaves the seam bond
        long rather than writing an impossible pair. A strained bond is a visible, reportable
        compromise; a 0.6 A contact is a broken file.
        """
        source = FIXTURES / "dnmt3a.pdb"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fancy = rebuild(source, seed=0, backbone=True).models[0]
        inherited = {
            (p.residue_labels, p.atom_names) for p in find_impossible_pairs(read_structure(source))
        }
        introduced = [
            p
            for p in find_impossible_pairs(fancy)
            if (p.residue_labels, p.atom_names) not in inherited
        ]
        assert introduced == [], f"backbone placement introduced {introduced}"


class TestBackboneDoesNotDamageInputGeometry:
    """Closing seams must never come at the cost of damaging folded-domain geometry.

    A rejected shortcut kept the input boundary residue and replaced its nitrogen. That drove the
    nitrogen into its existing side chain and broke a proline ring. The production fix instead
    constrains generated alpha carbons and leaves every folded-domain atom untouched.
    """

    def test_no_new_violation_inside_a_single_residue(self) -> None:
        """Catch the rejected repair that damaged PRO282 and GLU473 internally.

        Provenance is deliberately not filtered. Both of those defects were reported as ``input``,
        because a residue DODO did not rebuild is not DODO's work by the provenance rules, so the
        natural check -- filtered to ``rebuilt`` -- saw a clean run.
        """
        source = FIXTURES / "dnmt3a.pdb"
        baseline = {v.message for v in validate_bonds(read_structure(source)).violations}
        for seed in (0, 1, 2):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                model = rebuild(source, seed=seed, backbone=True).models[0]
            introduced = [
                v
                for v in validate_bonds(model).violations
                if v.message not in baseline and len(set(v.residue_indices)) == 1
            ]
            assert introduced == [], (
                f"seed {seed} damaged a residue's own geometry: "
                f"{[v.message[:90] for v in introduced]}"
            )

    def test_no_bond_violation_is_introduced(self) -> None:
        """The exact seam repair leaves neither seam nor internal bond violations."""
        source = FIXTURES / "dnmt3a.pdb"
        baseline = {v.message for v in validate_bonds(read_structure(source)).violations}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            model = rebuild(source, seed=0, backbone=True).models[0]
        introduced = [v for v in validate_bonds(model).violations if v.message not in baseline]
        assert introduced == []

    def test_side_chain_geometry_of_untouched_residues_survives(self) -> None:
        """No atom of a residue DODO did not rebuild may move at all.

        Stated as exact equality rather than a tolerance, because there is no legitimate reason for
        one of these coordinates to change: a residue outside every generated span is either part of
        a rigidly-moved folded domain or was left alone entirely, and in both cases the backbone
        pass has no business writing to it.
        """
        source = FIXTURES / "dnmt3a.pdb"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            plain = rebuild(source, seed=0).models[0]
            fancy = rebuild(source, seed=0, backbone=True).models[0]
        generated = {
            residue
            for domain in fancy.domains
            for span in domain.generated_spans()
            for residue in range(span.start, span.stop)
        }
        untouched = [r for r in range(fancy.n_residues) if r not in generated]
        assert untouched, "nothing was left untouched, so this proves nothing"
        for residue in untouched:
            a = plain.atom_slice_for_residues(residue, residue + 1)
            b = fancy.atom_slice_for_residues(residue, residue + 1)
            assert {str(n) for n in plain.atom_name[a]} == {str(n) for n in fancy.atom_name[b]}, (
                f"residue {residue} gained or lost an atom"
            )
            assert np.array_equal(plain.xyz[a], fancy.xyz[b]), f"residue {residue} moved"

    def test_alpha_carbons_are_identical_with_and_without_backbone(self) -> None:
        """``--backbone`` is purely additive: it decorates the trace, it does not change it.

        This held before the seam experiment, stopped holding during it (shortening every region
        moved the anchor the walk closed onto) and holds again. Worth pinning: a flag whose name
        promises extra atoms should not quietly return a different structure.
        """
        source = FIXTURES / "dnmt3a.pdb"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            plain = rebuild(source, seed=0).models[0]
            fancy = rebuild(source, seed=0, backbone=True).models[0]
        assert np.array_equal(plain.ca_xyz, fancy.ca_xyz)


#: Seeds :class:`TestBackboneBaseline` sums over.
_BASELINE_SEEDS = range(20)

#: Per fixture: the most contacts the backbone may introduce over :data:`_BASELINE_SEEDS` in all,
#: and the fewest of those seeds that must come out with none. See :class:`TestBackboneBaseline`
#: for the measurement both are derived from, and for what they would be over ten seeds.
_BACKBONE_BASELINE: dict[str, tuple[int, int]] = {
    "dnmt3a": (34, 14),
    "arf19": (34, 9),
    "p300": (62, 6),
}


class TestEndToEndToleranceIsDisclosed:
    """The 10% end-to-end allowance must be visible where it applies -- and only there.

    It applies to a *steered* region: one with a free end, whose span the walk actually aims at a
    target. It does NOT apply to an interior region, whose span is dictated by its two fixed
    anchors; the engine neither samples a target for one nor checks it afterwards. Comparing the
    two numbers there compares a region's own span against the separation of the anchors outside
    it, which differ by the direction of two terminal bonds -- up to 7.62 A of pure geometry.
    """

    def test_interior_regions_are_never_flagged(self) -> None:
        """The bug this guards: scoring interior regions flagged 7 of 7, none of them real.

        dnmt3a seed 2 is the sharpest case -- residues 433-473 span 52.2 A between anchors that
        are 47.6 A apart, which is a correct closure, not a 9.5% miss.
        """
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            report = rebuild(DNMT3A, seed=2, progress=False)
        interior = [o for o in report.outcomes if o.built and not o.steered]
        assert interior, "fixture must contain an interior region for this to mean anything"
        wide = [
            o
            for o in interior
            if abs(o.achieved_end_to_end - o.requested_end_to_end) / o.requested_end_to_end > 0.05
        ]
        assert wide, "seed 2 no longer produces a wide interior span; re-pick one"
        assert "from the requested end-to-end distance" not in report.summary()
        # ...and it is described as a span, not as a missed target.
        assert "set by its anchors" in str(wide[0])

    def test_steered_regions_hit_their_target_on_the_corpus(self) -> None:
        """Where steering applies it is accurate, so the summary stays quiet."""
        worst = 0.0
        for name in ("dnmt3a", "arf19"):
            for seed in (0, 1, 2):
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    report = rebuild(FIXTURES / f"{name}.pdb", seed=seed, progress=False)
                for o in report.outcomes:
                    if o.built and o.steered and o.achieved_end_to_end and o.requested_end_to_end:
                        rel = abs(o.achieved_end_to_end - o.requested_end_to_end)
                        worst = max(worst, rel / o.requested_end_to_end)
                assert "from the requested end-to-end distance" not in report.summary()
        assert worst < 0.05, f"steered end-to-end accuracy regressed: worst {worst:.1%}"

    def test_a_steered_region_that_leans_on_the_tolerance_is_named(self) -> None:
        """The disclosure path itself, driven directly so it does not depend on a lucky seed."""
        from dodo.construct.pipeline import RebuildReport, RegionOutcome

        report = RebuildReport(
            outcomes=[
                RegionOutcome(
                    model=1,
                    chain_id="A",
                    residues=(1, 40),
                    n_residues=40,
                    built=True,
                    achieved_end_to_end=90.0,
                    requested_end_to_end=100.0,
                    steered=True,
                )
            ]
        )
        summary = report.summary()
        assert "1 region(s) finished more than 5% from the requested end-to-end distance" in summary
        assert "10.0%" in summary
        assert "1-40" in summary


class TestBackboneBaseline:
    """What ``--backbone`` adds to a rebuild, on the committed corpus.

    **Exact, at every seed:** nothing physically impossible, no bond defect in anything DODO
    rebuilt, the strained seams the report lists are the ones the validator finds (none), and
    no steric contact across a seam -- between a rebuilt residue and the folded residue it is
    bonded to, by the validator's own rule, which leaves out atoms within three bonds.

    **Statistical, over twenty seeds:** the steric contacts the backbone introduces. This used
    to be frozen at seed 0 -- dnmt3a 2, arf19 0, p300 3 -- as a ratchet, and a single seed is
    the wrong thing to freeze: the contacts come from non-neighbouring alpha carbons the walk
    leaves 3.2-3.4 A apart (which :data:`~dodo.constants.CA_CLASH_DISTANCE` permits), there is
    rarely one and occasionally a cluster, and which seed draws the cluster changes whenever
    anything upstream of the walk changes what a seed draws.

    MEASURED on the tree of 2026-12-22 with the engine and the backbone final, seeds 0-299,
    contacts with the backbone minus contacts without, per seed:

        =======  =====  =====  ====  ===============  ======================
        fixture  mean   sd     max   seeds with none  in 20 seeds: total /
                                                      seeds with none
        =======  =====  =====  ====  ===============  ======================
        dnmt3a   0.27   1.25   14    92.0%            5.4 / 18.4
        arf19    0.57   1.30   8     77.0%            11.4 / 15.4
        p300     1.23   2.21   13    64.0%            24.6 / 12.8
        =======  =====  =====  ====  ===============  ======================

    In those 900 runs: no impossible pair, no rebuilt-bond defect, no strained seam, no contact
    across a seam. A contact between two REBUILT neighbours does happen -- in 3 of the 900
    (arf19 seed 33, p300 seeds 22 and 242: the C of one residue 2.3-2.6 A from the O of the
    next) -- so that is counted with the rest and not asserted to be zero.

    **The bounds** in :data:`_BACKBONE_BASELINE` are computed, not resampled: seeds are taken
    as independent draws from the 300 measured, the distribution of a twenty-seed total is that
    one convolved with itself twenty times and the count of clean seeds is binomial, and each
    bound is the first value a draw goes beyond less than once in a thousand. So a change that
    re-rolls what every seed draws, and nothing else, fails a fixture about once in 750.

    **What it can and cannot see**, as the chance of failing when the rate of introduced
    contacts is multiplied (each seed standing for that many measured ones):

        =======  ============  ====  ====  ====  ====
        fixture  bounds        x2    x3    x4    x5
        =======  ============  ====  ====  ====  ====
        dnmt3a   34, 14 clean  3%    15%   36%   58%
        arf19    34, 9 clean   12%   56%   89%   98%
        p300     62, 6 clean   22%   80%   99%   100%
        =======  ============  ====  ====  ====  ====

    It is a guard against the backbone going badly wrong and not a ratchet: a doubling passes
    four times in five even on p300, and dnmt3a's contacts are too rare for twenty seeds to
    say much at all. Tightening it means more seeds, not a smaller number.

    Twenty seeds and not ten, which it was. Over ten the same rule gives 25 and 6 clean, 23 and
    3, 40 and 2, and sees half as much (p300: 9%, 43%, 78%, 94%). And seeds 0-9 of p300 happen
    to be a one-in-200 draw for clean seeds -- 2 of 10, exactly its floor -- so the test sat on
    its own bound, where the mildest change to two seeds would have failed it. Seeds 0-19 total
    0, 12 and 31 with 20, 16 and 9 clean.
    """

    def _check(self, name: str) -> None:
        from dodo.construct.ca_backbone import SeamStrain

        source = read_structure(FIXTURES / f"{name}.pdb")
        ceiling, fewest_clean = _BACKBONE_BASELINE[name]
        introduced = []
        for seed in _BASELINE_SEEDS:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                ca = rebuild(source, seed=seed, backbone=False, progress=False)
                bb = rebuild(source, backbone=True, seed=seed, progress=False)
            ca_model, bb_model = ca.models[0], bb.models[0]

            # Hard invariant: the backbone introduces nothing physically impossible.
            assert not find_impossible_pairs(bb_model), (
                f"{name} seed {seed}: --backbone introduced an impossible contact"
            )
            # The rebuild introduces ZERO bond defects, including at folded-domain seams.
            bond_report = validate_bonds(bb_model)
            assert not bond_report.of_provenance("rebuilt"), (
                f"{name} seed {seed}: rebuild introduced a bond defect: "
                + "; ".join(v.message for v in bond_report.of_provenance("rebuilt"))
            )
            # Validator and report agree. The validator sees a seam only by its C-N bond
            # length, so it is the seams reported for THAT it must agree with; a seam strained
            # by an angle or its omega alone is the report's to find.
            assert len(bond_report.of_kind("seam")) == len(
                [s for s in bb.backbone_seams if "C-N" in s.outside]
            )
            assert all(isinstance(s, SeamStrain) for s in bb.backbone_seams)
            # ...and on this corpus there is none of either kind: 0 in 900 measured runs.
            assert not bb.backbone_seams, f"{name} seed {seed}: {bb.backbone_seams}"
            assert not ca.backbone_seams
            contacts = validate_clashes(bb_model).violations
            # No contact across a seam: a rebuilt residue against the folded one beside it.
            rebuilt = np.zeros(bb_model.n_residues, dtype=bool)
            rebuilt[_rebuilt_residues(bb_model)] = True
            across_a_seam = [
                v.message
                for v in contacts
                if v.residue_b is not None
                and v.chain_a == v.chain_b
                and abs(v.residue_a - v.residue_b) == 1
                and rebuilt[v.residue_a] != rebuilt[v.residue_b]
            ]
            assert not across_a_seam, f"{name} seed {seed}: {across_a_seam}"
            introduced.append(len(contacts) - len(validate_clashes(ca_model).violations))

        total, clean = sum(introduced), sum(count <= 0 for count in introduced)
        assert total <= ceiling, (
            f"{name}: the backbone introduced {total} contacts over seeds "
            f"{_BASELINE_SEEDS.start}-{_BASELINE_SEEDS.stop - 1} ({introduced}), more than the "
            f"{ceiling} that one such draw in a thousand reaches at the measured rate."
        )
        assert clean >= fewest_clean, (
            f"{name}: only {clean} of {len(introduced)} seeds came out with no introduced "
            f"contact ({introduced}); at the measured rate fewer than {fewest_clean} happens "
            f"once in a thousand."
        )

    @pytest.mark.parametrize("name", ["dnmt3a", pytest.param("arf19", marks=pytest.mark.slow)])
    def test_backbone_quality_is_within_the_frozen_baseline(self, name: str) -> None:
        self._check(name)

    def test_seam_reclassification_needs_the_generated_boundary(self, tmp_path: Path) -> None:
        """The 'seam' exemption must not mask a real chain break in non-DODO input.

        Normal fixture rebuilds now close every seam, so make one deliberately long after the
        rebuild. With region provenance it is a seam; the IDENTICAL geometry, written and read
        back without assignments, must be a chain break. This proves the exemption keys strictly
        on the generated/input boundary and cannot silently accept a genuine break.
        """
        import dodo

        source = FIXTURES / "dnmt3a.pdb"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            report = rebuild(source, seed=0, backbone=True)
        model = report.models[0].copy()
        span = next(
            span
            for domain in model.domains
            for span in domain.generated_spans()
            if span.stop < model.n_residues
        )
        boundary = span.stop - 1
        anchor = span.stop
        c_atoms = model.atom_slice_for_residues(boundary, boundary + 1)
        n_atoms = model.atom_slice_for_residues(anchor, anchor + 1)
        c_index = next(i for i in range(c_atoms.start, c_atoms.stop) if model.atom_name[i] == "C")
        n_index = next(i for i in range(n_atoms.start, n_atoms.stop) if model.atom_name[i] == "N")
        direction = model.xyz[n_index] - model.xyz[c_index]
        model.xyz[n_index] = model.xyz[c_index] + 4.0 * direction / np.linalg.norm(direction)

        with_regions = validate_bonds(model)
        seams = with_regions.of_kind("seam")
        assert seams, "expected the rebuilt structure to carry labelled seams"

        out = tmp_path / "backbone.pdb"
        dodo.write_pdb([model], out)
        bare = read_structure(out)  # a fresh read carries no generated spans
        without = validate_bonds(bare)
        assert not without.of_kind("seam"), "a region-less structure must not get the exemption"
        assert len(without.of_kind("chain_break")) >= len(seams), (
            "the same long C-N bonds must read back as honest chain_breaks without region info"
        )

    @pytest.mark.slow
    def test_the_joint_clash_polish_earns_its_place(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """Stubbing out the coupled-clash polish must make the output measurably worse.

        Guards against the polish silently no-op'ing. Judged on SUMMED OVERLAP, which is what
        the polish minimises, and not on the number of contacts, which it does not.

        On p300, summed over twelve seeds, because nothing smaller holds still when an upstream
        change re-rolls what a seed draws -- and this test has been moved twice for exactly
        that. The smaller fixtures leave the polish nothing to do at most seeds (arf19 has any
        overlap to remove at 3 of seeds 0-7, dnmt3a at 3; p300 at all of them). And four seeds
        of p300 are too few. MEASURED on 2026-12-22, on three trees that differ in what the walk
        draws or in the backbone built on it, summed overlap without -> with the polish:

            ====================================  ====================  ====================
            tree                                  seeds 0-3             seeds 0-11
            ====================================  ====================  ====================
            this one                              6.20 -> 2.70 (0.43)   16.31 -> 6.87 (0.42)
            before pins carried their own atom    2.87 -> 1.88 (0.65)   16.26 -> 5.12 (0.31)
            the same, five hours earlier          2.99 -> 3.51 (1.17)   16.02 -> 6.75 (0.42)
            ====================================  ====================  ====================

        In the last, one seed of the four came out worse with the polish than without (1.24 ->
        2.21 A, 7 contacts -> 9): rare -- 1 of those 36 runs -- and more than a four-seed sum can
        absorb. About 0.34 A of each seed's sum is two contacts inside the input's folded
        domains that nothing moves.
        """
        import dodo.construct.ca_backbone as ca_backbone

        source = read_structure(FIXTURES / "p300.pdb")

        def summed_overlap(model: Structure) -> float:
            return float(sum(v.overlap for v in validate_clashes(model).violations))

        without = with_polish = 0.0
        for seed in range(12):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                with monkeypatch.context() as patch:
                    patch.setattr(ca_backbone, "_polish_coupled_clashes", lambda *a, **k: 0)
                    unpolished = rebuild(source, backbone=True, seed=seed, progress=False).models[0]
                polished = rebuild(source, backbone=True, seed=seed, progress=False).models[0]
            without += summed_overlap(unpolished)
            with_polish += summed_overlap(polished)
        assert without > 8.0, f"almost nothing for the polish to do ({without:.3f} A)"
        # Measured 0.31-0.42 of what it started with on the three trees; a polish that did
        # nothing would leave 1.0.
        assert with_polish < 0.75 * without, f"{without:.3f} -> {with_polish:.3f} A"

    @pytest.mark.slow
    def test_backbone_quality_is_within_the_frozen_baseline_p300(self) -> None:
        self._check("p300")


def _rebuilt_residues(model: Structure) -> list[int]:
    """Every residue index DODO rebuilt -- the union of the generated spans."""
    return [
        residue
        for domain in model.domains
        for span in domain.generated_spans()
        for residue in range(span.start, span.stop)
    ]


def _atoms_by_name(model: Structure, residue: int) -> dict[str, np.ndarray]:
    """Return the atoms of one residue keyed by atom name."""
    atoms = model.atom_slice_for_residues(residue, residue + 1)
    names = model.atom_name[atoms]
    xyz = model.xyz[atoms]
    return {str(name): xyz[i] for i, name in enumerate(names)}


class TestBackboneIsFirstClass:
    """First-class guarantees for ``--backbone``, at EVERY seed on EVERY committed fixture.

    :class:`TestBackboneBaseline` pins the seed-0 quality floor. These guarantees must hold for
    every conformer: no impossible contact, exact rebuilt and seam bonds, a complete N/CA/C/O on
    every rebuilt residue, and reproducible output. A regression that surfaced only at seed 1
    would pass a seed-0 baseline untouched; this closes that gap.
    """

    @pytest.mark.parametrize("seed", [0, 1, 2])
    @pytest.mark.parametrize("name", ["dnmt3a", "arf19"])
    def test_first_class_invariants(self, name: str, seed: int) -> None:
        self._check(name, seed)

    @pytest.mark.slow
    @pytest.mark.parametrize("seed", [0, 1, 2])
    def test_first_class_invariants_p300(self, seed: int) -> None:
        self._check("p300", seed)

    def _check(self, name: str, seed: int) -> None:
        from dodo.construct.ca_backbone import SeamStrain

        source = FIXTURES / f"{name}.pdb"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            report = rebuild(source, seed=seed, backbone=True, progress=False)
        model = report.models[0]
        rebuilt = _rebuilt_residues(model)
        assert rebuilt, f"{name}: fixture has no rebuilt regions, so it proves nothing here"

        # 1. Nothing physically impossible beyond what the input already contained -- a hard
        #    invariant at every seed, never a ratchet.
        inherited = {
            (p.residue_labels, p.atom_names) for p in find_impossible_pairs(read_structure(source))
        }
        introduced = [
            p
            for p in find_impossible_pairs(model)
            if (p.residue_labels, p.atom_names) not in inherited
        ]
        assert introduced == [], f"{name} seed {seed}: --backbone introduced {introduced}"

        # 2. The rebuild introduces zero bond defects of its own.
        bonds = validate_bonds(model)
        assert not bonds.of_provenance("rebuilt"), (
            f"{name} seed {seed}: rebuilt-provenance bond defect: "
            + "; ".join(v.message for v in bonds.of_provenance("rebuilt"))
        )

        # 3. Every rebuilt residue carries a COMPLETE N/CA/C/O backbone, and the three bonds one
        #    residue determines are exact by construction. The cross-residue C-N bonds, including
        #    folded-domain seams, are covered by (2) and (4).
        for residue in rebuilt:
            atoms = _atoms_by_name(model, residue)
            missing = {"N", "CA", "C", "O"} - set(atoms)
            assert not missing, (
                f"{name} seed {seed}: rebuilt residue {residue} is missing {missing}"
            )
            for first, second, ideal, label in (
                ("N", "CA", N_CA_BOND_LENGTH, "N-CA"),
                ("CA", "C", CA_C_BOND_LENGTH, "CA-C"),
                ("C", "O", C_O_BOND_LENGTH, "C-O"),
            ):
                bond = float(np.linalg.norm(atoms[first] - atoms[second]))
                assert abs(bond - ideal) < 1e-6, (
                    f"{name} seed {seed} residue {residue}: {label} bond {bond:.6f} A vs {ideal}"
                )

        # 4. Boundary-aware CA generation makes every peptide seam exactly closable. Keep the
        #    validator/report agreement check too, so a future fallback cannot go unreported.
        #    The validator's bond check sees a seam only by its C-N bond length, so it is the
        #    seams reported for THAT it has to agree with: a seam can be strained by an angle or
        #    its omega with the bond exact.
        assert len(bonds.of_kind("seam")) == len(
            [s for s in report.backbone_seams if "C-N" in s.outside]
        )
        assert all(isinstance(s, SeamStrain) for s in report.backbone_seams)
        assert not report.backbone_seams, (
            f"{name} seed {seed}: boundary-aware generation left a strained seam"
        )

        # 5. Reproducible: the same seed yields byte-identical backbone atoms on a second run.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            again = rebuild(source, seed=seed, backbone=True, progress=False).models[0]
        assert np.array_equal(model.xyz, again.xyz), (
            f"{name} seed {seed}: --backbone output is not reproducible"
        )


class TestComplexes:
    """Multi-chain input, through the whole pipeline.

    The invariant is stated on the finished model rather than on the placement step, because
    that is what a user gets: two atoms DODO held rigid together are the same distance apart in
    the output as in the input, and a complex that arrives intact leaves intact.
    """

    DIMER = FIXTURES / "dnmt3a_dimer.pdb"

    @staticmethod
    def _interface_pairs(structure, cutoff: float = 5.0):
        from scipy.spatial import cKDTree

        chain_of = np.repeat(structure.chain_index, np.diff(structure.residue_atom_offsets))
        pairs = np.array(sorted(cKDTree(structure.xyz).query_pairs(cutoff)), dtype=np.int64)
        return pairs[chain_of[pairs[:, 0]] != chain_of[pairs[:, 1]]]

    def test_the_interface_survives_a_full_rebuild(self) -> None:
        from dodo.construct.assembly import find_rigid_units
        from dodo.io import read_structure
        from dodo.regions.identify import assign_regions

        original = read_structure(self.DIMER)
        probe = read_structure(self.DIMER)
        assign_regions(probe)
        assembly = find_rigid_units(probe)

        report = rebuild(self.DIMER, seed=0, n_models=1, progress=False)
        model = report.models[0]

        # Folded atoms are never regenerated, so they can be matched by identity. Loops inside a
        # folded domain ARE rebuilt, so they are excluded: they are not part of the rigid body.
        def index(structure):
            out = {}
            for atom in range(structure.n_atoms):
                residue = structure.residue_index[atom]
                out[
                    (
                        int(structure.chain_index[residue]),
                        int(structure.residue_number[residue]),
                        str(structure.atom_name[atom]),
                    )
                ] = atom
            return out

        before_index, after_index = index(original), index(model)
        worst = 0.0
        counted = 0
        for unit in assembly.units:
            if len(unit) < 2:
                continue
            keys = []
            for domain in unit.domains:
                loop_residues = {r for loop in domain.loops for r in range(loop.start, loop.stop)}
                atoms = probe.atom_slice_for_residues(domain.span.start, domain.span.stop)
                for atom in range(atoms.start, atoms.stop):
                    residue = probe.residue_index[atom]
                    if int(residue) in loop_residues:
                        continue
                    key = (
                        int(probe.chain_index[residue]),
                        int(probe.residue_number[residue]),
                        str(probe.atom_name[atom]),
                    )
                    if key in before_index and key in after_index:
                        keys.append(key)
            if len(keys) < 2:
                continue
            before = original.xyz[[before_index[k] for k in keys]]
            after = model.xyz[[after_index[k] for k in keys]]
            from scipy.spatial import cKDTree

            pairs = cKDTree(before).query_pairs(5.0, output_type="ndarray")
            if pairs.size == 0:
                continue
            d0 = np.linalg.norm(before[pairs[:, 0]] - before[pairs[:, 1]], axis=1)
            d1 = np.linalg.norm(after[pairs[:, 0]] - after[pairs[:, 1]], axis=1)
            worst = max(worst, float(np.abs(d1 - d0).max()))
            counted += len(pairs)
        assert counted > 10_000, "the fixture has no interface to check"
        assert worst < 1e-9, f"a rigid unit's internal geometry moved by {worst:.2e} A"

    def test_units_none_reproduces_the_old_behaviour(self) -> None:
        """Check the escape hatch actually escapes."""
        locked = rebuild(self.DIMER, seed=0, n_models=1, backbone=False, progress=False)
        loose = rebuild(
            self.DIMER, units="none", seed=0, n_models=1, backbone=False, progress=False
        )
        assert len(locked.rigid_units) == 1
        assert loose.rigid_units == []
        assert not np.array_equal(locked.models[0].xyz, loose.models[0].xyz)

    def test_experimental_moves_nothing(self) -> None:
        report = rebuild(
            self.DIMER, units="experimental", seed=0, n_models=1, backbone=False, progress=False
        )
        assert not [p for p in report.placements if p.moved]

    def test_predicted_repositions_linker_connected_domains(self) -> None:
        report = rebuild(
            self.DIMER, units="predicted", seed=0, n_models=1, backbone=False, progress=False
        )
        assert [p for p in report.placements if p.moved]
        # ...but not at the cost of the interface: the units holding it did not move.
        assert all(not u.moved for u in report.rigid_units)

    def test_an_unknown_units_mode_is_refused(self) -> None:
        from dodo.exceptions import InvalidParameterError

        with pytest.raises(InvalidParameterError, match="Unknown units"):
            rebuild(self.DIMER, units="everything", n_models=1, progress=False)

    def test_no_peptide_bond_is_invented_across_a_chain_break(self) -> None:
        """No peptide bond is invented across a chain break.

        A region ending at a chain's C terminus used to have its carbonyl aimed at the first
        nitrogen of the NEXT chain, producing "seams" of 71 and 149 A that were reported as
        strained peptide bonds rather than as the chain breaks they are.
        """
        report = rebuild(self.DIMER, seed=0, n_models=1, progress=False)
        # A clean rebuild legitimately has no strained seams to report. If there are any, none
        # may be the enormous cross-chain pseudo-bonds this regression guards against.
        assert all(seam.bond_length < 10.0 for seam in report.backbone_seams)


class TestUnmodelledResidues:
    """Rebuilding what a structure never modelled, from a reference sequence."""

    @staticmethod
    def _carved():
        from dodo.io import read_structure

        full = read_structure(FIXTURES / "dnmt3a.pdb")
        drop = np.zeros(full.n_residues, dtype=bool)
        for start, stop in ((0, 40), (440, 460), (600, 612), (887, 912)):
            drop[start:stop] = True
        return full.select_residues(~drop), full.sequence

    def test_the_missing_residues_are_built(self) -> None:
        partial, reference = self._carved()
        report = rebuild(partial, sequences={"A": reference}, seed=0, n_models=1, progress=False)
        model = report.models[0]
        assert model.sequence == reference
        assert int(model.inserted.sum()) == 97
        assert report.insertions is not None
        assert report.insertions.n_inserted == 97

    def test_inserted_residues_get_real_geometry(self) -> None:
        """An inserted alpha carbon must not still sit on the line it was parked on."""
        partial, reference = self._carved()
        report = rebuild(
            partial,
            sequences={"A": reference},
            seed=0,
            n_models=1,
            backbone=False,
            progress=False,
        )
        model = report.models[0]
        ca = model.ca_xyz
        bonds = np.linalg.norm(np.diff(ca, axis=0), axis=1)
        touching = model.inserted[1:] | model.inserted[:-1]
        assert touching.any()
        assert float(bonds[touching].min()) > 3.5
        assert float(bonds[touching].max()) < 4.1

    def test_the_provenance_flag_survives_to_the_model(self) -> None:
        partial, reference = self._carved()
        report = rebuild(partial, sequences={"A": reference}, seed=0, n_models=1, progress=False)
        assert int(report.models[0].inserted.sum()) == 97

    def test_nothing_happens_without_a_reference(self) -> None:
        partial, _ = self._carved()
        report = rebuild(partial, seed=0, n_models=1, progress=False)
        assert report.insertions is None
        assert int(report.models[0].inserted.sum()) == 0

    def test_a_fasta_file_works_end_to_end(self, tmp_path: Path) -> None:
        partial, reference = self._carved()
        path = tmp_path / "reference.fasta"
        path.write_text(f">A dnmt3a\n{reference}\n")
        report = rebuild(partial, fasta=path, seed=0, n_models=1, progress=False)
        assert report.models[0].sequence == reference

    def test_fill_missing_uses_the_deposited_sequence(self) -> None:
        """A chain with SEQRES carries its own reference; fill_missing opts into using it."""
        partial, reference = self._carved()
        partial.chains[0].full_sequence = reference
        off = rebuild(partial, seed=0, n_models=1, progress=False)
        on = rebuild(partial, fill_missing=True, seed=0, n_models=1, progress=False)
        assert off.models[0].n_residues < on.models[0].n_residues
        assert on.models[0].sequence == reference


class TestInputKind:
    """``units="auto"`` has to tell a measurement from a prediction, and say which it chose."""

    def test_a_prediction_resolves_to_predicted(self) -> None:
        """AlphaFold DB models and AlphaFold 3 server output declare no experimental method."""
        report = rebuild(FIXTURES / "dnmt3a.pdb", seed=0, n_models=1, progress=False)
        note = next(n for n in report.notes if "units=auto" in n)
        assert "'predicted'" in note
        assert [p for p in report.placements if p.moved]

    def test_a_declared_experimental_method_resolves_to_experimental(self) -> None:
        """6kn7 declares ELECTRON MICROSCOPY in both formats; nothing measured may move."""
        from dodo.io import read_structure

        original = read_structure(FIXTURES / "6kn7.pdb")
        report = rebuild(FIXTURES / "6kn7.pdb", seed=0, n_models=1, backbone=False, progress=False)
        note = next(n for n in report.notes if "units=auto" in n)
        assert "'experimental'" in note and "ELECTRON MICROSCOPY" in note
        assert not [p for p in report.placements if p.moved]
        # Every folded-domain atom is exactly where the file put it. Rebuilt loops inside a
        # folded domain are excluded: those residues are regenerated by design.
        from dodo.regions.identify import assign_regions
        from dodo.structure import DomainKind

        assign_regions(original)
        model = report.models[0]
        rigid = np.zeros(original.n_atoms, dtype=bool)
        for domain in original.domains:
            if domain.kind is not DomainKind.FOLDED:
                continue
            rigid[domain.atom_slice] = True
            for loop in domain.loops:
                rigid[original.atom_slice_for_residues(loop.start, loop.stop)] = False
        kept = {
            (
                int(model.chain_index[model.residue_index[a]]),
                int(model.residue_number[model.residue_index[a]]),
                str(model.atom_name[a]),
            ): a
            for a in range(model.n_atoms)
        }
        checked = 0
        for atom in np.flatnonzero(rigid)[::97]:  # a spread sample; the full set is 61,511
            residue = original.residue_index[atom]
            key = (
                int(original.chain_index[residue]),
                int(original.residue_number[residue]),
                str(original.atom_name[atom]),
            )
            if key in kept:
                assert np.array_equal(model.xyz[kept[key]], original.xyz[atom])
                checked += 1
        assert checked > 500

    def test_filling_in_residues_resolves_to_experimental(self) -> None:
        """Only a structure that did not model everything has residues to fill in."""
        partial, reference = TestUnmodelledResidues._carved()
        report = rebuild(partial, sequences={"A": reference}, seed=0, n_models=1, progress=False)
        note = next(n for n in report.notes if "units=auto" in n)
        assert "'experimental'" in note
        assert not [p for p in report.placements if p.moved]

    def test_an_explicit_mode_overrides_the_detection(self) -> None:
        partial, reference = TestUnmodelledResidues._carved()
        report = rebuild(
            partial,
            sequences={"A": reference},
            units="predicted",
            seed=0,
            n_models=1,
            progress=False,
        )
        assert not [n for n in report.notes if "units=auto" in n]

    def test_a_theoretical_model_is_not_experimental(self) -> None:
        """``EXPDTA THEORETICAL MODEL`` is the PDB's own marker for a computed structure."""
        from dodo.structure import classify_experimental_method

        assert classify_experimental_method("THEORETICAL MODEL") is None
        assert classify_experimental_method(None) is None
        assert classify_experimental_method("?") is None
        assert classify_experimental_method("X-RAY DIFFRACTION") == "X-RAY DIFFRACTION"
        assert classify_experimental_method("  electron   microscopy ") == "ELECTRON MICROSCOPY"


class TestProgressStages:
    """Progress has to cover the whole rebuild, not just the region loop.

    The bar used to be created after the file was read and sized only for the regions, so on a
    597 MB assembly the first two minutes -- and then region identification, filling in
    unmodelled residues, finding rigid units and positioning them -- were silent. A stage that
    sets a label and then works without advancing is no better: tqdm only redraws when something
    moves, so a frozen line is exactly the thing this is meant to prevent. Hence the assertion
    is that every stage's counter *reaches its total*, not merely that a stage was announced.
    """

    class _Spy:
        """A tracker that records what each stage counted, in place of a real bar."""

        def __init__(self) -> None:
            self.stages: list[tuple[str, int, int | None]] = []
            self._label = "start"
            self._total: int | None = None
            self._n = 0

        def stage(self, label: str, total: int | None = None, unit: str = "") -> None:
            self.stages.append((self._label, self._n, self._total))
            self._label, self._total, self._n = label, total, 0

        def batched(self, batch: int):
            return self.advance

        def advance(self, amount: int = 1) -> None:
            self._n += amount

        def describe(self, text: str) -> None:
            return

        def next_model(self, done: int, total: int) -> None:
            return

        def close(self) -> None:
            self.stages.append((self._label, self._n, self._total))

    def _run(self, monkeypatch: pytest.MonkeyPatch, **kwargs: object):
        from dodo.construct import pipeline as pipeline_module

        spy = self._Spy()
        monkeypatch.setattr(pipeline_module, "_progress_bar", lambda requested: spy)
        report = rebuild(progress=True, seed=0, n_models=1, **kwargs)  # type: ignore[arg-type]
        return spy, report

    def test_every_stage_of_a_complex_rebuild_is_covered(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        spy, _ = self._run(monkeypatch, source=FIXTURES / "dnmt3a_dimer.pdb")
        labels = [label for label, _n, _total in spy.stages]
        assert any(label.startswith("reading") for label in labels)
        for expected in (
            "identifying regions",
            "finding rigid units",
            "positioning folded domains",
            "rebuilding",
        ):
            assert expected in labels, f"no progress stage for {expected!r}; labels were {labels}"

    def test_reading_is_a_stage_of_its_own(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """The single longest silent stretch on a large file, and it used to have no bar at all."""
        spy, _ = self._run(monkeypatch, source=FIXTURES / "dnmt3a_dimer.pdb")
        label, counted, _total = next(
            entry for entry in spy.stages if entry[0].startswith("reading")
        )
        assert "dnmt3a_dimer.pdb" in label
        assert counted == 14292, "the reader reported a different number of records than it read"

    def test_every_measured_stage_reaches_its_total(self, monkeypatch: pytest.MonkeyPatch) -> None:
        spy, _ = self._run(monkeypatch, source=FIXTURES / "dnmt3a_dimer.pdb")
        for label, counted, total in spy.stages:
            if total is None:
                continue
            assert counted == total, f"stage {label!r} stopped at {counted} of {total}"

    def test_filling_in_residues_is_its_own_stage(self, monkeypatch: pytest.MonkeyPatch) -> None:
        partial, reference = TestUnmodelledResidues._carved()
        spy, _ = self._run(monkeypatch, source=partial, sequences={"A": reference})
        labels = [label for label, _n, _total in spy.stages]
        assert "filling in unmodelled residues" in labels

    def test_a_structure_passed_in_memory_has_no_reading_stage(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        from dodo.io import read_structure

        structure = read_structure(FIXTURES / "dnmt3a.pdb")
        spy, _ = self._run(monkeypatch, source=structure)
        assert not [label for label, _n, _total in spy.stages if label.startswith("reading")]

    def test_progress_false_costs_nothing(self) -> None:
        """The no-op tracker must answer every call the real one does."""
        from dodo.construct.pipeline import _NoProgress, _Progress, _progress_bar

        tracker = _progress_bar(False)
        assert isinstance(tracker, _NoProgress)
        tracker.stage("x", total=3, unit="y")
        tracker.batched(10)(5)
        tracker.advance(1)
        tracker.describe("z")
        tracker.next_model(1, 2)
        tracker.close()
        assert set(_NoProgress.__slots__ or ()) == set()
        assert {name for name in dir(_Progress) if not name.startswith("_")} <= {
            name for name in dir(_NoProgress) if not name.startswith("_")
        }


class TestObservedResiduesAreStatic:
    """In an experimental structure, a resolved residue stays put -- however few there are.

    The rule, in Ryan's words: a residue resolved in the map is "sufficiently static to be
    resolved", so it is left exactly where the experiment put it. It is not a claim that those
    residues form a folded domain. What is missing is what is dynamic, and that is what gets
    built.

    This class exists because the opposite happened. Region identification needs
    MIN_FOLDED_DOMAIN_LENGTH residues before it calls anything folded, so a chain with 19
    residues resolved got NO folded domain, the whole chain became one anchor-free region, and
    DODO regenerated it and landed it on a centroid computed from placeholder coordinates.
    Measured on the 7R5J nuclear pore: 48 of the 56 Nup98 copies model only 19 residues each,
    and every one was flung up to 855 A out of the pore -- 38 detached islands in the output,
    visible as free-floating IDRs in ChimeraX.
    """

    @staticmethod
    def _sparse_chain():
        """dnmt3a with 19 residues resolved, and the full-length sequence to restore."""
        from dodo.io import read_structure

        full = read_structure(FIXTURES / "dnmt3a.pdb")
        keep = np.zeros(full.n_residues, dtype=bool)
        keep[596:615] = True
        return full.select_residues(keep), full.sequence

    def test_the_observed_residues_do_not_move_at_all(self) -> None:
        partial, reference = self._sparse_chain()
        before = partial.ca_xyz.copy()
        report = rebuild(partial, sequences={"A": reference}, seed=0, n_models=1, progress=False)
        model = report.models[0]
        observed = np.flatnonzero(~model.inserted)
        assert observed.size == 19
        assert np.abs(model.ca_xyz[observed] - before).max() == 0.0

    def test_too_few_to_be_a_domain_still_anchors_the_chain(self) -> None:
        """19 residues is below MIN_FOLDED_DOMAIN_LENGTH, and that must not matter here."""
        from dodo.constants import MIN_FOLDED_DOMAIN_LENGTH
        from dodo.structure import DomainKind

        partial, reference = self._sparse_chain()
        assert MIN_FOLDED_DOMAIN_LENGTH > 19
        report = rebuild(partial, sequences={"A": reference}, seed=0, n_models=1, progress=False)
        domains = report.models[0].chains[0].domains
        folded = [d for d in domains if d.kind is DomainKind.FOLDED]
        assert len(folded) == 1 and len(folded[0].span) == 19
        # ...and the missing residues hang off it as anchored regions, not as a free chain.
        assert [d.kind for d in domains].count(DomainKind.IDR) == 2

    def test_nothing_floats(self) -> None:
        """The symptom itself: one spatially connected piece, not two."""
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        from scipy.spatial import cKDTree

        partial, reference = self._sparse_chain()
        report = rebuild(partial, sequences={"A": reference}, seed=0, n_models=1, progress=False)
        ca = report.models[0].ca_xyz
        pairs = cKDTree(ca).query_pairs(6.0, output_type="ndarray")
        rows = np.concatenate([np.arange(len(ca) - 1), pairs[:, 0]])
        cols = np.concatenate([np.arange(1, len(ca)), pairs[:, 1]])
        count, _ = connected_components(
            coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(ca), len(ca))),
            directed=False,
        )
        assert count == 1

    def test_the_chain_comes_out_continuous(self) -> None:
        partial, reference = self._sparse_chain()
        report = rebuild(
            partial,
            sequences={"A": reference},
            seed=0,
            n_models=1,
            backbone=False,
            progress=False,
        )
        bonds = np.linalg.norm(np.diff(report.models[0].ca_xyz, axis=0), axis=1)
        assert bonds.min() > 3.5 and bonds.max() < 4.1

    def test_predicted_mode_is_untouched_by_the_rule(self) -> None:
        """The rule is about measurements. A prediction models everything and re-samples freely."""
        report = rebuild(FIXTURES / "dnmt3a.pdb", seed=0, n_models=1, progress=False)
        assert not [n for n in report.notes if "experimental input" in n]
        assert report.n_built > 0

    def test_an_experimental_file_with_nothing_missing_says_so(self) -> None:
        """Following the rule to its end: if everything was observed, there is nothing to build."""
        report = rebuild(FIXTURES / "6kn7.pdb", seed=0, n_models=1, backbone=False, progress=False)
        assert report.n_built == 0
        assert any("nothing was rebuilt" in note for note in report.notes)
        assert any("--fasta" in note for note in report.notes)


# ----------------------------------------------------------------------------------------------
# Regression tests for the December 2026 review. Each class names the defect it pins.
# ----------------------------------------------------------------------------------------------


def _new_chain_breaks(before: Structure, after: Structure, limit: float = 4.2) -> list[str]:
    """List residue pairs bonded in ``before`` that are over ``limit`` apart in ``after``."""

    def keyed(structure: Structure) -> dict[tuple[int, int, str], int]:
        return {
            (
                int(structure.chain_index[i]),
                int(structure.residue_number[i]),
                str(structure.insertion_code[i]),
            ): i
            for i in range(structure.n_residues)
        }

    index_before = keyed(before)
    ca_before, ca_after = before.ca_xyz, after.ca_xyz
    keys = list(keyed(after))
    broken = []
    for i in range(after.n_residues - 1):
        if after.chain_index[i] != after.chain_index[i + 1]:
            continue
        first, second = index_before.get(keys[i]), index_before.get(keys[i + 1])
        if first is None or second is None or second != first + 1:
            continue
        was = float(np.linalg.norm(ca_before[second] - ca_before[first]))
        now = float(np.linalg.norm(ca_after[i + 1] - ca_after[i]))
        if was <= limit < now:
            broken.append(f"{keys[i][1]}|{keys[i + 1][1]}: {was:.2f} -> {now:.1f} A")
    return broken


def _dnmt3a_fragment(keep: object, **edits: str) -> tuple[Structure, str]:
    """Residues of dnmt3a for which ``keep(number)`` holds, numbering kept; and the full sequence.

    ``edits`` renames residues, as ``r500="ALA"``.
    """
    full = read_structure(DNMT3A)
    cut = full.select_residues(np.array([bool(keep(int(n))) for n in full.residue_number]))  # type: ignore[operator]
    for key, name in edits.items():
        cut.residue_name[int(np.flatnonzero(cut.residue_number == int(key[1:]))[0])] = name
    return cut, full.sequence


def _arf19_without(first: int, last: int) -> Structure:
    full = read_structure(FIXTURES / "arf19.pdb")
    return full.select_residues((full.residue_number < first) | (full.residue_number > last))


def _ca_distance(structure: Structure, first_number: int, second_number: int) -> float:
    i = int(np.flatnonzero(structure.residue_number == first_number)[0])
    j = int(np.flatnonzero(structure.residue_number == second_number)[0])
    return float(np.linalg.norm(structure.ca_xyz[j] - structure.ca_xyz[i]))


class TestNumberingBreaksAreNotBridged:
    """A region must never be built as one chain across residues the file does not contain.

    arf19 with residues 500-520 cut out of its long linker, numbering untouched and no header:
    the two sides, 35.86 A apart, came out 3.81 A apart with a 1.33 A peptide bond between them,
    and the report said "nothing was missing from it".
    """

    def test_auto_reads_the_gap_as_missing_residues_and_says_where(self) -> None:
        gapped = _arf19_without(500, 520)
        report = rebuild(gapped, seed=0, progress=False)
        note = next(n for n in report.notes if "units=auto" in n)
        assert "'experimental'" in note
        assert "499" in note and "521" in note
        assert "fasta=" in note and "sequences=" in note
        assert "nothing was missing" not in " ".join(report.notes)

    def test_auto_builds_nothing_across_it(self) -> None:
        gapped = _arf19_without(500, 520)
        report = rebuild(gapped, seed=0, progress=False)
        model = report.models[0]
        assert model.n_atoms == gapped.n_atoms
        assert float(np.abs(model.xyz - gapped.xyz).max()) == 0.0
        assert _ca_distance(model, 499, 521) == pytest.approx(35.86, abs=0.01)

    def test_there_is_no_peptide_bond_across_the_gap(self) -> None:
        """What the reviewer's script measured: C(499)-N(521), 1.329 A before the fix."""
        gapped = _arf19_without(500, 520)
        for units in ("auto", "predicted"):
            model = rebuild(gapped, units=units, seed=0, progress=False).models[0]
            i = int(np.flatnonzero(model.residue_number == 499)[0])
            atoms = _atoms_by_name(model, i), _atoms_by_name(model, i + 1)
            assert float(np.linalg.norm(atoms[1]["N"] - atoms[0]["C"])) > 30.0, units

    def test_explicit_predicted_leaves_the_broken_region_and_names_the_break(self) -> None:
        gapped = _arf19_without(500, 520)
        report = rebuild(gapped, units="predicted", seed=0, progress=False)
        (broken,) = [o for o in report.outcomes if not o.built]
        assert broken.residues[0] < 500 < broken.residues[1]
        assert "between residues 499 and 521" in (broken.reason or "")
        assert not broken.skipped and broken in report.blocking_failures
        assert not report.ok, "the caller asked for it to be rebuilt and it could not be"
        assert report.n_built == len(report.outcomes) - 1, "every other region is still built"
        assert any("break(s) in the chain" in n and "499" in n for n in report.notes)

    def test_explicit_predicted_tears_nothing_apart(self) -> None:
        """The unbuilt region ties its two folded domains together and rides with them."""
        gapped = _arf19_without(500, 520)
        report = rebuild(gapped, units="predicted", seed=0, progress=False)
        model = report.models[0]
        assert _new_chain_breaks(gapped, model) == []
        assert _ca_distance(model, 499, 521) == pytest.approx(_ca_distance(gapped, 499, 521))
        assert not [p for p in report.placements if p.moved]

    def test_a_complete_prediction_is_still_a_prediction(self) -> None:
        report = rebuild(FIXTURES / "arf19.pdb", seed=0, backbone=False, progress=False)
        assert "'predicted'" in next(n for n in report.notes if "units=auto" in n)
        assert report.n_built == len(report.outcomes) == 4


class TestSkippedRegionsAreNotLeftBehind:
    """End to end: nothing bonded in the input may be torn apart by a region being left alone."""

    def test_a_skipped_tail_follows_its_domain(self) -> None:
        """arf19, ``min_length=50``: 1041|1042 ended 165.2 A apart."""
        source = read_structure(FIXTURES / "arf19.pdb")
        report = rebuild(source, min_length=50, seed=0, backbone=False, progress=False)
        assert [p for p in report.placements if p.moved], "a domain must move to test this"
        assert _new_chain_breaks(source, report.models[0]) == []

    def test_a_skipped_link_follows_both_its_domains(self) -> None:
        """p300, ``min_length=51``: 1527|1528 and 1577|1578 ended 132 and 125 A apart."""
        source = read_structure(FIXTURES / "p300.pdb")
        report = rebuild(source, min_length=51, seed=0, backbone=False, progress=False)
        assert [p for p in report.placements if p.moved]
        assert _new_chain_breaks(source, report.models[0]) == []

    def test_a_short_tail_from_a_region_spec_follows_its_domain(self) -> None:
        """Default ``min_length``: a 3-residue tail was left 79.2 A behind with ``ok=True``."""
        from dodo.regions.identify import Strategy, assign_regions_from_spec

        source = read_structure(DNMT3A)
        assign_regions_from_spec(
            source,
            {
                "A": [
                    ("idr", 1, 282),
                    ("folded", 283, 432),
                    ("idr", 433, 473),
                    ("folded", 474, 909),
                    ("idr", 910, 912),
                ]
            },
        )
        report = rebuild(source, strategy=Strategy.PRESET, seed=0, backbone=False, progress=False)
        assert [p for p in report.placements if p.moved]
        assert _new_chain_breaks(read_structure(DNMT3A), report.models[0]) == []


class TestALengthSkipIsNotAFailure:
    def test_skipped_regions_do_not_fail_the_run(self) -> None:
        """arf19 under ``min_length=50`` reported three blocking failures: all three were skips."""
        report = rebuild(
            FIXTURES / "arf19.pdb", min_length=50, seed=0, backbone=False, progress=False
        )
        assert sorted(o.residues for o in report.skipped) == [(1, 20), (228, 238), (1042, 1086)]
        assert report.failures == [] and report.blocking_failures == []
        assert report.ok
        assert all(o.tolerated and not o.built for o in report.skipped)

    def test_the_summary_calls_them_what_they_are(self) -> None:
        report = rebuild(
            FIXTURES / "arf19.pdb", min_length=50, seed=0, backbone=False, progress=False
        )
        summary = report.summary()
        assert (
            "3 region(s) shorter than the minimum length were left as the input had them" in summary
        )
        assert "failure(s)" not in summary and "NOT BUILT" not in summary

    def test_a_real_failure_of_the_same_length_still_fails(self) -> None:
        from dodo.construct.pipeline import RebuildReport, RegionOutcome

        def outcome(*, skipped: bool) -> RegionOutcome:
            return RegionOutcome(
                model=1,
                chain_id="A",
                residues=(1, 45),
                n_residues=45,
                built=False,
                skipped=skipped,
                reason="probe",
            )

        assert RebuildReport(outcomes=[outcome(skipped=True)]).ok
        assert not RebuildReport(outcomes=[outcome(skipped=False)]).ok


class TestDroppedModelsDoNotDecideOk:
    """``ok`` judges the models a caller is handed, not one that was left out of them."""

    @staticmethod
    def _report(*, failed_model: int, dropped: list[int]) -> object:
        from dodo.construct.pipeline import RebuildReport, RegionOutcome

        outcomes = [
            RegionOutcome(
                model=model,
                chain_id="A",
                residues=(1, 48),
                n_residues=48,
                built=model != failed_model,
                reason=None if model != failed_model else "probe",
            )
            for model in (1, 2, 3)
        ]
        return RebuildReport(outcomes=outcomes, dropped_models=dropped)

    def test_a_failure_in_a_dropped_model_is_not_blocking(self) -> None:
        report = self._report(failed_model=1, dropped=[1])
        assert report.ok  # type: ignore[attr-defined]
        assert report.blocking_failures == []  # type: ignore[attr-defined]
        assert len(report.failures) == 1, "it is still on record"  # type: ignore[attr-defined]

    def test_a_failure_in_a_model_that_was_kept_still_is(self) -> None:
        report = self._report(failed_model=1, dropped=[3])
        assert not report.ok  # type: ignore[attr-defined]

    def test_reconciliation_records_what_it_dropped(self) -> None:
        from dodo.construct.pipeline import RebuildReport, _reconcile_ensemble_topology

        source = read_structure(DNMT3A)
        smaller = source.select_residues(np.arange(source.n_residues) < source.n_residues - 5)
        report = RebuildReport(models=[smaller, source, source.copy()], model_numbers=[1, 2, 3])
        _reconcile_ensemble_topology(report)
        assert report.model_numbers == [2, 3]
        assert report.dropped_models == [1]


class TestExperimentalEnsemblesScatter:
    def test_each_model_of_a_terminal_region_gets_its_own_target(self) -> None:
        """The draws were keyed on regions that the experimental re-tiling then replaced.

        Measured on the 7R5J subset: 8 targets drawn, none used, and a 2,465-residue tail
        steered to 331.2 A in every one of 4 models.

        The fragment starts inside dnmt3a's disordered N-terminal region, so before the
        re-tiling the terminal region is the 50 residues filled in PLUS the 83 observed
        disordered ones, and afterwards it is the 50 alone. That change of span is the point:
        a region whose span the re-tiling leaves alone was never affected.
        """
        fragment, full = _dnmt3a_fragment(lambda n: 200 <= n <= 700)
        report = rebuild(
            fragment,
            sequences={"A": full[149:700]},
            n_models=4,
            seed=0,
            backbone=False,
            progress=False,
        )
        assert "'experimental'" in next(n for n in report.notes if "units=auto" in n)
        tail = [o for o in report.outcomes if o.residues == (150, 199)]
        assert len(tail) == 4 and all(o.built and o.steered for o in tail)
        requested = [float(o.requested_end_to_end or 0.0) for o in tail]
        assert len({round(r, 3) for r in requested}) == 4, requested
        assert tail[0].target is not None
        assert float(np.mean(requested)) == pytest.approx(tail[0].target.end_to_end, rel=1e-6)

    def test_a_predicted_ensemble_draws_what_it_always_did(self) -> None:
        """No random number is consumed between the old position of the draw and the new one.

        The four values are what the code drew before the draw was moved, measured on it.
        """
        report = rebuild(DNMT3A, n_models=4, seed=0, backbone=False, progress=False)
        tail = [o for o in report.outcomes if o.residues == (1, 282)]
        drawn = [round(float(o.requested_end_to_end or 0.0), 2) for o in tail]
        assert drawn == [78.9, 77.58, 208.37, 167.21]


def _ca_only(structure: Structure) -> Structure:
    """Return the same residues as alpha carbons only: a model no seam can be pinned in."""
    return structure.select_atoms(structure.atom_name == "CA")


class TestOuterAnchors:
    """The residue beyond an anchor pins the junction angle -- when there is one to give.

    Two worlds since seam pins. Where a region meets a residue with backbone atoms, its end
    residue is PLACED from them, the walk is anchored on that placed residue, and the folded
    residue is the one beyond: there is always one to give, and no junction is left open. Where
    the neighbour is an alpha carbon and nothing else there is nothing to pin against, the walk
    is anchored on the neighbour itself, and the residue beyond THAT is needed exactly as
    before -- so every scenario here is run CA-only for the behaviour it was written for, and
    with its backbone for what pins make of it.
    """

    _BETWEEN_TWO_GAPS = staticmethod(lambda n: 480 <= n <= 600 or n == 606 or 612 <= n <= 900)

    @pytest.mark.parametrize("ca_only", [False, True])
    def test_one_observed_residue_between_two_gaps_loses_neither(self, ca_only: bool) -> None:
        """A placeholder was handed over as the outer anchor, and both gaps failed on it."""
        fragment, full = _dnmt3a_fragment(self._BETWEEN_TWO_GAPS)
        if ca_only:
            fragment = _ca_only(fragment)
        for units in ("auto", "predicted"):
            report = rebuild(
                fragment, sequences={"A": full[479:900]}, units=units, seed=0, progress=False
            )
            assert report.n_built == len(report.outcomes) == 2, units
            assert report.models[0].n_residues == 421, units
            assert report.models[0].sequence == full[479:900], units

    def test_the_junction_left_open_is_recorded_on_the_region_built_first(self) -> None:
        """CA-only: the walk is anchored on residue 606 and needs 607, which does not exist yet."""
        fragment, full = _dnmt3a_fragment(self._BETWEEN_TWO_GAPS)
        report = rebuild(_ca_only(fragment), sequences={"A": full[479:900]}, seed=0, progress=False)
        first, second = sorted(report.outcomes, key=lambda o: o.residues)
        assert first.pinned == second.pinned == ()
        loose = [o for o in (first, second) if o.unconstrained_junctions]
        assert len(loose) == 1, "exactly one of the two is built before its neighbour exists"
        assert "had not been built yet" in (loose[0].reason or "")

    @pytest.mark.parametrize("seed", [0, 1, 2])
    def test_a_pinned_junction_is_not_left_open(self, seed: int) -> None:
        """With its backbone, residue 606 places both its neighbours and neither waits on the other.

        605 goes on the circle 606's N and CA allow; 607 goes where 606's CA, C and O dictate --
        which is known before 607 is built, so the region built first leaves nothing open.
        """
        from dodo.construct import seams

        fragment, full = _dnmt3a_fragment(self._BETWEEN_TWO_GAPS)
        report = rebuild(fragment, sequences={"A": full[479:900]}, seed=seed, progress=False)
        for outcome in report.outcomes:
            assert outcome.built
            assert outcome.pinned == ("n_anchor", "c_anchor")
            assert outcome.unconstrained_junctions == ()
            assert not outcome.relaxed_anchors
            assert outcome.reason is None
        model = report.models[0]
        index = {int(n): i for i, n in enumerate(model.residue_number)}
        lone = _atoms_by_name(model, index[606])
        dictated = seams.after_anchor(lone["CA"], lone["C"], lone["O"]).ca
        assert np.allclose(model.ca_xyz[index[607]], dictated, atol=1e-9)
        assert np.linalg.norm(model.ca_xyz[index[605]] - lone["N"]) == pytest.approx(
            seams.CA_TO_NEXT_N, abs=1e-9
        )
        # The angle the two placed neighbours make at the residue that placed them is one a
        # real backbone shows.
        u = model.ca_xyz[index[605]] - lone["CA"]
        v = model.ca_xyz[index[607]] - lone["CA"]
        angle = np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))
        assert BACKBONE_ANGLE_OBSERVED_MIN <= angle <= BACKBONE_ANGLE_OBSERVED_MAX

    @pytest.mark.parametrize(
        "keep, junction, wording",
        [
            (lambda n: n == 480 or 486 <= n <= 900, "n_anchor", "first residue of the chain"),
            (lambda n: 480 <= n <= 894 or n == 900, "c_anchor", "last residue of the chain"),
        ],
    )
    def test_a_gap_next_to_the_end_of_a_chain_builds(
        self, keep: object, junction: str, wording: str
    ) -> None:
        """A gap here raised ``UnconstrainedJunctionWarning`` straight out of ``rebuild``."""
        fragment, full = _dnmt3a_fragment(keep)
        report = rebuild(_ca_only(fragment), sequences={"A": full[479:900]}, seed=0, progress=False)
        (outcome,) = report.outcomes
        assert outcome.built
        assert outcome.pinned == ()
        assert outcome.unconstrained_junctions == (junction,)
        assert wording in (outcome.reason or "")
        assert report.models[0].sequence == full[479:900]

    @pytest.mark.parametrize(
        "keep",
        [lambda n: n == 480 or 486 <= n <= 900, lambda n: 480 <= n <= 894 or n == 900],
        ids=["after the first residue", "before the last residue"],
    )
    def test_a_pinned_gap_next_to_the_end_of_a_chain_has_no_open_junction(
        self, keep: object
    ) -> None:
        """A chain's end residue has the atoms to pin against, and a pin needs no neighbour beyond.

        What that residue lacks is a residue beyond it. The walk is anchored on the pinned
        residue, and the residue beyond THAT is the chain's end residue itself.
        """
        fragment, full = _dnmt3a_fragment(keep)
        report = rebuild(fragment, sequences={"A": full[479:900]}, seed=0, progress=False)
        (outcome,) = report.outcomes
        assert outcome.built
        assert outcome.pinned == ("n_anchor", "c_anchor")
        assert outcome.unconstrained_junctions == ()
        assert outcome.reason is None
        assert report.models[0].sequence == full[479:900]

    @pytest.mark.parametrize("ca_only", [False, True])
    def test_an_ordinary_region_records_no_open_junction(self, ca_only: bool) -> None:
        source = read_structure(DNMT3A)
        if ca_only:
            source = _ca_only(source)
        report = rebuild(source, seed=0, backbone=False, progress=False)
        assert all(o.unconstrained_junctions == () for o in report.outcomes)

    def test_a_junction_the_pipeline_should_have_constrained_is_still_an_error(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The warning is silenced only for the junctions known to be open, never wholesale.

        Simulate the regression the promotion exists to catch: the outer residue is there, and
        the pipeline fails to pass it on. CA-only, where the walk is anchored on the folded
        residues themselves and it is :func:`_outer_ca` that supplies the residue beyond.
        """
        import dodo.construct.pipeline as pipeline
        from dodo.engines.walk import UnconstrainedJunctionWarning

        monkeypatch.setattr(pipeline, "_outer_ca", lambda *_a, **_k: None)
        with pytest.raises(UnconstrainedJunctionWarning):
            rebuild(_ca_only(read_structure(DNMT3A)), seed=0, backbone=False, progress=False)

    def test_a_pinned_junction_left_unconstrained_is_an_error_too(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The same regression in the pinned world: the folded residue beyond a pin is dropped.

        With pins the residue beyond the walk's anchor is the folded residue the pin was placed
        from, and :func:`_walk_to_target` is what passes it on. Lose it on the way to the
        engine and the request leaves a junction open that nothing accounts for.
        """
        import dodo.construct.pipeline as pipeline
        from dodo.engines.walk import UnconstrainedJunctionWarning

        real_walk = pipeline._walk
        seen: list[tuple[bool, bool]] = []

        def forgetful(**kwargs: object) -> object:
            seen.append((kwargs["n_outer"] is not None, kwargs["c_outer"] is not None))
            return real_walk(**{**kwargs, "n_outer": None, "c_outer": None})

        monkeypatch.setattr(pipeline, "_walk", forgetful)
        with pytest.raises(UnconstrainedJunctionWarning, match="c_anchor and n_anchor"):
            rebuild(DNMT3A, seed=0, backbone=False, progress=False)
        # ...and what was dropped really had been supplied: the first region built is a loop
        # between two folded residues, pinned at both ends.
        assert seen == [(True, True)]

    def test_the_check_names_only_the_junction_nobody_expected(self) -> None:
        """:func:`_walk` itself: an expected open junction passes, an unexpected one does not."""
        import dodo.construct.pipeline as pipeline
        from dodo.engines.walk import SelfAvoidingWalk, UnconstrainedJunctionWarning

        arguments: dict[str, object] = {
            "engine": SelfAvoidingWalk(),
            "rng": np.random.default_rng(0),
            "label": "test",
            "sequence": "GSGSG",
            "n_anchor": np.zeros(3),
            "c_anchor": None,
            "n_outer": None,
            "c_outer": None,
            "obstacles": None,
            "target": 10.0,
            "mean_target": None,
        }
        with pytest.raises(
            UnconstrainedJunctionWarning, match="junction at n_anchor unconstrained"
        ):
            pipeline._walk(**arguments, expected_loose=set())  # type: ignore[arg-type]
        with warnings.catch_warnings():
            # The engine's own warning for the junction is the caller's to silence, by category.
            warnings.simplefilter("ignore", category=UnconstrainedJunctionWarning)
            coords, failure = pipeline._walk(**arguments, expected_loose={"n_anchor"})  # type: ignore[arg-type]
        assert failure is None and coords is not None and coords.shape == (5, 3)

    def test_an_expected_open_junction_does_not_hide_an_unexpected_one(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import dodo.construct.pipeline as pipeline
        from dodo.engines.walk import UnconstrainedJunctionWarning

        # A gap after the first residue: n_anchor is legitimately open, c_anchor is not.
        fragment, full = _dnmt3a_fragment(lambda n: n == 480 or 486 <= n <= 900)
        monkeypatch.setattr(pipeline, "_outer_ca", lambda *_a, **_k: None)
        with pytest.raises(UnconstrainedJunctionWarning) as raised:
            rebuild(_ca_only(fragment), sequences={"A": full[479:900]}, seed=0, progress=False)
        # The error is the pipeline's own check, and it names the junction that should not be
        # open -- not the one that legitimately is.
        assert "junction at c_anchor unconstrained" in str(raised.value)
        assert "n_anchor" not in str(raised.value)

    def test_the_warning_is_silenced_by_category_not_by_its_wording(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Reword the engine's warning and an expected open junction still builds quietly."""
        import dodo.engines.walk as walk
        from dodo.engines.walk import UnconstrainedJunctionWarning

        real_warn = warnings.warn
        reworded: list[str] = []

        def rewording_warn(
            message: object, category: object = None, *args: object, **kwargs: object
        ) -> None:
            if category is UnconstrainedJunctionWarning:
                reworded.append(str(message))
                message = "something else entirely"
            real_warn(message, category, *args, **kwargs)  # type: ignore[call-overload]

        monkeypatch.setattr(walk.warnings, "warn", rewording_warn)
        fragment, full = _dnmt3a_fragment(lambda n: n == 480 or 486 <= n <= 900)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            report = rebuild(
                _ca_only(fragment), sequences={"A": full[479:900]}, seed=0, progress=False
            )
        assert reworded, "the engine never warned, so this proved nothing"
        assert report.n_built == 1


class TestFreeRegionCentroid:
    def test_it_is_taken_from_observed_residues_only(self) -> None:
        """With 200 residues added to a 60-residue chain it landed 323.7 A from the chain."""
        path = FIXTURES / "idr_frame_backbone.pdb"
        source = read_structure(path)
        reference = source.sequence + "GS" * 100
        for units in ("predicted", "none"):
            report = rebuild(
                path,
                sequences={"A": reference},
                units=units,
                seed=0,
                backbone=False,
                progress=False,
            )
            model = report.models[0]
            assert model.n_residues == 260 and report.n_built == 1
            np.testing.assert_allclose(
                model.ca_xyz.mean(axis=0), source.ca_xyz.mean(axis=0), atol=1e-6
            )


class TestNonStandardResiduesDoNotCrash:
    """One unknown residue in a disordered region raised ``ValueError`` out of ``rebuild``."""

    def test_an_unknown_residue_in_a_rebuilt_region(self) -> None:
        source = read_structure(DNMT3A)
        source.residue_name[int(np.flatnonzero(source.residue_number == 100)[0])] = "UNK"
        report = rebuild(source, seed=0, backbone=False, progress=False)
        assert report.ok and report.n_built == 3
        note = next(n for n in report.notes if "non-standard residue(s)" in n)
        assert "chain A residues 1-282" in note and "X->G" in note
        assert report.models[0].residue_name[99] == "UNK", "the residue itself is not renamed"
        target = next(o.target for o in report.outcomes if o.residues == (1, 282))
        assert target is not None and target.substituted == 1

    def test_the_substitution_is_noted_once_however_many_models(self) -> None:
        source = read_structure(DNMT3A)
        source.residue_name[int(np.flatnonzero(source.residue_number == 100)[0])] = "UNK"
        report = rebuild(source, n_models=3, seed=0, backbone=False, progress=False)
        assert sum("non-standard residue(s)" in n for n in report.notes) == 1

    def test_a_reference_sequence_containing_x(self) -> None:
        fragment, full = _dnmt3a_fragment(lambda n: 480 <= n <= 860)
        reference = full[479:870] + "X" + full[871:900]
        report = rebuild(
            fragment, sequences={"A": reference}, seed=0, backbone=False, progress=False
        )
        assert report.ok and report.n_built == 1
        assert report.models[0].sequence == reference
        assert any("non-standard residue(s)" in n for n in report.notes)

    def test_a_fasta_file_containing_x(self, tmp_path: Path) -> None:
        fragment, full = _dnmt3a_fragment(lambda n: 480 <= n <= 860)
        reference = full[479:870] + "X" + full[871:900]
        path = tmp_path / "reference.fasta"
        path.write_text(f">A dnmt3a, one residue unknown\n{reference}\n")
        report = rebuild(fragment, fasta=path, seed=0, backbone=False, progress=False)
        assert report.ok and report.n_built == 1
        assert report.models[0].sequence == reference
        assert any("X->G" in n for n in report.notes)

    def test_a_mostly_unknown_region_uses_the_analytical_estimate_and_says_so(self) -> None:
        fragment, full = _dnmt3a_fragment(lambda n: 480 <= n <= 860)
        reference = full[479:860] + "X" * 40
        report = rebuild(
            fragment, sequences={"A": reference}, seed=0, backbone=False, progress=False
        )
        (outcome,) = report.outcomes
        assert outcome.built and outcome.target is not None
        assert outcome.target.source == "analytical"
        assert any(
            "analytical estimate rather than an ALBATROSS prediction" in n for n in report.notes
        )

    def test_a_sequence_build_with_unknown_residues(self) -> None:
        report = build_from_sequence("GSGSGSXGSGSGSGSGSGSU", seed=0)
        assert report.ok and len(report.models) == 1
        assert any("non-standard residue(s)" in n and "U->C" in n for n in report.notes)
        assert list(report.models[0].residue_name[[6, 19]]) == ["UNK", "UNK"]

    def test_a_character_that_is_not_a_residue_is_a_dodo_error(self) -> None:
        from dodo.exceptions import DodoError

        with pytest.raises(DodoError):
            build_from_sequence("GSGS1GSGS", seed=0)


class TestVeryShortRegionsBuild:
    """One to three residues: ALBATROSS's answer for them is not a distance they can have."""

    @pytest.mark.parametrize("sequence", ["M", "F", "N", "W", "MK", "MKA", "MKAG"])
    def test_a_short_sequence_builds(self, sequence: str) -> None:
        """``dodo sequence MK`` and ``MKA`` exited 1; a lone F, N or W raised ``ValueError``."""
        report = build_from_sequence(sequence, seed=0)
        assert report.ok and len(report.models) == 1
        model = report.models[0]
        assert model.n_residues == len(sequence)
        bonds = np.linalg.norm(np.diff(model.ca_xyz, axis=0), axis=1)
        assert np.allclose(bonds, 3.81, atol=0.01)

    @pytest.mark.parametrize("missing", [1, 2, 3])
    def test_missing_termini_of_one_to_three_residues_are_built(self, missing: int) -> None:
        """A 2-residue missing terminus was left out of the output, with ``ok=True``."""
        fragment, full = _dnmt3a_fragment(lambda n: 480 <= n <= 900)
        reference = full[479 - missing : 900 + missing]
        report = rebuild(fragment, sequences={"A": reference}, seed=0, progress=False)
        assert report.n_built == len(report.outcomes) == 2
        assert report.models[0].n_residues == len(reference)
        assert report.models[0].sequence == reference
        assert not [n for n in report.notes if "left out of the output" in n]

    def test_a_one_residue_region_is_not_scored_against_a_target(self) -> None:
        """It was reported as finishing "worst 100%" from its requested distance."""
        fragment, full = _dnmt3a_fragment(lambda n: 480 <= n <= 900)
        report = rebuild(fragment, sequences={"A": full[478:901]}, seed=0, progress=False)
        assert all(o.built and o.n_residues == 1 and not o.steered for o in report.outcomes)
        assert "finished more than" not in report.summary()

    def test_two_models_of_a_two_residue_tail(self) -> None:
        """``n_models=2, min_length=2`` raised ``EngineError: ... this is a DODO bug``."""
        from dodo.regions.identify import Strategy, assign_regions_from_spec

        source = read_structure(DNMT3A)
        assign_regions_from_spec(
            source,
            {
                "A": [
                    ("idr", 1, 282),
                    ("folded", 283, 432),
                    ("idr", 433, 473),
                    ("folded", 474, 910),
                    ("idr", 911, 912),
                ]
            },
        )
        report = rebuild(
            source,
            strategy=Strategy.PRESET,
            n_models=2,
            min_length=2,
            seed=0,
            backbone=False,
            progress=False,
        )
        tails = [o for o in report.outcomes if o.residues == (911, 912)]
        assert len(tails) == 2 and all(o.built for o in tails)
        assert all(o.requested_end_to_end == pytest.approx(3.81) for o in tails)


class TestSeedIsValidated:
    @pytest.mark.parametrize("seed", [-5, 1.5, "7", True])
    def test_a_bad_seed_is_a_dodo_error_from_both_entry_points(self, seed: object) -> None:
        from dodo.exceptions import InvalidParameterError

        with pytest.raises(InvalidParameterError, match="non-negative integer"):
            rebuild(DNMT3A, seed=seed, progress=False)  # type: ignore[arg-type]
        with pytest.raises(InvalidParameterError, match="non-negative integer"):
            build_from_sequence(IDR_SEQUENCE, seed=seed)  # type: ignore[arg-type]

    def test_numpy_integers_and_none_are_accepted(self) -> None:
        assert build_from_sequence(IDR_SEQUENCE, seed=np.int64(3), backbone=False).ok
        assert build_from_sequence(IDR_SEQUENCE, seed=None, backbone=False).ok


class TestInteriorRegionsReportTheirAnchors:
    """The "set by its anchors" figure was the prediction: 77.7 A for anchors 21.7 A apart."""

    @staticmethod
    def _dictated() -> tuple[object, object, float]:
        # Both folded domains named as one unit, so the linker between them keeps its input span.
        report = rebuild(
            DNMT3A, units=[[("A", 300), ("A", 500)]], seed=0, backbone=False, progress=False
        )
        outcome = next(o for o in report.outcomes if o.residues == (433, 473))
        return report, outcome, _ca_distance(report.models[0], 432, 474)

    def test_the_separation_reported_is_the_one_measured(self) -> None:
        _, outcome, measured = self._dictated()
        assert outcome.requested_end_to_end == pytest.approx(measured, abs=1e-6)  # type: ignore[attr-defined]
        assert not outcome.steered  # type: ignore[attr-defined]

    def test_the_prediction_is_kept_and_named_separately(self) -> None:
        _, outcome, measured = self._dictated()
        predicted = outcome.target.end_to_end  # type: ignore[attr-defined]
        assert abs(predicted - measured) > 5.0, "the two must differ for this to test anything"
        text = str(outcome)
        assert f"set by its anchors, {measured:.1f} A apart" in text
        assert f"predicted {predicted:.1f} A" in text

    def test_a_loop_reports_its_anchors_and_no_prediction(self) -> None:
        report = rebuild(DNMT3A, seed=0, backbone=False, progress=False)
        loop = next(o for o in report.outcomes if o.residues == (383, 393))
        assert loop.requested_end_to_end == pytest.approx(
            _ca_distance(report.models[0], 382, 394), abs=1e-6
        )
        assert "predicted" not in str(loop)


class TestSummaryLinesAreTrue:
    def test_regions_dodo_identified_are_not_called_caller_supplied(self) -> None:
        partial, reference = TestUnmodelledResidues._carved()
        report = rebuild(
            partial, sequences={"A": reference}, seed=0, backbone=False, progress=False
        )
        text = " ".join([*report.notes, *(n for a in report.assignments for n in a.notes)])
        assert "supplied by the caller" not in text
        assert "spliced into them" in text

    def test_regions_a_caller_did_supply_are_still_called_that(self) -> None:
        from dodo.regions.identify import Strategy, assign_regions

        source = read_structure(DNMT3A)
        assign_regions(source)
        report = rebuild(source, strategy=Strategy.PRESET, seed=0, backbone=False, progress=False)
        assert any("supplied by the caller" in n for n in report.notes)

    def test_an_untouched_contact_is_not_reported_as_possibly_broken(self) -> None:
        """6kn7 with a raised threshold: 47 contacts "may not have survived", 0.0 A moved."""
        report = rebuild(
            FIXTURES / "6kn7.pdb",
            interface_min_residue_pairs=40,
            seed=0,
            backbone=False,
            progress=False,
        )
        assert not [p for p in report.placements if p.moved]
        assert [i for i in report.broken_interfaces if i.inter_chain], (
            "fixture needs unlocked contacts"
        )
        assert report.broken_inter_chain_contacts == []
        assert "may not have survived" not in report.summary()
        assert report.ok

    def test_a_contact_whose_domain_moved_still_is(self) -> None:
        """Two chains in contact, nothing locked, and domains repositioned: that IS at risk."""
        report = rebuild(
            FIXTURES / "dnmt3a_dimer.pdb",
            interface_min_residue_pairs=100_000,
            seed=0,
            backbone=False,
            progress=False,
        )
        assert [p for p in report.placements if p.moved]
        assert report.broken_inter_chain_contacts
        assert "may not have survived" in report.summary()

    def test_notes_name_the_command_line_flag_as_well_as_the_keyword(self) -> None:
        predicted = rebuild(DNMT3A, seed=0, backbone=False, progress=False)
        assert any("--lock-intra-chain-interfaces" in n for n in predicted.notes)
        held = rebuild(FIXTURES / "6kn7.pdb", seed=0, backbone=False, progress=False)
        assert any("--units predicted" in n and "--fasta" in n for n in held.notes)


class TestSequenceEnsembleReportsEachDraw:
    def test_each_model_is_measured_against_its_own_target(self) -> None:
        """Every model was printed "against" the ensemble mean: 120.7 A against 61.0 A."""
        report = build_from_sequence(IDR_SEQUENCE, n_models=6, seed=0, backbone=False)
        built = [o for o in report.outcomes if o.built]
        assert len(built) == 6
        requested = [o.requested_end_to_end for o in built]
        assert len({round(r, 3) for r in requested}) > 1, "an ensemble has more than one target"  # type: ignore[arg-type]
        for outcome in built:
            # The engine accepts a conformer only within 10% of the target it was steered to.
            assert outcome.achieved_end_to_end == pytest.approx(
                outcome.requested_end_to_end, rel=0.10
            )
        mean = built[0].target.end_to_end  # type: ignore[union-attr]
        assert float(np.mean(requested)) == pytest.approx(mean, rel=0.02)  # type: ignore[arg-type]

    def test_a_single_model_is_steered_to_the_mean(self) -> None:
        report = build_from_sequence(IDR_SEQUENCE, seed=0, backbone=False)
        (outcome,) = report.outcomes
        assert outcome.requested_end_to_end == pytest.approx(outcome.target.end_to_end)  # type: ignore[union-attr]

    def test_reporting_the_draws_does_not_change_what_is_built(self) -> None:
        first = build_from_sequence(IDR_SEQUENCE, n_models=3, seed=5, backbone=False)
        again = build_from_sequence(IDR_SEQUENCE, n_models=3, seed=5, backbone=False)
        for a, b in zip(first.models, again.models, strict=True):
            np.testing.assert_array_equal(a.xyz, b.xyz)

    def test_the_targets_reported_are_the_ones_the_engine_says_it_held_to(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Read off the result, not reconstructed from the engine's internals.

        They used to be recovered by resolving the same request against a copy of the random
        generator through the walk's private plan, since the result did not carry them.
        """
        import dodo.construct.pipeline as pipeline
        from dodo.engines.walk import SelfAvoidingWalk

        real = SelfAvoidingWalk.generate
        held: list[np.ndarray] = []
        engine_calls = []

        def spy(
            self: object, request: object, obstacles: object = None, rng: object = None
        ) -> object:
            result = real(self, request, obstacles=obstacles, rng=rng)  # type: ignore[arg-type]
            engine_calls.append(request)
            held.append(result.held_to_end_to_end)
            return result

        monkeypatch.setattr(SelfAvoidingWalk, "generate", spy)
        report = build_from_sequence(IDR_SEQUENCE, n_models=5, seed=3, backbone=False)
        assert len(engine_calls) == 1, "the request was resolved more than once"
        (targets,) = held
        assert [o.requested_end_to_end for o in report.outcomes] == pytest.approx(targets.tolist())
        assert not hasattr(pipeline, "_per_conformer_targets")

    def test_a_one_residue_sequence_has_no_target_to_report(self) -> None:
        report = build_from_sequence("M", n_models=2, seed=0, backbone=False)
        assert [o.requested_end_to_end for o in report.outcomes] == [None, None]
        assert all(o.built for o in report.outcomes)


class TestKernelFallbackIsReported:
    @pytest.fixture
    def no_kernel(self, monkeypatch: pytest.MonkeyPatch) -> str:
        import dodo.construct.ca_trace as ca_trace

        reason = "ModuleNotFoundError: No module named 'numba'"
        monkeypatch.setattr(ca_trace, "_kernel_unavailable_reason", lambda: reason)
        return reason

    def test_rebuild_says_so(self, no_kernel: str) -> None:
        report = rebuild(DNMT3A, seed=0, progress=False)
        note = next(n for n in report.notes if "refinement kernel" in n)
        assert no_kernel in note and "pure-numpy fallback" in note
        assert no_kernel in report.summary()

    def test_a_sequence_build_says_so(self, no_kernel: str) -> None:
        report = build_from_sequence(IDR_SEQUENCE, seed=0)
        assert any(no_kernel in n for n in report.notes)

    def test_nothing_is_said_without_a_backbone(self, no_kernel: str) -> None:
        report = rebuild(DNMT3A, seed=0, backbone=False, progress=False)
        assert not any("refinement kernel" in n for n in report.notes)

    def test_nothing_is_said_when_the_kernel_loaded(self) -> None:
        from dodo.construct.backbone_refine import _load_kernel

        if _load_kernel() is None:
            pytest.skip("the compiled kernel is not available in this environment")
        report = rebuild(DNMT3A, seed=0, progress=False)
        assert not any("refinement kernel" in n for n in report.notes)


class TestBackboneShortfallsAreReported:
    """What the backbone pass says about a region reaches the report, not only its seams.

    ``add_backbone_to_rebuilt`` returns, per region, whether refinement fell back to numpy,
    whether it stopped at its sweep limit, and whether the region got a backbone at all. The
    pipeline kept the strained seams and dropped the rest.
    """

    @staticmethod
    def _doctored(monkeypatch: pytest.MonkeyPatch, **changes: object) -> None:
        """Make the backbone pass report something about the first region it refined."""
        from dataclasses import replace

        import dodo.construct.ca_backbone as ca_backbone

        real = ca_backbone.add_backbone_to_rebuilt

        def doctored(*args: object, **kwargs: object) -> object:
            result = real(*args, **kwargs)  # type: ignore[arg-type]
            first = result.refinements[0]
            if "unbuilt" in changes:
                return replace(
                    result,
                    unbuilt=(
                        ca_backbone.UnbuiltRegion(first.start, first.stop, changes["unbuilt"]),
                    ),  # type: ignore[arg-type]
                )
            return replace(result, refinements=(replace(first, **changes), *result.refinements[1:]))  # type: ignore[arg-type]

        monkeypatch.setattr(ca_backbone, "add_backbone_to_rebuilt", doctored)

    def test_a_clean_run_says_nothing(self) -> None:
        report = rebuild(DNMT3A, seed=0, progress=False)
        for wording in ("pure-numpy fallback", "sweep limit", "alpha carbons only"):
            assert not [n for n in report.notes if wording in n], wording

    def test_a_region_refined_on_the_slow_path_is_named(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        from dodo.construct.backbone_refine import _load_kernel

        if _load_kernel() is None:
            pytest.skip("with no kernel at all, the kernel note covers every region")
        self._doctored(monkeypatch, backend="numpy", fallback_reason="neighbour table overflow")
        report = rebuild(DNMT3A, seed=0, progress=False)
        (note,) = [n for n in report.notes if "pure-numpy fallback" in n]
        assert "1 region(s)" in note and "neighbour table overflow" in note
        assert "model 1 chain A residues 1-282" in note
        assert note in report.summary()

    def test_with_no_kernel_at_all_the_regions_are_not_listed_twice(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import dodo.construct.ca_trace as ca_trace

        reason = "ModuleNotFoundError: No module named 'numba'"
        monkeypatch.setattr(ca_trace, "_kernel_unavailable_reason", lambda: reason)
        self._doctored(monkeypatch, backend="numpy", fallback_reason=reason)
        report = rebuild(DNMT3A, seed=0, progress=False)
        (note,) = [n for n in report.notes if "pure-numpy fallback" in n]
        assert "refinement kernel could not be loaded" in note and "region(s)" not in note

    def test_a_refinement_that_ran_out_of_sweeps_is_named(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        self._doctored(monkeypatch, sweeps=40, converged=False)
        report = rebuild(DNMT3A, seed=0, progress=False)
        (note,) = [n for n in report.notes if "sweep limit" in n]
        assert "model 1 chain A residues 1-282 (40 sweeps)" in note

    def test_a_region_left_without_a_backbone_is_named(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        self._doctored(monkeypatch, unbuilt="no frame could be built along a straight trace")
        report = rebuild(DNMT3A, seed=0, progress=False)
        (note,) = [n for n in report.notes if "alpha carbons only" in n]
        assert "1 rebuilt region(s)" in note
        assert "residues 1-282 (no frame could be built along a straight trace)" in note

    def test_a_sequence_build_reports_them_too(self, monkeypatch: pytest.MonkeyPatch) -> None:
        self._doctored(monkeypatch, sweeps=40, converged=False)
        report = build_from_sequence(IDR_SEQUENCE, seed=0, n_models=2)
        (note,) = [n for n in report.notes if "sweep limit" in n]
        assert "2 region(s)" in note
        assert "model 1 chain A residues 1-54" in note and "model 2 chain A residues 1-54" in note

    def test_a_long_list_is_cut_short_and_says_how_much_is_left(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        self._doctored(monkeypatch, sweeps=40, converged=False)
        report = build_from_sequence(IDR_SEQUENCE, seed=0, n_models=8)
        (note,) = [n for n in report.notes if "sweep limit" in n]
        assert "8 region(s)" in note and "model 5 chain" in note
        assert "model 6 chain" not in note and note.endswith("and 3 more.")


class TestReferenceMappingEndToEnd:
    def test_a_point_mutation_does_not_derail_the_rebuild(self) -> None:
        """dnmt3a 300-399 + 411-620 against the wild-type sequence.

        Unmutated: ``built 3/3``. With L500A it was ``ok False``, ``built 2/15``, 13 "internal
        gaps" and residue 300 written as residue 87.
        """
        keep = lambda n: 300 <= n <= 399 or 411 <= n <= 620  # noqa: E731
        clean_input, full = _dnmt3a_fragment(keep)
        mutant_input, _ = _dnmt3a_fragment(keep, r500="ALA")
        clean = rebuild(clean_input, sequences={"A": full}, seed=0, backbone=False, progress=False)
        mutant = rebuild(
            mutant_input, sequences={"A": full}, seed=0, backbone=False, progress=False
        )

        assert clean.insertions is not None and mutant.insertions is not None
        (was,), (now,) = clean.insertions.chains, mutant.insertions.chains
        assert now.method == "alignment" and now.mismatches == 1
        assert (
            (now.inserted, now.leading, now.internal_gaps, now.trailing)
            == (
                was.inserted,
                was.leading,
                was.internal_gaps,
                was.trailing,
            )
            == (602, 299, 1, 292)
        )
        assert mutant.ok and mutant.n_built == len(mutant.outcomes) == 3
        np.testing.assert_array_equal(
            mutant.models[0].residue_number, clean.models[0].residue_number
        )


class TestPredictionCacheIsFlushed:
    def test_a_rebuild_writes_its_new_predictions_out_before_returning(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import dodo.construct.pipeline as pipeline

        calls: list[str] = []
        monkeypatch.setattr(pipeline, "flush_prediction_cache", lambda: calls.append("flushed"))
        rebuild(DNMT3A, seed=0, backbone=False, progress=False)
        build_from_sequence(IDR_SEQUENCE, seed=0, backbone=False)
        assert calls == ["flushed", "flushed"]


class TestChainsIsNotExperimental:
    """``chains`` and ``experimental`` hold the same rigid units and differ in what they rebuild.

    The comment beside the mode table called ``chains`` an alias. It stopped being one when
    ``experimental`` began holding every observed residue: on dnmt3a, which has nothing missing,
    ``experimental`` rebuilds 0 of 0 regions and ``chains`` rebuilds 3 of 3.
    """

    @staticmethod
    def _folded_atoms_moved(source: Structure, model: Structure) -> float:
        """Largest displacement of a folded-domain atom outside any rebuilt loop."""
        from dodo.regions import assign_regions

        reference = source.copy()
        assign_regions(reference)
        worst = 0.0
        for domain in reference.folded_domains():
            in_loop = np.zeros(reference.n_residues, dtype=bool)
            for loop in domain.loops:
                in_loop[loop.slice] = True
            for residue in range(domain.span.start, domain.span.stop):
                if in_loop[residue]:
                    continue
                was = reference.xyz[reference.atom_slice_for_residues(residue, residue + 1)]
                now = model.xyz[model.atom_slice_for_residues(residue, residue + 1)]
                assert was.shape == now.shape, "a folded residue lost or gained atoms"
                worst = max(worst, float(np.abs(was - now).max()))
        return worst

    def test_chains_holds_every_folded_domain_and_rebuilds_the_disordered_regions(self) -> None:
        source = read_structure(DNMT3A)
        report = rebuild(source, units="chains", seed=0, backbone=False, progress=False)
        assert report.n_built == len(report.outcomes) == 3
        assert not [p for p in report.placements if p.moved]
        assert [len(unit.domains) for unit in report.units] == [2], "one unit for the chain"
        assert self._folded_atoms_moved(source, report.models[0]) == 0.0
        # ...and the disordered regions really were regenerated, not merely reported so.
        tail = report.models[0].ca_xyz[:282]
        assert float(np.abs(tail - source.ca_xyz[:282]).max()) > 10.0

    def test_experimental_holds_every_observed_residue_and_rebuilds_nothing(self) -> None:
        source = read_structure(DNMT3A)
        report = rebuild(source, units="experimental", seed=0, backbone=False, progress=False)
        assert report.outcomes == []
        model = report.models[0]
        assert model.n_atoms == source.n_atoms
        assert float(np.abs(model.xyz - source.xyz).max()) == 0.0

    def test_with_residues_filled_in_only_chains_touches_the_observed_disorder(self) -> None:
        """Residues 150-199 are filled in beside the observed disordered stretch 200-282."""
        fragment, full = _dnmt3a_fragment(lambda n: 200 <= n <= 700)
        observed_tail = np.flatnonzero(
            (fragment.residue_number >= 200) & (fragment.residue_number <= 270)
        )
        before = fragment.ca_xyz[observed_tail]

        def run(units: str) -> tuple[object, np.ndarray]:
            report = rebuild(
                fragment,
                sequences={"A": full[149:700]},
                units=units,
                seed=0,
                backbone=False,
                progress=False,
            )
            model = report.models[0]
            kept = np.flatnonzero((model.residue_number >= 200) & (model.residue_number <= 270))
            return report, model.ca_xyz[kept]

        held, held_ca = run("experimental")
        assert [o.residues for o in held.outcomes] == [(150, 199)], "only the inserted residues"  # type: ignore[attr-defined]
        np.testing.assert_array_equal(held_ca, before)

        rebuilt, rebuilt_ca = run("chains")
        first = min(rebuilt.outcomes, key=lambda o: o.residues)  # type: ignore[attr-defined]
        assert first.residues[0] == 150 and first.residues[1] > 199, "inserted AND observed"
        assert first.built
        assert float(np.abs(rebuilt_ca - before).max()) > 1.0
        assert not [p for p in rebuilt.placements if p.moved]  # type: ignore[attr-defined]

    def test_the_mode_table_gives_them_the_same_units(self) -> None:
        from dodo.construct.pipeline import _UNIT_MODES

        assert _UNIT_MODES["chains"] == _UNIT_MODES["experimental"] == (True, True)

    @pytest.mark.parametrize("units", ["chains", "experimental"])
    def test_a_held_chain_is_not_described_as_unlocked(self, units: str) -> None:
        """Intra-chain contacts "were not locked", the notes said, of chains held whole."""
        report = rebuild(DNMT3A, units=units, seed=0, backbone=False, progress=False)
        assert not [n for n in report.notes if "were not locked" in n]


# ----------------------------------------------------------------------------------
# Seam pins
# ----------------------------------------------------------------------------------

_SEAM_FIXTURES = ("dnmt3a", "arf19", "p300")


def _region_ends(model: Structure, outcome: object) -> tuple[int, int]:
    """Residue indices of the first and last residue of a region."""
    first, last = outcome.residues  # type: ignore[attr-defined]
    chain = model.chain_index == [c.chain_id for c in model.chains].index(outcome.chain_id)  # type: ignore[attr-defined]
    return (
        int(np.flatnonzero(chain & (model.residue_number == first))[0]),
        int(np.flatnonzero(chain & (model.residue_number == last))[0]),
    )


def _folded_before(model: Structure, index: int) -> dict[str, np.ndarray] | None:
    """Atoms of the residue before ``index`` in its chain, if it has the ones a pin needs."""
    if index == 0 or model.chain_index[index - 1] != model.chain_index[index]:
        return None
    atoms = _atoms_by_name(model, index - 1)
    return atoms if {"CA", "C", "O"} <= atoms.keys() else None


def _folded_after(model: Structure, index: int) -> dict[str, np.ndarray] | None:
    """Atoms of the residue after ``index`` in its chain, if it has the ones a pin needs."""
    if index + 1 >= model.n_residues or model.chain_index[index + 1] != model.chain_index[index]:
        return None
    atoms = _atoms_by_name(model, index + 1)
    return atoms if {"N", "CA", "C"} <= atoms.keys() else None


class TestSeamPins:
    """A region's end residues are placed from the folded residues they are bonded to.

    Before pins the walk was asked to land its first and last residue within reach of the
    folded residues' atoms. Measured over the 84 seams of these three fixtures at seeds 1-4, the
    first rebuilt alpha carbon was a median 2.10 A (up to 3.35 A) from where the residue before
    it dictates, and every one of the 52 regions needed the relaxed clash pass to be built.
    """

    @pytest.mark.parametrize("name", _SEAM_FIXTURES)
    @pytest.mark.parametrize("backbone", [True, False])
    def test_the_first_residue_is_where_the_residue_before_it_puts_it(
        self, name: str, backbone: bool
    ) -> None:
        from dodo.construct import seams

        seen = 0
        for seed in (1, 2):
            report = rebuild(FIXTURES / f"{name}.pdb", seed=seed, backbone=backbone, progress=False)
            model = report.models[0]
            for outcome in report.outcomes:
                first, _ = _region_ends(model, outcome)
                before = _folded_before(model, first)
                if before is None:
                    continue
                dictated = seams.after_anchor(before["CA"], before["C"], before["O"]).ca
                assert np.linalg.norm(model.ca_xyz[first] - dictated) < 1e-9, outcome
                assert "n_anchor" in outcome.pinned
                seen += 1
        assert seen >= 4, "the fixture has no N-side seam, so this proved nothing"

    @pytest.mark.parametrize("name", _SEAM_FIXTURES)
    @pytest.mark.parametrize("backbone", [True, False])
    def test_the_last_residue_is_on_the_circle_the_residue_after_it_allows(
        self, name: str, backbone: bool
    ) -> None:
        from dodo.construct import seams

        seen = 0
        for seed in (1, 2):
            report = rebuild(FIXTURES / f"{name}.pdb", seed=seed, backbone=backbone, progress=False)
            model = report.models[0]
            for outcome in report.outcomes:
                _, last = _region_ends(model, outcome)
                after = _folded_after(model, last)
                if after is None:
                    continue
                pin = model.ca_xyz[last]
                assert np.linalg.norm(pin - after["N"]) == pytest.approx(
                    seams.CA_TO_NEXT_N, abs=1e-9
                ), outcome
                # ...at one of the points that were enumerated, and one that residue takes.
                phi = seams.dihedral(pin, after["N"], after["CA"], after["C"])
                assert abs(phi / 5.0 - round(phi / 5.0)) < 1e-6, phi
                key = seams.phi_class(str(model.residue_name[last + 1]))
                assert seams.phi_in(phi, seams.PHI_ALLOWED[key]), (outcome, phi)
                assert "c_anchor" in outcome.pinned
                seen += 1
        assert seen >= 4, "the fixture has no C-side seam, so this proved nothing"

    @pytest.mark.parametrize("name", _SEAM_FIXTURES)
    def test_the_chain_is_continuous_through_every_pin(self, name: str) -> None:
        """Pins are placed, not walked, so nothing but this checks the bonds they make."""
        report = rebuild(FIXTURES / f"{name}.pdb", seed=1, backbone=False, progress=False)
        model = report.models[0]
        for outcome in report.outcomes:
            first, last = _region_ends(model, outcome)
            low = first - 1 if _folded_before(model, first) is not None else first
            high = last + 1 if _folded_after(model, last) is not None else last
            bonds = np.linalg.norm(np.diff(model.ca_xyz[low : high + 1], axis=0), axis=1)
            assert np.all(np.abs(bonds - CA_CA_BOND_LENGTH) <= CA_CA_BOND_TOLERANCE), (
                outcome,
                bonds.min(),
                bonds.max(),
            )
            assert outcome.reason is None

    @pytest.mark.parametrize("name", _SEAM_FIXTURES)
    def test_backbone_on_and_off_agree_on_every_alpha_carbon(self, name: str) -> None:
        """Pins do not depend on whether N, C and O will be built afterwards."""
        source = FIXTURES / f"{name}.pdb"
        with_backbone = rebuild(source, seed=3, backbone=True, progress=False)
        without = rebuild(source, seed=3, backbone=False, progress=False)
        assert [o.pinned for o in with_backbone.outcomes] == [o.pinned for o in without.outcomes]
        assert np.array_equal(with_backbone.models[0].ca_xyz, without.models[0].ca_xyz)

    def test_an_outcome_says_which_ends_were_pinned(self) -> None:
        report = rebuild(FIXTURES / "arf19.pdb", seed=0, backbone=False, progress=False)
        pinned = {o.residues: o.pinned for o in report.outcomes}
        assert pinned == {
            (228, 238): ("n_anchor", "c_anchor"),  # a loop
            (356, 959): ("n_anchor", "c_anchor"),  # a linker between two folded domains
            (1, 20): ("c_anchor",),  # the N-terminal tail: only its last residue has a neighbour
            (1042, 1086): ("n_anchor",),  # the C-terminal tail
        }
        assert all(o.unpinned == () and not o.pin_contact for o in report.outcomes)

    def test_the_c_side_pin_is_drawn_with_the_seed(self) -> None:
        """The circle is a real degree of freedom: one seed, one pin; other seeds, other pins."""
        from dodo.construct import seams

        def phi(seed: int) -> float:
            report = rebuild(DNMT3A, seed=seed, backbone=False, progress=False)
            model = report.models[0]
            (linker,) = [o for o in report.outcomes if o.residues == (433, 473)]
            _, last = _region_ends(model, linker)
            after = _atoms_by_name(model, last + 1)
            return round(seams.dihedral(model.ca_xyz[last], after["N"], after["CA"], after["C"]), 6)

        assert phi(4) == phi(4)
        assert len({phi(seed) for seed in range(6)}) >= 4

    def test_a_ca_only_model_is_not_pinned_and_says_nothing_about_it(self) -> None:
        """An alpha carbon alone defines no peptide plane: there is no seam there to pin."""
        report = rebuild(_ca_only(read_structure(DNMT3A)), seed=0, backbone=False, progress=False)
        assert report.n_built == len(report.outcomes) >= 3
        for outcome in report.outcomes:
            assert outcome.pinned == () and outcome.unpinned == ()
            assert outcome.reason is None or "pinned" not in outcome.reason


class TestPinFallbacks:
    """What is given up, and in what order, when a region cannot be built as first asked.

    Driven by making the walk fail a set number of times for one region -- dnmt3a's 41-residue
    linker, which has a folded residue at both ends and nothing unusual about it.
    """

    _LINKER = (433, 473)

    @staticmethod
    def _run(monkeypatch: pytest.MonkeyPatch, fail_first: int) -> tuple[object, list[tuple]]:
        import dodo.construct.pipeline as pipeline

        real = pipeline._walk_to_target
        calls: list[tuple] = []

        def flaky(**kwargs: object) -> object:
            if len(kwargs["sequence"]) != 41:  # type: ignore[arg-type]
                return real(**kwargs)
            c_pin = kwargs["c_pin"]
            calls.append(
                (
                    kwargs["n_pin"] is not None,
                    None if c_pin is None else tuple(np.round(c_pin, 6)),  # type: ignore[call-overload]
                    len(kwargs["obstacles"]),  # type: ignore[arg-type]
                )
            )
            if len(calls) <= fail_first:
                return None, "forced: the walk was made to fail"
            return real(**kwargs)

        monkeypatch.setattr(pipeline, "_walk_to_target", flaky)
        report = rebuild(DNMT3A, seed=0, backbone=False, progress=False)
        (linker,) = [o for o in report.outcomes if o.residues == TestPinFallbacks._LINKER]
        return (report, linker), calls

    def test_nothing_is_given_up_when_the_first_try_works(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        (_, linker), calls = self._run(monkeypatch, fail_first=0)
        assert len(calls) == 1 and calls[0][0] and calls[0][1] is not None
        assert linker.built and linker.pinned == ("n_anchor", "c_anchor")
        assert not linker.relaxed_anchors and linker.reason is None

    def test_another_pin_is_drawn_before_the_clash_check_is_relaxed(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        (report, linker), calls = self._run(monkeypatch, fail_first=1)
        assert len(calls) == 2
        (_, first_pin, strict), (_, second_pin, also_strict) = calls
        assert first_pin != second_pin, "the retry reused the pin that had just failed"
        assert strict == also_strict, "the retry changed the obstacle set"
        assert linker.built and linker.pinned == ("n_anchor", "c_anchor")
        assert not linker.relaxed_anchors
        # ...and the region ends on the SECOND pin.
        model = report.models[0]
        _, last = _region_ends(model, linker)
        assert tuple(np.round(model.ca_xyz[last], 6)) == second_pin

    def test_the_whole_order(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """Three pins strict, the same three relaxed, the N pin alone, then no pins at all."""
        (_, linker), calls = self._run(monkeypatch, fail_first=10)
        assert not linker.built and "forced" in linker.reason
        assert len(calls) == 10
        pins = [pin for _, pin, _ in calls]
        strict, relaxed = calls[0][2], calls[3][2]
        assert relaxed < strict, "the relaxed pass must exempt atoms the strict one does not"
        assert len(set(pins[:3])) == 3 and None not in pins[:3]
        assert pins[3:6] == pins[:3]
        assert pins[6:] == [None] * 4
        assert [n_pinned for n_pinned, _, _ in calls] == [True] * 8 + [False] * 2
        assert [count for _, _, count in calls] == [strict] * 3 + [relaxed] * 3 + [
            strict,
            relaxed,
            strict,
            relaxed,
        ]

    def test_a_relaxed_build_keeps_its_pins_and_says_it_was_relaxed(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        (report, linker), calls = self._run(monkeypatch, fail_first=3)
        assert len(calls) == 4
        assert linker.built and linker.relaxed_anchors
        assert linker.pinned == ("n_anchor", "c_anchor") and linker.unpinned == ()
        assert "relaxed anchor exemption" in linker.reason
        assert "1 region(s) needed a relaxed anchor exemption" in report.summary()

    def test_the_drawn_pin_is_given_up_before_the_dictated_one(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        from dodo.construct import seams

        (report, linker), _ = self._run(monkeypatch, fail_first=6)
        assert linker.built and not linker.relaxed_anchors
        assert linker.pinned == ("n_anchor",) and linker.unpinned == ("c_anchor",)
        assert "its last residue was not pinned" in linker.reason
        model = report.models[0]
        first, _ = _region_ends(model, linker)
        before = _atoms_by_name(model, first - 1)
        dictated = seams.after_anchor(before["CA"], before["C"], before["O"]).ca
        assert np.linalg.norm(model.ca_xyz[first] - dictated) < 1e-9
        summary = report.summary()
        assert "1 region(s) could not be built with an end residue pinned" in summary
        assert "433-473" in summary.split("could not be built with an end residue pinned")[1]

    def test_a_region_built_with_no_pins_says_its_seams_are_not_guaranteed(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        (report, linker), _ = self._run(monkeypatch, fail_first=8)
        assert linker.built and not linker.relaxed_anchors
        assert linker.pinned == () and linker.unpinned == ("n_anchor", "c_anchor")
        assert "could not be built with its end residues pinned" in linker.reason
        assert "1 region(s) could not be built with an end residue pinned" in report.summary()


class TestPinCandidates:
    """How the points of the C-side circle are ordered: :func:`_rank_c_pins`."""

    @staticmethod
    def _circle() -> tuple[object, object]:
        """Return the circle dnmt3a's residue 474 allows residue 473, and that seam."""
        from dodo.construct import seams
        from dodo.construct.pipeline import _Seam

        model = read_structure(DNMT3A)
        index = int(np.flatnonzero(model.residue_number == 474)[0])
        atoms = _atoms_by_name(model, index)
        circle = seams.enumerate_circle(atoms["N"], atoms["CA"], atoms["C"], step=5.0)
        key = seams.phi_class(str(model.residue_name[index]))
        seam = _Seam(
            None, None, circle, circle, (seams.PHI_PREFERRED[key], seams.PHI_ALLOWED[key]), ()
        )
        return circle, seam

    @staticmethod
    def _crowd_at(points: np.ndarray, limit: float) -> object:
        from dodo.construct.pipeline import _Crowd

        limits = np.full(len(points), limit)
        return _Crowd(
            xyz=np.asarray(points, dtype=float), limits={"CA": limits, "C": limits, "O": limits}
        )

    def test_with_nothing_near_every_point_is_offered_preferred_phi_first(self) -> None:
        from dodo.construct import seams
        from dodo.construct.pipeline import _rank_c_pins

        circle, seam = self._circle()
        order, touching, _ = _rank_c_pins(
            circle,
            seam,
            crowd=self._crowd_at(np.zeros((0, 3)), 3.2),
            start=None,
            n_between=5,
            rng=np.random.default_rng(0),
        )
        assert sorted(order.tolist()) == list(range(72)) and not touching.any()
        preferred = seams.phi_in(circle.phi[order], seam.c_phi_tiers[0])
        allowed = seams.phi_in(circle.phi[order], seam.c_phi_tiers[1])
        tier = np.where(preferred, 0, np.where(allowed, 1, 2))
        assert np.all(np.diff(tier) >= 0), "a less favoured phi was offered before a better one"
        assert preferred.any() and not preferred.all()

    def test_the_order_within_a_grade_is_the_generators(self) -> None:
        from dodo.construct.pipeline import _rank_c_pins

        circle, seam = self._circle()

        def order(seed: int) -> list[int]:
            ranked, _, _ = _rank_c_pins(
                circle,
                seam,
                crowd=self._crowd_at(np.zeros((0, 3)), 3.2),
                start=None,
                n_between=5,
                rng=np.random.default_rng(seed),
            )
            return ranked.tolist()

        assert order(1) == order(1)
        assert order(1) != order(2)

    def test_a_point_whose_carbonyl_is_in_contact_is_not_a_clear_point(self) -> None:
        """The alpha carbon alone was checked at first, and an O ended 1.08 A from a ring atom."""
        from dodo.construct.pipeline import _rank_c_pins

        circle, seam = self._circle()
        victim = 10
        # One atom sitting exactly where candidate 10 puts its carbonyl oxygen.
        crowd = self._crowd_at(circle.o[victim : victim + 1], 2.0)
        order, touching, worst = _rank_c_pins(
            circle, seam, crowd=crowd, start=None, n_between=5, rng=np.random.default_rng(0)
        )
        assert touching[victim]
        assert worst[victim][0] == "O" and worst[victim][1] == pytest.approx(0.0, abs=1e-9)
        assert np.linalg.norm(circle.ca[victim] - circle.o[victim]) > 2.0, "its CA is clear"
        clear = int((~touching).sum())
        assert clear > 0
        assert not touching[order[:clear]].any() and touching[order[clear:]].all()

    def test_points_in_contact_come_last_and_the_least_bad_of_them_first(self) -> None:
        from dodo.construct.pipeline import _rank_c_pins

        circle, seam = self._circle()
        # An atom at the centre of the circle, with a limit larger than the circle: every point
        # is in contact, by the same amount for its CA and by different amounts for its C and O.
        centre = circle.ca.mean(axis=0, keepdims=True)
        crowd = self._crowd_at(centre, 6.0)
        order, touching, _ = _rank_c_pins(
            circle, seam, crowd=crowd, start=None, n_between=5, rng=np.random.default_rng(0)
        )
        assert touching.all() and len(order) == 72
        margin, _ = crowd.margin({"CA": circle.ca, "C": circle.c, "O": circle.o})  # type: ignore[attr-defined]
        assert np.all(np.diff(margin[order]) <= 1e-12), "a worse contact was offered first"

    def test_a_pin_the_region_could_not_reach_is_never_offered(self) -> None:
        from dodo.construct.pipeline import _rank_c_pins
        from dodo.engines.walk import max_reach, min_reach

        circle, seam = self._circle()
        nothing = self._crowd_at(np.zeros((0, 3)), 3.2)
        centre = circle.ca.mean(axis=0)

        def offered(start: np.ndarray, n_between: int) -> np.ndarray:
            ranked, _, _ = _rank_c_pins(
                circle,
                seam,
                crowd=nothing,
                start=start,
                n_between=n_between,
                rng=np.random.default_rng(0),
            )
            return ranked

        # Four bonds cannot span 100 A, whichever point of the circle is taken.
        assert offered(centre + np.array([100.0, 0.0, 0.0]), 3).size == 0
        # From a start at the edge of what two bonds reach, only part of the circle is in range.
        start = centre + np.array([max_reach(2), 0.0, 0.0])
        some = offered(start, 1)
        assert 0 < some.size < 72
        separation = np.linalg.norm(circle.ca[some] - start, axis=1)
        assert np.all((separation >= min_reach(2)) & (separation <= max_reach(2)))

    def test_with_nothing_to_walk_the_pin_is_one_bond_from_the_residue_before_it(self) -> None:
        from dodo.construct import seams
        from dodo.construct.pipeline import _rank_c_pins

        model = read_structure(DNMT3A)
        index = int(np.flatnonzero(model.residue_number == 474)[0])
        atoms = _atoms_by_name(model, index)
        fine = seams.enumerate_circle(atoms["N"], atoms["CA"], atoms["C"], step=0.5)
        _, seam = self._circle()
        # Where the input's own residue 472 is: residue 473 has to be one virtual bond from it.
        start = model.ca_xyz[index - 2]
        order, _, _ = _rank_c_pins(
            fine,
            seam,
            crowd=self._crowd_at(np.zeros((0, 3)), 3.2),
            start=start,
            n_between=0,
            rng=np.random.default_rng(0),
        )
        assert 0 < order.size < 720
        bonds = np.linalg.norm(fine.ca[order] - start, axis=1)
        assert np.all(np.abs(bonds - CA_CA_BOND_LENGTH) <= CA_CA_BOND_TOLERANCE)


class TestSeamCrowd:
    """What a pinned residue's atoms are checked against, and at what distance: :func:`_crowd`."""

    @staticmethod
    def _seam_at(number: int) -> tuple[Structure, int, np.ndarray]:
        """Return dnmt3a, the index of ``number``, and the strict mask with ``number - 1`` cut."""
        from dodo.construct.pipeline import _obstacle_mask
        from dodo.regions import assign_regions

        model = read_structure(DNMT3A)
        assign_regions(model)
        for domain in model.domains:
            domain.placed = True
        index = int(np.flatnonzero(model.residue_number == number)[0])
        span = Span(index - 1, index, n_anchor=index - 2, c_anchor=index)
        return model, index, _obstacle_mask(model, span, exempt_anchor_backbone=False)

    def test_the_inputs_own_residue_is_clear_of_its_neighbours(self) -> None:
        """The residue the input has before 703 is not in contact with anything, 703 included."""
        from dodo.construct.pipeline import _crowd

        model, index, strict = self._seam_at(703)
        own = _atoms_by_name(model, index - 1)
        crowd = _crowd(
            model, strict, {index: "c_anchor", index - 2: "n_anchor"}, ("N", "CA", "C", "O")
        )
        margin, _ = crowd.margin({name: own[name][None, :] for name in ("N", "CA", "C", "O")})
        assert margin[0] >= 0.0
        # Not for want of anything to check against: the residues either side are in the crowd.
        assert crowd.xyz.shape[0] > 50

    def test_without_the_bonded_exemption_the_same_residue_would_be_in_contact(self) -> None:
        """Its C is 1.33 A from the next residue's N: bonded, and only the exemption knows it."""
        from dodo.construct.pipeline import _crowd

        model, index, strict = self._seam_at(703)
        own = _atoms_by_name(model, index - 1)
        after = _atoms_by_name(model, index)
        assert np.linalg.norm(own["C"] - after["N"]) < 1.4
        # Told the residue is bonded to 701 only, 703's atoms are ordinary obstacles.
        crowd = _crowd(model, strict, {index - 2: "n_anchor"}, ("CA", "C", "O"))
        margin, worst = crowd.margin({name: own[name][None, :] for name in ("CA", "C", "O")})
        assert margin[0] < 0.0
        assert worst[0][0] in ("CA", "C", "O") and worst[0][1] < 3.2

    def test_a_hydrogen_counts_against_the_alpha_carbon_only(self) -> None:
        """The walk's rule does not ask what element an obstacle is; the validator's skips H."""
        from dodo.construct.pipeline import _crowd

        model, index, strict = self._seam_at(703)
        # Turn one atom two residues on into a hydrogen: an obstacle that is not bonded to 702.
        target = model.atom_slice_for_residues(index + 2, index + 3).start
        model.element[target] = "H"
        crowd = _crowd(model, strict, {index: "c_anchor"}, ("CA", "C", "O"))
        row = int(np.flatnonzero(np.all(crowd.xyz == model.xyz[target], axis=1))[0])
        assert crowd.limits["CA"][row] == CA_CLASH_DISTANCE
        assert crowd.limits["C"][row] == 0.0 and crowd.limits["O"][row] == 0.0

    def test_atoms_are_held_to_the_limits_the_rest_of_dodo_uses(self) -> None:
        from dodo.construct.pipeline import _crowd
        from dodo.validate.clashes import contact_limit

        model, index, strict = self._seam_at(703)
        assert str(model.residue_name[index]) == "LEU"
        crowd = _crowd(model, strict, {index: "c_anchor"}, ("CA", "C", "O"))
        own = model.atom_slice_for_residues(index, index + 1)
        atom_of = {tuple(xyz): k for k, xyz in enumerate(model.xyz)}
        seen_inside = 0
        for row, xyz in enumerate(crowd.xyz):
            atom = atom_of[tuple(xyz)]
            name, element = str(model.atom_name[atom]), str(model.element[atom])
            inside = own.start <= atom < own.stop
            bonded_ca = inside and name in ("N", "CA")
            bonded_c = inside and name in ("N", "CA", "C", "CB")
            assert crowd.limits["CA"][row] == (
                0.0 if bonded_ca else contact_limit("C", element) if inside else CA_CLASH_DISTANCE
            )
            assert crowd.limits["C"][row] == (0.0 if bonded_c else contact_limit("C", element))
            assert crowd.limits["O"][row] == (0.0 if bonded_ca else contact_limit("O", element))
            seen_inside += inside
        # 703's own atoms are in the crowd, bar its alpha carbon, which is never an obstacle.
        assert seen_inside == own.stop - own.start - 1

    def test_a_prolines_ring_is_bonded_to_the_residue_before_it_too(self) -> None:
        """CD is one bond from proline's N: two from the C before it, three from that CA and O."""
        from dodo.construct.pipeline import _crowd

        model, index, strict = self._seam_at(700)
        assert str(model.residue_name[index]) == "PRO"
        crowd = _crowd(model, strict, {index: "c_anchor"}, ("CA", "C", "O"))
        own = _atoms_by_name(model, index)

        def limit(pinned_atom: str, ring_atom: str) -> float:
            row = int(np.flatnonzero(np.all(crowd.xyz == own[ring_atom], axis=1))[0])
            return float(crowd.limits[pinned_atom][row])

        assert limit("CA", "CD") == limit("C", "CD") == limit("O", "CD") == 0.0
        assert limit("C", "CG") == 0.0
        assert limit("CA", "CG") > 0.0 and limit("O", "CG") > 0.0
        # ...and the input's own residue 699 passes, which it would not with CD held to 2.8 A.
        # (699 is one residue between 698 and 700 here, so it is bonded to both.)
        before = _atoms_by_name(model, index - 1)
        assert np.linalg.norm(before["C"] - own["CD"]) < 2.8
        both = _crowd(model, strict, {index: "c_anchor", index - 2: "n_anchor"}, ("CA", "C", "O"))
        margin, _ = both.margin({name: before[name][None, :] for name in ("CA", "C", "O")})
        assert margin[0] >= 0.0


def _gap_rebuilt(
    first: int, last: int, *, seed: int = 0, strip: dict[int, tuple[str, ...]] | None = None
) -> tuple[Structure, object, object]:
    """Cut residues ``first``-``last`` out of dnmt3a (from 480 on) and rebuild them.

    ``strip`` removes named atoms from residues that are kept, as ``{649: ("O",)}``. Returns
    ``(fragment, report, outcome)``: what went in, the report, and the gap's own outcome.
    """
    fragment, full = _dnmt3a_fragment(lambda n: n >= 480 and not first <= n <= last)
    for number, names in (strip or {}).items():
        index = int(np.flatnonzero(fragment.residue_number == number)[0])
        atoms = fragment.atom_slice_for_residues(index, index + 1)
        keep = np.ones(fragment.n_atoms, dtype=bool)
        keep[atoms] = ~np.isin(fragment.atom_name[atoms], names)
        fragment = fragment.select_atoms(keep)
    report = rebuild(fragment, sequences={"A": full[479:]}, seed=seed, progress=False)
    (outcome,) = [o for o in report.outcomes if o.residues == (first, last)]
    return fragment, report, outcome


def _largest_move_of_an_observed_atom(fragment: Structure, model: Structure) -> float:
    """How far the rebuild moved any atom that arrived with coordinates. 0.0 means none."""
    index = {int(n): i for i, n in enumerate(model.residue_number)}
    worst = 0.0
    for i, number in enumerate(fragment.residue_number):
        before = _atoms_by_name(fragment, i)
        after = _atoms_by_name(model, index[int(number)])
        assert before.keys() == after.keys(), number
        worst = max(worst, max(float(np.abs(after[k] - before[k]).max()) for k in before))
    return worst


def _real_ca(number: int) -> np.ndarray:
    full = read_structure(DNMT3A)
    return full.ca_xyz[int(np.flatnonzero(full.residue_number == number)[0])]


def _trace(model: Structure, first: int, last: int) -> np.ndarray:
    """Alpha carbons from residue ``first`` to ``last``, by residue number, inclusive."""
    index = {int(n): i for i, n in enumerate(model.residue_number)}
    return model.ca_xyz[index[first] : index[last] + 1]


def _bonds(model: Structure, first: int, last: int) -> np.ndarray:
    return np.linalg.norm(np.diff(_trace(model, first, last), axis=0), axis=1)


class TestShortRegionsArePlacedFromTheirNeighbours:
    """Regions of one, two and three residues, between folded residues and at a chain's ends.

    Each is a gap cut out of dnmt3a's folded domain and rebuilt from the sequence, so the
    residue that was really there is known. Before pins these were closures the walk made with
    nothing but distances to go on: over every third position from 640 to 897, a rebuilt alpha
    carbon was a median 0.62, 1.07 and 1.53 A from the real one for gaps of one, two and three
    residues, and 15, 17 and 16 of 87 gaps were not built at all (16 more of the one-residue
    gaps never reached the builder). Now 0.09, 0.20 and 0.28 A, and 0, 0 and 3 unbuilt.
    """

    @pytest.mark.parametrize("number", [640, 647])
    def test_one_residue_goes_on_the_circle_nearest_where_it_is_dictated(self, number: int) -> None:
        from dodo.construct import seams

        fragment, report, outcome = _gap_rebuilt(number, number)
        model = report.models[0]
        index = {int(n): i for i, n in enumerate(model.residue_number)}
        placed = model.ca_xyz[index[number]]
        before = _atoms_by_name(model, index[number - 1])
        after = _atoms_by_name(model, index[number + 1])
        circle = seams.enumerate_circle(after["N"], after["CA"], after["C"], step=0.5).ca
        dictated = seams.after_anchor(before["CA"], before["C"], before["O"]).ca
        nearest = circle[np.linalg.norm(circle - dictated, axis=1).argmin()]
        assert np.allclose(placed, nearest, atol=1e-9)
        assert np.linalg.norm(placed - after["N"]) == pytest.approx(seams.CA_TO_NEXT_N, abs=1e-9)
        # Measured 0.13 and 0.08 A from the residue the input really has there.
        assert np.linalg.norm(placed - _real_ca(number)) < 0.2
        assert np.all(np.abs(_bonds(model, number - 1, number + 1) - CA_CA_BOND_LENGTH) <= 0.1)
        assert outcome.built and outcome.pinned == ("c_anchor",) and outcome.unpinned == ()
        assert not outcome.relaxed_anchors and not outcome.pin_contact
        assert outcome.reason is None
        assert _largest_move_of_an_observed_atom(fragment, model) == 0.0

    def test_a_single_residue_its_neighbours_disagree_about_says_so(self) -> None:
        """At 703 the two neighbours' ideal geometry differs by more than the tolerance."""
        from dodo.construct import seams

        _, report, outcome = _gap_rebuilt(703, 703)
        model = report.models[0]
        index = {int(n): i for i, n in enumerate(model.residue_number)}
        carbonyl = _atoms_by_name(model, index[702])["C"]
        reach = float(np.linalg.norm(model.ca_xyz[index[703]] - carbonyl))
        assert abs(reach - seams.C_TO_NEXT_CA) > CA_CA_BOND_TOLERANCE
        assert outcome.built and outcome.pinned == ("c_anchor",)
        assert "do not agree on where it goes" in outcome.reason
        assert f"{reach:.2f} A from the carbonyl carbon" in outcome.reason
        assert not outcome.pin_contact, "a strained seam is not a contact"

    def test_two_residues_are_both_placed_and_bonded_to_each_other(self) -> None:
        from dodo.construct import seams

        fragment, report, outcome = _gap_rebuilt(640, 641)
        model = report.models[0]
        index = {int(n): i for i, n in enumerate(model.residue_number)}
        before = _atoms_by_name(model, index[639])
        after = _atoms_by_name(model, index[642])
        dictated = seams.after_anchor(before["CA"], before["C"], before["O"]).ca
        assert np.allclose(model.ca_xyz[index[640]], dictated, atol=1e-9)
        assert np.linalg.norm(model.ca_xyz[index[641]] - after["N"]) == pytest.approx(
            seams.CA_TO_NEXT_N, abs=1e-9
        )
        assert np.all(np.abs(_bonds(model, 639, 642) - CA_CA_BOND_LENGTH) <= CA_CA_BOND_TOLERANCE)
        assert outcome.pinned == ("n_anchor", "c_anchor") and outcome.reason is None
        # Measured 0.23 and 0.40 A from the two residues the input really has there.
        assert np.linalg.norm(model.ca_xyz[index[640]] - _real_ca(640)) < 0.5
        assert np.linalg.norm(model.ca_xyz[index[641]] - _real_ca(641)) < 0.5
        assert _largest_move_of_an_observed_atom(fragment, model) == 0.0

    def test_three_residues_walk_one_between_two_pins(self) -> None:
        from dodo.construct import seams

        fragment, report, outcome = _gap_rebuilt(640, 642)
        model = report.models[0]
        index = {int(n): i for i, n in enumerate(model.residue_number)}
        before = _atoms_by_name(model, index[639])
        after = _atoms_by_name(model, index[643])
        dictated = seams.after_anchor(before["CA"], before["C"], before["O"]).ca
        assert np.allclose(model.ca_xyz[index[640]], dictated, atol=1e-9)
        assert np.linalg.norm(model.ca_xyz[index[642]] - after["N"]) == pytest.approx(
            seams.CA_TO_NEXT_N, abs=1e-9
        )
        assert np.all(np.abs(_bonds(model, 639, 643) - CA_CA_BOND_LENGTH) <= CA_CA_BOND_TOLERANCE)
        assert outcome.pinned == ("n_anchor", "c_anchor")
        assert not outcome.relaxed_anchors and outcome.reason is None
        assert _largest_move_of_an_observed_atom(fragment, model) == 0.0

    @pytest.mark.parametrize("length", [1, 2, 3])
    def test_a_short_tail_at_the_start_of_a_chain(self, length: int) -> None:
        """Its last residue is pinned to the first observed one; the rest are free."""
        from dodo.construct import seams

        fragment, report, outcome = _gap_rebuilt(480, 479 + length)
        model = report.models[0]
        assert int(model.residue_number[0]) == 480 and model.n_residues == 433
        after = _atoms_by_name(model, length)
        assert np.linalg.norm(model.ca_xyz[length - 1] - after["N"]) == pytest.approx(
            seams.CA_TO_NEXT_N, abs=1e-9
        )
        bonds = np.linalg.norm(np.diff(model.ca_xyz[: length + 1], axis=0), axis=1)
        assert np.all(np.abs(bonds - CA_CA_BOND_LENGTH) <= CA_CA_BOND_TOLERANCE)
        assert outcome.built and outcome.pinned == ("c_anchor",)
        assert outcome.unconstrained_junctions == () and not outcome.relaxed_anchors
        assert outcome.steered == (length > 1)
        if length > 1:
            miss = abs(outcome.achieved_end_to_end - outcome.requested_end_to_end)
            assert miss <= 0.10 * outcome.requested_end_to_end
        assert _largest_move_of_an_observed_atom(fragment, model) == 0.0

    @pytest.mark.parametrize("length", [1, 2, 3])
    def test_a_short_tail_at_the_end_of_a_chain(self, length: int) -> None:
        """Its first residue goes where the last observed one dictates; the rest are free."""
        from dodo.construct import seams

        fragment, report, outcome = _gap_rebuilt(913 - length, 912)
        model = report.models[0]
        assert int(model.residue_number[-1]) == 912 and model.n_residues == 433
        first = model.n_residues - length
        before = _atoms_by_name(model, first - 1)
        dictated = seams.after_anchor(before["CA"], before["C"], before["O"]).ca
        assert np.allclose(model.ca_xyz[first], dictated, atol=1e-9)
        bonds = np.linalg.norm(np.diff(model.ca_xyz[first - 1 :], axis=0), axis=1)
        assert np.all(np.abs(bonds - CA_CA_BOND_LENGTH) <= CA_CA_BOND_TOLERANCE)
        assert outcome.built and outcome.pinned == ("n_anchor",)
        assert outcome.unconstrained_junctions == () and not outcome.relaxed_anchors
        assert outcome.steered == (length > 1)
        if length > 1:
            miss = abs(outcome.achieved_end_to_end - outcome.requested_end_to_end)
            assert miss <= 0.10 * outcome.requested_end_to_end
        assert _largest_move_of_an_observed_atom(fragment, model) == 0.0


class TestAnchorsThatCannotBePinnedAgainst:
    """A folded residue missing the atoms a pin needs: that side is built as it used to be."""

    @pytest.mark.parametrize(
        "strip, pinned, wording",
        [
            ({649: ("O",)}, ("c_anchor",), "the residue before this region has no backbone O"),
            ({649: ("C",)}, ("c_anchor",), "the residue before this region has no backbone C"),
            ({656: ("N",)}, ("n_anchor",), "the residue after this region has no backbone N"),
        ],
    )
    def test_the_side_that_cannot_be_pinned_is_named(
        self, strip: dict[int, tuple[str, ...]], pinned: tuple[str, ...], wording: str
    ) -> None:
        from dodo.construct import seams

        fragment, report, outcome = _gap_rebuilt(650, 655, strip=strip)
        model = report.models[0]
        index = {int(n): i for i, n in enumerate(model.residue_number)}
        assert outcome.built and outcome.pinned == pinned
        assert wording in outcome.reason and "not pinned" in outcome.reason
        # Not offered is not given up: nothing was tried and abandoned.
        assert outcome.unpinned == () and not outcome.relaxed_anchors
        # The residue beyond the anchor is still there, so its junction is still constrained.
        assert outcome.unconstrained_junctions == ()
        # The side that CAN be pinned still is, exactly.
        if "n_anchor" in pinned:
            before = _atoms_by_name(model, index[649])
            dictated = seams.after_anchor(before["CA"], before["C"], before["O"]).ca
            assert np.allclose(model.ca_xyz[index[650]], dictated, atol=1e-9)
        else:
            after = _atoms_by_name(model, index[656])
            assert np.linalg.norm(model.ca_xyz[index[655]] - after["N"]) == pytest.approx(
                seams.CA_TO_NEXT_N, abs=1e-9
            )
        assert np.all(np.abs(_bonds(model, 649, 656) - CA_CA_BOND_LENGTH) <= CA_CA_BOND_TOLERANCE)
        assert _largest_move_of_an_observed_atom(fragment, model) == 0.0

    def test_n_and_ca_are_enough_for_the_circle(self) -> None:
        """Without its C the residue after still fixes the circle, only not which phi is which."""
        from dodo.construct import seams

        _, report, outcome = _gap_rebuilt(650, 655, strip={656: ("C",)})
        model = report.models[0]
        index = {int(n): i for i, n in enumerate(model.residue_number)}
        after = _atoms_by_name(model, index[656])
        assert "C" not in after
        assert outcome.pinned == ("n_anchor", "c_anchor") and outcome.reason is None
        assert np.linalg.norm(model.ca_xyz[index[655]] - after["N"]) == pytest.approx(
            seams.CA_TO_NEXT_N, abs=1e-9
        )

    def test_a_neighbour_that_is_only_an_alpha_carbon_is_passed_over_in_silence(self) -> None:
        """Nothing is missing from a CA-only residue that a note could usefully name."""
        fragment, _ = _dnmt3a_fragment(lambda n: n >= 480 and not 650 <= n <= 655)
        index = int(np.flatnonzero(fragment.residue_number == 649)[0])
        atoms = fragment.atom_slice_for_residues(index, index + 1)
        keep = np.ones(fragment.n_atoms, dtype=bool)
        keep[atoms] = fragment.atom_name[atoms] == "CA"
        full = read_structure(DNMT3A).sequence
        report = rebuild(
            fragment.select_atoms(keep), sequences={"A": full[479:]}, seed=0, progress=False
        )
        (outcome,) = report.outcomes
        assert outcome.built and outcome.pinned == ("c_anchor",) and outcome.reason is None

    def test_a_ca_only_model_is_built_by_the_walk_alone(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Every request is anchored on the folded residues themselves, whole region included.

        (Measured against the tree before pins: dnmt3a, arf19, p300, test.pdb and synuclein
        reduced to alpha carbons, three seeds, backbone on and off -- 60 of 60 identical.)
        """
        import dodo.construct.pipeline as pipeline
        from dodo.construct import seams

        def unreachable(*_a: object, **_k: object) -> object:
            raise AssertionError("seam geometry was asked for on a CA-only model")

        monkeypatch.setattr(seams, "after_anchor", unreachable)
        monkeypatch.setattr(seams, "enumerate_circle", unreachable)
        real = pipeline._walk
        requests: list[dict[str, object]] = []

        def spy(**kwargs: object) -> object:
            requests.append(kwargs)
            return real(**kwargs)

        monkeypatch.setattr(pipeline, "_walk", spy)
        source = _ca_only(read_structure(DNMT3A))
        report = rebuild(source, seed=0, backbone=False, progress=False)
        assert report.n_built == len(report.outcomes) == len(requests) >= 3
        # Where the folded residues ended up: they are repositioned before anything is built.
        ca = report.models[0].ca_xyz
        lengths = sorted(len(r["sequence"]) for r in requests)  # type: ignore[arg-type]
        assert lengths == sorted(o.n_residues for o in report.outcomes)
        for request in requests:
            for key in ("n_anchor", "c_anchor"):
                anchor = request[key]
                if anchor is not None:
                    assert np.any(np.all(np.isclose(ca, anchor, atol=1e-9), axis=1)), key


class TestPinContactsAreKeptAndReported:
    """A pin inside the contact distance of something already in place is kept, and says so."""

    def test_the_pin_is_kept_and_the_outcome_and_summary_name_it(self) -> None:
        """Residues 668-669: every point of the circle that reaches 668 has its O in contact."""
        from dodo.construct import seams
        from dodo.validate.clashes import contact_limit

        _, report, outcome = _gap_rebuilt(668, 669)
        model = report.models[0]
        index = {int(n): i for i, n in enumerate(model.residue_number)}
        after = _atoms_by_name(model, index[670])
        pin = model.ca_xyz[index[669]]
        assert outcome.built and outcome.pin_contact
        assert outcome.pinned == ("n_anchor", "c_anchor"), "the pin is kept"
        assert np.linalg.norm(pin - after["N"]) == pytest.approx(seams.CA_TO_NEXT_N, abs=1e-9)
        # The distance in the note is the real one: rebuild the oxygen that point of the circle
        # dictates and measure it against everything but its own neighbours.
        phi = seams.dihedral(pin, after["N"], after["CA"], after["C"])
        oxygen = seams.before_anchor(after["N"], after["CA"], after["C"], phi).o
        # Everything but the two rebuilt residues, and but the two atoms of residue 670 that
        # are within three bonds of that oxygen (its N and CA), which are never a contact.
        own = model.atom_slice_for_residues(index[670], index[670] + 1)
        assert str(model.residue_name[index[670]]) != "PRO"
        elsewhere = np.array(
            [
                atom
                for i in range(model.n_residues)
                if i not in (index[668], index[669])
                for atom in range(*model.atom_slice_for_residues(i, i + 1).indices(model.n_atoms))
                if not (own.start <= atom < own.stop and str(model.atom_name[atom]) in ("N", "CA"))
            ]
        )
        gaps = np.linalg.norm(model.xyz[elsewhere] - oxygen, axis=1)
        limits = np.array([contact_limit("O", str(e)) for e in model.element[elsewhere]])
        worst = int((gaps - limits).argmin())
        assert gaps[worst] < limits[worst], "the oxygen is in contact, by the validator's rule"
        assert f"its O is {gaps[worst]:.2f} A from an atom already in place" in outcome.reason
        summary = report.summary()
        assert "1 region(s) have an end residue pinned to the folded residue beside it" in summary
        assert "668-669" in summary.split("have an end residue pinned")[1]

    def test_the_fixtures_have_none(self) -> None:
        """Counted at seeds 0-11: 0 of 156 region builds on these three (252 pins)."""
        for name in _SEAM_FIXTURES:
            report = rebuild(FIXTURES / f"{name}.pdb", seed=0, backbone=False, progress=False)
            assert not [o for o in report.outcomes if o.pin_contact], name
            assert "have an end residue pinned" not in report.summary()


class TestTargetsCountThePinnedResidue:
    """A region with a free end is steered, and reported, from its first residue to its last.

    The engine used to steer only the residues it placed, and with an end pinned that is one
    short of the region. Measured on 108 tails (nine lengths, six seeds, both ends) before the
    pinned residue was counted at all: a median 1.95% and up to 9.85% from the target. With the
    walk redrawn until the whole region came within 2%: 0.93% and at most 4.77%, at up to
    twelve walks a tail. Now the engine measures from its anchor, which is the pin: 0.76% and
    at most 1.96%, in one walk.
    """

    @pytest.mark.parametrize("end", ["N", "C"])
    @pytest.mark.parametrize("length", [2, 3, 4, 5, 12, 30])
    def test_tails_of_several_lengths_meet_their_target(self, end: str, length: int) -> None:
        from dodo.engines.walk import END_TO_END_TOLERANCE_FRACTION

        misses = []
        for seed in (0, 1, 2):
            first, last = (480, 479 + length) if end == "N" else (913 - length, 912)
            _, report, outcome = _gap_rebuilt(first, last, seed=seed)
            trace = _trace(report.models[0], first, last)
            whole = float(np.linalg.norm(trace[-1] - trace[0]))
            # What is reported is the whole region, pinned residue included...
            assert outcome.built and outcome.steered
            assert outcome.pinned == (("c_anchor",) if end == "N" else ("n_anchor",))
            assert outcome.achieved_end_to_end == pytest.approx(whole, abs=1e-9)
            # ...and that is what meets the target, within what the engine itself accepts.
            miss = abs(whole - outcome.requested_end_to_end) / outcome.requested_end_to_end
            assert miss <= END_TO_END_TOLERANCE_FRACTION, (
                seed,
                whole,
                outcome.requested_end_to_end,
            )
            assert "pinned residue included" not in (outcome.reason or "")
            misses.append(miss)
        # The worst of all 108 measured was 1.96%, so nothing here should trouble the summary.
        assert max(misses) < 0.05

    @staticmethod
    def _engine_calls(
        monkeypatch: pytest.MonkeyPatch,
    ) -> list[tuple[object, float, bool]]:
        """Record every request the walk engine is given: ``(request, tolerance, built)``."""
        from dodo.engines.walk import SelfAvoidingWalk

        real = SelfAvoidingWalk.generate
        seen: list[tuple[object, float, bool]] = []

        def spy(
            self: object, request: object, obstacles: object = None, rng: object = None
        ) -> object:
            try:
                result = real(self, request, obstacles=obstacles, rng=rng)  # type: ignore[arg-type]
            except Exception:
                seen.append((request, self.tolerance_fraction, False))  # type: ignore[attr-defined]
                raise
            seen.append((request, self.tolerance_fraction, bool(result.success[0])))  # type: ignore[attr-defined]
            return result

        monkeypatch.setattr(SelfAvoidingWalk, "generate", spy)
        return seen

    def test_a_pinned_tail_is_one_walk_measured_from_its_pin(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """arf19 at seed 6, where the redraw loop used to take several walks over its N tail."""
        import dodo.construct.pipeline as pipeline

        seen = self._engine_calls(monkeypatch)
        report = rebuild(FIXTURES / "arf19.pdb", seed=6, backbone=False, progress=False)
        tails = {o.n_residues: o for o in report.outcomes if o.steered}
        assert sorted(tails) == [20, 45]
        for length, outcome in tails.items():
            # One request, for every residue but the pinned one...
            (call,) = [c for c in seen if c[0].n_residues == length - 1]  # type: ignore[attr-defined]
            request, tolerance, built = call
            assert built
            # ...measured from the pin, at the whole region's own target, and held to 2% of it.
            assert request.end_to_end_from_anchor  # type: ignore[attr-defined]
            assert request.target_end_to_end == pytest.approx(outcome.requested_end_to_end)  # type: ignore[attr-defined]
            assert tolerance == pipeline._PINNED_TARGET_ACCEPT_FRACTION == 0.02
            miss = abs(outcome.achieved_end_to_end - outcome.requested_end_to_end)
            assert miss <= 0.02 * outcome.requested_end_to_end + 1e-9
        # An interior region has no target of its own and is asked as it always was.
        interior = [
            c for c in seen if c[0].n_anchor_xyz is not None and c[0].c_anchor_xyz is not None
        ]  # type: ignore[attr-defined]
        assert interior and not any(c[0].end_to_end_from_anchor for c in interior)  # type: ignore[attr-defined]
        assert {c[1] for c in interior} == {0.10}

    def test_a_tail_with_nothing_to_pin_against_is_asked_as_it_always_was(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """CA-only: the walk is anchored on the folded residue and steers what it places."""
        seen = self._engine_calls(monkeypatch)
        source = _ca_only(read_structure(FIXTURES / "arf19.pdb"))
        report = rebuild(source, seed=6, backbone=False, progress=False)
        steered = [o for o in report.outcomes if o.steered]
        assert steered and all(o.pinned == () for o in steered)
        terminal = [c for c in seen if (c[0].n_anchor_xyz is None) != (c[0].c_anchor_xyz is None)]  # type: ignore[attr-defined]
        assert len(terminal) == len(steered)
        assert not any(c[0].end_to_end_from_anchor for c in terminal)  # type: ignore[attr-defined]
        assert {c[1] for c in terminal} == {0.10}
        assert sorted(c[0].n_residues for c in terminal) == sorted(o.n_residues for o in steered)  # type: ignore[attr-defined]

    @pytest.mark.parametrize("end", ["N", "C"])
    def test_a_four_residue_tail_meets_a_compact_target(self, end: str) -> None:
        """Four residues asked to end 4.45 A from where they start: the pin, then three walked.

        Two such tails in the human proteome sample (AF-Q9UDX4-F1 397-400 is one) came out at
        5.9-7.0 A. The three walked residues span two bonds, which cannot come closer than
        5.43 A, and that was the distance the engine was steering; the whole region's, pin
        included, was whatever the pinned bond then made of it. Rebuilt here from scratch: a
        pin, the folded residue behind it, nothing in the way.
        """
        import dodo.construct.pipeline as pipeline
        from dodo.engines.walk import SelfAvoidingWalk, min_reach

        target = 4.45
        assert target < min_reach(2), "this target is no longer below what two bonds can do"
        anchor = np.array([0.0, 0.0, 0.0])
        pin = np.array([CA_CA_BOND_LENGTH, 0.0, 0.0])
        achieved = []
        for seed in range(20):
            coords, failure = pipeline._walk_to_target(
                engine=SelfAvoidingWalk(),
                rng=np.random.default_rng(seed),
                label="test",
                sequence="LTPV",
                n_pin=pin if end == "C" else None,
                c_pin=pin if end == "N" else None,
                n_anchor=anchor if end == "C" else None,
                c_anchor=anchor if end == "N" else None,
                n_outer=None,
                c_outer=None,
                obstacles=None,
                region_target=target,
                engine_target=target,
                mean_target=target,
                expected_loose=set(),
                hold_to=pipeline._PINNED_TARGET_ACCEPT_FRACTION,
            )
            assert failure is None and coords is not None and coords.shape == (4, 3)
            pinned = coords[0] if end == "C" else coords[-1]
            assert np.array_equal(pinned, pin)
            achieved.append(float(np.linalg.norm(coords[-1] - coords[0])))
        assert max(abs(a - target) for a in achieved) <= 0.02 * target + 1e-9, achieved

    def test_a_tail_that_cannot_be_held_to_two_percent_keeps_its_pin(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The tightening is given up before anything structural is.

        An engine that cannot do better than its own tolerance for one region: every request
        held tighter than that fails. The region must come out pinned and strict all the same,
        from one more walk at the engine's own tolerance -- not relaxed, and not unpinned.
        """
        from dodo.engines.walk import SelfAvoidingWalk
        from dodo.exceptions import ExhaustedAttemptsError

        real = SelfAvoidingWalk.generate
        calls: list[tuple[float, int, int]] = []

        def fussy(
            self: object, request: object, obstacles: object = None, rng: object = None
        ) -> object:
            if request.n_residues == 44:  # type: ignore[attr-defined]
                calls.append((self.tolerance_fraction, self.max_attempts, len(obstacles)))  # type: ignore[attr-defined, arg-type]
                if self.tolerance_fraction < 0.10:  # type: ignore[attr-defined]
                    raise ExhaustedAttemptsError("cannot be held that tightly", attempts=40)
            return real(self, request, obstacles=obstacles, rng=rng)  # type: ignore[arg-type]

        monkeypatch.setattr(SelfAvoidingWalk, "generate", fussy)
        report = rebuild(FIXTURES / "arf19.pdb", seed=0, backbone=False, progress=False)
        (tail,) = [o for o in report.outcomes if o.n_residues == 45]
        assert tail.built and tail.pinned == ("n_anchor",) and tail.unpinned == ()
        assert not tail.relaxed_anchors
        # Two walks: held to 2% with the whole budget, then at the engine's own tolerance with
        # the fallback budget, against the same (strict) obstacles.
        assert [(t, a) for t, a, _ in calls] == [(0.02, 40), (0.10, 20)]
        assert calls[0][2] == calls[1][2]
        miss = abs(tail.achieved_end_to_end - tail.requested_end_to_end)
        assert miss <= 0.10 * tail.requested_end_to_end

    @staticmethod
    def _deaf_from_the_pin(
        monkeypatch: pytest.MonkeyPatch, *, also_fail: int = 0
    ) -> list[tuple[float, int, bool, int]]:
        """Install an engine that cannot meet arf19's C-terminal tail's target from the pin.

        Every request for those 44 residues that measures from the anchor fails, and so do the
        first ``also_fail`` that do not. Returns what it was asked, in order: ``(tolerance,
        attempt budget, measured from the anchor, obstacles)``.
        """
        from dodo.engines.walk import SelfAvoidingWalk
        from dodo.exceptions import ExhaustedAttemptsError

        real = SelfAvoidingWalk.generate
        calls: list[tuple[float, int, bool, int]] = []
        other = {"failed": 0}

        def deaf(
            self: object, request: object, obstacles: object = None, rng: object = None
        ) -> object:
            if request.n_residues == 44:  # type: ignore[attr-defined]
                from_anchor = bool(request.end_to_end_from_anchor)  # type: ignore[attr-defined]
                calls.append(
                    (self.tolerance_fraction, self.max_attempts, from_anchor, len(obstacles))  # type: ignore[attr-defined, arg-type]
                )
                if from_anchor:
                    raise ExhaustedAttemptsError("cannot be met from the pin", attempts=40)
                if other["failed"] < also_fail:
                    other["failed"] += 1
                    raise ExhaustedAttemptsError("nor this way, yet", attempts=40)
            return real(self, request, obstacles=obstacles, rng=rng)  # type: ignore[arg-type]

        monkeypatch.setattr(SelfAvoidingWalk, "generate", deaf)
        return calls

    def test_a_target_that_cannot_be_met_from_the_pin_costs_accuracy_not_the_pin(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """What is asked of the target is given up, in two steps, before anything structural.

        The third walk is on the same pin, against the same strict obstacles, and asks the way
        every walk did before the engine could measure from its anchor: the target goes to the
        residues the engine places itself.
        """
        calls = self._deaf_from_the_pin(monkeypatch)
        report = rebuild(FIXTURES / "arf19.pdb", seed=0, backbone=False, progress=False)
        (tail,) = [o for o in report.outcomes if o.n_residues == 45]
        assert tail.built and tail.pinned == ("n_anchor",) and tail.unpinned == ()
        assert not tail.relaxed_anchors
        assert [c[:3] for c in calls] == [(0.02, 40, True), (0.10, 20, True), (0.10, 20, False)]
        assert len({c[3] for c in calls}) == 1

    def test_a_target_given_up_stays_given_up_for_the_rest_of_the_region(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Later walks do not go back to asking what the first pin showed cannot be met."""
        calls = self._deaf_from_the_pin(monkeypatch, also_fail=1)
        report = rebuild(FIXTURES / "arf19.pdb", seed=0, backbone=False, progress=False)
        (tail,) = [o for o in report.outcomes if o.n_residues == 45]
        # The fourth walk is the next step of the order: the same pin, clearance relaxed.
        assert tail.built and tail.pinned == ("n_anchor",) and tail.relaxed_anchors
        assert [c[2] for c in calls] == [True, True, False, False]
        assert calls[3][3] < calls[2][3], "the fourth walk was not the relaxed one"

    @pytest.mark.parametrize("reach", ["as it is", "steric"])
    @pytest.mark.parametrize("end", ["N", "C"])
    def test_a_tail_asked_for_less_than_its_bonds_can_do_is_built_all_the_same(
        self, monkeypatch: pytest.MonkeyPatch, end: str, reach: str
    ) -> None:
        """Four residues asked for 3.2 A: they cannot do it, and they are built.

        Three tails in 1,500 models of the human proteome (AF-Q14508-F1 121-124 is one) had a
        prediction for four residues under 3.2 A, which was raised to that -- then the floor
        ``min_reach`` gave for three bonds. Three bonds held to the walk's angles cannot bring
        their ends closer than 3.94 A, so measured from the pin the engine could never meet it
        -- MEASURED, nothing in the way: 0 of 20 built at a target of 3.2 A and 20 of 20 at 4.0
        -- and until the measure was given up before the pin, all three went unbuilt. Rebuilt
        here as a four-residue tail cut from dnmt3a, asked for 3.2 A.

        Twice. ``"steric"`` puts the pipeline's idea of what three bonds reach back at 3.2 A,
        which is the failure as it happened: two walks from the pin fail and the third, asked
        the old way, builds it. ``"as it is"`` leaves ``min_reach`` alone; since it was
        corrected to 3.94 A the request is raised to that, which the walk from the pin can
        meet where there is room for it. Either way: built, pinned, nothing relaxed.
        """
        import dataclasses

        import dodo.construct.pipeline as pipeline
        from dodo.engines.walk import min_reach

        real = pipeline.target_dimensions

        def asked_for_the_impossible(sequence: str, **kwargs: object) -> object:
            target = real(sequence, **kwargs)  # type: ignore[arg-type]
            if len(sequence) != 4:
                return target
            return dataclasses.replace(target, end_to_end=CA_CLASH_DISTANCE, clamped=True)

        monkeypatch.setattr(pipeline, "target_dimensions", asked_for_the_impossible)
        if reach == "steric":
            monkeypatch.setattr(
                pipeline,
                "min_reach",
                lambda bonds: CA_CLASH_DISTANCE if bonds == 3 else min_reach(bonds),
            )
        gives_up_the_measure = reach == "steric" or min_reach(3) <= CA_CLASH_DISTANCE
        seen = self._engine_calls(monkeypatch)
        first, last = (480, 483) if end == "N" else (909, 912)
        fragment, full = _dnmt3a_fragment(lambda n: n >= 480 and not first <= n <= last)
        for seed in range(4):
            seen.clear()
            report = rebuild(
                fragment, sequences={"A": full[479:]}, seed=seed, backbone=False, progress=False
            )
            (tail,) = [o for o in report.outcomes if o.residues == (first, last)]
            assert tail.built, tail.reason
            assert tail.requested_end_to_end == pytest.approx(CA_CLASH_DISTANCE)
            # Pinned, and strict: neither clearance nor the pin was given up for the target.
            assert tail.pinned == (("c_anchor",) if end == "N" else ("n_anchor",))
            assert tail.unpinned == () and not tail.relaxed_anchors
            asked = [(c[0].end_to_end_from_anchor, c[2]) for c in seen if c[0].n_residues == 3]  # type: ignore[attr-defined]
            assert asked[-1][1] and not any(built for _, built in asked[:-1])
            if gives_up_the_measure:
                # Twice from the pin, which fails; then the three walked residues by themselves.
                assert asked == [(True, False), (True, False), (False, True)]
            else:
                # Raised to what three bonds do reach, it may be met from the pin or, beside a
                # folded domain, still not: one, two or all three walks, in that order.
                assert asked in (
                    [(True, True)],
                    [(True, False), (True, True)],
                    [(True, False), (True, False), (False, True)],
                )

    @pytest.mark.parametrize("tail", ["TPNF", "DKLN", "VKVD", "LTPV"])
    @pytest.mark.parametrize("end", ["N", "C"])
    def test_a_four_residue_tail_is_built_pinned_and_on_target_in_one_walk(
        self, monkeypatch: pytest.MonkeyPatch, end: str, tail: str
    ) -> None:
        """Four residues, whatever their sequence, at every seed tried.

        The sequences are those of four tails of the human proteome sample: AF-Q14508-F1
        121-124, AF-Q13162-F1 268-271 and AF-Q99805-F1 660-663, which ALBATROSS put at 2.9-3.1 A
        and the old floor raised to 3.2 A, and AF-Q9UDX4-F1 397-400, which it put at 4.45 A. No
        chain was built to any of those: the first three ended 4.5-9.2 A from where they
        started and the fourth within tolerance at four seeds of eight. A region of four is no
        longer predicted, so here they are grafted onto dnmt3a's last folded domain in place of
        its own four end residues and each is asked for what real chains of four measure.
        """
        from dodo.construct import dimensions

        expected = dimensions._REAL_SHORT_SPANS[4].disordered_mean
        seen = self._engine_calls(monkeypatch)
        first, last = (480, 483) if end == "N" else (909, 912)
        fragment, full = _dnmt3a_fragment(lambda n: n >= 480 and not first <= n <= last)
        sequence = full[479:]
        sequence = tail + sequence[4:] if end == "N" else sequence[:-4] + tail
        for seed in range(8):
            seen.clear()
            report = rebuild(
                fragment, sequences={"A": sequence}, seed=seed, backbone=False, progress=False
            )
            (outcome,) = [o for o in report.outcomes if o.residues == (first, last)]
            assert outcome.built, outcome.reason
            assert outcome.target.source == "geometric" and not outcome.target.clamped
            assert outcome.requested_end_to_end == pytest.approx(expected)
            assert outcome.pinned == (("c_anchor",) if end == "N" else ("n_anchor",))
            assert outcome.unpinned == () and not outcome.relaxed_anchors
            miss = abs(outcome.achieved_end_to_end - expected)
            assert miss <= 0.02 * expected + 1e-9, (seed, outcome.achieved_end_to_end)
            # One walk: three residues from the pin, measured from it, and it builds.
            (call,) = [c for c in seen if c[0].n_residues == 3]  # type: ignore[attr-defined]
            assert call[0].end_to_end_from_anchor and call[2]  # type: ignore[attr-defined]

    def test_an_interior_region_is_walked_once(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """Its anchors dictate its span: one walk, and no target of its own to hold it to."""
        import dodo.construct.pipeline as pipeline

        real = pipeline._walk
        lengths: list[int] = []

        def spy(**kwargs: object) -> object:
            lengths.append(len(kwargs["sequence"]))  # type: ignore[arg-type]
            return real(**kwargs)

        monkeypatch.setattr(pipeline, "_walk", spy)
        rebuild(DNMT3A, seed=0, backbone=False, progress=False)
        # dnmt3a: an 11-residue loop and a 41-residue linker, each less its two pinned ends.
        assert lengths.count(9) == 1 and lengths.count(39) == 1


class TestPinSitesAreReserved:
    """Where a region still to be built will be pinned is kept free by the ones built first.

    Measured before this on the two-chain dnmt3a fixture and five multi-chain predictions at
    seeds 0-2: 4 of 226 regions had an end residue pinned inside the clash distance of a
    residue DODO had built earlier, the worst 0.83 A from it, alpha carbon to alpha carbon.
    """

    def test_a_regions_sites_are_its_dictated_first_residue_and_the_circle_for_its_last(
        self,
    ) -> None:
        from dodo.construct import seams
        from dodo.construct.pipeline import _pin_sites
        from dodo.regions import assign_regions

        model = read_structure(FIXTURES / "arf19.pdb")
        assign_regions(model)
        spans = {
            (
                int(model.residue_number[d.span.start]),
                int(model.residue_number[d.span.stop - 1]),
            ): d.span
            for d in model.idrs()
        }
        linker, n_tail, c_tail = spans[(356, 959)], spans[(1, 20)], spans[(1042, 1086)]
        assert _pin_sites(model, linker).shape == (73, 3)
        assert _pin_sites(model, n_tail).shape == (72, 3), "only its last residue has a neighbour"
        assert _pin_sites(model, c_tail).shape == (1, 3), "only its first residue has one"
        before = _atoms_by_name(model, linker.start - 1)
        dictated = seams.after_anchor(before["CA"], before["C"], before["O"]).ca
        assert np.allclose(_pin_sites(model, linker)[0], dictated)
        assert np.allclose(_pin_sites(model, c_tail)[0], _pin_sites(model, c_tail)[0])
        after = _atoms_by_name(model, linker.stop)
        ring = _pin_sites(model, linker)[1:]
        assert np.allclose(np.linalg.norm(ring - after["N"], axis=1), seams.CA_TO_NEXT_N)
        # ...and a model with nothing to pin against has none.
        assert _pin_sites(_ca_only(model), linker).shape == (0, 3)

    def test_each_region_is_told_the_sites_of_the_regions_after_it(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import dodo.construct.pipeline as pipeline

        real = pipeline._build_region
        seen: list[tuple[int, int]] = []

        def spy(structure: Structure, **kwargs: object) -> object:
            reserved = kwargs["reserved"]
            seen.append((len(kwargs["span"]), 0 if reserved is None else len(reserved)))  # type: ignore[arg-type]
            return real(structure, **kwargs)  # type: ignore[arg-type]

        monkeypatch.setattr(pipeline, "_build_region", spy)
        rebuild(DNMT3A, seed=0, backbone=False, progress=False)
        # Build order: the loop, the linker, the N-terminal tail. The loop is told the linker's
        # 73 sites and the tail's 72; the linker the tail's; the tail, built last, none.
        assert seen == [(11, 145), (41, 72), (282, 0)]

    def test_reserved_sites_are_obstacles(self) -> None:
        from dodo.construct.pipeline import _obstacles_for_span
        from dodo.regions import assign_regions

        model = read_structure(DNMT3A)
        assign_regions(model)
        for domain in model.domains:
            domain.placed = True
        span = model.idrs()[0].span
        plain = _obstacles_for_span(model, span, exempt_anchor_backbone=False)
        sites = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
        held = _obstacles_for_span(model, span, exempt_anchor_backbone=False, reserved=sites)
        assert held.shape[0] == plain.shape[0] + 2
        assert np.array_equal(held[: plain.shape[0]], plain) and np.array_equal(held[-2:], sites)

    def test_a_reserved_spot_is_left_free(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """Reserve the very spot a region went through, and it goes somewhere else.

        Constructed so that it does not hang on a seed: dnmt3a's linker is built once, then
        built again with the same seed and one extra reserved position -- where the alpha
        carbon of its own middle residue had been. Unreserved, the walk is at that spot
        exactly; reserved, no residue of it may be within the clash distance of it.
        """
        import dodo.construct.pipeline as pipeline

        def linker_trace(report: object) -> np.ndarray:
            model = report.models[0]  # type: ignore[attr-defined]
            (linker,) = [o for o in report.outcomes if o.residues == (433, 473)]  # type: ignore[attr-defined]
            assert linker.built and linker.pinned == ("n_anchor", "c_anchor")
            first, last = _region_ends(model, linker)
            return model.ca_xyz[first : last + 1]

        before = linker_trace(rebuild(DNMT3A, seed=0, backbone=False, progress=False))
        spot = before[20]

        real = pipeline._build_region

        def reserving(structure: Structure, **kwargs: object) -> object:
            if len(kwargs["span"]) == 41:  # type: ignore[arg-type]
                held = kwargs["reserved"]
                kwargs["reserved"] = spot[None, :] if held is None else np.vstack([held, spot])  # type: ignore[list-item]
            return real(structure, **kwargs)  # type: ignore[arg-type]

        monkeypatch.setattr(pipeline, "_build_region", reserving)
        after = linker_trace(rebuild(DNMT3A, seed=0, backbone=False, progress=False))
        assert float(np.linalg.norm(before - spot, axis=1).min()) == 0.0
        assert float(np.linalg.norm(after - spot, axis=1).min()) >= CA_CLASH_DISTANCE
        # The folded domains are where they were, so it is the same spot in both runs.
        assert np.array_equal(before[0], after[0])

    @pytest.mark.parametrize("seed", [0, 2, 5])
    def test_no_region_is_built_onto_the_sites_it_was_told_to_leave(
        self, monkeypatch: pytest.MonkeyPatch, seed: int
    ) -> None:
        """Every region, against the sites of the regions built after it, on a two-chain input.

        Measured with the reservation ignored, at seeds 0-5 of this fixture: at seeds 2 and 5 a
        region was built 2.41 and 1.07 A from a later region's site, and that later region was
        then pinned into it. With it: never closer than 3.26 A.
        """
        from scipy.spatial import cKDTree

        import dodo.construct.pipeline as pipeline

        real = pipeline._build_region
        closest: list[float] = []

        def spy(structure: Structure, **kwargs: object) -> object:
            outcome = real(structure, **kwargs)  # type: ignore[arg-type]
            span, reserved = kwargs["span"], kwargs["reserved"]
            if outcome.built and reserved is not None:  # type: ignore[attr-defined]
                trace = structure.ca_xyz[span.start : span.stop]  # type: ignore[attr-defined]
                closest.append(float(cKDTree(reserved).query(trace)[0].min()))
            return outcome

        monkeypatch.setattr(pipeline, "_build_region", spy)
        report = rebuild(FIXTURES / "dnmt3a_dimer.pdb", seed=seed, backbone=False, progress=False)
        assert len(closest) >= 6, "most regions of this input are built before another"
        assert min(closest) >= CA_CLASH_DISTANCE
        assert not [o for o in report.outcomes if o.pin_contact]


class TestLoopsStillToBeRebuiltAreNotObstacles:
    """A loop's input atoms are about to be replaced, so nothing built before it avoids them.

    A loop lives inside a folded domain, and folded domains are obstacles from the outset.
    Measured on the two-chain dnmt3a fixture: all 86 atoms of chain B's loop were in the
    obstacle set of chain A's, which is built first.
    """

    DIMER = FIXTURES / "dnmt3a_dimer.pdb"

    @staticmethod
    def _loops(model: Structure) -> list[Span]:
        return [loop for domain in model.folded_domains() for loop in domain.loops]

    def test_a_pending_loop_is_left_out_and_a_finished_one_is_not(self) -> None:
        from dodo.construct.pipeline import _obstacle_mask
        from dodo.regions import assign_regions

        model = read_structure(self.DIMER)
        assign_regions(model)
        for domain in model.folded_domains():
            domain.placed = True
        first, second = self._loops(model)
        theirs = model.atom_slice_for_residues(second.start, second.stop)
        assert theirs.stop - theirs.start == 86

        before = _obstacle_mask(model, first, exempt_anchor_backbone=False)
        assert before[theirs].all(), "this is the defect: the stale loop is an obstacle"
        pending = _obstacle_mask(model, first, exempt_anchor_backbone=False, pending=(second,))
        assert not pending[theirs].any()
        # Nothing else changes.
        assert np.array_equal(np.delete(before, np.r_[theirs]), np.delete(pending, np.r_[theirs]))

    def test_the_pipeline_names_the_loops_still_to_come(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import dodo.construct.pipeline as pipeline

        real = pipeline._build_region
        seen: list[tuple[Span, tuple[Span, ...]]] = []

        def spy(structure: Structure, **kwargs: object) -> object:
            seen.append((kwargs["span"], tuple(kwargs["pending"])))  # type: ignore[arg-type]
            return real(structure, **kwargs)  # type: ignore[arg-type]

        monkeypatch.setattr(pipeline, "_build_region", spy)
        report = rebuild(self.DIMER, seed=0, backbone=False, progress=False)
        loops = [span for span, _ in seen[:2]]
        assert [len(span) for span in loops] == [11, 11]
        # The first loop is built with the second still pending; the second with none; and by
        # the time any IDR is built every loop has had its turn.
        assert seen[0][1] == (loops[1],)
        assert all(pending == () for _, pending in seen[1:])
        assert report.n_built == len(report.outcomes) == 8

    def test_a_loop_that_fails_is_an_obstacle_again(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """It keeps its input atoms, so from then on they are real and must be avoided."""
        import dodo.construct.pipeline as pipeline
        from dodo.engines.walk import SelfAvoidingWalk
        from dodo.exceptions import ExhaustedAttemptsError

        generate = SelfAvoidingWalk.generate
        state = {"loops": 0}

        def failing(self: object, request: object, obstacles: object, rng: object) -> object:
            # The first loop built is the only region whose walk is 9 or 11 residues long
            # before any other region has been attempted.
            if state["loops"] == 0 and request.n_residues in (9, 10, 11):  # type: ignore[attr-defined]
                raise ExhaustedAttemptsError("forced failure of the first loop", attempts=40)
            return generate(self, request, obstacles, rng)  # type: ignore[arg-type]

        real = pipeline._build_region
        masks: list[tuple[Span, np.ndarray]] = []

        def spy(structure: Structure, **kwargs: object) -> object:
            span = kwargs["span"]
            mask = pipeline._obstacle_mask(
                structure,
                span,
                exempt_anchor_backbone=False,
                pending=kwargs["pending"],  # type: ignore[arg-type]
            )
            masks.append((span, mask))  # type: ignore[arg-type]
            outcome = real(structure, **kwargs)  # type: ignore[arg-type]
            state["loops"] += 1
            return outcome

        monkeypatch.setattr(SelfAvoidingWalk, "generate", failing)
        monkeypatch.setattr(pipeline, "_build_region", spy)
        report = rebuild(self.DIMER, seed=0, backbone=False, progress=False)
        failed = [o for o in report.outcomes if not o.built]
        assert len(failed) == 1 and failed[0].n_residues == 11
        (first, _), (_, second_mask) = masks[0], masks[1]
        source = read_structure(self.DIMER)
        kept = source.atom_slice_for_residues(first.start, first.stop)
        assert second_mask[kept].all(), "the failed loop's input atoms are obstacles again"


class TestFastaRecordsReachTheRightChains:
    """Which FASTA record a chain is given, when the headers do not say.

    The pipeline hands the matcher each chain's residue NUMBERS as well as its sequence, so a
    chain with an unmodelled loop can still be matched on sequence: each numbered stretch has
    to occur in the record whole. Without them the chain was looked for as one unbroken string,
    which a chain with a gap never is.
    """

    @staticmethod
    def _complex(tmp_path: Path, peptide_chain: str) -> tuple[Path, Path, str]:
        """dnmt3a 634-912 less a 21-residue loop, plus an unrelated 10-residue peptide."""
        from dodo.io import structure_to_pdb_lines

        source = read_structure(DNMT3A)
        domain = source.select_residues(
            (source.residue_number >= 634) & (source.residue_number <= 912)
        )
        gapped = domain.select_residues(
            ~((domain.residue_number >= 700) & (domain.residue_number <= 720))
        )
        other = read_structure(FIXTURES / "arf19.pdb")
        peptide = other.select_residues(
            (other.residue_number >= 300) & (other.residue_number < 310)
        )
        peptide.translate(
            gapped.xyz.mean(axis=0) + np.array([40.0, 0.0, 0.0]) - peptide.xyz.mean(axis=0)
        )

        def atoms(structure: Structure, chain: str) -> list[str]:
            return [
                line[:21] + chain + line[22:]
                for line in structure_to_pdb_lines(structure, conect=False)
                if line.startswith(("ATOM", "TER"))
            ]

        pdb = tmp_path / "complex.pdb"
        pdb.write_text(
            "\n".join(
                [
                    "EXPDTA    X-RAY DIFFRACTION",
                    *atoms(gapped, "A"),
                    *atoms(peptide, peptide_chain),
                    "END",
                ]
            )
            + "\n"
        )
        fasta = tmp_path / "protein_only.fasta"
        fasta.write_text(f">DNMT3A catalytic domain construct\n{domain.sequence}\n")
        return pdb, fasta, domain.sequence

    def test_a_gapped_protein_is_matched_and_an_unrelated_peptide_is_not(
        self, tmp_path: Path
    ) -> None:
        """The header names no chain, so it is the sequence that has to find chain A."""
        pdb, fasta, sequence = self._complex(tmp_path, "B")
        before = read_structure(pdb)
        report = rebuild(pdb, fasta=fasta, seed=1, backbone=False, progress=False)
        model = report.models[0]
        protein, peptide = model.chains
        assert (protein.chain_id, len(protein)) == ("A", 279) and protein.sequence == sequence
        assert (peptide.chain_id, len(peptide)) == ("B", 10)
        assert int(model.inserted.sum()) == 21
        assert report.n_built == len(report.outcomes) == 1
        assert report.outcomes[0].residues == (700, 720)
        assert any("matched a FASTA record by sequence" in note for note in report.notes)
        assert any("no matching FASTA record" in note and "B" in note for note in report.notes)
        # The peptide is exactly as it arrived.
        theirs = before.chains[1]
        assert np.array_equal(
            model.xyz[model.atom_slice_for_residues(peptide.span.start, peptide.span.stop)],
            before.xyz[before.atom_slice_for_residues(theirs.span.start, theirs.span.stop)],
        )

    def test_a_record_is_not_given_to_a_chain_id_two_different_chains_share(
        self, tmp_path: Path
    ) -> None:
        """Peptide written under the protein's own chain ID.

        A mapping keyed on the ID holds one of them. Take the last and the protein's record
        matches nothing; take the protein and its record is offered to the peptide as well,
        which was then "completed" into a second 263-residue copy of the domain.
        """
        pdb, fasta, _ = self._complex(tmp_path, "A")
        before = read_structure(pdb)
        assert [(c.chain_id, len(c)) for c in before.chains] == [("A", 258), ("A", 10)]
        report = rebuild(pdb, fasta=fasta, seed=1, backbone=False, progress=False)
        model = report.models[0]
        assert [(c.chain_id, len(c)) for c in model.chains] == [("A", 258), ("A", 10)]
        assert int(model.inserted.sum()) == 0
        assert np.array_equal(model.xyz, before.xyz)
        (note,) = [n for n in report.notes if "is used by 2 chains" in n]
        assert "1 of 2 matched" in note and "distinct IDs" in note

    def test_copies_that_share_a_chain_id_all_get_their_record(self, tmp_path: Path) -> None:
        """Two copies of one protein under one letter, each with its own gap: both are filled."""
        from dodo.io import structure_to_pdb_lines

        source = read_structure(DNMT3A)
        domain = source.select_residues(
            (source.residue_number >= 634) & (source.residue_number <= 912)
        )
        lines = ["EXPDTA    X-RAY DIFFRACTION"]
        for shift, (first, last) in ((0.0, (700, 720)), (80.0, (760, 775))):
            copy = domain.select_residues(
                ~((domain.residue_number >= first) & (domain.residue_number <= last))
            )
            copy.translate(np.array([shift, 0.0, 0.0]))
            lines += [
                line
                for line in structure_to_pdb_lines(copy, conect=False)
                if line.startswith(("ATOM", "TER"))
            ]
        pdb = tmp_path / "copies.pdb"
        pdb.write_text("\n".join([*lines, "END"]) + "\n")
        fasta = tmp_path / "protein.fasta"
        fasta.write_text(f">some construct\n{domain.sequence}\n")
        assert [(c.chain_id, len(c)) for c in read_structure(pdb).chains] == [
            ("A", 258),
            ("A", 263),
        ]

        report = rebuild(pdb, fasta=fasta, seed=1, backbone=False, progress=False)
        model = report.models[0]
        assert [(c.chain_id, len(c), c.sequence == domain.sequence) for c in model.chains] == [
            ("A", 279, True),
            ("A", 279, True),
        ]
        assert sorted(o.residues for o in report.outcomes) == [(700, 720), (760, 775)]
        assert report.n_built == 2
        assert any("each matched the same FASTA record" in note for note in report.notes)

    @pytest.mark.skipif(
        not (FIXTURES.parent / "complexes_missing_residues" / "7R5J_subset.cif").exists(),
        reason="7R5J_subset.cif is generated by scripts/make_npc_subset.py from a 597 MB download",
    )
    def test_the_nuclear_pore_subset_still_matches_all_five_chains(self) -> None:
        from dodo.construct.pipeline import RebuildReport, _reference_sequences

        data = FIXTURES.parent / "complexes_missing_residues"
        structure = read_structure(data / "7R5J_subset.cif")
        report = RebuildReport()
        resolved = _reference_sequences(
            structure, fasta=data / "7R5J_chain_sequences.fasta", sequences=None, report=report
        )
        assert len(structure.chains) == 5
        assert sorted(resolved) == sorted(chain.chain_id for chain in structure.chains)
        for chain in structure.chains:
            assert len(resolved[chain.chain_id]) >= len(chain)
        assert not [note for note in report.notes if "no matching FASTA record" in note]


class TestStrainedSeamsSayWhatIsOff:
    """The summary names which measure of a seam's peptide is outside tolerance.

    It used to quote the C-N bond length and nothing else, as "left long". A seam can be
    strained with its bond exact -- by either bond angle, its omega or its O...N contact -- and
    such a seam was then described by a bond length of 1.33 A against an ideal 1.33 A.
    """

    @staticmethod
    def _summary(*strained: object) -> str:
        from dodo.construct.pipeline import RebuildReport

        return RebuildReport(backbone_seams=list(strained)).summary()  # type: ignore[arg-type]

    @staticmethod
    def _seam(residue: int, outside: tuple[str, ...], **measures: float) -> object:
        from dodo.construct.ca_backbone import SeamStrain

        values = {
            "bond_length": 1.329,
            "ca_c_n_angle": 116.2,
            "c_n_ca_angle": 121.7,
            "omega": 180.0,
            "o_n_distance": 2.25,
            **measures,
        }
        return SeamStrain(residue=residue, side="C", outside=outside, **values)

    def test_each_measure_is_named_with_its_worst_value(self) -> None:
        summary = self._summary(
            self._seam(10, ("CA-C-N", "omega"), ca_c_n_angle=131.0, omega=-140.0),
            # The same boundary residue in a second model: one seam, not two.
            self._seam(10, ("CA-C-N", "omega"), ca_c_n_angle=129.0, omega=150.0),
            self._seam(40, ("C-N",), bond_length=1.90),
            self._seam(77, ("O...N",), o_n_distance=1.70),
        )
        assert "3 backbone seam(s)" in summary
        assert "C-N outside tolerance at 1 seam(s) (worst 1.90 A against 1.33 A)" in summary
        assert "CA-C-N outside tolerance at 1 seam(s) (worst 131 degrees against 116.2)" in summary
        assert (
            "omega outside tolerance at 1 seam(s) (worst 140 degrees in magnitude, where 180 is "
            "trans)" in summary
        )
        assert "O...N outside tolerance at 1 seam(s) (closest 1.70 A)" in summary
        assert "C-N-CA outside" not in summary

    def test_a_seam_with_an_exact_bond_is_not_described_by_its_bond(self) -> None:
        summary = self._summary(self._seam(10, ("C-N-CA",), c_n_ca_angle=109.0))
        assert "C-N-CA outside tolerance at 1 seam(s) (worst 109 degrees against 121.7)" in summary
        assert "    C-N outside" not in summary and "1.33 A" not in summary

    def test_a_short_bond_is_as_far_from_ideal_as_a_long_one(self) -> None:
        summary = self._summary(
            self._seam(10, ("C-N",), bond_length=1.45), self._seam(20, ("C-N",), bond_length=1.10)
        )
        assert "C-N outside tolerance at 2 seam(s) (worst 1.10 A against 1.33 A)" in summary

    def test_a_measure_with_nothing_to_measure_it_against_does_not_break_the_line(self) -> None:
        """A neighbour with no alpha carbon leaves the angles and omega as NaN."""
        nan = float("nan")
        summary = self._summary(
            self._seam(10, ("C-N",), bond_length=1.80, ca_c_n_angle=nan, omega=nan),
            self._seam(11, ("omega",), omega=nan),
        )
        assert "C-N outside tolerance at 1 seam(s) (worst 1.80 A against 1.33 A)" in summary
        assert "omega outside tolerance at 1 seam(s) (worst nan degrees" in summary

    def test_a_seam_reported_for_something_unfamiliar_is_still_reported(self) -> None:
        summary = self._summary(self._seam(10, ("chirality",)), self._seam(12, ()))
        assert "2 backbone seam(s)" in summary
        assert "2 seam(s) reported for chirality, no measure named (C-N bond 1.33 A" in summary

    def test_nothing_is_said_when_no_seam_is_strained(self) -> None:
        assert "backbone seam" not in self._summary()
        report = rebuild(DNMT3A, seed=0, progress=False)
        assert not report.backbone_seams and "backbone seam" not in report.summary()


class TestPlacementLeavesPinSitesFree:
    """Folded domains are not arranged onto the spots where residues are about to be pinned.

    A region's end residue is placed from the folded residue it is bonded to, so if another
    unit has been put there the region has no choice but to be pinned into it. Counted over 315
    rebuilds (nine structures, seven modes, five seeds) before placement knew: 12 of 3,115
    regions, all in the two compact modes, the worst with its alpha carbon 0.81 A from an atom
    of the other unit. That one is the first case here.
    """

    MEDIATOR = (
        FIXTURES.parent
        / "complexes_full_sequences_modeled"
        / ("fold_yeast_med2_med3_med15_model_0.cif")
    )

    @pytest.mark.parametrize(
        ("source", "mode", "seed"),
        [
            (MEDIATOR, "super_compact", 0),  # was 0.81 A: a unit held by two linkers
            (MEDIATOR, "super_compact", 1),  # was 1.95 A, with no atom of the unit in contact
            (FIXTURES / "dnmt3a_dimer.pdb", "compact", 0),  # was 1.72 and 2.62 A
            (FIXTURES / "dnmt3a_dimer.pdb", "compact", 4),  # was 2.65 A
        ],
        ids=["mediator-0", "mediator-1", "dimer-0", "dimer-4"],
    )
    def test_no_region_is_pinned_into_another_unit(
        self, source: Path, mode: str, seed: int
    ) -> None:
        report = rebuild(source, mode=mode, seed=seed, backbone=False, progress=False)
        assert report.n_built == len(report.outcomes)
        assert not [o for o in report.outcomes if o.pin_contact]
        assert not [u for u in report.units if u.clashing], [str(u) for u in report.units]
        assert not report.unbridgeable_linkers
        assert report.ok

    def test_a_contact_that_is_the_inputs_own_geometry_is_still_reported(self) -> None:
        """NuRD chain J: residue 280 is dictated 3.03 A from GLU276's carbonyl, in its own unit.

        Nothing placement does can change that, and it must not stop being said.
        """
        source = (
            FIXTURES.parent
            / "complexes_full_sequences_modeled"
            / ("fold_try4_nurd_complex_4ofrbbp4_2ofhdac1_2ofmta1_1_gatad2a_1_mbd3_model_0.cif")
        )
        report = rebuild(source, mode="compact", seed=0, backbone=False, progress=False)
        (touching,) = [o for o in report.outcomes if o.pin_contact]
        assert (touching.chain_id, touching.residues) == ("J", (280, 291))
        assert "3.03 A from an atom already in place" in touching.reason


class TestAFailedRegionIsBounded:
    """What a region that cannot be built is allowed to cost.

    Before pins a failing region cost two walks. With pins it runs a whole order of fallbacks
    -- ten walks between two folded residues -- and at the engine's 40 attempt rounds apiece
    mediator's 148-residue linker, which fails at seed 0 whatever is tried, went from 1.6 s to
    7.8 s. Every walk after the first and before the last resort now gets 20 rounds.
    """

    @staticmethod
    def _budgets(
        monkeypatch: pytest.MonkeyPatch, source: object, length: int | None, **kwargs: object
    ) -> tuple[list[tuple[bool, bool, int, int]], object]:
        """Fail every walk of the region ``length`` residues long; return what each was allowed.

        With ``length=None``, of every region.
        """
        import dodo.construct.pipeline as pipeline

        real = pipeline._walk_to_target
        seen: list[tuple[bool, bool, int, int]] = []

        def failing(**arguments: object) -> object:
            if length is not None and len(arguments["sequence"]) != length:  # type: ignore[arg-type]
                return real(**arguments)
            seen.append(
                (
                    arguments["n_pin"] is not None,
                    arguments["c_pin"] is not None,
                    len(arguments["obstacles"]),  # type: ignore[arg-type]
                    arguments["engine"].max_attempts,  # type: ignore[attr-defined]
                )
            )
            return None, "forced: the walk was made to fail"

        monkeypatch.setattr(pipeline, "_walk_to_target", failing)
        report = rebuild(source, seed=0, backbone=False, progress=False, **kwargs)  # type: ignore[arg-type]
        return seen, report

    def test_only_the_first_walk_and_the_last_resort_get_the_whole_budget(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        from dodo.constants import MAX_ATTEMPTS_PER_REGION
        from dodo.construct.pipeline import _FALLBACK_ATTEMPTS

        seen, _ = self._budgets(monkeypatch, DNMT3A, 41)
        budgets = [allowed for _, _, _, allowed in seen]
        assert budgets == [
            MAX_ATTEMPTS_PER_REGION,
            *[_FALLBACK_ATTEMPTS] * 8,
            MAX_ATTEMPTS_PER_REGION,
        ]
        # The last resort is the build every region got before pins: no pins, relaxed.
        assert seen[-1][:2] == (False, False) and seen[-1][2] < seen[0][2]

    def test_a_failure_costs_at_most_three_times_what_it_did_before_pins(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Counted in attempt rounds, which is what the time is proportional to."""
        from dodo.constants import MAX_ATTEMPTS_PER_REGION

        before_pins = 2 * MAX_ATTEMPTS_PER_REGION
        for source, length in ((DNMT3A, 41), (DNMT3A, 282), (FIXTURES / "arf19.pdb", 45)):
            with monkeypatch.context() as patch:
                seen, _ = self._budgets(patch, source, length)
            spent = sum(allowed for _, _, _, allowed in seen)
            assert spent <= 3 * before_pins, (length, len(seen), spent)
        # ...and the worst case, a region between two folded residues, is exactly at it.
        with monkeypatch.context() as patch:
            seen, _ = self._budgets(patch, DNMT3A, 41)
        assert sum(allowed for _, _, _, allowed in seen) == 3 * before_pins

    def test_a_region_with_nothing_to_pin_against_is_as_it_always_was(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Two passes, strict then relaxed, each with the whole budget."""
        from dodo.constants import MAX_ATTEMPTS_PER_REGION

        seen, report = self._budgets(monkeypatch, _ca_only(read_structure(DNMT3A)), None)
        regions = len(report.outcomes)  # type: ignore[attr-defined]
        assert regions >= 3 and len(seen) == 2 * regions
        assert [allowed for _, _, _, allowed in seen] == [MAX_ATTEMPTS_PER_REGION] * len(seen)
        assert all((n, c) == (False, False) for n, c, _, _ in seen)

    def test_a_short_region_retries_only_its_first_pins_relaxed(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Residues 650-653 cut out of dnmt3a: two residues to walk, so 36 pins are tried.

        Tried strict, that is. Retrying every one of them relaxed was never seen to build
        anything and was half of what a failing short gap cost.
        """
        fragment, full = _dnmt3a_fragment(lambda n: n >= 480 and not 650 <= n <= 653)
        seen, report = self._budgets(monkeypatch, fragment, 4, sequences={"A": full[479:]})
        strict = max(count for _, _, count, _ in seen)
        both = [(count == strict) for n, c, count, _ in seen if n and c]
        assert sum(both) > 3, "a short region is allowed more than three pins"
        assert len(both) - sum(both) == 3, "and exactly three of them again, relaxed"
        (outcome,) = report.outcomes  # type: ignore[attr-defined]
        assert not outcome.built and "forced" in outcome.reason

    def test_a_cheaper_engine_is_a_copy_and_only_when_it_is_cheaper(self) -> None:
        from dodo.construct.pipeline import _on_a_budget
        from dodo.engines.walk import SelfAvoidingWalk

        engine = SelfAvoidingWalk()
        cheaper = _on_a_budget(engine, 20)
        assert cheaper is not engine and cheaper.max_attempts == 20  # type: ignore[attr-defined]
        assert engine.max_attempts == 40, "the engine the caller holds is not touched"
        assert (cheaper.batch_size, cheaper.tolerance_fraction) == (  # type: ignore[attr-defined]
            engine.batch_size,
            engine.tolerance_fraction,
        )
        assert _on_a_budget(engine, 40) is engine and _on_a_budget(engine, 100) is engine
        # Something that is not the walk engine, and has no budget to cut, is passed through.
        other = object()
        assert _on_a_budget(other, 20) is other

    def test_a_region_rescued_by_another_pin_still_is(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """A closure that takes 15 attempt rounds is rescued at a fallback budget of 20, not 10.

        Constructed, so that it does not hang on what one seed happens to draw: the engine is
        made to fail dnmt3a's 41-residue linker on its first pin, and after that to need 15
        rounds for it. (Measured over 315 rebuilds, 2.8% of the closures that succeeded needed
        more than 10 rounds and 0.6% more than 20; of the four regions another pin rescued,
        one needed more than 10.)
        """
        import dodo.construct.pipeline as pipeline
        from dodo.engines.walk import SelfAvoidingWalk
        from dodo.exceptions import ExhaustedAttemptsError

        real = SelfAvoidingWalk.generate
        state = {"walks": 0}

        def slow(
            self: object, request: object, obstacles: object = None, rng: object = None
        ) -> object:
            if request.n_residues in (39, 40, 41):  # type: ignore[attr-defined]
                state["walks"] += 1
                budget = self.max_attempts  # type: ignore[attr-defined]
                if state["walks"] == 1:
                    raise ExhaustedAttemptsError(
                        "the first pin cannot be closed onto", attempts=budget
                    )
                if budget < 15:
                    raise ExhaustedAttemptsError("this closure takes 15 rounds", attempts=budget)
            return real(self, request, obstacles=obstacles, rng=rng)  # type: ignore[arg-type]

        monkeypatch.setattr(SelfAvoidingWalk, "generate", slow)

        def linker() -> object:
            state["walks"] = 0
            report = rebuild(DNMT3A, seed=0, backbone=False, progress=False)
            (found,) = [o for o in report.outcomes if o.residues == (433, 473)]
            return found

        rescued = linker()
        assert state["walks"] == 2, "the second pin was not what built it"
        assert rescued.built and rescued.pinned == ("n_anchor", "c_anchor")  # type: ignore[attr-defined]
        assert not rescued.relaxed_anchors and rescued.unpinned == ()  # type: ignore[attr-defined]

        monkeypatch.setattr(pipeline, "_FALLBACK_ATTEMPTS", 10)
        starved = linker()
        # Every fallback is starved; only the last resort, with the whole budget, builds it --
        # with no pins, and relaxed.
        assert state["walks"] == 10
        assert starved.built and starved.pinned == ()  # type: ignore[attr-defined]
        assert starved.unpinned == ("n_anchor", "c_anchor") and starved.relaxed_anchors  # type: ignore[attr-defined]


class TestPinsCarryTheirBackboneAtom:
    """A walk anchored on a pinned residue is told where that residue's own N, or C, already is.

    The folded residue beside a pin dictates more of the pinned residue than its alpha carbon:
    its N as well, after a folded residue; its C, before one. With that atom fixed, where the
    NEXT alpha carbon goes decides whether the pinned residue's N-CA-C can be 111 degrees at
    all. Measured on the 84 seams of dnmt3a, arf19 and p300 at seeds 1-4 before the walk was
    told: N-CA-C more than 20 degrees from 111 at 30% of the pinned residues after a folded
    one and 32% of those before one. After: none of the 84.
    """

    def test_the_windows_are_the_peptide_units_own(self) -> None:
        from dodo.constants import N_CA_C_ANGLE
        from dodo.construct.backbone_refine import _POLAR_C, _POLAR_N
        from dodo.construct.pipeline import _pin_windows

        after_pin, before_pin = _pin_windows()
        assert after_pin == (N_CA_C_ANGLE - _POLAR_C, N_CA_C_ANGLE + _POLAR_C)
        assert before_pin == (N_CA_C_ANGLE - _POLAR_N, N_CA_C_ANGLE + _POLAR_N)
        assert after_pin == pytest.approx((90.59, 131.41), abs=0.01)
        assert before_pin == pytest.approx((96.11, 125.89), abs=0.01)

    @staticmethod
    def _requests(monkeypatch: pytest.MonkeyPatch) -> list[object]:
        from dodo.engines.walk import SelfAvoidingWalk

        real = SelfAvoidingWalk.generate
        seen: list[object] = []

        def spy(
            self: object, request: object, obstacles: object = None, rng: object = None
        ) -> object:
            seen.append(request)
            return real(self, request, obstacles=obstacles, rng=rng)  # type: ignore[arg-type]

        monkeypatch.setattr(SelfAvoidingWalk, "generate", spy)
        return seen

    def test_a_walk_between_two_pins_is_given_both_atoms(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        from dodo.construct import seams
        from dodo.construct.pipeline import _pin_windows

        seen = self._requests(monkeypatch)
        report = rebuild(DNMT3A, seed=0, backbone=False, progress=False)
        model = report.models[0]
        (linker,) = [o for o in report.outcomes if o.residues == (433, 473)]
        first, last = _region_ends(model, linker)
        (request,) = [r for r in seen if r.n_residues == 39]  # type: ignore[attr-defined]
        before = _atoms_by_name(model, first - 1)
        after = _atoms_by_name(model, last + 1)
        dictated = seams.after_anchor(before["CA"], before["C"], before["O"])
        # The N-side anchor is the pinned alpha carbon, and the atom is the N dictated with it.
        assert np.allclose(request.n_anchor_xyz, dictated.ca, atol=1e-9)  # type: ignore[attr-defined]
        assert np.allclose(request.n_anchor_bonded_xyz, dictated.n, atol=1e-9)  # type: ignore[attr-defined]
        # The C-side atom is the C of the point of the circle that was actually drawn.
        pin = model.ca_xyz[last]
        phi = seams.dihedral(pin, after["N"], after["CA"], after["C"])
        carbon = seams.before_anchor(after["N"], after["CA"], after["C"], phi).c
        assert np.allclose(request.c_anchor_xyz, pin, atol=1e-9)  # type: ignore[attr-defined]
        assert np.allclose(request.c_anchor_bonded_xyz, carbon, atol=1e-6)  # type: ignore[attr-defined]
        after_pin, before_pin = _pin_windows()
        assert request.n_anchor_bonded_window == after_pin  # type: ignore[attr-defined]
        assert request.c_anchor_bonded_window == before_pin  # type: ignore[attr-defined]

    def test_a_tail_is_given_the_atom_of_the_pin_it_grows_from(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        seen = self._requests(monkeypatch)
        rebuild(FIXTURES / "arf19.pdb", seed=0, backbone=False, progress=False)
        (n_tail,) = [r for r in seen if r.n_residues == 19]  # type: ignore[attr-defined]
        (c_tail,) = [r for r in seen if r.n_residues == 44]  # type: ignore[attr-defined]
        assert n_tail.c_anchor_bonded_xyz is not None and n_tail.n_anchor_bonded_xyz is None  # type: ignore[attr-defined]
        assert c_tail.n_anchor_bonded_xyz is not None and c_tail.c_anchor_bonded_xyz is None  # type: ignore[attr-defined]

    def test_a_ca_only_model_passes_no_atom(self, monkeypatch: pytest.MonkeyPatch) -> None:
        seen = self._requests(monkeypatch)
        rebuild(_ca_only(read_structure(DNMT3A)), seed=0, backbone=False, progress=False)
        assert seen
        for request in seen:
            assert request.n_anchor_bonded_xyz is None and request.c_anchor_bonded_xyz is None  # type: ignore[attr-defined]
            assert request.n_anchor_bonded_window is None  # type: ignore[attr-defined]
            assert request.c_anchor_bonded_window is None  # type: ignore[attr-defined]

    def test_a_pin_that_is_given_up_takes_its_atom_with_it(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Down the fallbacks: both atoms, then the N alone, then neither."""
        import dodo.construct.pipeline as pipeline

        real = pipeline._walk
        seen: list[tuple[bool, bool]] = []

        def failing(**arguments: object) -> object:
            if len(arguments["sequence"]) not in (39, 40, 41):  # type: ignore[arg-type]
                return real(**arguments)
            seen.append((arguments["n_bonded"] is not None, arguments["c_bonded"] is not None))
            return None, "forced: the walk was made to fail"

        monkeypatch.setattr(pipeline, "_walk", failing)
        rebuild(DNMT3A, seed=0, backbone=False, progress=False)
        assert seen == [(True, True)] * 6 + [(True, False)] * 2 + [(False, False)] * 2

    @pytest.mark.parametrize("name", _SEAM_FIXTURES)
    def test_the_residue_beside_a_pin_is_inside_the_window(self, name: str) -> None:
        """Measured on the output: the dictated atom, the pin, and the alpha carbon next to it."""
        from dodo.construct import seams
        from dodo.construct.pipeline import _pin_windows

        def angle(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
            u, v = a - b, c - b
            return float(np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v))))

        after_pin, before_pin = _pin_windows()
        seen = 0
        for seed in (1, 2):
            report = rebuild(FIXTURES / f"{name}.pdb", seed=seed, backbone=False, progress=False)
            model = report.models[0]
            for outcome in report.outcomes:
                first, last = _region_ends(model, outcome)
                if "n_anchor" in outcome.pinned and last > first:
                    before = _atoms_by_name(model, first - 1)
                    nitrogen = seams.after_anchor(before["CA"], before["C"], before["O"]).n
                    found = angle(nitrogen, model.ca_xyz[first], model.ca_xyz[first + 1])
                    assert after_pin[0] - 1e-6 <= found <= after_pin[1] + 1e-6, (outcome, found)
                    seen += 1
                if "c_anchor" in outcome.pinned and last > first:
                    after = _atoms_by_name(model, last + 1)
                    pin = model.ca_xyz[last]
                    phi = seams.dihedral(pin, after["N"], after["CA"], after["C"])
                    carbon = seams.before_anchor(after["N"], after["CA"], after["C"], phi).c
                    found = angle(carbon, pin, model.ca_xyz[last - 1])
                    assert before_pin[0] - 1e-6 <= found <= before_pin[1] + 1e-6, (outcome, found)
                    seen += 1
        assert seen >= 8, "the fixture has no pinned residues, so this proved nothing"


def _contact_line(report: object) -> list[str]:
    """Return the summary's line(s) about what the backbone pass left too close."""
    return [line for line in report.summary().splitlines() if "`dodo validate`" in line]  # type: ignore[attr-defined]


def _rebuilt_contacts(model: Structure) -> int:
    """Count what ``dodo validate`` finds on ``model`` that touches a rebuilt residue."""
    return sum(1 for found in validate_clashes(model).violations if found.provenance == "rebuilt")


class TestWhatTheBackboneLeftIsSaid:
    """Pairs of atoms the backbone pass leaves too close are counted, kept and said once.

    A rebuild that was otherwise complete used to say nothing of them: ``dodo validate`` on
    its output was the first a user heard. The backbone owner MEASURED 200 of 900 default
    rebuilds of dnmt3a, arf19 and p300 ending with at least one -- 620 pairs, 593 of them
    between rebuilt residues that are not neighbours. They do not make a run not ``ok``.
    """

    @pytest.mark.parametrize(("seed", "n_contacts"), [(22, 10), (242, 9)])
    def test_the_summary_counts_what_the_validator_will_find(
        self, seed: int, n_contacts: int
    ) -> None:
        report = rebuild(FIXTURES / "p300.pdb", seed=seed, progress=False)
        (model,) = report.models
        expected = _rebuilt_contacts(model)
        assert expected == n_contacts, "this seed no longer leaves the contacts it was chosen for"
        found = report.backbone_contacts[1]
        assert found.count == expected == report.backbone_contacts_total.count
        assert found.count == (
            found.between_neighbours + found.between_others + found.against_fixed
        )
        # ONE line, with the count, the split, and the closest pair by name.
        (line,) = _contact_line(report)
        assert line.startswith(f"  {expected} pair(s) of atoms were left closer than")
        assert "in 1 of 1 model(s)" in line
        assert f"{found.between_others} between rebuilt residues that are not neighbours" in line
        assert f"{found.between_neighbours} between neighbouring rebuilt residues" in line
        assert f"{found.against_fixed} against residues that were not rebuilt" in line
        closest = found.closest
        assert closest is not None
        named = (
            f"{model.residue_label(closest.residue_a)} {closest.atom_a} and "
            f"{model.residue_label(closest.residue_b)} {closest.atom_b}, "
            f"{closest.separation:.2f} A apart where the limit is {closest.limit:.2f} A (model 1)"
        )
        assert named in line
        # ...and it is the validator's closest two-atom finding among the rebuilt ones.
        nearest = min(
            (v for v in validate_clashes(model).violations if v.provenance == "rebuilt"),
            key=lambda v: v.separation,
        )
        assert nearest.separation == pytest.approx(closest.separation)
        assert {nearest.atom_name_a, nearest.atom_name_b} == {closest.atom_a, closest.atom_b}
        # Why they are there, where it is true: alpha carbons the walk left 3.2-3.7 A apart.
        assert "alpha carbons the walk placed 3.2-3.7 A apart" in line
        # The run is complete all the same.
        assert report.ok

    def test_the_line_on_p300_seed_22_word_for_word(self) -> None:
        report = rebuild(FIXTURES / "p300.pdb", seed=22, progress=False)
        assert _contact_line(report) == [
            "  10 pair(s) of atoms were left closer than `dodo validate` allows by the backbone "
            "pass, in 1 of 1 model(s): 9 between rebuilt residues that are not neighbours, 1 "
            "between neighbouring rebuilt residues, 0 against residues that were not rebuilt; "
            "the closest is A:ALA2076 N and A:GLY2102 N, 1.97 A apart where the limit is 2.20 A "
            "(model 1); 8 of the 9 between non-neighbours are between residues whose alpha "
            "carbons the walk placed 3.2-3.7 A apart, where no turn of the peptide planes "
            "clears them"
        ]

    @pytest.mark.parametrize(("name", "seed"), [("arf19", 33), ("dnmt3a", 0)])
    def test_a_run_that_left_none_says_nothing(self, name: str, seed: int) -> None:
        report = rebuild(FIXTURES / f"{name}.pdb", seed=seed, progress=False)
        assert _rebuilt_contacts(report.models[0]) == 0
        assert _contact_line(report) == []
        assert list(report.backbone_contacts) == [1]
        assert not report.backbone_contacts[1] and not report.backbone_contacts_total

    def test_each_model_is_given_its_own(self) -> None:
        """p300, three models, seed 7: none in the first, two in the second, six in the third."""
        report = rebuild(FIXTURES / "p300.pdb", seed=7, n_models=3, progress=False)
        assert report.model_numbers == [1, 2, 3]
        per_model = [_rebuilt_contacts(model) for model in report.models]
        assert per_model == [0, 2, 6], "this seed no longer spreads its contacts over models"
        assert [report.backbone_contacts[n].count for n in (1, 2, 3)] == per_model
        total = report.backbone_contacts_total
        assert total.count == 8
        (line,) = _contact_line(report)
        assert line.startswith("  8 pair(s) of atoms") and "in 2 of 3 model(s)" in line
        # The closest of all is in the third model, and is named from THAT model.
        closest = total.closest
        assert closest is not None
        assert closest == report.backbone_contacts[3].closest
        third = report.models[2]
        assert (
            f"{third.residue_label(closest.residue_a)} {closest.atom_a} and "
            f"{third.residue_label(closest.residue_b)} {closest.atom_b}"
        ) in line
        assert "(model 3)" in line

    def test_a_dropped_model_is_left_out_of_the_total(self) -> None:
        from dodo.construct.ca_backbone import LeftoverContact, LeftoverContacts
        from dodo.construct.pipeline import RebuildReport

        def left(separation: float) -> LeftoverContacts:
            pair = LeftoverContact(3, "N", 9, "O", separation, 2.4, "apart")
            return LeftoverContacts(count=1, between_others=1, closest=pair, listed=(pair,))

        report = RebuildReport(backbone_contacts={1: left(2.1), 2: left(1.2), 3: left(2.0)})
        report.dropped_models.append(2)
        total = report.backbone_contacts_total
        assert total.count == 2 and total.closest is not None
        assert total.closest.separation == 2.0
        # With no structure to name the residues from, it still says where and how close.
        (line,) = _contact_line(report)
        assert line.startswith("  2 pair(s)") and "in 2 of 2 model(s)" in line
        assert "2.00 A apart where the limit is 2.40 A (model 3)" in line

    def test_no_backbone_no_contacts(self) -> None:
        report = rebuild(FIXTURES / "p300.pdb", seed=22, backbone=False, progress=False)
        assert report.backbone_contacts == {} and not report.backbone_contacts_total
        assert _contact_line(report) == []

    def test_a_from_sequence_build_reports_them_too(self) -> None:
        sequence = read_structure(FIXTURES / "p300.pdb").sequence[:300]
        seen = 0
        for seed in range(6):
            report = build_from_sequence(sequence, n_models=2, seed=seed)
            assert sorted(report.backbone_contacts) == report.model_numbers == [1, 2]
            for number, model in zip(report.model_numbers, report.models, strict=True):
                found = len(validate_clashes(model).violations)
                assert report.backbone_contacts[number].count == found
                seen += found
            assert len(_contact_line(report)) == (1 if report.backbone_contacts_total else 0)
        assert seen, "none of these builds left a contact, so the count was never compared"


class TestTheSummaryExplainsItself:
    """Two things a reader of the summary could not place, found while the examples were checked."""

    DIMER = FIXTURES / "dnmt3a_dimer.pdb"

    def test_a_lengthened_linker_says_so_by_how_much_and_why(self) -> None:
        """The dnmt3a dimer in super_compact mode at seed 1, where two units are eased apart.

        Its summary used to read "anchor separation 101.8 A against a 23.5 A target" and stop.
        """
        report = rebuild(self.DIMER, mode="super_compact", seed=1, backbone=False, progress=False)
        lines = report.summary().splitlines()
        (domain,) = [line for line in lines if "chain A FD 281-433" in line and "moved" in line]
        assert "anchor separation 101.8 A against a 23.5 A target" in domain
        assert "its linker was lengthened by 78 A" in domain
        assert "to place a rigid unit clear of its neighbours" in domain
        # Every lengthened linker is listed, under a line that gives the reason once.
        header = next(i for i, line in enumerate(lines) if "longer than their target" in line)
        assert lines[header].startswith("  4 linker(s) are longer than their target on purpose")
        assert "could not be placed clear of its neighbours" in lines[header]
        listed = lines[header + 1 : header + 5]
        assert [line.split(":")[0].strip() for line in listed] == [
            "chain A linker 223-280",
            "chain A linker 434-472",
            "chain B linker 223-280",
            "chain B linker 434-472",
        ]
        for line, linker in zip(listed, [x for x in report.linkers if x.lengthened], strict=True):
            assert f"lengthened by {linker.lengthened:.0f} A" in line
            # What it cost is what was given: the span is that much past the target.
            assert linker.achieved - linker.target == pytest.approx(linker.lengthened, abs=1.5)

    def test_nothing_is_said_of_a_linker_that_was_not_lengthened(self) -> None:
        report = rebuild(self.DIMER, seed=0, backbone=False, progress=False)
        assert not [linker for linker in report.linkers if linker.lengthened]
        assert "lengthened" not in report.summary()

    def test_per_chain_notes_name_their_chains(self) -> None:
        """6kn7 has 29 chains; its region notes used to be nine unplaceable sentences."""
        report = rebuild(FIXTURES / "6kn7.pdb", seed=0, progress=False)
        placed = 0
        for note in {note for a in report.assignments for note in a.notes}:
            said = [text for text in report.notes if text.endswith(note)]
            if not said:
                # A sentence added to the assignment after identification (what was done to
                # the tiling since), which the report says in a note of its own.
                continue
            chains = [a.chain_id for a in report.assignments if note in a.notes]
            who = f"chain {chains[0]}" if len(chains) == 1 else f"chains {', '.join(chains)}"
            # Once, however many chains it is true of, and never bare.
            assert said == [f"{who}: {note}"]
            placed += 1
        assert placed >= 4, "6kn7 no longer has per-chain notes to place"

    def test_one_chain_needs_no_naming(self) -> None:
        from dataclasses import replace

        from dodo.construct.pipeline import _per_chain_notes

        (real,) = rebuild(DNMT3A, seed=0, backbone=False, progress=False).assignments

        def assignment(chain: str, *notes: str) -> object:
            return replace(real, chain_id=chain, notes=notes)

        alone = assignment("A", "a note", "another")
        assert _per_chain_notes([alone]) == ["a note", "another"]  # type: ignore[list-item]
        many = [assignment(letter, "shared") for letter in "ABCDEFGHIJ"]
        many[2] = assignment("C", "shared", "only C")
        assert _per_chain_notes(many) == [  # type: ignore[arg-type]
            "chains A, B, C, D, E, F, G, H and 2 more: shared",
            "chain C: only C",
        ]
