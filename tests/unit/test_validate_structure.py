"""Tests for the combined validation entry point, :func:`dodo.validate.validate_structure`.

The three individual validators are tested exhaustively elsewhere. What is tested here is the
layer that combines them, and specifically the two things that layer alone can get wrong:

* the impossible-separation check must run unconditionally, because a validator you can talk out
  of reporting a 0.000 A contact is not doing its job;
* a finding must not be blamed on DODO when DODO did not produce the geometry.

That second point is not pedantry about wording. DODO moves folded domains as rigid bodies and
never regenerates their atoms, so a bad bond in the input is still there afterwards -- preserved
exactly, which is correct behaviour. Before this, ``dodo validate`` on DODO's own freshly rebuilt
dnmt3a printed ``INVALID: 3 bond`` and exited 2, and all three findings were AlphaFold's own
distorted HIS613 imidazole ring: 2.547 A in the input file, 2.548 A in the output. A user reading
that concludes DODO broke their structure.
"""

from __future__ import annotations

import warnings
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pytest

from dodo.io import read_structure, write_pdb
from dodo.structure import Structure
from dodo.validate import validate_structure

FIXTURES = Path(__file__).resolve().parents[1] / "data" / "structures"
DNMT3A = FIXTURES / "dnmt3a.pdb"

#: The residue AlphaFold ships with a torn imidazole ring in dnmt3a. Its CE1-ND1 and CD2-NE2
#: bonds measure 2.140 A against a 1.342 A reference -- 169.7 standard deviations out. Nothing
#: DODO does creates or repairs it; it is the natural test case for inherited geometry.
BROKEN_INPUT_RESIDUE = "A:HIS613"


class TestInheritedFindings:
    def test_input_defect_is_present_in_the_output_and_identified_as_inherited(self) -> None:
        from dodo.construct.pipeline import rebuild

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            report = rebuild(DNMT3A, seed=0, backbone=False)
        result = validate_structure(report.models[0])

        assert result.bonds is not None
        assert result.bonds.violations, "expected the input's HIS613 defect to survive"
        # Every one of them is on geometry DODO did not build.
        assert result.n_inherited_bond_violations == len(result.bonds.violations)
        assert not result.bonds.of_provenance("rebuilt")
        assert all(BROKEN_INPUT_RESIDUE in v.residue_labels for v in result.bonds.violations), [
            v.residue_labels for v in result.bonds.violations
        ]
        # And the summary says so, rather than reading as DODO's fault.
        assert "inherited from the input" in result.summary()

    def test_the_defect_really_is_in_the_input_at_the_same_distance(self) -> None:
        """Guards the premise. If this drifts, the test above is measuring something else."""
        from dodo.construct.pipeline import rebuild

        original = read_structure(DNMT3A)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            rebuilt = rebuild(DNMT3A, seed=0).models[0]

        def ring_bond(structure: Structure) -> float:
            names = np.asarray(structure.atom_name).astype(str)
            residues = np.asarray(structure.residue_index)
            wanted = {}
            for index in range(structure.n_atoms):
                if structure.residue_label(int(residues[index])) != BROKEN_INPUT_RESIDUE:
                    continue
                if names[index] in ("CE1", "ND1"):
                    wanted[names[index]] = structure.xyz[index]
            assert set(wanted) == {"CE1", "ND1"}
            return float(np.linalg.norm(wanted["CE1"] - wanted["ND1"]))

        before, after = ring_bond(original), ring_bond(rebuilt)
        assert before > 2.0, f"expected a broken ring in the input, measured {before:.3f} A"
        # Rigid-body motion preserves internal geometry, so it must come through unchanged.
        assert abs(after - before) < 1e-3, f"input {before:.4f} A vs output {after:.4f} A"

    def test_a_plain_deposited_file_reports_nothing_as_inherited(self) -> None:
        """Saying "DODO did not build this" is vacuous for a file DODO never touched.

        Saying it anyway would be noise on every structure a user validates, so the inference
        is gated on the structure showing CA-only residues -- DODO's signature.
        """
        result = validate_structure(read_structure(DNMT3A))
        assert result.bonds is not None
        assert result.bonds.violations, "the fixture is expected to have its own defect"
        assert result.n_inherited_bond_violations == 0
        assert "inherited" not in result.summary()

    def test_provenance_survives_a_write_read_cycle_without_a_backbone(
        self, tmp_path: Path
    ) -> None:
        """A PDB file carries no region metadata, so exact provenance is gone after writing.

        It is still recoverable as an inference rather than a guess, from the structural signature
        DODO leaves: a residue with fewer atoms than its own type requires is one DODO built. With
        ``backbone=False`` every rebuilt residue is CA-only, so every finding here is on geometry
        DODO did not build. This is the path ``dodo validate`` takes, and it is the one that used to
        blame DODO for its input.
        """
        from dodo.construct.pipeline import rebuild

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            report = rebuild(DNMT3A, seed=0, backbone=False)
        path = tmp_path / "out.pdb"
        write_pdb(report.models[0], path)

        from_file = validate_structure(read_structure(path))
        assert from_file.bonds is not None
        assert from_file.bonds.n_ca_only_residues > 0, "the CA-only signature must be present"
        # Metadata is gone, so nothing is labelled exactly...
        assert not from_file.bonds.of_provenance("input")
        # ...and the inference still attributes every finding correctly.
        assert from_file.n_inherited_bond_violations == len(from_file.bonds.violations)

    def test_provenance_survives_a_write_read_cycle_with_the_default_backbone(
        self, tmp_path: Path
    ) -> None:
        """The same inference on DEFAULT output, which carries a backbone rather than bare CAs.

        This is the case the CA-only rule silently got wrong. It keyed on "every violation that is
        not a CA-CA bond", which was sound only while DODO's sole contribution *was* the CA-CA bond;
        once the backbone shipped on by default there were no CA-only residues left, the signature
        check failed, and ``dodo validate`` reported AlphaFold's own HIS613 ring against DODO on
        DODO's own output. Measured on this fixture: 7 findings, of which 3 are the input's and 4
        are seams.

        The seams are deliberately NOT counted as inherited. They touch a residue DODO built, so
        they are DODO's compromise to own and report -- not something blamed on the input.
        """
        from dodo.construct.pipeline import rebuild

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            report = rebuild(DNMT3A, seed=0, backbone=True)
        path = tmp_path / "out.pdb"
        write_pdb(report.models[0], path)

        from_file = validate_structure(read_structure(path))
        assert from_file.bonds is not None
        assert from_file.bonds.n_ca_only_residues == 0, "default output has no CA-only residues"
        assert from_file.bonds.incomplete_residues, "the backbone-only signature must be present"
        assert not from_file.bonds.of_provenance("input")

        inherited = from_file.n_inherited_bond_violations
        assert inherited > 0, "the input's own defects must still be attributed to the input"
        # Every finding it calls inherited is one that touches no residue DODO built.
        built = from_file.bonds.incomplete_residues
        for violation in from_file.bonds.violations:
            touches_dodo = bool(built.intersection(violation.residue_indices))
            assert (BROKEN_INPUT_RESIDUE in violation.residue_labels) != touches_dodo
        assert inherited == sum(
            1 for v in from_file.bonds.violations if BROKEN_INPUT_RESIDUE in v.residue_labels
        )
        assert "inherited from the input" in from_file.summary()


class TestTheImpossibleCheckCannotBeDisabled:
    def _coincident_pair(self) -> Structure:
        """Two alpha carbons at exactly the same point, inside every normal exclusion."""
        n = 4
        xyz = np.array([[0.0, 0.0, 0.0], [3.81, 0.0, 0.0], [3.81, 0.0, 0.0], [7.62, 0.0, 0.0]])
        return Structure.from_atom_records(
            xyz=xyz,
            atom_name=["CA"] * n,
            element=["C"] * n,
            residue_name=["ALA"] * n,
            residue_number=list(range(1, n + 1)),
            chain_id=["A"] * n,
        )

    @pytest.mark.parametrize(
        ("check_bonds", "check_clashes"),
        [(True, True), (True, False), (False, True), (False, False)],
    )
    def test_reported_whatever_else_is_switched_off(
        self, *, check_bonds: bool, check_clashes: bool
    ) -> None:
        result = validate_structure(
            self._coincident_pair(), check_bonds=check_bonds, check_clashes=check_clashes
        )
        assert result.impossible, "a 0.000 A pair must be reported with every check disabled"
        assert not result.ok
        assert "IMPOSSIBLE" in result.summary()
        assert any(pair.coincident for pair in result.impossible)

    def test_a_sound_structure_reports_nothing(self) -> None:
        result = validate_structure(read_structure(DNMT3A), check_bonds=False, check_clashes=False)
        assert not result.impossible
        assert result.ok


# ---------------------------------------------------------------------------
# Regressions from the December 2026 review
# ---------------------------------------------------------------------------


def _with_defects(structure: Structure) -> Structure:
    """Copy a structure and give it an impossible pair and a torn bond, both on side chains.

    Both are deliberately on side-chain atoms. The PDB writer only declares backbone bonds in
    CONECT, so nothing about these defects is visible to the CONECT check -- which measures
    every frame of a file and so would otherwise catch them by accident.
    """
    broken = structure.copy()
    first = int(broken.residue_atom_offsets[300]) + 5
    second = int(broken.residue_atom_offsets[420]) + 5
    third = int(broken.residue_atom_offsets[500]) + 5
    for atom in (first, second, third):
        assert str(broken.atom_name[atom]) not in ("N", "CA", "C", "O")
    broken.xyz[first] = broken.xyz[second]
    broken.xyz[third] += 40.0
    return broken


@pytest.fixture(scope="module")
def clean_model() -> Structure:
    """arf19: a fixture with no bond, clash or impossible finding of its own."""
    return read_structure(FIXTURES / "arf19.pdb")


class TestEveryModelIsValidated:
    """A file is valid only if every model in it is.

    ``read_structure`` returns the first model of a multi-model file, so validating what it
    returns says nothing about the others: a file whose second model had thirty atoms on one
    point was reported ``valid`` with exit status 0.
    """

    @pytest.mark.parametrize("suffix", [".pdb", ".cif"])
    @pytest.mark.parametrize("broken_position", [1, 2])
    def test_a_defect_in_a_later_model_fails_the_file(
        self, tmp_path: Path, clean_model: Structure, suffix: str, broken_position: int
    ) -> None:
        from dodo.io import write_structure
        from dodo.validate import validate_models

        frames = [clean_model, clean_model.copy(), clean_model.copy()]
        frames[broken_position] = _with_defects(clean_model)
        path = tmp_path / f"ensemble{suffix}"
        write_structure(frames, path)

        report = validate_models(path)

        assert report.n_models == 3
        assert report.model_numbers == (1, 2, 3)
        assert not report.ok
        assert report.failing_models == (broken_position + 1,)
        for position, model in enumerate(report.models):
            assert model.ok == (position != broken_position)
        bad = report.models[broken_position]
        assert bad.n_impossible == 1
        assert bad.bonds is not None and not bad.bonds.ok
        assert bad.clashes is not None and not bad.clashes.ok

    def test_the_trap_this_replaces(self, tmp_path: Path, clean_model: Structure) -> None:
        """The premise: the single-structure path really does pass that same file."""
        from dodo.validate import validate_models

        path = tmp_path / "ensemble.pdb"
        write_pdb([clean_model, _with_defects(clean_model)], path)

        assert validate_structure(read_structure(path), path=path).ok
        assert not validate_models(path).ok

    def test_a_clean_ensemble_is_valid_and_says_how_many_models(
        self, tmp_path: Path, clean_model: Structure
    ) -> None:
        from dodo.validate import validate_models

        path = tmp_path / "ensemble.pdb"
        write_pdb([clean_model, clean_model.copy(), clean_model.copy()], path)

        report = validate_models(path)

        assert report.ok
        assert report.failing_models == ()
        assert report.source == str(path)
        assert report.summary().startswith("valid: all 3 models passed")

    def test_the_description_names_each_model(self, tmp_path: Path, clean_model: Structure) -> None:
        from dodo.validate import validate_models

        path = tmp_path / "ensemble.pdb"
        write_pdb([clean_model, _with_defects(clean_model), clean_model.copy()], path)

        report = validate_models(path)
        described = report.describe()

        assert report.summary().startswith("INVALID: 1 of 3 models failed (model 2)")
        assert "model 1: valid" in described
        assert "model 2: INVALID: 1 IMPOSSIBLE" in described
        assert "model 3: valid" in described
        # The failing model's findings are listed under it; the passing ones get one line.
        assert "  Physically impossible separations" in described

    def test_a_single_model_file_reads_exactly_as_it_always_did(
        self, tmp_path: Path, clean_model: Structure
    ) -> None:
        from dodo.validate import validate_models

        path = tmp_path / "one.pdb"
        write_pdb(_with_defects(clean_model), path)

        old_style = validate_structure(read_structure(path), path=path)
        report = validate_models(path)

        assert report.n_models == 1
        assert report.summary() == old_style.summary()
        assert report.describe() == old_style.describe()
        assert report.describe(3) == old_style.describe(3)
        assert report.ok == old_style.ok
        assert report.n_inherited_bond_violations == old_style.n_inherited_bond_violations

    def test_conect_is_checked_for_a_gzipped_pdb(
        self, tmp_path: Path, clean_model: Structure
    ) -> None:
        """Deciding by file name skipped the CONECT check for ``.pdb.gz`` without saying so."""
        import gzip

        from dodo.validate import validate_models

        plain = tmp_path / "one.pdb"
        write_pdb(clean_model, plain)
        zipped = tmp_path / "one.pdb.gz"
        zipped.write_bytes(gzip.compress(plain.read_bytes()))

        report = validate_models(zipped)

        assert report.conect is not None
        assert report.conect.n_bonds > 0
        assert report.ok

    def test_conect_is_not_attempted_on_mmcif(self, tmp_path: Path, clean_model: Structure) -> None:
        from dodo.io import write_cif
        from dodo.validate import validate_models

        path = tmp_path / "one.cif"
        write_cif(clean_model, path)

        report = validate_models(path)

        assert report.conect is None
        assert report.ok
        # Skipped is not the same as passed, so it is said rather than left to be inferred
        # from a missing "0 CONECT".
        assert any("mmCIF" in note and "no CONECT" in note for note in report.notes)
        assert "note: one.cif is mmCIF" in report.describe()
        # And a one-model mmCIF still reads exactly as the single-structure path reads it.
        assert report.describe() == validate_structure(read_structure(path), path=path).describe()

    def test_models_that_do_not_share_a_topology_are_still_all_validated(
        self, tmp_path: Path, clean_model: Structure
    ) -> None:
        """An ensemble reader refuses such a file; a validator must not skip it for that."""
        from dodo.io import structure_to_pdb_lines
        from dodo.validate import validate_models

        other = read_structure(DNMT3A)
        lines = ["MODEL        1"]
        lines += [x for x in structure_to_pdb_lines(clean_model) if x.startswith(("ATOM", "TER"))]
        lines += ["ENDMDL", "MODEL        2"]
        lines += [x for x in structure_to_pdb_lines(other) if x.startswith(("ATOM", "TER"))]
        lines += ["ENDMDL", "END"]
        path = tmp_path / "mixed.pdb"
        path.write_text("\n".join(lines) + "\n")

        report = validate_models(path)

        assert report.n_models == 2
        assert report.models[0].ok
        # dnmt3a carries AlphaFold's own torn HIS613 ring, so model 2 must be found invalid.
        assert report.failing_models == (2,)
        assert report.models[1].bonds is not None
        assert any(
            BROKEN_INPUT_RESIDUE in v.residue_labels for v in report.models[1].bonds.violations
        )

    def test_a_sequence_of_structures_keeps_its_provenance(self) -> None:
        """Models handed over in process are validated as they are, regions and all."""
        from dodo.construct.pipeline import rebuild
        from dodo.validate import validate_models

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            models = rebuild(DNMT3A, seed=0, n_models=2).models
        assert len(models) == 2

        report = validate_models(models)

        assert report.n_models == 2
        assert report.model_numbers == (1, 2)
        assert report.source is None
        assert report.conect is None
        for model in report.models:
            assert model.bonds is not None and model.bonds.provenance_known
        assert report.n_inherited_bond_violations == sum(
            m.n_inherited_bond_violations for m in report.models
        )

    def test_one_structure_is_a_sequence_of_one(self, clean_model: Structure) -> None:
        from dodo.validate import validate_models

        report = validate_models(clean_model)
        assert report.n_models == 1
        assert report.describe() == validate_structure(clean_model).describe()

    def test_a_broken_model_in_a_sequence_fails_it(self, clean_model: Structure) -> None:
        from dodo.validate import validate_models

        report = validate_models([clean_model, _with_defects(clean_model)])
        assert not report.ok
        assert report.failing_models == (2,)
        with pytest.raises(Exception, match="1 of 2 models failed"):
            report.raise_if_invalid()

    def test_checks_can_be_switched_off_for_every_model(self, clean_model: Structure) -> None:
        from dodo.validate import validate_models

        report = validate_models(
            [clean_model, _with_defects(clean_model)], check_bonds=False, check_clashes=False
        )
        assert all(m.bonds is None and m.clashes is None for m in report.models)
        # The impossible check is not one of the things that can be switched off.
        assert report.failing_models == (2,)

    def test_unusable_arguments_are_rejected(self, tmp_path: Path, clean_model: Structure) -> None:
        from dodo.exceptions import InvalidParameterError, StructureFileError
        from dodo.validate import validate_models

        path = tmp_path / "one.pdb"
        write_pdb(clean_model, path)
        with pytest.raises(InvalidParameterError, match="no structures"):
            validate_models([])
        with pytest.raises(InvalidParameterError, match="got int"):
            validate_models([clean_model, 3])  # type: ignore[list-item]
        with pytest.raises(InvalidParameterError, match="already a file"):
            validate_models(path, path=path)
        with pytest.raises(StructureFileError):
            validate_models(tmp_path / "does_not_exist.pdb")

    def test_a_negative_limit_is_rejected(self, clean_model: Structure) -> None:
        from dodo.exceptions import InvalidParameterError
        from dodo.validate import validate_models

        report = validate_models([clean_model, _with_defects(clean_model)])
        with pytest.raises(InvalidParameterError, match="max_per_check"):
            report.describe(-1)
        with pytest.raises(InvalidParameterError, match="max_per_check"):
            report.models[1].describe(-1)


def _gly_gly_ala_region(peptide: float) -> Structure:
    """GLY-GLY-ALA with bare backbones, the first peptide bond set to ``peptide`` Angstroms.

    Laid out along x with exact reference bond lengths otherwise. The alanine has no CB, which
    is what a residue DODO built looks like; the glycines are complete with a bare backbone.
    """
    from dodo.validate.reference import PEPTIDE_BOND_LENGTH, RESIDUE_BONDS

    n_ca = RESIDUE_BONDS["GLY"][("CA", "N")][0]
    ca_c = RESIDUE_BONDS["GLY"][("C", "CA")][0]
    c_o = RESIDUE_BONDS["GLY"][("C", "O")][0]
    xyz, names, elements, residue_names, numbers = [], [], [], [], []
    x = 0.0
    for index, (name, bond_in) in enumerate(
        (("GLY", 0.0), ("GLY", peptide), ("ALA", PEPTIDE_BOND_LENGTH))
    ):
        x += bond_in
        nitrogen = x
        alpha = nitrogen + n_ca
        carbon = alpha + ca_c
        for atom, element, position in (
            ("N", "N", [nitrogen, 0.0, 0.0]),
            ("CA", "C", [alpha, 0.0, 0.0]),
            ("C", "C", [carbon, 0.0, 0.0]),
            ("O", "O", [carbon + 0.5 * c_o, 0.8660254 * c_o, 0.0]),
        ):
            xyz.append(position)
            names.append(atom)
            elements.append(element)
            residue_names.append(name)
            numbers.append(index + 1)
        x = carbon
    return Structure.from_atom_records(
        xyz=np.array(xyz),
        atom_name=names,
        element=elements,
        residue_name=residue_names,
        residue_number=numbers,
        chain_id=["A"] * len(names),
    )


class TestInheritedMeansInherited:
    """A defect DODO built must never be reported as inherited from the input.

    The count fell back to an inference whenever no finding happened to be labelled ``input``,
    even with exact provenance in hand -- and the inference cannot see a glycine, which is
    complete with a bare backbone whether DODO built it or not. A peptide bond DODO left at
    1.68 A between two rebuilt glycines read "2 bond (2 inherited from the input)".
    """

    def test_a_defect_in_rebuilt_glycines_is_not_inherited_when_provenance_is_known(self) -> None:
        from dodo.structure import Domain, DomainKind, Span

        structure = _gly_gly_ala_region(peptide=1.68)
        structure.chains[0].domains = [
            Domain(structure, Span(0, 3), DomainKind.IDR, rebuilt=True, placed=True)
        ]

        result = validate_structure(structure, check_clashes=False)

        assert result.bonds is not None
        assert result.bonds.provenance_known
        assert [v.provenance for v in result.bonds.violations] == ["rebuilt"]
        assert result.bonds.violations[0].residue_labels == ("A:GLY1", "A:GLY2")
        # The premise that made the old code go wrong: an incomplete residue is present, and
        # the finding touches none.
        assert result.bonds.incomplete_residues == frozenset({2})
        assert result.n_inherited_bond_violations == 0
        assert "inherited" not in result.summary()

    def test_the_same_defect_in_a_folded_domain_is_inherited(self) -> None:
        """Provenance cuts both ways: on geometry DODO only moved, the finding IS the input's."""
        from dodo.structure import Domain, DomainKind, Span

        structure = _gly_gly_ala_region(peptide=1.68)
        structure.chains[0].domains = [
            Domain(structure, Span(0, 3), DomainKind.FOLDED, placed=True)
        ]

        result = validate_structure(structure, check_clashes=False)

        assert result.bonds is not None
        assert [v.provenance for v in result.bonds.violations] == ["input"]
        assert result.n_inherited_bond_violations == 1
        assert "1 bond (1 inherited from the input)" in result.summary()

    def test_the_file_inference_does_not_call_a_built_glycine_inherited(self) -> None:
        """With no provenance at all, as from a file, a built glycine is still not blamed.

        The glycines sit beside a backbone-only alanine, so they are taken as built and the
        finding is not called inherited.
        """
        result = validate_structure(_gly_gly_ala_region(peptide=1.68), check_clashes=False)

        assert result.bonds is not None
        assert not result.bonds.provenance_known
        assert len(result.bonds.violations) == 1
        assert result.n_inherited_bond_violations == 0

    def test_a_clean_region_reports_nothing(self) -> None:
        from dodo.validate.reference import PEPTIDE_BOND_LENGTH

        result = validate_structure(_gly_gly_ala_region(PEPTIDE_BOND_LENGTH), check_clashes=False)
        assert result.bonds is not None and result.bonds.ok
        assert result.n_inherited_bond_violations == 0


def _pile_up(n_coincident: int, n_total: int = 400) -> Structure:
    """Build a CA trace on a line with its first ``n_coincident`` atoms moved onto one point."""
    xyz = np.zeros((n_total, 3))
    xyz[:, 0] = 3.81 * np.arange(n_total)
    xyz[:n_coincident] = [-50.0, 0.0, 0.0]
    return Structure.from_atom_records(
        xyz=xyz,
        atom_name=["CA"] * n_total,
        element=["C"] * n_total,
        residue_name=["ALA"] * n_total,
        residue_number=list(range(1, n_total + 1)),
        chain_id=["A"] * n_total,
    )


class TestImpossiblePairsAreCountedExactlyAndListedBoundedly:
    """The count is always exact; only the list of described pairs is capped.

    Every offending pair used to become a Python object with a formatted sentence, and k atoms
    on one point are k(k-1)/2 pairs: 1,600 of them cost 1.6 GB, and a fully collapsed 8,467-atom
    structure reached 45 GB before it was stopped.
    """

    def test_below_the_cap_every_pair_is_listed(self) -> None:
        from dodo.validate import find_impossible_pairs

        pairs = find_impossible_pairs(_pile_up(40))

        assert pairs.n_total == len(pairs) == 40 * 39 // 2
        assert pairs.n_coincident == 780
        assert not pairs.truncated
        assert {p.atom_indices for p in pairs} == {
            (a, b) for a in range(40) for b in range(a + 1, 40)
        }

    def test_above_the_cap_the_count_stays_exact(self) -> None:
        from dodo.validate import find_impossible_pairs
        from dodo.validate.impossible import DEFAULT_MAX_PAIRS

        k = 300
        assert k * (k - 1) // 2 > DEFAULT_MAX_PAIRS, "the fixture must exceed the default cap"

        pairs = find_impossible_pairs(_pile_up(k))

        assert pairs.n_total == k * (k - 1) // 2 == 44_850
        assert pairs.n_coincident == 44_850
        assert pairs.truncated
        assert 0 < len(pairs) <= DEFAULT_MAX_PAIRS
        # Every atom in the pile is still named at least once.
        assert {index for p in pairs for index in p.atom_indices} == set(range(k))

    def test_an_explicit_cap_keeps_the_closest_pairs(self) -> None:
        from dodo.validate import find_impossible_pairs

        fixture = read_structure(FIXTURES / "testing_translation.pdb")
        everything = find_impossible_pairs(fixture, max_pairs=None)
        capped = find_impossible_pairs(fixture, max_pairs=5)

        assert everything.n_total == len(everything) == 69
        assert capped.n_total == 69 and len(capped) == 5 and capped.truncated
        assert capped.n_coincident == everything.n_coincident == 3
        separations = [p.separation for p in everything]
        assert separations == sorted(separations)
        # With no pile-up the five described are exactly the five closest, in the same order.
        assert [p.atom_indices for p in capped] == [p.atom_indices for p in everything[:5]]

    def test_a_pile_up_is_recognised_and_a_real_structure_is_not_mistaken_for_one(self) -> None:
        """The cheap certificate that decides whether the pairs may simply be listed."""
        from dodo.validate.impossible import _MAX_CELL_OCCUPANCY, _is_free_of_pile_ups

        for name in ("dnmt3a.pdb", "6kn7.pdb", "testing_translation.pdb"):
            assert _is_free_of_pile_ups(read_structure(FIXTURES / name).xyz, 1.0), name
        assert _is_free_of_pile_ups(_pile_up(_MAX_CELL_OCCUPANCY).xyz, 1.0)
        assert not _is_free_of_pile_ups(_pile_up(_MAX_CELL_OCCUPANCY + 1).xyz, 1.0)

    def test_coordinates_too_spread_to_index_fall_back_to_the_exact_count(self) -> None:
        """Atoms 1e7 A apart on every axis: no single-integer cell index, same answer."""
        from dodo.validate import find_impossible_pairs
        from dodo.validate.impossible import _is_free_of_pile_ups

        structure = _pile_up(3, n_total=6)
        structure.xyz[3] = [1e7, 1e7, 1e7]
        structure.xyz[4] = [-1e7, -1e7, -1e7]
        assert not _is_free_of_pile_ups(structure.xyz, 1.0)
        pairs = find_impossible_pairs(structure)
        assert pairs.n_total == len(pairs) == 3

    def test_no_limit_lists_everything(self) -> None:
        from dodo.validate import find_impossible_pairs

        pairs = find_impossible_pairs(_pile_up(160), max_pairs=None)
        assert len(pairs) == pairs.n_total == 160 * 159 // 2

    def test_the_report_counts_the_real_number_not_the_listed_one(self) -> None:
        k = 300
        result = validate_structure(_pile_up(k), check_bonds=False, check_clashes=False)

        assert result.n_impossible == 44_850
        assert result.n_coincident == 44_850
        assert not result.ok
        assert result.summary() == "INVALID: 44850 IMPOSSIBLE (44850 coincident)"
        described = result.describe(max_per_check=3)
        assert f"... and {44_850 - 3} more" in described

    def test_a_cap_of_zero_still_fails_the_structure(self) -> None:
        """``ok`` is decided by the count, so it cannot be talked round by an empty list."""
        from dodo.validate import StructureReport, find_impossible_pairs

        pairs = find_impossible_pairs(_pile_up(10), max_pairs=0)
        assert len(pairs) == 0 and pairs.n_total == 45
        assert not StructureReport(impossible=pairs).ok

    def test_memory_does_not_grow_with_the_number_of_pairs(self) -> None:
        """1,600 atoms on one point: 1,279,200 pairs. It took 1.6 GB; it must take megabytes."""
        import tracemalloc

        from dodo.validate import find_impossible_pairs

        structure = _pile_up(1600, n_total=1700)
        tracemalloc.start()
        try:
            pairs = find_impossible_pairs(structure)
            _, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()

        assert pairs.n_total == 1600 * 1599 // 2 == 1_279_200
        assert peak < 64 * 1024 * 1024, f"peak {peak / 1e6:.0f} MB for 1,279,200 pairs"

    def test_a_negative_cap_is_rejected(self) -> None:
        from dodo.exceptions import InvalidParameterError
        from dodo.validate import find_impossible_pairs

        with pytest.raises(InvalidParameterError, match="max_pairs"):
            find_impossible_pairs(_pile_up(4), max_pairs=-1)

    def test_the_totals_survive_pickling(self) -> None:
        import pickle

        from dodo.validate import find_impossible_pairs

        pairs = find_impossible_pairs(_pile_up(300))
        restored = pickle.loads(pickle.dumps(pairs))
        assert type(restored) is type(pairs)
        assert (restored.n_total, restored.n_coincident, len(restored)) == (
            pairs.n_total,
            pairs.n_coincident,
            len(pairs),
        )

    def test_a_sound_structure_is_an_empty_result_with_zero_totals(self) -> None:
        from dodo.validate import find_impossible_pairs

        pairs = find_impossible_pairs(read_structure(DNMT3A))
        assert len(pairs) == 0 and pairs.n_total == 0 and pairs.n_coincident == 0
        assert not pairs.truncated


# ---------------------------------------------------------------------------
# Clashes the input already had
# ---------------------------------------------------------------------------

#: Two side-chain carbons in dnmt3a's C-terminal folded domain, 28 residues apart in sequence
#: and 3.617 A apart in the AlphaFold model. Pushing the first to 2.2 A from the second gives
#: the input exactly one clash, deep inside a domain DODO moves but never rebuilds.
CLASH_IN_FOLDED_DOMAIN = (("A:LEU547", "CD1"), ("A:ALA575", "CB"))


def _atom(structure: Structure, label: str, name: str) -> int:
    for index in np.flatnonzero(np.asarray(structure.atom_name) == name):
        if structure.residue_label(int(structure.residue_index[index])) == label:
            return int(index)
    raise AssertionError(f"{label} has no atom {name}")


def _is_the_injected_clash(violation: object) -> bool:
    (label_a, name_a), (label_b, name_b) = CLASH_IN_FOLDED_DOMAIN
    return (
        violation.label_a,  # type: ignore[attr-defined]
        violation.atom_name_a,  # type: ignore[attr-defined]
        violation.label_b,  # type: ignore[attr-defined]
        violation.atom_name_b,  # type: ignore[attr-defined]
    ) == (label_a, name_a, label_b, name_b)


@pytest.fixture(scope="module")
def dnmt3a_with_a_clash() -> Structure:
    """Dnmt3a as AlphaFold predicted it, with one clash put into a folded domain."""
    structure = read_structure(DNMT3A)
    (label_a, name_a), (label_b, name_b) = CLASH_IN_FOLDED_DOMAIN
    moving, fixed = _atom(structure, label_a, name_a), _atom(structure, label_b, name_b)
    apart = structure.xyz[moving] - structure.xyz[fixed]
    assert np.linalg.norm(apart) == pytest.approx(3.617, abs=1e-3), "the pair this file documents"
    structure.xyz[moving] = structure.xyz[fixed] + 2.2 * apart / np.linalg.norm(apart)
    return structure


@pytest.fixture(scope="module")
def rebuilt_with_a_clash(dnmt3a_with_a_clash: Structure) -> Structure:
    from dodo.construct.pipeline import rebuild

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model: Structure = rebuild(dnmt3a_with_a_clash.copy(), seed=0).models[0]
    return model


class TestInheritedClashes:
    """A clash that was in the input is reported as the input's, in process and from a file.

    Before this, ``summary()`` printed a bare "N clash" for DODO's own output whoever the
    clashes belonged to, and a finding carried no provenance at all.
    """

    def test_the_input_has_exactly_the_one_clash(self, dnmt3a_with_a_clash: Structure) -> None:
        """Guards the premise: one finding, and it is the one that was put there."""
        from dodo.validate import validate_clashes

        report = validate_clashes(dnmt3a_with_a_clash)
        assert len(report.violations) == 1, report.describe()
        assert _is_the_injected_clash(report.violations[0])
        assert report.violations[0].separation == pytest.approx(2.2)

    def test_in_process_it_is_attributed_exactly(self, rebuilt_with_a_clash: Structure) -> None:
        result = validate_structure(rebuilt_with_a_clash)

        assert result.clashes is not None and result.clashes.provenance_known
        injected = [v for v in result.clashes.violations if _is_the_injected_clash(v)]
        assert len(injected) == 1, result.clashes.describe()
        # Rigid-body motion: the same 2.2 A the input had.
        assert injected[0].separation == pytest.approx(2.2, abs=1e-3)
        assert injected[0].provenance == "input"
        assert result.clashes.of_provenance("input") == tuple(injected)
        assert result.n_inherited_clash_violations == 1
        assert (
            f"{result.clashes.n_violations} clash (1 inherited from the input)" in result.summary()
        )

    def test_from_the_written_file_it_is_inferred(
        self, tmp_path: Path, rebuilt_with_a_clash: Structure
    ) -> None:
        """A file has no record of what was rebuilt, so the label is gone and the count is not."""
        from dodo.validate import validate_models

        path = tmp_path / "out.pdb"
        write_pdb(rebuilt_with_a_clash, path)
        from_file = validate_structure(read_structure(path))

        assert from_file.clashes is not None and not from_file.clashes.provenance_known
        injected = [v for v in from_file.clashes.violations if _is_the_injected_clash(v)]
        assert len(injected) == 1
        assert injected[0].provenance == "unknown"
        assert from_file.clashes.n_inherited == 0, (
            "nothing is labelled, so nothing is counted there"
        )
        assert from_file.bonds is not None and from_file.bonds.incomplete_residues
        assert from_file.n_inherited_clash_violations == 1
        expected = f"{from_file.clashes.n_violations} clash (1 inherited from the input)"
        assert expected in from_file.summary()
        # And through the entry point the command line should be using.
        assert expected in validate_models(path).summary()

    def test_a_clash_dodo_made_is_not_passed_off_as_inherited(
        self, tmp_path: Path, rebuilt_with_a_clash: Structure
    ) -> None:
        """Push an atom of a rebuilt residue into the folded domain: that one is DODO's.

        The count of inherited clashes must not move, in process or from the file.
        """
        from dodo.validate._common import GENERATED_CODE, residue_provenance

        model = rebuilt_with_a_clash.copy()
        codes = residue_provenance(model)
        built = next(
            int(i)
            for i in np.flatnonzero(codes == GENERATED_CODE)
            if str(model.residue_name[i]) != "GLY"
        )
        target = _atom(model, "A:ALA575", "CB")
        oxygen = _atom(model, model.residue_label(built), "O")
        model.xyz[oxygen] = model.xyz[target] + np.array([0.0, 0.0, 2.0])

        result = validate_structure(model)
        assert result.clashes is not None
        made = [v for v in result.clashes.violations if built in (v.residue_a, v.residue_b)]
        assert made, "the test's own clash must be found"
        assert {v.provenance for v in made} == {"rebuilt"}
        assert result.n_inherited_clash_violations == 1
        assert result.clashes.n_violations > 1

        path = tmp_path / "out.pdb"
        write_pdb(model, path)
        from_file = validate_structure(read_structure(path))
        assert from_file.clashes is not None
        assert from_file.clashes.n_violations == result.clashes.n_violations
        assert from_file.n_inherited_clash_violations == 1

    def test_an_untouched_file_reports_nothing_as_inherited(
        self, dnmt3a_with_a_clash: Structure
    ) -> None:
        """No sign of DODO in the structure, so "DODO did not make this" is not worth saying."""
        result = validate_structure(dnmt3a_with_a_clash)
        assert result.clashes is not None and result.clashes.n_violations == 1
        assert result.n_inherited_clash_violations == 0
        assert _clash_part(result.summary()) == "1 clash"

    def test_models_are_added_up(self, rebuilt_with_a_clash: Structure) -> None:
        from dodo.validate import validate_models

        report = validate_models([rebuilt_with_a_clash, rebuilt_with_a_clash])
        assert report.n_inherited_clash_violations == 2
        total = sum(m.clashes.n_violations for m in report.models if m.clashes is not None)
        assert f"{total} clash (2 inherited from the input)" in report.summary()


def _alanines(
    with_side_chain: Sequence[bool], *, chain: str = "A", origin: Sequence[float] = (0.0, 0.0, 0.0)
) -> dict[str, list]:
    """Lay out a straight run of alanines with reference bond lengths, as atom records.

    One without its CB is what a residue DODO built looks like in a file.
    """
    from dodo.validate.reference import PEPTIDE_BOND_LENGTH, RESIDUE_BONDS

    table = RESIDUE_BONDS["ALA"]
    n_ca, ca_c = table[("CA", "N")][0], table[("C", "CA")][0]
    c_o, ca_cb = table[("C", "O")][0], table[("CA", "CB")][0]
    records: dict[str, list] = {
        "xyz": [], "atom_name": [], "element": [], "residue_name": [],
        "residue_number": [], "chain_id": [],
    }  # fmt: skip
    x0, y0, z0 = origin
    x = x0
    for number, side_chain in enumerate(with_side_chain, start=1):
        nitrogen, alpha = x, x + n_ca
        carbon = alpha + ca_c
        atoms = [
            ("N", "N", [nitrogen, y0, z0]),
            ("CA", "C", [alpha, y0, z0]),
            ("C", "C", [carbon, y0, z0]),
            ("O", "O", [carbon + 0.5 * c_o, y0 + 0.8660254 * c_o, z0]),
        ]
        if side_chain:
            atoms.append(("CB", "C", [alpha, y0 - ca_cb, z0]))
        for name, element, position in atoms:
            records["xyz"].append(position)
            records["atom_name"].append(name)
            records["element"].append(element)
            records["residue_name"].append("ALA")
            records["residue_number"].append(number)
            records["chain_id"].append(chain)
        x = carbon + PEPTIDE_BOND_LENGTH
    return records


def _structure(*runs: dict[str, list]) -> Structure:
    merged: dict[str, list] = {key: [] for key in runs[0]}
    for run in runs:
        for key, values in run.items():
            merged[key].extend(values)
    return Structure.from_atom_records(
        xyz=np.array(merged["xyz"], dtype=float),
        atom_name=merged["atom_name"],
        element=merged["element"],
        residue_name=merged["residue_name"],
        residue_number=merged["residue_number"],
        chain_id=merged["chain_id"],
    )


def _clash_part(summary: str) -> str:
    """Return the part of a report summary that is about clashes, e.g. ``"2 clash"``."""
    parts = [part for part in summary.split(": ", 1)[1].split(", ") if " clash" in part]
    assert len(parts) == 1, summary
    return parts[0]


def _press_together(structure: Structure, moving: tuple[int, str], onto: tuple[int, str]) -> None:
    """Put one atom 2.0 A from another, off to the side so that nothing else is involved."""

    def index(residue: int, name: str) -> int:
        hits = np.flatnonzero(
            (np.asarray(structure.residue_index) == residue)
            & (np.asarray(structure.atom_name) == name)
        )
        return int(hits[0])

    structure.xyz[index(*moving)] = structure.xyz[index(*onto)] + np.array([0.0, 0.0, 2.0])


class TestTheFileInferenceForClashes:
    """With no provenance, "inherited" is claimed only where nothing DODO built intervenes.

    Stricter than the bond inference on purpose. A bad bond lies inside one residue or
    between two neighbours; a clash can be between any two residues, and if a rebuilt region
    separates them they may have been brought together by the rebuild.
    """

    def test_two_complete_residues_with_nothing_built_between_them(self) -> None:
        """Residues 1 and 3 clash; the built one is residue 5, beyond both."""
        structure = _structure(_alanines([True, True, True, True, False]))
        _press_together(structure, (2, "CB"), (0, "CB"))

        result = validate_structure(structure)
        assert result.bonds is not None and result.clashes is not None
        assert result.bonds.likely_built_residues == frozenset({4})
        between = [v for v in result.clashes.violations if (v.residue_a, v.residue_b) == (0, 2)]
        assert between, result.clashes.describe()
        n = result.clashes.n_violations
        assert result.n_inherited_clash_violations == n > 0
        assert _clash_part(result.summary()) == f"{n} clash ({n} inherited from the input)"

    def test_a_built_residue_between_them_withholds_the_claim(self) -> None:
        """The same clash with the built residue in the middle: residues 1 and 3 around 2."""
        structure = _structure(_alanines([True, False, True]))
        _press_together(structure, (2, "CB"), (0, "CB"))

        result = validate_structure(structure)
        assert result.bonds is not None and result.clashes is not None
        assert result.bonds.likely_built_residues == frozenset({1})
        assert [v for v in result.clashes.violations if (v.residue_a, v.residue_b) == (0, 2)]
        assert result.n_inherited_clash_violations == 0
        assert _clash_part(result.summary()) == f"{result.clashes.n_violations} clash"

    def test_a_clash_between_two_chains_is_never_inferred(self) -> None:
        """Chain A carries DODO's signature; chains B and C are complete and collide."""
        structure = _structure(
            _alanines([True, False]),
            _alanines([True, True, True], chain="B", origin=(0.0, 40.0, 0.0)),
            _alanines([True], chain="C", origin=(0.0, 80.0, 0.0)),
        )
        _press_together(structure, (4, "CB"), (2, "CB"))  # within chain B
        _press_together(structure, (5, "CB"), (3, "CB"))  # chain C onto chain B

        result = validate_structure(structure)
        assert result.clashes is not None
        within = [v for v in result.clashes.violations if v.chain_a == v.chain_b == 1]
        across = [v for v in result.clashes.violations if v.chain_a != v.chain_b]
        assert within and across
        assert len(within) + len(across) == result.clashes.n_violations
        assert result.n_inherited_clash_violations == len(within)

    def test_no_sign_of_dodo_means_no_claim(self) -> None:
        structure = _structure(_alanines([True, True, True]))
        _press_together(structure, (2, "CB"), (0, "CB"))

        result = validate_structure(structure)
        assert result.clashes is not None and result.clashes.n_violations > 0
        assert result.n_inherited_clash_violations == 0

    def test_without_the_bond_check_there_is_no_signature_to_go_on(self) -> None:
        structure = _structure(_alanines([True, True, True, True, False]))
        _press_together(structure, (2, "CB"), (0, "CB"))

        result = validate_structure(structure, check_bonds=False)
        assert result.clashes is not None and result.clashes.n_violations > 0
        assert result.n_inherited_clash_violations == 0

    def test_in_process_the_regions_decide_and_nothing_is_inferred(self) -> None:
        """One folded domain: inherited. Two: possibly DODO's placement, so not."""
        from dodo.structure import Domain, DomainKind, Span

        one = _structure(_alanines([True, True, True]))
        _press_together(one, (2, "CB"), (0, "CB"))
        one.chains[0].domains = [Domain(one, Span(0, 3), DomainKind.FOLDED, placed=True)]
        result = validate_structure(one)
        assert result.clashes is not None and result.clashes.provenance_known
        assert result.n_inherited_clash_violations == result.clashes.n_violations > 0

        two = _structure(_alanines([True, True, True]))
        _press_together(two, (2, "CB"), (0, "CB"))
        two.chains[0].domains = [
            Domain(two, Span(0, 1), DomainKind.FOLDED, placed=True),
            Domain(two, Span(1, 3), DomainKind.FOLDED, placed=True),
        ]
        result = validate_structure(two)
        assert result.clashes is not None
        crossing = [v for v in result.clashes.violations if (v.residue_a, v.residue_b) == (0, 2)]
        assert crossing and {v.provenance for v in crossing} == {"unknown"}
        assert result.n_inherited_clash_violations == len(result.clashes.of_provenance("input"))
        assert result.n_inherited_clash_violations < result.clashes.n_violations
