"""Tests for target dimension prediction.

This is the module whose absence made the first v2 attempt unable to do the thing DODO
exists for. It had no sparrow import anywhere, and substituted two *disagreeing* hardcoded
placeholders (``1.0 * n_residues`` in the IDR builder, ``1.4 * n_residues`` for folded-domain
spacing), so the builder was working against its own anchors.

The tests that matter most here are the length-independence ones. v1's modes were Angstroms
per residue, i.e. linear in N, while real IDRs scale as roughly N^0.55 -- so the whole point
of the rewrite is that a mode now means the same thing at every chain length.
"""

from __future__ import annotations

import gzip
import json
import math
import warnings
from pathlib import Path

import numpy as np
import pytest

from dodo.constants import BACKBONE_ANGLE_IDEAL, CA_CA_BOND_LENGTH, MODES, contour_length
from dodo.construct import dimensions
from dodo.construct.dimensions import (
    MIN_PREDICTED_LENGTH,
    DimensionTarget,
    albatross_available,
    albatross_short_sequence_threshold,
    predict_end_to_end,
    predict_radius_of_gyration,
    predict_scaling_exponent,
    target_dimensions,
)
from dodo.engines.walk import max_reach, min_reach
from dodo.exceptions import (
    DodoError,
    EngineError,
    InvalidParameterError,
    MissingDependencyError,
    UnsatisfiableTargetError,
)

#: A generic disordered composition: polar and charged, low hydrophobic.
IDR = "SGQNTEKDRSGQNTPKAE" * 8  # 144 residues

requires_albatross = pytest.mark.skipif(
    not albatross_available(), reason="sparrow/ALBATROSS is not installed"
)


class TestPredictEndToEnd:
    def test_analytical_path_needs_no_sparrow(self) -> None:
        value, source = predict_end_to_end(IDR, prefer_albatross=False)
        assert source == "analytical"
        assert value > 0

    def test_explicit_analytical_choice_does_not_warn(self) -> None:
        """Only an *unintentional* downgrade warns; asking for it is not a downgrade."""
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            predict_end_to_end(IDR, prefer_albatross=False)

    @requires_albatross
    def test_albatross_is_used_when_available(self) -> None:
        _, source = predict_end_to_end(IDR)
        assert source == "albatross"

    @requires_albatross
    def test_albatross_and_analytical_are_the_same_order(self) -> None:
        """A sanity bound on the fallback, not a tight agreement claim.

        Measured across six compositional classes the fallback runs 0.6-0.95x of the
        prediction for genuine IDR sequences, so a factor-of-two bound is the honest
        assertion. See the FLORY_RE_PREFACTOR docstring for the per-class numbers.
        """
        predicted, _ = predict_end_to_end(IDR)
        analytical, _ = predict_end_to_end(IDR, prefer_albatross=False)
        assert 0.5 < analytical / predicted < 2.0

    @requires_albatross
    @pytest.mark.parametrize("n", [5, 10, 20, 34, 35, 36, 50])
    def test_short_sequences_do_not_need_special_handling(self, n: int) -> None:
        """Sparrow handles sequences below its 35-residue threshold itself.

        Most loops DODO rebuilds are shorter than 35 residues, so this path matters. The
        concern was that ``use_scaled`` would have to be toggled below the threshold;
        measurement shows sparrow already ignores the flag there and takes the right path.
        """
        value, source = predict_end_to_end(IDR[:n])
        assert source == "albatross"
        assert value > 0

    @pytest.mark.parametrize("bad", ["", "   ", "ACDE FGH", "ACDE-FGH", "ACDE1"])
    def test_malformed_sequences_are_rejected(self, bad: str) -> None:
        with pytest.raises(ValueError):
            predict_end_to_end(bad)

    def test_sequence_is_case_insensitive(self) -> None:
        upper, _ = predict_end_to_end(IDR.upper(), prefer_albatross=False)
        lower, _ = predict_end_to_end(IDR.lower(), prefer_albatross=False)
        assert upper == pytest.approx(lower)


class TestModes:
    def test_every_mode_resolves(self) -> None:
        for mode in MODES:
            target = target_dimensions(IDR, mode=mode, prefer_albatross=False)
            assert target.end_to_end > 0
            assert target.mode == mode

    def test_modes_are_ordered_by_compactness(self) -> None:
        ordered = [
            "super_compact",
            "compact",
            "normal",
            "expanded",
            "super_expanded",
            "max_expansion",
        ]
        values = [
            target_dimensions(IDR, mode=m, prefer_albatross=False).end_to_end for m in ordered
        ]
        assert values == sorted(values)

    def test_predicted_returns_the_prediction_unscaled(self) -> None:
        target = target_dimensions(IDR, mode="predicted", prefer_albatross=False)
        assert target.factor == 1.0
        assert target.end_to_end == pytest.approx(target.predicted)

    def test_unknown_mode_is_rejected_with_the_valid_list(self) -> None:
        with pytest.raises(ValueError, match="Valid modes are"):
            target_dimensions(IDR, mode="very_squished")

    @pytest.mark.parametrize("mode", ["compact", "normal", "expanded"])
    def test_factor_is_length_independent(self, mode: str) -> None:
        """The point of the rewrite: a mode means the same thing at every length.

        v1 applied a fixed Angstroms-per-residue multiplier, so "expanded" meant something
        different at N=50 than at N=800. Here the *factor* is constant and the per-residue
        value is what varies -- the opposite of v1, and the correct way round, because real
        end-to-end distance scales sublinearly in N.
        """
        factors = set()
        per_residue = []
        for n in (50, 200, 800):
            target = target_dimensions((IDR * 10)[:n], mode=mode, prefer_albatross=False)
            factors.add(target.factor)
            per_residue.append(target.per_residue)
        assert len(factors) == 1, "the multiplier must not depend on length"
        assert per_residue[0] > per_residue[-1], "per-residue value must fall with length"

    def test_per_residue_value_falls_with_length(self) -> None:
        """Direct expression of sublinear scaling, which is what v1 got wrong."""
        short = target_dimensions((IDR * 10)[:50], prefer_albatross=False)
        long = target_dimensions((IDR * 10)[:800], prefer_albatross=False)
        assert short.per_residue > 2 * long.per_residue


class TestClamping:
    def test_impossible_target_is_clamped(self) -> None:
        """A 10-residue chain cannot span what max_expansion asks for."""
        target = target_dimensions("GSGSGSGSGS", mode="max_expansion", prefer_albatross=False)
        assert target.clamped
        assert target.end_to_end <= contour_length(10)
        assert target.end_to_end < target.predicted * target.factor

    def test_clamp_can_be_refused(self) -> None:
        with pytest.raises(UnsatisfiableTargetError) as excinfo:
            target_dimensions(
                "GSGSGSGSGS", mode="max_expansion", prefer_albatross=False, clamp=False
            )
        # Both numbers must be reported so a caller can decide what to do.
        assert excinfo.value.target is not None
        assert excinfo.value.achievable is not None

    def test_reasonable_target_is_not_clamped(self) -> None:
        assert not target_dimensions(IDR, mode="normal", prefer_albatross=False).clamped

    def test_target_never_exceeds_contour_length(self) -> None:
        for n in (5, 10, 50, 200, 1000):
            for mode in MODES:
                target = target_dimensions((IDR * 20)[:n], mode=mode, prefer_albatross=False)
                assert target.end_to_end <= contour_length(n), f"N={n} mode={mode}"


class TestProvenance:
    def test_target_records_how_it_was_derived(self) -> None:
        target = target_dimensions(IDR, mode="expanded", prefer_albatross=False)
        assert isinstance(target, DimensionTarget)
        assert target.n_residues == len(IDR)
        assert target.mode == "expanded"
        assert target.factor == MODES["expanded"]
        assert target.source == "analytical"
        assert target.end_to_end == pytest.approx(target.predicted * target.factor)

    def test_str_is_informative(self) -> None:
        text = str(target_dimensions(IDR, mode="compact", prefer_albatross=False))
        assert "compact" in text
        assert "analytical" in text
        assert "residues" in text

    def test_str_mentions_clamping_when_it_happened(self) -> None:
        text = str(target_dimensions("GSGSGSGSGS", mode="max_expansion", prefer_albatross=False))
        assert "clamped" in text


class TestRadiusOfGyration:
    def test_returns_a_positive_value(self) -> None:
        value, source = predict_radius_of_gyration(IDR)
        assert value > 0
        assert source in {"albatross", "analytical"}

    @requires_albatross
    def test_rg_is_smaller_than_re(self) -> None:
        """A basic polymer sanity check: Rg < Re for any real chain."""
        rg, _ = predict_radius_of_gyration(IDR)
        re, _ = predict_end_to_end(IDR)
        assert rg < re


class TestScalingExponent:
    @requires_albatross
    def test_idr_composition_gives_a_coil_exponent(self) -> None:
        assert 0.45 < predict_scaling_exponent(IDR) < 0.75

    @requires_albatross
    def test_hydrophobic_composition_is_detectably_collapsed(self) -> None:
        """The diagnostic that says "this sequence is not really an IDR".

        A hydrophobic-rich sequence is predicted to collapse into a globule, so rebuilding it
        as an expanded coil would be actively wrong. Measurement puts such a sequence near
        0.20-0.38, well below the 0.5-0.6 of a solvent-expanded chain.
        """
        collapsed = predict_scaling_exponent("ADEFGHIKLMNPQRSTVWY" * 8)
        expanded = predict_scaling_exponent(IDR)
        assert collapsed < expanded

    def test_raises_without_sparrow_rather_than_inventing_an_answer(self) -> None:
        """There is no meaningful fallback: a length-only law has a fixed exponent.

        Returning that fixed value would answer a different question than the caller asked,
        which is the class of silent-wrong-answer this rewrite exists to eliminate.
        """
        if albatross_available():
            pytest.skip("sparrow is installed; the raising path is covered elsewhere")
        with pytest.raises(MissingDependencyError, match="sparrow"):
            predict_scaling_exponent(IDR)


class TestThresholdReporting:
    def test_threshold_is_read_from_sparrow_when_present(self) -> None:
        assert albatross_short_sequence_threshold() == 35


class TestPredictionCacheCap:
    """The prediction cache is persistent, so it needs a ceiling it cannot be argued past.

    A size cap rather than an entry count: disk is the thing being protected, and an entry count
    only bounds bytes through an assumed cost per entry, which drifted once already (documented at
    90 bytes, measured at 116). Measuring the serialized payload makes the guarantee hold whatever
    a key or value costs.
    """

    def test_cache_is_trimmed_to_stay_under_the_cap(self, monkeypatch: pytest.MonkeyPatch) -> None:
        from dodo.construct import dimensions

        monkeypatch.setattr(dimensions, "_PREDICTION_CACHE_MAX_BYTES", 50_000)
        cache = {f"v1|end_to_end|{i:064x}": float(i) for i in range(2000)}
        assert len(json.dumps(cache).encode("utf-8")) > 50_000, "fixture must exceed the cap"

        payload = dimensions._trim_to_cap(cache)

        assert len(payload.encode("utf-8")) <= 50_000
        assert json.loads(payload) == cache, "what is written must match what is kept in memory"

    def test_it_evicts_oldest_first(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """FIFO, so the entries a user is actively hitting are the ones that survive."""
        from dodo.construct import dimensions

        monkeypatch.setattr(dimensions, "_PREDICTION_CACHE_MAX_BYTES", 50_000)
        cache = {f"v1|end_to_end|{i:064x}": float(i) for i in range(2000)}
        dimensions._trim_to_cap(cache)

        assert f"v1|end_to_end|{1999:064x}" in cache, "the newest entry must survive"
        assert f"v1|end_to_end|{0:064x}" not in cache, "the oldest must be the one dropped"

    def test_a_small_cache_is_left_alone(self) -> None:
        """The common case must not pay for the cap: no eviction, no re-serialization loop."""
        from dodo.construct import dimensions

        cache = {"v1|end_to_end|abc": 42.0}
        payload = dimensions._trim_to_cap(cache)

        assert cache == {"v1|end_to_end|abc": 42.0}
        assert json.loads(payload) == cache

    def test_the_cap_is_far_above_a_real_workload(self) -> None:
        """Rebuilding the whole human proteome produced 9,172 entries and 1.07 MB, measured.

        The cap must stay comfortably above that or it stops being a backstop and starts evicting
        during ordinary use.
        """
        from dodo.construct import dimensions

        measured_human_proteome_bytes = 1_066_900
        assert 5 * measured_human_proteome_bytes < dimensions._PREDICTION_CACHE_MAX_BYTES


def _fake_predictor(monkeypatch: pytest.MonkeyPatch, behaviour: object) -> list[str]:
    """Stand a fake ``sparrow.Protein`` in for the real one. Returns the sequences it was given.

    ``behaviour`` is the value every prediction returns, or an exception instance to raise. The
    on-disk cache is switched off so a cached value cannot answer instead of the fake.
    """
    seen: list[str] = []

    class _Predictor:
        def __init__(self, sequence: str) -> None:
            seen.append(sequence)

        def _answer(self, **_: object) -> float:
            if isinstance(behaviour, BaseException):
                raise behaviour
            return float(behaviour)  # type: ignore[arg-type]

        end_to_end_distance = radius_of_gyration = scaling_exponent = _answer

    class _Protein:
        def __init__(self, sequence: str) -> None:
            self.predictor = _Predictor(sequence)

    monkeypatch.setenv("DODO_NO_CACHE", "1")
    monkeypatch.setattr(dimensions, "_sparrow_predictor_factory", lambda: _Protein)
    return seen


class TestNonStandardResidues:
    """Nothing a sequence contains may reach sparrow as a letter it will raise on.

    ALBATROSS knows twenty letters and its encoder raises a bare ``ValueError`` for anything else,
    which used to propagate out of ``rebuild`` for one ``UNK`` residue in a disordered region.
    """

    def test_the_predictor_only_ever_sees_standard_letters(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        seen = _fake_predictor(monkeypatch, 30.0)
        target_dimensions("ACDEFGHIKLMNPQRSTVWY" * 3 + "XUOBZJ", warn_on_clamp=False)
        assert seen, "the fake predictor was never called, so this checks nothing"
        assert set(seen[0]) <= set("ACDEFGHIKLMNPQRSTVWY"), seen[0]

    def test_each_code_gets_its_documented_stand_in(self, monkeypatch: pytest.MonkeyPatch) -> None:
        seen = _fake_predictor(monkeypatch, 30.0)
        target_dimensions("A" * 54 + "XUOBZJ", warn_on_clamp=False)
        assert seen == ["A" * 54 + "GCKNQL"]

    @requires_albatross
    def test_a_substituted_prediction_equals_the_stand_in_sequence(self) -> None:
        """Run against the real network: the answer for X is exactly the answer for glycine."""
        with_x = target_dimensions("AAXAAAAAAAAAAAA")
        with_g = target_dimensions("AAGAAAAAAAAAAAA")
        assert with_x.source == "albatross"
        assert with_x.end_to_end == with_g.end_to_end

    def test_the_substitution_is_recorded_on_the_target(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        _fake_predictor(monkeypatch, 30.0)
        target = target_dimensions("GS" * 14 + "XU")
        assert target.substituted == 2
        assert any("2 non-standard residue(s)" in note for note in target.notes), target.notes
        assert "2 non-standard residue(s) substituted" in str(target)
        clean = target_dimensions("GS" * 15)
        assert clean.substituted == 0
        assert clean.notes == ()

    def test_more_than_a_tenth_non_standard_uses_the_analytical_estimate(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        seen = _fake_predictor(monkeypatch, 30.0)
        sequence = "GSBGSGSGSZGSO"  # 3 of 13
        target = target_dimensions(sequence)
        analytical = target_dimensions(sequence, prefer_albatross=False)
        assert seen == [], "the predictor must not be asked about a mostly unknown sequence"
        assert target.source == "analytical"
        assert target.end_to_end == analytical.end_to_end
        assert target.substituted == 0, "nothing was substituted: the predictor was not used"
        assert any("3 of 13 residues are non-standard" in note for note in target.notes)

    def test_exactly_a_tenth_is_still_predicted(self, monkeypatch: pytest.MonkeyPatch) -> None:
        seen = _fake_predictor(monkeypatch, 30.0)
        target = target_dimensions("GS" * 9 + "XX")  # 2 of 20
        assert target.source == "albatross"
        assert len(seen) == 1

    @pytest.mark.parametrize(
        "bad, offender", [("ACDE1", "1"), ("AC*DE", "*"), ("ACD\u00c9", "\u00c9")]
    )
    def test_anything_else_is_a_dodo_error_naming_it(self, bad: str, offender: str) -> None:
        with pytest.raises(InvalidParameterError, match="one-letter amino acid") as excinfo:
            target_dimensions(bad)
        assert isinstance(excinfo.value, DodoError)
        assert offender in str(excinfo.value)

    def test_a_non_string_is_a_dodo_error(self) -> None:
        with pytest.raises(InvalidParameterError, match="must be a string"):
            target_dimensions(None)  # type: ignore[arg-type]

    @pytest.mark.parametrize(
        "sequence",
        ["X", "XX", "XXX", "XXXX", "U" * 30, "ABCDEFGHIJKLMNOPQRSTUVWXYZ", "acdxu" * 6, " GSXGS "],
    )
    def test_no_letter_string_raises_out_of_any_predictor(self, sequence: str) -> None:
        """With the real sparrow when it is installed: nothing it raises may escape."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            assert target_dimensions(sequence).end_to_end >= 0.0
            assert predict_end_to_end(sequence)[0] >= 0.0
            assert predict_radius_of_gyration(sequence)[0] > 0.0

    def test_a_predictor_exception_becomes_a_labelled_analytical_estimate(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        _fake_predictor(monkeypatch, ValueError("Invalid amino acid detected: ?"))
        with pytest.warns(UserWarning, match="ALBATROSS could not predict"):
            target = target_dimensions("GS" * 10)
        assert target.source == "analytical"
        assert target.end_to_end == target_dimensions("GS" * 10, prefer_albatross=False).end_to_end
        assert any("ValueError: Invalid amino acid detected" in note for note in target.notes)

    def test_a_non_positive_prediction_becomes_a_labelled_analytical_estimate(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """What ALBATROSS really returns for a single F, N or W, were it ever asked again."""
        _fake_predictor(monkeypatch, -0.057)
        with pytest.warns(UserWarning, match="not a distance"):
            value, source = predict_end_to_end("GSGSGS")
        assert source == "analytical"
        assert value > 0.0

    def test_radius_of_gyration_survives_a_predictor_exception(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        _fake_predictor(monkeypatch, ValueError("boom"))
        with pytest.warns(UserWarning, match="radius of gyration"):
            value, source = predict_radius_of_gyration("GS" * 10)
        assert source == "analytical"
        assert value > 0.0

    def test_scaling_exponent_chains_a_predictor_exception(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        _fake_predictor(monkeypatch, ValueError("boom"))
        with pytest.raises(EngineError, match="ValueError: boom") as excinfo:
            predict_scaling_exponent("GS" * 10)
        assert isinstance(excinfo.value.__cause__, ValueError)

    def test_scaling_exponent_refuses_a_mostly_unknown_sequence(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        _fake_predictor(monkeypatch, 0.5)
        with pytest.raises(InvalidParameterError, match="non-standard"):
            predict_scaling_exponent("XXXXXGSGSGS")


class TestShortRegions:
    """Below five residues a prediction is not physical, so the target is geometric.

    MEASURED: ALBATROSS returns a negative distance for a single F, N or W, a distance other than
    one bond for all 400 dipeptides, one no simulated chain has for 68% of tripeptide windows,
    and for four residues one outside the 1-99% range of 19,296 real four-residue stretches for
    23% of windows. See ``MIN_PREDICTED_LENGTH``.
    """

    @pytest.mark.parametrize("residue", list("FNWAGK"))
    def test_one_residue_has_no_end_to_end_distance(self, residue: str) -> None:
        target = target_dimensions(residue)
        assert target.end_to_end == 0.0
        assert target.source == "geometric"
        assert not target.clamped

    @pytest.mark.parametrize("mode", sorted(MODES))
    def test_two_residues_are_one_bond_apart_in_every_mode(self, mode: str) -> None:
        with warnings.catch_warnings():
            warnings.simplefilter("error")  # one possible distance: nothing to clamp or warn about
            target = target_dimensions("MK", mode=mode)
        assert target.end_to_end == CA_CA_BOND_LENGTH
        assert target.source == "geometric"
        assert not target.clamped

    def test_three_residues_take_the_ideal_pseudo_angle(self) -> None:
        target = target_dimensions("MKA")
        expected = 2.0 * CA_CA_BOND_LENGTH * math.sin(math.radians(BACKBONE_ANGLE_IDEAL) / 2.0)
        assert target.end_to_end == pytest.approx(expected)
        assert target.source == "geometric"
        assert any("too short" in note for note in target.notes)

    @pytest.mark.parametrize("sequence", ["TPNF", "DKLN", "VKVD", "LTPV", "GGGG", "WWWW"])
    def test_four_residues_take_what_real_disordered_chains_measure(self, sequence: str) -> None:
        """Whatever the sequence. The first three are the tails ALBATROSS put under 3.2 A."""
        target = target_dimensions(sequence)
        measured = dimensions._REAL_SHORT_SPANS[4]
        assert target.end_to_end == target.predicted == measured.disordered_mean
        assert target.source == "geometric" and not target.clamped
        assert target.min_achievable < target.end_to_end < target.max_achievable
        (note,) = target.notes
        assert "too short" in note and f"{measured.disordered_windows:,}" in note
        assert "measured" in note and "bond geometry" not in note

    def test_the_predictor_is_not_called_below_the_cutoff(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        # The cutoff was four residues until what ALBATROSS returns for four was measured
        # against real chains: see MIN_PREDICTED_LENGTH.
        assert MIN_PREDICTED_LENGTH == 5
        seen = _fake_predictor(monkeypatch, 30.0)
        for sequence in ("F", "MK", "MKA", "MKAG"):
            target_dimensions(sequence)
        assert seen == []
        target_dimensions("MKAGS", warn_on_clamp=False)
        assert seen == ["MKAGS"], "five residues is where prediction starts"

    @pytest.mark.parametrize("mode", sorted(MODES))
    @pytest.mark.parametrize("n", [2, 3, 4, 5, 6, 8, 12])
    def test_every_short_target_is_one_the_engine_accepts(self, n: int, mode: str) -> None:
        """The walk refuses a free region whose target lies outside ``[min_reach, max_reach]``."""
        for sequence in ("G" * n, "W" * n, ("EKDR" * 3)[:n], ("FILV" * 3)[:n]):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                target = target_dimensions(sequence, mode=mode)
            assert min_reach(n - 1) <= target.end_to_end <= max_reach(n - 1), (sequence, target)


class TestLowerClamp:
    """A target below the floor is raised to it, mirroring the upper clamp.

    Two floors. Past 12 residues it is what the chain can contract to (``min_reach``), as it
    was for every length. Up to 12 it is a MEASURED one, the distance 99% of real stretches of
    that length exceed -- so the three five- and six-residue cases below, which used to be
    raised to the steric 3.2 A, are now raised to 5.32 and 5.94 A.
    """

    #: Fourteen residues: past the measured table, so the floor is ``min_reach`` alone.
    LONG = "GSGSGSGSGSGSGS"

    def test_a_target_below_the_floor_is_raised_to_it(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        _fake_predictor(monkeypatch, 2.0)  # fourteen residues cannot have ends 2 A apart
        with pytest.warns(UserWarning, match="can be that compact"):
            target = target_dimensions(self.LONG)
        assert target.clamped
        assert target.end_to_end == min_reach(13)
        assert target.min_achievable == min_reach(13)
        assert target.predicted == 2.0
        assert any("raised to" in note and "can contract to" in note for note in target.notes)
        assert "clamped from 2.0 A" in str(target)

    def test_a_short_region_is_raised_to_what_real_chains_are_seen_at(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        _fake_predictor(monkeypatch, 2.0)
        measured = dimensions._REAL_SHORT_SPANS[5]
        with pytest.warns(UserWarning, match="almost never that compact") as caught:
            target = target_dimensions("GSGSG")
        assert target.clamped
        assert target.end_to_end == target.min_achievable == measured.first_percentile
        assert target.end_to_end > min_reach(4)
        assert target.predicted == 2.0
        # The message says where the number came from, and does not call it impossible.
        text = str(caught[0].message)
        assert f"{measured.windows:,}" in text and "99%" in text
        assert "not physically achievable" not in text and "cannot come closer" not in text
        assert any("raised to" in note and "99% of real" in note for note in target.notes)
        assert "clamped from 2.0 A" in str(target)

    @pytest.mark.parametrize("sequence", ["GSGSG", LONG])
    def test_the_lower_clamp_can_be_refused(
        self, monkeypatch: pytest.MonkeyPatch, sequence: str
    ) -> None:
        _fake_predictor(monkeypatch, 2.0)
        with pytest.raises(UnsatisfiableTargetError) as excinfo:
            target_dimensions(sequence, clamp=False)
        assert excinfo.value.target == 2.0
        assert excinfo.value.achievable == dimensions._target_floor(len(sequence))

    @pytest.mark.parametrize("sequence", ["GSGSG", LONG])
    def test_the_lower_clamp_can_be_silenced(
        self, monkeypatch: pytest.MonkeyPatch, sequence: str
    ) -> None:
        _fake_predictor(monkeypatch, 2.0)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            assert target_dimensions(sequence, warn_on_clamp=False).clamped

    def test_a_compact_mode_can_no_longer_ask_for_the_impossible(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        _fake_predictor(monkeypatch, 5.0)  # x0.4 = 2.0 A, under any floor
        target = target_dimensions("GSGSGS", mode="super_compact", warn_on_clamp=False)
        assert target.end_to_end == dimensions._REAL_SHORT_SPANS[6].first_percentile
        assert target.clamped
        long = target_dimensions(self.LONG, mode="super_compact", warn_on_clamp=False)
        assert long.end_to_end == min_reach(13) and long.clamped

    def test_an_ordinary_target_is_untouched(self) -> None:
        target = target_dimensions(IDR, prefer_albatross=False)
        assert not target.clamped
        assert target.min_achievable == min_reach(len(IDR) - 1)
        assert target.notes == ()


#: The three sources of real chain the short-region table was measured on.
_DATA = Path(__file__).resolve().parents[1] / "data"
_FRAMES = _DATA / "backbone" / "frames"
_REAL_STRUCTURES = (
    _DATA / "structures" / "6kn7.pdb",
    _DATA / "complexes_missing_residues" / "7R5J_subset.cif",
)


def _window_spans(ca: np.ndarray, bonded: np.ndarray, n: int) -> np.ndarray:
    """First-to-last distance of every run of ``n`` residues joined by ``bonded`` links."""
    if len(ca) < n:
        return np.empty(0)
    start = np.flatnonzero(np.lib.stride_tricks.sliding_window_view(bonded, n - 1).all(axis=1))
    spans: np.ndarray = np.linalg.norm(ca[start + n - 1] - ca[start], axis=1)
    return spans


def _trans_links(ca: np.ndarray, chain: np.ndarray, number: np.ndarray) -> np.ndarray:
    """Whether residues ``i`` and ``i + 1`` are trans-bonded neighbours of one chain."""
    bond = np.linalg.norm(ca[1:] - ca[:-1], axis=1)
    linked: np.ndarray = (
        (chain[1:] == chain[:-1]) & (number[1:] - number[:-1] == 1) & (bond >= 3.3) & (bond <= 4.2)
    )
    return linked


class TestMeasuredShortSpans:
    """The floor and the four-residue target are data, and the data are in the repository."""

    def test_the_table_is_what_the_test_data_say(self) -> None:
        """Recompute every number of ``_REAL_SHORT_SPANS`` from the three sources it names."""
        from dodo.io import read_structure

        lengths = sorted(dimensions._REAL_SHORT_SPANS)
        disordered: dict[int, list[np.ndarray]] = {n: [] for n in lengths}
        folded: dict[int, list[np.ndarray]] = {n: [] for n in lengths}
        frames = sorted(_FRAMES.glob("*.pdb.gz"))
        assert len(frames) == 100
        for path in frames:
            with gzip.open(path, "rt") as handle:
                rows = [
                    (
                        line[21],
                        int(line[22:26]),
                        float(line[30:38]),
                        float(line[38:46]),
                        float(line[46:54]),
                    )
                    for line in handle
                    if line.startswith("ATOM")
                    and line[12:16].strip() == "CA"
                    # The capping groups of a simulated chain are not residues.
                    and line[17:20] not in ("ACE", "NME", "NH2")
                ]
            ca = np.array([row[2:] for row in rows])
            links = _trans_links(
                ca, np.array([row[0] for row in rows]), np.array([row[1] for row in rows])
            )
            for n in lengths:
                disordered[n].append(_window_spans(ca, links, n))
        for path in _REAL_STRUCTURES:
            structure = read_structure(path)
            ca = structure.ca_xyz
            links = _trans_links(
                ca, np.asarray(structure.chain_index), np.asarray(structure.residue_number)
            )
            for n in lengths:
                folded[n].append(_window_spans(ca, links, n))

        for n in lengths:
            committed = dimensions._REAL_SHORT_SPANS[n]
            simulated = np.concatenate(disordered[n])
            everything = np.concatenate([simulated, *folded[n]])
            assert committed.windows == everything.size, n
            assert committed.disordered_windows == simulated.size, n
            assert committed.first_percentile == pytest.approx(
                float(np.percentile(everything, 1.0)), abs=1e-3
            ), n
            assert committed.disordered_mean == pytest.approx(float(simulated.mean()), abs=1e-3), n

    @pytest.mark.parametrize("n", range(1, 201))
    def test_the_floor_is_never_below_what_the_chain_can_reach(self, n: int) -> None:
        """The relation, not a number: whatever ``min_reach`` becomes, the floor is above it."""
        floor = dimensions._target_floor(n)
        reach = min_reach(n - 1) if n > 1 else 0.0
        assert floor >= reach
        measured = dimensions._REAL_SHORT_SPANS.get(n)
        assert floor == (reach if measured is None else max(reach, measured.first_percentile))
        if n > 1:
            assert floor <= dimensions._geometric_ceiling(n)

    @pytest.mark.parametrize("n", sorted(dimensions._REAL_SHORT_SPANS))
    def test_the_engine_builds_a_region_at_its_floor(self, n: int) -> None:
        """Buildable, as well as seen: from a pin held to 2%, and from an anchor.

        Nothing in the way, five seeds each. ``min_reach`` alone would not do for four
        residues: MEASURED held to 2%, the engine built none of 20 at the steric 3.2 A it used
        to be and 14 of 20 at the 3.94 A it is.
        """
        from dodo.engines.base import IDRRequest
        from dodo.engines.walk import SelfAvoidingWalk

        floor = dimensions._target_floor(n)
        anchor = np.zeros(3)
        beyond = np.array([-CA_CA_BOND_LENGTH, 0.0, 0.0])
        for walked, from_anchor, tolerance in ((n - 1, True, 0.02), (n, False, 0.10)):
            for seed in range(5):
                request = IDRRequest(
                    sequence="G" * walked,
                    n_residues=walked,
                    target_end_to_end=floor,
                    n_anchor_xyz=anchor,
                    n_anchor_prev_xyz=beyond,
                    end_to_end_from_anchor=from_anchor,
                    n_conformations=1,
                )
                result = SelfAvoidingWalk(tolerance_fraction=tolerance).generate(
                    request, obstacles=None, rng=np.random.default_rng(seed)
                )
                assert bool(result.success[0]), (n, walked, seed)
                first = anchor if from_anchor else result.ca_coords[0][0]
                span = float(np.linalg.norm(result.ca_coords[0][-1] - first))
                assert abs(span - floor) <= tolerance * floor + 1e-9

    @pytest.mark.parametrize("mode", sorted(MODES))
    @pytest.mark.parametrize("n", sorted(dimensions._REAL_SHORT_SPANS))
    def test_no_mode_takes_a_short_region_below_its_floor(self, n: int, mode: str) -> None:
        for sequence in ("G" * n, "W" * n, ("EKDR" * 3)[:n], ("FILV" * 3)[:n]):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                target = target_dimensions(sequence, mode=mode)
            assert target.end_to_end >= dimensions._target_floor(n)
            assert target.min_achievable == dimensions._target_floor(n)


class TestPredictionCacheBatching:
    """New predictions are written out in one go, not by rewriting the file per entry.

    MEASURED before this: 2.8 ms a store against a 9,172-entry cache, more than the prediction
    being stored. The file keeps its format, one JSON object.
    """

    @pytest.fixture
    def cache_file(self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
        path = tmp_path / "predictions-v1.json"
        monkeypatch.setattr(dimensions, "_prediction_cache_path", lambda: path)
        monkeypatch.setattr(dimensions, "_prediction_cache", {})
        monkeypatch.setattr(dimensions, "_pending_predictions", {})
        monkeypatch.setattr(dimensions, "_pending_path", None)
        return path

    def test_storing_does_not_touch_the_file_until_flushed(self, cache_file: Path) -> None:
        for index in range(50):
            dimensions._store_prediction(f"v|end_to_end|{index:064x}", float(index))
        assert not cache_file.exists(), "fifty stores must not have written fifty files"
        dimensions.flush_prediction_cache()
        written = json.loads(cache_file.read_text())
        assert written == {f"v|end_to_end|{index:064x}": float(index) for index in range(50)}

    def test_a_stored_entry_is_usable_at_once(self, cache_file: Path) -> None:
        dimensions._store_prediction("v|end_to_end|abc", 12.5)
        assert dimensions._load_prediction_cache()["v|end_to_end|abc"] == 12.5

    def test_the_file_stays_one_json_object_of_numbers(self, cache_file: Path) -> None:
        """The format every earlier reader parses: ``json.loads`` gives ``{key: float}``."""
        dimensions._store_prediction("v|end_to_end|abc", 12.5)
        dimensions.flush_prediction_cache()
        raw = json.loads(cache_file.read_text())
        assert isinstance(raw, dict)
        assert all(isinstance(k, str) and isinstance(v, float) for k, v in raw.items())

    def test_flushing_keeps_what_another_process_wrote(self, cache_file: Path) -> None:
        dimensions._store_prediction("v|end_to_end|mine", 1.0)
        cache_file.write_text(json.dumps({"v|end_to_end|theirs": 2.0}))  # written meanwhile
        dimensions.flush_prediction_cache()
        assert json.loads(cache_file.read_text()) == {
            "v|end_to_end|theirs": 2.0,
            "v|end_to_end|mine": 1.0,
        }

    def test_flushing_with_nothing_pending_writes_nothing(self, cache_file: Path) -> None:
        dimensions.flush_prediction_cache()
        assert not cache_file.exists()

    def test_a_full_batch_flushes_itself(
        self, cache_file: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(dimensions, "_PREDICTION_FLUSH_EVERY", 4)
        for index in range(3):
            dimensions._store_prediction(f"k{index}", float(index))
        assert not cache_file.exists()
        dimensions._store_prediction("k3", 3.0)
        assert len(json.loads(cache_file.read_text())) == 4

    def test_an_entry_goes_to_the_cache_in_force_when_it_was_stored(
        self, cache_file: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        dimensions._store_prediction("first", 1.0)
        elsewhere = tmp_path / "elsewhere" / "predictions-v1.json"
        monkeypatch.setattr(dimensions, "_prediction_cache_path", lambda: elsewhere)
        dimensions._store_prediction("second", 2.0)
        assert json.loads(cache_file.read_text()) == {"first": 1.0}
        dimensions.flush_prediction_cache()
        assert "second" in json.loads(elsewhere.read_text())
        assert "second" not in json.loads(cache_file.read_text())
