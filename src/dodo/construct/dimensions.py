"""Target dimensions for a disordered region.

Here the modes are multipliers **on the predicted end-to-end distance**. ``expanded``
means 1.3x whatever this sequence's predicted dimension is, at any length. The vocabulary
users know is preserved; the numbers underneath are length-independent and physically
meaningful. One consequence is documented and deliberate: ``normal`` and ``predicted`` are
now synonyms, which they were not in v1.
"""

from __future__ import annotations

import atexit
import hashlib
import json
import math
import os
import warnings
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Final, Literal, NamedTuple

from ..constants import (
    ALBATROSS_MIN_LENGTH,
    BACKBONE_ANGLE_IDEAL,
    CA_CA_BOND_LENGTH,
    DEFAULT_MODE,
    contour_length,
    flory_end_to_end,
    resolve_mode,
)
from ..engines.walk import min_reach
from ..exceptions import (
    EngineError,
    InvalidParameterError,
    MissingDependencyError,
    UnsatisfiableTargetError,
)

__all__ = [
    "MAX_NONSTANDARD_FRACTION",
    "MIN_PREDICTED_LENGTH",
    "DimensionTarget",
    "albatross_available",
    "flush_prediction_cache",
    "predict_end_to_end",
    "predict_radius_of_gyration",
    "predict_scaling_exponent",
    "target_dimensions",
]

#: Where a predicted dimension came from. Carried on every result so a caller -- or a
#: figure caption -- can state which, rather than guessing from install state.
#:
#: ``"geometric"`` is a region too short for a prediction to mean anything -- see
#: :data:`MIN_PREDICTED_LENGTH` -- whose target is set by local chain geometry instead: none for
#: one residue, one bond for two, the preferred pseudo-angle for three, and for four the mean
#: distance real disordered chains of that length were measured to have
#: (:data:`_REAL_SHORT_SPANS`).
PredictionSource = Literal["albatross", "analytical", "geometric"]


class _ShortSpan(NamedTuple):
    """What ``n`` consecutive residues of real chain span, first alpha carbon to last."""

    #: Distances measured, the three sources together.
    windows: int
    #: The 1st percentile of all of them, in Angstroms.
    first_percentile: float
    #: Distances measured in the simulated disordered chains alone, and their mean.
    disordered_windows: int
    disordered_mean: float


#: CA(i) to CA(i+n-1) in real chains, for regions of 3 to 12 residues: the data behind the floor
#: a short region's target is held to (:func:`_target_floor`) and the target of a region too
#: short to predict (:func:`_geometric_end_to_end`).
#:
#: MEASURED on every real chain in this repository's test data, each window being ``n``
#: consecutive residues of one chain whose every CA-CA bond is trans and unbroken (3.3-4.2 A):
#:
#: * ``tests/data/backbone/frames`` -- 100 all-atom simulation frames of disordered proteins,
#:   each a different protein; 19,602 residues. The DISORDERED chains.
#: * ``tests/data/structures/6kn7.pdb`` -- the cardiac thin filament, cryo-EM at 6.6 A;
#:   7,781 residues.
#: * ``tests/data/complexes_missing_residues/7R5J_subset.cif`` -- a slice of the nuclear-pore
#:   assembly 7R5J (``scripts/make_npc_subset.py``); 3,098 residues.
#:
#: The AlphaFold models in the test data are predictions and are not in it.
#: ``tests/unit/test_dimensions.py`` recomputes every number below from those files.
#:
#: ===  =========================  =======================================  ================
#: n    windows                    all three sources                        disordered only
#:      (disordered/6kn7/7R5J)     min    0.1%   **1%**   median            1%     mean
#: ===  =========================  =======================================  ================
#: 3    19,398 / 7,719 / 3,075     4.07   5.01   **5.17**   6.36            5.39    6.49
#: 4    19,296 / 7,688 / 3,064     4.12   4.42   **4.69**   9.12            6.17    9.20
#: 5    19,194 / 7,657 / 3,053     3.92   4.59   **5.32**  11.25            7.50   11.73
#: 6    19,092 / 7,626 / 3,042     3.96   4.38   **5.94**  13.40            8.86   14.14
#: 7    18,990 / 7,595 / 3,032     3.92   5.04   **6.55**  15.49            9.92   16.42
#: 8    18,888 / 7,564 / 3,022     4.03   5.04   **7.07**  17.41           10.99   18.59
#: 9    18,786 / 7,533 / 3,012     4.33   4.69   **7.35**  19.21           11.78   20.67
#: 10   18,684 / 7,502 / 3,002     4.19   4.82   **7.26**  20.89           12.63   22.65
#: 11   18,582 / 7,471 / 2,992     4.16   5.26   **7.91**  22.48           13.39   24.55
#: 12   18,480 / 7,440 / 2,982     3.68   5.19   **7.60**  23.96           13.86   26.39
#: ===  =========================  =======================================  ================
#:
#: CHOICE of the floor: the 1st percentile of ALL of them, not of the disordered chains. A
#: target is a region's mean end-to-end distance, and the floor is what a compact MODE is held
#: to as well as a prediction, so it has to be the edge of what real backbone does -- a turn, a
#: hairpin -- and not of what a disordered chain typically does. Held to the disordered 1st
#: percentile instead, 3-12% of ALBATROSS's own values at every length from 5 to 12 would be
#: overridden (measured, below) and ``super_compact`` would mean nothing on a short region; the
#: all-chain percentile overrides 0.4% at five residues and at most 0.5% beyond. The column is
#: not monotonic at 10 and 12 residues; it is what the data say and is left as measured.
#:
#: Why 12 and no further: past that nothing was measured to need a floor. ALBATROSS's smallest
#: value for a 12-residue window is 8.0 A, above this column, so beyond the table the floor is
#: :func:`~dodo.engines.walk.min_reach` alone, as it was for every length before.
_REAL_SHORT_SPANS: Final[dict[int, _ShortSpan]] = {
    3: _ShortSpan(30192, 5.173, 19398, 6.493),
    4: _ShortSpan(30048, 4.686, 19296, 9.199),
    5: _ShortSpan(29904, 5.322, 19194, 11.733),
    6: _ShortSpan(29760, 5.945, 19092, 14.141),
    7: _ShortSpan(29617, 6.551, 18990, 16.421),
    8: _ShortSpan(29474, 7.075, 18888, 18.594),
    9: _ShortSpan(29331, 7.347, 18786, 20.666),
    10: _ShortSpan(29188, 7.264, 18684, 22.650),
    11: _ShortSpan(29045, 7.910, 18582, 24.555),
    12: _ShortSpan(28902, 7.598, 18480, 26.386),
}

#: Shortest region a dimension PREDICTION is used for. Below it the target is geometric.
#:
#: MEASURED, not chosen for roundness: ALBATROSS's end-to-end distance for windows of ``n``
#: residues cut from the 100 simulated disordered proteins of :data:`_REAL_SHORT_SPANS` (all
#: 400 dipeptides they contain, 1,000 distinct windows at each longer length), against the
#: distances those same chains have between residues that far apart. A prediction is a MEAN,
#: so it has no business outside the range single conformations cover:
#:
#: ===  =====================  ======================  ===========  ============  ===========
#: n    ALBATROSS              simulated chains        never seen   outside the   mean, as a
#:      min / median / max     min / median / max      in them      1-99% range   share of
#:                                                                                theirs
#: ===  =====================  ======================  ===========  ============  ===========
#: 2    0.00 /  1.51 /  3.45   3.69 /  3.81 /  3.94    100%         100%          0.40
#: 3    0.20 /  4.24 /  8.55   4.93 /  6.55 /  7.44    68.5%        77.7%         0.64
#: 4    1.16 /  8.52 / 13.45   4.24 /  9.52 / 11.00    7.7%         23.3%         0.88
#: 5    2.78 / 11.78 / 16.40   4.90 / 12.03 / 14.54    2.1%         9.4%          0.97
#: 6    5.56 / 13.90 / 19.79   4.79 / 14.36 / 17.79    0.8%         6.4%          0.95
#: 7    7.06 / 15.49 / 21.64   5.56 / 16.64 / 21.09    0.2%         7.5%          0.90
#: 8    7.05 / 16.76 / 24.27   6.67 / 18.89 / 24.46    0.0%         7.9%          0.86
#: 10   7.43 / 19.01 / 27.18   6.39 / 23.06 / 30.67    0.0%         11.2%         0.79
#: 12   8.01 / 21.22 / 30.81   6.64 / 26.91 / 37.22    0.0%         10.9%         0.76
#: ===  =====================  ======================  ===========  ============  ===========
#:
#: "Never seen" is a prediction below the smallest or above the largest of the ~19,000
#: distances measured at that length. Through three residues the network's answer is a number
#: no chain can have: one residue has no end-to-end distance at all (and F, N and W come back
#: NEGATIVE), two are exactly one bond apart whatever their sequence, three are held to a 2 A
#: window by the pseudo-angle. At FOUR it is still outside what any of 19,296 real four-residue
#: stretches does for one window in thirteen, outside their 1-99% range for nearly one in
#: four, and 12% low on average -- and its smallest values (2.9-3.1 A for three tails of the
#: human proteome) are below what three bonds can be built to at all. From five residues on
#: the never-seen share is 2% and falling and the mean agrees to 3%, so five is where
#: prediction starts; what is left of the low tail there is caught by the floor.
#:
#: What this table does NOT settle: from seven residues on the predictions sit lower than these
#: simulated chains (the last column), all of it inside the range the chains cover. That is one
#: predictor against one set of simulations, not a prediction no chain can have, and nothing
#: here says which is right. It was 4 before this was measured, set from reachability alone
#: (``min_reach`` to ``max_reach``), which four residues pass 97% of the time.
#:
#: The same reasoning applies to the analytical fallback, which is a power law fitted to long
#: chains: it returns 6.2 A for one residue and 8.9 A for two.
MIN_PREDICTED_LENGTH: Final[int] = 5

#: Largest fraction of a region that may be non-standard residues before the predictor is
#: bypassed in favour of the analytical estimate.
#:
#: CHOICE. ALBATROSS knows the twenty standard amino acids and raises on anything else. A
#: stand-in for the odd selenocysteine or unknown residue changes a prediction that is only good
#: to a few percent by less than that; a stand-in for a tenth of the region would be predicting a
#: different sequence. Past this point the composition-blind estimate is the honest one.
MAX_NONSTANDARD_FRACTION: Final[float] = 0.10

#: The twenty letters ALBATROSS was trained on.
_STANDARD_RESIDUES: Final[frozenset[str]] = frozenset("ACDEFGHIKLMNPQRSTVWY")

#: Non-standard one-letter codes, each mapped to the standard residue that stands in for it
#: **when calling the predictor, and nowhere else** -- the residue written to the output keeps
#: its own name.
#:
#: ``U`` selenocysteine -> cysteine and ``O`` pyrrolysine -> lysine are the residues they are
#: chemically derived from. ``B`` (Asx), ``Z`` (Glx) and ``J`` (Xle) are ambiguity codes, mapped
#: to the uncharged member so that an unknown charge is not invented. ``X`` is unknown, mapped to
#: glycine as the residue with no side chain to be wrong about. These six plus the twenty above
#: are the whole upper-case alphabet, so every letter has a defined treatment.
_PREDICTOR_STAND_INS: Final[dict[str, str]] = {
    "U": "C",
    "O": "K",
    "B": "N",
    "Z": "Q",
    "J": "L",
    "X": "G",
}
_STAND_IN_TABLE: Final[dict[int, str]] = str.maketrans(_PREDICTOR_STAND_INS)

#: Fraction of the contour length a target is clamped to when it would otherwise exceed
#: what the chain can physically span.
#:
#: Not 1.0: a chain stretched to its full contour length is a straight rod with exactly
#: one conformation, so the sampler would have no freedom and every clash would be fatal.
#: 0.95 leaves enough slack to find a conformation while still honouring an extreme
#: request as far as geometry allows.
_MAX_CONTOUR_FRACTION = 0.95


@dataclass(frozen=True, slots=True)
class DimensionTarget:
    """The dimension a region should be built to, with its full provenance.

    Every field exists so that a build is reproducible and reportable. The pre-rewrite
    code passed a bare float around, which meant that when output dimensions looked wrong
    there was no way to tell whether the prediction, the mode multiplier or the clamp was
    responsible.

    Attributes
    ----------
    end_to_end
        The target CA-to-CA end-to-end distance in Angstroms. This is what the builder
        aims for.
    n_residues
        Length of the region, in residues.
    mode
        The named build mode requested.
    factor
        The multiplier that ``mode`` resolved to.
    predicted
        The unscaled predicted end-to-end distance, before ``factor`` was applied.
    source
        Which predictor produced ``predicted``.
    clamped
        True if ``end_to_end`` had to be moved -- reduced to :attr:`max_achievable` or raised to
        :attr:`min_achievable` -- to stay physically achievable. When this is set,
        ``end_to_end`` is *not* ``predicted * factor``.
    max_achievable
        The ceiling used when clamping, i.e. a fraction of the contour length.
    min_achievable
        The floor used when clamping. For a region of up to 12 residues, the distance 99% of
        real stretches of that length exceed (:data:`_REAL_SHORT_SPANS`), and never less than
        the closest the first and last alpha carbon of this many residues can come
        (:func:`~dodo.engines.walk.min_reach` over ``n_residues - 1`` bonds); for a longer
        one, that closest approach alone.
    substituted
        How many non-standard residues (``X``, ``U``, ``O``, ``B``, ``Z``, ``J``) were replaced
        by a standard stand-in **for the prediction only**. Zero when the predictor saw the
        sequence as written, and zero when it was not used.
    notes
        Anything about how this target was derived that a report should repeat: a stand-in
        substitution, a fall back to the analytical estimate, a geometric target for a region
        too short to predict, a clamp. Empty for an ordinary prediction.
    """

    end_to_end: float
    n_residues: int
    mode: str
    factor: float
    predicted: float
    source: PredictionSource
    clamped: bool
    max_achievable: float
    min_achievable: float = 0.0
    substituted: int = 0
    notes: tuple[str, ...] = ()

    def __str__(self) -> str:
        detail = f"{self.end_to_end:.1f} A"
        if self.factor != 1.0:
            detail += f" ({self.mode}, {self.factor}x of {self.predicted:.1f} A)"
        else:
            detail += f" ({self.mode})"
        if self.clamped:
            detail += f" [clamped from {self.predicted * self.factor:.1f} A]"
        if self.substituted:
            detail += f" [{self.substituted} non-standard residue(s) substituted]"
        return f"{detail} via {self.source} over {self.n_residues} residues"

    @property
    def per_residue(self) -> float:
        """Target end-to-end distance divided by residue count, in Angstroms.

        Provided only for comparison against v1's A/residue modes when auditing a change
        in output. Do not build anything on it: it is length-dependent, which is the
        property this module exists to remove.
        """
        return self.end_to_end / self.n_residues


def albatross_available() -> bool:
    """Return True if sparrow is importable, so ALBATROSS predictions can be made.

    Feature-detected by import and attribute presence rather than by version comparison.
    sparrow's own README advertises a 1.0.x version while an installed copy reports
    0.2.2, and the project publishes no releases, so a version string is not a usable
    signal about what the API offers.
    """
    return _sparrow_predictor_factory() is not None


@lru_cache(maxsize=1)
def _sparrow_predictor_factory() -> type | None:
    """Import and cache sparrow's ``Protein`` class, or return None if unavailable.

    Imported lazily and exactly once. sparrow pulls in torch, so a module-scope import
    would make even ``dodo --help`` pay several seconds of framework startup -- which is
    the reason sparrow is an optional extra in the first place.
    """
    try:
        from sparrow import Protein
    except ImportError:
        return None
    # Guard against an installed-but-incompatible sparrow: the predictor attribute and the
    # specific method are what we actually depend on.
    probe = getattr(Protein, "predictor", None)
    if probe is None:
        return None
    factory: type = Protein
    return factory


def _require_sequence(sequence: str) -> str:
    """Validate and normalize a sequence for prediction.

    Raises
    ------
    ~dodo.exceptions.InvalidParameterError
        If the sequence is empty or holds anything but the twenty standard one-letter codes and
        the six non-standard ones in :data:`_PREDICTOR_STAND_INS`. That class is both a
        :class:`~dodo.exceptions.DodoError` and a :exc:`ValueError`, so either ``except`` works.

        This is the ONE place a sequence is checked before it can reach the predictor, and it has
        to be exhaustive: sparrow raises a bare ``ValueError`` from inside its encoder for any
        letter it does not know, and ``str.isalpha`` -- the previous check -- lets every one of
        those through, along with non-ASCII letters that then fail in the cache key instead.
    """
    if not isinstance(sequence, str):
        raise InvalidParameterError(
            f"A sequence must be a string of one-letter amino acid codes, got "
            f"{type(sequence).__name__}."
        )
    cleaned = sequence.strip().upper()
    if not cleaned:
        raise InvalidParameterError("Cannot predict dimensions for an empty sequence.")
    offenders = sorted(set(cleaned) - _STANDARD_RESIDUES - _PREDICTOR_STAND_INS.keys())
    if offenders:
        raise InvalidParameterError(
            f"Sequence contains character(s) {offenders} that are not one-letter amino acid "
            f"codes. Strip gaps, numbering and whitespace before predicting dimensions."
        )
    return cleaned


def _count_nonstandard(cleaned: str) -> int:
    """How many residues of a validated sequence are not one of the twenty standard ones."""
    return sum(1 for letter in cleaned if letter in _PREDICTOR_STAND_INS)


def _target_floor(n_residues: int) -> float:
    """Smallest end-to-end distance a target for ``n_residues`` is allowed, in Angstroms.

    Never below what that many residues can reach (:func:`~dodo.engines.walk.min_reach`), and
    for a region short enough to have been measured, never below the 1st percentile of what
    real chains of that length span (:data:`_REAL_SHORT_SPANS`). The second is what makes the
    floor something the walk builds readily as well as something a chain does. MEASURED with
    nothing in the way, held to 2% and measured from a pin: of 20 four-residue regions the
    engine builds none at 3.2 or 3.6 A, 14 at 3.95 A -- three bonds at the tightest angle
    reach 3.943 -- and all 20 from 4.1 A up, in 1.6 attempt rounds at 4.7 A against 17 at
    3.95. From five residues on it builds 20 of 20 at 3.2 A.
    """
    if n_residues <= 1:
        return 0.0
    reach = float(min_reach(n_residues - 1))
    measured = _REAL_SHORT_SPANS.get(n_residues)
    return reach if measured is None else max(reach, measured.first_percentile)


def _geometric_ceiling(n_residues: int) -> float:
    """Largest end-to-end distance a target for ``n_residues`` is allowed, in Angstroms.

    :data:`_MAX_CONTOUR_FRACTION` of the contour length -- except for two residues, which are
    exactly one bond apart, so a fraction of that bond would be a distance they cannot have.
    """
    if n_residues <= 1:
        return 0.0
    return max(_MAX_CONTOUR_FRACTION * contour_length(n_residues), _target_floor(n_residues))


def _geometric_end_to_end(n_residues: int) -> float:
    """End-to-end distance of a region too short to predict, from local chain geometry.

    One residue has none. Two are one virtual bond apart. Three are two bonds meeting at the
    pseudo-angle real backbones prefer, :data:`~dodo.constants.BACKBONE_ANGLE_IDEAL` (6.76 A;
    the simulated disordered chains of :data:`_REAL_SHORT_SPANS` average 6.49 A, 90% of them
    between 5.67 and 7.12). Four have a dihedral as well, so no angle says where they end: the
    target is the mean those disordered chains were measured to have, 9.20 A over 19,296
    four-residue stretches (90% of them between 6.95 and 10.41).
    """
    if n_residues <= 1:
        return 0.0
    if n_residues == 2:
        return float(CA_CA_BOND_LENGTH)
    if n_residues == 3:
        return float(2.0 * CA_CA_BOND_LENGTH * math.sin(math.radians(BACKBONE_ANGLE_IDEAL) / 2.0))
    return _REAL_SHORT_SPANS[n_residues].disordered_mean


# ---------------------------------------------------------------------------
# Prediction cache
# ---------------------------------------------------------------------------

#: Layout generation of the on-disk prediction cache. Bump to abandon existing entries.
_PREDICTION_CACHE_GENERATION: Final[int] = 1

#: Hard ceiling on the on-disk prediction cache, in bytes. Oldest entries are dropped to stay
#: under it.
#:
#: A SIZE cap rather than an entry count, because the thing being protected is disk, and an entry
#: count only bounds it via an assumed bytes-per-entry that can drift. (It did: this was 20,000
#: entries documented as "roughly 1.8 MB" on an assumed 90 bytes; measured, an entry is 116 bytes,
#: so the real ceiling was 2.3 MB.)
#:
#: 10 MiB is deliberately far above any honest workload. MEASURED by rebuilding the entire
#: AlphaFold human proteome -- 23,587 structures, every disordered region in all of them -- which
#: produced **9,172 entries totalling 1.07 MB**. So the cap is about ten times the whole human
#: proteome, and a user doing something ordinary will never approach it. It exists only so that a
#: pathological workload cannot grow a file in a directory the user did not choose, without bound.
_PREDICTION_CACHE_MAX_BYTES: Final[int] = 10 * 1024 * 1024

#: Fraction of the cap to trim back to when it is exceeded, so eviction is amortised rather than
#: running on every subsequent write once the cache is full.
_PREDICTION_CACHE_TRIM_TO: Final[float] = 0.8

#: New entries held in memory before the cache file is rewritten without being asked to.
#:
#: The file is one JSON object, so adding an entry means rewriting all of it. Doing that per
#: entry was MEASURED at 2.8 ms a store on a cache the size of the human proteome's (9,172
#: entries) -- more than the 2.5 ms prediction being stored -- and 30 ms near the cap. Entries are
#: therefore batched: :func:`flush_prediction_cache` writes them out when a rebuild finishes and
#: at interpreter exit, and this bound only limits what a caller looping over
#: :func:`predict_end_to_end` directly can lose to a hard kill.
_PREDICTION_FLUSH_EVERY: Final[int] = 256

_prediction_cache: dict[str, float] | None = None
#: Entries predicted in this process and not yet on disk, and the file they are destined for.
_pending_predictions: dict[str, float] = {}
_pending_path: Path | None = None
_flush_registered: bool = False


def _cache_disabled() -> bool:
    """Return True when the user has opted out through ``DODO_NO_CACHE``."""
    return os.environ.get("DODO_NO_CACHE", "").strip().lower() not in ("", "0", "false", "no")


def _sparrow_version() -> str | None:
    """Sparrow's version WITHOUT importing it, or None if it is not installed.

    Reading package metadata costs about 16 ms and, critically, does not pull in torch -- which
    is the entire point of this function. It lets a cache lookup be keyed to the predictor that
    produced the value while still short-circuiting before the expensive import.
    """
    try:
        from importlib.metadata import PackageNotFoundError, version

        return version("sparrow")
    except (ImportError, PackageNotFoundError):
        return None


def _prediction_cache_path() -> Path:
    """Location of the cache file, alongside the download cache."""
    from ..io.fetch import default_cache_dir

    return default_cache_dir() / f"predictions-v{_PREDICTION_CACHE_GENERATION}.json"


def _read_cache_file(path: Path) -> dict[str, float]:
    """Parse one cache file. A damaged or unreadable file is treated as empty."""
    try:
        raw = json.loads(path.read_text())
    except (OSError, ValueError):
        # A truncated write, a stale format, no file at all -- none of these are worth
        # failing a rebuild over. The cache is an optimisation, never a source of truth.
        return {}
    if not isinstance(raw, dict):
        return {}
    return {str(key): float(value) for key, value in raw.items() if isinstance(value, (int, float))}


def _load_prediction_cache() -> dict[str, float]:
    """Read the cache once per process. A damaged or unreadable file is treated as empty."""
    global _prediction_cache
    if _prediction_cache is None:
        _prediction_cache = _read_cache_file(_prediction_cache_path())
    return _prediction_cache


def _prediction_key(kind: str, sequence: str, sparrow_version: str) -> str:
    """Cache key: the predictor, its version, and a hash of the sequence.

    Keyed on the sparrow VERSION as well as the sequence, because a value cached from one
    ALBATROSS release must not be served after an upgrade that changes the network -- that would
    make DODO's output depend invisibly on cache history rather than on the installed predictor.
    """
    digest = hashlib.sha256(sequence.encode("ascii")).hexdigest()
    return f"{sparrow_version}|{kind}|{digest}"


def _trim_to_cap(cache: dict[str, float]) -> str:
    """Drop the oldest entries until the serialized cache fits the cap. Returns the JSON to write.

    Modifies ``cache`` in place. Python dicts preserve insertion order and JSON round-trips it, so
    the front of the dict is the oldest entry and this is FIFO eviction. Serialized size is
    measured rather than estimated, so the guarantee holds whatever a key or value costs.
    """
    payload = json.dumps(cache)
    if len(payload.encode("utf-8")) <= _PREDICTION_CACHE_MAX_BYTES:
        return payload
    target = int(_PREDICTION_CACHE_MAX_BYTES * _PREDICTION_CACHE_TRIM_TO)
    keys = list(cache)
    while keys and len(payload.encode("utf-8")) > target:
        # Geometric, so a cache far over the cap converges in a handful of re-serializations
        # rather than one per entry.
        drop = max(1, len(keys) // 8)
        for stale in keys[:drop]:
            del cache[stale]
        keys = keys[drop:]
        payload = json.dumps(cache)
    return payload


def _store_prediction(key: str, value: float) -> None:
    """Remember an entry, to be written out by :func:`flush_prediction_cache`.

    Available to every later lookup in this process at once; on disk once the batch is flushed.
    The destination is resolved NOW rather than at flush time, so an entry predicted while
    ``DODO_CACHE_DIR`` pointed somewhere is written there and nowhere else, whatever the
    environment says by the time the interpreter exits.
    """
    global _pending_path, _flush_registered
    _load_prediction_cache()[key] = value
    path = _prediction_cache_path()
    if _pending_path is not None and path != _pending_path:
        flush_prediction_cache()
    _pending_path = path
    _pending_predictions[key] = value
    if not _flush_registered:
        atexit.register(flush_prediction_cache)
        _flush_registered = True
    if len(_pending_predictions) >= _PREDICTION_FLUSH_EVERY:
        flush_prediction_cache()


def flush_prediction_cache() -> None:
    """Write every prediction made since the last flush to the on-disk cache, atomically.

    Called when a rebuild finishes and at interpreter exit; safe to call at any time, and a
    no-op when nothing is pending. The file keeps its format -- one JSON object mapping key to
    value -- so any DODO that could read it before still can.

    The file is re-read first and the new entries are merged INTO it, rather than the file
    being replaced by this process's view of it: two processes sharing a cache directory
    then each keep what the other wrote, where whole-file replacement let the later writer
    erase the earlier one's entries.
    """
    global _pending_path
    path = _pending_path
    if path is None or not _pending_predictions:
        return
    merged = _read_cache_file(path)
    merged.update(_pending_predictions)
    _pending_predictions.clear()
    _pending_path = None
    payload = _trim_to_cap(merged)
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        # Write-then-replace: a process killed mid-write leaves the old file intact rather than a
        # truncated one. Two processes racing both produce a valid file; one simply wins.
        temporary = path.with_suffix(f".{os.getpid()}.tmp")
        temporary.write_text(payload)
        temporary.replace(path)
    except OSError:
        return


class _Prediction(NamedTuple):
    """One end-to-end prediction with its provenance. Internal to this module."""

    value: float
    source: PredictionSource
    #: Non-standard residues replaced by a stand-in for the predictor. See DimensionTarget.
    substituted: int
    notes: tuple[str, ...]


def _nonstandard_letters(cleaned: str) -> str:
    """Return the distinct non-standard letters of a sequence, for a message."""
    return ", ".join(sorted({letter for letter in cleaned if letter in _PREDICTOR_STAND_INS}))


def _predict(cleaned: str, *, prefer_albatross: bool, warn_on_fallback: bool) -> _Prediction:
    """Predict the end-to-end distance of an already validated sequence.

    The single place a sequence is handed to sparrow for an end-to-end distance, so the three
    things that must hold for every caller are decided here once: a region under
    :data:`MIN_PREDICTED_LENGTH` is never predicted, a non-standard residue never reaches the
    network as written, and nothing the network does -- raising, or returning a distance that is
    not a positive number -- leaves this function as anything but a labelled estimate.
    """
    n = len(cleaned)
    if n < MIN_PREDICTED_LENGTH:
        measured = _REAL_SHORT_SPANS[n] if n > 3 else None
        basis = (
            "was taken from bond geometry instead"
            if measured is None
            else (
                f"is the mean that {measured.disordered_windows:,} {n}-residue stretches of "
                f"real disordered chains were measured to have instead"
            )
        )
        return _Prediction(
            _geometric_end_to_end(n),
            "geometric",
            0,
            (
                f"a {n}-residue region is too short for a dimension prediction to be physical "
                f"(under {MIN_PREDICTED_LENGTH} residues), so its end-to-end distance {basis}",
            ),
        )
    if not prefer_albatross:
        return _Prediction(flory_end_to_end(n), "analytical", 0, ())

    nonstandard = _count_nonstandard(cleaned)
    if nonstandard > MAX_NONSTANDARD_FRACTION * n:
        return _Prediction(
            flory_end_to_end(n),
            "analytical",
            0,
            (
                f"{nonstandard} of {n} residues are non-standard "
                f"({_nonstandard_letters(cleaned)}), more than {MAX_NONSTANDARD_FRACTION:.0%} of "
                f"the region, so its end-to-end distance is the analytical estimate rather than "
                f"an ALBATROSS prediction",
            ),
        )
    for_predictor = cleaned.translate(_STAND_IN_TABLE) if nonstandard else cleaned
    notes: tuple[str, ...] = ()
    if nonstandard:
        used = sorted({letter for letter in cleaned if letter in _PREDICTOR_STAND_INS})
        mapping = ", ".join(f"{letter}->{_PREDICTOR_STAND_INS[letter]}" for letter in used)
        notes = (
            f"{nonstandard} non-standard residue(s) were substituted for the dimension "
            f"prediction only ({mapping}); the residues themselves are unchanged",
        )

    # Consult the cache BEFORE touching sparrow, which is the whole value of it. sparrow
    # pulls in parrot and torch, and MEASURED on this machine that first import costs 1.57 s
    # against 0.17 s of actual rebuilding for a 912-residue structure -- so on a repeat run
    # the import, not the geometry, is what the user waits for. ALBATROSS is deterministic
    # per sequence, so a hit is the same number the network would have returned.
    installed = _sparrow_version()
    key: str | None = None
    if installed is not None and not _cache_disabled():
        key = _prediction_key("end_to_end", for_predictor, installed)
        hit = _load_prediction_cache().get(key)
        if hit is not None:
            return _Prediction(hit, "albatross", nonstandard, notes)

    protein_cls = _sparrow_predictor_factory()
    if protein_cls is None:
        if warn_on_fallback:
            warnings.warn(
                "sparrow is not installed, so DODO is estimating end-to-end distance "
                "from an analytical polymer scaling law instead of predicting it with "
                "ALBATROSS. The estimate is blind to sequence composition and errs "
                "compact for charged or proline-rich sequences. For sequence-specific "
                "predictions install sparrow directly -- it is not on PyPI, so there is no "
                "extra for it: pip install git+https://github.com/idptools/sparrow.git",
                UserWarning,
                stacklevel=3,
            )
        return _Prediction(flory_end_to_end(n), "analytical", 0, ())

    failure: str | None = None
    predicted = float("nan")
    try:
        predicted = float(protein_cls(for_predictor).predictor.end_to_end_distance(use_scaled=True))
    except Exception as exc:  # whatever sparrow or parrot raises must not escape as-is
        failure = f"{type(exc).__name__}: {exc}"
    else:
        if not (math.isfinite(predicted) and predicted > 0.0):
            failure = f"it returned {predicted!r}, which is not a distance"
    if failure is not None:
        note = (
            f"ALBATROSS could not predict the end-to-end distance of this {n}-residue region "
            f"({failure}), so the analytical estimate was used instead"
        )
        warnings.warn(note + ".", UserWarning, stacklevel=3)
        return _Prediction(flory_end_to_end(n), "analytical", 0, (note,))
    if key is not None:
        _store_prediction(key, predicted)
    return _Prediction(predicted, "albatross", nonstandard, notes)


def predict_end_to_end(
    sequence: str,
    *,
    prefer_albatross: bool = True,
    warn_on_fallback: bool = True,
) -> tuple[float, PredictionSource]:
    """Predict the mean end-to-end distance of a disordered sequence.

    Parameters
    ----------
    sequence
        One-letter amino acid sequence of the disordered region. The six non-standard codes
        ``X``, ``U``, ``O``, ``B``, ``Z`` and ``J`` are accepted: ALBATROSS is given a standard
        stand-in for each, and where they make up more than
        :data:`MAX_NONSTANDARD_FRACTION` of the sequence the analytical estimate is returned
        instead. :func:`target_dimensions` reports which happened.
    prefer_albatross
        Use ALBATROSS when sparrow is installed. Set False to force the analytical
        estimate, which is useful for testing and for reproducing a result on a machine
        without sparrow.
    warn_on_fallback
        Emit a :class:`UserWarning` when sparrow is missing and the analytical estimate is
        used instead. On by default because the two are not interchangeable and a silent
        downgrade would make two runs of the "same" command disagree with no visible
        cause.

        Only an *unintentional* downgrade warns. Passing ``prefer_albatross=False`` is a
        deliberate choice and is never warned about, regardless of this setting.

    Returns
    -------
    tuple[float, PredictionSource]
        The predicted end-to-end distance in Angstroms, and where it came from. A sequence
        shorter than :data:`MIN_PREDICTED_LENGTH` returns its geometric distance, labelled
        ``"geometric"`` -- zero for a single residue, which has none.

    Raises
    ------
    ~dodo.exceptions.InvalidParameterError
        If the sequence is empty or contains anything that is not a one-letter amino acid
        code. Nothing sparrow raises escapes this function.

    Notes
    -----
    Sequences from :data:`MIN_PREDICTED_LENGTH` up to sparrow's own 35-residue threshold need
    no special handling. sparrow exposes ``use_scaled`` on
    :meth:`end_to_end_distance` and documents ``MIN_LENGTH_ALBATROSS_RE_RG`` = 35 as the
    length below which the scaled network is required, but measurement shows sparrow
    already ignores the flag below that threshold and takes the correct path itself
    (at N=34 scaled and unscaled agree exactly; at N=35 they diverge). So DODO passes
    ``use_scaled=True``, which is also sparrow's own default, and does not second-guess it.
    This matters because most loops DODO rebuilds are shorter than 35 residues.
    """
    cleaned = _require_sequence(sequence)
    prediction = _predict(
        cleaned, prefer_albatross=prefer_albatross, warn_on_fallback=warn_on_fallback
    )
    return prediction.value, prediction.source


def predict_radius_of_gyration(sequence: str) -> tuple[float, PredictionSource]:
    """Predict the radius of gyration of a disordered sequence, in Angstroms.

    Used to validate built conformations rather than to drive them: DODO builds to an
    end-to-end target, and Rg is the independent check that the resulting coil is not
    merely the right length end to end while being the wrong shape overall.

    Falls back to ``Re / sqrt(6)`` (the ideal-chain relation) without sparrow, which is
    cruder still than the end-to-end fallback since it compounds two approximations. The same
    fallback is taken, with a warning, where ALBATROSS cannot be asked: more than
    :data:`MAX_NONSTANDARD_FRACTION` of the sequence non-standard, or the predictor failing.
    """
    cleaned = _require_sequence(sequence)
    n = len(cleaned)
    protein_cls = _sparrow_predictor_factory()
    if protein_cls is not None:
        nonstandard = _count_nonstandard(cleaned)
        reason: str
        if nonstandard > MAX_NONSTANDARD_FRACTION * n:
            reason = (
                f"{nonstandard} of {n} residues are non-standard, more than "
                f"{MAX_NONSTANDARD_FRACTION:.0%}"
            )
        else:
            try:
                value = float(
                    protein_cls(cleaned.translate(_STAND_IN_TABLE)).predictor.radius_of_gyration(
                        use_scaled=True
                    )
                )
            except Exception as exc:  # whatever sparrow or parrot raises must not escape as-is
                reason = f"{type(exc).__name__}: {exc}"
            else:
                if math.isfinite(value) and value > 0.0:
                    return value, "albatross"
                reason = f"it returned {value!r}"
        warnings.warn(
            f"ALBATROSS could not predict the radius of gyration of this {n}-residue sequence "
            f"({reason}), so the analytical estimate was used instead.",
            UserWarning,
            stacklevel=2,
        )
    return flory_end_to_end(n) / 6.0**0.5, "analytical"


def predict_scaling_exponent(sequence: str) -> float:
    """Predict the apparent Flory scaling exponent for a sequence.

    Diagnostic rather than structural. A value near 0.5-0.6 indicates a genuinely
    disordered, solvent-expanded chain; a value well below that (measurement puts a
    hydrophobic-rich sequence at ~0.20) means the sequence is predicted to collapse into a
    globule and is not really an IDR -- in which case rebuilding it as an expanded coil is
    the wrong thing to do, and DODO should say so rather than do it.

    Raises
    ------
    MissingDependencyError
        There is no meaningful analytical stand-in: a length-only law has a *fixed*
        exponent by construction, so returning one would answer a different question than
        the caller asked.
    ~dodo.exceptions.InvalidParameterError
        If the sequence is malformed, or more than :data:`MAX_NONSTANDARD_FRACTION` of it is
        non-standard residues -- for the same reason: there is no stand-in to fall back to.
    ~dodo.exceptions.EngineError
        If the predictor itself fails. Whatever it raised is chained, never re-raised bare.
    """
    cleaned = _require_sequence(sequence)
    protein_cls = _sparrow_predictor_factory()
    if protein_cls is None:
        raise MissingDependencyError(
            package="sparrow",
            purpose="Predicting a sequence-specific scaling exponent",
            extra="albatross",
        )
    nonstandard = _count_nonstandard(cleaned)
    if nonstandard > MAX_NONSTANDARD_FRACTION * len(cleaned):
        raise InvalidParameterError(
            f"{nonstandard} of {len(cleaned)} residues are non-standard "
            f"({_nonstandard_letters(cleaned)}), more than {MAX_NONSTANDARD_FRACTION:.0%}; a "
            f"sequence-specific scaling exponent cannot be predicted for a sequence that is "
            f"mostly unknown, and no composition-blind estimate of it exists."
        )
    try:
        return float(protein_cls(cleaned.translate(_STAND_IN_TABLE)).predictor.scaling_exponent())
    except Exception as exc:  # whatever sparrow or parrot raises must not escape as-is
        raise EngineError(
            f"ALBATROSS could not predict a scaling exponent for this {len(cleaned)}-residue "
            f"sequence ({type(exc).__name__}: {exc})."
        ) from exc


def target_dimensions(
    sequence: str,
    *,
    mode: str = DEFAULT_MODE,
    prefer_albatross: bool = True,
    warn_on_fallback: bool = True,
    clamp: bool = True,
    warn_on_clamp: bool = True,
) -> DimensionTarget:
    """Resolve a sequence and a build mode into a concrete dimension target.

    This is the function the builders call.

    Parameters
    ----------
    sequence
        One-letter sequence of the disordered region. Non-standard codes are handled as
        :func:`predict_end_to_end` describes, and what was done is recorded on the result
        (:attr:`DimensionTarget.substituted`, :attr:`DimensionTarget.notes`).
    mode
        A named build mode: ``super_compact``, ``compact``, ``normal``/``predicted``,
        ``expanded``, ``super_expanded`` or ``max_expansion``. Each is a multiplier on the
        predicted end-to-end distance.
    prefer_albatross
        Use ALBATROSS if available.
    warn_on_fallback
        Warn when the analytical estimate is used instead.
    clamp
        Move a target that lies outside what the chain can physically span -- down to the
        ceiling, or up to the floor -- onto the nearest distance it can. When False, an
        unachievable target raises instead, which is what a caller wanting to fail loudly
        should choose.
    warn_on_clamp
        Warn when a target is moved. On by default: the predicted distance is what a user
        believes they are getting, so substituting a different one silently would change the
        science without saying so. Turn it off only when the caller surfaces the
        :attr:`DimensionTarget.clamped` flag itself.

    Returns
    -------
    DimensionTarget
        The target and its provenance.

    Raises
    ------
    ~dodo.exceptions.InvalidParameterError
        If ``mode`` is not recognized, or the sequence is empty or contains anything that is
        not a one-letter amino acid code. Also a :exc:`ValueError`.
    UnsatisfiableTargetError
        If ``clamp`` is False and the requested target lies outside what the chain can span.

    Notes
    -----
    **Both ends are bounded.** A chain of ``n`` residues cannot span more than its contour
    length, and its two end residues cannot come closer than
    :func:`~dodo.engines.walk.min_reach` allows -- one bond for two residues, the tightest
    pseudo-angle for three, two of them for four, the steric contact distance beyond. A target
    below that floor used to be passed straight through, and the engine then refused it. It is
    raised to the floor and flagged exactly as a reduction is.

    **For a region of up to 12 residues the floor is a measured one**: the distance 99% of real
    stretches of that length exceed (:data:`_REAL_SHORT_SPANS`), which is above ``min_reach``
    at every length from four. What it replaces was the steric 3.2 A from four residues on
    (``min_reach`` gave that for three bonds too, until it was corrected to the 3.94 A their
    angles allow): a distance no chain is seen at and, for four residues, one the walk cannot
    build to. Three tails of the human proteome predicted under 3.2 A were raised to it and
    then could not be met.

    **Regions under** :data:`MIN_PREDICTED_LENGTH` **residues are not predicted at all.** Their
    target is geometric; see that constant for the measurement behind the cutoff. One and two
    residues have a single possible end-to-end distance, which no mode can change, so those are
    returned as-is and never flagged as clamped.

    Examples
    --------
    >>> target = target_dimensions("GSGSGSGSGSGSGSGSGSGS", mode="compact")  # doctest: +SKIP
    >>> target.end_to_end < target.predicted  # compact means smaller than predicted
    True
    """
    cleaned = _require_sequence(sequence)
    n = len(cleaned)
    factor = resolve_mode(mode)

    prediction = _predict(
        cleaned, prefer_albatross=prefer_albatross, warn_on_fallback=warn_on_fallback
    )
    predicted, source = prediction.value, prediction.source
    requested = predicted * factor

    # A chain of n residues has n-1 bonds, so it cannot span more than (n-1) * 3.8 A no
    # matter what is asked of it. max_expansion on a long charged sequence gets close
    # enough to matter, and the pre-rewrite code would spin its full retry budget against
    # an impossible target and then return degenerate coordinates.
    ceiling = _geometric_ceiling(n)
    floor = _target_floor(n)

    def result(end_to_end: float, *, clamped: bool, note: str | None = None) -> DimensionTarget:
        return DimensionTarget(
            end_to_end=end_to_end,
            n_residues=n,
            mode=mode,
            factor=factor,
            predicted=predicted,
            source=source,
            clamped=clamped,
            max_achievable=ceiling,
            min_achievable=floor,
            substituted=prediction.substituted,
            notes=prediction.notes if note is None else (*prediction.notes, note),
        )

    if n <= 2:
        # One residue has no end-to-end distance and two are exactly one bond apart. There is
        # nothing for a mode to scale and nothing to clamp: the geometry IS the target.
        return result(floor, clamped=False)

    if requested > ceiling:
        if not clamp:
            raise UnsatisfiableTargetError(
                f"Mode {mode!r} asks for an end-to-end distance no {n}-residue chain can reach.",
                target=requested,
                achievable=ceiling,
            )
        if warn_on_clamp:
            # Say so. The predicted distance is the default and the thing a user believes they
            # are getting, so silently substituting a different one changes the science without
            # telling them. Clamping is still the right behaviour -- the alternative is refusing
            # to build a region at all -- but it has to be visible.
            #
            # Two distinct cases, and conflating them would make the message wrong. A request
            # above the contour length is unreachable at any conformation. A request between the
            # ceiling and the contour length IS reachable, but only as an almost-straight rod
            # with essentially one conformation, which is not a plausible chain and leaves the
            # sampler no freedom to avoid a clash.
            full = contour_length(n)
            why = (
                f"no chain of {n} residues can reach it: {n - 1} bonds of "
                f"{CA_CA_BOND_LENGTH:.2f} A span at most {full:.1f} A fully extended"
                if requested > full
                else (
                    f"a chain of {n} residues can only reach it by straightening almost "
                    f"completely, since its fully extended span is {full:.1f} A -- leaving no "
                    f"conformational freedom and no way to avoid a clash"
                )
            )
            warnings.warn(
                f"The requested end-to-end distance for this {n}-residue region is "
                f"{requested:.1f} A, and {why}. Building to {ceiling:.1f} A instead, which is "
                f"{_MAX_CONTOUR_FRACTION:.0%} of the contour length and the largest distance "
                f"that still admits a physically plausible conformation. The region will come "
                f"out more extended than a real chain of this composition would be, because the "
                f"request itself was not physically achievable.",
                UserWarning,
                stacklevel=2,
            )
        return result(
            ceiling,
            clamped=True,
            note=(
                f"the requested end-to-end distance of {requested:.1f} A is beyond what "
                f"{n} residues can plausibly span, so the target was reduced to {ceiling:.1f} A"
            ),
        )

    if requested < floor:
        # The mirror image of the ceiling, and it has to exist for the same reason: the engine
        # refuses a target below this outright, so passing one through turns a statement about
        # the prediction into a region that is never built.
        if not clamp:
            raise UnsatisfiableTargetError(
                f"Mode {mode!r} asks for an end-to-end distance below the floor for a "
                f"{n}-residue chain: what it can contract to, and for a region of up to "
                f"{max(_REAL_SHORT_SPANS)} residues what real chains of that length are seen at.",
                target=requested,
                achievable=floor,
            )
        # Which floor it was decides what may truthfully be said about it.
        measured = _REAL_SHORT_SPANS.get(n)
        if measured is not None and floor > min_reach(n - 1):
            why = (
                f"real chains of {n} residues are almost never that compact: of "
                f"{measured.windows:,} {n}-residue stretches measured in real structures, 99% "
                f"have their first and last alpha carbons at least {floor:.2f} A apart"
            )
            basis = "the distance those 99% exceed"
            consequence = "The region will come out less compact than was asked for."
            below = f"99% of real {n}-residue stretches span"
        else:
            why = (
                f"no chain of {n} residues can be that compact: its first and last alpha "
                f"carbons cannot come closer than {floor:.2f} A"
            )
            basis = "the smallest distance the geometry allows"
            consequence = (
                "The region will come out less compact than was asked for, because the request "
                "itself was not physically achievable."
            )
            below = f"{n} residues can contract to"
        if warn_on_clamp:
            warnings.warn(
                f"The requested end-to-end distance for this {n}-residue region is "
                f"{requested:.1f} A, and {why}. Building to {floor:.2f} A instead, {basis}. "
                f"{consequence}",
                UserWarning,
                stacklevel=2,
            )
        return result(
            floor,
            clamped=True,
            note=(
                f"the requested end-to-end distance of {requested:.1f} A is below what "
                f"{below}, so the target was raised to {floor:.2f} A"
            ),
        )

    return result(requested, clamped=False)


def albatross_short_sequence_threshold() -> int:
    """Return the length below which ALBATROSS needs its scaled network.

    Read from sparrow when installed so the value tracks upstream, with DODO's own
    constant as the fallback. Exposed mainly so a caller can report it; DODO does not
    branch on it, for the reason given in :func:`predict_end_to_end`.
    """
    try:
        from sparrow.data.configs import MIN_LENGTH_ALBATROSS_RE_RG
    except ImportError:
        return ALBATROSS_MIN_LENGTH
    return int(MIN_LENGTH_ALBATROSS_RE_RG)
