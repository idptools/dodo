"""GROMACS XTC trajectories: coordinates for a topology DODO already holds.

What an XTC file is, and is not
-------------------------------
XTC is GROMACS's compressed coordinate format: a sequence of frames, each holding every atom's
position in nanometres quantised to a fixed precision (0.001 nm by default), plus a time, a step
number and a unit cell. It carries no atom names, residue names or chain identifiers -- no
topology at all -- so a trajectory is meaningful only alongside a structure file that supplies
them, in the same atom order. That is why nothing here returns a
:class:`~dodo.structure.Structure` on its own: :func:`read_xtc` returns coordinates, and the
caller decides which structure they belong to. :func:`~dodo.construct.ca_trace.rebuild_backbone`
is the caller that does that for alpha-carbon models.

Units are converted at the boundary. Everything inside DODO is in Angstroms; XTC stores
nanometres. Coordinates are multiplied by ten on the way in and divided by ten on the way out,
and so are the unit-cell vectors.

Why xtclib
----------
The codec is `xtclib <https://github.com/holehouse-lab/xtclib>`_, a small C/Cython implementation
of XTC compression whose only runtime dependency is numpy, which keeps DODO's base install as
light as it is. It is optional: this module imports it on first use and asks for
``pip install xtclib`` if it is absent, so ``import dodo.io`` never pays for it.
Its reader is used frame by frame rather than through its read-everything convenience, so a
frame selection never loads more of a long trajectory than it keeps.
"""

from __future__ import annotations

import struct
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from ..exceptions import (
    GeometryError,
    InvalidParameterError,
    MissingDependencyError,
    StructureFileError,
)
from ..structure import Structure
from .write import matching_topology

__all__ = [
    "ANGSTROMS_PER_NANOMETRE",
    "XTC_MAGIC",
    "FrameSelection",
    "XTCFrame",
    "XTCTrajectory",
    "check_frame_selection",
    "describe_frame_selection",
    "iter_xtc_frames",
    "parse_frame_selection",
    "read_xtc",
    "resolve_frame_selection",
    "validate_precision",
    "write_xtc",
]

#: Largest magnitude XTC's 32-bit integer coordinates hold, in units of ``1/precision`` nm.
_INT32_LIMIT: int = 2**31 - 1

#: XTC stores nanometres; DODO works in Angstroms.
ANGSTROMS_PER_NANOMETRE: float = 10.0

#: Suffixes recognised as XTC, lowercased.
XTC_SUFFIXES: frozenset[str] = frozenset({".xtc"})

#: The four bytes every XTC frame begins with: the format's magic number, 1995, as the
#: big-endian 32-bit integer XDR writes. (xtclib names the same number when it refuses a file:
#: "Bad XTC magic ... (expected 0x7cb)".)
XTC_MAGIC: bytes = (1995).to_bytes(4, "big")

#: How frames are chosen: everything (``None``), a :class:`slice` over frame indices, an explicit
#: sequence of indices, or the command line's text form (``START:STOP[:STEP]`` or ``0,5,17``, see
#: :func:`parse_frame_selection`). Negative indices count from the end, as in a list.
FrameSelection = slice | Sequence[int] | str | None


def _xtclib() -> Any:
    """Import xtclib on demand, naming the install command if it is missing."""
    try:
        import xtclib
    except ImportError as exc:
        # No ``extra=``: that would render "pip install 'idptools-dodo[xtc]'", and DODO is not on
        # PyPI (see pyproject.toml), so the command would fail. xtclib itself is on PyPI.
        raise MissingDependencyError("xtclib", "Reading or writing XTC trajectories") from exc
    return xtclib


@dataclass(frozen=True, slots=True)
class XTCFrame:
    """One frame of a trajectory, in DODO's units.

    Attributes
    ----------
    index
        0-based position of this frame in the file.
    xyz
        ``(n_atoms, 3)`` float64 coordinates in Angstroms.
    time
        The frame's time stamp as stored, conventionally picoseconds.
    step
        The frame's integration step as stored.
    box
        ``(3, 3)`` float64 unit-cell vectors in Angstroms, one per row. All zero for a
        non-periodic system.
    """

    index: int
    xyz: np.ndarray
    time: float
    step: int
    box: np.ndarray

    @property
    def n_atoms(self) -> int:
        """Number of atoms in this frame."""
        return int(self.xyz.shape[0])


@dataclass(frozen=True, slots=True)
class XTCTrajectory:
    """The frames :func:`read_xtc` kept, stacked.

    Attributes
    ----------
    xyz
        ``(n_frames, n_atoms, 3)`` float64 coordinates in Angstroms.
    time
        ``(n_frames,)`` float64 time stamps as stored, conventionally picoseconds.
    step
        ``(n_frames,)`` int64 integration steps as stored.
    box
        ``(n_frames, 3, 3)`` float64 unit-cell vectors in Angstroms.
    frame_indices
        ``(n_frames,)`` int64: which frame of the file each row came from, so a selection
        stays traceable to the file it was taken from.
    source
        Where the trajectory was read from.
    """

    xyz: np.ndarray
    time: np.ndarray
    step: np.ndarray
    box: np.ndarray
    frame_indices: np.ndarray
    source: str | None = None

    @property
    def n_frames(self) -> int:
        """Number of frames kept."""
        return int(self.xyz.shape[0])

    @property
    def n_atoms(self) -> int:
        """Number of atoms per frame."""
        return int(self.xyz.shape[1])

    def __repr__(self) -> str:
        source = f", from {self.source!r}" if self.source else ""
        return f"XTCTrajectory({self.n_frames} frames, {self.n_atoms} atoms{source})"


def parse_frame_selection(text: str) -> slice | list[int]:
    """Turn a command-line frame specification into a :data:`FrameSelection`.

    Two forms, both 0-based: a Python-style slice ``START:STOP[:STEP]`` with any part omitted
    (``:100``, ``::10``, ``50:``), or a comma-separated list of indices (``0,5,17``). Negative
    values count from the end. Anything else is rejected rather than guessed at.

    Examples
    --------
    >>> parse_frame_selection("::10")
    slice(None, None, 10)
    >>> parse_frame_selection("0,5,-1")
    [0, 5, -1]
    """
    text = text.strip()
    if not text:
        raise InvalidParameterError("Frame selection is empty; omit it to keep every frame.")
    if ":" in text:
        parts = text.split(":")
        if len(parts) > 3:
            raise InvalidParameterError(
                f"Frame selection {text!r} has more than three colon-separated parts; the form "
                f"is START:STOP[:STEP]."
            )
        values: list[int | None] = []
        for part in parts:
            part = part.strip()
            if not part:
                values.append(None)
                continue
            try:
                values.append(int(part))
            except ValueError:
                raise InvalidParameterError(
                    f"Frame selection {text!r}: {part!r} is not an integer."
                ) from None
        while len(values) < 3:
            values.append(None)
        if values[2] == 0:
            raise InvalidParameterError(f"Frame selection {text!r} has a step of zero.")
        return slice(values[0], values[1], values[2])
    try:
        return [int(part) for part in text.split(",") if part.strip()]
    except ValueError:
        raise InvalidParameterError(
            f"Frame selection {text!r} is neither START:STOP[:STEP] nor a comma-separated list "
            f"of frame indices."
        ) from None


#: What a frame selection may be, for the messages that refuse one.
_SELECTION_FORMS: str = (
    "None for every frame, a slice, a sequence of whole-number frame indices counted from 0 "
    "(negative ones from the end), or the same as text: '10:200:5' or '0,5,17'"
)


def check_frame_selection(
    selection: object, *, argument: str = "frames"
) -> slice | list[int] | None:
    """Return a frame selection as a slice, a list of integers or ``None``; refuse anything else.

    The one place a selection's TYPE is decided, so that every reader refuses the same things in
    the same words. What used to get through, or fail somewhere else:

    * a bare integer, ``frames=2``, reached a ``for`` loop and raised ``TypeError: 'int' object
      is not iterable``. It is refused here, because it has two readings -- frame 2, or the
      first two frames -- and the message gives the spelling of each;
    * a float, ``frames=[1.9]``, was truncated to frame 1 without a word, and a boolean was read
      as frame 0 or 1 -- so a numpy mask selected frames 0 and 1 over and over;
    * a set has no order, so the frames came back in whatever order it iterated in.

    Parameters
    ----------
    selection
        What the caller passed.
    argument
        The caller's name for it, for the message.

    Raises
    ------
    ~dodo.exceptions.InvalidParameterError
        Naming the argument, what was passed, and what is accepted.
    """
    import operator

    if selection is None:
        return None
    if isinstance(selection, str):
        return parse_frame_selection(selection)

    def refuse(what: str, advice: str = "") -> InvalidParameterError:
        return InvalidParameterError(
            f"{argument} must be {_SELECTION_FORMS}; got {what}.{' ' + advice if advice else ''}"
        )

    def whole(value: object, role: str) -> int:
        if isinstance(value, (bool, np.bool_)):
            raise refuse(
                f"the boolean {value!r} as {role}",
                "A mask is not a selection: pass the indices it marks, np.flatnonzero(mask).",
            )
        try:
            return operator.index(value)  # type: ignore[arg-type]
        except TypeError:
            raise refuse(f"{value!r} as {role}, which is not a whole number") from None

    if isinstance(selection, slice):
        start, stop, step = (
            None if part is None else whole(part, f"the {name} of a slice")
            for part, name in (
                (selection.start, "start"),
                (selection.stop, "stop"),
                (selection.step, "step"),
            )
        )
        if step == 0:
            raise refuse("a slice with a step of zero")
        return slice(start, stop, step)
    if isinstance(selection, (bool, np.bool_)):
        raise refuse(f"the boolean {selection!r}")
    if isinstance(selection, (int, np.integer)):
        index = int(selection)
        raise refuse(
            f"the single number {index}",
            f"For that one frame pass [{index}]"
            + (f"; for the first {index}, slice({index}) or ':{index}'." if index > 0 else "."),
        )
    if isinstance(selection, (bytes, bytearray, dict, set, frozenset)):
        raise refuse(
            f"an object of type {type(selection).__name__}",
            "A set has no order to return the frames in; pass a list."
            if isinstance(selection, (set, frozenset))
            else "",
        )
    try:
        members = list(selection)  # type: ignore[call-overload]
    except TypeError:
        raise refuse(f"an object of type {type(selection).__name__}") from None
    return [whole(member, "a frame index") for member in members]


def describe_frame_selection(selection: FrameSelection) -> str:
    """Return a selection the way it is typed on the command line: ``10:200:5``, ``0,5,17``.

    For messages. ``slice(0, 0, None)`` is how Python prints a slice, not how anyone asked for
    one, and it was what a user who typed ``--frames 0:0`` was shown.
    """
    if selection is None:
        return "every frame"
    if isinstance(selection, str):
        return selection.strip()
    if isinstance(selection, slice):
        start, stop, step = (
            "" if part is None else str(part)
            for part in (selection.start, selection.stop, selection.step)
        )
        return f"{start}:{stop}" + (f":{step}" if step else "")
    members = [str(member) for member in selection]
    if not members:
        return "(an empty list)"
    shown = ",".join(members[:8])
    return shown if len(members) <= 8 else f"{shown},... ({len(members)} indices)"


def _streamable(selection: slice) -> bool:
    """Whether a slice can be applied while reading, without knowing the frame count.

    A non-negative start and stop with a positive step describe frames by their position from
    the beginning of the file, which is the order they are read in. Anything relative to the
    end -- a negative bound, a reversed step -- needs the total first.
    """
    start, stop, step = selection.start, selection.stop, selection.step
    if step is not None and step <= 0:
        return False
    if start is not None and start < 0:
        return False
    return not (stop is not None and stop < 0)


def resolve_frame_selection(
    selection: FrameSelection, n_frames: int, *, models_of: str | None = None
) -> list[int]:
    """Return the frame indices a selection picks out of ``n_frames``, in the order it names them.

    The one place the meaning of a :data:`FrameSelection` is decided, shared by the XTC reader
    and by :func:`~dodo.io.ensemble.read_ensemble` so that ``--frames`` means the same thing for a
    trajectory and for the models of a multi-model file.

    Parameters
    ----------
    selection
        See :data:`FrameSelection`; its type is checked by :func:`check_frame_selection`.
    n_frames
        How many frames, or models, there are to select from.
    models_of
        The name of the multi-model file whose models are being selected, when that is what
        they are. A refusal then speaks of the models of that file, where it used to tell
        someone with an NMR ensemble about "a trajectory of 5 frame(s)". Either way it begins
        "Frame index", which the command line's tests recognise a refused selection by.

    Raises
    ------
    ~dodo.exceptions.InvalidParameterError
        If the selection is of no accepted kind, or an explicit index is out of range.
    """
    checked = check_frame_selection(selection)
    if checked is None:
        return list(range(n_frames))
    if isinstance(checked, slice):
        return list(range(n_frames)[checked])
    indices: list[int] = []
    for index in checked:
        resolved = index + n_frames if index < 0 else index
        if not 0 <= resolved < n_frames:
            if models_of is None:
                raise InvalidParameterError(
                    f"Frame index {index} is out of range for a trajectory of {n_frames} frame(s)."
                )
            last = f"0 to {n_frames - 1}" if n_frames > 1 else "0 only"
            raise InvalidParameterError(
                f"Frame index {index} is out of range: {models_of} holds {n_frames} model(s), "
                f"so indices run from {last} (or from -{n_frames} to -1, counting from the "
                f"end)."
            )
        indices.append(resolved)
    return indices


def _to_frame(raw: Any, index: int) -> XTCFrame:
    """Convert one xtclib frame (nanometres, float32) into DODO's units."""
    xyz = np.asarray(raw.coords, dtype=np.float64) * ANGSTROMS_PER_NANOMETRE
    box = np.asarray(raw.box, dtype=np.float64) * ANGSTROMS_PER_NANOMETRE
    return XTCFrame(index=index, xyz=xyz, time=float(raw.time), step=int(raw.step), box=box)


def _open_for_reading(path: str | Path) -> Path:
    path = Path(path)
    if not path.is_file():
        raise StructureFileError(f"Could not read {path}: no such file.")
    return path


def iter_xtc_frames(path: str | Path, *, frames: FrameSelection = None) -> Iterator[XTCFrame]:
    """Yield the selected frames of an XTC file, one at a time, in Angstroms.

    Memory is proportional to one frame whenever the selection can be applied on the way
    through -- every frame, or a slice counted from the start of the file. An explicit list of
    non-negative indices is read up to its largest index and no further, holding only the
    frames it names. A selection that refers to the end of the file (a negative index or
    bound, a reversed step) has to know how many frames there are, so those read the whole
    file first.

    Parameters
    ----------
    path
        The ``.xtc`` file.
    frames
        Which frames to yield; see :data:`FrameSelection`. Frames named by an explicit
        sequence are yielded in the order the sequence gives them.

    Yields
    ------
    XTCFrame
        Coordinates and unit cell in Angstroms, with the frame's index in the file.

    Raises
    ------
    ~dodo.exceptions.MissingDependencyError
        If xtclib is not installed.
    ~dodo.exceptions.StructureFileError
        If the file is missing, empty, truncated, not XTC, or changes atom count between frames.
    ~dodo.exceptions.InvalidParameterError
        If an explicit frame index is out of range.
    """
    xtclib = _xtclib()
    path = _open_for_reading(path)

    def raw_frames() -> Iterator[Any]:
        n_atoms: int | None = None
        seen = 0
        try:
            with xtclib.XTCReader(str(path)) as reader:
                for raw in reader:
                    if n_atoms is None:
                        n_atoms = int(raw.natoms)
                    elif int(raw.natoms) != n_atoms:
                        raise StructureFileError(
                            f"{path} changes atom count between frames: frame {seen} has "
                            f"{int(raw.natoms)} atoms where the first has {n_atoms}. One "
                            f"trajectory must describe one system."
                        )
                    seen += 1
                    yield raw
        except (OSError, ValueError, struct.error) as exc:
            # xtclib raises IOError for a truncated payload, ValueError for a bad magic number or
            # a mismatched header, and lets struct.error escape when a header itself is cut short
            # (measured: "unpack requires a buffer of 12 bytes"). All three mean one thing here.
            raise StructureFileError(f"Could not read {path} as XTC: {exc}") from exc
        if seen == 0:
            raise StructureFileError(f"{path} holds no frames.")

    frames = check_frame_selection(frames)
    if frames is None or (isinstance(frames, slice) and _streamable(frames)):
        start = 0 if frames is None or frames.start is None else int(frames.start)
        stop = None if frames is None or frames.stop is None else int(frames.stop)
        step = 1 if frames is None or frames.step is None else int(frames.step)
        for index, raw in enumerate(raw_frames()):
            if stop is not None and index >= stop:
                break
            if index >= start and (index - start) % step == 0:
                yield _to_frame(raw, index)
        return

    if not isinstance(frames, slice):
        wanted = frames
        if wanted and min(wanted) >= 0:
            # Every index counts from the start, so the file need only be read as far as the
            # largest of them, and only the frames named need keeping. Reading it all and
            # holding every frame -- which this used to do for any explicit list -- cost
            # 270 ms and 89 MB to take frames 0 and 5 of a 3,000-frame trajectory that the
            # equivalent slice reads in 1 ms.
            last = max(wanted)
            needed = set(wanted)
            held: dict[int, XTCFrame] = {}
            n_read = 0
            for index, raw in enumerate(raw_frames()):
                n_read = index + 1
                if index in needed:
                    held[index] = _to_frame(raw, index)
                if index >= last:
                    break
            for index in wanted:
                if index >= n_read:
                    # The file ended first, so n_read is its frame count: the same refusal,
                    # in the same words, as resolve_frame_selection gives.
                    raise InvalidParameterError(
                        f"Frame index {index} is out of range for a trajectory of {n_read} "
                        f"frame(s)."
                    )
            for index in wanted:
                yield held[index]
            return

    everything = list(raw_frames())
    for index in resolve_frame_selection(frames, len(everything)):
        yield _to_frame(everything[index], index)


def read_xtc(path: str | Path, *, frames: FrameSelection = None) -> XTCTrajectory:
    """Read the selected frames of an XTC file into one stacked trajectory, in Angstroms.

    Parameters
    ----------
    path
        The ``.xtc`` file.
    frames
        Which frames to keep; see :data:`FrameSelection`. Defaults to every frame.

    Returns
    -------
    XTCTrajectory
        Coordinates, times, steps and unit cells for the kept frames, plus the index of each
        in the file.

    Raises
    ------
    ~dodo.exceptions.MissingDependencyError
        If xtclib is not installed.
    ~dodo.exceptions.StructureFileError
        If the file cannot be read as XTC, or holds no frames at all.
    ~dodo.exceptions.InvalidParameterError
        If the selection keeps no frames, or names a frame the file does not have.
    """
    frames = check_frame_selection(frames)
    kept = list(iter_xtc_frames(path, frames=frames))
    if not kept:
        raise InvalidParameterError(
            f"Frame selection {describe_frame_selection(frames)} keeps no frame of {path}."
        )
    return XTCTrajectory(
        xyz=np.stack([frame.xyz for frame in kept]),
        time=np.asarray([frame.time for frame in kept], dtype=np.float64),
        step=np.asarray([frame.step for frame in kept], dtype=np.int64),
        box=np.stack([frame.box for frame in kept]),
        frame_indices=np.asarray([frame.index for frame in kept], dtype=np.int64),
        source=str(path),
    )


def validate_precision(precision: object) -> float:
    """Return ``precision`` as a float, or refuse it with a reason.

    XTC multiplies every coordinate by this and rounds to an integer, so it has to be a positive
    finite number: zero makes the codec fail part-way through a frame (xtclib raises a bare
    ``RuntimeError`` after the header is already on disk), a negative value silently degrades the
    stored precision, and a non-number is a type error deep inside the encoder.
    """
    meaning = (
        "The XTC precision is how many steps to a nanometre coordinates are rounded to -- 1000, "
        "the default, keeps 0.001 nm, which is 0.01 A -- so it has to be a positive number"
    )
    if isinstance(precision, (str, bytes, bool)):
        # A numeric string would coerce, but a caller passing one has confused the argument
        # with something else; refuse rather than guess what they meant.
        raise InvalidParameterError(f"{meaning}; got {precision!r}.")
    try:
        value = float(precision)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        raise InvalidParameterError(f"{meaning}; got {precision!r}.") from None
    if not np.isfinite(value) or value <= 0.0:
        raise InvalidParameterError(f"{meaning}, and a finite one; got {value:g}.")
    if value > float(np.finfo(np.float32).max):
        raise InvalidParameterError(
            f"{meaning}, and one the 32-bit float XTC stores it in can hold; got {value:g}."
        )
    return value


def _same_destination(first: Path, second: Path) -> bool:
    """Whether two output paths name one file, including existing hard links."""
    try:
        return first.samefile(second)
    except OSError:
        return first.resolve() == second.resolve()


def _coordinates_of(
    models: Structure | Sequence[Structure] | Sequence[np.ndarray] | XTCTrajectory | np.ndarray,
) -> tuple[np.ndarray, Structure | None, float]:
    """Gather the coordinates to write as XTC stores them, checking Structures share a topology.

    Returns the ``(n_frames, n_atoms, 3)`` float32 array in NANOMETRES, the first Structure when
    the input was Structures -- the one that can stand as the topology for all -- and the
    largest coordinate magnitude, in nanometres at full precision, for the range checks.

    Converted a frame at a time, straight into the one array the codec is handed. The frames
    used to be stacked in double precision, divided into a second double-precision array and
    only then narrowed, with a third the same size for the magnitudes. MEASURED on 200 frames
    of 9,656 atoms: 146 MB held to write a 7.5 MB file, where the array written is 23 MB. The
    numbers written are the same: each is the double divided by ten, then narrowed.

    Raises
    ------
    ~dodo.exceptions.GeometryError
        If an array is not ``(n_frames, n_atoms, 3)``, or a coordinate is not finite.
    ~dodo.exceptions.InvalidParameterError
        If ``models`` is none of the things it may be. A list of per-frame arrays used to reach
        the topology check and die there on ``AttributeError: 'numpy.ndarray' object has no
        attribute 'n_atoms'``; it is the coordinates, and is taken as them.
    """
    accepted = (
        "models must be a Structure, a sequence of Structures that share one topology, an "
        "XTCTrajectory, or coordinates in Angstroms shaped (n_frames, n_atoms, 3) -- an array, "
        "or a sequence of (n_atoms, 3) arrays"
    )
    frames: list[Structure] = []
    if isinstance(models, Structure):
        frames = [models]
    elif isinstance(models, XTCTrajectory):
        models = models.xyz
    elif not isinstance(models, np.ndarray):
        try:
            members = list(models)
        except TypeError:
            raise InvalidParameterError(
                f"{accepted}; got an object of type {type(models).__name__}."
            ) from None
        if not members:
            raise InvalidParameterError("No structures given to write.")
        frames = [member for member in members if isinstance(member, Structure)]
        if len(frames) == len(members):
            pass  # Structures throughout: the frames to write
        elif frames:
            raise InvalidParameterError(
                f"{accepted}; got a sequence that mixes Structures with something else."
            )
        else:
            # A list of per-frame arrays, or nested lists of numbers: the coordinates themselves.
            try:
                models = np.asarray(members, dtype=np.float64)
            except (TypeError, ValueError) as exc:
                raise InvalidParameterError(
                    f"{accepted}; got a sequence numpy cannot make one array of ({exc})."
                ) from None
    if isinstance(models, np.ndarray):
        given = models
        if given.ndim == 2 and given.shape[1] == 3:
            given = given[None]
        if given.ndim != 3 or given.shape[2] != 3:
            raise GeometryError(
                f"Coordinates must be shaped (n_frames, n_atoms, 3), got {given.shape}."
            )
        topology: Structure | None = None
        per_frame: Iterable[np.ndarray] = given
        n_frames, n_atoms = int(given.shape[0]), int(given.shape[1])
    else:
        first = frames[0]
        for position, frame in enumerate(frames[1:], start=2):
            if not matching_topology(first, frame):
                raise StructureFileError(
                    f"Cannot write these structures as frames of one XTC file: frame {position} "
                    f"differs from frame 1 in atom count, atom order, residue identity or chain "
                    f"division. Every frame of a trajectory must describe the same atoms in the "
                    f"same order."
                )
        topology = first
        per_frame = [frame.xyz for frame in frames]
        n_frames, n_atoms = len(frames), int(first.n_atoms)

    nanometres = np.empty((n_frames, n_atoms, 3), dtype=np.float32)
    largest = 0.0
    for index, angstroms in enumerate(per_frame):
        frame_nm = np.asarray(angstroms, dtype=np.float64) / ANGSTROMS_PER_NANOMETRE
        if not np.all(np.isfinite(frame_nm)):
            raise GeometryError("Cannot write non-finite coordinates to an XTC file.")
        if frame_nm.size:
            largest = max(largest, float(np.abs(frame_nm).max()))
        # A value too large for a float32 becomes inf here; the caller refuses it by `largest`.
        with np.errstate(over="ignore"):
            nanometres[index] = frame_nm
    return nanometres, topology, largest


def write_xtc(
    models: Structure | Sequence[Structure] | Sequence[np.ndarray] | XTCTrajectory | np.ndarray,
    path: str | Path,
    *,
    topology_path: str | Path | None = None,
    time: Sequence[float] | np.ndarray | None = None,
    step: Sequence[int] | np.ndarray | None = None,
    box: np.ndarray | None = None,
    precision: float = 1000.0,
) -> None:
    """Write structures, or a coordinate array, as an XTC trajectory.

    Parameters
    ----------
    models
        A :class:`~dodo.structure.Structure`, a sequence of them sharing one topology (the
        check is the one :func:`~dodo.io.write_pdb` applies to multi-model files), or
        coordinates in Angstroms: a ``(n_frames, n_atoms, 3)`` array, a sequence of
        ``(n_atoms, 3)`` arrays, or an :class:`XTCTrajectory` as :func:`read_xtc` returns it --
        whose times, steps and cells are then written too, unless given here.
    path
        Destination ``.xtc`` file. Its directory must exist.
    topology_path
        Also write the first model here, as PDB or mmCIF by extension, so the trajectory has
        the atom names, residues and chains it cannot carry itself -- a viewer or MDTraj then
        loads the pair. Requires ``models`` to be Structures.
    time, step
        Per-frame time stamps and integration steps. Default to ``0, 1, 2, ...``.
    box
        Unit-cell vectors in Angstroms, ``(n_frames, 3, 3)`` or one ``(3, 3)`` cell for every
        frame. Default all zero, meaning no periodic cell.
    precision
        XTC's quantisation factor. Coordinates are stored as integers of ``1/precision`` nm, so
        the default 1000 keeps them to 0.001 nm = 0.01 A -- coarser than DODO's own
        double-precision geometry, which is a property of the format and not something this
        function can avoid. Raise it (10000 gives 0.001 A) if a downstream check needs the exact
        bond lengths DODO placed.

    Raises
    ------
    ~dodo.exceptions.MissingDependencyError
        If xtclib is not installed.
    ~dodo.exceptions.StructureFileError
        If the destination cannot be written, or the structures do not share a topology.
    ~dodo.exceptions.GeometryError
        If a coordinate is non-finite or the array is not ``(n_frames, n_atoms, 3)``.
    ~dodo.exceptions.InvalidParameterError
        If ``topology_path`` is given for a bare coordinate array; if ``time``/``step``/``box``
        do not have one entry per frame; if ``precision`` is not a positive finite number; if a
        step does not fit the format's 32-bit integer or a time its 32-bit float; or if a
        coordinate times ``precision`` exceeds the 32-bit integers XTC stores, which would wrap
        silently into garbage.
    """
    precision = validate_precision(precision)
    if isinstance(models, XTCTrajectory):
        time = models.time if time is None else time
        step = models.step if step is None else step
        box = models.box if box is None else box
    target = Path(path)
    if target.is_dir():
        raise StructureFileError(f"{target} is a directory, not a file.")
    if not target.parent.exists():
        raise StructureFileError(
            f"Cannot write {target}: directory {target.parent} does not exist."
        )

    coordinates_nm, topology, largest = _coordinates_of(models)
    n_frames = int(coordinates_nm.shape[0])
    n_atoms = int(coordinates_nm.shape[1])
    if n_frames == 0:
        raise InvalidParameterError("Cannot write an XTC trajectory with no frames.")
    if n_atoms == 0:
        raise InvalidParameterError("Cannot write an XTC trajectory with no atoms.")

    def per_frame(name: str, values: Any, dtype: type) -> np.ndarray:
        array: np.ndarray = np.asarray(values, dtype=dtype)
        if array.shape != (n_frames,):
            raise InvalidParameterError(
                f"{name} must have one entry per frame ({n_frames}), got shape {array.shape}."
            )
        return array

    if time is None:
        times = np.arange(n_frames, dtype=np.float32)
    else:
        times = per_frame("time", time, np.float64)
        if not np.all(np.isfinite(times)) or np.any(np.abs(times) > np.finfo(np.float32).max):
            raise InvalidParameterError(
                "time values must be finite and fit the 32-bit float XTC stores them in."
            )
        times = times.astype(np.float32)
    if step is None:
        steps = np.arange(n_frames, dtype=np.int32)
    else:
        wide = per_frame("step", step, np.int64)
        if np.any(wide < -(_INT32_LIMIT + 1)) or np.any(wide > _INT32_LIMIT):
            raise InvalidParameterError(
                f"step values must fit the 32-bit integer XTC stores them in "
                f"(|step| <= {_INT32_LIMIT}); got {int(wide.min())}..{int(wide.max())}."
            )
        steps = wide.astype(np.int32)
    cells: np.ndarray
    if box is None:
        cells = np.zeros((n_frames, 3, 3), dtype=np.float32)
    else:
        cells = np.asarray(box, dtype=np.float64)
        if cells.shape == (3, 3):
            cells = np.broadcast_to(cells, (n_frames, 3, 3))
        if cells.shape != (n_frames, 3, 3):
            raise InvalidParameterError(
                f"box must be shaped (3, 3) or (n_frames, 3, 3) with n_frames={n_frames}, got "
                f"{cells.shape}."
            )
        if not np.all(np.isfinite(cells)):
            raise InvalidParameterError("box values must be finite.")
        cells_nm = cells / ANGSTROMS_PER_NANOMETRE
        if np.any(np.abs(cells_nm) > np.finfo(np.float32).max):
            raise InvalidParameterError("box values must fit the 32-bit float XTC stores them in.")
        cells = cells_nm.astype(np.float32)

    if topology_path is not None and topology is None:
        raise InvalidParameterError(
            "topology_path was given but models is a bare coordinate array, which has no atom "
            "names, residues or chains to write. Pass Structures to get a topology file."
        )
    topology_target = Path(topology_path) if topology_path is not None else None
    if topology_target is not None and _same_destination(target, topology_target):
        raise InvalidParameterError(
            "The XTC trajectory and its topology must be written to different files."
        )

    if largest > np.finfo(np.float32).max:
        raise InvalidParameterError("Coordinates must fit the 32-bit float XTC stores them in.")
    if largest * precision >= _INT32_LIMIT:
        raise InvalidParameterError(
            f"A coordinate of {largest * ANGSTROMS_PER_NANOMETRE:.1f} A times precision "
            f"{precision:g} exceeds the 32-bit integers XTC stores; the codec would wrap it "
            f"silently. Lower the precision (at most {_INT32_LIMIT / largest:.0f} here) or "
            f"recentre the coordinates."
        )
    xtclib = _xtclib()
    try:
        xtclib.write_xtc(
            str(target), coordinates_nm, time=times, step=steps, box=cells, precision=precision
        )
    except (OSError, RuntimeError, ValueError, OverflowError, struct.error) as exc:
        # xtclib's codec reports its own failures as RuntimeError, after part of a frame may
        # already be on disk. A half-written trajectory is worse than none.
        if target.is_file():
            target.unlink()
        raise StructureFileError(f"Could not write {target}: {exc}") from exc

    if topology_target is not None and topology is not None:
        # Imported here: dodo.io's __init__ imports this module, so the dispatcher it defines is
        # not available at import time.
        from . import write_structure

        write_structure(topology, topology_target)
